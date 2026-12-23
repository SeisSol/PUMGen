// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#include "Identification.h"

#include <algorithm>
#include <iterator>
#include <numeric>
#include <utility>

#include "helper/Exchange.h"

namespace puml {

namespace {
template <typename T> void sortUnique(std::vector<T>& values) {
  std::sort(values.begin(), values.end());
  values.erase(std::unique(values.begin(), values.end()), values.end());
}
} // namespace

std::vector<std::uint64_t> identifyVertices(const std::vector<VertexPair>& pairs,
                                            std::size_t vertexCount) {
  // every vertex points to itself or to a smaller one of its class
  std::vector<std::uint64_t> smaller(vertexCount);
  std::iota(smaller.begin(), smaller.end(), 0);
  const auto smallest = [&](std::uint64_t vertex) {
    while (smaller[vertex] != vertex) {
      smaller[vertex] = smaller[smaller[vertex]];
      vertex = smaller[vertex];
    }
    return vertex;
  };
  for (const auto& pair : pairs) {
    const auto a = smallest(pair[0]);
    const auto b = smallest(pair[1]);
    smaller[std::max(a, b)] = std::min(a, b);
  }
  // in ascending order, a smaller vertex points to the smallest one already
  for (auto& vertex : smaller) {
    vertex = smaller[vertex];
  }
  return smaller;
}

std::vector<std::uint64_t> identifyVertices(std::vector<VertexPair> pairs, std::size_t localCount,
                                            MPI_Comm comm) {
  int rank = 0;
  int size = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);

  // rank 0 joins the vertices of all pairs, which are only few of the whole mesh
  sortUnique(pairs);
  std::vector<std::vector<VertexPair>> toRoot(size);
  toRoot[0] = std::move(pairs);
  std::vector<VertexPair> all;
  std::vector<std::uint64_t> vertices;
  for (const auto& received : exchangeByRank(toRoot, comm)) {
    for (const auto& pair : received) {
      all.push_back(pair);
      vertices.insert(vertices.end(), pair.begin(), pair.end());
    }
  }
  sortUnique(vertices);
  for (auto& pair : all) {
    for (auto& vertex : pair) {
      vertex = std::distance(vertices.begin(),
                             std::lower_bound(vertices.begin(), vertices.end(), vertex));
    }
  }
  const auto smallest = identifyVertices(all, vertices.size());

  // the ranks have one contiguous range of the vertices after the other
  std::uint64_t count = localCount;
  std::vector<std::uint64_t> firstVertex(size + 1, 0);
  MPI_Allgather(&count, 1, MPI_UINT64_T, &firstVertex[1], 1, MPI_UINT64_T, comm);
  std::partial_sum(firstVertex.begin(), firstVertex.end(), firstVertex.begin());

  std::vector<std::vector<VertexPair>> toOwners(size);
  for (std::size_t i = 0; i < vertices.size(); ++i) {
    const auto owner = std::upper_bound(firstVertex.begin(), firstVertex.end(), vertices[i]);
    toOwners[std::distance(firstVertex.begin(), owner) - 1].push_back(
        {vertices[i], vertices[smallest[i]]});
  }
  std::vector<std::uint64_t> result(localCount);
  std::iota(result.begin(), result.end(), firstVertex[rank]);
  for (const auto& received : exchangeByRank(toOwners, comm)) {
    for (const auto& [vertex, representative] : received) {
      result[vertex - firstVertex[rank]] = representative;
    }
  }
  return result;
}

} // namespace puml
