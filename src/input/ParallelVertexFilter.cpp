// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#include "ParallelVertexFilter.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstring>
#include <iterator>
#include <limits>
#include <numeric>
#include <tuple>

#include "helper/MPIConvenience.h"
#include "third_party/MPITraits.h"

namespace {

/** Every rank proposes one splitter less than this many */
constexpr int BucketsPerRank = 8;

/**
 * Sets the last 4 bits (of the significand) to zero, so that round errors do not change the order.
 *
 * @warning Only works if <code>value</code> is not nan or infinity
 */
double removeRoundError(double value) {
  std::uint64_t bits = 0;
  std::memcpy(&bits, &value, sizeof(value));
  bits &= ~std::uint64_t{0xF};
  std::memcpy(&value, &bits, sizeof(value));
  return value;
}

std::vector<double> removeRoundErrors(const std::vector<double>& values) {
  std::vector<double> rounded(values.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (std::size_t i = 0; i < values.size(); ++i) {
    rounded[i] = removeRoundError(values[i]);
  }
  return rounded;
}

/**
 * The vertices in the order of their coordinates.
 */
std::vector<std::size_t> sortedIndices(const std::vector<double>& vertices) {
  std::vector<std::size_t> indices(vertices.size() / 3);
  std::iota(indices.begin(), indices.end(), 0);
  std::sort(indices.begin(), indices.end(), [&](std::size_t i, std::size_t j) {
    const auto* a = &vertices[3 * i];
    const auto* b = &vertices[3 * j];
    return std::tie(a[0], a[1], a[2]) < std::tie(b[0], b[1], b[2]);
  });
  return indices;
}

/**
 * The first coordinates at which the vertices are split among the ranks. Collective.
 */
std::vector<double> findSplitters(const std::vector<double>& roundVertices,
                                  const std::vector<std::size_t>& order, MPI_Comm comm) {
  int rank = 0;
  int size = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);

  constexpr std::size_t PerRank = BucketsPerRank - 1;
  std::array<double, PerRank> local{};
  for (std::size_t i = 0; i < PerRank; ++i) {
    // a rank without vertices proposes splitters behind those of all other ranks
    local[i] = order.empty() ? std::numeric_limits<double>::max()
                             : roundVertices[order[i * order.size() / PerRank] * 3];
  }

  std::vector<double> all(rank == 0 ? size * PerRank : 0);
  MPI_Gather(local.data(), PerRank, MPI_DOUBLE, all.data(), PerRank, MPI_DOUBLE, 0, comm);
  std::vector<double> splitters(size - 1);
  if (rank == 0) {
    std::sort(all.begin(), all.end());
    for (std::size_t i = 0; i < splitters.size(); ++i) {
      splitters[i] = all[(i + 1) * PerRank];
    }
  }
  MPI_Bcast(splitters.data(), size - 1, MPI_DOUBLE, 0, comm);
  return splitters;
}

} // namespace

FilteredVertices filterVertices(const std::vector<double>& vertices, MPI_Comm comm) {
  int size = 1;
  MPI_Comm_size(comm, &size);
  const auto sizeType = tndm::mpi_type_t<std::size_t>();
  const std::size_t count = vertices.size() / 3;

  // send every vertex to the rank its first coordinate belongs to
  std::vector<std::size_t> order;
  std::vector<std::size_t> sendCounts(size, 0);
  {
    const auto roundVertices = removeRoundErrors(vertices);
    order = sortedIndices(roundVertices);
    const auto splitters = findSplitters(roundVertices, order, comm);
    for (std::size_t i = 0; i < count; ++i) {
      const auto bucket =
          std::upper_bound(splitters.begin(), splitters.end(), roundVertices[i * 3]);
      ++sendCounts[std::distance(splitters.begin(), bucket)];
    }
  }
  std::vector<std::size_t> recvCounts(size);
  MPI_Alltoall(sendCounts.data(), 1, sizeType, recvCounts.data(), 1, sizeType, comm);
  std::vector<std::size_t> sendOffsets(size + 1, 0);
  std::vector<std::size_t> recvOffsets(size + 1, 0);
  std::partial_sum(sendCounts.begin(), sendCounts.end(), sendOffsets.begin() + 1);
  std::partial_sum(recvCounts.begin(), recvCounts.end(), recvOffsets.begin() + 1);

  const std::size_t receivedCount = recvOffsets[size];
  std::vector<double> received(3 * receivedCount);
  {
    std::vector<double> outgoing(3 * count);
    for (std::size_t i = 0; i < count; ++i) {
      std::copy_n(&vertices[order[i] * 3], 3, &outgoing[i * 3]);
    }
    MPI_Datatype vertexType;
    MPI_Type_contiguous(3, MPI_DOUBLE, &vertexType);
    MPI_Type_commit(&vertexType);
    sparseAlltoallv(outgoing.data(), sendCounts.data(), sendOffsets.data(), vertexType,
                    received.data(), recvCounts.data(), recvOffsets.data(), vertexType, comm);
    MPI_Type_free(&vertexType);
  }

  // number the vertices received; duplicates are next to each other
  FilteredVertices result;
  std::vector<std::uint64_t> receivedIds(receivedCount);
  std::size_t localCount = 0;
  {
    const auto receivedOrder = sortedIndices(removeRoundErrors(received));
    for (std::size_t i = 0; i < receivedCount; ++i) {
      const auto* x = &received[receivedOrder[i] * 3];
      if (i == 0 || !std::equal(x, x + 3, &received[receivedOrder[i - 1] * 3])) {
        ++localCount;
      }
      receivedIds[receivedOrder[i]] = localCount - 1;
    }
  }
  result.coordinates.resize(3 * localCount);
  for (std::size_t i = 0; i < receivedCount; ++i) {
    std::copy_n(&received[i * 3], 3, &result.coordinates[receivedIds[i] * 3]);
  }
  std::size_t first = localCount;
  MPI_Scan(MPI_IN_PLACE, &first, 1, sizeType, MPI_SUM, comm);
  first -= localCount;
  for (auto& id : receivedIds) {
    id += first;
  }

  // send the numbers back
  std::vector<std::uint64_t> sortedIds(count);
  sparseAlltoallv(receivedIds.data(), recvCounts.data(), recvOffsets.data(), MPI_UINT64_T,
                  sortedIds.data(), sendCounts.data(), sendOffsets.data(), MPI_UINT64_T, comm);
  result.ids.resize(count);
  for (std::size_t i = 0; i < count; ++i) {
    result.ids[order[i]] = sortedIds[i];
  }
  return result;
}
