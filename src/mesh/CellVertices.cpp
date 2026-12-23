// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#include "CellVertices.h"

#include <algorithm>
#include <iterator>
#include <limits>
#include <numeric>

#include "helper/Exchange.h"
#include "utils/logger.h"

namespace puml {

CellVertices::CellVertices(const Mesh& mesh, MPI_Comm comm) : mesh(mesh) {
  if (!mesh.cellTypes.empty()) {
    const auto first = mesh.cellTypes.front();
    verticesPerCell = shapeOf(first).vertexCount;
    if (std::any_of(mesh.cellTypes.begin(), mesh.cellTypes.end(),
                    [&](CellType type) { return type != first; })) {
      offsets.reserve(mesh.cellCount());
      std::size_t offset = 0;
      for (const auto type : mesh.cellTypes) {
        offsets.push_back(offset);
        offset += shapeOf(type).vertexCount;
      }
    }
  }

  int rank = 0;
  int size = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  const std::size_t ownCount = mesh.vertexCount();
  std::vector<std::uint64_t> firstOfRank(size + 1, 0);
  const std::uint64_t count = ownCount;
  MPI_Allgather(&count, 1, MPI_UINT64_T, &firstOfRank[1], 1, MPI_UINT64_T, comm);
  std::partial_sum(firstOfRank.begin(), firstOfRank.end(), firstOfRank.begin());
  const auto first = firstOfRank[rank];
  const auto isOwn = [&](std::uint64_t vertex) {
    return vertex >= first && vertex < first + ownCount;
  };

  // the vertices of other ranks in ascending order, and hence one rank after the other
  ValuesByRank<std::uint64_t> needed;
  std::copy_if(mesh.connectivity.begin(), mesh.connectivity.end(),
               std::back_inserter(needed.values), [&](auto vertex) { return !isOwn(vertex); });
  std::sort(needed.values.begin(), needed.values.end());
  needed.values.erase(std::unique(needed.values.begin(), needed.values.end()), needed.values.end());
  needed.values.shrink_to_fit();
  auto begin = needed.values.begin();
  for (int r = 0; r < size; ++r) {
    const auto end = std::lower_bound(begin, needed.values.end(), firstOfRank[r + 1]);
    needed.counts.push_back(static_cast<std::size_t>(std::distance(begin, end)));
    begin = end;
  }

  if (ownCount + needed.values.size() > std::numeric_limits<std::uint32_t>::max()) {
    logError() << "There are too many vertices for a single process:"
               << ownCount + needed.values.size() << ". Please use more of them.";
  }
  places.reserve(mesh.connectivity.size());
  for (const auto vertex : mesh.connectivity) {
    const auto place =
        isOwn(vertex) ? vertex - first
                      : ownCount + std::distance(needed.values.begin(),
                                                 std::lower_bound(needed.values.begin(),
                                                                  needed.values.end(), vertex));
    places.push_back(static_cast<std::uint32_t>(place));
  }

  const auto requested = exchangeByRank(needed, comm);
  ValuesByRank<std::array<double, 3>> coordinates{{}, requested.counts};
  coordinates.values.reserve(requested.values.size());
  for (const auto vertex : requested.values) {
    const auto* x = &mesh.geometry[(vertex - first) * 3];
    coordinates.values.push_back({x[0], x[1], x[2]});
  }
  fetchedCoordinates = exchangeByRank(coordinates, comm).values;

  int found = mesh.identify.empty() ? 0 : 1;
  MPI_Allreduce(MPI_IN_PLACE, &found, 1, MPI_INT, MPI_MAX, comm);
  periodic = found != 0;
  if (periodic) {
    ValuesByRank<std::uint64_t> identify{{}, requested.counts};
    identify.values.reserve(requested.values.size());
    for (const auto vertex : requested.values) {
      identify.values.push_back(mesh.identify[vertex - first]);
    }
    fetchedIdentify = exchangeByRank(identify, comm).values;
  }
}

std::array<std::array<double, 3>, MaxCellVertices>
CellVertices::coordinates(std::size_t cell) const {
  std::array<std::array<double, 3>, MaxCellVertices> result{};
  const auto* place = &places[firstVertex(cell)];
  const auto ownCount = mesh.vertexCount();
  for (std::size_t i = 0; i < shapeOf(type(cell)).vertexCount; ++i) {
    if (place[i] < ownCount) {
      std::copy_n(&mesh.geometry[place[i] * std::size_t{3}], 3, result[i].begin());
    } else {
      result[i] = fetchedCoordinates[place[i] - ownCount];
    }
  }
  return result;
}

std::array<std::uint64_t, MaxCellVertices> CellVertices::identified(std::size_t cell) const {
  std::array<std::uint64_t, MaxCellVertices> result{};
  const auto count = shapeOf(type(cell)).vertexCount;
  if (!periodic) {
    std::copy_n(numbers(cell), count, result.begin());
    return result;
  }
  const auto* place = &places[firstVertex(cell)];
  const auto ownCount = mesh.vertexCount();
  for (std::size_t i = 0; i < count; ++i) {
    result[i] =
        place[i] < ownCount ? mesh.identify[place[i]] : fetchedIdentify[place[i] - ownCount];
  }
  return result;
}

} // namespace puml
