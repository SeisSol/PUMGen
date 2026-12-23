// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#include "DistributeMesh.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "CellType.h"
#include "PhysicalName.h"
#include "helper/Distributor.h"
#include "helper/MPIConvenience.h"

namespace puml {

namespace {
template <typename T> void release(std::vector<T>& values) { std::vector<T>().swap(values); }

template <typename T> MPI_Datatype bytesOf() {
  MPI_Datatype type;
  MPI_Type_contiguous(static_cast<int>(sizeof(T)), MPI_BYTE, &type);
  MPI_Type_commit(&type);
  return type;
}

/**
 * Scatters the rows of an array of width values each, as getChunksize splits them, and releases
 * the array on rank 0.
 */
template <typename T>
void scatterRows(std::vector<T>& global, std::vector<T>& local, std::uint64_t rows,
                 std::size_t width, MPI_Comm comm) {
  int rank = 0;
  int size = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  std::vector<std::size_t> counts(size);
  std::vector<std::size_t> displs(size + 1, 0);
  for (int r = 0; r < size; ++r) {
    counts[r] = width * getChunksize(rows, r, size);
    displs[r + 1] = displs[r] + counts[r];
  }
  local.resize(counts[rank]);
  auto type = bytesOf<T>();
  largeScatterv(global.data(), counts.data(), displs.data(), type, local.data(), local.size(), type,
                0, comm);
  MPI_Type_free(&type);
  release(global);
}

/**
 * Scatters an array holding a different number of values per row, whose count per row rank 0
 * knows, and releases it on rank 0.
 */
template <typename T, typename CountF>
void scatterRagged(std::vector<T>& global, std::vector<T>& local, std::uint64_t rows,
                   CountF&& countOf, MPI_Comm comm) {
  int rank = 0;
  int size = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  std::vector<std::size_t> counts(size, 0);
  std::vector<std::size_t> displs(size + 1, 0);
  if (rank == 0) {
    std::size_t row = 0;
    for (int r = 0; r < size; ++r) {
      for (std::size_t i = 0; i < getChunksize(rows, r, size); ++i, ++row) {
        counts[r] += countOf(row);
      }
      displs[r + 1] = displs[r] + counts[r];
    }
  }
  std::uint64_t mine = 0;
  static_assert(sizeof(std::size_t) == sizeof(std::uint64_t));
  MPI_Scatter(counts.data(), 1, MPI_UINT64_T, &mine, 1, MPI_UINT64_T, 0, comm);
  local.resize(mine);
  auto type = bytesOf<T>();
  largeScatterv(global.data(), counts.data(), displs.data(), type, local.data(), local.size(), type,
                0, comm);
  MPI_Type_free(&type);
  release(global);
}
} // namespace

Mesh distributeMesh(Mesh&& mesh, MPI_Comm comm) {
  int rank = 0;
  int size = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  if (size == 1) {
    return std::move(mesh);
  }

  std::array<std::uint64_t, 4> sizes{mesh.cellCount(), mesh.vertexCount(),
                                     mesh.identify.empty() ? 0U : 1U,
                                     mesh.orders.empty() ? 0U : 1U};
  MPI_Bcast(sizes.data(), static_cast<int>(sizes.size()), MPI_UINT64_T, 0, comm);
  const auto cells = sizes[0];
  const auto vertices = sizes[1];

  Mesh local;
  broadcastPhysicalNames(mesh.physicalNames, 0, comm);
  local.physicalNames = std::move(mesh.physicalNames);

  // the counts of the ragged arrays follow from the kinds (and orders) of the cells, which are
  // distributed first
  std::vector<std::size_t> vertexCounts;
  std::vector<std::size_t> faceCounts;
  std::vector<std::size_t> highOrderCounts;
  if (rank == 0) {
    vertexCounts.resize(cells);
    faceCounts.resize(cells);
    highOrderCounts.resize(sizes[3] != 0 ? cells : 0);
    for (std::size_t cell = 0; cell < cells; ++cell) {
      const auto type = mesh.cellTypes[cell];
      vertexCounts[cell] = shapeOf(type).vertexCount;
      faceCounts[cell] = shapeOf(type).faceCount;
      if (sizes[3] != 0) {
        highOrderCounts[cell] =
            3 * (lagrangeNodeCount(type, mesh.orders[cell]) - vertexCounts[cell]);
      }
    }
  }

  scatterRows(mesh.cellTypes, local.cellTypes, cells, 1, comm);
  scatterRagged(
      mesh.connectivity, local.connectivity, cells,
      [&](std::size_t cell) { return vertexCounts[cell]; }, comm);
  scatterRows(mesh.groups, local.groups, cells, 1, comm);
  scatterRagged(
      mesh.boundaries, local.boundaries, cells, [&](std::size_t cell) { return faceCounts[cell]; },
      comm);
  if (sizes[3] != 0) {
    scatterRows(mesh.orders, local.orders, cells, 1, comm);
    scatterRagged(
        mesh.highOrderGeometry, local.highOrderGeometry, cells,
        [&](std::size_t cell) { return highOrderCounts[cell]; }, comm);
  }
  scatterRows(mesh.geometry, local.geometry, vertices, 3, comm);
  if (sizes[2] != 0) {
    scatterRows(mesh.identify, local.identify, vertices, 1, comm);
  }
  return local;
}

} // namespace puml
