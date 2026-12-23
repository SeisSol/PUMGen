// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#include "MeshSummary.h"

#include <algorithm>
#include <array>

namespace puml {

MeshSummary summarize(const MeshData& mesh, MPI_Comm comm) {
  MeshSummary summary;

  std::array<std::uint64_t, 2> sizes{mesh.cellCount(), mesh.vertexCount()};
  MPI_Allreduce(MPI_IN_PLACE, sizes.data(), static_cast<int>(sizes.size()), MPI_UINT64_T, MPI_SUM,
                comm);
  summary.cells = sizes[0];
  summary.vertices = sizes[1];

  // for each kind of cells whether there are any, then the other properties
  std::array<int, CellShapes.size() + 2> found{};
  for (const auto type : mesh.cellTypes()) {
    found[static_cast<std::size_t>(&shapeOf(type) - CellShapes.data())] = 1;
  }
  found[CellShapes.size()] = mesh.orders().empty() ? 0 : 1;
  found[CellShapes.size() + 1] = mesh.hasIdentify() ? 1 : 0;
  MPI_Allreduce(MPI_IN_PLACE, found.data(), static_cast<int>(found.size()), MPI_INT, MPI_MAX, comm);
  std::size_t kinds = 0;
  for (std::size_t i = 0; i < CellShapes.size(); ++i) {
    if (found[i] != 0) {
      ++kinds;
      summary.shape = &CellShapes[i];
      summary.maxFaces = std::max(summary.maxFaces, CellShapes[i].faceCount);
    }
  }
  summary.mixed = kinds > 1;
  summary.highOrder = found[CellShapes.size()] != 0;
  summary.identify = found[CellShapes.size() + 1] != 0;
  return summary;
}

} // namespace puml
