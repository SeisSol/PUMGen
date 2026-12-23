// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_MESH_MESHSUMMARY_H_
#define PUMGEN_SRC_MESH_MESHSUMMARY_H_

#include <mpi.h>

#include <cstddef>
#include <cstdint>

#include "CellType.h"
#include "input/MeshData.h"

namespace puml {

/**
 * What the whole mesh holds, on all ranks together.
 */
struct MeshSummary {
  std::uint64_t cells = 0;
  std::uint64_t vertices = 0;
  /** Whether there are several kinds of cells */
  bool mixed = false;
  /** The shape of all cells if they are of the same kind */
  const CellShape* shape = &CellShapes[0];
  /** The largest number of faces of a cell */
  std::size_t maxFaces = 0;
  /** Whether there are cells of an order higher than one */
  bool highOrder = false;
  /** Whether vertices are identified with others, as in periodic meshes */
  bool identify = false;
};

/** Sums up a distributed mesh. Collective. */
MeshSummary summarize(const MeshData& mesh, MPI_Comm comm);

} // namespace puml

#endif // PUMGEN_SRC_MESH_MESHSUMMARY_H_
