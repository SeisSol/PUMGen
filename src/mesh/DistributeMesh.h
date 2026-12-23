// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_MESH_DISTRIBUTEMESH_H_
#define PUMGEN_SRC_MESH_DISTRIBUTEMESH_H_

#include <mpi.h>

#include "Mesh.h"

namespace puml {

/**
 * Sends every rank its part of the mesh rank 0 holds: the chunks of getChunksize of the cells and
 * of the vertices. Collective.
 */
Mesh distributeMesh(Mesh&& mesh, MPI_Comm comm);

} // namespace puml

#endif // PUMGEN_SRC_MESH_DISTRIBUTEMESH_H_
