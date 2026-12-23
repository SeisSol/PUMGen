// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_MESHREADER_DISTRIBUTEDGMSHREADER_H_
#define PUMGEN_SRC_MESHREADER_DISTRIBUTEDGMSHREADER_H_

#include <mpi.h>

#include <string>

#include "mesh/Mesh.h"

namespace puml {

/**
 * Reads a binary MSH 4.1 file with all ranks: rank 0 only locates the data, every rank reads a
 * share of the nodes, cells and boundary faces, and the parts are sent to the ranks which own them
 * in the chunk distribution of getChunksize. The boundary conditions are matched in a distributed
 * table of the boundary faces; only faces whose vertices all lie on the surface mesh are looked up.
 * In a mesh with cells of higher order, the vertices are the nodes which are a vertex of a cell,
 * numbered in the order of the nodes, and every rank fetches the other nodes of its cells from the
 * ranks which read them. Collective.
 */
Mesh readBinaryMsh4(const std::string& file, MPI_Comm comm);

} // namespace puml

#endif // PUMGEN_SRC_MESHREADER_DISTRIBUTEDGMSHREADER_H_
