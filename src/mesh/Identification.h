// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_MESH_IDENTIFICATION_H_
#define PUMGEN_SRC_MESH_IDENTIFICATION_H_

#include <mpi.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace puml {

/** Two vertices which are the same one in a periodic mesh */
using VertexPair = std::array<std::uint64_t, 2>;

/**
 * Joins the vertices of the pairs to classes, also over several pairs, and returns for every vertex
 * the smallest one of its class.
 */
std::vector<std::uint64_t> identifyVertices(const std::vector<VertexPair>& pairs,
                                            std::size_t vertexCount);

/**
 * The same for a distributed mesh, for the vertices of this rank, of which there are localCount. A
 * pair may have any vertices of the mesh, and any rank may give it. Collective.
 */
std::vector<std::uint64_t> identifyVertices(std::vector<VertexPair> pairs, std::size_t localCount,
                                            MPI_Comm comm);

} // namespace puml

#endif // PUMGEN_SRC_MESH_IDENTIFICATION_H_
