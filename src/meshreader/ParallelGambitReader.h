// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#ifndef PUMGEN_SRC_MESHREADER_PARALLELGAMBITREADER_H_
#define PUMGEN_SRC_MESHREADER_PARALLELGAMBITREADER_H_

#include <mpi.h>

#include <string>

#include "mesh/Mesh.h"

namespace puml {

/**
 * Reads a mesh of tetrahedra in the neutral format of Gambit. Rank 0 reads the file in pieces and
 * sends them to the ranks they belong to; hence, it never holds the whole mesh. Collective.
 */
Mesh readGambit(const std::string& file, MPI_Comm comm);

} // namespace puml

#endif // PUMGEN_SRC_MESHREADER_PARALLELGAMBITREADER_H_
