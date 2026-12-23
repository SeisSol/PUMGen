// SPDX-FileCopyrightText: 2020 SeisSol Group
// SPDX-FileCopyrightText: 2020 Ludwig-Maximilians-Universität München
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_MESHREADER_GMSHREADER_H_
#define PUMGEN_SRC_MESHREADER_GMSHREADER_H_

#include <mpi.h>

#include <string>

#include "mesh/Mesh.h"

namespace puml {

/**
 * Reads an MSH 2 file with rank 0, which distributes the mesh. Collective.
 */
Mesh readMsh2(const std::string& file, MPI_Comm comm);

/**
 * Reads an MSH 4 file: a binary one with all ranks, unless serial is set, and any other as an MSH 2
 * file. Collective.
 */
Mesh readMsh4(const std::string& file, bool serial, MPI_Comm comm);

} // namespace puml

#endif // PUMGEN_SRC_MESHREADER_GMSHREADER_H_
