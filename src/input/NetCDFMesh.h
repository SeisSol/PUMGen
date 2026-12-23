// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#ifndef PUMGEN_SRC_INPUT_NETCDFMESH_H_
#define PUMGEN_SRC_INPUT_NETCDFMESH_H_

#include <mpi.h>

#include <string>

#include "mesh/Mesh.h"

namespace puml {

/**
 * Reads a mesh of tetrahedra in the netCDF format of older versions of SeisSol, which stores the
 * mesh in partitions. The sides with a periodic boundary condition have to have a neighbor, whose
 * vertices are identified with theirs. Collective.
 */
Mesh readNetCdf(const std::string& file, MPI_Comm comm);

} // namespace puml

#endif // PUMGEN_SRC_INPUT_NETCDFMESH_H_
