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

/**
 * Reads a mesh of tetrahedra in the format for older versions of SeisSol, which stores the mesh in
 * partitions. Collective.
 */
puml::Mesh readNetCdfMesh(const std::string& meshFile, MPI_Comm comm);

#endif // PUMGEN_SRC_INPUT_NETCDFMESH_H_
