// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#ifndef PUMGEN_SRC_INPUT_SERIALMESHFILE_H_
#define PUMGEN_SRC_INPUT_SERIALMESHFILE_H_

#include <mpi.h>

#include <string>

#include "helper/Distributor.h"
#include "mesh/Mesh.h"
#include "utils/logger.h"

/**
 * Reads a mesh from a file. A reader either hands over the part of the mesh of this rank
 * (ProvidesMesh), or it fills the arrays of a tetrahedral mesh. Collective.
 */
template <typename Reader> puml::Mesh readMeshFile(const std::string& file, MPI_Comm comm) {
  Reader reader(comm);
  reader.open(file.c_str());
  if constexpr (Reader::ProvidesMesh) {
    return reader.read();
  } else {
    int rank = 0;
    int size = 1;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);
    auto mesh = puml::tetrahedra(getChunksize(reader.nElements(), rank, size),
                                 getChunksize(reader.nVertices(), rank, size));

    logInfo() << "Read vertex coordinates";
    reader.readVertices(mesh.geometry.data());

    logInfo() << "Read cell vertices";
    reader.readElements(mesh.connectivity.data());

    logInfo() << "Read cell groups";
    reader.readGroups(mesh.groups.data());

    logInfo() << "Read boundary conditions";
    reader.readBoundaries(mesh.boundaries.data());
    return mesh;
  }
}

#endif // PUMGEN_SRC_INPUT_SERIALMESHFILE_H_
