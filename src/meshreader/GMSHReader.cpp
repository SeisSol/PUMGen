// SPDX-FileCopyrightText: 2020 SeisSol Group
// SPDX-FileCopyrightText: 2020 Ludwig-Maximilians-Universität München
//
// SPDX-License-Identifier: BSD-3-Clause
#include "GMSHReader.h"

#include <utility>

#include "DistributedGMSHReader.h"
#include "GMSH2Parser.h"
#include "GMSH4Parser.h"
#include "GMSHBuilder.h"
#include "Msh4Index.h"
#include "mesh/DistributeMesh.h"
#include "utils/logger.h"

namespace puml {

namespace {

/**
 * Reads an MSH file with rank 0 and distributes the mesh.
 */
template <typename Parser> Mesh readWithOneRank(const std::string& file, MPI_Comm comm) {
  int rank = 0;
  MPI_Comm_rank(comm, &rank);
  Mesh mesh;
  if (rank == 0) {
    GMSHBuilder builder;
    Parser parser(&builder);
    if (!parser.parseFile(file)) {
      logError() << file.c_str() << std::endl << parser.getErrorMessage();
    }
    builder.postprocess();
    if (builder.hasHighOrder()) {
      logInfo() << "The mesh has cells of higher order; the vertices of the cells become the "
                   "vertices of the mesh";
    }
    mesh = prepareMesh(builder);
  }
  return distributeMesh(std::move(mesh), comm);
}

} // namespace

Mesh readMsh2(const std::string& file, MPI_Comm comm) {
  logInfo() << "Using GMSH mesh format 2 (msh2) mesh";
  return readWithOneRank<GMSH2Parser>(file, comm);
}

Mesh readMsh4(const std::string& file, bool serial, MPI_Comm comm) {
  int rank = 0;
  MPI_Comm_rank(comm, &rank);
  int byAllRanks = 0;
  if (rank == 0 && !serial && isBinaryMsh4(file)) {
    byAllRanks = 1;
  }
  MPI_Bcast(&byAllRanks, 1, MPI_INT, 0, comm);
  if (byAllRanks == 1) {
    logInfo() << "Using GMSH mesh format 4 (msh4) mesh, binary, read by all ranks";
    return readBinaryMsh4(file, comm);
  }
  logInfo() << "Using GMSH mesh format 4 (msh4) mesh";
  return readWithOneRank<GMSH4Parser>(file, comm);
}

} // namespace puml
