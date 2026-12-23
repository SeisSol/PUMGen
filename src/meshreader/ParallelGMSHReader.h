// SPDX-FileCopyrightText: 2020 SeisSol Group
// SPDX-FileCopyrightText: 2020 Ludwig-Maximilians-Universität München
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_MESHREADER_PARALLELGMSHREADER_H_
#define PUMGEN_SRC_MESHREADER_PARALLELGMSHREADER_H_

#include <mpi.h>

#include <utility>

#include "GMSHBuilder.h"
#include "mesh/Mesh.h"
#include "utils/logger.h"

namespace puml {

/**
 * Reads an MSH file on rank 0 with the parser P and distributes the mesh.
 */
template <typename P> class ParallelGMSHReader {
  public:
  constexpr static bool ProvidesMesh = true;

  explicit ParallelGMSHReader(MPI_Comm comm = MPI_COMM_WORLD) : comm(comm) {}

  void open(const char* meshFile) {
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    if (rank == 0) {
      GMSHBuilder builder;
      P parser(&builder);
      if (!parser.parseFile(meshFile)) {
        logError() << meshFile << std::endl << parser.getErrorMessage();
      }
      builder.postprocess();
      if (builder.hasHighOrder()) {
        logInfo() << "The mesh has cells of higher order; the vertices of the cells become the "
                     "vertices of the mesh";
      }
      mesh = prepareMesh(builder);
    }
  }

  /**
   * The part of the mesh of this rank. Collective, and possible only once.
   */
  Mesh read() { return distributeMesh(std::move(mesh), comm); }

  private:
  MPI_Comm comm;
  /** The whole mesh on rank 0 */
  Mesh mesh;
};

} // namespace puml

#endif // PUMGEN_SRC_MESHREADER_PARALLELGMSHREADER_H_
