// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#include <mpi.h>

#include <string>
#include <vector>

#include "Options.h"
#include "helper/InsphereCalculator.h"
#include "input/MeshSource.h"
#include "mesh/CellVertices.h"
#include "mesh/MeshCheck.h"
#include "mesh/MeshSummary.h"
#include "output/PumlFile.h"
#include "output/Xdmf.h"
#include "utils/args.h"
#include "utils/logger.h"

#ifdef USE_EASI
#include "sizing/VelocityCheck.h"
#endif

namespace {

void describe(const puml::hdf5::StorageSettings& storage) {
  using Filter = puml::hdf5::StorageSettings::Filter;
  if (storage.compactIntegers) {
    logInfo() << "Using compact integer types.";
  }
  if (storage.filter == Filter::None) {
    logInfo() << "No filtering enabled (contiguous storage)";
    return;
  }
  logInfo() << "Using filtering. Chunksize:" << storage.filterChunkSize;
  if (storage.filter == Filter::ScaleOffset) {
    logInfo() << "Compression: scale-offset compression for integers (disabled for floats)";
  } else {
    logInfo() << "Compression: deflate, strength" << storage.deflateStrength
              << "(note: this requires HDF5 to be compiled with GZIP support; this applies "
                 "to SeisSol as well)";
  }
}

void describe(const puml::MeshSummary& summary) {
  logInfo() << "Cells:" << (summary.mixed ? "mixed" : summary.shape->name)
            << (summary.highOrder ? "(some of higher order)" : "");
  logInfo() << "Total cell count:" << summary.cells;
  logInfo() << "Total vertex count:" << summary.vertices;
  logInfo() << "Vertex identification:" << static_cast<int>(summary.identify);
}

void checkVelocity([[maybe_unused]] const std::string& settingsFile,
                   [[maybe_unused]] const puml::CellVertices& cells,
                   [[maybe_unused]] const std::vector<int>& groups,
                   [[maybe_unused]] MPI_Comm comm) {
#ifdef USE_EASI
  checkVelocityAwareMeshSize(settingsFile, cells, groups, comm);
#else
  logError() << "PUMGen has been compiled without easi, which --velocity-check needs. Configure it "
                "with -DEASI=ON to use the option.";
#endif
}

/**
 * Looks for what is wrong with the mesh, and ends the program if SeisSol could not use it unless it
 * is to be written all the same. Collective.
 */
void check(const puml::Mesh& mesh, const puml::CellVertices& cells, MeshCheck wanted,
           MPI_Comm comm) {
  if (wanted == MeshCheck::Off) {
    return;
  }
  const bool usable = puml::reportMeshCheck(puml::checkMesh(mesh, cells, comm));
  if (!usable && wanted == MeshCheck::Error) {
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    if (rank == 0) {
      logError() << "The mesh has not been written, because of these defects. "
                    "--mesh-check=warning writes it all the same.";
    }
    // the others only wait for the end
    MPI_Barrier(comm);
  }
}

/**
 * Reads the mesh and writes it in the format PUML. Collective.
 */
void convert(const Options& options, MPI_Comm comm) {
  int rank = 0;
  MPI_Comm_rank(comm, &rank);
  describe(options.output.storage);

  const auto input = readMesh(options.input, comm);
  const auto& mesh = input.mesh;
  logInfo() << "Parsed mesh successfully, writing output...";
  const auto summary = puml::summarize(mesh, comm);
  describe(summary);

  puml::checkVertexNumbers(mesh, comm);
  {
    const puml::CellVertices cells(mesh, comm);
    logInfo() << "Minimum insphere found:" << smallestInsphere(cells, comm);
    check(mesh, cells, options.meshCheck, comm);
    if (options.velocityCheck.has_value()) {
      checkVelocity(*options.velocityCheck, cells, mesh.groups, comm);
    }
  }

  const auto layout = puml::writePumlFile(mesh, summary, options.output, comm);
  if (!summary.mixed && rank == 0) {
    logInfo() << "Writing XDMF file";
    puml::writeXdmf(options.output.file, summary, layout);
  }
}

} // namespace

int main(int argc, char* argv[]) {
  int threadSupport = MPI_THREAD_SINGLE;
  MPI_Init_thread(&argc, &argv, MPI_THREAD_MULTIPLE, &threadSupport);
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  utils::Logger::setRank(rank);

  Options options;
  const auto parsed = parseOptions(argc, argv, rank == 0, options);
  if (parsed == utils::Args::Success) {
    convert(options, MPI_COMM_WORLD);
    logInfo() << "Finished successfully";
  }

  MPI_Finalize();
  return parsed == utils::Args::Error ? 1 : 0;
}
