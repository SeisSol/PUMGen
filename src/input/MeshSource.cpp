// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#include "MeshSource.h"

#include "SerialMeshFile.h"
#ifdef USE_NETCDF
#include "NetCDFMesh.h"
#endif // USE_NETCDF
#ifdef USE_SCOREC
#include "ApfNative.h"
#endif // USE_SCOREC
#include "meshreader/DistributedGMSHReader.h"
#include "meshreader/GMSH2Parser.h"
#include "meshreader/GMSH4Parser.h"
#include "meshreader/Msh4Index.h"
#include "meshreader/ParallelGMSHReader.h"
#include "meshreader/ParallelGambitReader.h"
#include "utils/logger.h"

namespace {

std::unique_ptr<MeshData> readMsh4(const MeshSourceOptions& options, MPI_Comm comm) {
  int rank = 0;
  MPI_Comm_rank(comm, &rank);
  int distributed = 0;
  if (rank == 0 && !options.serialGmsh && puml::isBinaryMsh4(options.file)) {
    distributed = 1;
  }
  MPI_Bcast(&distributed, 1, MPI_INT, 0, comm);
  if (distributed == 1) {
    logInfo() << "Using GMSH mesh format 4 (msh4) mesh, binary, read by all ranks";
    return std::make_unique<SerialMeshFile<puml::DistributedGMSHReader>>(options.file.c_str(),
                                                                         comm);
  }
  logInfo() << "Using GMSH mesh format 4 (msh4) mesh";
  return std::make_unique<SerialMeshFile<puml::ParallelGMSHReader<puml::GMSH4Parser>>>(
      options.file.c_str(), comm);
}

std::unique_ptr<MeshData> readNetCdf([[maybe_unused]] const std::string& file,
                                     [[maybe_unused]] MPI_Comm comm) {
#ifdef USE_NETCDF
  logInfo() << "Using netCDF mesh";
  return std::make_unique<NetCDFMesh>(file.c_str(), comm);
#else
  logError() << "netCDF is not supported in this version";
  return nullptr;
#endif
}

std::unique_ptr<MeshData> readApf([[maybe_unused]] const std::string& file) {
  logInfo() << "Using APF native format";
#ifdef USE_SCOREC
  return std::make_unique<ApfNative>(file);
#else
  logError() << "This version of PUMgen has been compiled without SCOREC. Hence, the APF format is "
                "not available.";
  return nullptr;
#endif
}

std::unique_ptr<MeshData> meshModel([[maybe_unused]] SimModSuiteOptions options,
                                    [[maybe_unused]] const std::string& model) {
#ifdef USE_SIMMOD
  logInfo() << "Using SimModSuite";
  options.model = model;
  return std::make_unique<SimModSuite>(options);
#else
  logError() << "SimModSuite is not supported in this version.";
  return nullptr;
#endif
}

} // namespace

std::unique_ptr<MeshData> readMesh(const MeshSourceOptions& options, MPI_Comm comm) {
  switch (options.source) {
  case MeshSource::Gambit:
    logInfo() << "Using Gambit mesh";
    return std::make_unique<SerialMeshFile<puml::ParallelGambitReader>>(options.file.c_str(), comm);
  case MeshSource::Msh2:
    logInfo() << "Using GMSH mesh format 2 (msh2) mesh";
    return std::make_unique<SerialMeshFile<puml::ParallelGMSHReader<puml::GMSH2Parser>>>(
        options.file.c_str(), comm);
  case MeshSource::Msh4:
    return readMsh4(options, comm);
  case MeshSource::NetCdf:
    return readNetCdf(options.file, comm);
  case MeshSource::Apf:
    return readApf(options.file);
  case MeshSource::SimModSuite:
    return meshModel(options.simModSuite, options.file);
  }
  logError() << "Unknown source.";
  return nullptr;
}
