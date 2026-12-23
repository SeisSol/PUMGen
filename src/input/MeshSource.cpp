// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#include "MeshSource.h"

#include <utility>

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

puml::Mesh readMsh4(const MeshSourceOptions& options, MPI_Comm comm) {
  int rank = 0;
  MPI_Comm_rank(comm, &rank);
  int distributed = 0;
  if (rank == 0 && !options.serialGmsh && puml::isBinaryMsh4(options.file)) {
    distributed = 1;
  }
  MPI_Bcast(&distributed, 1, MPI_INT, 0, comm);
  if (distributed == 1) {
    logInfo() << "Using GMSH mesh format 4 (msh4) mesh, binary, read by all ranks";
    return readMeshFile<puml::DistributedGMSHReader>(options.file, comm);
  }
  logInfo() << "Using GMSH mesh format 4 (msh4) mesh";
  return readMeshFile<puml::ParallelGMSHReader<puml::GMSH4Parser>>(options.file, comm);
}

puml::Mesh readNetCdf([[maybe_unused]] const std::string& file, [[maybe_unused]] MPI_Comm comm) {
#ifdef USE_NETCDF
  logInfo() << "Using netCDF mesh";
  return readNetCdfMesh(file, comm);
#else
  logError() << "netCDF is not supported in this version";
  return {};
#endif
}

puml::Mesh readApf([[maybe_unused]] const std::string& file) {
  logInfo() << "Using APF native format";
#ifdef USE_SCOREC
  return readApfMesh(file);
#else
  logError() << "This version of PUMgen has been compiled without SCOREC. Hence, the APF format is "
                "not available.";
  return {};
#endif
}

MeshInput meshModel([[maybe_unused]] SimModSuiteOptions options,
                    [[maybe_unused]] const std::string& model) {
#ifdef USE_SIMMOD
  logInfo() << "Using SimModSuite";
  options.model = model;
  auto suite = std::make_shared<SimModSuite>(options);
  auto mesh = suite->takeMesh();
  return {std::move(mesh), std::move(suite)};
#else
  logError() << "SimModSuite is not supported in this version.";
  return {};
#endif
}

} // namespace

MeshInput readMesh(const MeshSourceOptions& options, MPI_Comm comm) {
  switch (options.source) {
  case MeshSource::Gambit:
    logInfo() << "Using Gambit mesh";
    return {readMeshFile<puml::ParallelGambitReader>(options.file, comm), nullptr};
  case MeshSource::Msh2:
    logInfo() << "Using GMSH mesh format 2 (msh2) mesh";
    return {readMeshFile<puml::ParallelGMSHReader<puml::GMSH2Parser>>(options.file, comm), nullptr};
  case MeshSource::Msh4:
    return {readMsh4(options, comm), nullptr};
  case MeshSource::NetCdf:
    return {readNetCdf(options.file, comm), nullptr};
  case MeshSource::Apf:
    return {readApf(options.file), nullptr};
  case MeshSource::SimModSuite:
    return meshModel(options.simModSuite, options.file);
  }
  logError() << "Unknown source.";
  return {};
}
