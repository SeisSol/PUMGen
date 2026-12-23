// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#include "MeshSource.h"

#include <utility>

#ifdef USE_NETCDF
#include "NetCDFMesh.h"
#endif // USE_NETCDF
#ifdef USE_SCOREC
#include "ApfNative.h"
#endif // USE_SCOREC
#include "meshreader/GMSHReader.h"
#include "meshreader/ParallelGambitReader.h"
#include "utils/logger.h"

namespace {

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
    return {puml::readGambit(options.file, comm), nullptr};
  case MeshSource::Msh2:
    return {puml::readMsh2(options.file, comm), nullptr};
  case MeshSource::Msh4:
    return {puml::readMsh4(options.file, options.serialGmsh, comm), nullptr};
  case MeshSource::NetCdf:
#ifdef USE_NETCDF
    return {puml::readNetCdf(options.file, comm), nullptr};
#else
    logError() << "netCDF is not supported in this version";
    return {};
#endif
  case MeshSource::Apf:
#ifdef USE_SCOREC
    return {puml::readApf(options.file), nullptr};
#else
    logError() << "This version of PUMgen has been compiled without SCOREC. Hence, the APF format "
                  "is not available.";
    return {};
#endif
  case MeshSource::SimModSuite:
    return meshModel(options.simModSuite, options.file);
  }
  logError() << "Unknown source.";
  return {};
}
