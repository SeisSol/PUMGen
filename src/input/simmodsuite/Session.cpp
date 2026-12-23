// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#include "Session.h"

#include <cstdlib>
#include <fstream>

#include "utils/logger.h"

namespace simmodsuite {

namespace {

void handleMessage(int type, const char* message) {
  switch (type) {
  case Sim_InfoMsg:
    // Show sim info messages as debug messages
    logDebug() << "SimModeler:" << message;
    break;
  case Sim_DebugMsg:
    // Ignore sim debug messages
    break;
  case Sim_WarningMsg:
  case Sim_ErrorMsg:
    // Use warning because error will abort the program
    logWarning() << "SimModeler:" << message;
    break;
  }
}

void handleProgress(const char* what, int level, int startVal, int endVal, int currentVal,
                    void* /*unused*/) {
  // the values which mark the start and the end of a task
  constexpr int Started = -2;
  constexpr int Finished = -1;

  if (PMU_rank() != 0) {
    return;
  }
  if (endVal != 0) {
    switch (currentVal) {
    case Started:
      logInfo() << "Progress:" << utils::nospace << what << ", 0/" << endVal;
      break;
    case Finished:
      logInfo() << "Progress:" << utils::nospace << what << ", done";
      break;
    default:
      logInfo() << "Progress:" << utils::nospace << what << ", " << currentVal << "/" << endVal;
      break;
    }
  } else if (currentVal == Started) {
    logInfo() << "Progress:" << what;
  }
  logDebug() << what << level << startVal << endVal << currentVal;
}

/**
 * SimModSuite takes nothing but files, and its message about others does not help much.
 */
void checkLicenseFile(const std::string& file) {
  if (std::ifstream(file).good()) {
    return;
  }
  const auto at = file.find('@');
  if (at != std::string::npos && file.find('/') == std::string::npos) {
    const auto host = "HOST " + file.substr(at + 1) + " ANY " + file.substr(0, at);
    logError() << utils::nospace << "SimModSuite takes a license file only. For the license server "
               << file << ", write one with the two lines " << host << " and \"ISV simmetrix\"";
  }
  logError() << "The license file" << file << "cannot be read";
}

#ifdef SIMMOD_RLM_LICENSE

/** What PUMGen needs to load a model of SimModeler and to mesh it in parallel */
constexpr const char* DefaultFeatures = "geomsim_core,geomsim_discrete,geomsim_discretemodeling,"
#ifdef PARASOLID
                                        "geomsim_parasolid,"
#endif
                                        "meshsim_surface,meshsim_volume,meshsim_parallelmeshing";

void takeLicense(const LicenseSettings& license) {
  std::string file = license.file;
  if (file.empty()) {
    // as set by the module of Spack
    const char* variable = std::getenv("SIM_LICENSE_FILE");
    file = variable == nullptr ? "" : variable;
  }
  if (!file.empty()) {
    checkLicenseFile(file);
  }
  const std::string features = license.features.empty() ? DefaultFeatures : license.features;
  logInfo() << "Checking out the license features" << features;
  SimLicense_start(features.c_str(), file.empty() ? nullptr : file.c_str());
}

#else

void takeLicense(const LicenseSettings& license) {
  if (!license.file.empty()) {
    checkLicenseFile(license.file);
  }
  if (!license.features.empty()) {
    logWarning() << "This version of PUMGen has been built for licenses without the license "
                    "manager RLM. Hence, the license features are not used.";
  }
  Sim_readLicenseFile(license.file.empty() ? nullptr : license.file.c_str());
}

#endif

} // namespace

Session::Session(const LicenseSettings& license, const std::string& logFile)
    : hasLog(!logFile.empty()) {
  during("starting", [&] {
    SimModel_start();
    SimPartitionedMesh_start(nullptr, nullptr);
    if (hasLog) {
      Sim_logOn(logFile.c_str());
    }
  });
  during("taking the license", [&] { takeLicense(license); });
  during("starting the mesh generation", [] {
    MS_init();
    SimDiscrete_start(0);
#ifdef PARASOLID
    SimParasolid_start(1);
#endif
    Sim_setMessageHandler(handleMessage);
  });
}

Session::~Session() {
  during("stopping", [&] {
#ifdef PARASOLID
    SimParasolid_stop(1);
#endif
    SimDiscrete_stop(0);
    MS_exit();
#ifndef SIMMOD_RLM_LICENSE
    Sim_unregisterAllKeys();
#endif
    if (hasLog) {
      Sim_logOff();
    }
#ifdef SIMMOD_RLM_LICENSE
    SimLicense_stop();
#endif
    SimPartitionedMesh_stop();
    SimModel_stop();
  });
}

Progress::Progress() : progress(Progress_new()) { Progress_setCallback(progress, handleProgress); }

Progress::~Progress() { Progress_delete(progress); }

} // namespace simmodsuite
