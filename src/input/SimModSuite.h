// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>
// SPDX-FileContributor: David Schneller <david.schneller@tum.de>

#ifndef PUMGEN_SRC_INPUT_SIMMODSUITE_H_
#define PUMGEN_SRC_INPUT_SIMMODSUITE_H_

#include <memory>
#include <string>
#include <utility>

#include "mesh/Mesh.h"

struct SimModSuiteOptions {
  /** The model of SimModeler (.smd) */
  std::string model;
  /** The Parasolid part of the model; if empty, the file SimModeler places beside the model */
  std::string cad;

  /** If empty, SimModSuite looks for a license itself */
  std::string licenseFile;
  /** The features of the license to use; if empty, all PUMgen needs */
  std::string licenseFeatures;

  /** The names of the cases in the model which describe the mesh and the boundary conditions */
  std::string meshCase = "mesh";
  std::string analysisCase = "analysis";
  /** A mesh attributes file (XML), which replaces both cases if given */
  std::string attributesFile;

  /** How strictly the volume mesher keeps to the mesh sizes (0 to 2) */
  int enforceSize = 0;
  bool analyseAspectRatio = false;
  /** Where SimModSuite writes its log; it writes none if empty */
  std::string logFile;
};

/**
 * Meshes a model of SimModeler with SimModSuite.
 *
 * SimModSuite runs as long as the object exists. Hence, there can be only one at a time.
 */
class SimModSuite {
  public:
  explicit SimModSuite(const SimModSuiteOptions& options);
  ~SimModSuite();
  SimModSuite(const SimModSuite&) = delete;
  SimModSuite& operator=(const SimModSuite&) = delete;

  /** The part of the mesh this rank holds; possible only once */
  [[nodiscard]] puml::Mesh takeMesh() { return std::move(mesh); }

  private:
  struct Suite;
  std::unique_ptr<Suite> suite;
  puml::Mesh mesh;
};

#endif // PUMGEN_SRC_INPUT_SIMMODSUITE_H_
