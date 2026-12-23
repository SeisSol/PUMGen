// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause

#ifndef PUMGEN_SRC_INPUT_SIMMODSUITE_CASES_H_
#define PUMGEN_SRC_INPUT_SIMMODSUITE_CASES_H_

#include <string>
#include <vector>

#include "Api.h"
#include "input/AnalysisAttributes.h"
#include "input/EasiMeshSize.h"
#include "input/MeshAttributes.h"

namespace simmodsuite {

/**
 * The attributes of a model which describe its mesh.
 */
struct Cases {
  /** How to mesh the model */
  pACase meshing;
  /** The boundary conditions */
  pACase analysis;
};

/**
 * Takes the cases with the given names, which come with the model from SimModeler.
 */
Cases casesOfModel(pGModel model, const std::string& meshingName, const std::string& analysisName);

/**
 * Creates the cases from the contents of a mesh attributes file. If a velocity-aware mesh size is
 * given, it has to outlive the generation of the mesh.
 */
Cases casesFromAttributes(pGModel model, const MeshAttributes& attributes,
                          const std::vector<FaceBoundary>& boundaries, EasiMeshSize* meshSize);

} // namespace simmodsuite

#endif // PUMGEN_SRC_INPUT_SIMMODSUITE_CASES_H_
