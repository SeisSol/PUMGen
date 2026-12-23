// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_INPUT_ANALYSISATTRIBUTES_H_
#define PUMGEN_SRC_INPUT_ANALYSISATTRIBUTES_H_

#include <vector>

#include "tinyxml2/tinyxml2.h"

/**
 * The boundary condition of a face of the model, which is given by its tag.
 */
struct FaceBoundary {
  int face;
  int condition;
};

/**
 * Reads the boundary conditions of a mesh attributes document: the faces in the elements
 * freeSurface, dynamicRupture and absorbing, and in boundaryCondition elements with any tag.
 */
std::vector<FaceBoundary> readFaceBoundaries(const tinyxml2::XMLDocument& doc);

#endif // PUMGEN_SRC_INPUT_ANALYSISATTRIBUTES_H_
