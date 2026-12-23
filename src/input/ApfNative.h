// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#ifndef PUMGEN_SRC_INPUT_APFNATIVE_H_
#define PUMGEN_SRC_INPUT_APFNATIVE_H_

#include <string>

#include "mesh/Mesh.h"

namespace puml {

/**
 * Reads a mesh of tetrahedra in the format of PUMI/APF (.smb), which has to consist of one part per
 * rank. The groups are in the tag "group" of its cells, the boundary conditions in the tag
 * "boundary condition" of its faces; the periodic boundaries are given by the matches of its
 * vertices. Collective among all ranks.
 */
Mesh readApf(const std::string& file);

} // namespace puml

#endif // PUMGEN_SRC_INPUT_APFNATIVE_H_
