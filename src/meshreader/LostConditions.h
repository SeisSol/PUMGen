// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_MESHREADER_LOSTCONDITIONS_H_
#define PUMGEN_SRC_MESHREADER_LOSTCONDITIONS_H_

#include "mesh/ConditionCounts.h"

namespace puml {

/**
 * Warns if faces of the surface mesh of gmsh belong to no cell, as their boundary conditions do not
 * get into the mesh then; e.g. those of a fault which has been meshed without the volume around it.
 *
 * @param conditions The boundary conditions of these faces
 */
void warnOfLostConditions(ConditionCounts conditions);

} // namespace puml

#endif // PUMGEN_SRC_MESHREADER_LOSTCONDITIONS_H_
