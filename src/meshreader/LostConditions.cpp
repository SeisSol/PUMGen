// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#include "LostConditions.h"

#include <string>

#include "utils/logger.h"

namespace puml {

void warnOfLostConditions(ConditionCounts conditions) {
  // without a boundary condition, there is nothing to lose
  conditions.erase(0);
  if (!conditions.empty()) {
    const auto text = "Some faces of the surface mesh belong to no cell; hence, their boundary "
                      "conditions are lost: " +
                      describe(conditions) +
                      ". A surface inside of a volume has to be embedded in it (Surface{...} In "
                      "Volume{...}) or divide it (BooleanFragments).";
    logWarning() << text.c_str();
  }
}

} // namespace puml
