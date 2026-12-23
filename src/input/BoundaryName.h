// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_INPUT_BOUNDARYNAME_H_
#define PUMGEN_SRC_INPUT_BOUNDARYNAME_H_

#include <array>
#include <optional>
#include <string>
#include <utility>

/**
 * The boundary conditions of SeisSol which have a name in SimModeler and in mesh attributes files.
 */
inline constexpr std::array<std::pair<const char*, int>, 3> NamedBoundaryConditions{
    {{"freeSurface", 1}, {"dynamicRupture", 3}, {"absorbing", 5}}};

/**
 * The name of any boundary condition, e.g. BC000000065; the inverse of boundaryConditionOfName.
 */
std::string nameOfBoundaryCondition(int condition);

/**
 * The boundary condition with the given name: one of the above, or BC followed by its number.
 */
std::optional<int> boundaryConditionOfName(const std::string& name);

#endif // PUMGEN_SRC_INPUT_BOUNDARYNAME_H_
