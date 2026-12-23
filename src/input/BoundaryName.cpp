// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#include "BoundaryName.h"

#include <charconv>
#include <iomanip>
#include <sstream>
#include <system_error>

namespace {
const std::string Prefix = "BC";
} // namespace

std::string nameOfBoundaryCondition(int condition) {
  std::ostringstream name;
  name << Prefix << std::setw(9) << std::setfill('0') << condition;
  return name.str();
}

std::optional<int> boundaryConditionOfName(const std::string& name) {
  for (const auto& [known, condition] : NamedBoundaryConditions) {
    if (name == known) {
      return condition;
    }
  }
  if (name.compare(0, Prefix.size(), Prefix) == 0) {
    int condition = 0;
    const char* end = name.data() + name.size();
    const auto [last, error] = std::from_chars(name.data() + Prefix.size(), end, condition);
    if (error == std::errc() && last == end && condition >= 0) {
      return condition;
    }
  }
  return std::nullopt;
}
