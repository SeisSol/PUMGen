// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#include "EasiMeshSize.h"

#include <cstddef>
#include <limits>
#include <optional>
#include <utility>

EasiMeshSize::EasiMeshSize(const VelocityAwareRefinementSettings& refinementSettings,
                           std::vector<pGRegion> regions)
    : meshSize(refinementSettings), regions(std::move(regions)) {}

std::optional<int> EasiMeshSize::findGroup(std::array<double, 3> point) const {
  // GR_containsPoint can be expensive for large geometry,
  // therefore we bypass it the simple case of one region
  if (regions.size() == 1) {
    return FirstGroup;
  }
  for (std::size_t i = 0; i < regions.size(); ++i) {
    // Note: Does not work on discrete regions!
    if (GR_containsPoint(regions[i], point.data()) > 0) {
      return FirstGroup + static_cast<int>(i);
    }
  }
  return std::nullopt;
}

double EasiMeshSize::getMeshSize(const std::array<double, 3>& point) {
  constexpr double DefaultMeshSize = std::numeric_limits<double>::max();
  const auto [targetedFrequency, bypassFindRegionAndUseGroup] =
      meshSize.targetedFrequencyAndGroup(point);
  if (targetedFrequency == 0.0) {
    return DefaultMeshSize;
  }

  const auto group =
      bypassFindRegionAndUseGroup.has_value() ? bypassFindRegionAndUseGroup : findGroup(point);
  // This means the point is slightly outside the geometry
  if (!group.has_value()) {
    return DefaultMeshSize;
  }

  return meshSize.meshSizes({point}, {*group}, {targetedFrequency})[0];
}
