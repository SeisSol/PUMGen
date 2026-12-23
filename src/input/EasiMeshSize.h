// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_INPUT_EASIMESHSIZE_H_
#define PUMGEN_SRC_INPUT_EASIMESHSIZE_H_

#include <array>
#include <optional>
#include <vector>

#include "simmodsuite/Api.h"
#include "sizing/VelocityAwareMeshSize.h"

/**
 * Velocity-aware mesh size for SimModSuite, which asks for one point at a time.
 */
class EasiMeshSize {
  public:
  /** The group of the first region in the easi file; in the mesh, it is 0 */
  static constexpr int FirstGroup = 1;

  /**
   * The group of a region in the easi file is its place among the given regions, from FirstGroup
   * on.
   */
  EasiMeshSize(const VelocityAwareRefinementSettings& refinementSettings,
               std::vector<pGRegion> regions);

  double getMeshSize(const std::array<double, 3>& point);

  private:
  /** The group of the region the point lies in, if there is one */
  std::optional<int> findGroup(std::array<double, 3> point) const;

  VelocityAwareMeshSize meshSize;
  std::vector<pGRegion> regions;
};

#endif // PUMGEN_SRC_INPUT_EASIMESHSIZE_H_
