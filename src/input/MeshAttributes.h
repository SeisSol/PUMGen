// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_INPUT_MESHATTRIBUTES_H_
#define PUMGEN_SRC_INPUT_MESHATTRIBUTES_H_

#include <array>
#include <vector>

#include "sizing/VelocityAwareSettings.h"
#include "tinyxml2/tinyxml2.h"

/**
 * How to mesh a model, as given in a mesh attributes file (XML) instead of a meshing case of
 * SimModeler. Vertices, edges, faces and regions of the model are given by their tags.
 */
struct MeshAttributes {
  enum class SmoothingType { Laplacian = 0, Gradient = 1 };

  /** The mesh size on entities of one dimension: vertices (0), edges, faces or regions (3) */
  struct EntitySize {
    int dimension;
    std::vector<int> tags;
    double size;
  };

  struct Cube {
    double size = 0;
    std::array<double, 3> center{};
    std::array<double, 3> halfWidth{};
    std::array<double, 3> halfHeight{};
    std::array<double, 3> halfDepth{};
  };

  int surfaceSmoothingLevel = 2;
  SmoothingType surfaceSmoothingType = SmoothingType::Gradient;
  double surfaceFaceRotationLimit = 5.0;
  int surfaceSnap = 0;
  int volumeSmoothingLevel = 1;
  SmoothingType volumeSmoothingType = SmoothingType::Gradient;
  int volumeOptimization = 1;

  // not set if 0
  double globalSize = 0;
  double gradation = 0;
  double volumeAspectRatio = 0;
  double surfaceAspectRatio = 0;

  /** 2 for cells with a node on every edge, which follow curved faces of the model */
  int elementOrder = 1;

  std::vector<EntitySize> sizes;
  std::vector<Cube> cubes;

  std::vector<int> sizePropagationFaces;
  double sizePropagationDistance = 0;
  double sizePropagationScalingFactor = 1;

  /** The faces which keep the mesh of a discrete model */
  std::vector<int> discreteMeshFaces;
  int discreteMeshNoModification = 0;

  std::vector<int> facesWithoutMesh;
  std::vector<int> regionsWithoutMesh;

  VelocityAwareRefinementSettings velocityAwareRefinement;
};

/**
 * Reads the mesh attributes of a document; what it does not hold keeps its default.
 */
MeshAttributes readMeshAttributes(const tinyxml2::XMLDocument& doc);

#endif // PUMGEN_SRC_INPUT_MESHATTRIBUTES_H_
