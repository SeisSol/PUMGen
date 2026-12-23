// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#include "Cases.h"

#include <array>
#include <map>
#include <set>

#include "input/BoundaryName.h"
#include "utils/logger.h"

namespace simmodsuite {

namespace {

constexpr std::array<const char*, 4> EntityNames{"vertex", "edge", "face", "region"};
constexpr int FaceDimension = 2;
constexpr int RegionDimension = 3;

/** Sizes in units of the model, not relative to its extent */
constexpr int AbsoluteSize = 1;

pACase findCase(pGModel model, pAManager manager, const std::string& name) {
  pACase found = AMAN_findCase(manager, name.c_str());
  if (found == nullptr) {
    logError() << "The model has no case" << name;
  }
  AttCase_setModel(found, model);
  return found;
}

pGEntity findEntity(pGModel model, int dimension, int tag) {
  pGEntity entity = GM_entityByTag(model, dimension, tag);
  if (entity == nullptr) {
    logError() << "The model has no" << EntityNames[dimension] << "with the tag" << tag;
  }
  return entity;
}

pACase createAnalysisCase(pGModel model, const std::vector<FaceBoundary>& boundaries) {
  pAManager manager = AMAN_new();
  pACase analysis = AMAN_newCase(manager, "analysis", "", (pModel)model);

  // one attribute for every boundary condition, which is associated with all of its faces; the
  // attribute carries its value in the name of its image class, as those made in SimModeler do
  std::set<int> conditions;
  for (const auto& boundary : boundaries) {
    conditions.insert(boundary.condition);
  }
  std::map<int, pModelAssoc> associations;
  for (const int condition : conditions) {
    pAttInfoVoid attribute = AMAN_newAttInfoVoid(manager, "BC", "boundaryCondition");
    AttNode_setImageClass((pANode)attribute, nameOfBoundaryCondition(condition).c_str());
    AttCase_addNode(analysis, (pANode)attribute);
    associations.emplace(condition, AttCase_newModelAssoc(analysis, (pANode)attribute));
  }

  for (const auto& boundary : boundaries) {
    pGEntity face = findEntity(model, FaceDimension, boundary.face);
    if (boundary.condition != 0) {
      logInfo() << utils::nospace << "Boundary condition of face " << boundary.face << ": "
                << boundary.condition;
      AMA_addGEntity(associations.at(boundary.condition), face);
    }
  }
  return analysis;
}

void setSizes(pGModel model, pACase meshing, const MeshAttributes& attributes) {
  if (attributes.globalSize > 0) {
    logInfo() << "Global mesh size:" << attributes.globalSize;
    MS_setMeshSize(meshing, GM_domain(model), AbsoluteSize, attributes.globalSize, nullptr);
  }
  for (const auto& [dimension, tags, size] : attributes.sizes) {
    for (const int tag : tags) {
      pGEntity entity = findEntity(model, dimension, tag);
      logInfo() << utils::nospace << "Mesh size of " << EntityNames[dimension] << " " << tag << ": "
                << size;
      MS_setMeshSize(meshing, entity, AbsoluteSize, size, nullptr);
    }
  }
}

double velocityAwareSize(pSizeAttData data, void* meshSize) {
  std::array<double, 3> point{};
  if (SizeAttData_point(data, point.data()) == 0) {
    logError() << "SimModSuite asked for the mesh size without giving a point";
  }
  return static_cast<EasiMeshSize*>(meshSize)->getMeshSize(point);
}

void setVelocityAwareSize(pGModel model, pACase meshing, EasiMeshSize& meshSize) {
  logInfo() << "Enabling velocity aware meshing";
  MS_setSizeAttFunc(meshing, "setCustomMeshSize", velocityAwareSize, &meshSize);
  MS_setMeshSize(meshing, GM_domain(model), MS_userDefinedType | AbsoluteSize, 0,
                 "setCustomMeshSize");
}

void setShapes(pGModel model, pACase meshing, const MeshAttributes& attributes) {
  if (attributes.gradation > 0) {
    logInfo() << "Gradation rate:" << attributes.gradation;
    MS_setGlobalSizeGradationRate(meshing, attributes.gradation);
  }
  if (attributes.volumeAspectRatio > 0) {
    logInfo() << "Target equivolume aspect ratio:" << attributes.volumeAspectRatio;
    MS_setVolumeShapeMetric(meshing, GM_domain(model), ShapeMetricType_AspectRatio,
                            attributes.volumeAspectRatio);
  }
  if (attributes.surfaceAspectRatio > 0) {
    logInfo() << "Target equiarea aspect ratio:" << attributes.surfaceAspectRatio;
    setSurfaceAspectRatio(meshing, GM_domain(model), attributes.surfaceAspectRatio);
  }
}

void addCubes(pACase meshing, const MeshAttributes& attributes) {
  // SimModSuite does not take pointers to constants
  for (auto cube : attributes.cubes) {
    logInfo() << "Mesh size in a cube:" << cube.size;
    logInfo() << "Center" << cube.center << "half width" << cube.halfWidth << "half height"
              << cube.halfHeight << "half depth" << cube.halfDepth;
    MS_addCubeRefinement(meshing, cube.size, cube.center.data(), cube.halfWidth.data(),
                         cube.halfHeight.data(), cube.halfDepth.data());
  }
}

void setPropagation(pGModel model, pACase meshing, const MeshAttributes& attributes) {
  if (attributes.sizePropagationDistance <= 0) {
    return;
  }
  for (const int tag : attributes.sizePropagationFaces) {
    pGEntity face = findEntity(model, FaceDimension, tag);
    logInfo() << "Propagating the mesh size of face" << tag << "over the distance"
              << attributes.sizePropagationDistance << "with the scaling factor"
              << attributes.sizePropagationScalingFactor;
    setSizePropagation(meshing, face, attributes.sizePropagationDistance,
                       attributes.sizePropagationScalingFactor);
  }
}

void keepDiscreteMeshes(pGModel model, pACase meshing, const MeshAttributes& attributes) {
  for (const int tag : attributes.discreteMeshFaces) {
    pGEntity face = findEntity(model, FaceDimension, tag);
    logInfo() << utils::nospace << "Using the discrete mesh of face " << tag
              << ", no modification: " << attributes.discreteMeshNoModification;
    MS_useDiscreteGeometryMesh(meshing, face, attributes.discreteMeshNoModification);
  }
}

void excludeEntities(pGModel model, pACase meshing, int dimension, const std::vector<int>& tags) {
  for (const int tag : tags) {
    pGEntity entity = findEntity(model, dimension, tag);
    logInfo() << "No mesh for" << EntityNames[dimension] << tag;
    MS_setNoMesh(meshing, entity, 1);
  }
}

} // namespace

Cases casesOfModel(pGModel model, const std::string& meshingName, const std::string& analysisName) {
  logInfo() << "Extracting cases";
  pAManager manager = attributeManager(model);

  Cases cases{};
  cases.meshing = MS_newMeshCase(model);
  pACase meshing = findCase(model, manager, meshingName);
  AttCase_associate(meshing, nullptr);
  // The options are those of the surface and the volume mesher, e.g. for smoothing. They are not
  // passed on to the meshers, which hence keep their defaults.
  MeshingOptions options;
  MS_processSimModelerMeshingAtts(meshing, cases.meshing, &options);
  AttCase_setModel(cases.meshing, model);

  cases.analysis = findCase(model, manager, analysisName);
  forEachItem<pANode>(AttNode_children(cases.analysis),
                      [&](pANode child) { AttCase_setModel(static_cast<pACase>(child), model); });
  return cases;
}

Cases casesFromAttributes(pGModel model, const MeshAttributes& attributes,
                          const std::vector<FaceBoundary>& boundaries, EasiMeshSize* meshSize) {
  logInfo() << "Setting cases";
  Cases cases{};
  cases.analysis = createAnalysisCase(model, boundaries);

  cases.meshing = MS_newMeshCase(model);
  setSizes(model, cases.meshing, attributes);
  if (meshSize != nullptr) {
    setVelocityAwareSize(model, cases.meshing, *meshSize);
  }
  setShapes(model, cases.meshing, attributes);
  addCubes(cases.meshing, attributes);
  setPropagation(model, cases.meshing, attributes);
  keepDiscreteMeshes(model, cases.meshing, attributes);
  excludeEntities(model, cases.meshing, FaceDimension, attributes.facesWithoutMesh);
  excludeEntities(model, cases.meshing, RegionDimension, attributes.regionsWithoutMesh);
  if (attributes.elementOrder != 1) {
    logInfo() << "Element order:" << attributes.elementOrder;
    setElementOrder(cases.meshing, attributes.elementOrder);
  }
  return cases;
}

} // namespace simmodsuite
