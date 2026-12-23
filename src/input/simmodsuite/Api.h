// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#ifndef PUMGEN_SRC_INPUT_SIMMODSUITE_API_H_
#define PUMGEN_SRC_INPUT_SIMMODSUITE_API_H_

/**
 * The headers of SimModSuite, all places where its versions differ, and helpers for its lists and
 * iterators. CMakeLists.txt defines the macros which tell the versions apart: BEFORE_SIM_<version>,
 * SIMMOD_RLM_LICENSE and SIMMOD_MESH_ORDER.
 */

#include <mpi.h>

#include <string>
#include <utility>
#include <vector>

#include <MeshSim.h>
#include <SimDiscrete.h>
#ifdef BEFORE_SIM_18
#include <SimError.h>
#include <SimErrorCodes.h>
#include <SimMeshingErrorCodes.h>
#else
#include <SimInfo.h>
#include <SimInfoCodes.h>
#include <SimMeshingInfoCodes.h>
#endif
#include <SimModel.h>
#include <SimModelerUtil.h>
#ifdef PARASOLID
#include <SimParasolidKrnl.h>
#endif
#include <SimPartitionedMesh.h>

#include <SimDisplay.h>
#include <SimMeshTools.h>
#ifdef SIMMOD_RLM_LICENSE
#include <SimLicense.h>
#endif

#include "utils/logger.h"

namespace simmodsuite {

/** What SimModSuite throws, and lists if a model is not valid */
#ifdef BEFORE_SIM_18
using Problem = pSimError;
#else
using Problem = pSimInfo;
#endif

inline std::string describe(Problem problem) {
#ifdef BEFORE_SIM_18
  const char* text = SimError_toString(problem);
  const int code = SimError_code(problem);
#else
  const char* text = SimInfo_toString(problem);
  const int code = SimInfo_code(problem);
#endif
  return std::string(text == nullptr ? "" : text) + " (code " + std::to_string(code) + ")";
}

/**
 * Runs one step of the work, which is given as "doing something". If SimModSuite throws, the
 * program ends right there with a message instead of without one; the hint is added to it.
 */
template <typename Function>
auto during(const std::string& step, Function&& function, const std::string& hint = "") {
  try {
    return std::forward<Function>(function)();
  } catch (Problem problem) {
    const auto message = "SimModSuite failed while " + step + ": " + describe(problem) + hint;
    logError() << message.c_str();
    throw;
  }
}

inline pAManager attributeManager(pGModel model) {
#ifdef BEFORE_SIM_2024
  return GM_attManager(model);
#else
  return GM_attManager(model, false);
#endif
}

inline void setSmoothingLevel(pVolumeMesher mesher, int level) {
#ifdef BEFORE_SIM_2024
  VolumeMesher_setSmoothing(mesher, level);
#else
  VolumeMesher_setSmoothLevel(mesher, level);
#endif
}

inline void setSurfaceAspectRatio(pACase meshCase, pModelItem item, double ratio) {
#ifdef BEFORE_SIM_11
  MS_setSurfaceShapeMetric(meshCase, item, ShapeMetricType_AspectRatio, ratio);
#else
  MS_setSurfaceShapeMetric(meshCase, item, ShapeMetricType_AspectRatio, ElementType_Triangle,
                           ratio);
#endif
}

inline void setSizePropagation(pACase meshCase, pGEntity face, double distance,
                               double scalingFactor) {
#ifdef BEFORE_SIM_15
  MS_setMeshSizePropagation(meshCase, face, 1, distance, scalingFactor);
#else
  MS_setMeshSizePropagation(meshCase, face, 2, 1, distance, scalingFactor);
#endif
}

inline void setElementOrder(pACase meshCase, int order) {
#ifdef SIMMOD_MESH_ORDER
  MS_setMeshOrder(meshCase, order);
#else
  static_cast<void>(meshCase);
  logError() << utils::nospace << "This version of SimModSuite cannot be told the element order "
             << order << "; set it in a meshing case in SimModeler instead";
#endif
}

/**
 * Calls the function for every item of a list, which is deleted afterwards.
 */
template <typename Item, typename Function> void forEachItem(pPList list, Function&& function) {
  void* position = nullptr;
  while (void* item = PList_next(list, &position)) {
    function(static_cast<Item>(item));
  }
  PList_delete(list);
}

/**
 * The regions of a model in the order of their groups: the group of a cell is the place of its
 * region among them, from 0 on.
 */
inline std::vector<pGRegion> regionsOf(pGModel model) {
  std::vector<pGRegion> regions;
  GRIter iterator = GM_regionIter(model);
  while (pGRegion region = GRIter_next(iterator)) {
    regions.push_back(region);
  }
  GRIter_delete(iterator);
  return regions;
}

template <typename Function> void forEachModelFace(pGModel model, Function&& function) {
  GFIter iterator = GM_faceIter(model);
  while (pGFace face = GFIter_next(iterator)) {
    function(face);
  }
  GFIter_delete(iterator);
}

/**
 * Calls the function for the parts of the mesh which this rank holds.
 */
template <typename Function> void forEachPart(pParMesh mesh, Function&& function) {
  const int count = PM_numParts(mesh);
  for (int i = 0; i < count; ++i) {
    function(PM_mesh(mesh, i));
  }
}

template <typename Function> void forEachVertex(pMesh part, Function&& function) {
  VIter iterator = M_vertexIter(part);
  while (pVertex vertex = VIter_next(iterator)) {
    function(vertex);
  }
  VIter_delete(iterator);
}

template <typename Function> void forEachEdge(pMesh part, Function&& function) {
  EIter iterator = M_edgeIter(part);
  while (pEdge edge = EIter_next(iterator)) {
    function(edge);
  }
  EIter_delete(iterator);
}

/**
 * Calls the function for the cells in the iterator, which is deleted afterwards.
 */
template <typename Function> void forEachRegion(RIter iterator, Function&& function) {
  while (pRegion region = RIter_next(iterator)) {
    function(region);
  }
  RIter_delete(iterator);
}

/**
 * Calls the function for the faces of the part which lie on a face of the model.
 */
template <typename Function> void forEachFaceOn(pMesh part, pGFace modelFace, Function&& function) {
  FIter iterator = M_classifiedFaceIter(part, modelFace, 1);
  while (pFace face = FIter_next(iterator)) {
    function(face);
  }
  FIter_delete(iterator);
}

} // namespace simmodsuite

#endif // PUMGEN_SRC_INPUT_SIMMODSUITE_API_H_
