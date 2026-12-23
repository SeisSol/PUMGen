// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>
// SPDX-FileContributor: David Schneller <david.schneller@tum.de>

#include "SimModSuite.h"

#include "simmodsuite/Api.h"
#include "simmodsuite/Cases.h"
#include "simmodsuite/MeshExtraction.h"
#include "simmodsuite/Session.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <iomanip>
#include <iterator>
#include <optional>
#include <sstream>
#include <vector>

#include "AnalysisAttributes.h"
#include "EasiMeshSize.h"
#include "MeshAttributes.h"
#include "XmlValues.h"
#include "utils/logger.h"
#include "utils/path.h"
#include "utils/stringutils.h"

namespace {

using simmodsuite::during;

/**
 * What a mesh attributes file holds.
 */
struct Attributes {
  MeshAttributes mesh;
  std::vector<FaceBoundary> boundaries;
};

std::optional<Attributes> readAttributes(const std::string& file) {
  if (file.empty()) {
    return std::nullopt;
  }
  tinyxml2::XMLDocument doc;
  xml::load(doc, file);
  return Attributes{readMeshAttributes(doc), readFaceBoundaries(doc)};
}

/**
 * The Parasolid part of the model, nullptr if there is none.
 */
pNativeModel loadNativeModel([[maybe_unused]] const SimModSuiteOptions& options) {
#ifdef PARASOLID
  std::string file = options.cad;
  if (file.empty()) {
    file = options.model;
    utils::StringUtils::replaceLast(file, ".smd", "_nat.x_t");
  }
  if (utils::Path(file).exists()) {
    return ParasolidNM_createFromFile(file.c_str(), 0);
  }
  if (!options.cad.empty()) {
    logError() << "The CAD file" << file << "does not exist";
  }
#endif
  return nullptr;
}

void checkModel(pGModel model) {
  pPList problems = PList_new();
  const bool valid = GM_isValid(model, 1, problems) != 0;
  if (!valid) {
    void* position = nullptr;
    while (void* problem = PList_next(problems, &position)) {
      logInfo() << simmodsuite::describe(static_cast<simmodsuite::Problem>(problem));
    }
    logError() << "Input model is not valid";
  }
  PList_delete(problems);
}

/**
 * The part of the model an entity of its own mesh lies on, and where that is.
 */
std::string placeOf(pEntity entity) {
  constexpr std::array<const char*, 4> Names{"vertex", "edge", "face", "region"};
  std::array<double, 3> centroid{};
  EN_centroid(entity, centroid.data());
  std::ostringstream place;
  place << Names[EN_whatInType(entity)] << ' ' << GEN_tag(EN_whatIn(entity)) << " at ("
        << centroid[0] << ", " << centroid[1] << ", " << centroid[2] << ')';
  return place.str();
}

/**
 * Checks that the mesh the model itself consists of does not intersect itself.
 */
void checkIntersections(pGModel model) {
  const simmodsuite::Progress progress;
  pMesh mesh = DM_getMesh(static_cast<pDiscreteModel>(model));
  pPList entities = PList_new();
  if (MS_checkMeshIntersections(mesh, entities, progress.get()) > 0) {
    // two entities for every intersection
    const int count = PList_size(entities) / 2;
    for (int i = 0; i < count; ++i) {
      const auto first = placeOf((pEntity)PList_item(entities, 2 * i));
      const auto second = placeOf((pEntity)PList_item(entities, 2 * i + 1));
      logInfo() << "Self-intersection between" << first.c_str() << "and" << second.c_str();
    }
    logError() << count << "Self-intersection(s) detected in CAD mesh";
  }
  PList_delete(entities);
}

pGModel loadModel(const SimModSuiteOptions& options) {
  if (options.cad.empty() && !utils::StringUtils::endsWith(options.model, ".smd")) {
    logError() << "Unsupported model file (its name has to end with .smd):" << options.model;
  }

  logInfo() << "Loading model";
  pGModel model = during(
      "loading the model",
      [&] {
        pGModel loaded = GM_load(options.model.c_str(), loadNativeModel(options), nullptr);
        // the model keeps its native part
        if (pNativeModel nativeModel = GM_nativeModel(loaded)) {
          NM_release(nativeModel);
        }
        return loaded;
      },
      ". A model has to be written by a version of SimModeler which is not newer than the "
      "SimModSuite PUMGen has been built with (" SIMMOD_VERSION ").");
  during("checking the model", [&] {
    checkModel(model);
    checkIntersections(model);
  });
  return model;
}

/**
 * Prints the numbers of the groups, which depend on the order of the regions in the model.
 *
 * @param firstGroup The number of the first region
 */
void describeGroups(const char* where, const std::vector<pGRegion>& regions, int firstGroup) {
  std::ostringstream groups;
  for (std::size_t i = 0; i < regions.size(); ++i) {
    groups << (i > 0 ? ", " : "") << firstGroup + static_cast<int>(i) << " (region "
           << GEN_tag(regions[i]) << ")";
  }
  logInfo() << where << groups.str().c_str();
}

void meshSurface(pACase meshCase, pParMesh mesh, const std::optional<Attributes>& attributes,
                 pProgress progress) {
  logInfo() << "Starting the surface mesher";
  pSurfaceMesher mesher = SurfaceMesher_new(meshCase, mesh);
  if (attributes.has_value()) {
    SurfaceMesher_setSmoothing(mesher, attributes->mesh.surfaceSmoothingLevel);
    SurfaceMesher_setSmoothType(mesher, static_cast<int>(attributes->mesh.surfaceSmoothingType));
    SurfaceMesher_setFaceRotationLimit(mesher, attributes->mesh.surfaceFaceRotationLimit);
    SurfaceMesher_setSnapForDiscrete(mesher, attributes->mesh.surfaceSnap);
  }
  SurfaceMesher_execute(mesher, progress);
  SurfaceMesher_delete(mesher);
}

void meshVolume(pACase meshCase, pParMesh mesh, const std::optional<Attributes>& attributes,
                int enforceSize, pProgress progress) {
  logInfo() << "Starting the volume mesher";
  pVolumeMesher mesher = VolumeMesher_new(meshCase, mesh);
  if (attributes.has_value()) {
    simmodsuite::setSmoothingLevel(mesher, attributes->mesh.volumeSmoothingLevel);
    VolumeMesher_setSmoothType(mesher, static_cast<int>(attributes->mesh.volumeSmoothingType));
    VolumeMesher_setOptimization(mesher, attributes->mesh.volumeOptimization);
  }
  VolumeMesher_setEnforceSize(mesher, enforceSize);
  VolumeMesher_execute(mesher, progress);
  VolumeMesher_delete(mesher);
}

/**
 * Prints a histogram of the aspect ratios of all cells.
 */
void analyseAspectRatios(pParMesh mesh) {
  // where the bins start; the last one has no end
  constexpr std::array<double, 8> Bins{0, 2, 4, 6, 10, 20, 40, 100};
  std::array<long, Bins.size()> counts{};
  double max = 0;
  simmodsuite::forEachPart(mesh, [&](pMesh part) {
    simmodsuite::forEachRegion(M_regionIter(part), [&](pRegion region) {
      const double ratio = R_aspectRatio(region);
      const auto* end = std::upper_bound(Bins.begin() + 1, Bins.end(), ratio);
      ++counts[static_cast<std::size_t>(std::distance(Bins.begin(), end)) - 1];
      max = std::max(max, ratio);
    });
  });
  MPI_Allreduce(MPI_IN_PLACE, &max, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, counts.data(), static_cast<int>(counts.size()), MPI_LONG, MPI_SUM,
                MPI_COMM_WORLD);

  logInfo() << "AR statistics:";
  logInfo() << "AR max:" << max;
  logInfo() << "AR (target: < ~10):";
  for (std::size_t i = 0; i < Bins.size(); ++i) {
    std::ostringstream bin;
    bin << std::fixed << std::setprecision(2) << '[' << Bins[i] << ", ";
    if (i + 1 < Bins.size()) {
      bin << Bins[i + 1];
    } else {
      bin << "inf";
    }
    bin << "): " << counts[i];
    logInfo() << bin.str().c_str();
  }
}

} // namespace

struct SimModSuite::Suite {
  explicit Suite(const SimModSuiteOptions& options)
      : session({options.licenseFile, options.licenseFeatures}, options.logFile) {}

  ~Suite() {
    if (mesh.has_value()) {
      during("releasing the mesh", [&] { M_release(*mesh); });
    }
    // We cannot delete the model here because it is still
    // connected to the mesh
    // GM_release(model);
  }

  Suite(const Suite&) = delete;
  Suite& operator=(const Suite&) = delete;

  // ends last
  simmodsuite::Session session;
  std::optional<pParMesh> mesh;
};

SimModSuite::SimModSuite(const SimModSuiteOptions& options) {
  // a mistake in this file should not cost the time to load the model
  const auto attributes = readAttributes(options.attributesFile);

  suite = std::make_unique<Suite>(options);
  pGModel model = loadModel(options);

  const auto regions = simmodsuite::regionsOf(model);
  describeGroups("Groups in the mesh:", regions, 0);

  // the meshers call it
  std::optional<EasiMeshSize> meshSize;
  const auto cases = during("setting up the cases", [&] {
    if (!attributes.has_value()) {
      return simmodsuite::casesOfModel(model, options.meshCase, options.analysisCase);
    }
    const auto& refinement = attributes->mesh.velocityAwareRefinement;
    if (refinement.isVelocityAwareRefinementOn()) {
      describeGroups("Groups in the easi file:", regions, EasiMeshSize::FirstGroup);
      meshSize.emplace(refinement, regions);
    }
    return simmodsuite::casesFromAttributes(model, attributes->mesh, attributes->boundaries,
                                            meshSize.has_value() ? &*meshSize : nullptr);
  });

  pParMesh parallelMesh = during("creating the mesh", [&] { return PM_new(0, model, PMU_size()); });
  suite->mesh = parallelMesh;
  {
    const simmodsuite::Progress progress;
    during("meshing the surfaces", [&] {
      meshSurface(cases.meshing, parallelMesh, attributes, progress.get());
      PM_setTotalNumParts(parallelMesh, PMU_size());
    });
    during("meshing the volume", [&] {
      meshVolume(cases.meshing, parallelMesh, attributes, options.enforceSize, progress.get());
    });
  }

  if (options.analyseAspectRatio) {
    during("analysing the aspect ratios", [&] { analyseAspectRatios(parallelMesh); });
  }

  during("reading the mesh", [&] {
    if (!attributes.has_value()) {
      // unassociate case for attributes below
      AttCase_unassociate(cases.meshing);
    }
    AttCase_associate(cases.analysis, nullptr);
    mesh = simmodsuite::extractMesh(model, parallelMesh);
    AttCase_unassociate(cases.analysis);

    MS_deleteMeshCase(cases.meshing);
    MS_deleteMeshCase(cases.analysis);
  });
}

SimModSuite::~SimModSuite() = default;
