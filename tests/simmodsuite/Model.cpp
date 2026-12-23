// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause

// The models, their attributes, and the settings for the meshers.
//
// A model is a text file which starts with the line FirstLine. All other lines start with one of
// these keywords; blank lines and those with a # are skipped:
//
//   vertex <tag>
//   edge <tag>
//   face <tag>
//   region <tag> <lower corner> <upper corner>
//     parts of the model; the corners are those of a box which contains the region
//   meshing <name> <order> [<region>...]
//     a case for the mesh with the order of its elements, in the given regions or in all
//   analysis <name>
//     a case of boundary conditions
//   boundary <image class> <face>...
//     a boundary condition in the last analysis case
//   node <x> <y> <z>
//   curve <node> <node> <x> <y> <z>
//     the middle of an edge which is not straight, in a mesh of order 2
//   cell <region> <node>...
//   facet <face> <node>...
//     the mesh; the number of its nodes tells the shape of a cell. The nodes count from 0.
//   intersection <face> <face>
//   invalid <text>
//     what is wrong with the model

#include "SimStandIn.h"

#include <algorithm>
#include <cstring>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <utility>

#include "Support.h"

using namespace simstandin;

namespace {

constexpr const char* FirstLine = "SimModSuite stand-in model";

std::istream& operator>>(std::istream& input, Vector& vector) {
  return input >> vector[0] >> vector[1] >> vector[2];
}

std::vector<int> readIntegers(std::istream& input) {
  std::vector<int> values;
  for (int value = 0; input >> value;) {
    values.push_back(value);
  }
  return values;
}

template <typename Type> Type* addEntity(Model& model, int dimension, int tag) {
  auto entity = std::make_unique<Type>();
  entity->model = &model;
  entity->dimension = dimension;
  entity->tag = tag;
  auto* result = entity.get();
  model.entities.push_back(std::move(entity));
  return result;
}

GEntity* findEntity(Model& model, int dimension, int tag) {
  for (const auto& entity : model.entities) {
    if (entity->dimension == dimension && entity->tag == tag) {
      return entity.get();
    }
  }
  return nullptr;
}

/** The entities for a place where two faces intersect, each in the middle of a facet of its face */
void addIntersection(Model& model, const std::vector<int>& faces) {
  for (const int face : faces) {
    auto entity = std::make_unique<Entity>();
    entity->classification = findEntity(model, 2, face);
    for (const auto& facet : model.mesh.facets) {
      if (facet.face == face) {
        for (const int vertex : facet.vertices) {
          for (std::size_t d = 0; d < 3; ++d) {
            entity->centroid[d] += model.mesh.vertices.at(static_cast<std::size_t>(vertex))[d] /
                                   static_cast<double>(facet.vertices.size());
          }
        }
        break;
      }
    }
    model.surface.intersections.push_back(std::move(entity));
  }
}

void readLine(Model& model, const std::string& keyword, std::istream& input) {
  const auto readTag = [&] {
    int tag = 0;
    input >> tag;
    return tag;
  };

  if (keyword == "vertex") {
    addEntity<GEntity>(model, 0, readTag());
  } else if (keyword == "edge") {
    addEntity<GEntity>(model, 1, readTag());
  } else if (keyword == "face") {
    model.faces.push_back(addEntity<GFace>(model, 2, readTag()));
  } else if (keyword == "region") {
    auto* region = addEntity<GRegion>(model, 3, readTag());
    input >> region->lower >> region->upper;
    model.regions.push_back(region);
  } else if (keyword == "meshing" || keyword == "analysis") {
    model.attributes.cases.push_back(std::make_unique<Case>());
    auto& added = *model.attributes.cases.back();
    input >> added.name;
    if (keyword == "meshing") {
      input >> added.order;
      const auto regions = readIntegers(input);
      added.orderRegions.insert(regions.begin(), regions.end());
    }
  } else if (keyword == "boundary") {
    // the children of a case in a file are cases themselves
    auto boundary = std::make_unique<Case>();
    input >> boundary->imageClass;
    const auto faces = readIntegers(input);
    boundary->faces.insert(faces.begin(), faces.end());
    model.attributes.cases.back()->children.push_back(std::move(boundary));
  } else if (keyword == "node") {
    model.mesh.vertices.emplace_back();
    input >> model.mesh.vertices.back();
  } else if (keyword == "curve") {
    const auto a = readTag();
    const auto b = readTag();
    input >> model.mesh.curvedEdges[std::minmax(a, b)];
  } else if (keyword == "cell") {
    const auto region = readTag();
    model.mesh.cells.push_back({region, readIntegers(input)});
  } else if (keyword == "facet") {
    const auto face = readTag();
    model.mesh.facets.push_back({face, readIntegers(input)});
  } else if (keyword == "intersection") {
    addIntersection(model, readIntegers(input));
  } else if (keyword == "invalid") {
    std::string text;
    std::getline(input >> std::ws, text);
    model.problems.push_back(std::make_unique<Problem>(Problem{17, text}));
  } else {
    require(false, "The model has a line with the unknown keyword " + keyword);
  }
}

/** Checks a case for the meshers before it is changed */
Case& settingsOf(pACase meshing, const char* function) {
  need(Part::Meshing, function);
  require(meshing->isForMeshers, std::string(function) + " needs a case from MS_newMeshCase");
  return *meshing;
}

} // namespace

// -------------------------------------------------------------------------------------- models

pGModel GM_load(const char* file, pNativeModel native, pProgress /*progress*/) {
  trace(__func__, native == nullptr ? "without native model" : "with native model");
  need(Part::Models, __func__);
  need(Part::DiscreteModels, __func__);
  std::ifstream input(file);
  std::string line;
  if (!std::getline(input, line) || line != FirstLine) {
    fail(904, "Unable to read smd part to create resource of type model");
  }
  // it is never deleted, as PUMGen cannot do so
  auto* model = new DiscreteModel;
  model->native = native;
  model->domain.model = model;
  model->surface.model = model;
  while (std::getline(input, line)) {
    std::istringstream words(line);
    std::string keyword;
    if (words >> keyword && keyword[0] != '#') {
      readLine(*model, keyword, words);
    }
  }
  return model;
}

pNativeModel GM_nativeModel(pGModel model) { return model->native; }
void NM_release(pNativeModel native) { delete native; }

int GM_isValid(pGModel model, int /*level*/, pPList problems) {
  trace(__func__);
  for (const auto& problem : model->problems) {
    problems->items.push_back(problem.get());
  }
  return model->problems.empty() ? 1 : 0;
}

pMesh DM_getMesh(pDiscreteModel model) { return &model->surface; }
pModelItem GM_domain(pGModel model) { return &model->domain; }
pGEntity GM_entityByTag(pGModel model, int dimension, int tag) {
  return findEntity(*model, dimension, tag);
}

int GM_numFaces(pGModel model) { return static_cast<int>(model->faces.size()); }
GFIter GM_faceIter(pGModel model) { return new Iterator<GFace>(model->faces); }
pGFace GFIter_next(GFIter iterator) { return iterator->next(); }
void GFIter_delete(GFIter iterator) { delete iterator; }
GRIter GM_regionIter(pGModel model) { return new Iterator<GRegion>(model->regions); }
pGRegion GRIter_next(GRIter iterator) { return iterator->next(); }
void GRIter_delete(GRIter iterator) { delete iterator; }

int GEN_tag(pGEntity entity) { return entity->tag; }
int GR_containsPoint(pGRegion region, double* point) {
  for (std::size_t d = 0; d < 3; ++d) {
    if (point[d] < region->lower[d] || point[d] > region->upper[d]) {
      return 0;
    }
  }
  return 1;
}

// ---------------------------------------------------------------------------------- attributes

#if SIM_STANDIN_MAJOR < 2024
pAManager GM_attManager(pGModel model) {
#else
pAManager GM_attManager(pGModel model, bool /*unused*/) {
#endif
  return &model->attributes;
}

// it is never deleted, as PUMGen does not do so
pAManager AMAN_new() { return new AttributeManager; }

pACase AMAN_findCase(pAManager manager, const char* name) {
  for (const auto& known : manager->cases) {
    if (known->name == name) {
      return known.get();
    }
  }
  return nullptr;
}

pACase AMAN_newCase(pAManager manager, const char* name, const char* /*type*/, pModel model) {
  manager->cases.push_back(std::make_unique<Case>());
  auto& added = *manager->cases.back();
  added.name = name;
  added.model = static_cast<Model*>(model);
  return &added;
}

pAttInfoVoid AMAN_newAttInfoVoid(pAManager /*manager*/, const char* name, const char* type) {
  require(std::strcmp(type, "boundaryCondition") == 0, "Only boundary conditions are known");
  auto* info = new InfoVoid;
  info->name = name;
  return info;
}
void AttNode_setImageClass(pANode node, const char* name) { node->imageClass = name; }

pPList AttNode_children(pANode node) {
  auto* list = new List;
  if (auto* parent = dynamic_cast<Case*>(node)) {
    for (const auto& child : parent->children) {
      list->items.push_back(child.get());
    }
  }
  return list;
}

void AttCase_addNode(pACase parent, pANode node) { parent->children.emplace_back(node); }

pModelAssoc AttCase_newModelAssoc(pACase parent, pANode node) {
  parent->associations.push_back(std::make_unique<ModelAssociation>(ModelAssociation{node}));
  return parent->associations.back().get();
}

void AMA_addGEntity(pModelAssoc association, pGEntity entity) {
  trace(__func__, association->node->imageClass, nameOf(entity));
  require(entity->dimension == 2, "Only faces have boundary conditions");
  association->node->faces.insert(entity->tag);
}

void AttCase_setModel(pACase known, pGModel model) { known->model = model; }

void AttCase_associate(pACase known, pProgress /*progress*/) {
  trace(__func__, known->name);
  require(!known->isAssociated, "The case " + known->name + " is associated already");
  require(known->model != nullptr, "The case " + known->name + " has no model");
  known->isAssociated = true;
  for (const auto& child : known->children) {
    const auto* childCase = dynamic_cast<const Case*>(child.get());
    require(childCase == nullptr || childCase->model == known->model,
            "A child of the case " + known->name + " has no model");
    for (const int face : child->faces) {
      known->model->faceAttributes[face] = {child->imageClass};
    }
  }
}

void AttCase_unassociate(pACase known) {
  trace(__func__, known->name);
  if (known->isAssociated) {
    known->isAssociated = false;
    known->model->faceAttributes.clear();
  }
}

pAttribute GEN_attrib(pGEntity entity, const char* type) {
  auto& attributes = entity->model->faceAttributes;
  const auto found = attributes.find(entity->tag);
  const bool matches = entity->dimension == 2 && std::strcmp(type, "boundaryCondition") == 0;
  return matches && found != attributes.end() ? &found->second : nullptr;
}

char* Attribute_imageClass(pAttribute attribute) {
  count("string", 1);
  auto* text = new char[attribute->imageClass.size() + 1];
  std::strcpy(text, attribute->imageClass.c_str());
  return text;
}

// ------------------------------------------------------------------- settings for the meshers

pACase MS_newMeshCase(pGModel model) {
  trace(__func__);
  need(Part::Meshing, __func__);
  count("mesh case", 1);
  auto* meshing = new Case;
  meshing->name = "(for the meshers)";
  meshing->model = model;
  meshing->isForMeshers = true;
  return meshing;
}

void MS_deleteMeshCase(pACase known) {
  trace(__func__, known->name);
  require(!known->isAssociated, "The case " + known->name + " is deleted while it is associated");
  // those of the attribute managers stay with them
  if (known->isForMeshers) {
    count("mesh case", -1);
    delete known;
  }
}

void MS_processSimModelerMeshingAtts(pACase from, pACase to, MeshingOptions* /*options*/) {
  trace(__func__, from->name);
  require(from->isAssociated, "The case " + from->name + " is not associated");
  auto& settings = settingsOf(to, __func__);
  settings.order = from->order;
  settings.orderRegions = from->orderRegions;
}

void MS_setMeshSize(pACase meshing, pModelItem item, int type, double size,
                    const char* expression) {
  trace(__func__, nameOf(item), type, size, expression == nullptr ? "" : expression);
  const auto& settings = settingsOf(meshing, __func__);
  const bool isUserDefined = (type & MS_userDefinedType) != 0;
  require((expression != nullptr) == isUserDefined, "Either a size or a function gives the size");
  require(!isUserDefined || settings.sizeName == expression, "The size function is unknown");
}

void MS_setSizeAttFunc(pACase meshing, const char* name, double (*size)(pSizeAttData, void*),
                       void* data) {
  auto& settings = settingsOf(meshing, __func__);
  settings.sizeName = name;
  settings.size = size;
  settings.sizeData = data;
}

int SizeAttData_point(pSizeAttData data, double* point) {
  std::copy(data->point.begin(), data->point.end(), point);
  return 1;
}

void MS_setGlobalSizeGradationRate(pACase meshing, double rate) {
  trace(__func__, rate);
  settingsOf(meshing, __func__);
}

void MS_setVolumeShapeMetric(pACase meshing, pModelItem item, int /*metric*/, double value) {
  trace(__func__, nameOf(item), value);
  settingsOf(meshing, __func__);
}

#if SIM_STANDIN_MAJOR < 11
void MS_setSurfaceShapeMetric(pACase meshing, pModelItem item, int /*metric*/, double value) {
#else
void MS_setSurfaceShapeMetric(pACase meshing, pModelItem item, int /*metric*/, int /*element*/,
                              double value) {
#endif
  trace(__func__, nameOf(item), value);
  settingsOf(meshing, __func__);
}

void MS_addCubeRefinement(pACase meshing, double size, double* center, double* width,
                          double* height, double* depth) {
  std::ostringstream vectors;
  for (const auto* vector : {center, width, height, depth}) {
    vectors << " (" << vector[0] << ' ' << vector[1] << ' ' << vector[2] << ')';
  }
  trace(__func__, size, vectors.str());
  settingsOf(meshing, __func__);
}

#if SIM_STANDIN_MAJOR < 15
void MS_setMeshSizePropagation(pACase meshing, pGEntity entity, int /*type*/, double distance,
                               double factor) {
#else
void MS_setMeshSizePropagation(pACase meshing, pGEntity entity, int /*unused*/, int /*type*/,
                               double distance, double factor) {
#endif
  trace(__func__, nameOf(entity), distance, factor);
  settingsOf(meshing, __func__);
}

void MS_useDiscreteGeometryMesh(pACase meshing, pGEntity entity, int noModification) {
  trace(__func__, nameOf(entity), noModification);
  settingsOf(meshing, __func__);
}

void MS_setNoMesh(pACase meshing, pGEntity entity, int noMesh) {
  trace(__func__, nameOf(entity), noMesh);
  settingsOf(meshing, __func__);
}

void MS_setMeshOrder(pACase meshing, int order) {
  trace(__func__, order);
  settingsOf(meshing, __func__).order = order;
}

int MS_checkMeshIntersections(pMesh mesh, pPList entities, pProgress progress) {
  trace(__func__);
  require(progress != nullptr, "MS_checkMeshIntersections gets no progress");
  for (const auto& entity : mesh->intersections) {
    entities->items.push_back(entity.get());
  }
  return static_cast<int>(mesh->intersections.size() / 2);
}
