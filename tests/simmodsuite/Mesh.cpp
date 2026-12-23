// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause

// The meshers, which take the mesh out of the file of the model and distribute it, and the parts of
// the mesh. Every part gets a contiguous range of the cells with all of their vertices, edges and
// faces. What several parts need is in all of them, as in SimModSuite.

#include <mpi.h>

#include "SimStandIn.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iterator>
#include <string>

#include "Support.h"

using namespace simstandin;

namespace {

/** The edges and faces of a cell of each shape, in the order of CellShape */
struct ShapeTables {
  std::size_t vertexCount;
  std::vector<std::array<int, 2>> edges;
  std::vector<std::vector<int>> faces;
};

const std::array<ShapeTables, 4> Shapes = {{
    {4,
     {{0, 1}, {1, 2}, {2, 0}, {0, 3}, {1, 3}, {2, 3}},
     {{0, 1, 2}, {0, 1, 3}, {1, 2, 3}, {0, 2, 3}}},
    {6,
     {{0, 1}, {1, 2}, {2, 0}, {0, 3}, {1, 4}, {2, 5}, {3, 4}, {4, 5}, {5, 3}},
     {{0, 1, 2}, {0, 1, 4, 3}, {1, 2, 5, 4}, {2, 0, 3, 5}, {3, 4, 5}}},
    {5,
     {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {0, 4}, {1, 4}, {2, 4}, {3, 4}},
     {{0, 1, 2, 3}, {0, 1, 4}, {1, 2, 4}, {2, 3, 4}, {3, 0, 4}}},
    {8,
     {{0, 1},
      {1, 2},
      {2, 3},
      {3, 0},
      {0, 4},
      {1, 5},
      {2, 6},
      {3, 7},
      {4, 5},
      {5, 6},
      {6, 7},
      {7, 4}},
     {{0, 1, 2, 3}, {0, 1, 5, 4}, {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}, {4, 5, 6, 7}}},
}};

CellShape shapeOf(const StoredMesh::Cell& cell) {
  const auto found = std::find_if(Shapes.begin(), Shapes.end(), [&](const ShapeTables& shape) {
    return shape.vertexCount == cell.vertices.size();
  });
  require(found != Shapes.end(), "The model has a cell of an unknown shape");
  return static_cast<CellShape>(std::distance(Shapes.begin(), found));
}

const ShapeTables& tablesOf(CellShape shape) { return Shapes[static_cast<std::size_t>(shape)]; }

using VertexPair = std::pair<int, int>;

VertexPair edgeOf(const StoredMesh::Cell& cell, const std::array<int, 2>& local) {
  return std::minmax(cell.vertices[local[0]], cell.vertices[local[1]]);
}

/** The edges which get a point: those of the regions of order 2, in all parts alike */
std::set<VertexPair> curvedEdges(const StoredMesh& mesh, const Case& meshing) {
  std::set<VertexPair> edges;
  for (const auto& cell : mesh.cells) {
    const auto& regions = meshing.orderRegions;
    if (meshing.order == 2 && (regions.empty() || regions.count(cell.region) != 0)) {
      for (const auto& local : tablesOf(shapeOf(cell)).edges) {
        edges.insert(edgeOf(cell, local));
      }
    }
  }
  return edges;
}

class PartBuilder {
  public:
  PartBuilder(Model& model, std::set<VertexPair> curved)
      : model(model), stored(model.mesh), curved(std::move(curved)), part(new Mesh) {
    part->model = &model;
    for (const auto& facet : stored.facets) {
      modelFaces[sorted(facet.vertices)] = GM_entityByTag(&model, 2, facet.face);
    }
  }

  void add(const StoredMesh::Cell& cell) {
    auto region = std::make_unique<Region>();
    region->classification = GM_entityByTag(&model, 3, cell.region);
    region->owner = PMU_rank();
    region->shape = shapeOf(cell);
    for (const int vertex : cell.vertices) {
      region->vertices.push_back(vertexOf(vertex));
    }
    const auto& tables = tablesOf(region->shape);
    for (const auto& local : tables.edges) {
      region->edges.push_back(edgeWith(edgeOf(cell, local)));
    }
    for (const auto& local : tables.faces) {
      std::vector<int> vertices;
      for (const int i : local) {
        vertices.push_back(cell.vertices[i]);
      }
      auto* face = faceWith(vertices, region->classification);
      const std::size_t side = face->regions[0] == nullptr ? 0 : 1;
      face->regions[side] = region.get();
      region->faces.push_back(face);
    }
    part->regions.push_back(std::move(region));
  }

  std::unique_ptr<Mesh> finish() { return std::move(part); }

  private:
  static std::vector<int> sorted(std::vector<int> values) {
    std::sort(values.begin(), values.end());
    return values;
  }

  Vertex* vertexOf(int index) {
    auto& vertex = vertices[index];
    if (vertex == nullptr) {
      part->vertices.push_back(std::make_unique<Vertex>());
      vertex = part->vertices.back().get();
      vertex->point.position = stored.vertices.at(static_cast<std::size_t>(index));
    }
    return vertex;
  }

  Edge* edgeWith(const VertexPair& ends) {
    auto& edge = edges[ends];
    if (edge == nullptr) {
      part->edges.push_back(std::make_unique<Edge>());
      edge = part->edges.back().get();
      // the direction is as good as any
      edge->vertices = {vertexOf(ends.second), vertexOf(ends.first)};
      if (curved.count(ends) != 0) {
        const auto found = stored.curvedEdges.find(ends);
        edge->points.push_back(
            {found == stored.curvedEdges.end() ? middleOf(*edge) : found->second});
      }
    }
    return edge;
  }

  static Vector middleOf(const Edge& edge) {
    Vector middle{};
    for (std::size_t d = 0; d < middle.size(); ++d) {
      middle[d] = 0.5 * (edge.vertices[0]->point.position[d] + edge.vertices[1]->point.position[d]);
    }
    return middle;
  }

  Face* faceWith(const std::vector<int>& ends, GEntity* region) {
    auto& face = faces[sorted(ends)];
    if (face == nullptr) {
      part->faces.push_back(std::make_unique<Face>());
      face = part->faces.back().get();
      const auto found = modelFaces.find(sorted(ends));
      face->classification = found == modelFaces.end() ? region : found->second;
      // any vertex may be the first one
      for (std::size_t i = 0; i < ends.size(); ++i) {
        face->vertices.push_back(vertexOf(ends[(i + 1) % ends.size()]));
      }
    }
    return face;
  }

  Model& model;
  const StoredMesh& stored;
  std::set<VertexPair> curved;
  std::unique_ptr<Mesh> part;
  std::map<std::vector<int>, GEntity*> modelFaces;
  std::map<int, Vertex*> vertices;
  std::map<VertexPair, Edge*> edges;
  std::map<std::vector<int>, Face*> faces;
};

/** One, unless the variable SIM_STANDIN_PARTS says otherwise */
int partsPerRank() {
  const char* parts = std::getenv("SIM_STANDIN_PARTS");
  return parts == nullptr ? 1 : std::atoi(parts);
}

std::size_t firstCellOf(int part, std::size_t cells) {
  const auto parts = static_cast<std::size_t>(PMU_size() * partsPerRank());
  return cells * static_cast<std::size_t>(part) / parts;
}

void report(pProgress progress, const char* what) {
  if (progress != nullptr && progress->callback != nullptr) {
    progress->callback(what, 0, 0, 0, -2, nullptr);
    for (const int current : {-2, 1, -1}) {
      progress->callback(what, 1, 0, 2, current, nullptr);
    }
  }
}

/** Asks for the mesh size at all vertices, as a mesher does at some places */
void evaluateSizes(const Case& meshing, const StoredMesh& mesh) {
  if (meshing.size != nullptr) {
    for (const auto& vertex : mesh.vertices) {
      SizeData data{vertex};
      const double size = meshing.size(&data, meshing.sizeData);
      trace("size", vertex[0], vertex[1], vertex[2], "is", size);
    }
  }
}

} // namespace

// ------------------------------------------------------------------------------------- meshing

pParMesh PM_new(int /*unused*/, pGModel model, int /*parts*/) {
  trace(__func__);
  need(Part::PartitionedMeshes, __func__);
  auto* mesh = new ParallelMesh;
  mesh->model = model;
  return mesh;
}
void PM_setTotalNumParts(pParMesh mesh, int parts) {
  trace(__func__);
  mesh->totalParts = parts;
}
int PM_numParts(pParMesh mesh) { return static_cast<int>(mesh->parts.size()); }
pMesh PM_mesh(pParMesh mesh, int part) {
  return mesh->parts.at(static_cast<std::size_t>(part)).get();
}
void M_release(pParMesh mesh) {
  trace(__func__);
  need(Part::PartitionedMeshes, __func__);
  delete mesh;
}

pSurfaceMesher SurfaceMesher_new(pACase meshing, pParMesh mesh) {
  trace(__func__);
  return new SurfaceMesher("surface mesher", meshing, mesh);
}
void SurfaceMesher_setSmoothing(pSurfaceMesher, int level) { trace(__func__, level); }
void SurfaceMesher_setSmoothType(pSurfaceMesher, int type) { trace(__func__, type); }
void SurfaceMesher_setFaceRotationLimit(pSurfaceMesher, double angle) { trace(__func__, angle); }
void SurfaceMesher_setSnapForDiscrete(pSurfaceMesher, int snap) { trace(__func__, snap); }
void SurfaceMesher_execute(pSurfaceMesher mesher, pProgress progress) {
  trace(__func__);
  need(Part::License, __func__);
  mesher->mesh->hasSurface = true;
  report(progress, "Surface meshing");
}
void SurfaceMesher_delete(pSurfaceMesher mesher) { delete mesher; }

pVolumeMesher VolumeMesher_new(pACase meshing, pParMesh mesh) {
  trace(__func__);
  return new VolumeMesher("volume mesher", meshing, mesh);
}
#if SIM_STANDIN_MAJOR < 2024
void VolumeMesher_setSmoothing(pVolumeMesher, int level) { trace(__func__, level); }
#else
void VolumeMesher_setSmoothLevel(pVolumeMesher, int level) { trace(__func__, level); }
#endif
void VolumeMesher_setSmoothType(pVolumeMesher, int type) { trace(__func__, type); }
void VolumeMesher_setOptimization(pVolumeMesher, int optimization) {
  trace(__func__, optimization);
}
void VolumeMesher_setEnforceSize(pVolumeMesher, int enforce) { trace(__func__, enforce); }
void VolumeMesher_execute(pVolumeMesher mesher, pProgress progress) {
  trace(__func__);
  need(Part::License, __func__);
  auto& mesh = *mesher->mesh;
  require(mesh.hasSurface, "The volume mesher needs the mesh of the surfaces");
  require(mesh.totalParts == PMU_size(), "There has to be one part for every rank");
  evaluateSizes(*mesher->meshing, mesh.model->mesh);

  const auto& cells = mesh.model->mesh.cells;
  const auto curved = curvedEdges(mesh.model->mesh, *mesher->meshing);
  for (int i = 0; i < partsPerRank(); ++i) {
    const int part = PMU_rank() * partsPerRank() + i;
    PartBuilder builder(*mesh.model, curved);
    for (auto cell = firstCellOf(part, cells.size()); cell < firstCellOf(part + 1, cells.size());
         ++cell) {
      builder.add(cells[cell]);
    }
    mesh.parts.push_back(builder.finish());
  }
  report(progress, "Volume meshing");
}
void VolumeMesher_delete(pVolumeMesher mesher) { delete mesher; }

// -------------------------------------------------------------------------------------- meshes

namespace {
template <typename Item>
Iterator<Item>* iterate(const std::vector<std::unique_ptr<Item>>& items,
                        const GEntity* classification = nullptr) {
  std::vector<Item*> chosen;
  for (const auto& item : items) {
    if (classification == nullptr || item->classification == classification) {
      chosen.push_back(item.get());
    }
  }
  return new Iterator<Item>(std::move(chosen));
}

template <typename Item> pPList listOf(const std::vector<Item*>& items) {
  auto* list = new List;
  list->items.assign(items.begin(), items.end());
  return list;
}
} // namespace

VIter M_vertexIter(pMesh mesh) { return iterate(mesh->vertices); }
pVertex VIter_next(VIter iterator) { return iterator->next(); }
void VIter_delete(VIter iterator) { delete iterator; }
EIter M_edgeIter(pMesh mesh) { return iterate(mesh->edges); }
pEdge EIter_next(EIter iterator) { return iterator->next(); }
void EIter_delete(EIter iterator) { delete iterator; }
FIter M_classifiedFaceIter(pMesh mesh, pGEntity entity, int /*closure*/) {
  return iterate(mesh->faces, entity);
}
pFace FIter_next(FIter iterator) { return iterator->next(); }
void FIter_delete(FIter iterator) { delete iterator; }
RIter M_regionIter(pMesh mesh) { return iterate(mesh->regions); }
RIter M_classifiedRegionIter(pMesh mesh, pGEntity entity) { return iterate(mesh->regions, entity); }
pRegion RIter_next(RIter iterator) { return iterator->next(); }
void RIter_delete(RIter iterator) { delete iterator; }

int EN_id(pEntity entity) { return entity->id; }
void EN_setID(pEntity entity, int id) { entity->id = id; }
int EN_isOwnerProc(pEntity entity) {
  require(entity->owner >= 0, "The stand-in only knows the owners of regions");
  return entity->owner == PMU_rank() ? 1 : 0;
}
pGEntity EN_whatIn(pEntity entity) { return entity->classification; }
int EN_whatInType(pEntity entity) { return entity->classification->dimension; }
void EN_centroid(pEntity entity, double* centroid) {
  std::copy(entity->centroid.begin(), entity->centroid.end(), centroid);
}

void V_coord(pVertex vertex, double* coordinates) { P_coord(&vertex->point, coordinates); }
pVertex E_vertex(pEdge edge, int i) { return edge->vertices.at(static_cast<std::size_t>(i)); }
int E_numPoints(pEdge edge) { return static_cast<int>(edge->points.size()); }
pPoint E_point(pEdge edge, int i) { return &edge->points.at(static_cast<std::size_t>(i)); }
void P_coord(pPoint point, double* coordinates) {
  std::copy(point->position.begin(), point->position.end(), coordinates);
}
pPList F_vertices(pFace face, int /*direction*/) { return listOf(face->vertices); }
pRegion F_region(pFace face, int side) { return face->regions.at(static_cast<std::size_t>(side)); }

rType R_topoType(pRegion region) {
  constexpr std::array<rType, 4> Types{Rtet, Rwedge, Rpyramid, Rhex};
  return Types[static_cast<std::size_t>(region->shape)];
}
pPList R_vertices(pRegion region, int /*unused*/) { return listOf(region->vertices); }
pPList R_edges(pRegion region, int /*unused*/) { return listOf(region->edges); }
pFace R_face(pRegion region, int i) { return region->faces.at(static_cast<std::size_t>(i)); }

/** The ratio of its longest and its shortest edge */
double R_aspectRatio(pRegion region) {
  double shortest = HUGE_VAL;
  double longest = 0;
  for (const auto* edge : region->edges) {
    const auto& a = edge->vertices[0]->point.position;
    const auto& b = edge->vertices[1]->point.position;
    const double length = std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
    shortest = std::min(shortest, length);
    longest = std::max(longest, length);
  }
  return longest / shortest;
}
