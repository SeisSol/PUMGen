// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>
// SPDX-FileContributor: David Schneller <david.schneller@tum.de>

#include "MeshExtraction.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <string>
#include <utility>
#include <vector>

#include "input/BoundaryName.h"
#include "input/ParallelVertexFilter.h"
#include "mesh/CellType.h"
#include "mesh/QuadraticCell.h"
#include "utils/logger.h"

namespace simmodsuite {

namespace {

/**
 * A cell with its vertices in the order of CellShape, which SimModSuite uses as well.
 */
struct Cell {
  puml::CellType type;
  std::size_t vertexCount;
  std::array<pVertex, puml::MaxCellVertices> vertices;
};

struct ModelBoundary {
  pGFace face;
  int condition;
};

puml::CellType typeOf(pRegion region) {
  switch (R_topoType(region)) {
  case Rtet:
    return puml::CellType::Tetrahedron;
  case Rhex:
    return puml::CellType::Hexahedron;
  case Rwedge:
    return puml::CellType::Wedge;
  case Rpyramid:
    return puml::CellType::Pyramid;
  default:
    logError() << "The mesh of SimModSuite has a cell which is neither a tetrahedron, nor a "
                  "hexahedron, wedge or pyramid";
    return puml::CellType::Tetrahedron;
  }
}

Cell cellOf(pRegion region) {
  Cell cell{typeOf(region), 0, {}};
  const auto expected = puml::shapeOf(cell.type).vertexCount;
  forEachItem<pVertex>(R_vertices(region, 1), [&](pVertex vertex) {
    if (cell.vertexCount < expected) {
      cell.vertices[cell.vertexCount] = vertex;
    }
    ++cell.vertexCount;
  });
  if (cell.vertexCount != expected) {
    logError() << "The mesh of SimModSuite has a" << puml::shapeOf(cell.type).name << "with"
               << cell.vertexCount << "vertices";
  }
  return cell;
}

bool isOwned(pRegion region) { return EN_isOwnerProc((pEntity)region) != 0; }

std::array<double, 3> coordinatesOf(pVertex vertex) {
  std::array<double, 3> coordinates{};
  V_coord(vertex, coordinates.data());
  return coordinates;
}

/**
 * The boundary conditions in the case which is associated with the model.
 */
std::vector<ModelBoundary> boundariesOf(pGModel model) {
  std::vector<ModelBoundary> boundaries;
  forEachModelFace(model, [&](pGFace face) {
    pAttribute attribute = GEN_attrib(face, "boundaryCondition");
    if (attribute != nullptr) {
      std::string name;
      if (char* imageClass = Attribute_imageClass(attribute)) {
        name = imageClass;
        Sim_deleteString(imageClass);
      }
      const auto condition = boundaryConditionOfName(name);
      if (!condition.has_value()) {
        logError() << "Unknown boundary condition" << name << "of the face" << GEN_tag(face);
      }
      boundaries.push_back({face, condition.value_or(0)});
    }
  });
  return boundaries;
}

/**
 * Copies the mesh in several passes over its entities, which find each other through their ids:
 * those of the vertices count all vertices of the rank, those of the regions its cells.
 */
class Extraction {
  public:
  Extraction(pGModel model, pParMesh mesh) : model(model), mesh(mesh) {}

  puml::Mesh run() {
    extractVertices();
    extractCells(hasEdgeNodes());
    extractGroups();
    extractBoundaries();
    return std::move(result);
  }

  private:
  void extractVertices() {
    std::vector<double> coordinates;
    std::size_t count = 0;
    forEachPart(mesh, [&](pMesh part) {
      forEachVertex(part, [&](pVertex vertex) {
        EN_setID((pEntity)vertex, count);
        const auto position = coordinatesOf(vertex);
        coordinates.insert(coordinates.end(), position.begin(), position.end());
        ++count;
      });
    });
    logInfo() << "Local vertices (with duplicates):" << count;

    // the parts share vertices
    auto filtered = filterVertices(coordinates, MPI_COMM_WORLD);
    result.geometry = std::move(filtered.coordinates);
    vertexIds = std::move(filtered.ids);
    logInfo() << "Local vertices (after filtering):" << result.vertexCount();
  }

  /**
   * Whether any edge of the whole mesh has a node besides its vertices.
   */
  bool hasEdgeNodes() {
    int most = 0;
    forEachPart(mesh, [&](pMesh part) {
      forEachEdge(part, [&](pEdge edge) { most = std::max<int>(most, E_numPoints(edge)); });
    });
    MPI_Allreduce(MPI_IN_PLACE, &most, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (most > 1) {
      logError() << "The mesh has edges with" << most
                 << "nodes besides their vertices, but only elements of order 2 are supported";
    }
    return most > 0;
  }

  void extractCells(bool highOrder) {
    forEachPart(mesh, [&](pMesh part) {
      forEachRegion(M_regionIter(part), [&](pRegion region) {
        if (!isOwned(region)) {
          return;
        }
        EN_setID((pEntity)region, result.cellTypes.size());
        const auto cell = cellOf(region);
        result.cellTypes.push_back(cell.type);
        connectivityStart.push_back(result.connectivity.size());
        for (std::size_t i = 0; i < cell.vertexCount; ++i) {
          result.connectivity.push_back(globalIdOf(cell.vertices[i]));
        }
        faceStart.push_back(result.boundaries.size());
        result.boundaries.resize(result.boundaries.size() + puml::shapeOf(cell.type).faceCount);
        if (highOrder) {
          result.orders.push_back(extractEdgeNodes(region, cell) ? 2 : 1);
        }
      });
    });
    logInfo() << "Local cells:" << result.cellTypes.size();
  }

  /**
   * Adds the nodes of a cell of order 2, i.e. if any of its edges has a node; its other edges are
   * straight. Returns false if the cell is linear.
   */
  bool extractEdgeNodes(pRegion region, const Cell& cell) {
    std::array<puml::QuadraticCell::Point, puml::MaxCellVertices> vertices{};
    std::transform(cell.vertices.begin(), cell.vertices.begin() + cell.vertexCount,
                   vertices.begin(), coordinatesOf);
    puml::QuadraticCell quadratic(cell.type, vertices);

    const auto placeOf = [&](pVertex vertex) -> std::size_t {
      return std::distance(cell.vertices.begin(),
                           std::find(cell.vertices.begin(), cell.vertices.end(), vertex));
    };
    bool hasNodes = false;
    forEachItem<pEdge>(R_edges(region, 1), [&](pEdge edge) {
      if (E_numPoints(edge) > 0) {
        puml::QuadraticCell::Point node{};
        P_coord(E_point(edge, 0), node.data());
        if (!quadratic.setEdgeNode(placeOf(E_vertex(edge, 0)), placeOf(E_vertex(edge, 1)), node)) {
          logError() << "An edge of a cell does not connect two of its vertices";
        }
        hasNodes = true;
      }
    });
    if (hasNodes) {
      quadratic.appendNodes(result.highOrderGeometry);
    }
    return hasNodes;
  }

  /**
   * The group of a cell is the place of its region among those of the model, from 0 on.
   */
  void extractGroups() {
    result.groups.resize(result.cellTypes.size());
    forEachPart(mesh, [&](pMesh part) {
      int group = 0;
      forEachModelRegion(model, [&](pGRegion modelRegion) {
        forEachRegion(M_classifiedRegionIter(part, modelRegion), [&](pRegion region) {
          if (isOwned(region)) {
            result.groups[EN_id((pEntity)region)] = group;
          }
        });
        ++group;
      });
    });
  }

  void extractBoundaries() {
    const auto boundaries = boundariesOf(model);
    forEachPart(mesh, [&](pMesh part) {
      for (const auto& [modelFace, condition] : boundaries) {
        forEachFaceOn(part, modelFace, [&, condition = condition](pFace face) {
          // the cells on both sides, as far as there are any on this rank
          for (int side = 0; side < 2; ++side) {
            pRegion region = F_region(face, side);
            if (region != nullptr && isOwned(region)) {
              setBoundary(region, face, condition);
            }
          }
        });
      }
    });
  }

  void setBoundary(pRegion region, pFace face, int condition) {
    std::array<std::uint64_t, puml::MaxFaceVertices> faceVertices{};
    std::size_t count = 0;
    forEachItem<pVertex>(F_vertices(face, 1), [&](pVertex vertex) {
      if (count < faceVertices.size()) {
        faceVertices[count] = globalIdOf(vertex);
      }
      ++count;
    });

    const auto cell = static_cast<std::size_t>(EN_id((pEntity)region));
    const auto& shape = puml::shapeOf(result.cellTypes[cell]);
    const auto* cellVertices = &result.connectivity[connectivityStart[cell]];
    for (std::size_t f = 0; f < shape.faceCount; ++f) {
      const auto* begin = faceVertices.data();
      const auto* end = begin + shape.faceVertexCount[f];
      const bool matches =
          count == shape.faceVertexCount[f] &&
          std::all_of(shape.faceVertices[f].begin(), shape.faceVertices[f].begin() + count,
                      [&](std::size_t v) { return std::find(begin, end, cellVertices[v]) != end; });
      if (matches) {
        result.boundaries[faceStart[cell] + f] = condition;
        return;
      }
    }
    logError() << "A face with a boundary condition is none of the faces of the cell beside it";
  }

  std::uint64_t globalIdOf(pVertex vertex) const { return vertexIds[EN_id((pEntity)vertex)]; }

  pGModel model;
  pParMesh mesh;
  /** The global number of every vertex of the rank */
  std::vector<std::uint64_t> vertexIds;
  puml::Mesh result;
  /** Where the vertices and the faces of every cell start */
  std::vector<std::size_t> connectivityStart;
  std::vector<std::size_t> faceStart;
};

} // namespace

puml::Mesh extractMesh(pGModel model, pParMesh mesh) {
  logInfo() << "Iterating over mesh to get data...";
  return Extraction(model, mesh).run();
}

} // namespace simmodsuite
