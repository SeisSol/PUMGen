// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause

#include "doctest/extensions/doctest_mpi.h"

#include <array>
#include <cstddef>
#include <vector>

#include "mesh/CellType.h"
#include "mesh/QuadraticCell.h"

using puml::CellType;
using Point = puml::QuadraticCell::Point;

namespace {
/**
 * The nodes of the complete reference cells of order 2, vertices first, as
 * gmsh.model.mesh.getElementProperties gives them for the types 11 to 14.
 */
std::vector<Point> referenceNodes(CellType type) {
  switch (type) {
  case CellType::Hexahedron:
    return {{-1, -1, -1}, {1, -1, -1}, {1, 1, -1},  {-1, 1, -1}, {-1, -1, 1}, {1, -1, 1},
            {1, 1, 1},    {-1, 1, 1},  {0, -1, -1}, {-1, 0, -1}, {-1, -1, 0}, {1, 0, -1},
            {1, -1, 0},   {0, 1, -1},  {1, 1, 0},   {-1, 1, 0},  {0, -1, 1},  {-1, 0, 1},
            {1, 0, 1},    {0, 1, 1},   {0, 0, -1},  {0, -1, 0},  {-1, 0, 0},  {1, 0, 0},
            {0, 1, 0},    {0, 0, 1},   {0, 0, 0}};
  case CellType::Wedge:
    return {{0, 0, -1},   {1, 0, -1},   {0, 1, -1},    {0, 0, 1},      {1, 0, 1},   {0, 1, 1},
            {0.5, 0, -1}, {0, 0.5, -1}, {0, 0, 0},     {0.5, 0.5, -1}, {1, 0, 0},   {0, 1, 0},
            {0.5, 0, 1},  {0, 0.5, 1},  {0.5, 0.5, 1}, {0.5, 0, 0},    {0, 0.5, 0}, {0.5, 0.5, 0}};
  case CellType::Pyramid:
    return {{-1, -1, 0}, {1, -1, 0},      {1, 1, 0},         {-1, 1, 0}, {0, 0, 1},
            {0, -1, 0},  {-1, 0, 0},      {-0.5, -0.5, 0.5}, {1, 0, 0},  {0.5, -0.5, 0.5},
            {0, 1, 0},   {0.5, 0.5, 0.5}, {-0.5, 0.5, 0.5},  {0, 0, 0}};
  case CellType::Tetrahedron:
  default:
    return {{0, 0, 0},     {1, 0, 0},   {0, 1, 0},   {0, 0, 1},     {0.5, 0, 0},
            {0.5, 0.5, 0}, {0, 0.5, 0}, {0, 0, 0.5}, {0, 0.5, 0.5}, {0.5, 0, 0.5}};
  }
}

std::array<Point, puml::MaxCellVertices> verticesOf(CellType type,
                                                    const std::vector<Point>& nodes) {
  std::array<Point, puml::MaxCellVertices> vertices{};
  for (std::size_t v = 0; v < puml::shapeOf(type).vertexCount; ++v) {
    vertices[v] = nodes[v];
  }
  return vertices;
}

void checkNodes(CellType type, const puml::QuadraticCell& cell, const std::vector<Point>& nodes) {
  std::vector<double> coordinates;
  cell.appendNodes(coordinates);
  const auto vertexCount = puml::shapeOf(type).vertexCount;
  REQUIRE(nodes.size() == puml::lagrangeNodeCount(type, 2));
  REQUIRE(coordinates.size() == 3 * (nodes.size() - vertexCount));
  for (std::size_t n = vertexCount; n < nodes.size(); ++n) {
    for (std::size_t d = 0; d < 3; ++d) {
      CAPTURE(n);
      CAPTURE(d);
      CHECK(coordinates[3 * (n - vertexCount) + d] == doctest::Approx(nodes[n][d]));
    }
  }
}

/** A map of degree 2, which serendipity cells of all kinds reproduce */
Point curve(const Point& p) {
  const auto [x, y, z] = p;
  return {x + 0.1 * y * y - 0.05 * x * z, 2 * y + 0.2 * x * z + 0.1 * z * z,
          z - 0.1 * x * x + 0.05 * x * y + 0.02 * y * z};
}
} // namespace

TEST_CASE("A quadratic cell with straight edges has its nodes where gmsh has them") {
  for (const auto& shape : puml::CellShapes) {
    CAPTURE(shape.name);
    const auto nodes = referenceNodes(shape.type);
    checkNodes(shape.type, puml::QuadraticCell(shape.type, verticesOf(shape.type, nodes)), nodes);
  }
}

TEST_CASE("The nodes in faces and cells follow the curved edges") {
  for (const auto& shape : puml::CellShapes) {
    CAPTURE(shape.name);
    const auto reference = referenceNodes(shape.type);
    std::vector<Point> nodes;
    for (const auto& node : reference) {
      nodes.push_back(curve(node));
    }
    puml::QuadraticCell cell(shape.type, verticesOf(shape.type, nodes));
    // the edges in the order of CellShape and in both directions, as a mesh generator may give them
    for (std::size_t e = 0; e < shape.edgeCount; ++e) {
      const auto [a, b] = shape.edgeVertices[e];
      Point middle{};
      for (std::size_t d = 0; d < 3; ++d) {
        middle[d] = (reference[a][d] + reference[b][d]) / 2;
      }
      CHECK((e % 2 == 0 ? cell.setEdgeNode(a, b, curve(middle))
                        : cell.setEdgeNode(b, a, curve(middle))));
    }
    checkNodes(shape.type, cell, nodes);
  }
}

TEST_CASE("Two vertices without an edge between them are told") {
  const auto nodes = referenceNodes(CellType::Hexahedron);
  puml::QuadraticCell cell(CellType::Hexahedron, verticesOf(CellType::Hexahedron, nodes));
  CHECK(cell.setEdgeNode(0, 1, {}));
  CHECK_FALSE(cell.setEdgeNode(0, 2, {}));
  CHECK_FALSE(cell.setEdgeNode(0, 6, {}));
  CHECK_FALSE(cell.setEdgeNode(3, 3, {}));
}
