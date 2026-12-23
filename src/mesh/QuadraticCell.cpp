// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#include "QuadraticCell.h"

namespace puml {

namespace {

/**
 * Where gmsh places the nodes of a complete cell of order 2 behind its vertices: first those on the
 * edges, then those in the quadrilateral faces, and last the one of a hexahedron in its middle.
 */
struct NodeOrder {
  std::array<std::array<std::size_t, 2>, MaxCellEdges> edges;
  std::size_t quadrilateralCount;
  std::array<std::array<std::size_t, 4>, MaxCellFaces> quadrilaterals;
  bool hasCenter;
};

constexpr NodeOrder TetrahedronNodes{
    {{{0, 1}, {1, 2}, {0, 2}, {0, 3}, {2, 3}, {1, 3}}}, 0, {}, false};

constexpr NodeOrder HexahedronNodes{
    {{{0, 1},
      {0, 3},
      {0, 4},
      {1, 2},
      {1, 5},
      {2, 3},
      {2, 6},
      {3, 7},
      {4, 5},
      {4, 7},
      {5, 6},
      {6, 7}}},
    6,
    {{{0, 3, 2, 1}, {0, 1, 5, 4}, {0, 4, 7, 3}, {1, 2, 6, 5}, {2, 3, 7, 6}, {4, 5, 6, 7}}},
    true};

constexpr NodeOrder WedgeNodes{
    {{{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 4}, {2, 5}, {3, 4}, {3, 5}, {4, 5}}},
    3,
    {{{0, 1, 4, 3}, {0, 3, 5, 2}, {1, 2, 5, 4}}},
    false};

constexpr NodeOrder PyramidNodes{
    {{{0, 1}, {0, 3}, {0, 4}, {1, 2}, {1, 4}, {2, 3}, {2, 4}, {3, 4}}}, 1, {{{0, 3, 2, 1}}}, false};

constexpr const NodeOrder& nodeOrderOf(CellType type) {
  switch (type) {
  case CellType::Hexahedron:
    return HexahedronNodes;
  case CellType::Wedge:
    return WedgeNodes;
  case CellType::Pyramid:
    return PyramidNodes;
  case CellType::Tetrahedron:
  default:
    return TetrahedronNodes;
  }
}

void add(QuadraticCell::Point& sum, double factor, const QuadraticCell::Point& point) {
  for (std::size_t d = 0; d < sum.size(); ++d) {
    sum[d] += factor * point[d];
  }
}

} // namespace

QuadraticCell::QuadraticCell(CellType type, const std::array<Point, MaxCellVertices>& vertices)
    : type(type), vertices(vertices) {
  const auto& order = nodeOrderOf(type);
  for (std::size_t e = 0; e < shapeOf(type).edgeCount; ++e) {
    for (const auto v : order.edges[e]) {
      add(edgeNodes[e], 0.5, vertices[v]);
    }
  }
}

std::size_t QuadraticCell::edgeIndex(std::size_t a, std::size_t b) const {
  const auto& edges = nodeOrderOf(type).edges;
  const auto count = shapeOf(type).edgeCount;
  for (std::size_t e = 0; e < count; ++e) {
    if ((edges[e][0] == a && edges[e][1] == b) || (edges[e][0] == b && edges[e][1] == a)) {
      return e;
    }
  }
  return count;
}

bool QuadraticCell::setEdgeNode(std::size_t a, std::size_t b, const Point& node) {
  const auto edge = edgeIndex(a, b);
  if (edge == shapeOf(type).edgeCount) {
    return false;
  }
  edgeNodes[edge] = node;
  return true;
}

void QuadraticCell::appendNodes(std::vector<double>& coordinates) const {
  const auto append = [&](const Point& node) {
    coordinates.insert(coordinates.end(), node.begin(), node.end());
  };
  const auto& order = nodeOrderOf(type);
  const auto& shape = shapeOf(type);

  for (std::size_t e = 0; e < shape.edgeCount; ++e) {
    append(edgeNodes[e]);
  }
  // the shape functions of the serendipity quadrilateral and hexahedron in their middle
  for (std::size_t f = 0; f < order.quadrilateralCount; ++f) {
    const auto& face = order.quadrilaterals[f];
    Point node{};
    for (std::size_t i = 0; i < face.size(); ++i) {
      add(node, -0.25, vertices[face[i]]);
      add(node, 0.5, edgeNodes[edgeIndex(face[i], face[(i + 1) % face.size()])]);
    }
    append(node);
  }
  if (order.hasCenter) {
    Point node{};
    for (std::size_t v = 0; v < shape.vertexCount; ++v) {
      add(node, -0.25, vertices[v]);
    }
    for (std::size_t e = 0; e < shape.edgeCount; ++e) {
      add(node, 0.25, edgeNodes[e]);
    }
    append(node);
  }
}

} // namespace puml
