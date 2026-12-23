// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_MESH_QUADRATICCELL_H_
#define PUMGEN_SRC_MESH_QUADRATICCELL_H_

#include <array>
#include <cstddef>
#include <vector>

#include "CellType.h"

namespace puml {

/**
 * A cell of order 2 given by its vertices and one node on every edge (a serendipity cell), as mesh
 * generators provide it which place no nodes elsewhere. The complete cell has further nodes in the
 * middle of its quadrilateral faces, and a hexahedron one in its own middle. They are placed where
 * the given nodes map these points, such that both cells have the same geometry.
 */
class QuadraticCell {
  public:
  using Point = std::array<double, 3>;

  /**
   * Starts with straight edges. The vertices are in the order of CellShape.
   */
  QuadraticCell(CellType type, const std::array<Point, MaxCellVertices>& vertices);

  /**
   * Sets the node on the edge between two vertices, which are given by their places in the cell.
   * Returns false if the cell has no such edge.
   */
  bool setEdgeNode(std::size_t a, std::size_t b, const Point& node);

  /**
   * Appends the coordinates of all nodes of the complete cell but its vertices, in the order of
   * gmsh.
   */
  void appendNodes(std::vector<double>& coordinates) const;

  private:
  /** The place of an edge in the order of gmsh; the number of edges if there is no such edge */
  [[nodiscard]] std::size_t edgeIndex(std::size_t a, std::size_t b) const;

  CellType type;
  std::array<Point, MaxCellVertices> vertices;
  /** In the order of gmsh */
  std::array<Point, MaxCellEdges> edgeNodes{};
};

} // namespace puml

#endif // PUMGEN_SRC_MESH_QUADRATICCELL_H_
