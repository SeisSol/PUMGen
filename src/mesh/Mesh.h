// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause

#ifndef PUMGEN_SRC_MESH_MESH_H_
#define PUMGEN_SRC_MESH_MESH_H_

#include <cstddef>
#include <cstdint>
#include <vector>

#include "CellType.h"
#include "PhysicalName.h"

namespace puml {

/**
 * A mesh, or the part of a distributed mesh which a rank holds: a contiguous range of the cells and
 * a contiguous range of the vertices. The vertices are numbered throughout the whole mesh, those of
 * the rank 0 first.
 */
struct Mesh {
  /** The kind of every cell */
  std::vector<CellType> cellTypes;
  /** The vertices of all cells, one cell after the other */
  std::vector<std::uint64_t> connectivity;
  /** Three coordinates per vertex */
  std::vector<double> geometry;
  std::vector<int> groups;
  /** The boundary condition of every face, one cell after the other */
  std::vector<int> boundaries;
  /** The vertex every vertex is identified with, for periodic meshes; empty otherwise */
  std::vector<std::uint64_t> identify;
  /** The order of every cell; empty if the mesh has only linear cells */
  std::vector<std::uint8_t> orders;
  /**
   * The coordinates of the nodes of every cell except its vertices, in the order of gmsh, one cell
   * after the other; how many a cell has follows from its kind and order
   */
  std::vector<double> highOrderGeometry;
  /** The names of the groups and boundary conditions, the same on all ranks */
  std::vector<PhysicalName> physicalNames;

  [[nodiscard]] std::size_t cellCount() const { return cellTypes.size(); }
  [[nodiscard]] std::size_t vertexCount() const { return geometry.size() / 3; }
};

/**
 * A mesh of linear tetrahedra, whose arrays have the right size but hold only zeros.
 */
inline Mesh tetrahedra(std::size_t cells, std::size_t vertices) {
  const auto& shape = shapeOf(CellType::Tetrahedron);
  Mesh mesh;
  mesh.cellTypes.assign(cells, shape.type);
  mesh.connectivity.resize(cells * shape.vertexCount);
  mesh.geometry.resize(vertices * 3);
  mesh.groups.resize(cells);
  mesh.boundaries.resize(cells * shape.faceCount);
  return mesh;
}

} // namespace puml

#endif // PUMGEN_SRC_MESH_MESH_H_
