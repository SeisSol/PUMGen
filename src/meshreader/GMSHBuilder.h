// SPDX-FileCopyrightText: 2020 SeisSol Group
// SPDX-FileCopyrightText: 2020 Ludwig-Maximilians-Universität München
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_MESHREADER_GMSHBUILDER_H_
#define PUMGEN_SRC_MESHREADER_GMSHBUILDER_H_

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "GMSHMeshBuilder.h"
#include "mesh/CellType.h"
#include "mesh/FaceKey.h"
#include "mesh/Mesh.h"
#include "mesh/PhysicalName.h"

namespace puml {

/**
 * Collects what the parsers read: all nodes, the cells of any kind and order, and the faces of the
 * surface mesh with their boundary conditions.
 */
class GMSHBuilder : public GMSHMeshBuilder {
  public:
  std::vector<std::array<double, 3>> vertices;
  std::vector<std::size_t> identify;

  std::vector<CellType> cellTypes;
  std::vector<std::uint8_t> cellOrders;
  /** The nodes of all cells, one cell after the other; a cell has as many as its kind and order */
  std::vector<std::uint64_t> cellNodes;
  std::vector<int> groups;

  /** The faces of the surface mesh */
  std::vector<FaceKey> facets;
  std::vector<int> bcs;

  std::vector<PhysicalName> physicalNames;

  void setNumVertices(std::size_t numVertices) override;
  void setVertex(long id, const std::array<double, 3>& x) override;
  void setNumElements(std::size_t numElements) override;
  void addElement(long type, long tag, long* node, std::size_t numNodes) override;
  void addVertexLink(std::size_t vertex, std::size_t linkVertex) override;
  void addPhysicalName(int dimension, long tag, const std::string& name) override;
  void postprocess() override;

  /** Whether a cell is of an order higher than one */
  [[nodiscard]] bool hasHighOrder() const;

  private:
  void resizeIdentifyIfNeeded(std::size_t newSize);
};

/**
 * Turns what the parser read into the mesh to write, consuming the builder. In a mesh with cells of
 * higher order, the vertices are the nodes that are a vertex of a cell, numbered in the order of
 * the nodes; the other nodes of a cell go to its higher-order geometry. The boundary conditions of
 * the surface mesh are assigned to the faces of the cells.
 */
Mesh prepareMesh(GMSHBuilder& builder);

} // namespace puml

#endif // PUMGEN_SRC_MESHREADER_GMSHBUILDER_H_
