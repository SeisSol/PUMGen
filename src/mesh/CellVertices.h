// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_MESH_CELLVERTICES_H_
#define PUMGEN_SRC_MESH_CELLVERTICES_H_

#include <mpi.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "CellType.h"
#include "Mesh.h"

namespace puml {

/**
 * The vertices of the cells of a rank. What a mesh stores for every vertex is only on the rank
 * which holds it; for the vertices of other ranks, it is fetched once.
 */
class CellVertices {
  public:
  /**
   * The mesh has to outlive this object, and all vertices of its cells have to exist. Collective.
   */
  CellVertices(const Mesh& mesh, MPI_Comm comm);

  [[nodiscard]] std::size_t cellCount() const { return mesh.cellCount(); }
  [[nodiscard]] CellType type(std::size_t cell) const { return mesh.cellTypes[cell]; }

  /** Whether any vertices of the whole mesh are identified with others */
  [[nodiscard]] bool isPeriodic() const { return periodic; }

  /** The numbers of the vertices of a cell, as many as its kind has */
  [[nodiscard]] const std::uint64_t* numbers(std::size_t cell) const {
    return &mesh.connectivity[firstVertex(cell)];
  }

  /** The coordinates of the vertices of a cell, as many as its kind has */
  [[nodiscard]] std::array<std::array<double, 3>, MaxCellVertices>
  coordinates(std::size_t cell) const;

  /**
   * The vertices which those of a cell are identified with, as many as its kind has; in a mesh
   * which is not periodic, they are the ones of the cell
   */
  [[nodiscard]] std::array<std::uint64_t, MaxCellVertices> identified(std::size_t cell) const;

  private:
  [[nodiscard]] std::size_t firstVertex(std::size_t cell) const {
    return offsets.empty() ? cell * verticesPerCell : offsets[cell];
  }

  const Mesh& mesh;
  /** Where the vertices of every cell begin; empty for cells of one kind */
  std::vector<std::size_t> offsets;
  std::size_t verticesPerCell = 0;
  bool periodic = false;
  /**
   * Where to find what belongs to the vertices of the cells: the number of a vertex on this rank,
   * or behind these, its place among the fetched ones
   */
  std::vector<std::uint32_t> places;
  std::vector<std::array<double, 3>> fetchedCoordinates;
  std::vector<std::uint64_t> fetchedIdentify;
};

} // namespace puml

#endif // PUMGEN_SRC_MESH_CELLVERTICES_H_
