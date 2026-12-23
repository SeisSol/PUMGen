// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_MESH_MESHCHECK_H_
#define PUMGEN_SRC_MESH_MESHCHECK_H_

#include <mpi.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "CellVertices.h"
#include "ConditionCounts.h"
#include "Mesh.h"

namespace puml {

/**
 * What may be wrong with a mesh.
 */
enum class Defect : std::uint8_t {
  /** The mesh has no cells */
  NoCells,
  /** A cell has a vertex whose coordinates are not finite */
  InvalidCoordinates,
  /** A cell has the same vertex more than once */
  RepeatedVertex,
  /** A cell has two vertices which are the same one in the periodic mesh */
  ThinPeriodicMesh,
  /** The vertices of a cell are in the order of a mirrored one, so that its volume is negative */
  MirroredCell,
  /** A cell has no volume, at least at one of its corners */
  FlatCell,
  /** A cell is turned inside out at some of its corners, but not at all of them */
  FoldedCell,
  /** More than two cells have the same face, so that the neighbor of a cell is ambiguous */
  CrowdedFace,
  /** Both cells of a face are on the same side of it, whatever the order of their vertices is */
  OverlappingCells,
  /** A face has the periodic boundary condition, but only one cell */
  LonePeriodicFace,

  // those above are errors; the parameter file of SeisSol may give the boundary conditions another
  // meaning, for which those below are correct

  /** A face has only one cell, though its boundary condition is one between two cells */
  MissingNeighbor,
  /** A face has two cells, though its boundary condition is one of the boundary of the domain */
  UnexpectedNeighbor,
  /** The cells of a face have different boundary conditions for it */
  UnequalConditions,
  /** The boundary condition of a face has no meaning */
  UnknownCondition,
  /** A vertex has the coordinates of another one; only looked for if there are missing neighbors */
  CoincidentVertices,
};
constexpr std::size_t DefectCount = static_cast<std::size_t>(Defect::CoincidentVertices) + 1;

/** Whether SeisSol cannot use a mesh with such a defect, however it is configured */
constexpr bool isError(Defect defect) { return defect <= Defect::LonePeriodicFace; }

/** A cell, or a face of it, which has a defect */
struct DefectExample {
  /** The number of the cell in the whole mesh */
  std::uint64_t cell;
  /** The number of the face in the cell; -1 for the cell itself */
  int face;
  int condition;
  /** The middle of the cell or of the face */
  std::array<double, 3> position;
};

struct Finding {
  Defect defect;
  /** How many cells, faces or vertices have the defect */
  std::uint64_t count;
  /** The first of them */
  std::vector<DefectExample> examples;
};

struct MeshCheckResult {
  bool periodic = false;
  std::uint64_t cells = 0;
  /** What is wrong, in the order of the defects */
  std::vector<Finding> findings;
  /** The boundary conditions of the faces with one cell */
  ConditionCounts outerFaces;
  /** The boundary conditions of the faces between cells, which count once */
  ConditionCounts innerFaces;
};

/**
 * Ends the program if a cell has a vertex which does not exist; nothing can be done with such a
 * mesh. Collective.
 */
void checkVertexNumbers(const Mesh& mesh, MPI_Comm comm);

/**
 * Looks for everything that is wrong with a mesh. The result is the same on all ranks. Collective.
 *
 * @param vertices The vertices of the cells of this mesh
 * @param facesPerRound About so many faces of every rank are matched at a time, unless there are
 *                      too many of them; it only changes how much memory is needed
 */
MeshCheckResult checkMesh(const Mesh& mesh, const CellVertices& vertices, MPI_Comm comm,
                          std::size_t facesPerRound = std::size_t{1} << 20);

/**
 * Prints the result of a check, and returns whether SeisSol can use the mesh, if it is configured
 * for the boundary conditions.
 */
bool reportMeshCheck(const MeshCheckResult& result);

} // namespace puml

#endif // PUMGEN_SRC_MESH_MESHCHECK_H_
