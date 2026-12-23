// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_OUTPUT_BOUNDARYFORMAT_H_
#define PUMGEN_SRC_OUTPUT_BOUNDARYFORMAT_H_

#include <mpi.h>

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "mesh/CellType.h"

namespace puml {

enum class BoundaryType {
  /** An integer of 32 bits per cell, with 8 bits for each of its four faces */
  Packed32,
  /** An integer of 64 bits per cell, with 16 bits for each of its four faces */
  Packed64,
  /** An integer of 32 bits per face */
  PerFace,
};

/**
 * How a mesh file stores the boundary conditions of the faces.
 */
struct BoundaryFormat {
  /** As in the attribute boundary-format */
  std::string name;
  /** The bits per face if the faces of a cell share an integer, 0 otherwise */
  int bitsPerFace = 0;
  /** The number of integers per cell if every face has its own; those a cell does not need are 0 */
  std::size_t facesPerCell = 0;
};

/**
 * The format for a mesh of cells of up to maxFaces faces. Unless a type is given, it packs the
 * faces if there are not too many of them.
 */
BoundaryFormat boundaryFormatFor(std::optional<BoundaryType> type, std::size_t maxFaces);

/** Ends the program if a boundary condition of a rank does not fit into the format. Collective. */
void checkBoundaries(const std::vector<int>& faces, const BoundaryFormat& format, MPI_Comm comm);

/**
 * Packs the boundary conditions of the first four faces of every cell into one integer, with
 * bitsPerFace bits per face, the first face in the lowest bits. The faces hold as many conditions
 * per cell as its kind has faces, all of which have to fit.
 */
std::vector<std::uint64_t> packBoundaries(const std::vector<int>& faces,
                                          const std::vector<CellType>& cellTypes, int bitsPerFace);

/**
 * The boundary conditions of every cell in facesPerCell columns, 0 behind the faces of a cell.
 */
std::vector<std::int32_t> boundariesPerFace(const std::vector<int>& faces,
                                            const std::vector<CellType>& cellTypes,
                                            std::size_t facesPerCell);

} // namespace puml

#endif // PUMGEN_SRC_OUTPUT_BOUNDARYFORMAT_H_
