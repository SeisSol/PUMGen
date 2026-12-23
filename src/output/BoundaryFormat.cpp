// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#include "BoundaryFormat.h"

#include <algorithm>

#include "utils/logger.h"

namespace puml {

namespace {
/** The number of faces which share an integer in the packed formats */
constexpr std::size_t PackedFaces = 4;
} // namespace

BoundaryFormat boundaryFormatFor(std::optional<BoundaryType> type, std::size_t maxFaces) {
  const auto chosen =
      type.value_or(maxFaces > PackedFaces ? BoundaryType::PerFace : BoundaryType::Packed32);
  BoundaryFormat format;
  switch (chosen) {
  case BoundaryType::Packed32:
    format = {"i32", 8, 0};
    logInfo() << "Using 32-bit integer boundary type conditions, or 8 bit per face (i32).";
    break;
  case BoundaryType::Packed64:
    format = {"i64", 16, 0};
    logInfo() << "Using 64-bit integer boundary type conditions, or 16 bit per face (i64).";
    break;
  case BoundaryType::PerFace:
    format.facesPerCell = std::max(maxFaces, PackedFaces);
    format.name = "i32x" + std::to_string(format.facesPerCell);
    logInfo() << "Using 32-bit integer per boundary face (" << format.name << ").";
    break;
  }
  if (format.bitsPerFace > 0 && maxFaces > PackedFaces) {
    logError() << "The boundary format" << format.name
               << "packs four faces per cell, but the mesh has cells with" << maxFaces
               << "faces; --boundarytype=i32x4 stores one integer per face.";
  }
  return format;
}

void checkBoundaries(const std::vector<int>& faces, const BoundaryFormat& format, MPI_Comm comm) {
  if (format.bitsPerFace == 0) {
    return;
  }
  int smallest = 0;
  int largest = 0;
  for (const int value : faces) {
    smallest = std::min(smallest, value);
    largest = std::max(largest, value);
  }
  MPI_Allreduce(MPI_IN_PLACE, &smallest, 1, MPI_INT, MPI_MIN, comm);
  MPI_Allreduce(MPI_IN_PLACE, &largest, 1, MPI_INT, MPI_MAX, comm);

  const int limit = (1 << format.bitsPerFace) - 1;
  if (smallest < 0) {
    logError() << "The boundary condition" << smallest << "is negative";
  }
  if (largest > limit) {
    logError() << "The boundary condition" << largest << "is larger than" << limit
               << ", where the format" << format.name
               << "ends; --boundarytype=i64 takes numbers up to 65535, and i32x4 any number.";
  }
}

std::vector<std::uint64_t> packBoundaries(const std::vector<int>& faces,
                                          const std::vector<CellType>& cellTypes, int bitsPerFace) {
  std::vector<std::uint64_t> packed(cellTypes.size(), 0);
  std::size_t first = 0;
  for (std::size_t cell = 0; cell < cellTypes.size(); ++cell) {
    const auto faceCount = shapeOf(cellTypes[cell]).faceCount;
    for (std::size_t face = 0; face < std::min(faceCount, PackedFaces); ++face) {
      packed[cell] |= static_cast<std::uint64_t>(faces[first + face]) << (face * bitsPerFace);
    }
    first += faceCount;
  }
  return packed;
}

std::vector<std::int32_t> boundariesPerFace(const std::vector<int>& faces,
                                            const std::vector<CellType>& cellTypes,
                                            std::size_t facesPerCell) {
  std::vector<std::int32_t> values(cellTypes.size() * facesPerCell, 0);
  std::size_t first = 0;
  for (std::size_t cell = 0; cell < cellTypes.size(); ++cell) {
    const auto faceCount = shapeOf(cellTypes[cell]).faceCount;
    std::copy_n(&faces[first], std::min(faceCount, facesPerCell), &values[cell * facesPerCell]);
    first += faceCount;
  }
  return values;
}

} // namespace puml
