// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_MESH_FACEKEY_H_
#define PUMGEN_SRC_MESH_FACEKEY_H_

#include <array>
#include <cstdint>
#include <limits>

#include "CellType.h"

namespace puml {

/** Fills up the keys of faces of three vertices */
constexpr std::uint64_t NoVertex = std::numeric_limits<std::uint64_t>::max();

/**
 * The vertices of a face in ascending order, which are the same for both cells of the face.
 */
using FaceKey = std::array<std::uint64_t, MaxFaceVertices>;

/**
 * The key of a face of a cell with the given vertices.
 */
FaceKey faceKey(const CellShape& shape, std::size_t face, const std::uint64_t* cellVertices);

std::uint64_t hashFace(const FaceKey& key);

} // namespace puml

#endif // PUMGEN_SRC_MESH_FACEKEY_H_
