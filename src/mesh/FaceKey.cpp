// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#include "FaceKey.h"

#include <algorithm>
#include <cstddef>

namespace puml {

namespace {
std::uint64_t mix(std::uint64_t value) {
  // splitmix64 finalizer
  value ^= value >> 30;
  value *= 0xbf58476d1ce4e5b9ULL;
  value ^= value >> 27;
  value *= 0x94d049bb133111ebULL;
  value ^= value >> 31;
  return value;
}
} // namespace

FaceKey faceKey(const CellShape& shape, std::size_t face, const std::uint64_t* cellVertices) {
  FaceKey key;
  key.fill(NoVertex);
  for (std::size_t k = 0; k < shape.faceVertexCount[face]; ++k) {
    key[k] = cellVertices[shape.faceVertices[face][k]];
  }
  std::sort(key.begin(), key.end());
  return key;
}

std::uint64_t hashFace(const FaceKey& key) {
  return mix(mix(mix(mix(key[0]) ^ key[1]) ^ key[2]) ^ key[3]);
}

} // namespace puml
