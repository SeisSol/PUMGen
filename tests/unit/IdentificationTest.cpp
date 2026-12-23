// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause

#include "doctest/extensions/doctest_mpi.h"

#include <cstddef>
#include <cstdint>
#include <vector>

#include "mesh/Identification.h"

namespace {
using Vertices = std::vector<std::uint64_t>;

// 5 is linked to two vertices, and 7 to one of them; 3 and 4 only to each other
const Vertices Expected = {0, 1, 1, 3, 3, 1, 6, 1};
} // namespace

TEST_CASE("Vertices are the same if they are linked over several pairs") {
  CHECK(puml::identifyVertices({{5, 1}, {5, 2}, {7, 2}, {4, 3}}, 8) == Expected);
  CHECK(puml::identifyVertices({{2, 7}, {3, 4}, {2, 5}, {1, 5}, {5, 2}, {6, 6}}, 8) == Expected);
  CHECK(puml::identifyVertices({{0, 4}, {4, 3}, {3, 2}, {2, 1}}, 5) == Vertices{0, 0, 0, 0, 0});
  CHECK(puml::identifyVertices({}, 3) == Vertices{0, 1, 2});
}

MPI_TEST_CASE("The vertices of a distributed mesh are linked by the pairs of all ranks", 3) {
  // rank 1 has none of the vertices
  const std::vector<std::size_t> counts = {3, 0, 5};
  const std::vector<std::vector<puml::VertexPair>> pairs = {
      {{5, 1}}, {{5, 2}, {3, 4}, {5, 1}}, {{7, 2}, {4, 3}}};
  const auto identify = puml::identifyVertices(pairs[test_rank], counts[test_rank], test_comm);

  const std::vector<std::size_t> first = {0, 3, 3};
  const auto begin = Expected.begin() + static_cast<std::ptrdiff_t>(first[test_rank]);
  CHECK(identify == Vertices(begin, begin + static_cast<std::ptrdiff_t>(counts[test_rank])));
}
