// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause

#include "doctest/extensions/doctest_mpi.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "mesh/CellType.h"
#include "mesh/CellVertices.h"
#include "mesh/ConditionCounts.h"
#include "mesh/FaceKey.h"
#include "mesh/Mesh.h"
#include "mesh/MeshCheck.h"

using puml::CellType;
using puml::ConditionCounts;
using puml::Defect;

namespace {
using Point = std::array<double, 3>;

struct Cell {
  CellType type;
  std::vector<std::uint64_t> vertices;
  /** The boundary conditions of its faces */
  std::vector<int> conditions;
};

struct WholeMesh {
  std::vector<Point> vertices;
  std::vector<Cell> cells;
  std::vector<std::uint64_t> identify;
};

/** The defect, how often it occurs, and the first examples: the cell, and the face or -1 */
struct Expected {
  Defect defect;
  std::uint64_t count;
  std::vector<std::pair<std::uint64_t, int>> examples;
};

/** Gives the boundary condition 1 to faces of a single cell, and none to the others. */
void closeSurface(WholeMesh& whole) {
  const auto keyOf = [&](const Cell& cell, std::size_t face) {
    auto vertices = cell.vertices;
    for (auto& vertex : vertices) {
      vertex = whole.identify.empty() ? vertex : whole.identify[vertex];
    }
    return puml::faceKey(puml::shapeOf(cell.type), face, vertices.data());
  };
  std::map<puml::FaceKey, int> cellsOf;
  for (const auto& cell : whole.cells) {
    for (std::size_t face = 0; face < puml::shapeOf(cell.type).faceCount; ++face) {
      ++cellsOf[keyOf(cell, face)];
    }
  }
  for (auto& cell : whole.cells) {
    cell.conditions.clear();
    for (std::size_t face = 0; face < puml::shapeOf(cell.type).faceCount; ++face) {
      cell.conditions.push_back(cellsOf[keyOf(cell, face)] == 1 ? 1 : 0);
    }
  }
}

/** A hexahedron with a pyramid on top and a wedge at its side, which has a tetrahedron below */
WholeMesh mixedMesh() {
  WholeMesh whole;
  whole.vertices = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0},     {0, 1, 0}, {0, 0, 1}, {1, 0, 1},
                    {1, 1, 1}, {0, 1, 1}, {0.5, 0.5, 2}, {2, 0, 0}, {2, 1, 0}, {1.3, -1, 0.3}};
  whole.cells = {{CellType::Hexahedron, {0, 1, 2, 3, 4, 5, 6, 7}, {}},
                 {CellType::Pyramid, {4, 5, 6, 7, 8}, {}},
                 {CellType::Wedge, {1, 5, 9, 2, 6, 10}, {}},
                 {CellType::Tetrahedron, {1, 9, 5, 11}, {}}};
  closeSurface(whole);
  return whole;
}

/** Hexahedra; the periodic mesh continues at its end in the direction x with its begin. */
WholeMesh boxMesh(std::size_t nx, std::size_t ny, std::size_t nz, bool periodic = false) {
  WholeMesh whole;
  const auto vertex = [&](std::size_t x, std::size_t y, std::size_t z) -> std::uint64_t {
    return x + (nx + 1) * (y + (ny + 1) * z);
  };
  for (std::size_t z = 0; z <= nz; ++z) {
    for (std::size_t y = 0; y <= ny; ++y) {
      for (std::size_t x = 0; x <= nx; ++x) {
        whole.vertices.push_back(
            {static_cast<double>(x), static_cast<double>(y), static_cast<double>(z)});
        if (periodic) {
          whole.identify.push_back(vertex(x % nx, y, z));
        }
        if (x < nx && y < ny && z < nz) {
          whole.cells.push_back({CellType::Hexahedron,
                                 {vertex(x, y, z), vertex(x + 1, y, z), vertex(x + 1, y + 1, z),
                                  vertex(x, y + 1, z), vertex(x, y, z + 1), vertex(x + 1, y, z + 1),
                                  vertex(x + 1, y + 1, z + 1), vertex(x, y + 1, z + 1)},
                                 {}});
        }
      }
    }
  }
  closeSurface(whole);
  return whole;
}

/** Tetrahedra above (1) or below (-1) the same triangle, with the boundary condition 1 */
WholeMesh tetrahedraAtTriangle(const std::vector<int>& sides) {
  WholeMesh whole;
  whole.vertices = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}};
  for (const int side : sides) {
    const std::uint64_t tip = whole.vertices.size();
    whole.vertices.push_back({0, 0, 1.0 * side * static_cast<double>(tip)});
    whole.cells.push_back({CellType::Tetrahedron,
                           side > 0 ? std::vector<std::uint64_t>{0, 1, 2, tip}
                                    : std::vector<std::uint64_t>{0, 2, 1, tip},
                           {}});
  }
  closeSurface(whole);
  return whole;
}

/** Checks a mesh whose cells and vertices are distributed over the ranks. */
puml::MeshCheckResult checkDistributed(const WholeMesh& whole, MPI_Comm comm,
                                       std::size_t facesPerRound) {
  int rank = 0;
  int size = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  const auto isMine = [&](std::size_t i, std::size_t count) {
    return i * static_cast<std::size_t>(size) / count == static_cast<std::size_t>(rank);
  };
  puml::Mesh mesh;
  for (std::size_t i = 0; i < whole.cells.size(); ++i) {
    if (isMine(i, whole.cells.size())) {
      const auto& cell = whole.cells[i];
      REQUIRE(cell.vertices.size() == puml::shapeOf(cell.type).vertexCount);
      REQUIRE(cell.conditions.size() == puml::shapeOf(cell.type).faceCount);
      mesh.cellTypes.push_back(cell.type);
      mesh.groups.push_back(0);
      mesh.connectivity.insert(mesh.connectivity.end(), cell.vertices.begin(), cell.vertices.end());
      mesh.boundaries.insert(mesh.boundaries.end(), cell.conditions.begin(), cell.conditions.end());
    }
  }
  for (std::size_t i = 0; i < whole.vertices.size(); ++i) {
    if (isMine(i, whole.vertices.size())) {
      mesh.geometry.insert(mesh.geometry.end(), whole.vertices[i].begin(), whole.vertices[i].end());
      if (!whole.identify.empty()) {
        mesh.identify.push_back(whole.identify[i]);
      }
    }
  }
  const puml::CellVertices vertices(mesh, comm);
  return puml::checkMesh(mesh, vertices, comm, facesPerRound);
}

void compare(const puml::MeshCheckResult& result, const std::vector<Expected>& expected) {
  REQUIRE(result.findings.size() == expected.size());
  for (std::size_t i = 0; i < expected.size(); ++i) {
    const auto& finding = result.findings[i];
    CHECK(static_cast<int>(finding.defect) == static_cast<int>(expected[i].defect));
    CHECK(finding.count == expected[i].count);
    REQUIRE(finding.examples.size() == expected[i].examples.size());
    for (std::size_t j = 0; j < finding.examples.size(); ++j) {
      CHECK(finding.examples[j].cell == expected[i].examples[j].first);
      CHECK(finding.examples[j].face == expected[i].examples[j].second);
    }
  }
}

/** The findings have to be the same on one rank and on all of them, in one round and in many. */
puml::MeshCheckResult checkFindings(const WholeMesh& whole, const std::vector<Expected>& expected,
                                    MPI_Comm comm) {
  puml::MeshCheckResult result;
  for (const auto ranks : {MPI_COMM_SELF, comm}) {
    for (const std::size_t facesPerRound : {1000000, 1}) {
      result = checkDistributed(whole, ranks, facesPerRound);
      compare(result, expected);
      CHECK(result.cells == whole.cells.size());
      CHECK(result.periodic == !whole.identify.empty());
    }
  }
  return result;
}

/** Puts the vertices of a cell in the order of a mirrored one. */
void mirror(Cell& cell) {
  auto& v = cell.vertices;
  switch (cell.type) {
  case CellType::Hexahedron:
    std::swap(v[5], v[7]);
    [[fallthrough]];
  case CellType::Pyramid:
    std::swap(v[1], v[3]);
    break;
  case CellType::Wedge:
    std::swap(v[4], v[5]);
    [[fallthrough]];
  case CellType::Tetrahedron:
    std::swap(v[1], v[2]);
    break;
  }
}
} // namespace

MPI_TEST_CASE("A mesh without defects has no findings", 3) {
  const auto mixed = checkFindings(mixedMesh(), {}, test_comm);
  CHECK(mixed.outerFaces == ConditionCounts{{1, 14}});
  CHECK(mixed.innerFaces == ConditionCounts{{0, 3}});

  // large enough for several blocks of vertices on every rank
  const auto box = checkFindings(boxMesh(11, 12, 13), {}, test_comm);
  CHECK(box.outerFaces == ConditionCounts{{1, 862}});
  CHECK(box.innerFaces == ConditionCounts{{0, 4717}});
}

MPI_TEST_CASE("Mirrored cells are found, whatever their kind is", 3) {
  for (std::size_t i = 0; i < 4; ++i) {
    CAPTURE(i);
    auto whole = mixedMesh();
    mirror(whole.cells[i]);
    closeSurface(whole);
    // the order of the vertices does not matter for the side of a face where the cell is
    checkFindings(whole, {{Defect::MirroredCell, 1, {{i, -1}}}}, test_comm);
  }

  auto mirrored = mixedMesh();
  for (auto& vertex : mirrored.vertices) {
    vertex[0] = -vertex[0];
  }
  checkFindings(mirrored, {{Defect::MirroredCell, 4, {{0, -1}, {1, -1}, {2, -1}}}}, test_comm);
}

MPI_TEST_CASE("Cells are folded if one of their corners is on the wrong side", 3) {
  auto hexahedron = boxMesh(1, 1, 1);
  hexahedron.vertices[7] = {0.2, 0.2, 0.2};
  checkFindings(hexahedron, {{Defect::FoldedCell, 1, {{0, -1}}}}, test_comm);
  mirror(hexahedron.cells[0]);
  checkFindings(hexahedron, {{Defect::FoldedCell, 1, {{0, -1}}}}, test_comm);

  // the tip of the tetrahedron on the other side of its face; it is a mirrored cell by itself,
  // which lies on the same side as the wedge
  auto tetrahedron = mixedMesh();
  tetrahedron.vertices[11] = {1.3, 0.5, 0.3};
  checkFindings(tetrahedron,
                {{Defect::MirroredCell, 1, {{3, -1}}}, {Defect::OverlappingCells, 1, {{2, 0}}}},
                test_comm);
  mirror(tetrahedron.cells[3]);
  closeSurface(tetrahedron);
  checkFindings(tetrahedron, {{Defect::OverlappingCells, 1, {{2, 0}}}}, test_comm);
}

MPI_TEST_CASE("Flat cells are found in spite of rounding errors, thin ones are not", 3) {
  auto whole = tetrahedraAtTriangle({1});
  const auto place = [&](double height) {
    // far away from the origin, as in projected coordinates, and in no special direction
    const Point origin = {4.0e6 + 1.0 / 3, 5.0e6 + 1.0 / 7, -1.0e4 / 3};
    const Point u = {100.0 / 3, 17.1, 3.3};
    const Point v = {-12.7, 99.9 / 7, 44.4 / 3};
    const Point normal = {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2],
                          u[0] * v[1] - u[1] * v[0]};
    const std::array<Point, 4> weights = {
        {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0.3, 0.4, height / 1000}}};
    for (std::size_t i = 0; i < 4; ++i) {
      for (std::size_t d = 0; d < 3; ++d) {
        whole.vertices[i][d] =
            origin[d] + weights[i][0] * u[d] + weights[i][1] * v[d] + weights[i][2] * normal[d];
      }
    }
  };
  place(0);
  checkFindings(whole, {{Defect::FlatCell, 1, {{0, -1}}}}, test_comm);
  place(1e-5);
  checkFindings(whole, {}, test_comm);
  place(-1e-5);
  checkFindings(whole, {{Defect::MirroredCell, 1, {{0, -1}}}}, test_comm);

  // the tip of a pyramid in the plane of its base
  auto mixed = mixedMesh();
  mixed.vertices[8][2] = 1;
  checkFindings(mixed, {{Defect::FlatCell, 1, {{1, -1}}}}, test_comm);
}

MPI_TEST_CASE("Cells with invalid vertices are found", 3) {
  auto infinite = mixedMesh();
  infinite.vertices[8][1] = std::numeric_limits<double>::infinity();
  infinite.vertices[11][0] = std::numeric_limits<double>::quiet_NaN();
  checkFindings(infinite, {{Defect::InvalidCoordinates, 2, {{1, -1}, {3, -1}}}}, test_comm);

  // the vertex of a cell which is there twice; the two remaining faces of the cell are the same
  auto repeated = tetrahedraAtTriangle({1, -1});
  repeated.cells[0].vertices[3] = 1;
  const auto result = checkDistributed(repeated, test_comm, 1000000);
  REQUIRE(!result.findings.empty());
  CHECK(static_cast<int>(result.findings[0].defect) == static_cast<int>(Defect::RepeatedVertex));
  CHECK(result.findings[0].count == 1);
  CHECK(result.findings[0].examples[0].cell == 0);
}

MPI_TEST_CASE("Faces have at most two cells, which are on different sides", 3) {
  checkFindings(tetrahedraAtTriangle({1, -1}), {}, test_comm);
  checkFindings(tetrahedraAtTriangle({-1, -1}), {{Defect::OverlappingCells, 1, {{0, 0}}}},
                test_comm);
  checkFindings(tetrahedraAtTriangle({-1, 1, 1}), {{Defect::CrowdedFace, 1, {{0, 0}}}}, test_comm);

  // the same cell twice, somewhere in a large mesh
  auto box = boxMesh(11, 12, 13);
  box.cells.push_back(box.cells[700]);
  closeSurface(box);
  checkFindings(box, {{Defect::CrowdedFace, 6, {{568, 5}, {689, 3}, {699, 1}}}}, test_comm);
}

MPI_TEST_CASE("The boundary conditions have to fit to the cells", 3) {
  using Examples = std::vector<std::pair<std::uint64_t, int>>;
  // the faces 1 of the first cell and 0 of the second one are the same
  const auto change = [](int first, int second, int outer) {
    auto box = boxMesh(3, 1, 1);
    box.cells[0].conditions[1] = first;
    box.cells[1].conditions[0] = second;
    box.cells[2].conditions[1] = outer;
    return box;
  };
  const Examples innerFace = {{0, 1}};
  const Examples outerFace = {{2, 1}};

  for (const int inner : {0, 3, 65, 1000}) {
    for (const int outer : {1, 2, 4, 5, 7}) {
      const auto result = checkFindings(change(inner, inner, outer), {}, test_comm);
      ConditionCounts outerFaces = {{1, 13}};
      ++outerFaces[outer];
      CHECK(result.outerFaces == outerFaces);
      ConditionCounts innerFaces = {{0, 1}};
      ++innerFaces[inner];
      CHECK(result.innerFaces == innerFaces);
    }
  }
  // the periodic boundary condition may be there for one side only
  for (const auto& [first, second] : {std::pair{0, 6}, {6, 0}, {6, 6}}) {
    checkFindings(change(first, second, 1), {}, test_comm);
  }
  for (const int outer : {0, 3, 65}) {
    checkFindings(change(0, 0, outer), {{Defect::MissingNeighbor, 1, outerFace}}, test_comm);
  }
  checkFindings(change(0, 0, 6), {{Defect::LonePeriodicFace, 1, outerFace}}, test_comm);
  for (const int inner : {1, 2, 4, 5, 7}) {
    checkFindings(change(inner, inner, 1), {{Defect::UnexpectedNeighbor, 1, innerFace}}, test_comm);
  }
  checkFindings(change(3, 65, 1), {{Defect::UnequalConditions, 1, innerFace}}, test_comm);
  checkFindings(change(0, 3, 1), {{Defect::UnequalConditions, 1, innerFace}}, test_comm);
  checkFindings(
      change(0, 1, 1),
      {{Defect::UnexpectedNeighbor, 1, innerFace}, {Defect::UnequalConditions, 1, innerFace}},
      test_comm);
  for (const int unknown : {8, 64, -1}) {
    checkFindings(change(unknown, unknown, unknown),
                  {{Defect::UnknownCondition, 2, {{0, 1}, {2, 1}}}}, test_comm);
  }
}

MPI_TEST_CASE("The faces of a periodic mesh are those of its identified vertices", 3) {
  auto box = boxMesh(3, 1, 1, true);
  checkFindings(box, {}, test_comm);
  box.cells[0].conditions[0] = 6;
  box.cells[2].conditions[1] = 6;
  const auto result = checkFindings(box, {}, test_comm);
  CHECK(result.outerFaces == ConditionCounts{{1, 12}});
  CHECK(result.innerFaces == ConditionCounts{{0, 2}, {6, 1}});

  // without the identification, both ends have no other side
  box.identify.clear();
  checkFindings(box, {{Defect::LonePeriodicFace, 2, {{0, 0}, {2, 1}}}}, test_comm);

  checkFindings(boxMesh(1, 2, 1, true), {{Defect::ThinPeriodicMesh, 2, {{0, -1}, {1, -1}}}},
                test_comm);
  checkFindings(boxMesh(11, 12, 13, true), {}, test_comm);
}

MPI_TEST_CASE("Parts of a mesh which only touch each other are found", 3) {
  // the vertices between the two cells are there twice
  auto whole = boxMesh(1, 1, 1);
  const auto other = whole;
  for (const auto& vertex : other.vertices) {
    whole.vertices.push_back({vertex[0] + 1, vertex[1], vertex[2]});
  }
  whole.cells.push_back(other.cells[0]);
  for (auto& vertex : whole.cells[1].vertices) {
    vertex += other.vertices.size();
  }
  // they may be meant to do so
  checkFindings(whole, {}, test_comm);
  whole.cells[0].conditions[1] = 0;
  whole.cells[1].conditions[0] = 0;
  const auto result = checkFindings(
      whole, {{Defect::MissingNeighbor, 2, {{0, 1}, {1, 0}}}, {Defect::CoincidentVertices, 4, {}}},
      test_comm);
  const auto& position = result.findings[0].examples[1].position;
  CHECK(position[0] == doctest::Approx(1));
  CHECK(position[1] == doctest::Approx(0.5));
  CHECK(position[2] == doctest::Approx(0.5));
}

MPI_TEST_CASE("A mesh needs cells", 3) {
  WholeMesh whole;
  checkFindings(whole, {{Defect::NoCells, 1, {}}}, test_comm);
  whole.vertices = {{0, 0, 0}, {1, 0, 0}};
  const auto result = checkFindings(whole, {{Defect::NoCells, 1, {}}}, test_comm);
  CHECK(result.outerFaces.empty());
  CHECK(result.innerFaces.empty());
}

MPI_TEST_CASE("The first cells with a defect are the examples", 3) {
  // the cells in descending order of their vertices, all of them at the surface without a condition
  auto box = boxMesh(11, 12, 13);
  std::reverse(box.cells.begin(), box.cells.end());
  for (auto& cell : box.cells) {
    std::fill(cell.conditions.begin(), cell.conditions.end(), 0);
  }
  checkFindings(box, {{Defect::MissingNeighbor, 862, {{0, 1}, {0, 3}, {0, 5}}}}, test_comm);
}

TEST_CASE("Only what SeisSol can be configured for is no error") {
  for (const auto defect :
       {Defect::NoCells, Defect::InvalidCoordinates, Defect::RepeatedVertex,
        Defect::ThinPeriodicMesh, Defect::MirroredCell, Defect::FlatCell, Defect::FoldedCell,
        Defect::CrowdedFace, Defect::OverlappingCells, Defect::LonePeriodicFace}) {
    CHECK(puml::isError(defect));
  }
  for (const auto defect :
       {Defect::MissingNeighbor, Defect::UnexpectedNeighbor, Defect::UnequalConditions,
        Defect::UnknownCondition, Defect::CoincidentVertices}) {
    CHECK(!puml::isError(defect));
  }
}

MPI_TEST_CASE("Boundary conditions are counted over all ranks", 3) {
  const std::array<ConditionCounts, 3> own = {ConditionCounts{{1, 2}, {5, 1}}, ConditionCounts{},
                                              ConditionCounts{{5, 3}, {65, 4}}};
  const auto sums = puml::sumOverRanks(own[test_rank], test_comm);
  CHECK(sums == ConditionCounts{{1, 2}, {5, 4}, {65, 4}});
  CHECK(puml::describe(sums) == "1 (2), 5 (4), 65 (4)");
}

TEST_CASE("Many boundary conditions are not all listed") {
  CHECK(puml::describe({}) == "none");
  ConditionCounts counts;
  for (int tag = 65; tag < 77; ++tag) {
    counts[tag] = 1;
  }
  const std::string twelve = "65 (1), 66 (1), 67 (1), 68 (1), 69 (1), 70 (1), 71 (1), 72 (1), "
                             "73 (1), 74 (1), 75 (1), 76 (1)";
  CHECK(puml::describe(counts) == twelve);
  counts[77] = 5;
  counts[78] = 6;
  CHECK(puml::describe(counts) == twelve + " and 2 more");
}
