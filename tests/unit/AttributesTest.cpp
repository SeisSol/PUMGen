// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause

#include "doctest/extensions/doctest_mpi.h"

#include <array>
#include <optional>
#include <string>
#include <vector>

#include "input/AnalysisAttributes.h"
#include "input/BoundaryName.h"
#include "input/MeshAttributes.h"
#include "tinyxml2/tinyxml2.h"

namespace {
template <typename Reader> auto parse(const std::string& xml, Reader&& reader) {
  tinyxml2::XMLDocument doc;
  REQUIRE(doc.Parse(xml.c_str()) == tinyxml2::XML_SUCCESS);
  return reader(doc);
}
} // namespace

TEST_CASE("Boundary conditions keep their value in their name") {
  CHECK(nameOfBoundaryCondition(65) == "BC000000065");
  for (const int condition : {0, 1, 65, 123456789, 2147483647}) {
    CHECK(boundaryConditionOfName(nameOfBoundaryCondition(condition)) == condition);
  }
}

TEST_CASE("The names of boundary conditions") {
  CHECK(boundaryConditionOfName("freeSurface") == 1);
  CHECK(boundaryConditionOfName("dynamicRupture") == 3);
  CHECK(boundaryConditionOfName("absorbing") == 5);
  CHECK(boundaryConditionOfName("BC7") == 7);
  for (const auto* name : {"", "BC", "BC-1", "BC1a", "BC 1", "bc1", "BC99999999999", "Absorbing"}) {
    CAPTURE(name);
    CHECK(boundaryConditionOfName(name) == std::nullopt);
  }
}

TEST_CASE("The boundary conditions of a mesh attributes file") {
  const auto boundaries = parse("<absorbing>3,4</absorbing><freeSurface> 1 </freeSurface>"
                                "<boundaryCondition tag=\"65\">7</boundaryCondition>"
                                "<boundaryCondition tag=\"66\">8,\n9,</boundaryCondition>",
                                readFaceBoundaries);
  std::vector<std::array<int, 2>> pairs;
  for (const auto& boundary : boundaries) {
    pairs.push_back({boundary.face, boundary.condition});
  }
  const std::vector<std::array<int, 2>> expected{{1, 1}, {3, 5}, {4, 5}, {7, 65}, {8, 66}, {9, 66}};
  CHECK(pairs == expected);
}

TEST_CASE("An empty mesh attributes file leaves the defaults") {
  const auto attributes = parse("<!-- nothing -->", readMeshAttributes);
  CHECK(attributes.surfaceSmoothingLevel == 2);
  CHECK(attributes.surfaceSmoothingType == MeshAttributes::SmoothingType::Gradient);
  CHECK(attributes.surfaceFaceRotationLimit == 5.0);
  CHECK(attributes.surfaceSnap == 0);
  CHECK(attributes.volumeSmoothingLevel == 1);
  CHECK(attributes.volumeSmoothingType == MeshAttributes::SmoothingType::Gradient);
  CHECK(attributes.volumeOptimization == 1);
  CHECK(attributes.globalSize == 0);
  CHECK(attributes.elementOrder == 1);
  CHECK(attributes.sizes.empty());
  CHECK(attributes.cubes.empty());
  CHECK_FALSE(attributes.velocityAwareRefinement.isVelocityAwareRefinementOn());
}

TEST_CASE("The settings of a mesh attributes file") {
  const auto attributes =
      parse("<regionMSize value=\"15e3\">1</regionMSize>"
            "<vertexMSize value=\"1000\">1,2</vertexMSize>"
            "<vertexMSize value=\"0.5\">3</vertexMSize>"
            "<MeshSizePropagation Distance=\"1e3\" ScalingFactor=\"1.5\">4,5</MeshSizePropagation>"
            "<UseDiscreteMesh noModification=\"1\">6</UseDiscreteMesh>"
            "<surfaceNoMesh>7</surfaceNoMesh><regionNoMesh>8,9</regionNoMesh>"
            "<elementOrder value=\"2\"/>"
            "<MeshRefinementZoneCube value=\"10\"><Center x=\"1\" y=\"2\" z=\"-3e1\"/>"
            "<HalfDepth x=\"4\" y=\"5\" z=\"6\"/></MeshRefinementZoneCube>",
            readMeshAttributes);

  REQUIRE(attributes.sizes.size() == 3);
  CHECK(attributes.sizes[0].dimension == 0);
  CHECK(attributes.sizes[0].tags == std::vector<int>{1, 2});
  CHECK(attributes.sizes[0].size == 1000);
  CHECK(attributes.sizes[1].tags == std::vector<int>{3});
  CHECK(attributes.sizes[1].size == 0.5);
  CHECK(attributes.sizes[2].dimension == 3);
  CHECK(attributes.sizes[2].size == 15000);

  CHECK(attributes.sizePropagationFaces == std::vector<int>{4, 5});
  CHECK(attributes.sizePropagationDistance == 1000);
  CHECK(attributes.sizePropagationScalingFactor == 1.5);
  CHECK(attributes.discreteMeshFaces == std::vector<int>{6});
  CHECK(attributes.discreteMeshNoModification == 1);
  CHECK(attributes.facesWithoutMesh == std::vector<int>{7});
  CHECK(attributes.regionsWithoutMesh == std::vector<int>{8, 9});
  CHECK(attributes.elementOrder == 2);

  REQUIRE(attributes.cubes.size() == 1);
  CHECK(attributes.cubes[0].size == 10);
  CHECK(attributes.cubes[0].center == std::array<double, 3>{1, 2, -30});
  CHECK(attributes.cubes[0].halfWidth == std::array<double, 3>{0, 0, 0});
  CHECK(attributes.cubes[0].halfDepth == std::array<double, 3>{4, 5, 6});
}
