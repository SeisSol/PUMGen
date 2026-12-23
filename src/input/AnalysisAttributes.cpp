// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#include "AnalysisAttributes.h"

#include "BoundaryName.h"
#include "XmlValues.h"

std::vector<FaceBoundary> readFaceBoundaries(const tinyxml2::XMLDocument& doc) {
  std::vector<FaceBoundary> boundaries;
  const auto add = [&](const tinyxml2::XMLElement& element, int condition) {
    for (const int face : xml::integers(element)) {
      boundaries.push_back({face, condition});
    }
  };

  for (const auto& [name, condition] : NamedBoundaryConditions) {
    if (const auto* element = doc.FirstChildElement(name)) {
      add(*element, condition);
    }
  }
  // more general way of defining boundary conditions
  for (const auto* element = doc.FirstChildElement("boundaryCondition"); element != nullptr;
       element = element->NextSiblingElement("boundaryCondition")) {
    add(*element, xml::integer(*element, "tag"));
  }
  return boundaries;
}
