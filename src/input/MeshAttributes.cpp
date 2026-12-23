// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#include "MeshAttributes.h"

#include <string>
#include <utility>

#include "XmlValues.h"
#include "utils/logger.h"

using tinyxml2::XMLDocument;
using tinyxml2::XMLElement;

namespace {

/**
 * Calls the function for every top-level element with the given name.
 */
template <typename Function>
void forEachElement(const XMLDocument& doc, const char* name, Function&& function) {
  for (const auto* element = doc.FirstChildElement(name); element != nullptr;
       element = element->NextSiblingElement(name)) {
    function(*element);
  }
}

MeshAttributes::SmoothingType smoothingType(const XMLElement& element) {
  const auto type = xml::text(element, "SmoothingType");
  if (type != "Laplacian" && type != "Gradient") {
    logError() << "Unrecognised SmoothingType" << type << "of" << element.Name()
               << "(Laplacian or Gradient)";
  }
  return type == "Laplacian" ? MeshAttributes::SmoothingType::Laplacian
                             : MeshAttributes::SmoothingType::Gradient;
}

void readSurfaceMeshing(const XMLDocument& doc, MeshAttributes& attributes) {
  if (const auto* element = doc.FirstChildElement("SurfaceMeshing")) {
    attributes.surfaceFaceRotationLimit = xml::number(*element, "DiscreteAngle");
    attributes.surfaceSmoothingLevel = xml::integer(*element, "SmoothingLevel");
    attributes.surfaceSnap = xml::integer(*element, "Snap");
    attributes.surfaceSmoothingType = smoothingType(*element);
    logInfo() << "surface smoothing option: surfaceSmoothingLevel surfaceSmoothingType "
                 "surfaceFaceRotationLimit Snap"
              << attributes.surfaceSmoothingLevel
              << static_cast<int>(attributes.surfaceSmoothingType)
              << attributes.surfaceFaceRotationLimit << attributes.surfaceSnap;
  }
}

void readVolumeMeshing(const XMLDocument& doc, MeshAttributes& attributes) {
  if (const auto* element = doc.FirstChildElement("VolumeMeshing")) {
    attributes.volumeSmoothingLevel = xml::integer(*element, "SmoothingLevel");
    attributes.volumeOptimization = xml::integer(*element, "SetOptimisation");
    attributes.volumeSmoothingType = smoothingType(*element);
    logInfo() << "volume smoothing option: volumeSmoothingLevel volumeSmoothingType"
              << attributes.volumeSmoothingLevel
              << static_cast<int>(attributes.volumeSmoothingType);
  }
}

void readSizes(const XMLDocument& doc, MeshAttributes& attributes) {
  const char* const names[] = {"vertexMSize", "edgeMSize", "surfaceMSize", "regionMSize"};
  for (int dimension = 0; dimension < 4; ++dimension) {
    forEachElement(doc, names[dimension], [&](const XMLElement& element) {
      attributes.sizes.push_back(
          {dimension, xml::integers(element), xml::number(element, "value")});
    });
  }
}

std::array<double, 3> coordinates(const XMLElement& parent, const char* name) {
  std::array<double, 3> result{};
  if (const auto* element = parent.FirstChildElement(name)) {
    result = {xml::number(*element, "x"), xml::number(*element, "y"), xml::number(*element, "z")};
  }
  return result;
}

void readCubes(const XMLDocument& doc, MeshAttributes& attributes) {
  forEachElement(doc, "MeshRefinementZoneCube", [&](const XMLElement& element) {
    attributes.cubes.push_back({xml::number(element, "value"), coordinates(element, "Center"),
                                coordinates(element, "HalfWidth"),
                                coordinates(element, "HalfHeight"),
                                coordinates(element, "HalfDepth")});
  });
}

void readSizePropagation(const XMLDocument& doc, MeshAttributes& attributes) {
  if (const auto* element = doc.FirstChildElement("MeshSizePropagation")) {
    attributes.sizePropagationScalingFactor = xml::number(*element, "ScalingFactor");
    attributes.sizePropagationDistance = xml::number(*element, "Distance");
    attributes.sizePropagationFaces = xml::integers(*element);
  }
}

void readDiscreteMesh(const XMLDocument& doc, MeshAttributes& attributes) {
  if (const auto* element = doc.FirstChildElement("UseDiscreteMesh")) {
    attributes.discreteMeshNoModification = xml::integer(*element, "noModification");
    attributes.discreteMeshFaces = xml::integers(*element);
  }
}

} // namespace

MeshAttributes readMeshAttributes(const XMLDocument& doc) {
  MeshAttributes attributes;
  readSurfaceMeshing(doc, attributes);
  readVolumeMeshing(doc, attributes);
  readSizes(doc, attributes);
  readCubes(doc, attributes);
  readSizePropagation(doc, attributes);
  readDiscreteMesh(doc, attributes);

  if (const auto* element = doc.FirstChildElement("surfaceNoMesh")) {
    attributes.facesWithoutMesh = xml::integers(*element);
  }
  if (const auto* element = doc.FirstChildElement("regionNoMesh")) {
    attributes.regionsWithoutMesh = xml::integers(*element);
  }

  const std::pair<const char*, double*> values[] = {
      {"gradation", &attributes.gradation},
      {"globalMSize", &attributes.globalSize},
      {"area_AspectRatio", &attributes.surfaceAspectRatio},
      {"vol_AspectRatio", &attributes.volumeAspectRatio}};
  for (const auto& [name, value] : values) {
    if (const auto* element = doc.FirstChildElement(name)) {
      *value = xml::number(*element, "value");
    }
  }

  if (const auto* element = doc.FirstChildElement("elementOrder")) {
    attributes.elementOrder = xml::integer(*element, "value");
    if (attributes.elementOrder != 1 && attributes.elementOrder != 2) {
      logError() << "elementOrder has to be 1 (linear) or 2 (quadratic) instead of"
                 << attributes.elementOrder;
    }
  }

  attributes.velocityAwareRefinement = readVelocityAwareSettings(doc);
  return attributes;
}
