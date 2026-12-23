// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#include "InsphereCalculator.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

#include "mesh/CellType.h"

std::vector<double> calculateInsphere(const puml::CellVertices& cells) {
  std::vector<double> inspheres(cells.cellCount());

  for (std::size_t i = 0; i < cells.cellCount(); ++i) {
    const auto& shape = puml::shapeOf(cells.type(i));
    const auto vertices = cells.coordinates(i);
    std::array<double, 3> center{};
    for (std::size_t v = 0; v < shape.vertexCount; ++v) {
      for (int d = 0; d < 3; ++d) {
        center[d] += vertices[v][d] / static_cast<double>(shape.vertexCount);
      }
    }

    // the faces split into triangles; the volume adds up the pyramids from the centre to them
    double volume = 0;
    double area = 0;
    for (std::size_t f = 0; f < shape.faceCount; ++f) {
      const auto& face = shape.faceVertices[f];
      const auto& a = vertices[face[0]];
      for (std::size_t t = 1; t + 1 < shape.faceVertexCount[f]; ++t) {
        const auto& b = vertices[face[t]];
        const auto& c = vertices[face[t + 1]];
        const std::array<double, 3> u{b[0] - a[0], b[1] - a[1], b[2] - a[2]};
        const std::array<double, 3> w{c[0] - a[0], c[1] - a[1], c[2] - a[2]};
        const std::array<double, 3> normal{u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2],
                                           u[0] * w[1] - u[1] * w[0]};
        area +=
            std::sqrt(normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]) / 2;
        volume += (normal[0] * (a[0] - center[0]) + normal[1] * (a[1] - center[1]) +
                   normal[2] * (a[2] - center[2])) /
                  6;
      }
    }

    inspheres[i] = 3 * std::abs(volume) / area;
  }

  return inspheres;
}

double smallestInsphere(const puml::CellVertices& cells, MPI_Comm comm) {
  double smallest = std::numeric_limits<double>::infinity();
  const auto inspheres = calculateInsphere(cells);
  if (!inspheres.empty()) {
    smallest = *std::min_element(inspheres.begin(), inspheres.end());
  }
  MPI_Allreduce(MPI_IN_PLACE, &smallest, 1, MPI_DOUBLE, MPI_MIN, comm);
  return smallest;
}
