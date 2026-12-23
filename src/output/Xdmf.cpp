// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#include "Xdmf.h"

#include <cstddef>
#include <fstream>

#include "utils/stringutils.h"

namespace puml {

namespace {

std::string xdmfFileOf(const std::string& meshFile) {
  std::string file = meshFile;
  if (utils::StringUtils::endsWith(meshFile, ".puml.h5")) {
    utils::StringUtils::replaceLast(file, ".puml.h5", ".xdmf");
  } else if (utils::StringUtils::endsWith(meshFile, ".h5")) {
    utils::StringUtils::replaceLast(file, ".h5", ".xdmf");
  } else {
    file.append(".xdmf");
  }
  return file;
}

} // namespace

void writeXdmf(const std::string& meshFile, const MeshSummary& summary,
               const PumlFileLayout& layout) {
  // the files are in the same directory
  const std::string source = meshFile.substr(meshFile.find_last_of('/') + 1);
  const std::string cells = std::to_string(summary.cells);
  const std::string vertices = std::to_string(summary.vertices);

  std::ofstream xdmf(xdmfFileOf(meshFile));
  const auto dataItem = [&](const char* numberType, std::size_t bytes,
                            const std::string& dimensions, const char* dataset) {
    xdmf << "    <DataItem NumberType=\"" << numberType << "\" Precision=\"" << bytes
         << "\" Format=\"HDF\" Dimensions=\"" << dimensions << "\">" << source << ":/" << dataset
         << "</DataItem>\n";
  };
  const auto attribute = [&](const char* name, const char* center, const char* numberType,
                             std::size_t bytes, const std::string& dimensions) {
    xdmf << "   <Attribute Name=\"" << name << "\" Center=\"" << center << "\">\n";
    dataItem(numberType, bytes, dimensions, name);
    xdmf << "   </Attribute>\n";
  };

  xdmf << "<?xml version=\"1.0\" ?>\n"
          "<!DOCTYPE Xdmf SYSTEM \"Xdmf.dtd\" []>\n"
          "<Xdmf Version=\"2.0\">\n"
          " <Domain>\n"
          "  <Grid Name=\"puml mesh\" GridType=\"Uniform\">\n";

  xdmf << "   <Topology TopologyType=\"" << summary.shape->xdmfName << "\" NumberOfElements=\""
       << cells << "\">\n";
  dataItem("Int", layout.connectBytes, cells + " " + std::to_string(summary.shape->vertexCount),
           "connect");
  xdmf << "   </Topology>\n";

  xdmf << "   <Geometry name=\"geo\" GeometryType=\"XYZ\" NumberOfElements=\"" << vertices
       << "\">\n";
  dataItem("Float", sizeof(double), vertices + " 3", "geometry");
  xdmf << "   </Geometry>\n";

  attribute("group", "Cell", "Int", layout.groupBytes, cells);
  attribute("boundary", "Cell", "Int", layout.boundaryBytes,
            layout.boundaryColumns == 0 ? cells
                                        : cells + " " + std::to_string(layout.boundaryColumns));
  if (summary.highOrder) {
    attribute("order", "Cell", "UInt", 1, cells);
  }
  if (summary.identify) {
    attribute("identify", "Node", "Int", layout.identifyBytes, vertices);
  }

  xdmf << "  </Grid>\n"
          " </Domain>\n"
          "</Xdmf>\n";
}

} // namespace puml
