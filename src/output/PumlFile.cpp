// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#include "PumlFile.h"

#include <array>
#include <cstdint>
#include <ctime>
#include <vector>

#include "CellOffsets.h"
#include "VtkHdf.h"
#include "mesh/CellType.h"
#include "mesh/PhysicalName.h"
#include "utils/logger.h"

namespace puml {

namespace {

hdf5::Handle createFile(const std::string& name, bool virtualDatasets, MPI_Comm comm) {
  const hdf5::Handle access(checkH5Err(H5Pcreate(H5P_FILE_ACCESS)), H5Pclose);
  // older versions of HDF5 than the one of PUMGen can read the file as well; virtual datasets came
  // with HDF5 1.10
#if H5_VERSION_GE(1, 10, 2)
  const auto format = virtualDatasets ? H5F_LIBVER_V110 : H5F_LIBVER_V18;
#else
  const auto format = H5F_LIBVER_LATEST;
#endif
  checkH5Err(H5Pset_libver_bounds(access, format, format));
  checkH5Err(H5Pset_fapl_mpio(access, comm, MPI_INFO_NULL));
  return {checkH5Err(H5Fcreate(name.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, access)), H5Fclose};
}

/**
 * Writes the vertices of the cells: a rectangle for cells of one kind; for several kinds, the
 * layout of an unstructured grid of VTKHDF, a flat array with the offsets of the cells in it and
 * their kinds. Returns the size of the values.
 */
std::size_t writeCells(const hdf5::DatasetWriter& writer, const Mesh& mesh,
                       const MeshSummary& summary, MPI_Comm comm) {
  if (!summary.mixed) {
    return writer.write<std::uint64_t>("connect", mesh.connectivity, summary.shape->vertexCount);
  }

  const auto& cellTypes = mesh.cellTypes;
  const auto bytes = writer.write<std::uint64_t>("connect", mesh.connectivity);
  writer.write<std::uint64_t>(
      "connect_offsets",
      cellOffsets(
          cellTypes.size(), [&](std::size_t cell) { return shapeOf(cellTypes[cell]).vertexCount; },
          comm));
  std::vector<std::uint8_t> kinds;
  kinds.reserve(cellTypes.size());
  for (const auto type : cellTypes) {
    kinds.push_back(static_cast<std::uint8_t>(type));
  }
  writer.write<std::uint8_t>("cell_type", kinds);
  return bytes;
}

std::size_t writeBoundaries(const hdf5::DatasetWriter& writer, const Mesh& mesh,
                            const BoundaryFormat& format) {
  if (format.bitsPerFace == 0) {
    return writer.write<std::int32_t>(
        "boundary", boundariesPerFace(mesh.boundaries, mesh.cellTypes, format.facesPerCell),
        format.facesPerCell);
  }
  // the packed bits are written as they are, as signed integers
  const auto packed = packBoundaries(mesh.boundaries, mesh.cellTypes, format.bitsPerFace);
  return format.bitsPerFace == 8 ? writer.write<std::int32_t>("boundary", packed)
                                 : writer.write<std::int64_t>("boundary", packed);
}

/**
 * Names the values of a dataset by the physical groups of a dimension: the attribute ids holds the
 * values as the dataset holds them, the attribute names their names in the same order.
 */
void addPhysicalNames(hid_t file, const std::string& dataset, int dimension,
                      const std::vector<PhysicalName>& names) {
  std::vector<std::int32_t> ids;
  std::vector<std::string> strings;
  for (const auto& name : names) {
    if (name.dimension == dimension) {
      const long id = dimension == 2 ? boundaryConditionOf(name.tag) : name.tag;
      ids.push_back(static_cast<std::int32_t>(id));
      strings.push_back(name.name);
    }
  }
  if (!ids.empty()) {
    const hdf5::Handle data(checkH5Err(H5Dopen(file, dataset.c_str(), H5P_DEFAULT)), H5Dclose);
    hdf5::addAttribute(data, "ids", ids);
    hdf5::addAttribute(data, "names", strings);
  }
}

/**
 * Writes the nodes of the cells of higher order but their vertices, in the order of gmsh, with the
 * offsets of the cells in them (in values) and the order of every cell.
 */
void writeHighOrderGeometry(hid_t file, const hdf5::DatasetWriter& writer, const Mesh& mesh,
                            MPI_Comm comm) {
  const auto& cellTypes = mesh.cellTypes;
  const auto& orders = mesh.orders;
  writer.write<double>("geometry_ho", mesh.highOrderGeometry);
  writer.write<std::uint64_t>("geometry_ho_offsets",
                              cellOffsets(
                                  cellTypes.size(),
                                  [&](std::size_t cell) {
                                    const auto type = cellTypes[cell];
                                    return 3 * (lagrangeNodeCount(type, orders[cell]) -
                                                shapeOf(type).vertexCount);
                                  },
                                  comm));
  writer.write<std::uint8_t>("order", orders);

  const hdf5::Handle data(checkH5Err(H5Dopen(file, "/geometry_ho", H5P_DEFAULT)), H5Dclose);
  hdf5::addAttribute(data, "node-ordering", "gmsh");
}

/** The time now, the same on all ranks */
std::string currentTime(MPI_Comm comm) {
  const std::time_t now = std::time(nullptr);
  std::array<char, 32> text{};
  std::strftime(text.data(), text.size(), "%Y-%m-%dT%H:%M:%SZ", std::gmtime(&now));
  MPI_Bcast(text.data(), static_cast<int>(text.size()), MPI_CHAR, 0, comm);
  return text.data();
}

} // namespace

PumlFileLayout writePumlFile(const Mesh& mesh, const MeshSummary& summary,
                             const PumlFileOptions& options, MPI_Comm comm) {
  // what cannot be written has to be found before there is a file
  const auto boundaryFormat = boundaryFormatFor(options.boundaryType, summary.maxFaces);
  checkBoundaries(mesh.boundaries, boundaryFormat, comm);

  const auto file = createFile(options.file, options.vtkHdf && !summary.mixed, comm);
  const hdf5::DatasetWriter writer(file, options.storage, comm);
  PumlFileLayout layout;

  logInfo() << "Writing cells";
  layout.connectBytes = writeCells(writer, mesh, summary, comm);

  logInfo() << "Writing vertices";
  writer.write<double>("geometry", mesh.geometry, 3);

  logInfo() << "Writing group information";
  layout.groupBytes = writer.write<std::int32_t>("group", mesh.groups);

  logInfo() << "Writing boundary condition";
  layout.boundaryBytes = writeBoundaries(writer, mesh, boundaryFormat);
  layout.boundaryColumns = boundaryFormat.facesPerCell;

  // the names of the groups and boundary conditions, where the source has them
  addPhysicalNames(file, "/group", 3, mesh.physicalNames);
  addPhysicalNames(file, "/boundary", 2, mesh.physicalNames);

  if (summary.identify) {
    logInfo() << "Writing vertex topology identification";
    layout.identifyBytes = writer.write<std::uint64_t>("identify", mesh.identify);
  }

  if (summary.highOrder) {
    logInfo() << "Writing the geometry of higher order";
    writeHighOrderGeometry(file, writer, mesh, comm);
  }

  // what the file holds, how it is laid out, and where it comes from
  hdf5::addAttribute(file, "boundary-format", boundaryFormat.name);
  hdf5::addAttribute(file, "topology-format", summary.identify ? "identify-vertex" : "geometric");
  hdf5::addAttribute(file, "cell-type", summary.mixed ? "mixed" : summary.shape->name);
  hdf5::addAttribute(file, "format-version", std::vector<std::int64_t>{2, 0});
  hdf5::addAttribute(file, "generator", options.generator);
  hdf5::addAttribute(file, "command", options.command);
  hdf5::addAttribute(file, "source-format", options.sourceFormat);
  hdf5::addAttribute(file, "created", currentTime(comm));

  if (summary.mixed) {
    addVtkHdfView(file, writer, mesh, summary, comm);
    logInfo() << "The cells are of several kinds, which XDMF cannot describe. Hence, the mesh file "
                 "is a VTKHDF file as well: ParaView opens it itself, with its VTKHDF reader.";
  } else if (options.vtkHdf) {
    logInfo() << "Writing the VTKHDF view";
    addVtkHdfView(file, writer, mesh, summary, comm);
  }
  return layout;
}

} // namespace puml
