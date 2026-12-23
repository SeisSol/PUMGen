// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#include "VtkHdf.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "CellOffsets.h"
#include "mesh/CellType.h"

namespace puml {

namespace {

/** Writes a dataset with a single number. */
void writeNumber(const hdf5::DatasetWriter& writer, const std::string& name, std::uint64_t number,
                 int rank) {
  std::vector<std::int64_t> values;
  if (rank == 0) {
    values.push_back(static_cast<std::int64_t>(number));
  }
  writer.write<std::int64_t>(name, values);
}

/**
 * The vertices of cells of one kind as VTK expects them: a virtual dataset, which reads the
 * rectangle /connect one row after the other, so that they are not stored twice.
 */
void addVirtualConnectivity(hid_t file, std::uint64_t cells, std::uint64_t width) {
  const hdf5::Handle source(checkH5Err(H5Dopen(file, "/connect", H5P_DEFAULT)), H5Dclose);
  const hdf5::Handle type(checkH5Err(H5Dget_type(source)), H5Tclose);
  const std::array<hsize_t, 2> rectangle{cells, width};
  const hdf5::Handle sourceSpace(checkH5Err(H5Screate_simple(2, rectangle.data(), nullptr)),
                                 H5Sclose);
  const hsize_t count = cells * width;
  const hdf5::Handle space(checkH5Err(H5Screate_simple(1, &count, nullptr)), H5Sclose);
  const hdf5::Handle creation(checkH5Err(H5Pcreate(H5P_DATASET_CREATE)), H5Pclose);
  checkH5Err(H5Pset_virtual(creation, space, ".", "/connect", sourceSpace));
  const hdf5::Handle data(checkH5Err(H5Dcreate(file, "/VTKHDF/Connectivity", type, space,
                                               H5P_DEFAULT, creation, H5P_DEFAULT)),
                          H5Dclose);
}

} // namespace

void addVtkHdfView(hid_t file, const hdf5::DatasetWriter& writer, const MeshData& mesh,
                   const MeshSummary& summary, MPI_Comm comm) {
  int rank = 0;
  MPI_Comm_rank(comm, &rank);

  const auto createGroup = [&](const char* name) {
    return hdf5::Handle(checkH5Err(H5Gcreate(file, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT)),
                        H5Gclose);
  };
  {
    const auto group = createGroup("/VTKHDF");
    hdf5::addAttribute(group, "Version", std::vector<std::int64_t>{1, 0});
    hdf5::addFixedLengthAttribute(group, "Type", "UnstructuredGrid");
  }

  std::uint64_t connectivityLength = mesh.connectivity().size();
  MPI_Allreduce(MPI_IN_PLACE, &connectivityLength, 1, MPI_UINT64_T, MPI_SUM, comm);
  const hdf5::DatasetWriter plainWriter(file, {}, comm);
  writeNumber(plainWriter, "VTKHDF/NumberOfPoints", summary.vertices, rank);
  writeNumber(plainWriter, "VTKHDF/NumberOfCells", summary.cells, rank);
  writeNumber(plainWriter, "VTKHDF/NumberOfConnectivityIds", connectivityLength, rank);

  createGroup("/VTKHDF/CellData");
  createGroup("/VTKHDF/PointData");
  const auto link = [&](const char* target, const char* name) {
    checkH5Err(H5Lcreate_hard(file, target, file, name, H5P_DEFAULT, H5P_DEFAULT));
  };
  link("/geometry", "/VTKHDF/Points");
  if (summary.mixed) {
    link("/connect", "/VTKHDF/Connectivity");
    link("/connect_offsets", "/VTKHDF/Offsets");
    link("/cell_type", "/VTKHDF/Types");
  }
  link("/group", "/VTKHDF/CellData/group");
  link("/boundary", "/VTKHDF/CellData/boundary");
  if (summary.highOrder) {
    link("/order", "/VTKHDF/CellData/order");
  }
  if (summary.identify) {
    link("/identify", "/VTKHDF/PointData/identify");
  }

  if (!summary.mixed) {
    const auto width = summary.shape->vertexCount;
    addVirtualConnectivity(file, summary.cells, width);
    writer.write<std::uint64_t>(
        "VTKHDF/Offsets",
        cellOffsets(mesh.cellCount(), [&](std::size_t /*cell*/) { return width; }, comm));
    writer.write<std::uint8_t>(
        "VTKHDF/Types", std::vector<std::uint8_t>(mesh.cellCount(),
                                                  static_cast<std::uint8_t>(summary.shape->type)));
  }
}

} // namespace puml
