// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#include "NetCDFMesh.h"

#include <netcdf.h>
#include <netcdf_par.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include "ParallelVertexFilter.h"
#include "helper/Distributor.h"
#include "utils/logger.h"

namespace puml {

namespace {

constexpr std::size_t CellVertices = 4;
constexpr std::size_t CellFaces = 4;

/** The side of the format which every face of a tetrahedron is */
constexpr std::array<std::size_t, CellFaces> SideOfFace = {0, 1, 3, 2};

void checkNcError(int error) {
  if (error != NC_NOERR) {
    logError() << "Error while reading netCDF file:" << nc_strerror(error);
  }
}

/**
 * A netCDF file which all ranks of a communicator read together.
 */
class NetCdfFile {
  public:
  NetCdfFile(const std::string& name, MPI_Comm comm) {
    checkNcError(nc_open_par(name.c_str(), NC_MPIIO, comm, MPI_INFO_NULL, &id));
  }
  ~NetCdfFile() { checkNcError(nc_close(id)); }
  NetCdfFile(const NetCdfFile&) = delete;
  NetCdfFile& operator=(const NetCdfFile&) = delete;

  [[nodiscard]] std::size_t dimension(const char* name) const {
    int dimension = 0;
    checkNcError(nc_inq_dimid(id, name, &dimension));
    std::size_t length = 0;
    checkNcError(nc_inq_dimlen(id, dimension, &length));
    return length;
  }

  [[nodiscard]] std::optional<int> findVariable(const char* name) const {
    int variable = 0;
    if (nc_inq_varid(id, name, &variable) != NC_NOERR) {
      return std::nullopt;
    }
    checkNcError(nc_var_par_access(id, variable, NC_COLLECTIVE));
    return variable;
  }

  [[nodiscard]] int variable(const char* name) const {
    int variable = 0;
    checkNcError(nc_inq_varid(id, name, &variable));
    checkNcError(nc_var_par_access(id, variable, NC_COLLECTIVE));
    return variable;
  }

  // The rows of a partition

  [[nodiscard]] std::size_t readSize(int variable, std::size_t partition) const {
    unsigned int size = 0;
    checkNcError(nc_get_var1_uint(id, variable, &partition, &size));
    return size;
  }

  void read(int variable, std::size_t partition, std::size_t rows, std::size_t columns,
            std::vector<int>& values) const {
    values.resize(rows * columns);
    const std::array<std::size_t, 3> start{partition, 0, 0};
    const std::array<std::size_t, 3> count{1, rows, columns};
    checkNcError(nc_get_vara_int(id, variable, start.data(), count.data(), values.data()));
  }

  void read(int variable, std::size_t partition, std::size_t rows, std::size_t columns,
            std::vector<double>& values) const {
    values.resize(rows * columns);
    const std::array<std::size_t, 3> start{partition, 0, 0};
    const std::array<std::size_t, 3> count{1, rows, columns};
    checkNcError(nc_get_vara_double(id, variable, start.data(), count.data(), values.data()));
  }

  private:
  int id = 0;
};

/** A partition with its own numbering of its vertices */
struct Partition {
  std::size_t cells = 0;
  std::size_t vertices = 0;
  std::vector<int> cellVertices;
  /** The boundary condition of every side */
  std::vector<int> boundaries;
  /** Empty if the file has no groups */
  std::vector<int> groups;
  std::vector<double> coordinates;
};

std::vector<Partition> readPartitions(const NetCdfFile& file, std::size_t first, std::size_t count,
                                      std::size_t maxCount) {
  const auto cellCount = file.variable("element_size");
  const auto cellVertices = file.variable("element_vertices");
  const auto boundaries = file.variable("element_boundaries");
  const auto groups = file.findVariable("element_group");
  if (!groups.has_value()) {
    logWarning() << "No group found, using group 0 for all elements";
  }
  const auto vertexCount = file.variable("vertex_size");
  const auto coordinates = file.variable("vertex_coordinates");

  logInfo() << "Reading netCDF file";
  std::vector<Partition> partitions(count);
  // all ranks take part in the same number of reads; those with fewer partitions repeat some
  for (std::size_t i = 0; i < maxCount; ++i) {
    auto& partition = partitions[i % count];
    const auto index = first + i % count;
    partition.cells = file.readSize(cellCount, index);
    file.read(cellVertices, index, partition.cells, CellVertices, partition.cellVertices);
    file.read(boundaries, index, partition.cells, CellFaces, partition.boundaries);
    if (groups.has_value()) {
      file.read(*groups, index, partition.cells, 1, partition.groups);
    }
    partition.vertices = file.readSize(vertexCount, index);
    file.read(coordinates, index, partition.vertices, 3, partition.coordinates);
  }
  return partitions;
}

/**
 * Joins the partitions to one mesh. Collective among the ranks which have some.
 */
Mesh joinPartitions(const std::vector<Partition>& partitions, MPI_Comm comm) {
  std::size_t cellCount = 0;
  std::vector<double> coordinates;
  for (const auto& partition : partitions) {
    cellCount += partition.cells;
    coordinates.insert(coordinates.end(), partition.coordinates.begin(),
                       partition.coordinates.end());
  }

  logInfo() << "Running vertex filter";
  auto filtered = filterVertices(coordinates, comm);
  auto mesh = tetrahedra(cellCount, filtered.coordinates.size() / 3);
  mesh.geometry = std::move(filtered.coordinates);

  logInfo() << "Converting local to global vertex identifier";
  std::size_t firstCell = 0;
  std::size_t firstVertex = 0;
  for (const auto& partition : partitions) {
    for (std::size_t i = 0; i < partition.cellVertices.size(); ++i) {
      mesh.connectivity[firstCell * CellVertices + i] =
          filtered.ids[firstVertex + partition.cellVertices[i]];
    }
    for (std::size_t cell = 0; cell < partition.cells; ++cell) {
      for (std::size_t face = 0; face < CellFaces; ++face) {
        mesh.boundaries[(firstCell + cell) * CellFaces + face] =
            partition.boundaries[cell * CellFaces + SideOfFace[face]];
      }
    }
    std::copy(partition.groups.begin(), partition.groups.end(), mesh.groups.begin() + firstCell);
    firstCell += partition.cells;
    firstVertex += partition.vertices;
  }
  return mesh;
}

} // namespace

Mesh readNetCdf(const std::string& file, MPI_Comm comm) {
  logInfo() << "Using netCDF mesh";
  int rank = 0;
  int size = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);

  const auto partitionCount = NetCdfFile(file, comm).dimension("partitions");
  const auto [first, count] = getBlockRange(partitionCount, rank, size);
  const auto maxCount = getBlockRange(partitionCount, 0, size).second;

  // only the ranks with partitions read the file
  MPI_Comm readers = MPI_COMM_NULL;
  MPI_Comm_split(comm, count > 0 ? 0 : MPI_UNDEFINED, 0, &readers);
  Mesh mesh;
  if (count > 0) {
    const auto partitions = [&, first = first, count = count] {
      const NetCdfFile openFile(file, readers);
      return readPartitions(openFile, first, count, maxCount);
    }();
    mesh = joinPartitions(partitions, readers);
    MPI_Comm_free(&readers);
  }
  return mesh;
}

} // namespace puml
