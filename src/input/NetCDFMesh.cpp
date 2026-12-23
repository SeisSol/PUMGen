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
#include <tuple>
#include <utility>
#include <vector>

#include "helper/Distributor.h"
#include "helper/Exchange.h"
#include "mesh/Identification.h"
#include "mesh/ParallelVertexFilter.h"
#include "utils/logger.h"

namespace puml {

namespace {

constexpr std::size_t CellVertices = 4;
constexpr std::size_t CellFaces = 4;

/** The side of the format which every face of a tetrahedron is */
constexpr std::array<std::size_t, CellFaces> SideOfFace = {0, 1, 3, 2};

/** The vertices of every side of the format, in the order the orientations of the sides refer to */
constexpr std::size_t SideVertices = 3;
constexpr std::array<std::array<std::size_t, SideVertices>, CellFaces> VerticesOfSide = {
    {{0, 2, 1}, {0, 1, 3}, {0, 3, 2}, {1, 2, 3}}};

constexpr int Periodic = 6;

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

  /** One of the variables which tell the neighbor of a side */
  [[nodiscard]] int neighborVariable(const char* name) const {
    const auto variable = findVariable(name);
    if (!variable.has_value()) {
      logError() << "The mesh has periodic boundaries, but the file lacks the variable" << name
                 << ", which is needed to find out which sides belong together";
    }
    return variable.value_or(0);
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

/**
 * What the file tells about the neighbor of every side.
 */
struct Neighbors {
  std::vector<int> partitions;
  /** The cell in the same partition; the number of its cells if the neighbor is in another one */
  std::vector<int> cells;
  std::vector<int> sides;
  /** Which vertex of the neighboring side the first vertex of the side is */
  std::vector<int> orientations;
  /** The place of the side among those between the same two partitions */
  std::vector<int> exchangeIndices;
};

/** A partition with its own numbering of its vertices */
struct Partition {
  std::size_t index = 0;
  std::size_t cells = 0;
  std::size_t vertices = 0;
  std::vector<int> cellVertices;
  /** The boundary condition of every side */
  std::vector<int> boundaries;
  /** Empty if the file has no groups */
  std::vector<int> groups;
  std::vector<double> coordinates;
  /** Empty if no side of the whole mesh is periodic */
  Neighbors neighbors;
};

/** The partitions a rank reads */
struct PartitionRange {
  std::size_t first;
  std::size_t count;
  /** The number of partitions of the rank with the most, which is the first one */
  std::size_t maxCount;
};

/**
 * Calls read(i) for the partitions of the rank, such that all ranks take part in the same number of
 * reads: those with fewer partitions repeat some.
 */
template <typename ReadF> void forEachRead(const PartitionRange& range, ReadF&& read) {
  for (std::size_t i = 0; i < range.maxCount; ++i) {
    read(i % range.count);
  }
}

std::vector<Partition> readPartitions(const NetCdfFile& file, const PartitionRange& range) {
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
  std::vector<Partition> partitions(range.count);
  forEachRead(range, [&](std::size_t i) {
    auto& partition = partitions[i];
    const auto index = range.first + i;
    partition.index = index;
    partition.cells = file.readSize(cellCount, index);
    file.read(cellVertices, index, partition.cells, CellVertices, partition.cellVertices);
    file.read(boundaries, index, partition.cells, CellFaces, partition.boundaries);
    if (groups.has_value()) {
      file.read(*groups, index, partition.cells, 1, partition.groups);
    }
    partition.vertices = file.readSize(vertexCount, index);
    file.read(coordinates, index, partition.vertices, 3, partition.coordinates);
  });
  for (const auto& partition : partitions) {
    for (std::size_t i = 0; i < partition.cellVertices.size(); ++i) {
      const auto vertex = partition.cellVertices[i];
      if (vertex < 0 || static_cast<std::size_t>(vertex) >= partition.vertices) {
        logError() << "The element" << i / CellVertices << "of the partition" << partition.index
                   << "has the vertex" << vertex << ", but the partition only has"
                   << partition.vertices << "vertices";
      }
    }
  }
  return partitions;
}

/**
 * Whether any partition has a periodic side. Collective.
 */
bool hasPeriodicSides(const std::vector<Partition>& partitions, MPI_Comm comm) {
  int found = std::any_of(partitions.begin(), partitions.end(),
                          [](const Partition& partition) {
                            const auto& boundaries = partition.boundaries;
                            return std::find(boundaries.begin(), boundaries.end(), Periodic) !=
                                   boundaries.end();
                          })
                  ? 1
                  : 0;
  MPI_Allreduce(MPI_IN_PLACE, &found, 1, MPI_INT, MPI_MAX, comm);
  return found != 0;
}

void readNeighbors(const NetCdfFile& file, const PartitionRange& range,
                   std::vector<Partition>& partitions) {
  const auto neighborPartitions = file.neighborVariable("element_neighbor_ranks");
  const auto neighborCells = file.neighborVariable("element_neighbors");
  const auto neighborSides = file.neighborVariable("element_neighbor_sides");
  const auto orientations = file.neighborVariable("element_side_orientations");
  const auto exchangeIndices = file.neighborVariable("element_mpi_indices");
  forEachRead(range, [&](std::size_t i) {
    const auto read = [&](int variable, std::vector<int>& values) {
      file.read(variable, partitions[i].index, partitions[i].cells, CellFaces, values);
    };
    auto& neighbors = partitions[i].neighbors;
    read(neighborPartitions, neighbors.partitions);
    read(neighborCells, neighbors.cells);
    read(neighborSides, neighbors.sides);
    read(orientations, neighbors.orientations);
    read(exchangeIndices, neighbors.exchangeIndices);
  });
}

/** A side with a periodic boundary condition */
struct PeriodicSide {
  /** The same for the two sides which belong together, and for no others */
  std::array<std::int64_t, 3> key;
  std::int64_t partition;
  std::int64_t cell;
  int side;
  int neighborSide;
  int orientation;
  std::array<std::uint64_t, SideVertices> vertices;
  std::array<std::array<double, 3>, SideVertices> coordinates;
};

/**
 * Ends the program, as the periodic boundaries cannot be translated.
 */
void failFor(const PeriodicSide& side, const char* reason) {
  logError() << "The periodic boundaries of the mesh are not consistent: the side" << side.side
             << "of the element" << side.cell << "in the partition" << side.partition << reason;
}

/**
 * Whether the second side is the first one moved by a constant distance, with vertex k of the first
 * side at the vertex matching[k] of the second one.
 */
bool isTranslated(const PeriodicSide& a, const PeriodicSide& b,
                  const std::array<std::size_t, SideVertices>& matching) {
  // far more than what the precision of the coordinates may cause, but less than between two
  // vertices of the side
  constexpr double Tolerance = 1e-2;
  double longestEdge = 0;
  double difference = 0;
  for (std::size_t k = 0; k < SideVertices; ++k) {
    const auto next = (k + 1) % SideVertices;
    double edge = 0;
    double change = 0;
    for (std::size_t d = 0; d < 3; ++d) {
      const auto here = a.coordinates[next][d] - a.coordinates[k][d];
      const auto there = b.coordinates[matching[next]][d] - b.coordinates[matching[k]][d];
      edge += here * here;
      change += (here - there) * (here - there);
    }
    longestEdge = std::max(longestEdge, edge);
    difference = std::max(difference, change);
  }
  return difference <= Tolerance * Tolerance * longestEdge;
}

/**
 * Finds out which vertices are the same because of the periodic boundaries. SeisSol used to take
 * the neighbors of all sides from the file, while it finds them by the vertices of the cells today.
 * Collective among the ranks which have partitions.
 *
 * @param ids The numbers of the vertices of all partitions of the rank
 */
std::vector<VertexPair> periodicVertices(const std::vector<Partition>& partitions,
                                         const PartitionRange& range,
                                         const std::vector<std::uint64_t>& ids, MPI_Comm comm) {
  int size = 1;
  MPI_Comm_size(comm, &size);

  // the two sides which belong together meet at the rank of the lower of their partitions
  std::vector<std::vector<PeriodicSide>> outgoing(size);
  std::size_t firstVertex = 0;
  for (const auto& partition : partitions) {
    const auto& neighbors = partition.neighbors;
    for (std::size_t i = 0; i < partition.boundaries.size(); ++i) {
      if (partition.boundaries[i] != Periodic) {
        continue;
      }
      PeriodicSide side{};
      side.partition = static_cast<std::int64_t>(partition.index);
      side.cell = static_cast<std::int64_t>(i / CellFaces);
      side.side = static_cast<int>(i % CellFaces);
      side.neighborSide = neighbors.sides[i];
      side.orientation = neighbors.orientations[i];
      for (std::size_t k = 0; k < SideVertices; ++k) {
        const auto vertex =
            partition.cellVertices[side.cell * CellVertices + VerticesOfSide[side.side][k]];
        side.vertices[k] = ids[firstVertex + vertex];
        std::copy_n(&partition.coordinates[vertex * 3], 3, side.coordinates[k].begin());
      }

      const std::int64_t other = neighbors.partitions[i];
      if (other == side.partition) {
        const std::int64_t neighbor = neighbors.cells[i];
        if (neighbor < 0 || neighbor >= static_cast<std::int64_t>(partition.cells)) {
          failFor(side, "has no neighbor");
        }
        constexpr std::int64_t Sides = CellFaces;
        side.key = {other, other,
                    std::min(side.cell * Sides + side.side, neighbor * Sides + side.neighborSide)};
      } else {
        side.key = {std::min(side.partition, other), std::max(side.partition, other),
                    neighbors.exchangeIndices[i]};
      }
      const auto owner = side.key[0] / static_cast<std::int64_t>(range.maxCount);
      if (owner < 0 || owner >= size) {
        failFor(side, "has its neighbor in a partition which does not exist");
      }
      outgoing[owner].push_back(side);
    }
    firstVertex += partition.vertices;
  }

  std::vector<PeriodicSide> sides;
  for (const auto& received : exchangeByRank(outgoing, comm)) {
    sides.insert(sides.end(), received.begin(), received.end());
  }
  std::sort(sides.begin(), sides.end(), [](const PeriodicSide& a, const PeriodicSide& b) {
    return std::tie(a.key, a.partition, a.cell, a.side) <
           std::tie(b.key, b.partition, b.cell, b.side);
  });

  std::vector<VertexPair> pairs;
  for (std::size_t i = 0; i < sides.size(); i += 2) {
    const auto& a = sides[i];
    if (i + 1 == sides.size() || sides[i + 1].key != a.key) {
      failFor(a, "is not the neighbor of its neighbor");
    }
    const auto& b = sides[i + 1];
    if (i + 2 < sides.size() && sides[i + 2].key == a.key) {
      failFor(sides[i + 2], "belongs to more than one other side");
    }
    if (a.neighborSide != b.side || b.neighborSide != a.side || a.orientation != b.orientation ||
        (a.partition == b.partition && a.key[0] != a.key[1])) {
      failFor(a, "and its neighbor do not agree about each other");
    }
    if (a.orientation < 0 || a.orientation >= static_cast<int>(SideVertices)) {
      failFor(a, "has an invalid orientation");
    }
    std::array<std::size_t, SideVertices> matching{};
    for (std::size_t k = 0; k < SideVertices; ++k) {
      matching[k] = (static_cast<std::size_t>(a.orientation) + SideVertices - k) % SideVertices;
      if (a.vertices[k] != b.vertices[matching[k]]) {
        pairs.push_back({a.vertices[k], b.vertices[matching[k]]});
      }
    }
    if (!isTranslated(a, b, matching)) {
      failFor(a, "does not match the side it belongs to");
    }
  }
  return pairs;
}

/**
 * Joins the partitions to one mesh. Collective among the ranks which have some.
 */
Mesh joinPartitions(const std::vector<Partition>& partitions, const PartitionRange& range,
                    bool periodic, MPI_Comm comm) {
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

  if (periodic) {
    logInfo() << "Identifying the vertices of the periodic boundaries";
    mesh.identify = identifyVertices(periodicVertices(partitions, range, filtered.ids, comm),
                                     mesh.vertexCount(), comm);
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
  const PartitionRange range{first, count, getBlockRange(partitionCount, 0, size).second};

  // only the ranks with partitions read the file
  MPI_Comm readers = MPI_COMM_NULL;
  MPI_Comm_split(comm, range.count > 0 ? 0 : MPI_UNDEFINED, 0, &readers);
  Mesh mesh;
  if (range.count > 0) {
    std::vector<Partition> partitions;
    bool periodic = false;
    {
      const NetCdfFile openFile(file, readers);
      partitions = readPartitions(openFile, range);
      periodic = hasPeriodicSides(partitions, readers);
      if (periodic) {
        readNeighbors(openFile, range, partitions);
      }
    }
    mesh = joinPartitions(partitions, range, periodic, readers);
    MPI_Comm_free(&readers);
  }
  return mesh;
}

} // namespace puml
