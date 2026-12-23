// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#include "ParallelGambitReader.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <tuple>
#include <vector>

#include "GambitReader.h"
#include "helper/Distributor.h"
#include "third_party/MPITraits.h"
#include "utils/logger.h"

namespace puml {

namespace {

int messageSize(std::size_t count) {
  if (count > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    logError() << "MPI message too large:" << count;
  }
  return static_cast<int>(count);
}

/**
 * Reads items with rank 0 and sends every rank its chunk, as given by getChunksize. Collective.
 *
 * @param read Callable (start, count, buffer) reading <code>count</code> items from
 * <code>start</code> on
 */
template <typename T, typename ReadF>
void readChunks(std::size_t total, std::size_t valuesPerItem, std::vector<T>& local,
                const char* name, ReadF&& read, MPI_Comm comm) {
  int rank = 0;
  int size = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  if (rank != 0) {
    MPI_Recv(local.data(), messageSize(local.size()), tndm::mpi_type_t<T>(), 0, 0, comm,
             MPI_STATUS_IGNORE);
    return;
  }

  // two send buffers, so that reading the next chunk overlaps with sending the previous one
  const std::size_t maxCount = getChunksize(total, 0, size);
  std::array<std::vector<T>, 2> buffers;
  std::array<MPI_Request, 2> requests = {MPI_REQUEST_NULL, MPI_REQUEST_NULL};
  for (int to = 1; to < size; ++to) {
    const auto slot = to % 2;
    MPI_Wait(&requests[slot], MPI_STATUS_IGNORE);
    buffers[slot].resize(maxCount * valuesPerItem);

    const std::size_t count = getChunksize(total, to, size);
    logInfo() << "Reading" << name << "for rank" << to << "of" << size;
    read(getChunksum(total, to, size), count, buffers[slot].data());
    MPI_Isend(buffers[slot].data(), messageSize(count * valuesPerItem), tndm::mpi_type_t<T>(), to,
              0, comm, &requests[slot]);
  }

  logInfo() << "Reading" << name << "for rank 0 of" << size;
  read(0, maxCount, local.data());
  MPI_Waitall(2, requests.data(), MPI_STATUSES_IGNORE);
}

/**
 * Reads entries for the elements in pieces with rank 0, and stores the value of every entry in
 * <code>local[localElement * slotsPerElement + slot]</code> on the rank which owns the element.
 * Collective.
 *
 * @param read Callable (start, count, entries) reading <code>count</code> entries from
 * <code>start</code> on
 * @param decode Callable returning the tuple (element, slot, value) of an entry
 */
template <typename Entry, typename ReadF, typename DecodeF>
void readEntries(std::size_t entryCount, std::size_t elementCount, std::size_t slotsPerElement,
                 std::vector<int>& local, const char* name, ReadF&& read, DecodeF&& decode,
                 MPI_Comm comm) {
  int rank = 0;
  int size = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  const auto valueType = tndm::mpi_type_t<std::int64_t>();
  const auto sizeType = tndm::mpi_type_t<std::size_t>();

  if (rank != 0) {
    std::vector<std::int64_t> buffer;
    while (true) {
      std::size_t count = 0;
      MPI_Recv(&count, 1, sizeType, 0, 0, comm, MPI_STATUS_IGNORE);
      if (count == 0) {
        break;
      }
      buffer.resize(2 * count);
      MPI_Recv(buffer.data(), messageSize(buffer.size()), valueType, 0, 0, comm, MPI_STATUS_IGNORE);
      for (std::size_t i = 0; i < count; ++i) {
        local[buffer[2 * i]] = static_cast<int>(buffer[2 * i + 1]);
      }
    }
    return;
  }

  const std::size_t chunkSize = std::max(getChunksize(elementCount, 0, size), std::size_t{1});
  std::vector<Entry> entries(std::min(chunkSize, entryCount));
  std::vector<std::vector<std::int64_t>> outgoing(size);
  std::vector<std::size_t> counts(size, 0);
  std::vector<MPI_Request> requests(2 * size, MPI_REQUEST_NULL);

  for (std::size_t start = 0; start < entryCount; start += chunkSize) {
    const std::size_t count = std::min(chunkSize, entryCount - start);
    logInfo() << "Reading" << name << start << "to" << start + count << "of" << entryCount;
    read(start, count, entries.data());

    // the send buffers of the previous chunk are reused
    MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
    for (auto& buffer : outgoing) {
      buffer.clear();
    }

    for (std::size_t i = 0; i < count; ++i) {
      const auto [element, slot, value] = decode(entries[i]);
      if (element >= elementCount || slot >= slotsPerElement) {
        logError() << "Invalid" << name << "entry: element" << element << "slot" << slot;
      }
      const int owner = getChunkOwner(elementCount, element, size);
      const std::size_t index =
          (element - getChunksum(elementCount, owner, size)) * slotsPerElement + slot;
      if (owner == 0) {
        local[index] = value;
      } else {
        outgoing[owner].push_back(static_cast<std::int64_t>(index));
        outgoing[owner].push_back(value);
      }
    }

    for (int to = 1; to < size; ++to) {
      if (outgoing[to].empty()) {
        continue;
      }
      counts[to] = outgoing[to].size() / 2;
      MPI_Isend(&counts[to], 1, sizeType, to, 0, comm, &requests[2 * to]);
      MPI_Isend(outgoing[to].data(), messageSize(outgoing[to].size()), valueType, to, 0, comm,
                &requests[2 * to + 1]);
    }
  }
  MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);

  // an empty message ends the transfer
  std::fill(counts.begin(), counts.end(), 0);
  for (int to = 1; to < size; ++to) {
    MPI_Isend(&counts[to], 1, sizeType, to, 0, comm, &requests[to]);
  }
  MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
}

} // namespace

Mesh readGambit(const std::string& file, MPI_Comm comm) {
  logInfo() << "Using Gambit mesh";
  int rank = 0;
  int size = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);

  // only rank 0 opens the file
  std::optional<GambitReader> reader;
  std::array<std::size_t, 2> counts{};
  if (rank == 0) {
    reader.emplace(file);
    counts = {reader->elementCount(), reader->vertexCount()};
  }
  MPI_Bcast(counts.data(), static_cast<int>(counts.size()), tndm::mpi_type_t<std::size_t>(), 0,
            comm);
  const auto [elementCount, vertexCount] = counts;
  auto mesh =
      tetrahedra(getChunksize(elementCount, rank, size), getChunksize(vertexCount, rank, size));

  logInfo() << "Read vertex coordinates";
  readChunks(
      vertexCount, 3, mesh.geometry, "vertices",
      [&](std::size_t start, std::size_t count, double* buffer) {
        reader->readVertices(start, count, buffer);
      },
      comm);

  logInfo() << "Read cell vertices";
  readChunks(
      elementCount, 4, mesh.connectivity, "elements",
      [&](std::size_t start, std::size_t count, std::uint64_t* buffer) {
        reader->readElements(start, count, buffer);
      },
      comm);

  logInfo() << "Read cell groups";
  const auto groupEntries = rank == 0 ? reader->groupEntryCount() : 0;
  if (rank == 0) {
    if (groupEntries < elementCount) {
      logWarning() << elementCount - groupEntries << "elements belong to no group and get group 0";
    } else if (groupEntries > elementCount) {
      logWarning() << "The groups list" << groupEntries - elementCount
                   << "elements more than the mesh has; an element listed in several groups "
                      "gets the last of them";
    }
  }
  readEntries<ElementGroup>(
      groupEntries, elementCount, 1, mesh.groups, "group information",
      [&](std::size_t start, std::size_t count, ElementGroup* entries) {
        reader->readGroups(start, count, entries);
      },
      [](const ElementGroup& entry) {
        return std::make_tuple(entry.element, std::size_t{0}, entry.group);
      },
      comm);

  // the faces without a boundary condition keep a zero
  logInfo() << "Read boundary conditions";
  readEntries<GambitBoundaryFace>(
      rank == 0 ? reader->boundaryFaceCount() : 0, elementCount, 4, mesh.boundaries,
      "boundary conditions",
      [&](std::size_t start, std::size_t count, GambitBoundaryFace* entries) {
        reader->readBoundaries(start, count, entries);
      },
      [](const GambitBoundaryFace& entry) {
        return std::make_tuple(entry.element, static_cast<std::size_t>(entry.face), entry.type);
      },
      comm);
  return mesh;
}

} // namespace puml
