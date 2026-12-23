// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#include "DistributedGMSHReader.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <numeric>
#include <unordered_map>
#include <utility>
#include <vector>

#include "Msh4Index.h"
#include "helper/Distributor.h"
#include "helper/Exchange.h"
#include "mesh/CellType.h"
#include "mesh/FaceKey.h"
#include "mesh/PhysicalName.h"
#include "utils/logger.h"

namespace puml {

namespace {

/**
 * Reads values of a binary MSH 4.1 file at given offsets.
 */
class RawMshFile {
  public:
  RawMshFile(const std::string& fileName, const Msh4Index& index);
  ~RawMshFile();
  RawMshFile(const RawMshFile&) = delete;
  RawMshFile& operator=(const RawMshFile&) = delete;

  void readSizes(std::uint64_t offset, std::size_t count, std::uint64_t* values);
  void readDoubles(std::uint64_t offset, std::size_t count, double* values);

  private:
  void readBytes(std::uint64_t offset, std::size_t bytes, void* data);

  std::FILE* file = nullptr;
  std::uint64_t dataSize;
  bool swapBytes;
  std::vector<std::uint32_t> narrowSizes;
};

template <typename T> T swapBytesOf(T value) {
  std::array<unsigned char, sizeof(T)> bytes{};
  std::memcpy(bytes.data(), &value, sizeof(T));
  std::reverse(bytes.begin(), bytes.end());
  std::memcpy(&value, bytes.data(), sizeof(T));
  return value;
}

RawMshFile::RawMshFile(const std::string& fileName, const Msh4Index& index)
    : dataSize(index.dataSize), swapBytes(index.swapBytes) {
  file = std::fopen(fileName.c_str(), "rb");
  if (file == nullptr) {
    logError() << "Unable to open MSH file" << fileName;
  }
}

RawMshFile::~RawMshFile() {
  if (file != nullptr) {
    std::fclose(file);
  }
}

void RawMshFile::readBytes(std::uint64_t offset, std::size_t bytes, void* data) {
  if (std::fseek(file, static_cast<long>(offset), SEEK_SET) != 0 ||
      std::fread(data, 1, bytes, file) != bytes) {
    logError() << "Unexpected end of file in binary data";
  }
}

void RawMshFile::readSizes(std::uint64_t offset, std::size_t count, std::uint64_t* values) {
  if (dataSize == sizeof(std::uint64_t)) {
    readBytes(offset, count * sizeof(std::uint64_t), values);
    if (swapBytes) {
      std::transform(values, values + count, values, swapBytesOf<std::uint64_t>);
    }
  } else {
    narrowSizes.resize(count);
    readBytes(offset, count * sizeof(std::uint32_t), narrowSizes.data());
    for (std::size_t i = 0; i < count; ++i) {
      values[i] = swapBytes ? swapBytesOf(narrowSizes[i]) : narrowSizes[i];
    }
  }
}

void RawMshFile::readDoubles(std::uint64_t offset, std::size_t count, double* values) {
  readBytes(offset, count * sizeof(double), values);
  if (swapBytes) {
    std::transform(values, values + count, values, swapBytesOf<double>);
  }
}

/**
 * Calls f(block, begin, count) for the parts of the items [first, last) of the concatenated
 * blocks, where begin is relative to the block.
 */
template <typename Block, typename F>
void forBlockRanges(const std::vector<Block>& blocks, std::uint64_t first, std::uint64_t last,
                    F&& f) {
  std::uint64_t blockStart = 0;
  for (const auto& block : blocks) {
    const std::uint64_t blockEnd = blockStart + block.count;
    const std::uint64_t begin = std::max(first, blockStart);
    const std::uint64_t end = std::min(last, blockEnd);
    if (begin < end) {
      f(block, begin - blockStart, end - begin);
    }
    blockStart = blockEnd;
  }
}

// items are read in pieces of at most this many
constexpr std::uint64_t Piece = std::uint64_t{1} << 20;

class DistributedGMSHReader {
  public:
  explicit DistributedGMSHReader(MPI_Comm comm) : comm(comm) {
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);
  }

  /**
   * The part of the mesh of this rank; possible only once.
   */
  Mesh read(const std::string& meshFile) {
    readIndex(meshFile);
    RawMshFile file(meshFile, index);
    readNodes(file);
    readCells(file);
    matchBoundaryConditions(file);
    if (highOrder) {
      findVertices();
      gatherHighOrderGeometry();
      distributeVertices();
      for (auto& vertex : local.connectivity) {
        vertex = vertexOf(vertex);
      }
    } else {
      numVertices = index.numNodes;
      local.geometry = std::move(nodeCoordinates);
    }
    std::vector<double>().swap(nodeCoordinates);
    identifyPeriodicNodes();
    return std::move(local);
  }

  private:
  struct NodeRecord {
    std::uint64_t index;
    double x[3];
  };
  struct FaceRecord {
    FaceKey vertices;
    std::int64_t bc;
  };
  struct FaceQuery {
    FaceKey vertices;
    std::uint64_t localFace;
  };
  struct FaceReply {
    std::uint64_t localFace;
    std::int64_t bc;
  };
  struct Identification {
    std::uint64_t vertex;
    std::uint64_t representative;
  };
  constexpr static std::int64_t NoMatch = -1;

  [[nodiscard]] std::uint64_t localFirstNode() const {
    return getChunksum(index.numNodes, rank, size);
  }
  [[nodiscard]] std::uint64_t localNodeCount() const {
    return getChunksize(index.numNodes, rank, size);
  }
  [[nodiscard]] int nodeOwner(std::uint64_t node) const {
    return getChunkOwner(index.numNodes, node, size);
  }
  [[nodiscard]] std::uint64_t localFirstVertex() const {
    return getChunksum(numVertices, rank, size);
  }
  [[nodiscard]] std::uint64_t localVertexCount() const {
    return getChunksize(numVertices, rank, size);
  }
  [[nodiscard]] int vertexOwner(std::uint64_t vertex) const {
    return getChunkOwner(numVertices, vertex, size);
  }

  /** Whether a node is a vertex; every node is one in a mesh of linear cells */
  [[nodiscard]] bool isVertex(std::uint64_t node) const {
    return !highOrder || ((vertexBits[node / 64] >> (node % 64)) & 1) != 0;
  }
  [[nodiscard]] std::uint64_t vertexOf(std::uint64_t node) const {
    if (!highOrder) {
      return node;
    }
    const auto below = vertexBits[node / 64] & ((std::uint64_t{1} << (node % 64)) - 1);
    return verticesBefore[node / 64] + static_cast<std::uint64_t>(__builtin_popcountll(below));
  }

  [[nodiscard]] std::uint64_t nodeIndex(std::uint64_t tag) const {
    if (tag < index.firstNodeTag || tag - index.firstNodeTag >= index.numNodes) {
      logError() << "Unknown node tag" << tag;
    }
    return tag - index.firstNodeTag;
  }

  template <typename T> void broadcastVector(std::vector<T>& values) {
    std::uint64_t count = values.size();
    MPI_Bcast(&count, 1, MPI_UINT64_T, 0, comm);
    values.resize(count);
    MPI_Bcast(values.data(), static_cast<int>(count * sizeof(T)), MPI_BYTE, 0, comm);
  }

  void readIndex(const std::string& meshFile) {
    if (rank == 0) {
      Msh4Indexer indexer;
      if (!indexer.parseFile(meshFile)) {
        logError() << meshFile.c_str() << std::endl << indexer.getErrorMessage();
      }
      index = indexer.getIndex();
      local.physicalNames = indexer.getPhysicalNames();
    }
    std::array<std::uint64_t, 6> scalars{
        index.dataSize, index.swapBytes ? 1U : 0U,        index.firstNodeTag,
        index.numNodes, index.periodic.empty() ? 0U : 1U, index.highOrder ? 1U : 0U};
    MPI_Bcast(scalars.data(), scalars.size(), MPI_UINT64_T, 0, comm);
    index.dataSize = scalars[0];
    index.swapBytes = scalars[1] != 0;
    index.firstNodeTag = scalars[2];
    index.numNodes = scalars[3];
    hasIdentify = scalars[4] != 0;
    highOrder = scalars[5] != 0;
    broadcastPhysicalNames(local.physicalNames, 0, comm);
    broadcastVector(index.nodeBlocks);
    broadcastVector(index.cellBlocks);
    broadcastVector(index.facetBlocks);
    numCells = 0;
    for (const auto& block : index.cellBlocks) {
      numCells += block.count;
    }
  }

  void readNodes(RawMshFile& file) {
    const std::uint64_t first = getChunksum(index.numNodes, rank, size);
    const std::uint64_t last = first + getChunksize(index.numNodes, rank, size);

    std::vector<std::vector<NodeRecord>> outgoing(size);
    std::vector<std::uint64_t> tags;
    std::vector<double> coordinates;
    forBlockRanges(index.nodeBlocks, first, last,
                   [&](const Msh4NodeBlock& block, std::uint64_t begin, std::uint64_t count) {
                     for (std::uint64_t done = 0; done < count; done += Piece) {
                       const auto n = std::min(Piece, count - done);
                       tags.resize(n);
                       coordinates.resize(n * block.valuesPerNode);
                       file.readSizes(block.tagsOffset + (begin + done) * index.dataSize, n,
                                      tags.data());
                       file.readDoubles(block.coordinatesOffset +
                                            (begin + done) * block.valuesPerNode * sizeof(double),
                                        coordinates.size(), coordinates.data());
                       for (std::uint64_t i = 0; i < n; ++i) {
                         const auto vertex = nodeIndex(tags[i]);
                         const double* x = &coordinates[i * block.valuesPerNode];
                         outgoing[nodeOwner(vertex)].push_back({vertex, {x[0], x[1], x[2]}});
                       }
                     }
                   });

    const auto incoming = exchangeByRank(outgoing, comm);
    std::vector<std::vector<NodeRecord>>().swap(outgoing);

    const auto localFirst = localFirstNode();
    nodeCoordinates.assign(localNodeCount() * 3, 0.0);
    std::vector<bool> defined(localNodeCount(), false);
    std::uint64_t numDefined = 0;
    for (const auto& records : incoming) {
      for (const auto& record : records) {
        const auto localVertex = record.index - localFirst;
        if (defined[localVertex]) {
          logError() << "Duplicate node tag" << record.index + index.firstNodeTag;
        }
        defined[localVertex] = true;
        ++numDefined;
        std::copy_n(record.x, 3, &nodeCoordinates[localVertex * 3]);
      }
    }
    if (numDefined != localNodeCount()) {
      logError() << "Missing nodes: the node tags are not unique";
    }
  }

  void readCells(RawMshFile& file) {
    const std::uint64_t first = getChunksum(numCells, rank, size);
    const std::uint64_t count = getChunksize(numCells, rank, size);
    local.cellTypes.reserve(count);
    local.groups.reserve(count);
    if (highOrder) {
      local.orders.reserve(count);
    }
    std::uint64_t vertices = 0;
    std::uint64_t otherNodes = 0;
    forBlockRanges(
        index.cellBlocks, first, first + count,
        [&](const Msh4ElementBlock& block, std::uint64_t /*begin*/, std::uint64_t blockCount) {
          const auto vertexCount = shapeOf(gmshElementType(block.type).cellType).vertexCount;
          vertices += blockCount * vertexCount;
          otherNodes += blockCount * (block.nodesPerElement - vertexCount);
        });
    local.connectivity.reserve(vertices);
    highOrderNodes.reserve(otherNodes);

    std::vector<std::uint64_t> values;
    forBlockRanges(
        index.cellBlocks, first, first + count,
        [&](const Msh4ElementBlock& block, std::uint64_t begin, std::uint64_t blockCount) {
          const auto element = gmshElementType(block.type);
          const auto vertexCount = shapeOf(element.cellType).vertexCount;
          const std::uint64_t valuesPerCell = 1 + block.nodesPerElement;
          for (std::uint64_t done = 0; done < blockCount; done += Piece) {
            const auto n = std::min(Piece, blockCount - done);
            values.resize(n * valuesPerCell);
            file.readSizes(block.offset + (begin + done) * valuesPerCell * index.dataSize,
                           values.size(), values.data());
            for (std::uint64_t e = 0; e < n; ++e) {
              // the vertices of a cell come first, the other nodes follow
              for (std::size_t k = 0; k < block.nodesPerElement; ++k) {
                const auto node = nodeIndex(values[e * valuesPerCell + 1 + k]);
                (k < vertexCount ? local.connectivity : highOrderNodes).push_back(node);
              }
              local.cellTypes.push_back(element.cellType);
              local.groups.push_back(static_cast<int>(block.physical));
              if (highOrder) {
                local.orders.push_back(static_cast<std::uint8_t>(element.order));
              }
            }
          }
        });
  }

  /**
   * Marks the nodes which are a vertex of a cell, in a bit set of all nodes, which all ranks share.
   */
  void findVertices() {
    vertexBits.assign((index.numNodes + 63) / 64, 0);
    for (const auto node : local.connectivity) {
      vertexBits[node / 64] |= std::uint64_t{1} << (node % 64);
    }
    MPI_Allreduce(MPI_IN_PLACE, vertexBits.data(), static_cast<int>(vertexBits.size()),
                  MPI_UINT64_T, MPI_BOR, comm);
    verticesBefore.resize(vertexBits.size());
    numVertices = 0;
    for (std::size_t word = 0; word < vertexBits.size(); ++word) {
      verticesBefore[word] = numVertices;
      numVertices += static_cast<std::uint64_t>(__builtin_popcountll(vertexBits[word]));
    }
  }

  /**
   * Fetches the coordinates of the other nodes of the local cells from the ranks which read them.
   */
  void gatherHighOrderGeometry() {
    std::vector<std::uint64_t> wanted(highOrderNodes);
    std::sort(wanted.begin(), wanted.end());
    wanted.erase(std::unique(wanted.begin(), wanted.end()), wanted.end());
    std::vector<std::vector<std::uint64_t>> requests(size);
    for (const auto node : wanted) {
      requests[nodeOwner(node)].push_back(node);
    }

    const auto firstNode = localFirstNode();
    std::vector<std::vector<NodeRecord>> replies(size);
    const auto received = exchangeByRank(requests, comm);
    for (int r = 0; r < size; ++r) {
      for (const auto node : received[r]) {
        const double* x = &nodeCoordinates[(node - firstNode) * 3];
        replies[r].push_back({node, {x[0], x[1], x[2]}});
      }
    }

    // the replies come in the order of the requests, which is the order of the wanted nodes
    std::vector<double> coordinates(wanted.size() * 3);
    std::size_t position = 0;
    for (const auto& records : exchangeByRank(replies, comm)) {
      for (const auto& record : records) {
        if (record.index != wanted[position]) {
          logError() << "Received the coordinates of node" << record.index << "instead of"
                     << wanted[position];
        }
        std::copy_n(record.x, 3, &coordinates[position * 3]);
        ++position;
      }
    }

    local.highOrderGeometry.reserve(highOrderNodes.size() * 3);
    for (const auto node : highOrderNodes) {
      const auto i = static_cast<std::size_t>(std::lower_bound(wanted.begin(), wanted.end(), node) -
                                              wanted.begin());
      local.highOrderGeometry.insert(local.highOrderGeometry.end(), &coordinates[i * 3],
                                     &coordinates[i * 3] + 3);
    }
    std::vector<std::uint64_t>().swap(highOrderNodes);
  }

  /**
   * Sends the coordinates of the vertices from the ranks which read their nodes to the ranks which
   * own them.
   */
  void distributeVertices() {
    std::vector<std::vector<NodeRecord>> outgoing(size);
    const auto firstNode = localFirstNode();
    for (std::uint64_t i = 0; i < localNodeCount(); ++i) {
      const auto node = firstNode + i;
      if (isVertex(node)) {
        const auto vertex = vertexOf(node);
        const double* x = &nodeCoordinates[i * 3];
        outgoing[vertexOwner(vertex)].push_back({vertex, {x[0], x[1], x[2]}});
      }
    }
    const auto firstVertex = localFirstVertex();
    local.geometry.assign(localVertexCount() * 3, 0.0);
    for (const auto& records : exchangeByRank(outgoing, comm)) {
      for (const auto& record : records) {
        std::copy_n(record.x, 3, &local.geometry[(record.index - firstVertex) * 3]);
      }
    }
  }

  void matchBoundaryConditions(RawMshFile& file) {
    std::uint64_t numFacets = 0;
    for (const auto& block : index.facetBlocks) {
      numFacets += block.count;
    }
    const std::uint64_t first = getChunksum(numFacets, rank, size);
    const std::uint64_t last = first + getChunksize(numFacets, rank, size);

    // the boundary faces go to the ranks given by their hash; their vertices are marked in a bit
    // set of all vertices, which all ranks share
    std::vector<std::vector<FaceRecord>> outgoingFaces(size);
    std::vector<std::uint64_t> onBoundary((index.numNodes + 63) / 64, 0);
    std::vector<std::uint64_t> values;
    forBlockRanges(index.facetBlocks, first, last,
                   [&](const Msh4ElementBlock& block, std::uint64_t begin, std::uint64_t count) {
                     const auto faceVertices = gmshElementType(block.type).faceVertices;
                     const std::uint64_t valuesPerFacet = 1 + block.nodesPerElement;
                     for (std::uint64_t done = 0; done < count; done += Piece) {
                       const auto n = std::min(Piece, count - done);
                       values.resize(n * valuesPerFacet);
                       file.readSizes(block.offset +
                                          (begin + done) * valuesPerFacet * index.dataSize,
                                      values.size(), values.data());
                       for (std::uint64_t e = 0; e < n; ++e) {
                         FaceKey face;
                         face.fill(NoVertex);
                         for (std::size_t k = 0; k < faceVertices; ++k) {
                           face[k] = nodeIndex(values[e * valuesPerFacet + 1 + k]);
                           onBoundary[face[k] / 64] |= std::uint64_t{1} << (face[k] % 64);
                         }
                         std::sort(face.begin(), face.end());
                         outgoingFaces[hashFace(face) % size].push_back({face, block.physical});
                       }
                     }
                   });

    std::vector<FaceRecord> faceTable;
    for (const auto& faces : exchangeByRank(outgoingFaces, comm)) {
      faceTable.insert(faceTable.end(), faces.begin(), faces.end());
    }
    std::vector<std::vector<FaceRecord>>().swap(outgoingFaces);
    const auto byVertices = [](const FaceRecord& a, const FaceRecord& b) {
      return a.vertices < b.vertices;
    };
    std::sort(faceTable.begin(), faceTable.end(), byVertices);

    MPI_Allreduce(MPI_IN_PLACE, onBoundary.data(), static_cast<int>(onBoundary.size()),
                  MPI_UINT64_T, MPI_BOR, comm);
    const auto vertexOnBoundary = [&](std::uint64_t vertex) {
      return ((onBoundary[vertex / 64] >> (vertex % 64)) & 1) != 0;
    };

    const std::uint64_t numLocalCells = local.cellTypes.size();
    // only faces with all vertices on the surface mesh can be part of it
    std::vector<std::vector<FaceQuery>> queries(size);
    std::uint64_t firstVertex = 0;
    std::uint64_t firstFace = 0;
    for (std::uint64_t cell = 0; cell < numLocalCells; ++cell) {
      const auto& shape = shapeOf(local.cellTypes[cell]);
      const auto* vertices = &local.connectivity[firstVertex];
      const auto cellFaces = firstFace;
      firstVertex += shape.vertexCount;
      firstFace += shape.faceCount;
      std::array<bool, MaxCellVertices> flagged{};
      std::size_t numFlagged = 0;
      for (std::size_t k = 0; k < shape.vertexCount; ++k) {
        flagged[k] = vertexOnBoundary(vertices[k]);
        numFlagged += flagged[k] ? 1 : 0;
      }
      if (numFlagged < 3) {
        continue;
      }
      for (std::size_t f = 0; f < shape.faceCount; ++f) {
        const auto* corners = shape.faceVertices[f].data();
        if (std::all_of(corners, corners + shape.faceVertexCount[f],
                        [&](std::size_t k) { return flagged[k]; })) {
          const auto face = faceKey(shape, f, vertices);
          queries[hashFace(face) % size].push_back({face, cellFaces + f});
        }
      }
    }

    const auto received = exchangeByRank(queries, comm);
    std::vector<std::vector<FaceQuery>>().swap(queries);
    std::vector<std::vector<FaceReply>> replies(size);
    for (int r = 0; r < size; ++r) {
      for (const auto& query : received[r]) {
        const FaceRecord key{query.vertices, 0};
        const auto [lower, upper] =
            std::equal_range(faceTable.begin(), faceTable.end(), key, byVertices);
        if (upper - lower > 1) {
          logError() << "A face of an element exists multiple times in the surface mesh.";
        }
        replies[r].push_back({query.localFace, lower != upper ? lower->bc : NoMatch});
      }
    }

    local.boundaries.assign(firstFace, 0);
    for (const auto& answersFrom : exchangeByRank(replies, comm)) {
      for (const auto& reply : answersFrom) {
        if (reply.bc != NoMatch) {
          local.boundaries[reply.localFace] = static_cast<int>(boundaryConditionOf(reply.bc));
        }
      }
    }
  }

  void identifyPeriodicNodes() {
    if (!hasIdentify) {
      return;
    }
    // rank 0 joins the periodic nodes into classes, represented by their smallest vertex; nodes
    // which are no vertices drop out
    std::vector<std::vector<Identification>> outgoing(size);
    if (rank == 0) {
      std::unordered_map<std::uint64_t, std::uint64_t> parent;
      const auto find = [&](std::uint64_t node) {
        auto it = parent.try_emplace(node, node).first;
        while (it->second != it->first) {
          const auto next = parent.find(it->second);
          it->second = next->second;
          it = next;
        }
        return it->first;
      };
      for (const auto& [nodeTag, masterTag] : index.periodic) {
        const auto a = find(nodeIndex(nodeTag));
        const auto b = find(nodeIndex(masterTag));
        parent[std::max(a, b)] = std::min(a, b);
      }
      std::vector<std::uint64_t> nodes;
      nodes.reserve(parent.size());
      for (const auto& entry : parent) {
        if (isVertex(entry.first)) {
          nodes.push_back(entry.first);
        }
      }
      std::unordered_map<std::uint64_t, std::uint64_t> smallest;
      for (const auto node : nodes) {
        const auto [it, inserted] = smallest.try_emplace(find(node), node);
        if (!inserted) {
          it->second = std::min(it->second, node);
        }
      }
      for (const auto node : nodes) {
        const auto vertex = vertexOf(node);
        outgoing[vertexOwner(vertex)].push_back({vertex, vertexOf(smallest[find(node)])});
      }
    }

    const auto localFirst = localFirstVertex();
    local.identify.resize(localVertexCount());
    std::iota(local.identify.begin(), local.identify.end(), localFirst);
    for (const auto& identifications : exchangeByRank(outgoing, comm)) {
      for (const auto& identification : identifications) {
        local.identify[identification.vertex - localFirst] = identification.representative;
      }
    }
  }

  MPI_Comm comm;
  int rank = 0;
  int size = 1;
  Msh4Index index;
  std::uint64_t numCells = 0;
  bool hasIdentify = false;
  bool highOrder = false;
  std::uint64_t numVertices = 0;
  /** The coordinates of the chunk of the nodes this rank read */
  std::vector<double> nodeCoordinates;
  /** The nodes of the local cells but their vertices, one cell after the other */
  std::vector<std::uint64_t> highOrderNodes;
  /** Which nodes are vertices, and how many vertices come before the nodes of each word */
  std::vector<std::uint64_t> vertexBits;
  std::vector<std::uint64_t> verticesBefore;
  Mesh local;
};

} // namespace

Mesh readBinaryMsh4(const std::string& file, MPI_Comm comm) {
  return DistributedGMSHReader(comm).read(file);
}

} // namespace puml
