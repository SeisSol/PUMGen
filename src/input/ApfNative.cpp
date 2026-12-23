// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#include "ApfNative.h"

#include <mpi.h>

#include <PCU.h>
#include <apfMDS.h>
#include <apfMesh2.h>
#include <apfNumbering.h>
#include <gmi_null.h>

#include <cstddef>
#include <cstdint>
#include <vector>

#include "helper/Exchange.h"
#include "mesh/Identification.h"
#include "utils/logger.h"

namespace puml {

namespace {

// from version 3 on, PUMI communicates through an object; its C interface has moved to this header
#if __has_include(<PCU_C.h>)
class Communicator {
  public:
  apf::Mesh2* load(const char* model, const char* file) {
    return apf::loadMdsMesh(model, file, &communication);
  }

  private:
  pcu::PCU communication{MPI_COMM_WORLD};
};
#else
class Communicator {
  public:
  Communicator() { PCU_Comm_Init(); }
  ~Communicator() { PCU_Comm_Free(); }
  Communicator(const Communicator&) = delete;
  Communicator& operator=(const Communicator&) = delete;

  apf::Mesh2* load(const char* model, const char* file) { return apf::loadMdsMesh(model, file); }
};
#endif

/**
 * Calls the function for every entity of a dimension with its place among them.
 */
template <typename Function> void iterate(apf::Mesh* mesh, int dimension, Function&& function) {
  apf::MeshIterator* iterator = mesh->begin(dimension);
  std::size_t index = 0;
  while (apf::MeshEntity* entity = mesh->iterate(iterator)) {
    function(index, entity);
    ++index;
  }
  mesh->end(iterator);
}

apf::MeshTag* findTag(apf::Mesh2* mesh, const char* name) {
  apf::MeshTag* tag = mesh->findTag(name);
  if (tag == nullptr) {
    logWarning() << "The tag" << std::string(name) << "is missing in the mesh. Its values are 0.";
  }
  return tag;
}

/**
 * The vertices which are the same ones in a periodic mesh, by their numbers. A rank knows the
 * periodic copies of its vertices, which other ranks may have, only by what identifies them there.
 * Collective.
 */
std::vector<VertexPair> periodicVertices(apf::Mesh* mesh, apf::GlobalNumbering* vertexNumbers,
                                         MPI_Comm comm) {
  struct Match {
    apf::MeshEntity* copy;
    std::uint64_t vertex;
  };
  const auto numberOf = [&](apf::MeshEntity* vertex) {
    return static_cast<std::uint64_t>(apf::getNumber(vertexNumbers, vertex, 0));
  };
  int size = 1;
  MPI_Comm_size(comm, &size);
  std::vector<std::vector<Match>> outgoing(size);
  iterate(mesh, 0, [&](std::size_t /*unused*/, apf::MeshEntity* vertex) {
    apf::Matches matches;
    mesh->getMatches(vertex, matches);
    for (std::size_t i = 0; i < matches.getSize(); ++i) {
      outgoing[matches[i].peer].push_back({matches[i].entity, numberOf(vertex)});
    }
  });
  std::vector<VertexPair> pairs;
  for (const auto& received : exchangeByRank(outgoing, comm)) {
    for (const auto& [copy, vertex] : received) {
      pairs.push_back({numberOf(copy), vertex});
    }
  }
  return pairs;
}

} // namespace

Mesh readApf(const std::string& file) {
  logInfo() << "Using APF native format";
  constexpr std::size_t CellVertices = 4;
  constexpr std::size_t CellFaces = 4;

  Communicator communicator;
  // the mesh has all that is needed, and any geometric model fits to this one
  gmi_register_null();
  apf::Mesh2* source = communicator.load(".null", file.c_str());

  if (apf::alignMdsMatches(source)) {
    logWarning() << "Fixed misaligned matches";
  }
  source->verify();

  // the periodic copies of a vertex are vertices of their own here; by default, PUMI would number
  // them as a single one
  apf::NormalSharing sharing(source);
  apf::GlobalNumbering* vertexNumbers =
      apf::makeGlobal(apf::numberOwnedNodes(source, "vertices", nullptr, &sharing));
  apf::synchronize(vertexNumbers, &sharing);

  auto mesh =
      tetrahedra(apf::countOwned(source, 3, &sharing), apf::countOwned(source, 0, &sharing));

  iterate(source, 3, [&](std::size_t cell, apf::MeshEntity* element) {
    if (source->getType(element) != apf::Mesh::TET) {
      logError() << "Only tetrahedra are supported in APF meshes";
    }
    apf::NewArray<long> numbers;
    apf::getElementNumbers(vertexNumbers, element, numbers);
    for (std::size_t i = 0; i < CellVertices; ++i) {
      mesh.connectivity[cell * CellVertices + i] = static_cast<std::uint64_t>(numbers[i]);
    }
  });

  std::size_t ownedVertices = 0;
  iterate(source, 0, [&](std::size_t /*unused*/, apf::MeshEntity* vertex) {
    if (sharing.isOwned(vertex)) {
      apf::Vector3 point;
      source->getPoint(vertex, 0, point);
      point.toArray(&mesh.geometry[ownedVertices * 3]);
      ++ownedVertices;
    }
  });

  if (source->hasMatching()) {
    logInfo() << "Identifying the vertices of the periodic boundaries";
    mesh.identify = identifyVertices(periodicVertices(source, vertexNumbers, MPI_COMM_WORLD),
                                     mesh.vertexCount(), MPI_COMM_WORLD);
  }

  if (auto* tag = findTag(source, "group")) {
    iterate(source, 3, [&](std::size_t cell, apf::MeshEntity* element) {
      if (source->hasTag(element, tag)) {
        source->getIntTag(element, tag, &mesh.groups[cell]);
      }
    });
  }

  if (auto* tag = findTag(source, "boundary condition")) {
    iterate(source, 3, [&](std::size_t cell, apf::MeshEntity* element) {
      apf::Downward faces;
      source->getDownward(element, 2, faces);
      for (std::size_t i = 0; i < CellFaces; ++i) {
        if (source->hasTag(faces[i], tag)) {
          source->getIntTag(faces[i], tag, &mesh.boundaries[cell * CellFaces + i]);
        }
      }
    });
  }

  source->destroyNative();
  apf::destroyMesh(source);
  return mesh;
}

} // namespace puml
