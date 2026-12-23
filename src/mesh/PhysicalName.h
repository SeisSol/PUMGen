// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_MESH_PHYSICALNAME_H_
#define PUMGEN_SRC_MESH_PHYSICALNAME_H_

#include <mpi.h>

#include <string>
#include <vector>

namespace puml {

/**
 * The name of a physical group of gmsh: of cells (dimension 3), whose tag is their group, or of
 * faces (dimension 2), whose tag gives their boundary condition.
 */
struct PhysicalName {
  int dimension = 0;
  long tag = 0;
  std::string name;
};

inline bool operator==(const PhysicalName& a, const PhysicalName& b) {
  return a.dimension == b.dimension && a.tag == b.tag && a.name == b.name;
}

/**
 * Boundary conditions in SeisSol used to start at 100, e.g. 101 = free surface. In the hdf5 format
 * one starts counting from 0, e.g. 1 = free surface. In order to be compatible with legacy gmsh
 * scripts, 100 is subtracted from a boundary condition larger than or equal to 100.
 */
constexpr long boundaryConditionOf(long tag) {
  constexpr long Offset = 100;
  return tag >= Offset ? tag - Offset : tag;
}

/**
 * Sends the names which the rank root holds to all ranks. Collective.
 */
void broadcastPhysicalNames(std::vector<PhysicalName>& names, int root, MPI_Comm comm);

} // namespace puml

#endif // PUMGEN_SRC_MESH_PHYSICALNAME_H_
