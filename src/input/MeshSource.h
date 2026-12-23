// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_INPUT_MESHSOURCE_H_
#define PUMGEN_SRC_INPUT_MESHSOURCE_H_

#include <mpi.h>

#include <memory>
#include <string>
#include <vector>

#include "SimModSuite.h"
#include "mesh/Mesh.h"

/** Where a mesh comes from, in the order of their names */
enum class MeshSource { Gambit, Msh2, Msh4, NetCdf, Apf, SimModSuite };

/** The names of the sources, as on the command line and in the attribute source-format */
inline const std::vector<std::string> MeshSourceNames{"gambit", "msh2", "msh4",
                                                      "netcdf", "apf",  "simmodsuite"};

struct MeshSourceOptions {
  MeshSource source = MeshSource::Gambit;
  std::string file;
  /** Whether rank 0 reads all files of gmsh; otherwise, all ranks read those in binary MSH 4.1 */
  bool serialGmsh = false;
  /** For the source SimModSuite; its model is the file */
  SimModSuiteOptions simModSuite;
};

struct MeshInput {
  /** The part of the mesh this rank holds */
  puml::Mesh mesh;
  /**
   * SimModSuite, if it has created the mesh. It ends with this object, which may fail; hence, it
   * should exist until the mesh is in its file.
   */
  std::shared_ptr<SimModSuite> suite;
};

/**
 * Reads or creates the mesh. Collective.
 */
MeshInput readMesh(const MeshSourceOptions& options, MPI_Comm comm);

#endif // PUMGEN_SRC_INPUT_MESHSOURCE_H_
