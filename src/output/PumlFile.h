// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_OUTPUT_PUMLFILE_H_
#define PUMGEN_SRC_OUTPUT_PUMLFILE_H_

#include <mpi.h>

#include <cstddef>
#include <optional>
#include <string>

#include "BoundaryFormat.h"
#include "Hdf5.h"
#include "input/MeshData.h"
#include "mesh/MeshSummary.h"

namespace puml {

struct PumlFileOptions {
  std::string file;
  hdf5::StorageSettings storage;
  std::optional<BoundaryType> boundaryType;
  /** Whether VTK can read the file as well. It always can if the cells are of several kinds. */
  bool vtkHdf = false;

  /** What the file says about its origin: PUMGen itself, how it was called and what it read */
  std::string generator;
  std::string command;
  std::string sourceFormat;
};

/**
 * What it needs to know about the datasets to describe them in another file: how many bytes their
 * values have, and the number of columns of the boundary conditions (0 if it has no columns).
 */
struct PumlFileLayout {
  std::size_t connectBytes = 0;
  std::size_t groupBytes = 0;
  std::size_t boundaryBytes = 0;
  std::size_t boundaryColumns = 0;
  std::size_t identifyBytes = 0;
};

/**
 * Writes the mesh in the format PUML and SeisSol read. Collective.
 */
PumlFileLayout writePumlFile(const MeshData& mesh, const MeshSummary& summary,
                             const PumlFileOptions& options, MPI_Comm comm);

} // namespace puml

#endif // PUMGEN_SRC_OUTPUT_PUMLFILE_H_
