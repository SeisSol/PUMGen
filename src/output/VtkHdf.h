// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_OUTPUT_VTKHDF_H_
#define PUMGEN_SRC_OUTPUT_VTKHDF_H_

#include <mpi.h>

#include "Hdf5.h"
#include "input/MeshData.h"
#include "mesh/MeshSummary.h"

namespace puml {

/**
 * Makes a mesh file a VTKHDF file as well, which VTK and ParaView read directly: the group /VTKHDF
 * describes the mesh as an unstructured grid of a single partition. It links to the datasets of
 * the mesh, which have to be in the file already, and only adds what they do not hold. Collective.
 */
void addVtkHdfView(hid_t file, const hdf5::DatasetWriter& writer, const MeshData& mesh,
                   const MeshSummary& summary, MPI_Comm comm);

} // namespace puml

#endif // PUMGEN_SRC_OUTPUT_VTKHDF_H_
