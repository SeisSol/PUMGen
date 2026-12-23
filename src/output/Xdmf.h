// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_OUTPUT_XDMF_H_
#define PUMGEN_SRC_OUTPUT_XDMF_H_

#include <string>

#include "PumlFile.h"
#include "mesh/MeshSummary.h"

namespace puml {

/**
 * Writes the XDMF file which describes a mesh file of cells of one kind, beside it, so that
 * ParaView can open the mesh. Only one rank may call it.
 */
void writeXdmf(const std::string& meshFile, const MeshSummary& summary,
               const PumlFileLayout& layout);

} // namespace puml

#endif // PUMGEN_SRC_OUTPUT_XDMF_H_
