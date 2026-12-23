// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_MESH_CONDITIONCOUNTS_H_
#define PUMGEN_SRC_MESH_CONDITIONCOUNTS_H_

#include <mpi.h>

#include <cstdint>
#include <map>
#include <string>

namespace puml {

/** How many faces have a boundary condition */
using ConditionCounts = std::map<int, std::uint64_t>;

/** The counts of all ranks together, which are the same on all of them. Collective. */
ConditionCounts sumOverRanks(const ConditionCounts& counts, MPI_Comm comm);

/** For messages: "1 (200), 5 (442)". It leaves out the last ones if there are very many. */
std::string describe(const ConditionCounts& counts);

} // namespace puml

#endif // PUMGEN_SRC_MESH_CONDITIONCOUNTS_H_
