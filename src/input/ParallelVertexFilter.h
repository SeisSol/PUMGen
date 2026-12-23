// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#ifndef PUMGEN_SRC_INPUT_PARALLELVERTEXFILTER_H_
#define PUMGEN_SRC_INPUT_PARALLELVERTEXFILTER_H_

#include <mpi.h>

#include <cstdint>
#include <vector>

struct FilteredVertices {
  /**
   * The coordinates of the vertices this rank is responsible for, each of which exists only once.
   * They are numbered throughout all ranks, those of the rank 0 first.
   */
  std::vector<double> coordinates;
  /** The number of every vertex given */
  std::vector<std::uint64_t> ids;
};

/**
 * Merges the vertices of all ranks which have the same coordinates. Collective.
 *
 * @param vertices Three coordinates per vertex
 */
FilteredVertices filterVertices(const std::vector<double>& vertices, MPI_Comm comm);

#endif // PUMGEN_SRC_INPUT_PARALLELVERTEXFILTER_H_
