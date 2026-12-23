// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_OUTPUT_CELLOFFSETS_H_
#define PUMGEN_SRC_OUTPUT_CELLOFFSETS_H_

#include <mpi.h>

#include <cstddef>
#include <cstdint>
#include <vector>

namespace puml {

/**
 * Where the values of the local cells begin in a dataset which holds the values of all cells one
 * after the other, countOf(cell) for every cell. The last rank adds the end of the last cell.
 * Collective.
 */
template <typename CountOf>
std::vector<std::uint64_t> cellOffsets(std::size_t cells, CountOf&& countOf, MPI_Comm comm) {
  int rank = 0;
  int size = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);

  std::uint64_t count = 0;
  for (std::size_t cell = 0; cell < cells; ++cell) {
    count += countOf(cell);
  }
  std::uint64_t offset = 0;
  MPI_Scan(&count, &offset, 1, MPI_UINT64_T, MPI_SUM, comm);
  offset -= count;

  std::vector<std::uint64_t> offsets;
  offsets.reserve(cells + 1);
  for (std::size_t cell = 0; cell < cells; ++cell) {
    offsets.push_back(offset);
    offset += countOf(cell);
  }
  if (rank == size - 1) {
    offsets.push_back(offset);
  }
  return offsets;
}

} // namespace puml

#endif // PUMGEN_SRC_OUTPUT_CELLOFFSETS_H_
