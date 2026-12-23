// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_HELPER_EXCHANGE_H_
#define PUMGEN_SRC_HELPER_EXCHANGE_H_

#include <mpi.h>

#include <algorithm>
#include <cstddef>
#include <type_traits>
#include <vector>

#include "MPIConvenience.h"
#include "third_party/MPITraits.h"

namespace puml {

/**
 * Sends outgoing[r] to rank r; returns what each rank has sent to this one. Collective.
 */
template <typename T>
std::vector<std::vector<T>> exchangeByRank(const std::vector<std::vector<T>>& outgoing,
                                           MPI_Comm comm) {
  static_assert(std::is_trivially_copyable_v<T>);
  int size = 1;
  MPI_Comm_size(comm, &size);
  std::vector<std::size_t> sendCounts(size);
  std::vector<std::size_t> recvCounts(size);
  for (int r = 0; r < size; ++r) {
    sendCounts[r] = outgoing[r].size();
  }
  MPI_Alltoall(sendCounts.data(), 1, tndm::mpi_type_t<std::size_t>(), recvCounts.data(), 1,
               tndm::mpi_type_t<std::size_t>(), comm);
  std::vector<std::size_t> sendDisp(size + 1, 0);
  std::vector<std::size_t> recvDisp(size + 1, 0);
  for (int r = 0; r < size; ++r) {
    sendDisp[r + 1] = sendDisp[r] + sendCounts[r];
    recvDisp[r + 1] = recvDisp[r] + recvCounts[r];
  }
  std::vector<T> sendBuffer(sendDisp[size]);
  for (int r = 0; r < size; ++r) {
    std::copy(outgoing[r].begin(), outgoing[r].end(), sendBuffer.begin() + sendDisp[r]);
  }
  std::vector<T> recvBuffer(recvDisp[size]);

  MPI_Datatype type;
  MPI_Type_contiguous(sizeof(T), MPI_BYTE, &type);
  MPI_Type_commit(&type);
  sparseAlltoallv(sendBuffer.data(), sendCounts.data(), sendDisp.data(), type, recvBuffer.data(),
                  recvCounts.data(), recvDisp.data(), type, comm);
  MPI_Type_free(&type);

  std::vector<std::vector<T>> incoming(size);
  for (int r = 0; r < size; ++r) {
    incoming[r].assign(recvBuffer.begin() + recvDisp[r], recvBuffer.begin() + recvDisp[r + 1]);
  }
  return incoming;
}

} // namespace puml

#endif // PUMGEN_SRC_HELPER_EXCHANGE_H_
