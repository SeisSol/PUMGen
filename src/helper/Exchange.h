// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_HELPER_EXCHANGE_H_
#define PUMGEN_SRC_HELPER_EXCHANGE_H_

#include <mpi.h>

#include <cstddef>
#include <type_traits>
#include <vector>

#include "MPIConvenience.h"
#include "third_party/MPITraits.h"

namespace puml {

/**
 * Values for all ranks, or from all of them: first those of rank 0, then those of rank 1 and so on.
 */
template <typename T> struct ValuesByRank {
  std::vector<T> values;
  /** The number of values of every rank */
  std::vector<std::size_t> counts;
};

/**
 * Sends the values for every rank to it; returns what each rank has sent to this one. Collective.
 */
template <typename T>
ValuesByRank<T> exchangeByRank(const ValuesByRank<T>& outgoing, MPI_Comm comm) {
  static_assert(std::is_trivially_copyable_v<T>);
  const auto size = outgoing.counts.size();
  ValuesByRank<T> incoming;
  incoming.counts.resize(size);
  MPI_Alltoall(outgoing.counts.data(), 1, tndm::mpi_type_t<std::size_t>(), incoming.counts.data(),
               1, tndm::mpi_type_t<std::size_t>(), comm);
  std::vector<std::size_t> sendDisp(size + 1, 0);
  std::vector<std::size_t> recvDisp(size + 1, 0);
  for (std::size_t r = 0; r < size; ++r) {
    sendDisp[r + 1] = sendDisp[r] + outgoing.counts[r];
    recvDisp[r + 1] = recvDisp[r] + incoming.counts[r];
  }
  incoming.values.resize(recvDisp[size]);

  MPI_Datatype type;
  MPI_Type_contiguous(sizeof(T), MPI_BYTE, &type);
  MPI_Type_commit(&type);
  sparseAlltoallv(outgoing.values.data(), outgoing.counts.data(), sendDisp.data(), type,
                  incoming.values.data(), incoming.counts.data(), recvDisp.data(), type, comm);
  MPI_Type_free(&type);
  return incoming;
}

/**
 * The same with a vector for every rank: sends outgoing[r] to rank r. Collective.
 */
template <typename T>
std::vector<std::vector<T>> exchangeByRank(const std::vector<std::vector<T>>& outgoing,
                                           MPI_Comm comm) {
  ValuesByRank<T> flat;
  for (const auto& values : outgoing) {
    flat.values.insert(flat.values.end(), values.begin(), values.end());
    flat.counts.push_back(values.size());
  }
  const auto received = exchangeByRank(flat, comm);

  std::vector<std::vector<T>> incoming;
  incoming.reserve(received.counts.size());
  auto begin = received.values.begin();
  for (const auto count : received.counts) {
    const auto end = begin + static_cast<std::ptrdiff_t>(count);
    incoming.emplace_back(begin, end);
    begin = end;
  }
  return incoming;
}

} // namespace puml

#endif // PUMGEN_SRC_HELPER_EXCHANGE_H_
