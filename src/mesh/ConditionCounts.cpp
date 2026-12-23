// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#include "ConditionCounts.h"

#include <cstddef>
#include <sstream>
#include <utility>
#include <vector>

#include "helper/Exchange.h"

namespace puml {

ConditionCounts sumOverRanks(const ConditionCounts& counts, MPI_Comm comm) {
  struct Entry {
    int condition;
    std::uint64_t count;
  };
  std::vector<Entry> own;
  for (const auto& [condition, count] : counts) {
    own.push_back({condition, count});
  }
  int size = 1;
  MPI_Comm_size(comm, &size);
  ConditionCounts sums;
  for (const auto& entries : exchangeByRank(std::vector<std::vector<Entry>>(size, own), comm)) {
    for (const auto& [condition, count] : entries) {
      sums[condition] += count;
    }
  }
  return sums;
}

std::string describe(const ConditionCounts& counts) {
  // a mesh may have many tags of faults
  constexpr std::size_t MaxListed = 12;
  std::ostringstream text;
  std::size_t listed = 0;
  for (const auto& [condition, count] : counts) {
    if (listed == MaxListed) {
      text << " and " << counts.size() - listed << " more";
      break;
    }
    text << (listed > 0 ? ", " : "") << condition << " (" << count << ")";
    ++listed;
  }
  return listed > 0 ? text.str() : "none";
}

} // namespace puml
