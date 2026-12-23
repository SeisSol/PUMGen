// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause

#ifndef PUMGEN_TESTS_SIMMODSUITE_SUPPORT_H_
#define PUMGEN_TESTS_SIMMODSUITE_SUPPORT_H_

#include <iostream>
#include <sstream>
#include <string>

#include "SimStandIn.h"

namespace simstandin {

/** What has to be started before it is used, and stopped afterwards */
enum class Part { Models, PartitionedMeshes, License, Meshing, DiscreteModels, Parasolid };

void start(Part part);
void stop(Part part);

/** Ends the program unless the part has been started */
void need(Part part, const char* function);

/** Ends the program unless the functions are used as they should */
void require(bool condition, const std::string& rule);

/** Throws, as SimModSuite does if something goes wrong */
[[noreturn]] void fail(int code, const std::string& text);

/** Counts something the caller has to delete, which is not a Handle */
void count(const char* kind, int change);

/** Whether to print the calls of functions, which the variable SIM_STANDIN_TRACE enables */
bool isTracing();

template <typename... Arguments> void trace(const char* function, const Arguments&... arguments) {
  if (isTracing()) {
    std::ostringstream line;
    line << "[sim] " << function;
    ((line << ' ' << arguments), ...);
    std::cout << line.str() << '\n';
  }
}

/** For the trace, e.g. "face 3" */
std::string nameOf(const ModelItem* item);

} // namespace simstandin

#endif // PUMGEN_TESTS_SIMMODSUITE_SUPPORT_H_
