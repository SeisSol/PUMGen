// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_OPTIONS_H_
#define PUMGEN_SRC_OPTIONS_H_

#include <optional>
#include <string>

#include "input/MeshSource.h"
#include "output/PumlFile.h"
#include "utils/args.h"

/**
 * What the user asks for on the command line.
 */
struct Options {
  MeshSourceOptions input;
  puml::PumlFileOptions output;
  /** A mesh attributes file whose velocity-aware mesh size the cells are compared with */
  std::optional<std::string> velocityCheck;
};

/**
 * Parses the command line. If it does not return Success, PUMGen has nothing to do: the command
 * line is not valid, or the user wanted to see the help. It is printed if printHelp is set.
 */
utils::Args::Result parseOptions(int argc, char* const* argv, bool printHelp, Options& options);

#endif // PUMGEN_SRC_OPTIONS_H_
