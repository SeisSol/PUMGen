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
 * Whether to look for defects of the mesh, and what to do if there are some which SeisSol cannot
 * handle: end with an error or write the mesh all the same.
 */
enum class MeshCheck { Error, Warning, Off };

/**
 * What the user asks for on the command line.
 */
struct Options {
  MeshSourceOptions input;
  puml::PumlFileOptions output;
  MeshCheck meshCheck = MeshCheck::Error;
  /** A mesh attributes file whose velocity-aware mesh size the cells are compared with */
  std::optional<std::string> velocityCheck;
};

/**
 * Parses the command line. If it does not return Success, PUMGen has nothing to do: the command
 * line is not valid, or the user wanted to see the help. It is printed if printHelp is set.
 */
utils::Args::Result parseOptions(int argc, char* const* argv, bool printHelp, Options& options);

#endif // PUMGEN_SRC_OPTIONS_H_
