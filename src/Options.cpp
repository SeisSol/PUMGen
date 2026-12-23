// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#include "Options.h"

#include <array>
#include <cstddef>
#include <vector>

#ifndef PUMGEN_VERSION
#define PUMGEN_VERSION "unknown"
#endif

namespace {

using Filter = puml::hdf5::StorageSettings::Filter;

const std::vector<std::string> FilterNames{"none",     "scaleoffset", "deflate1", "deflate2",
                                           "deflate3", "deflate4",    "deflate5", "deflate6",
                                           "deflate7", "deflate8",    "deflate9"};
const std::vector<std::string> BoundaryTypeNames{"int32", "int64", "i32", "i64", "i32x4"};
constexpr std::array<puml::BoundaryType, 5> BoundaryTypes{
    puml::BoundaryType::Packed32, puml::BoundaryType::Packed64, puml::BoundaryType::Packed32,
    puml::BoundaryType::Packed64, puml::BoundaryType::PerFace};

void declareOptions(utils::Args& args) {
  args.addEnumOption("source", MeshSourceNames, 's', "Mesh source (default: gambit)", false);

  args.addOption("compactify-datatypes", 0,
                 "Compress index and group data types to minimum byte size (no HDF5 filters)",
                 utils::Args::No, false);
  args.addEnumOption("filter-enable", FilterNames, 0,
                     "Apply HDF5 filters (i.e. compression). Disabled by default.", false);
  args.addOption("filter-chunksize", 0, "Chunksize for filters (default=4096).",
                 utils::Args::Required, false);
  args.addOption("vtkhdf", 0,
                 "Make the mesh file a VTKHDF file as well, which the VTKHDF reader of ParaView "
                 "opens, also for cells of one kind; the file then needs HDF5 1.10 to be read",
                 utils::Args::No, false);
  args.addOption("chunksize", 0, "Chunksize for writing (default=1 GiB).", utils::Args::Required,
                 false);
  args.addEnumOption("boundarytype", BoundaryTypeNames, 0,
                     "Type for writing out boundary data (default: i32 for cells of at most four "
                     "faces, one integer per face otherwise; i32x4 is one 32-bit integer per face)",
                     false);

  args.addOption("license", 'l', "License file (only used by SimModSuite)", utils::Args::Required,
                 false);
  args.addOption("license-features", 0,
                 "Features to check out from an RLM license, separated by commas (only used by "
                 "SimModSuite, default: all that are needed)",
                 utils::Args::Required, false);
#ifdef PARASOLID
  args.addOption("cad", 'c', "CAD file (only used by SimModSuite)", utils::Args::Required, false);
#endif
  args.addOption("mesh", 0, "Mesh attributes name (only used by SimModSuite, default: \"mesh\")",
                 utils::Args::Required, false);
  args.addOption("analysis", 0,
                 "Analysis attributes name (only used by SimModSuite, default: "
                 "\"analysis\")",
                 utils::Args::Required, false);
  args.addOption("xml", 0,
                 "Use mesh and attributes parameters from a xml file (only "
                 "used by SimModSuite)",
                 utils::Args::Required, false);
  args.addOption("analyseAR", 0, "produce an histogram of AR", utils::Args::No, false);
  args.addEnumOption("enforce-size", {"0", "1", "2"}, 0,
                     "Enforce mesh size (only used by SimModSuite, default: 0)", false);
  args.addOption("sim_log", 0, "Create SimModSuite log", utils::Args::Required, false);
  args.addAdditionalOption("input", "Input file (mesh or model)");
  args.addAdditionalOption("output", "Output parallel unstructured mesh file", false);
  args.addEnumOption("gmsh-reader", {"auto", "serial"}, 0,
                     "Reader for msh4 meshes (default: auto, which reads binary MSH 4.1 files "
                     "with all ranks; serial: rank 0 reads the file)",
                     false);
  args.addEnumOption("mesh-check", {"error", "warning", "none"}, 0,
                     "Look for defects of the mesh which SeisSol cannot handle (default: error, "
                     "which writes no file if there are any; warning: write it all the same; none: "
                     "do not look for them)",
                     false);
  args.addOption("velocity-check", 0,
                 "Compare the cell sizes with the velocity-aware mesh size of the "
                 "VelocityAwareMeshing element of a mesh attributes file (XML)",
                 utils::Args::Required, false);
}

SimModSuiteOptions simModSuiteOptions(utils::Args& args) {
  SimModSuiteOptions options;
  options.cad = args.getArgument<std::string>("cad", "");
  options.licenseFile = args.getArgument<std::string>("license", "");
  options.licenseFeatures = args.getArgument<std::string>("license-features", "");
  options.meshCase = args.getArgument<std::string>("mesh", options.meshCase);
  options.analysisCase = args.getArgument<std::string>("analysis", options.analysisCase);
  options.attributesFile = args.getArgument<std::string>("xml", "");
  options.enforceSize = args.getArgument<int>("enforce-size", options.enforceSize);
  options.analyseAspectRatio = args.isSet("analyseAR");
  options.logFile = args.getArgument<std::string>("sim_log", "");
  return options;
}

puml::hdf5::StorageSettings storageSettings(utils::Args& args) {
  puml::hdf5::StorageSettings settings;
  settings.chunkSize = args.getArgument<std::size_t>("chunksize", settings.chunkSize);
  settings.compactIntegers = args.isSet("compactify-datatypes");
  settings.filterChunkSize =
      args.getArgument<std::size_t>("filter-chunksize", settings.filterChunkSize);
  // an index in the names of the filters
  const int filter = args.getArgument<int>("filter-enable", 0);
  if (filter == 1) {
    settings.filter = Filter::ScaleOffset;
  } else if (filter > 1) {
    settings.filter = Filter::Deflate;
    settings.deflateStrength = filter - 1;
  }
  return settings;
}

/** The name of the mesh file, unless the user gives one: that of the input with another ending */
std::string defaultOutput(const std::string& input) {
  // a dot may also belong to a directory
  const auto last = input.find_last_of("./");
  const bool hasEnding = last != std::string::npos && input[last] == '.';
  return (hasEnding ? input.substr(0, last) : input) + ".puml.h5";
}

} // namespace

utils::Args::Result parseOptions(int argc, char* const* argv, bool printHelp, Options& options) {
  utils::Args args("A mesh converter to the PUML format, as used in SeisSol.");
  declareOptions(args);
  const auto result = args.parse(argc, argv, printHelp);
  if (result != utils::Args::Success) {
    return result;
  }

  options.input.file = args.getAdditionalArgument<std::string>("input");
  options.input.source = static_cast<MeshSource>(args.getArgument<int>("source", 0));
  options.input.serialGmsh = args.getArgument<int>("gmsh-reader", 0) != 0;
  options.input.simModSuite = simModSuiteOptions(args);

  options.output.file =
      args.getAdditionalArgument<std::string>("output", defaultOutput(options.input.file));
  options.output.storage = storageSettings(args);
  if (args.isSet("boundarytype")) {
    options.output.boundaryType = BoundaryTypes[args.getArgument<int>("boundarytype")];
  }
  options.output.vtkHdf = args.isSet("vtkhdf");
  options.output.generator = std::string("PUMGen ") + PUMGEN_VERSION;
  for (int i = 0; i < argc; ++i) {
    options.output.command += (i > 0 ? " " : "") + std::string(argv[i]);
  }
  options.output.sourceFormat = MeshSourceNames[static_cast<std::size_t>(options.input.source)];

  // the names of the option are in the order of the values
  options.meshCheck = static_cast<MeshCheck>(args.getArgument<int>("mesh-check", 0));
  if (args.isSet("velocity-check")) {
    options.velocityCheck = args.getArgument<std::string>("velocity-check");
  }
  return result;
}
