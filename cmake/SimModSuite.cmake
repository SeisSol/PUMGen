# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause

# Adds the reader for the models of SimModeler to pumgen-core

find_package(SIMMETRIX REQUIRED)

target_sources(pumgen-core PRIVATE
  src/input/AnalysisAttributes.cpp
  src/input/BoundaryName.cpp
  src/input/EasiMeshSize.cpp
  src/input/MeshAttributes.cpp
  src/input/SimModSuite.cpp
  src/input/XmlValues.cpp
  src/input/simmodsuite/Cases.cpp
  src/input/simmodsuite/MeshExtraction.cpp
  src/input/simmodsuite/Session.cpp
)
target_link_libraries(pumgen-core PUBLIC tinyxml2 PRIVATE SIMMETRIX::SIMMETRIX)
target_compile_definitions(pumgen-core PRIVATE USE_SIMMOD)
if(PARASOLID)
  target_compile_definitions(pumgen-core PRIVATE PARASOLID)
endif()
if(SIM_PS_KRNL_LIB_DIR)
  list(INSERT PUMGEN_RPATH 0 "${SIM_PS_KRNL_LIB_DIR}")
endif()

# what differs between the versions, see src/input/simmodsuite/Api.h
target_compile_definitions(pumgen-core PRIVATE SIMMOD_VERSION="${SIMMETRIX_VERSION}")
foreach(version 11 15 18 2024)
  if(SIM_MAJOR_VER LESS version)
    target_compile_definitions(pumgen-core PRIVATE BEFORE_SIM_${version})
  endif()
endforeach()

# Old license files and those for RLM are read by different functions, of which the ones for RLM
# are in a library of their own. The license itself is only needed to run PUMGen.
if(SIM_RLM STREQUAL "AUTO")
  set(SIMMOD_RLM_LICENSE ${SIMMETRIX_LICENSE_FOUND})
else()
  set(SIMMOD_RLM_LICENSE ${SIM_RLM})
endif()
if(SIMMOD_RLM_LICENSE AND NOT SIMMETRIX_LICENSE_FOUND)
  message(FATAL_ERROR "SIM_RLM=${SIM_RLM} needs SimLicense.h and libSimLicense, which Simmetrix "
    "provides as a download of its own (simlicense). Unpack it into the directory of SimModSuite.")
endif()
if(SIMMOD_RLM_LICENSE)
  message(STATUS "Licenses for SimModSuite: RLM")
  target_compile_definitions(pumgen-core PRIVATE SIMMOD_RLM_LICENSE)
else()
  message(STATUS "Licenses for SimModSuite: license files without RLM")
  if(SIM_RLM STREQUAL "AUTO")
    message(WARNING "SimModSuite has been installed without SimLicense. From 2027 on, Simmetrix "
      "only issues licenses for RLM, which need it (see docs/building.md).")
  endif()
endif()

include(CheckCXXSourceCompiles)
set(CMAKE_REQUIRED_LIBRARIES SIMMETRIX::SIMMETRIX MPI::MPI_CXX)
check_cxx_source_compiles("
  #include <mpi.h>
  #include <MeshSim.h>
  int main(int argc, char**) {
    if (argc > 1) {
      MS_setMeshOrder(MS_newMeshCase(nullptr), 2);
    }
    return 0;
  }" SIM_HAS_MESH_ORDER)
unset(CMAKE_REQUIRED_LIBRARIES)
if(SIM_HAS_MESH_ORDER)
  target_compile_definitions(pumgen-core PRIVATE SIMMOD_MESH_ORDER)
endif()
