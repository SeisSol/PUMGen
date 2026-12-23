# SPDX-FileCopyrightText: 2020 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause

cmake_minimum_required(VERSION 3.13)

cmake_policy(SET CMP0074 NEW)

project(pumgen LANGUAGES C CXX)

option(SIMMETRIX "Use simmetrix libraries" OFF)
option(EASI "Build the velocity-aware sizing with easi (always on with SIMMETRIX)" OFF)
set(SIMMETRIX_ROOT "" CACHE STRING "Root directory of simmetrix dev files")
set(SIM_MPI "" CACHE STRING "MPI version used by simmetrix")
set(SIM_RLM "AUTO" CACHE STRING
    "Compile for licenses of the license manager RLM, with the library SimLicense (AUTO: if found)")
set_property(CACHE SIM_RLM PROPERTY STRINGS "AUTO" "ON" "OFF")
option(NETCDF "Use netcdf" OFF)
option(PARASOLID "enable support for parasolid files" OFF)
option(SCOREC "Use PUMI/APF" OFF)
set(LOG_LEVEL "info" CACHE STRING "Log level for the code")
set_property(CACHE LOG_LEVEL PROPERTY STRINGS "debug" "info" "warning" "error")
set(SANITIZERS "address" CACHE STRING
    "Sanitizers of Debug builds, as passed to -fsanitize= (empty for none)")

include(GNUInstallDirs)

set(CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake" ${CMAKE_MODULE_PATH})

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
        "Debug" "Release" "RelWithDebInfo") # MinSizeRel is useless for us
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
  message(STATUS "Set build type to Release as none was supplied.")
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O2 -DNDEBUG")
if(SANITIZERS)
  add_compile_options("$<$<CONFIG:Debug>:-fno-omit-frame-pointer;-fsanitize=${SANITIZERS}>")
  add_link_options("$<$<CONFIG:Debug>:-fsanitize=${SANITIZERS}>")
endif()

# Everything but the command line driver lives in a library, which the tests link as well.
add_library(pumgen-core STATIC
  ${CMAKE_CURRENT_SOURCE_DIR}/src/meshreader/GambitReader.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/meshreader/ParallelGambitReader.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/mesh/CellType.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/mesh/DistributeMesh.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/mesh/FaceKey.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/mesh/MeshSummary.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/mesh/PhysicalName.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/mesh/QuadraticCell.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/meshreader/GMSHBuilder.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/meshreader/GMSHParser.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/meshreader/GMSHReader.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/meshreader/GMSH2Parser.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/meshreader/GMSH4Parser.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/meshreader/MshInput.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/meshreader/Msh4Index.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/meshreader/DistributedGMSHReader.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/input/MeshSource.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/input/ParallelVertexFilter.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/helper/InsphereCalculator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/helper/MPIConvenience.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/output/BoundaryFormat.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/output/Hdf5.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/output/PumlFile.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/output/VtkHdf.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/output/Xdmf.cpp
  )

target_include_directories(pumgen-core PUBLIC
  "${CMAKE_CURRENT_SOURCE_DIR}/src"
  "${CMAKE_CURRENT_SOURCE_DIR}/submodules/"
)

if (PARASOLID)
  target_compile_definitions(pumgen-core PUBLIC PARASOLID)
endif()

set(HDF5_PREFER_PARALLEL True)

if (NETCDF)
  find_package(NetCDF REQUIRED)
  target_sources(pumgen-core PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src/input/NetCDFMesh.cpp
  )
  target_include_directories(pumgen-core PUBLIC ${NetCDF_INCLUDE_DIRS})
  target_link_libraries(pumgen-core PUBLIC ${NetCDF_LIBRARY})
  target_compile_definitions(pumgen-core PUBLIC USE_NETCDF)
  set(INSTALL_RPATH "${NetCDF_LIBRARY_DIR}")

  find_package(HDF5 REQUIRED COMPONENTS C HL)
else()
  find_package(HDF5 REQUIRED COMPONENTS C)
endif()

target_include_directories(pumgen-core PUBLIC ${HDF5_INCLUDE_DIRS})
target_link_libraries(pumgen-core PUBLIC ${HDF5_LIBRARIES})
target_compile_definitions(pumgen-core PUBLIC USE_HDF)
string(REPLACE "include" "lib" HDF5_LIBRARY_DIRS "${HDF5_INCLUDE_DIRS}")
set(INSTALL_RPATH "${HDF5_LIBRARY_DIRS}:${INSTALL_RPATH}")

find_package(OpenMP REQUIRED)
target_link_libraries(pumgen-core PUBLIC OpenMP::OpenMP_CXX)

find_package(MPI REQUIRED)
target_link_libraries(pumgen-core PUBLIC MPI::MPI_CXX)

target_compile_definitions(pumgen-core PUBLIC PARALLEL)

if (SCOREC)
  find_package(APF REQUIRED)
  target_sources(pumgen-core PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src/input/ApfNative.cpp)
  target_include_directories(pumgen-core PRIVATE ${APF_INCLUDE_DIR})
  target_link_libraries(pumgen-core PUBLIC ${APF_LIBRARIES})
  target_compile_definitions(pumgen-core PUBLIC USE_SCOREC)
endif()

add_library(tinyxml2 submodules/tinyxml2/tinyxml2.cpp)
target_link_libraries(pumgen-core PUBLIC tinyxml2)

if (SIMMETRIX)
  find_package(SIMMETRIX REQUIRED)

  target_sources(pumgen-core PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src/input/AnalysisAttributes.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/input/BoundaryName.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/input/EasiMeshSize.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/input/MeshAttributes.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/input/SimModSuite.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/input/XmlValues.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/input/simmodsuite/Cases.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/input/simmodsuite/MeshExtraction.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/input/simmodsuite/Session.cpp
  )
  target_link_libraries(pumgen-core PUBLIC SIMMETRIX::SIMMETRIX)
  target_compile_definitions(pumgen-core PUBLIC USE_SIMMOD)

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
        "only issues licenses for RLM, which need it (see README.md).")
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
endif()

function(cast_log_level_to_int log_level_str log_level_int)
  if (${log_level_str} STREQUAL "debug")
    set(${log_level_int} 3 PARENT_SCOPE)
  elseif (${log_level_str} STREQUAL "info")
    set(${log_level_int} 2 PARENT_SCOPE)
  elseif (${log_level_str} STREQUAL "warning")
    set(${log_level_int} 1 PARENT_SCOPE)
  elseif (${log_level_str} STREQUAL "error")
    set(${log_level_int} 0 PARENT_SCOPE)
  endif()
endfunction()

cast_log_level_to_int(LOG_LEVEL LOG_LEVEL)
target_compile_definitions(pumgen-core PUBLIC LOG_LEVEL=${LOG_LEVEL})

if (SIMMETRIX)
  set(EASI ON)
endif()
if (EASI)
  find_package(easi 1.0.0 REQUIRED)
  add_library(pumgen_sizing STATIC
    ${CMAKE_CURRENT_SOURCE_DIR}/src/sizing/VelocityAwareSettings.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/sizing/VelocityAwareMeshSize.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/sizing/SizeField.cpp
  )
  target_include_directories(pumgen_sizing PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/submodules
  )
  target_compile_definitions(pumgen_sizing PRIVATE LOG_LEVEL=${LOG_LEVEL})
  target_link_libraries(pumgen_sizing PUBLIC easi::easi tinyxml2)
  target_link_libraries(pumgen-core PUBLIC pumgen_sizing)
  target_sources(pumgen-core PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src/sizing/VelocityCheck.cpp)
  target_compile_definitions(pumgen-core PUBLIC USE_EASI)

  add_executable(pumgen-sizefield ${CMAKE_CURRENT_SOURCE_DIR}/src/sizefield.cpp)
  target_compile_definitions(pumgen-sizefield PRIVATE LOG_LEVEL=${LOG_LEVEL})
  target_link_libraries(pumgen-sizefield PRIVATE pumgen_sizing MPI::MPI_CXX)
  set_target_properties(pumgen-sizefield PROPERTIES INSTALL_RPATH "${INSTALL_RPATH}")
  install(TARGETS pumgen-sizefield RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endif()
if(SIMMETRIX AND SIM_PS_KRNL_LIB_DIR)
  set(INSTALL_RPATH "${SIM_PS_KRNL_LIB_DIR}:${INSTALL_RPATH}")
endif()
add_executable(pumgen
  ${CMAKE_CURRENT_SOURCE_DIR}/src/pumgen.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/Options.cpp
)
target_link_libraries(pumgen PRIVATE pumgen-core)
# the version the mesh files name as their generator
set(PUMGEN_VERSION "unknown")
find_package(Git QUIET)
if(GIT_FOUND)
  execute_process(COMMAND ${GIT_EXECUTABLE} describe --always --dirty
                  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                  OUTPUT_VARIABLE PUMGEN_GIT_VERSION OUTPUT_STRIP_TRAILING_WHITESPACE
                  RESULT_VARIABLE PUMGEN_GIT_RESULT ERROR_QUIET)
  if(PUMGEN_GIT_RESULT EQUAL 0)
    set(PUMGEN_VERSION ${PUMGEN_GIT_VERSION})
  endif()
endif()
target_compile_definitions(pumgen PRIVATE PUMGEN_VERSION="${PUMGEN_VERSION}")
set_target_properties(pumgen PROPERTIES INSTALL_RPATH "${INSTALL_RPATH}")
install(TARGETS pumgen RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

include(CTest)
if (BUILD_TESTING)
  add_subdirectory(tests)
endif()
