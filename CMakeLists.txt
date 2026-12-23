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

if(SIMMETRIX)
  set(EASI ON)
endif()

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

# the logger counts the levels
set(log_levels "error" "warning" "info" "debug")
list(FIND log_levels "${LOG_LEVEL}" log_level)
if(log_level EQUAL -1)
  message(FATAL_ERROR "LOG_LEVEL is ${LOG_LEVEL}, but has to be one of: ${log_levels}")
endif()
add_compile_definitions(LOG_LEVEL=${log_level})

# Everything but the command line driver lives in a library, which the tests link as well.
add_library(pumgen-core STATIC
  src/helper/InsphereCalculator.cpp
  src/helper/MPIConvenience.cpp
  src/input/MeshSource.cpp
  src/mesh/CellType.cpp
  src/mesh/CellVertices.cpp
  src/mesh/ConditionCounts.cpp
  src/mesh/DistributeMesh.cpp
  src/mesh/FaceKey.cpp
  src/mesh/Identification.cpp
  src/mesh/MeshCheck.cpp
  src/mesh/MeshSummary.cpp
  src/mesh/ParallelVertexFilter.cpp
  src/mesh/PhysicalName.cpp
  src/mesh/QuadraticCell.cpp
  src/meshreader/DistributedGMSHReader.cpp
  src/meshreader/GMSH2Parser.cpp
  src/meshreader/GMSH4Parser.cpp
  src/meshreader/GMSHBuilder.cpp
  src/meshreader/GMSHParser.cpp
  src/meshreader/GMSHReader.cpp
  src/meshreader/GambitReader.cpp
  src/meshreader/LostConditions.cpp
  src/meshreader/Msh4Index.cpp
  src/meshreader/MshInput.cpp
  src/meshreader/ParallelGambitReader.cpp
  src/output/BoundaryFormat.cpp
  src/output/Hdf5.cpp
  src/output/PumlFile.cpp
  src/output/VtkHdf.cpp
  src/output/Xdmf.cpp
)
target_include_directories(pumgen-core PUBLIC src submodules)

find_package(MPI REQUIRED)
target_link_libraries(pumgen-core PUBLIC MPI::MPI_CXX)

set(HDF5_PREFER_PARALLEL True)
if(NETCDF)
  find_package(HDF5 REQUIRED COMPONENTS C HL)
else()
  find_package(HDF5 REQUIRED COMPONENTS C)
endif()
target_include_directories(pumgen-core PUBLIC ${HDF5_INCLUDE_DIRS})
target_link_libraries(pumgen-core PUBLIC ${HDF5_LIBRARIES})
string(REPLACE "include" "lib" HDF5_LIBRARY_DIRS "${HDF5_INCLUDE_DIRS}")
set(PUMGEN_RPATH ${HDF5_LIBRARY_DIRS})

add_library(tinyxml2 submodules/tinyxml2/tinyxml2.cpp)

# the velocity-aware sizing
if(EASI)
  find_package(easi 1.0.0 REQUIRED)
  add_library(pumgen_sizing STATIC
    src/sizing/SizeField.cpp
    src/sizing/VelocityAwareMeshSize.cpp
    src/sizing/VelocityAwareSettings.cpp
  )
  target_include_directories(pumgen_sizing PUBLIC src submodules)
  target_link_libraries(pumgen_sizing PUBLIC easi::easi tinyxml2)

  target_sources(pumgen-core PRIVATE src/sizing/VelocityCheck.cpp)
  target_link_libraries(pumgen-core PUBLIC pumgen_sizing)

  add_executable(pumgen-sizefield src/sizefield.cpp)
  target_link_libraries(pumgen-sizefield PRIVATE pumgen_sizing MPI::MPI_CXX)
endif()

# the sources of meshes which need a library of their own
if(NETCDF)
  find_package(NetCDF REQUIRED)
  target_sources(pumgen-core PRIVATE src/input/NetCDFMesh.cpp)
  target_include_directories(pumgen-core PRIVATE ${NetCDF_INCLUDE_DIRS})
  target_link_libraries(pumgen-core PRIVATE ${NetCDF_LIBRARY})
  target_compile_definitions(pumgen-core PRIVATE USE_NETCDF)
  list(APPEND PUMGEN_RPATH "${NetCDF_LIBRARY_DIR}")
endif()

if(SCOREC)
  find_package(APF REQUIRED)
  target_sources(pumgen-core PRIVATE src/input/ApfNative.cpp)
  target_include_directories(pumgen-core PRIVATE ${APF_INCLUDE_DIR})
  target_link_libraries(pumgen-core PRIVATE ${APF_LIBRARIES})
  target_compile_definitions(pumgen-core PRIVATE USE_SCOREC)
endif()

if(SIMMETRIX)
  include(SimModSuite)
endif()

add_executable(pumgen src/pumgen.cpp src/Options.cpp)
target_link_libraries(pumgen PRIVATE pumgen-core)
if(EASI)
  target_compile_definitions(pumgen PRIVATE USE_EASI)
endif()
if(PARASOLID)
  target_compile_definitions(pumgen PRIVATE PARASOLID)
endif()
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

# where the libraries are, also for an installed PUMGen
set_target_properties(pumgen PROPERTIES INSTALL_RPATH "${PUMGEN_RPATH}")
install(TARGETS pumgen RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
if(EASI)
  set_target_properties(pumgen-sizefield PROPERTIES INSTALL_RPATH "${PUMGEN_RPATH}")
  install(TARGETS pumgen-sizefield RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endif()

include(CTest)
if(BUILD_TESTING)
  add_subdirectory(tests)
endif()
