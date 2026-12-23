# SPDX-FileCopyrightText: 2021 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause

# Finds SimModSuite as the archives of Simmetrix unpack, all of them into the same directory:
#
#   <root>/include
#   <root>/lib/<platform>          e.g. x64_rhel8_gcc83
#   <root>/lib/<platform>/psKrnl   Parasolid
#
# Input:
#   SIMMETRIX_ROOT  the directory <root>
#   SIM_MPI         the MPI library of the partition wrapper, e.g. openmpi4 for
#                   libSimPartitionWrapper-openmpi4.a
#   SIM_ARCHOS      the platform; without it, the oldest one is used, which works on most systems
#   SIM_VERSION     the version (e.g. 2024.0-240616), if SimModSuite does not tell it itself
#   PARASOLID       whether the parts for Parasolid are needed
#
# Output:
#   SIMMETRIX::SIMMETRIX      the target to link
#   SIMMETRIX_VERSION         the version, SIM_MAJOR_VER only its first number
#   SIMMETRIX_LICENSE_FOUND   whether there is the library for licenses of the license manager RLM
#   SIM_PS_KRNL_LIB_DIR       where the shared library of Parasolid is, if there is one
#   SIMMETRIX_FOUND, SIMMETRIX_INCLUDE_DIR, SIMMETRIX_LIBRARIES

include(FindPackageHandleStandardArgs)

set(SIM_ARCHOS "" CACHE STRING "Platform of SimModSuite, the name of a directory in its lib")
set(SIM_VERSION "" CACHE STRING "Version of SimModSuite, if it cannot be found out")

find_path(SIMMETRIX_INCLUDE_DIR MeshSim.h)

# all libraries have to be from the same platform, hence from the directory of the first one
set(SIM_LIB_HINTS)
get_filename_component(SIM_INCLUDE_PARENT "${SIMMETRIX_INCLUDE_DIR}" DIRECTORY)
foreach(root IN ITEMS "${SIMMETRIX_ROOT}" "${SIM_INCLUDE_PARENT}")
  if(NOT root STREQUAL "")
    if(SIM_ARCHOS)
      list(APPEND SIM_LIB_HINTS "${root}/lib/${SIM_ARCHOS}")
    else()
      file(GLOB SIM_PLATFORMS "${root}/lib/x64_*")
      list(APPEND SIM_LIB_HINTS "${root}/lib/x64_rhel7_gcc48" "${root}/lib/x64_rhel8_gcc83"
        "${root}/lib/x64_rhel9_gcc11" ${SIM_PLATFORMS})
    endif()
  endif()
endforeach()
find_library(SIM_MODEL_LIB SimModel HINTS ${SIM_LIB_HINTS})
get_filename_component(SIM_LIB_DIR "${SIM_MODEL_LIB}" DIRECTORY)

macro(find_sim_library variable)
  find_library(${variable} NAMES ${ARGN} PATHS "${SIM_LIB_DIR}" NO_DEFAULT_PATH)
endmacro()

find_sim_library(SIM_DISCRETE_LIB SimDiscrete)
find_sim_library(SIM_MESHING_LIB SimMeshing)
find_sim_library(SIM_MESH_TOOLS_LIB SimMeshTools)
find_sim_library(SIM_PARTITIONED_MESH_MPI_LIB SimPartitionedMesh-mpi)
set(SIM_REQUIRED_LIBS SIM_DISCRETE_LIB SIM_MESHING_LIB SIM_MESH_TOOLS_LIB
  SIM_PARTITIONED_MESH_MPI_LIB SIM_PARTITIONED_WRAPPER_LIB SIM_MODEL_LIB)

# the wrapper is often built by hand, hence it may be elsewhere
find_library(SIM_PARTITIONED_WRAPPER_LIB SimPartitionWrapper-${SIM_MPI} HINTS "${SIM_LIB_DIR}")
if(SIM_MODEL_LIB AND NOT SIM_PARTITIONED_WRAPPER_LIB)
  file(GLOB SIM_WRAPPERS RELATIVE "${SIM_LIB_DIR}" "${SIM_LIB_DIR}/libSimPartitionWrapper-*")
  string(REGEX REPLACE "libSimPartitionWrapper-([^;]*)[.][a-z]+" "\\1" SIM_WRAPPERS
    "${SIM_WRAPPERS}")
  string(REPLACE ";" ", " SIM_WRAPPERS "${SIM_WRAPPERS}")
  message(WARNING "SIM_MPI is \"${SIM_MPI}\", but it has to be one of the MPI libraries which "
    "SimModSuite has a partition wrapper for in ${SIM_LIB_DIR}: ${SIM_WRAPPERS}")
endif()

if(PARASOLID)
  # named after the version of Parasolid
  set(SIM_PARASOLID_NAMES)
  foreach(version RANGE 450 290 -1)
    list(APPEND SIM_PARASOLID_NAMES SimParasolid${version})
  endforeach()
  find_sim_library(SIM_PARASOLID_LIB ${SIM_PARASOLID_NAMES})
  list(APPEND SIM_REQUIRED_LIBS SIM_PARASOLID_LIB SIM_PS_KRNL_LIB)
endif()
find_library(SIM_PS_KRNL_LIB pskernel HINTS "${SIM_LIB_DIR}/psKrnl")
set(SIM_PS_KRNL_LIB_DIR)
if(SIM_PS_KRNL_LIB)
  get_filename_component(SIM_PS_KRNL_LIB_DIR "${SIM_PS_KRNL_LIB}" DIRECTORY)
endif()

find_sim_library(SIM_ADV_MESHING_LIB SimAdvMeshing)

# a download of its own
find_path(SIM_LICENSE_INCLUDE_DIR SimLicense.h PATHS "${SIMMETRIX_INCLUDE_DIR}" NO_DEFAULT_PATH)
find_sim_library(SIM_LICENSE_LIB SimLicense)
if(SIM_LICENSE_INCLUDE_DIR AND SIM_LICENSE_LIB)
  set(SIMMETRIX_LICENSE_FOUND TRUE)
else()
  set(SIMMETRIX_LICENSE_FOUND FALSE)
endif()

# SimModSuite needs the XDR functions, which glibc does not have anymore
find_library(TIRPC tirpc)
find_package(Threads REQUIRED)

# the version: as given, or from the headers, or from the name of the directory
set(SIMMETRIX_VERSION "${SIM_VERSION}")
if(NOT SIMMETRIX_VERSION AND EXISTS "${SIMMETRIX_INCLUDE_DIR}/SimModSuiteVersion.h")
  file(STRINGS "${SIMMETRIX_INCLUDE_DIR}/SimModSuiteVersion.h" SIM_VERSION_LINES
    REGEX "SIMMODSUITE_(MAJOR|MINOR)_VERSION")
  if(SIM_VERSION_LINES MATCHES "SIMMODSUITE_MAJOR_VERSION[ \t\"]+([0-9]+[.][0-9]+)")
    set(SIMMETRIX_VERSION "${CMAKE_MATCH_1}")
    if(SIM_VERSION_LINES MATCHES "SIMMODSUITE_MINOR_VERSION[ \t\"]+([0-9]+)")
      set(SIMMETRIX_VERSION "${SIMMETRIX_VERSION}-${CMAKE_MATCH_1}")
    endif()
  endif()
endif()
if(NOT SIMMETRIX_VERSION)
  string(REGEX MATCHALL "[0-9]+[.][0-9]+-[0-9]+" SIM_VERSIONS
    "${SIMMETRIX_INCLUDE_DIR};${SIM_MODEL_LIB}")
  if(SIM_VERSIONS)
    list(GET SIM_VERSIONS -1 SIMMETRIX_VERSION)
  endif()
endif()
set(SIM_MAJOR_VER)
if(SIMMETRIX_VERSION MATCHES "^([0-9]+)")
  set(SIM_MAJOR_VER "${CMAKE_MATCH_1}")
elseif(SIM_MODEL_LIB)
  message(WARNING "The version of SimModSuite is unknown. Please set SIM_VERSION, for example to "
    "2024.0-240616.")
endif()

find_package_handle_standard_args(SIMMETRIX
  REQUIRED_VARS SIMMETRIX_INCLUDE_DIR ${SIM_REQUIRED_LIBS} SIM_MAJOR_VER
  VERSION_VAR SIMMETRIX_VERSION)

if(SIMMETRIX_FOUND)
  set(SIMMETRIX_LIBRARIES)
  foreach(library SIM_DISCRETE_LIB SIM_PARASOLID_LIB SIM_MESHING_LIB SIM_ADV_MESHING_LIB
      SIM_MESH_TOOLS_LIB SIM_PARTITIONED_MESH_MPI_LIB SIM_PARTITIONED_WRAPPER_LIB SIM_MODEL_LIB
      SIM_PS_KRNL_LIB SIM_LICENSE_LIB TIRPC)
    if(${library})
      list(APPEND SIMMETRIX_LIBRARIES "${${library}}")
    endif()
  endforeach()

  if(NOT TARGET SIMMETRIX::SIMMETRIX)
    add_library(SIMMETRIX::SIMMETRIX INTERFACE IMPORTED)
    set_target_properties(SIMMETRIX::SIMMETRIX PROPERTIES
      INTERFACE_INCLUDE_DIRECTORIES "${SIMMETRIX_INCLUDE_DIR}"
      # static libraries which need each other
      INTERFACE_LINK_LIBRARIES
      "-Wl,--start-group;${SIMMETRIX_LIBRARIES};-Wl,--end-group;Threads::Threads;${CMAKE_DL_LIBS}")
  endif()
endif()

mark_as_advanced(SIMMETRIX_INCLUDE_DIR SIM_MODEL_LIB SIM_DISCRETE_LIB SIM_MESHING_LIB
  SIM_MESH_TOOLS_LIB SIM_PARTITIONED_MESH_MPI_LIB SIM_PARTITIONED_WRAPPER_LIB SIM_PARASOLID_LIB
  SIM_PS_KRNL_LIB SIM_ADV_MESHING_LIB SIM_LICENSE_INCLUDE_DIR SIM_LICENSE_LIB TIRPC)
