# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause

# A stand-in for SimModSuite, to build and to test PUMGen without a license (see SimStandIn.h). It
# is installed as SimModSuite itself:
#
#   cmake -S tests/simmodsuite -B <build> -DCMAKE_INSTALL_PREFIX=<prefix>
#   cmake --build <build> --target install
#   cmake -S . -B build -DSIMMETRIX=ON -DSIMMETRIX_ROOT=<prefix>/2026.0-000000 -DSIM_MPI=standin

cmake_minimum_required(VERSION 3.13)
project(simmodsuite-stand-in LANGUAGES CXX)

set(SIM_VERSION "2026.0-000000" CACHE STRING "The version of SimModSuite to stand in for")
set(SIM_ARCHOS "x64_rhel9_gcc11" CACHE STRING "The platform of SimModSuite to stand in for")
set(SIM_MPI "standin" CACHE STRING "The name of the MPI library")
option(RLM "Stand in for the library for licenses of the license manager RLM as well" ON)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

find_package(MPI REQUIRED)

if(NOT SIM_VERSION MATCHES "^(([0-9]+)[.][0-9]+)-([0-9]+)$")
  message(FATAL_ERROR "SIM_VERSION has to be a version like 2026.0-000000 instead of ${SIM_VERSION}")
endif()
set(SIM_MAJOR ${CMAKE_MATCH_2})

# the headers of SimModSuite, all with the same contents
set(headers ${CMAKE_CURRENT_BINARY_DIR}/include)
file(WRITE ${headers}/SimModSuiteVersion.h
  "#define SIMMODSUITE_MAJOR_VERSION ${CMAKE_MATCH_1}\n"
  "#define SIMMODSUITE_MINOR_VERSION ${CMAKE_MATCH_3}\n")
file(WRITE ${headers}/SimStandInVersion.h "#define SIM_STANDIN_MAJOR ${SIM_MAJOR}\n")
if(SIM_MAJOR LESS 18)
  set(errors SimError SimErrorCodes SimMeshingErrorCodes)
else()
  set(errors SimInfo SimInfoCodes SimMeshingInfoCodes)
endif()
foreach(header MeshSim SimDiscrete SimDisplay SimMeshTools SimModel SimModelerUtil
    SimPartitionedMesh ${errors})
  file(WRITE ${headers}/${header}.h "#include \"SimStandIn.h\"\n")
endforeach()

add_library(SimModel STATIC Model.cpp Support.cpp)
add_library(SimPartitionedMesh-mpi STATIC Mesh.cpp)
add_library(SimParasolid380 STATIC Parasolid.cpp)
set(libraries SimModel SimPartitionedMesh-mpi SimParasolid380)
if(RLM)
  add_library(SimLicense STATIC License.cpp)
  list(APPEND libraries SimLicense)
endif()

# the libraries which only have to be there
file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/Empty.cpp "")
foreach(library SimDiscrete SimMeshing SimMeshTools SimPartitionWrapper-${SIM_MPI})
  add_library(${library} STATIC ${CMAKE_CURRENT_BINARY_DIR}/Empty.cpp)
  list(APPEND libraries ${library})
endforeach()
add_library(pskernel SHARED ${CMAKE_CURRENT_BINARY_DIR}/Empty.cpp)

foreach(library ${libraries})
  target_include_directories(${library} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR} ${headers})
  target_link_libraries(${library} PRIVATE MPI::MPI_CXX)
endforeach()

install(DIRECTORY ${headers}/ DESTINATION ${SIM_VERSION}/include)
install(FILES SimStandIn.h SimParasolidKrnl.h DESTINATION ${SIM_VERSION}/include)
if(RLM)
  install(FILES SimLicense.h DESTINATION ${SIM_VERSION}/include)
endif()
install(TARGETS ${libraries} ARCHIVE DESTINATION ${SIM_VERSION}/lib/${SIM_ARCHOS})
install(TARGETS pskernel LIBRARY DESTINATION ${SIM_VERSION}/lib/${SIM_ARCHOS}/psKrnl)
