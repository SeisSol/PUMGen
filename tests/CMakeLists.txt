# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause

find_program(H5DIFF_EXECUTABLE NAMES h5diff DOC "h5diff, used to compare the test output")
if(NOT H5DIFF_EXECUTABLE)
  message(WARNING "h5diff not found: the tests only check whether pumgen succeeds")
endif()

set(PUMGEN_TEST_FIXTURES ${CMAKE_CURRENT_SOURCE_DIR}/fixtures)
set(PUMGEN_TEST_OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/output)
file(MAKE_DIRECTORY ${PUMGEN_TEST_OUTPUT})

# pumgen_add_test(<name> RANKS <n> SOURCE <source> INPUT <fixture>
#                 [REFERENCE <fixture> [TOLERANCE <tolerance>] [IDENTIFY] [HIGHORDER] [MIXED] [VTKHDF]]
#                 [EXPECT_OUTPUT <regex>] [EXPECT_ERROR <regex>] [EXPECT_TEXTS <text>...]
#                 [REJECT_OUTPUT <regex>] [OUTPUT <file> [DEFAULT_OUTPUT]] [EXPECT_XDMF <regex>]
#                 [ARGS <argument>...] [ENVIRONMENT <variable>=<value>...])
#
# With DEFAULT_OUTPUT, pumgen itself has to choose the name of the output.
function(pumgen_add_test name)
  cmake_parse_arguments(PARSE_ARGV 1 TEST "IDENTIFY;HIGHORDER;MIXED;VTKHDF;DEFAULT_OUTPUT"
                        "RANKS;SOURCE;INPUT;OUTPUT;REFERENCE;TOLERANCE;EXPECT_OUTPUT;REJECT_OUTPUT;EXPECT_ERROR;EXPECT_XDMF"
                        "ARGS;EXPECT_TEXTS;ENVIRONMENT")
  set(output ${PUMGEN_TEST_OUTPUT}/${name}.puml.h5)
  if(DEFINED TEST_OUTPUT)
    set(output ${TEST_OUTPUT})
  endif()
  if(DEFINED TEST_EXPECT_ERROR AND TEST_RANKS EQUAL 1)
    # started as MPI singleton, since mpiexec may drop the output of a process ending with
    # MPI_Abort
    set(command $<TARGET_FILE:pumgen>)
  else()
    set(command
        ${MPIEXEC_EXECUTABLE}
        ${MPIEXEC_NUMPROC_FLAG}
        ${TEST_RANKS}
        ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:pumgen>
        ${MPIEXEC_POSTFLAGS})
  endif()
  set(input ${TEST_INPUT})
  if(NOT IS_ABSOLUTE ${input})
    set(input ${PUMGEN_TEST_FIXTURES}/${input})
  endif()
  list(APPEND command -s ${TEST_SOURCE} ${TEST_ARGS} ${input})
  if(NOT TEST_DEFAULT_OUTPUT)
    list(APPEND command ${output})
  endif()
  string(REPLACE ";" "|" command "${command}")

  set(script_args -DCOMMAND=${command} -DOUTPUT=${output})
  if(DEFINED TEST_EXPECT_OUTPUT)
    list(APPEND script_args "-DEXPECT_OUTPUT=${TEST_EXPECT_OUTPUT}")
  endif()
  if(DEFINED TEST_REJECT_OUTPUT)
    list(APPEND script_args "-DREJECT_OUTPUT=${TEST_REJECT_OUTPUT}")
  endif()
  if(DEFINED TEST_EXPECT_TEXTS)
    string(REPLACE ";" "|" texts "${TEST_EXPECT_TEXTS}")
    list(APPEND script_args "-DEXPECT_TEXTS=${texts}")
  endif()
  if(DEFINED TEST_EXPECT_XDMF)
    list(APPEND script_args "-DEXPECT_XDMF=${TEST_EXPECT_XDMF}")
  endif()
  if(DEFINED TEST_EXPECT_ERROR)
    list(APPEND script_args "-DEXPECT_ERROR=${TEST_EXPECT_ERROR}")
  elseif(DEFINED TEST_REFERENCE AND H5DIFF_EXECUTABLE)
    list(APPEND script_args -DREFERENCE=${PUMGEN_TEST_FIXTURES}/${TEST_REFERENCE}
         -DH5DIFF=${H5DIFF_EXECUTABLE})
    if(DEFINED TEST_TOLERANCE)
      list(APPEND script_args -DTOLERANCE=${TEST_TOLERANCE})
    endif()
    if(TEST_IDENTIFY)
      list(APPEND script_args -DIDENTIFY=ON)
    endif()
    if(TEST_HIGHORDER)
      list(APPEND script_args -DHIGHORDER=ON)
    endif()
    if(TEST_MIXED)
      list(APPEND script_args -DMIXED=ON)
    endif()
    if(TEST_VTKHDF)
      list(APPEND script_args -DVTKHDF=ON)
    endif()
  endif()

  add_test(NAME pumgen.${name} COMMAND ${CMAKE_COMMAND} ${script_args} -P
                                       ${CMAKE_CURRENT_SOURCE_DIR}/RunPumgenTest.cmake)
  set(environment "ASAN_OPTIONS=detect_leaks=0" ${TEST_ENVIRONMENT})
  set_tests_properties(pumgen.${name} PROPERTIES PROCESSORS ${TEST_RANKS} TIMEOUT 120 ENVIRONMENT
                                                 "${environment}")
endfunction()

# the GMSH parsers with a tiny read buffer
add_executable(pumgen_reader_test ReaderTest.cpp)
target_link_libraries(pumgen_reader_test PRIVATE pumgen-core)
add_test(NAME reader.buffer-boundaries COMMAND pumgen_reader_test ${PUMGEN_TEST_FIXTURES})
set_tests_properties(reader.buffer-boundaries PROPERTIES ENVIRONMENT "ASAN_OPTIONS=detect_leaks=0")

# unit tests; the ones needing more ranks than started with are skipped
add_executable(pumgen_unit_tests unit/Main.cpp unit/DistributorTest.cpp unit/BoundaryTest.cpp
                                 unit/VertexFilterTest.cpp unit/GMSHTypesTest.cpp
                                 unit/CellTypeTest.cpp unit/QuadraticCellTest.cpp
                                 unit/IdentificationTest.cpp unit/MeshCheckTest.cpp)
if(SIMMETRIX)
  target_sources(pumgen_unit_tests PRIVATE unit/AttributesTest.cpp)
endif()
target_include_directories(pumgen_unit_tests SYSTEM PRIVATE ${PROJECT_SOURCE_DIR}/submodules/doctest)
target_link_libraries(pumgen_unit_tests PRIVATE pumgen-core)
foreach(ranks 1 3)
  add_test(NAME unit.np${ranks}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
                   $<TARGET_FILE:pumgen_unit_tests> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(unit.np${ranks} PROPERTIES PROCESSORS ${ranks} TIMEOUT 120 ENVIRONMENT
                                                  "ASAN_OPTIONS=detect_leaks=0")
endforeach()

# The fixtures are created by fixtures/generate.py; the reference files are computed from the
# gmsh model directly. The layered mesh has element and vertex counts which do not divide evenly
# among 3 or 4 ranks.

foreach(ranks 1 2 3 4)
  pumgen_add_test(msh4.layered.np${ranks} RANKS ${ranks} SOURCE msh4 INPUT layered-v41.msh
                  REFERENCE layered.puml.h5)
endforeach()
foreach(ranks 1 2 3)
  pumgen_add_test(msh2.layered.np${ranks} RANKS ${ranks} SOURCE msh2 INPUT layered-v22.msh
                  REFERENCE layered.puml.h5)
endforeach()
foreach(ranks 1 2 3 4)
  pumgen_add_test(gambit.layered.np${ranks} RANKS ${ranks} SOURCE gambit INPUT layered.neu
                  REFERENCE layered.puml.h5 TOLERANCE 1e-9)
endforeach()
pumgen_add_test(msh4.coarse.np2 RANKS 2 SOURCE msh4 INPUT coarse-v41.msh REFERENCE coarse.puml.h5)
pumgen_add_test(msh2.coarse-o2.np1 RANKS 1 SOURCE msh2 INPUT coarse-o2-v22.msh
                REFERENCE coarse-o2.puml.h5 HIGHORDER)
pumgen_add_test(msh4.tiny.np1 RANKS 1 SOURCE msh4 INPUT tiny-v41.msh REFERENCE tiny.puml.h5)
pumgen_add_test(msh2.tiny.np1 RANKS 1 SOURCE msh2 INPUT tiny-v22.msh REFERENCE tiny.puml.h5)

# more ranks than cells
foreach(ranks 2 3)
  pumgen_add_test(msh4.tiny.np${ranks} RANKS ${ranks} SOURCE msh4 INPUT tiny-v41.msh
                  REFERENCE tiny.puml.h5)
endforeach()

# HDF5 filters
pumgen_add_test(msh4.layered.deflate.np3 RANKS 3 SOURCE msh4 INPUT layered-v41.msh
                REFERENCE layered.puml.h5 ARGS --filter-enable=deflate1 --filter-chunksize=64)
pumgen_add_test(msh4.tiny.scaleoffset.np3 RANKS 3 SOURCE msh4 INPUT tiny-v41.msh
                REFERENCE tiny.puml.h5 ARGS --filter-enable=scaleoffset)

# command line options
pumgen_add_test(msh4.layered.chunksize.np3 RANKS 3 SOURCE msh4 INPUT layered-v41.msh
                REFERENCE layered.puml.h5 ARGS --chunksize=4096)
# a chunk smaller than a row
pumgen_add_test(msh4.layered.chunksize1.np3 RANKS 3 SOURCE msh4 INPUT layered-v41.msh
                REFERENCE layered.puml.h5 ARGS --chunksize=1)

# integer types reduced to the value range
pumgen_add_test(msh4.layered.compact.np3 RANKS 3 SOURCE msh4 INPUT layered-v41.msh
                REFERENCE layered.puml.h5 ARGS --compactify-datatypes)
pumgen_add_test(msh2.coarse-o2.compact.np2 RANKS 2 SOURCE msh2 INPUT coarse-o2-v22.msh
                REFERENCE coarse-o2.puml.h5 HIGHORDER ARGS --compactify-datatypes)

# both, by several ranks and in several rounds
foreach(filter scaleoffset deflate1)
  pumgen_add_test(msh4.layered.compact-${filter}.np3 RANKS 3 SOURCE msh4 INPUT layered-v41.msh
                  REFERENCE layered.puml.h5
                  ARGS --compactify-datatypes --filter-enable=${filter} --chunksize=4096)
endforeach()

# malformed or unsupported input
pumgen_add_test(msh4.tiny-truncated RANKS 1 SOURCE msh4 INPUT tiny-truncated-v41.msh
                EXPECT_ERROR "GMSH parser error")
pumgen_add_test(msh4.tiny-badnumber RANKS 1 SOURCE msh4 INPUT tiny-badnumber-v41.msh
                EXPECT_ERROR "Expected number")
pumgen_add_test(msh4.tiny-unknowntype RANKS 1 SOURCE msh4 INPUT tiny-unknowntype-v41.msh
                EXPECT_ERROR "Unknown element type 999")
pumgen_add_test(msh4.tiny-v40 RANKS 1 SOURCE msh4 INPUT tiny-v40.msh
                EXPECT_ERROR "MSH 4.0 is not supported")
pumgen_add_test(msh2.tiny-as-msh4 RANKS 1 SOURCE msh2 INPUT tiny-v41.msh
                EXPECT_ERROR "Unsupported MSH version 4.1")

# periodic meshes
foreach(ranks 1 2 3)
  pumgen_add_test(msh4.periodic.np${ranks} RANKS ${ranks} SOURCE msh4 INPUT periodic-v41.msh
                  REFERENCE periodic.puml.h5 IDENTIFY)
endforeach()
# vertices linked to two others each, and to none, which are all the same one
pumgen_add_test(msh4.periodic-blocks.np2 RANKS 2 SOURCE msh4 INPUT periodic-blocks-v41.msh
                REFERENCE periodic-blocks.puml.h5 IDENTIFY)

# node tags
pumgen_add_test(msh4.coarse-offset.np2 RANKS 2 SOURCE msh4 INPUT coarse-offset-v41.msh
                REFERENCE coarse.puml.h5)
pumgen_add_test(msh4.periodic-parametric.np2 RANKS 2 SOURCE msh4 INPUT periodic-parametric-v41.msh
                REFERENCE periodic.puml.h5 IDENTIFY)
pumgen_add_test(msh4.tiny-sparse RANKS 1 SOURCE msh4 INPUT tiny-sparse-v41.msh
                EXPECT_ERROR "Non-contiguous node tags are not supported")
pumgen_add_test(msh4.tiny-duplicate RANKS 1 SOURCE msh4 INPUT tiny-duplicate-v41.msh
                EXPECT_ERROR "Duplicate node tag 2")
pumgen_add_test(msh4.tiny-badnode RANKS 1 SOURCE msh4 INPUT tiny-badnode-v41.msh
                EXPECT_ERROR "Unknown node tag 9")
pumgen_add_test(msh2.tiny-duplicate RANKS 1 SOURCE msh2 INPUT tiny-duplicate-v22.msh
                EXPECT_ERROR "Duplicate node tag 2")
pumgen_add_test(msh2.tiny-badnode RANKS 1 SOURCE msh2 INPUT tiny-badnode-v22.msh
                EXPECT_ERROR "Unknown node tag")

# higher-order meshes: the vertices of the cells are the vertices of the linear mesh, the other
# nodes the geometry of higher order; the inspheres are the ones of the linear mesh. The reference
# is written by fixtures/generate.py from the node tags in the file.
foreach(ranks 1 2)
  pumgen_add_test(msh4.coarse-o2.np${ranks} RANKS ${ranks} SOURCE msh4 INPUT coarse-o2-v41.msh
                  REFERENCE coarse-o2.puml.h5 HIGHORDER
                  EXPECT_OUTPUT "Minimum insphere found: 0[.]03184[67]")
endforeach()
pumgen_add_test(msh2.coarse-o2.np2 RANKS 2 SOURCE msh2 INPUT coarse-o2-v22.msh
                REFERENCE coarse-o2.puml.h5 HIGHORDER
                EXPECT_OUTPUT "Minimum insphere found: 0[.]03184[67]")
pumgen_add_test(msh4.coarse.insphere RANKS 1 SOURCE msh4 INPUT coarse-v41.msh
                EXPECT_OUTPUT "Minimum insphere found: 0[.]03184[67]")
pumgen_add_test(msh4.coarse-partitioned RANKS 1 SOURCE msh4 INPUT coarse-partitioned-v41.msh
                EXPECT_ERROR "Partitioned MSH files are not supported")
pumgen_add_test(msh4.tiny-nophysical RANKS 1 SOURCE msh4 INPUT tiny-nophysical-v41.msh
                EXPECT_OUTPUT "1 volume[(]s[)] and 0 surface[(]s[)] without a physical group")

# binary MSH 4.1; the coordinates of the references come from the ASCII files
foreach(ranks 1 2 3)
  pumgen_add_test(msh4.layered-binary.np${ranks} RANKS ${ranks} SOURCE msh4
                  INPUT layered-binary-v41.msh REFERENCE layered.puml.h5 TOLERANCE 1e-12)
endforeach()
foreach(variant binary binary-bigendian binary-size4)
  pumgen_add_test(msh4.coarse-${variant}.np2 RANKS 2 SOURCE msh4 INPUT coarse-${variant}-v41.msh
                  REFERENCE coarse.puml.h5 TOLERANCE 1e-12)
endforeach()
pumgen_add_test(msh4.coarse-o2-binary.np3 RANKS 3 SOURCE msh4 INPUT coarse-o2-binary-v41.msh
                REFERENCE coarse-o2.puml.h5 TOLERANCE 1e-12 HIGHORDER
                EXPECT_OUTPUT "binary, read by all ranks")
pumgen_add_test(msh4.periodic-binary.np2 RANKS 2 SOURCE msh4 INPUT periodic-binary-v41.msh
                REFERENCE periodic.puml.h5 TOLERANCE 1e-12 IDENTIFY)
pumgen_add_test(msh4.coarse-binary-truncated RANKS 1 SOURCE msh4
                INPUT coarse-binary-truncated-v41.msh EXPECT_ERROR "Unexpected end of file")

# binary MSH 4.1 files are read by all ranks unless --gmsh-reader=serial
foreach(ranks 4 7)
  pumgen_add_test(msh4.layered-binary.np${ranks} RANKS ${ranks} SOURCE msh4
                  INPUT layered-binary-v41.msh REFERENCE layered.puml.h5 TOLERANCE 1e-12)
endforeach()
pumgen_add_test(msh4.layered-binary-serial.np3 RANKS 3 SOURCE msh4 INPUT layered-binary-v41.msh
                REFERENCE layered.puml.h5 TOLERANCE 1e-12 ARGS --gmsh-reader=serial)
pumgen_add_test(msh4.periodic-binary-serial.np2 RANKS 2 SOURCE msh4 INPUT periodic-binary-v41.msh
                REFERENCE periodic.puml.h5 TOLERANCE 1e-12 IDENTIFY ARGS --gmsh-reader=serial)
pumgen_add_test(msh4.periodic-binary.np3 RANKS 3 SOURCE msh4 INPUT periodic-binary-v41.msh
                REFERENCE periodic.puml.h5 TOLERANCE 1e-12 IDENTIFY)
pumgen_add_test(msh4.tiny-binary.np3 RANKS 3 SOURCE msh4 INPUT tiny-binary-v41.msh
                REFERENCE tiny.puml.h5)
pumgen_add_test(msh4.tiny-binary-duplicate RANKS 1 SOURCE msh4 INPUT tiny-binary-duplicate-v41.msh
                EXPECT_ERROR "Duplicate node tag 2")
pumgen_add_test(msh4.tiny-binary-badnode RANKS 1 SOURCE msh4 INPUT tiny-binary-badnode-v41.msh
                EXPECT_ERROR "Unknown node tag 9")
pumgen_add_test(msh4.tiny-binary-sparse RANKS 1 SOURCE msh4 INPUT tiny-binary-sparse-v41.msh
                EXPECT_ERROR "Non-contiguous node tags are not supported")

# a Gambit mesh whose elements are in no group, derived from the layered one
file(READ ${PUMGEN_TEST_FIXTURES}/layered.neu gambit)
string(REPLACE "      1597         2         3" "      1597         0         3" gambit "${gambit}")
while(TRUE)
  string(FIND "${gambit}" "       ELEMENT GROUP" begin)
  if(begin EQUAL -1)
    break()
  endif()
  string(SUBSTRING "${gambit}" ${begin} -1 tail)
  string(FIND "${tail}" "ENDOFSECTION\n" length)
  math(EXPR end "${begin} + ${length} + 13")
  string(SUBSTRING "${gambit}" 0 ${begin} head)
  string(SUBSTRING "${gambit}" ${end} -1 rest)
  set(gambit "${head}${rest}")
endwhile()
file(WRITE ${PUMGEN_TEST_OUTPUT}/layered-nogroups.neu "${gambit}")
pumgen_add_test(gambit.nogroups.np3 RANKS 3 SOURCE gambit
                INPUT ${PUMGEN_TEST_OUTPUT}/layered-nogroups.neu
                EXPECT_OUTPUT "1597 elements belong to no group and get group 0")

# an empty group before every group, and an empty set of faces before every set
file(READ ${PUMGEN_TEST_FIXTURES}/layered.neu gambit)
string(REPLACE "      1597         2         3" "      1597         4         6" gambit "${gambit}")
set(header "       ELEMENT GROUP 2.0.0\n")
string(REPLACE "${header}"
               "${header}GROUP:          9 ELEMENTS:          0 MATERIAL:          0 NFLAGS:          1\n\
                Empty group\n       0\nENDOFSECTION\n${header}" gambit "${gambit}")
set(header "       BOUNDARY CONDITIONS 2.0.0\n")
string(REPLACE "${header}" "${header}              EmptySet9       1       0       0       6\n\
ENDOFSECTION\n${header}" gambit "${gambit}")
file(WRITE ${PUMGEN_TEST_OUTPUT}/layered-emptygroups.neu "${gambit}")
foreach(ranks 1 3)
  pumgen_add_test(gambit.emptygroups.np${ranks} RANKS ${ranks} SOURCE gambit
                  INPUT ${PUMGEN_TEST_OUTPUT}/layered-emptygroups.neu REFERENCE layered.puml.h5
                  TOLERANCE 1e-9)
endforeach()

# sets of faces with names, as gmsh writes them for named physical surfaces: with blanks and other
# numbers in them, and without a number at the end
file(READ ${PUMGEN_TEST_FIXTURES}/layered.neu gambit)
string(REPLACE "              PhysicalSurface101" "                free surface 101" gambit "${gambit}")
string(REPLACE "              PhysicalSurface103" "                 fault 2 / 7 103" gambit "${gambit}")
file(WRITE ${PUMGEN_TEST_OUTPUT}/layered-names.neu "${gambit}")
pumgen_add_test(gambit.names RANKS 1 SOURCE gambit INPUT ${PUMGEN_TEST_OUTPUT}/layered-names.neu
                REFERENCE layered.puml.h5 TOLERANCE 1e-9)
string(REPLACE "    free surface 101" "        free surface" gambit "${gambit}")
file(WRITE ${PUMGEN_TEST_OUTPUT}/layered-nonumber.neu "${gambit}")
pumgen_add_test(
  gambit.nonumber RANKS 1 SOURCE gambit INPUT ${PUMGEN_TEST_OUTPUT}/layered-nonumber.neu
  EXPECT_OUTPUT "The 200 faces of the set \"free surface\" get the boundary condition 0")

# a boundary condition which needs more than the 8 bits per face of the default format
file(READ ${PUMGEN_TEST_FIXTURES}/layered.neu gambit)
string(REPLACE "PhysicalSurface103" "PhysicalSurface400" gambit "${gambit}")
file(WRITE ${PUMGEN_TEST_OUTPUT}/layered-large.neu "${gambit}")
pumgen_add_test(gambit.large-boundary RANKS 1 SOURCE gambit
                INPUT ${PUMGEN_TEST_OUTPUT}/layered-large.neu
                EXPECT_ERROR "boundary condition 300 is larger than 255 .*--boundarytype=i64")
pumgen_add_test(gambit.large-boundary.i64.np2 RANKS 2 SOURCE gambit
                INPUT ${PUMGEN_TEST_OUTPUT}/layered-large.neu ARGS --boundarytype=i64
                EXPECT_OUTPUT "Boundary conditions of the inner faces: 300 ")

# the XDMF file: the cells of a higher-order mesh with their vertices only, the precision of
# compacted integers, and the file name next to an output in a directory whose name ends in .h5
pumgen_add_test(
  msh4.coarse-o2.xdmf RANKS 1 SOURCE msh4 INPUT coarse-o2-v41.msh
  EXPECT_XDMF "Tetrahedron. NumberOfElements=.320.[^#]*Dimensions=.320 4.>[^#]*Name=.order.")
pumgen_add_test(
  msh4.coarse.compact-xdmf RANKS 2 SOURCE msh4 INPUT coarse-v41.msh ARGS --compactify-datatypes
  EXPECT_XDMF "Precision=.1. Format=.HDF. Dimensions=.320 4.>[^#]*Precision=.8. Format=.HDF. Dimensions=.109 3.")
file(MAKE_DIRECTORY ${PUMGEN_TEST_OUTPUT}/directory.h5)
pumgen_add_test(msh4.tiny.xdmf-path RANKS 1 SOURCE msh4 INPUT tiny-v41.msh
                OUTPUT ${PUMGEN_TEST_OUTPUT}/directory.h5/tiny.puml.h5 EXPECT_XDMF "tiny.puml.h5:/connect")

# the output beside the input, whose ending it replaces, if there is one
foreach(input with-ending.msh without-ending)
  string(REPLACE ".msh" "" name ${input})
  configure_file(fixtures/tiny-v41.msh ${PUMGEN_TEST_OUTPUT}/directory.v41/${input} COPYONLY)
  pumgen_add_test(msh4.tiny.default-output.${name} RANKS 1 SOURCE msh4
                  INPUT ${PUMGEN_TEST_OUTPUT}/directory.v41/${input}
                  OUTPUT ${PUMGEN_TEST_OUTPUT}/directory.v41/${name}.puml.h5 DEFAULT_OUTPUT
                  REFERENCE tiny.puml.h5)
endforeach()

# a face of the surface mesh given twice
pumgen_add_test(msh2.tiny-duplicateface RANKS 1 SOURCE msh2 INPUT tiny-duplicateface-v22.msh
                EXPECT_ERROR "exists multiple times in the surface mesh")

# faces of the surface mesh without a cell, whose boundary condition cannot get into the mesh
foreach(input tiny-fault tiny-fault-binary)
  pumgen_add_test(
    msh4.${input}.np3 RANKS 3 SOURCE msh4 INPUT ${input}-v41.msh
    EXPECT_OUTPUT "belong to no cell; hence, their boundary conditions are lost: 65 [(]1[)][.]")
endforeach()
pumgen_add_test(msh4.coarse.nothing-lost RANKS 1 SOURCE msh4 INPUT coarse-v41.msh
                REJECT_OUTPUT "are lost")

# what the check of the mesh says about a mesh without defects, and about some with defects, which are
# only written if this is wanted
pumgen_add_test(
  msh4.coarse.check.np3 RANKS 3 SOURCE msh4 INPUT coarse-v41.msh REJECT_OUTPUT "SeisSol"
  EXPECT_TEXTS "Boundary conditions of the outer faces: 1 (42), 5 (142)"
               "Boundary conditions of the inner faces: 3 (44)")
file(READ ${PUMGEN_TEST_FIXTURES}/tiny-v22.msh tiny)
string(REPLACE "1 4 2 7 1 1 2 3 4" "1 4 2 7 1 2 1 3 4" mirrored "${tiny}")
file(WRITE ${PUMGEN_TEST_OUTPUT}/tiny-mirrored.msh "${mirrored}")
pumgen_add_test(msh2.tiny-mirrored RANKS 1 SOURCE msh2
                INPUT ${PUMGEN_TEST_OUTPUT}/tiny-mirrored.msh
                EXPECT_ERROR "negative volume.*The mesh has not been written")
pumgen_add_test(
  msh2.tiny-mirrored.warning.np3 RANKS 3 SOURCE msh2
  INPUT ${PUMGEN_TEST_OUTPUT}/tiny-mirrored.msh ARGS --mesh-check=warning
  EXPECT_TEXTS "whose vertices are in the order of a mirrored cell: 1, cell 0 at (0.25, 0.25, 0.25)"
               "Outer faces whose boundary condition (0, 3, or from 65 on) needs two cells: 4, e.g."
               "face 0 of cell 0 at (0.33333333, 0.33333333, 0)" "Finished successfully")
pumgen_add_test(msh2.tiny-mirrored.none RANKS 1 SOURCE msh2
                INPUT ${PUMGEN_TEST_OUTPUT}/tiny-mirrored.msh ARGS --mesh-check=none
                REJECT_OUTPUT "negative volume|Boundary conditions of")
string(REPLACE "1 4 2 7 1 1 2 3 4" "1 2 2 1 1 1 2 3" surface "${tiny}")
file(WRITE ${PUMGEN_TEST_OUTPUT}/tiny-surface.msh "${surface}")
pumgen_add_test(msh2.tiny-surface RANKS 1 SOURCE msh2 INPUT ${PUMGEN_TEST_OUTPUT}/tiny-surface.msh
                EXPECT_ERROR "The mesh has no cells. If a gmsh model has physical groups")
pumgen_add_test(msh4.periodic-tiny.thin RANKS 1 SOURCE msh4 INPUT periodic-tiny-v41.msh
                EXPECT_ERROR "reach from one periodic boundary to the opposite one: 6")
file(READ ${PUMGEN_TEST_FIXTURES}/layered.neu gambit)
string(REPLACE "       1  6  4      261" "       1  6  4   999999" gambit "${gambit}")
file(WRITE ${PUMGEN_TEST_OUTPUT}/layered-badvertex.neu "${gambit}")
pumgen_add_test(gambit.badvertex RANKS 1 SOURCE gambit
                INPUT ${PUMGEN_TEST_OUTPUT}/layered-badvertex.neu
                EXPECT_ERROR "The cell 0 has the vertex 999998 , but the mesh has only 445 vertices")

# velocity-aware sizing, with a material of shear wave speed 1 in group 1 and 2 in group 2
if(EASI)
  configure_file(fixtures/velocity-settings.xml.in ${CMAKE_CURRENT_BINARY_DIR}/velocity-settings.xml
                 @ONLY)
  configure_file(fixtures/velocity-sizefield.xml.in
                 ${CMAKE_CURRENT_BINARY_DIR}/velocity-sizefield.xml @ONLY)

  # the counts are computed independently from the reference of the coarse mesh
  pumgen_add_test(
    msh4.coarse.velocity-check RANKS 2 SOURCE msh4 INPUT coarse-v41.msh
    ARGS --velocity-check=${CMAKE_CURRENT_BINARY_DIR}/velocity-settings.xml
    EXPECT_OUTPUT
      "320 of 320 cells lie in refinement regions.*mean edge:[^\n]*; 4 cells above 1.*longest edge:[^\n]*; 143 cells above 1"
  )

  # the same with groups from 0 on, i.e. 0 and 1 instead of 1 and 2; and a mesh in finer grids, whose
  # counts are computed independently from the reference of the layered mesh as well
  set(from0 ${PUMGEN_TEST_OUTPUT}/groups-from-0)
  foreach(file ${PUMGEN_TEST_FIXTURES}/velocity-material.yaml ${PUMGEN_TEST_FIXTURES}/layered.neu
               ${CMAKE_CURRENT_BINARY_DIR}/velocity-settings.xml
               ${CMAKE_CURRENT_BINARY_DIR}/velocity-sizefield.xml)
    file(READ ${file} content)
    string(REPLACE "${PUMGEN_TEST_FIXTURES}/velocity-material" "${from0}/velocity-material" content
                   "${content}")
    foreach(before "groups: [" "GROUP:          " "bypassFindRegionAndUseGroup=\"")
      string(REPLACE "${before}1" "${before}0" content "${content}")
      string(REPLACE "${before}2" "${before}1" content "${content}")
    endforeach()
    get_filename_component(name ${file} NAME)
    file(WRITE ${from0}/${name} "${content}")
  endforeach()
  file(READ ${from0}/velocity-settings.xml settings)
  string(REPLACE "frequency=\"1\"" "frequency=\"4\"" settings "${settings}")
  file(WRITE ${from0}/velocity-settings-fine.xml "${settings}")
  pumgen_add_test(
    gambit.groups-from-0.velocity-check RANKS 2 SOURCE gambit INPUT ${from0}/layered.neu
    ARGS --velocity-check=${from0}/velocity-settings-fine.xml
    EXPECT_OUTPUT
      "1597 of 1597 cells lie in refinement regions.*mean edge:[^\n]*; 1474 cells above 1.*longest edge:[^\n]*; 1572 cells above 1"
  )
  pumgen_add_test(
    msh4.coarse.velocity-check.unknown-group RANKS 1 SOURCE msh4 INPUT coarse-v41.msh
    ARGS --velocity-check=${from0}/velocity-settings.xml
    EXPECT_ERROR "The material model does not give the wave speeds.*in group 2")

  # the expected grids are verified independently; they must not depend on the number of ranks
  function(pumgen_add_sizefield_test name ranks settings)
    set(prefix ${PUMGEN_TEST_OUTPUT}/${name})
    set(command ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
                $<TARGET_FILE:pumgen-sizefield> ${MPIEXEC_POSTFLAGS} --spacing 0.25 ${settings}
                ${prefix})
    string(REPLACE ";" "|" command "${command}")
    add_test(NAME ${name}
             COMMAND ${CMAKE_COMMAND} -DCOMMAND=${command} -DPREFIX=${prefix}
                     -DEXPECTED=${PUMGEN_TEST_FIXTURES}/velocity-sizefield -DGRIDS=2 -P
                     ${CMAKE_CURRENT_SOURCE_DIR}/RunSizefieldTest.cmake)
    set_tests_properties(${name} PROPERTIES PROCESSORS ${ranks} TIMEOUT 120 ENVIRONMENT
                                            "ASAN_OPTIONS=detect_leaks=0")
  endfunction()
  foreach(ranks 1 3)
    pumgen_add_sizefield_test(sizefield.np${ranks} ${ranks}
                              ${CMAKE_CURRENT_BINARY_DIR}/velocity-sizefield.xml)
  endforeach()
  pumgen_add_sizefield_test(sizefield.groups-from-0 1 ${from0}/velocity-sizefield.xml)
endif()
if(NOT EASI)
  pumgen_add_test(msh4.tiny.velocity-check-without-easi RANKS 1 SOURCE msh4 INPUT tiny-v41.msh
                  ARGS --velocity-check=unused.xml EXPECT_ERROR "compiled without easi")
endif()

# a mesh of all four kinds of cells, in the layout of a VTKHDF unstructured grid; the reference is
# written by fixtures/generate.py from the cells it builds
foreach(ranks 1 2 3)
  pumgen_add_test(msh4.mixed.np${ranks} RANKS ${ranks} SOURCE msh4 INPUT mixed-v41.msh
                  REFERENCE mixed.puml.h5 MIXED)
endforeach()
pumgen_add_test(msh4.mixed-binary.np3 RANKS 3 SOURCE msh4 INPUT mixed-binary-v41.msh
                REFERENCE mixed.puml.h5 MIXED EXPECT_OUTPUT "binary, read by all ranks")
pumgen_add_test(msh4.mixed-binary-serial.np2 RANKS 2 SOURCE msh4 INPUT mixed-binary-v41.msh
                REFERENCE mixed.puml.h5 MIXED ARGS --gmsh-reader=serial)
pumgen_add_test(msh2.mixed.np2 RANKS 2 SOURCE msh2 INPUT mixed-v22.msh
                REFERENCE mixed-v22.puml.h5 MIXED)
pumgen_add_test(msh4.mixed.compact.np2 RANKS 2 SOURCE msh4 INPUT mixed-v41.msh
                REFERENCE mixed.puml.h5 MIXED ARGS --compactify-datatypes)
pumgen_add_test(msh4.mixed.packed RANKS 1 SOURCE msh4 INPUT mixed-v41.msh ARGS --boundarytype=i32
                EXPECT_ERROR "packs four faces per cell")

# more ranks than vertices: the ranks without vertices take part in writing the identification
foreach(input periodic-tiny periodic-tiny-binary)
  pumgen_add_test(msh4.${input}.np9 RANKS 9 SOURCE msh4 INPUT ${input}-v41.msh
                  REFERENCE periodic-tiny.puml.h5 IDENTIFY ARGS --mesh-check=warning)
endforeach()

# cells of several kinds and orders: the hexahedron and the wedges of order 2, the others linear
foreach(ranks 1 3)
  pumgen_add_test(msh4.mixed-ho.np${ranks} RANKS ${ranks} SOURCE msh4 INPUT mixed-ho-v41.msh
                  REFERENCE mixed-ho.puml.h5 MIXED HIGHORDER)
endforeach()
foreach(ranks 1 3 4)
  pumgen_add_test(msh4.mixed-ho-binary.np${ranks} RANKS ${ranks} SOURCE msh4
                  INPUT mixed-ho-binary-v41.msh REFERENCE mixed-ho.puml.h5 MIXED HIGHORDER
                  EXPECT_OUTPUT "binary, read by all ranks")
endforeach()
pumgen_add_test(msh4.mixed-ho-binary-serial.np2 RANKS 2 SOURCE msh4 INPUT mixed-ho-binary-v41.msh
                REFERENCE mixed-ho.puml.h5 MIXED HIGHORDER ARGS --gmsh-reader=serial)

# the VTKHDF view of cells of one kind, with a virtual connectivity; the reference adds the view,
# written by fixtures/generate.py
pumgen_add_test(msh4.coarse.vtkhdf.np2 RANKS 2 SOURCE msh4 INPUT coarse-v41.msh
                REFERENCE coarse-vtkhdf.puml.h5 VTKHDF ARGS --vtkhdf)
pumgen_add_test(msh4.coarse.vtkhdf.compact.np3 RANKS 3 SOURCE msh4 INPUT coarse-v41.msh
                REFERENCE coarse-vtkhdf.puml.h5 VTKHDF ARGS --vtkhdf --compactify-datatypes)

# a mesh in five partitions in the netCDF format of older versions of SeisSol, whose vertices the
# partitions share; with seven ranks, two have no partition
if(NETCDF)
  foreach(ranks 1 2 3 7)
    pumgen_add_test(netcdf.coarse.np${ranks} RANKS ${ranks} SOURCE netcdf INPUT coarse.nc
                    REFERENCE coarse-netcdf.puml.h5)
  endforeach()

  # periodic sides, both in the same partition and in different ones
  foreach(ranks 1 2 3 5)
    pumgen_add_test(netcdf.periodic.np${ranks} RANKS ${ranks} SOURCE netcdf INPUT periodic.nc
                    REFERENCE periodic-netcdf.puml.h5 IDENTIFY)
  endforeach()
  pumgen_add_test(netcdf.periodic-noranks RANKS 1 SOURCE netcdf INPUT tiny-periodic-noranks.nc
                  EXPECT_ERROR "the file lacks the variable element_neighbor_ranks")
  pumgen_add_test(netcdf.periodic-nopartner RANKS 1 SOURCE netcdf
                  INPUT tiny-periodic-nopartner.nc EXPECT_ERROR "is not the neighbor of its neighbor")
  pumgen_add_test(netcdf.periodic-turned RANKS 1 SOURCE netcdf INPUT tiny-periodic-turned.nc
                  EXPECT_ERROR "does not match the side it belongs to")
  pumgen_add_test(netcdf.periodic-sameindex RANKS 1 SOURCE netcdf
                  INPUT tiny-periodic-sameindex.nc EXPECT_ERROR "belongs to more than one other side")
  pumgen_add_test(netcdf.badvertex RANKS 1 SOURCE netcdf INPUT tiny-badvertex.nc
                  EXPECT_ERROR "has the vertex 100 , but the partition only has 5 vertices")
else()
  pumgen_add_test(netcdf.unavailable RANKS 1 SOURCE netcdf INPUT coarse.nc
                  EXPECT_ERROR "compiled without netCDF , which this source needs.*-DNETCDF=ON")
endif()

# a periodic mesh in the format of PUMI, which has one file per rank
if(SCOREC)
  pumgen_add_test(apf.periodic.np1 RANKS 1 SOURCE apf INPUT periodic-1part-.smb
                  REFERENCE periodic-apf.puml.h5 IDENTIFY)
  pumgen_add_test(apf.periodic.np2 RANKS 2 SOURCE apf INPUT periodic-2parts-.smb
                  REFERENCE periodic-apf.puml.h5 IDENTIFY)
else()
  pumgen_add_test(apf.unavailable RANKS 1 SOURCE apf INPUT periodic-1part-.smb
                  EXPECT_ERROR "compiled without PUMI , which this source needs.*-DSCOREC=ON")
endif()

# the models of SimModeler
if(SIMMETRIX AND EXISTS "${SIMMETRIX_INCLUDE_DIR}/SimStandIn.h")
  include(SimModSuiteTests.cmake)
elseif(NOT SIMMETRIX)
  pumgen_add_test(simmodsuite.unavailable RANKS 1 SOURCE simmodsuite INPUT ball.smd
                  EXPECT_ERROR "compiled without SimModSuite , which this source needs.*-DSIMMETRIX=ON")
endif()

# PUML reads converted meshes, if a checkout of PUML2 is given which reads meshes of several kinds
# of cells and walks down from them
set(PUML_DIR "" CACHE PATH "A checkout of PUML2, which then reads the converted meshes in tests")
if(PUML_DIR)
  add_executable(pumgen-puml-read puml/ReadWithPuml.cpp)
  target_include_directories(pumgen-puml-read SYSTEM PRIVATE ${PUML_DIR} ${PUML_DIR}/submodules
                                                             ${HDF5_INCLUDE_DIRS})
  target_compile_definitions(pumgen-puml-read PRIVATE USE_MPI)
  target_link_libraries(pumgen-puml-read PRIVATE ${HDF5_C_LIBRARIES} MPI::MPI_CXX)
  foreach(case msh4.coarse.np2 msh4.coarse-o2.np2 msh4.mixed.np1 msh4.mixed-binary.np3
               msh2.mixed.np2 msh4.mixed-ho-binary.np3)
    set_tests_properties(pumgen.${case} PROPERTIES FIXTURES_SETUP ${case})
    foreach(ranks 1 3)
      add_test(NAME puml.${case}.read${ranks}
               COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
                       $<TARGET_FILE:pumgen-puml-read> ${PUMGEN_TEST_OUTPUT}/${case}.puml.h5)
      set_tests_properties(puml.${case}.read${ranks} PROPERTIES FIXTURES_REQUIRED ${case})
    endforeach()
  endforeach()
endif()
