# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause

# The reader for models of SimModeler, with the stand-in for SimModSuite (see simmodsuite/). The
# models of the stand-in hold their mesh; they and the references are written by
# fixtures/generate.py. All cases run with the stand-ins for old and for new versions.

# a license with all features PUMgen needs; without the license manager RLM, no file is needed
set(PUMGEN_TEST_LICENSE ${PUMGEN_TEST_OUTPUT}/simmetrix.lic)
set(features geomsim_core geomsim_discrete geomsim_discretemodeling meshsim_surface
             meshsim_volume meshsim_parallelmeshing)
if(PARASOLID)
  list(APPEND features geomsim_parasolid)
endif()
set(license "")
foreach(feature ${features})
  string(APPEND license "LICENSE simmetrix ${feature} 2026.0 permanent uncounted\n")
endforeach()
file(WRITE ${PUMGEN_TEST_LICENSE} "${license}")

# pumgen_add_simmodsuite_test(<name> RANKS <n> INPUT <model> ...), as pumgen_add_test
#
# The license is found as with the module of Spack, and the stand-in prints how it is called.
function(pumgen_add_simmodsuite_test name)
  pumgen_add_test(simmodsuite.${name} SOURCE simmodsuite ${ARGN}
                  ENVIRONMENT SIM_LICENSE_FILE=${PUMGEN_TEST_LICENSE} SIM_STANDIN_TRACE=1)
endfunction()

# all kinds of cells and orders. The meshing cases of the models differ in the order of the
# elements: "mesh" (the default) is linear, "quadratic" is not, and in "partly" only one region is
# quadratic, such that cells of the regions beside it have some curved edges.
foreach(ranks 1 2 3)
  pumgen_add_simmodsuite_test(ball.np${ranks} RANKS ${ranks} INPUT ball.smd
                              REFERENCE ball.puml.h5 EXPECT_OUTPUT "Cells: tetrahedron *\n")
  pumgen_add_simmodsuite_test(arc-quadratic.np${ranks} RANKS ${ranks} INPUT arc.smd
                              REFERENCE arc.puml.h5 TOLERANCE 1e-12 MIXED HIGHORDER
                              ARGS --mesh=quadratic)
endforeach()
pumgen_add_simmodsuite_test(arc.np2 RANKS 2 INPUT arc.smd REFERENCE arc.puml.h5 MIXED)
foreach(ranks 1 3)
  pumgen_add_simmodsuite_test(ball-quadratic.np${ranks} RANKS ${ranks} INPUT ball.smd
                              REFERENCE ball.puml.h5 TOLERANCE 1e-12 HIGHORDER
                              ARGS --mesh=quadratic)
  pumgen_add_simmodsuite_test(arc-partly.np${ranks} RANKS ${ranks} INPUT arc.smd
                              REFERENCE arc-partly.puml.h5 TOLERANCE 1e-12 MIXED HIGHORDER
                              ARGS --mesh=partly)
  # with three ranks, two have no cells
  pumgen_add_simmodsuite_test(tetrahedron-quadratic.np${ranks} RANKS ${ranks}
                              INPUT tetrahedron.smd REFERENCE tetrahedron.puml.h5
                              TOLERANCE 1e-12 HIGHORDER ARGS --mesh=quadratic)
endforeach()

# several parts of the mesh per rank, more than there are cells in the end
foreach(parts 2 9)
  pumgen_add_test(simmodsuite.arc-parts${parts}.np2 RANKS 2 SOURCE simmodsuite INPUT arc.smd
                  REFERENCE arc.puml.h5 TOLERANCE 1e-12 MIXED HIGHORDER ARGS --mesh=quadratic
                  ENVIRONMENT SIM_LICENSE_FILE=${PUMGEN_TEST_LICENSE} SIM_STANDIN_PARTS=${parts})
endforeach()

# the order of the calls, as nothing but SimModSuite itself could tell whether another one works
pumgen_add_simmodsuite_test(
  calls RANKS 1 INPUT ball.smd
  EXPECT_TEXTS
    "SimModel_start"
    "SimPartitionedMesh_start"
    "MS_init"
    "SimDiscrete_start"
    "GM_load"
    "GM_isValid"
    "MS_checkMeshIntersections"
    "MS_newMeshCase"
    "AttCase_associate mesh"
    "MS_processSimModelerMeshingAtts mesh"
    "PM_new"
    "SurfaceMesher_new"
    "SurfaceMesher_execute"
    "PM_setTotalNumParts"
    "VolumeMesher_new"
    "VolumeMesher_setEnforceSize 0"
    "VolumeMesher_execute"
    "AttCase_unassociate (for the meshers)"
    "AttCase_associate analysis"
    "AttCase_unassociate analysis"
    "MS_deleteMeshCase (for the meshers)"
    "MS_deleteMeshCase analysis"
    "M_release"
    "SimDiscrete_stop"
    "MS_exit"
    "SimPartitionedMesh_stop"
    "SimModel_stop")

# a mesh attributes file instead of the cases
foreach(ranks 1 3)
  pumgen_add_simmodsuite_test(xml.np${ranks} RANKS ${ranks} INPUT ball.smd
                              REFERENCE ball.puml.h5 TOLERANCE 1e-12 HIGHORDER
                              ARGS --xml=${PUMGEN_TEST_FIXTURES}/ball.xml)
endforeach()
pumgen_add_simmodsuite_test(
  xml-settings RANKS 1 INPUT tetrahedron.smd
  ARGS --xml=${PUMGEN_TEST_FIXTURES}/tetrahedron.xml --enforce-size=2
  EXPECT_TEXTS
    "AMA_addGEntity BC000000001 face 4"
    "AMA_addGEntity BC000000005 face 1"
    "AMA_addGEntity BC000000065 face 2"
    "AMA_addGEntity BC000000065 face 3"
    "MS_newMeshCase"
    "MS_setMeshSize model 1 100000"
    "MS_setMeshSize vertex 1 1 1000"
    "MS_setMeshSize vertex 2 1 1000"
    "MS_setMeshSize edge 4 1 500"
    "MS_setMeshSize edge 5 1 600"
    "MS_setMeshSize edge 6 1 600"
    "MS_setMeshSize face 1 1 20000"
    "MS_setMeshSize region 1 1 15000"
    "MS_setGlobalSizeGradationRate 0.3"
    "MS_setVolumeShapeMetric model 6"
    "MS_setSurfaceShapeMetric model 4"
    "MS_addCubeRefinement 700  (1 2 3) (4 5 6) (7 8 9) (10 11 12)"
    "MS_setMeshSizePropagation face 2 1500 1.25"
    "MS_setMeshSizePropagation face 3 1500 1.25"
    "MS_useDiscreteGeometryMesh face 4 1"
    "MS_setNoMesh face 3 1"
    "MS_setNoMesh region 1 1"
    "MS_setMeshOrder 2"
    "SurfaceMesher_setSmoothing 3"
    "SurfaceMesher_setSmoothType 0"
    "SurfaceMesher_setFaceRotationLimit 1.5"
    "SurfaceMesher_setSnapForDiscrete 1"
    "SurfaceMesher_execute"
    "VolumeMesher_setSmooth" # setSmoothLevel or, before version 2024, setSmoothing
    "VolumeMesher_setSmoothType 0"
    "VolumeMesher_setOptimization 0"
    "VolumeMesher_setEnforceSize 2"
    "VolumeMesher_execute")
# points outside of the refinement region, and in the two regions of the model
configure_file(fixtures/ball-velocity.xml.in ${CMAKE_CURRENT_BINARY_DIR}/ball-velocity.xml @ONLY)
pumgen_add_simmodsuite_test(
  xml-velocity RANKS 1 INPUT ball.smd ARGS --xml=${CMAKE_CURRENT_BINARY_DIR}/ball-velocity.xml
  EXPECT_TEXTS "Groups in the mesh: 0 (region 1), 1 (region 2)"
               "Groups in the easi file: 1 (region 1), 2 (region 2)"
               "MS_setMeshSize model 257 0 setCustomMeshSize" "size 1 0 0 is 1.79769e+308"
               "size 0 0 1 is 0.125" "size 0 0 -1 is 0.25")
# the group 0, which is given for the whole refinement region
file(READ ${CMAKE_CURRENT_BINARY_DIR}/ball-velocity.xml settings)
string(REPLACE "${PUMGEN_TEST_FIXTURES}/velocity-material" "${from0}/velocity-material" settings
               "${settings}")
string(REPLACE "frequency=" "bypassFindRegionAndUseGroup=\"0\" frequency=" settings "${settings}")
file(WRITE ${from0}/ball-velocity.xml "${settings}")
pumgen_add_simmodsuite_test(
  xml-velocity.group-0 RANKS 1 INPUT ball.smd ARGS --xml=${from0}/ball-velocity.xml
  EXPECT_TEXTS "bypass findRegion and use group = 0" "size 1 0 0 is 1.79769e+308"
               "size 0 0 1 is 0.125" "size 0 0 -1 is 0.125")

# the counts are computed independently from the reference
pumgen_add_simmodsuite_test(
  aspect-ratios.np3 RANKS 3 INPUT ball.smd ARGS --analyseAR
  EXPECT_TEXTS "AR max: 2.85457" "0.00, 2.00): 80" "2.00, 4.00): 36" "4.00, 6.00): 0")

# licenses: given on the command line, not to be found, and without all features
set(some_features geomsim_core,geomsim_discrete)
if(SIMMOD_RLM_LICENSE)
  pumgen_add_simmodsuite_test(license.features RANKS 1 INPUT tetrahedron.smd
                              ARGS --license-features=${some_features}
                              EXPECT_TEXTS "SimLicense_start ${some_features}\n")
  file(WRITE ${PUMGEN_TEST_OUTPUT}/incomplete.lic
       "LICENSE simmetrix geomsim_core 2026.0 permanent uncounted\n")
  pumgen_add_simmodsuite_test(
    license.incomplete RANKS 1 INPUT tetrahedron.smd
    ARGS --license=${PUMGEN_TEST_OUTPUT}/incomplete.lic
    EXPECT_ERROR
      "SimModSuite failed while taking the license: No license for feature geomsim_discrete")
else()
  pumgen_add_simmodsuite_test(
    license.features RANKS 1 INPUT tetrahedron.smd ARGS --license-features=${some_features}
    EXPECT_OUTPUT "license features are not used")
  pumgen_add_simmodsuite_test(
    license.of-license-manager RANKS 1 INPUT tetrahedron.smd ARGS --license=${PUMGEN_TEST_LICENSE}
    EXPECT_ERROR "SimModSuite failed while taking the license: Invalid license file")
endif()
pumgen_add_simmodsuite_test(license.missing RANKS 1 INPUT tetrahedron.smd ARGS --license=missing.lic
                            EXPECT_ERROR "The license file \"missing.lic\" cannot be read")
pumgen_add_simmodsuite_test(
  license.server RANKS 1 INPUT tetrahedron.smd ARGS --license=2700@server
  EXPECT_ERROR "two lines \"HOST server ANY 2700\" and \"ISV simmetrix\"")

# mistakes in the options and in the mesh attributes file
pumgen_add_simmodsuite_test(error.case RANKS 1 INPUT ball.smd ARGS --mesh=other
                            EXPECT_ERROR "The model has no case \"other\"")
pumgen_add_simmodsuite_test(error.extension RANKS 1 INPUT ball.puml.h5
                            EXPECT_ERROR "Unsupported model file")
function(pumgen_add_simmodsuite_xml_error name xml error)
  file(WRITE ${PUMGEN_TEST_OUTPUT}/${name}.xml "${xml}\n")
  pumgen_add_simmodsuite_test(error.xml-${name} RANKS 1 INPUT ball.smd
                              ARGS --xml=${PUMGEN_TEST_OUTPUT}/${name}.xml EXPECT_ERROR "${error}")
endfunction()
pumgen_add_simmodsuite_xml_error(face "<freeSurface>1,9</freeSurface>"
                                 "The model has no face with the tag 9")
pumgen_add_simmodsuite_xml_error(syntax "<freeSurface>1</absorbing>" "Unable to open or to parse")
pumgen_add_simmodsuite_xml_error(order "<elementOrder value=\"3\"/>"
                                 "elementOrder has to be 1 [(]linear[)] or 2 [(]quadratic[)]")

# models derived from the one with a single cell
function(pumgen_add_simmodsuite_model_error name line error)
  file(READ ${PUMGEN_TEST_FIXTURES}/tetrahedron.smd model)
  file(WRITE ${PUMGEN_TEST_OUTPUT}/${name}.smd "${model}${line}\n")
  pumgen_add_simmodsuite_test(error.${name} RANKS 1 INPUT ${PUMGEN_TEST_OUTPUT}/${name}.smd
                              EXPECT_ERROR "${error}")
endfunction()
pumgen_add_simmodsuite_model_error(invalid-model "invalid Face 2 has no edges"
                                   "Face 2 has no edges [(]code 17[)].*Input model is not valid")
pumgen_add_simmodsuite_model_error(
  intersection "intersection 1 4"
  "between face 1 at [(]0.333333, 0.333333, 0[)] and face 4 at.*1 Self-intersection")
pumgen_add_simmodsuite_model_error(boundary-name "boundary traction 2"
                                   "Unknown boundary condition \"traction\" of the face 2")
# as if it came from a newer version of SimModeler
file(WRITE ${PUMGEN_TEST_OUTPUT}/unreadable.smd "\n")
pumgen_add_simmodsuite_test(
  error.unreadable RANKS 1 INPUT ${PUMGEN_TEST_OUTPUT}/unreadable.smd
  EXPECT_ERROR
    "while loading the model: Unable to read.* [(]code 904[)].*SimModeler which is not newer than the SimModSuite")

# the Parasolid part of a model: beside it, with the name SimModeler gives it, or anywhere else
if(PARASOLID)
  configure_file(fixtures/tetrahedron.smd ${PUMGEN_TEST_OUTPUT}/native.smd COPYONLY)
  file(WRITE ${PUMGEN_TEST_OUTPUT}/native_nat.x_t "")
  pumgen_add_simmodsuite_test(
    parasolid.beside RANKS 1 INPUT ${PUMGEN_TEST_OUTPUT}/native.smd
    EXPECT_TEXTS "SimParasolid_start" "ParasolidNM_createFromFile" "native_nat.x_t"
                 "GM_load with native model" "SimParasolid_stop")
  pumgen_add_simmodsuite_test(
    parasolid.cad RANKS 1 INPUT tetrahedron.smd ARGS --cad=${PUMGEN_TEST_OUTPUT}/native_nat.x_t
    EXPECT_TEXTS "ParasolidNM_createFromFile" "native_nat.x_t" "GM_load with native model")
  pumgen_add_simmodsuite_test(
    parasolid.missing RANKS 1 INPUT tetrahedron.smd ARGS --cad=missing.x_t
    EXPECT_ERROR "The CAD file \"missing.x_t\" does not exist")
endif()
