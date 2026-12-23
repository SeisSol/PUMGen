# SPDX-FileCopyrightText: 2021 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause

# Finds what reading the meshes of PUMI/APF (https://github.com/SCOREC/core) needs.
#
# Output:
#   APF_FOUND, APF_INCLUDE_DIR, APF_LIBRARIES

include(FindPackageHandleStandardArgs)

find_path(APF_INCLUDE_DIR apfMDS.h)

# static libraries, each of which comes before the ones it uses
set(APF_LIBRARIES)
set(APF_REQUIRED_LIBS)
foreach(library mds apf gmi pcu lion mth)
  string(TOUPPER "${library}_LIB" variable)
  find_library(${variable} ${library})
  mark_as_advanced(${variable})
  list(APPEND APF_REQUIRED_LIBS ${variable})
  list(APPEND APF_LIBRARIES "${${variable}}")
endforeach()

find_package_handle_standard_args(APF REQUIRED_VARS APF_INCLUDE_DIR ${APF_REQUIRED_LIBS})

mark_as_advanced(APF_INCLUDE_DIR)
