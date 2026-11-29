#   Copyright (C) 2005-2026
#   CISM contributors - see AUTHORS file for list of contributors
#
#   This file is part of CISM.
#   SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
#
#   Licensed under the Apache License, Version 2.0, with LLVM exceptions
#   (the "License"); you may not use this file except in compliance with
#   the License. A copy of the License is in the file LICENSE in the main
#   CISM directory; the Apache License is also available at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
#   Unless required by applicable law or agreed to in writing, software
#   distributed under the License is distributed on an "AS IS" BASIS,
#   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
#   See the License for the specific language governing permissions and
#   limitations under the License.

# cism_driver and CISM front-end build

# Need mod files from glimmer
include_directories (${CISM_BINARY_DIR}/include  ${PYTHON_INC_DIR})

link_directories (${CISM_HDF5_LIB_DIR} ${PYTHON_LIB_DIR} )

# eismint_forcing.F90 is built into the glimmercismfortran library (see the top-level CMakeLists.txt).
# These are local source files needed to make the cism_driver executable and CISM front-end
add_executable(cism_driver cism_driver.F90 cism_front_end.F90 gcm_cism_interface.F90
               gcm_to_cism_glint.F90)

#SET(CMAKE_FIND_LIBRARY_SUFFIXES ".a")
IF (CISM_STATIC_LINKING)
  SET_TARGET_PROPERTIES(cism_driver PROPERTIES LINK_SEARCH_START_STATIC 1)
  SET_TARGET_PROPERTIES(cism_driver PROPERTIES LINK_SEARCH_END_STATIC 1)
ENDIF()

IF (CISM_FORCE_FORTRAN_LINKER)
  SET_PROPERTY(TARGET cism_driver PROPERTY LINKER_LANGUAGE Fortran)
ENDIF()

MESSAGE("CISM_HDF5_LIBS: " ${CISM_HDF5_LIBS})

# Executable depends on several glimmer libraries,
# and potentially an f90main.o file (on jaguar with PGI at least)

target_link_libraries(cism_driver
    ${CISM_FMAIN}
    glimmercismfortran
    ${PYTHON_LIBS}
    ${CISM_NETCDF_LIBS}
    ${CISM_HDF5_LIBS}
    ${CISM_MPI_LIBS}
    ${CISM_IMPLICIT_LINK_LIBS}
    ${CISM_EXTRA_LIBS}
    ${CISM_GPTL_LIB}
)

# Helpful(?) message near end of configuration step
MESSAGE("")
MESSAGE("   Executable cism_driver should appear in dir: build_dir/cism_driver")
MESSAGE("")
