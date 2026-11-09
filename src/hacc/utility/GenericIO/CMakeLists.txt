#####################################################################################################################
# Copyright(C) 2023-2026 IT4Innovations National Supercomputing Center, VSB - Technical University of Ostrava
#
# This program is free software : you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
#####################################################################################################################

# ------------------------------------------------------------------
# MPI
# ------------------------------------------------------------------
find_package(MPI REQUIRED)

set(INC
    .
    ../SZ/include
    ${BLOSC_INCLUDE_DIRS}
)

set(GENERICIO_LIB_SRC
    GenericIO.cxx
    GenericIO.h
    GenericFileIO.h
    CRC64.h
)

include_directories(${INC})

# ------------------------------------------------------------------
# STATIC IO LIB
# ------------------------------------------------------------------
add_library(genericio_lib_static STATIC
    ${GENERICIO_LIB_SRC}
  )

target_compile_definitions(genericio_lib_static PUBLIC -DGENERICIO_NO_MPI)

target_link_libraries(genericio_lib_static
  PUBLIC
    sz_lib
    MPI::MPI_CXX
  PRIVATE
    $<BUILD_INTERFACE:${BLOSC_LIBRARIES}>
  )

install (TARGETS genericio_lib_static 
    EXPORT space_converter_targets
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib
    RUNTIME DESTINATION bin
)

# ------------------------------------------------------------------
# PRINT
# ------------------------------------------------------------------
add_executable(genericio_print
    GenericIOPrint.cxx
  )

target_compile_definitions(genericio_print PUBLIC -DGENERICIO_NO_MPI)

target_link_libraries(genericio_print PUBLIC
  sz_lib
  genericio_lib_static
  MPI::MPI_CXX
  ${BLOSC_LIBRARIES}
  ${OpenMP_omp_LIBRARY}
  )

install (TARGETS genericio_print DESTINATION bin)

# ------------------------------------------------------------------
# MPI-ENABLED IO LIB + SYNTHETIC-DATASET WRITER (smoke tests)
# The GenericIO writer path is only compiled when MPI is enabled
# (GenericIO.cxx guards write() with #ifndef GENERICIO_NO_MPI), so the
# tests' gen_genericio tool links this MPI build of the library.
# ------------------------------------------------------------------
add_library(genericio_lib_mpi_static STATIC
    ${GENERICIO_LIB_SRC}
  )

target_link_libraries(genericio_lib_mpi_static
  PUBLIC
    sz_lib
    MPI::MPI_CXX
  PRIVATE
    $<BUILD_INTERFACE:${BLOSC_LIBRARIES}>
  )

add_executable(gen_genericio
    ${PROJECT_SOURCE_DIR}/tests/gen_genericio.cpp
  )

target_link_libraries(gen_genericio PUBLIC
  sz_lib
  genericio_lib_mpi_static
  MPI::MPI_CXX
  ${BLOSC_LIBRARIES}
  ${OpenMP_omp_LIBRARY}
  )

install (TARGETS gen_genericio DESTINATION bin)
