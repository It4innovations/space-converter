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

cmake_minimum_required(VERSION 3.20)

project (space_converter VERSION 2.0.1)

########################################################
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(WITH_MPI ON)
set(WITH_OPENMP ON)
set(WITH_NANOVDB ON)

option(WITH_OPENVDB  "Enable OPENVDB" ON)

option(WITH_HDF5  "Enable HDF5" OFF)
option(WITH_HACC  "Enable HACC" OFF)
option(WITH_IPIC3D  "Enable IPIC3D" OFF)
option(WITH_PLUTO  "Enable PLUTO" OFF)
option(WITH_RAMSES "Enable RAMSES" OFF)
option(WITH_BHAC "Enable BHAC" OFF)
option(WITH_FIL "Enable FIL (Carpet HDF5)" OFF)
option(WITH_FIL_GRACE "Enable FIL_GRACE (GRACE HDF5 volume output)" OFF)
option(WITH_VTK   "Enable VTK" OFF)

# option(GADGET_MAX_HSML  "Enable loading of limited values from gadget files" OFF)
set(GADGET_MAX_HSML  OFF)

option(GADGET_READ_ID  "Enable reading of ID" OFF)
option(GADGET_READ_ID64  "Enable reading of 64 bit ID" OFF)

option(WITH_NANOFLANN  "Enable NANOFLANN" OFF)
option(WITH_CUDAKDTREE "Enable cudaKDTree" OFF)

option(WITH_GPU_CUDA "Enable GPU CUDA" OFF)
option(WITH_CUDA_AWARE_MPI "Enable CUDA-aware MPI for RDMA GPU-direct transfers (requires UCX/RDMA-capable MPI)" OFF)
option(WITH_CUDA_MALLOCMANAGED "Enable CUDA unified memory (managed memory)" OFF)

option(WITH_GPU_HIP "Enable GPU HIP (AMD ROCm)" OFF)
option(WITH_HIP_AWARE_MPI "Enable GPU-aware MPI for direct device-buffer transfers (e.g. Cray MPICH with GTL on LUMI)" OFF)
option(WITH_HIP_MALLOCMANAGED "Enable HIP unified memory (managed memory)" OFF)
option(WITH_HIP_UNSAFE_FP_ATOMICS "Use hardware floating-point atomics on AMD GPUs (-munsafe-fp-atomics)" ON)

option(WITH_MERIC  "Enable MERIC" OFF)
########################################################

if(WITH_OPENMP)
  find_package(OpenMP)
  if(OPENMP_FOUND)
    if(WIN32)
        # On Windows, use LLVM OpenMP implementation
        string(APPEND CMAKE_C_FLAGS " /openmp:llvm ")
        string(APPEND CMAKE_CXX_FLAGS " /openmp:llvm /bigobj")
    else()
        string(APPEND CMAKE_C_FLAGS " ${OpenMP_C_FLAGS}")
        string(APPEND CMAKE_CXX_FLAGS " ${OpenMP_CXX_FLAGS}")
    endif()
    
    string(APPEND CMAKE_EXE_LINKER_FLAGS " ${OpenMP_LINKER_FLAGS}")
    string(APPEND CMAKE_MODULE_LINKER_FLAGS " ${OpenMP_LINKER_FLAGS}")

  else()
    set(WITH_OPENMP OFF)
  endif()
endif()

if(WITH_MERIC)   
    set(MERIC_INCLUDE_DIRS "" CACHE PATH "")
    set(MERIC_LIBRARIES "" CACHE FILEPATH "")
endif()

if(WITH_OPENVDB)   
    set(OPENVDB_INCLUDE_DIRS "" CACHE PATH "")
    set(OPENVDB_LIBRARIES "" CACHE FILEPATH "")
    set(OPENVDB_LIBRARIES_DEBUG "" CACHE FILEPATH "")
    set(WITH_TBB ON)
else()
    set(OPENVDB_INCLUDE_DIRS "")
    set(NANOVDB_INCLUDE_DIRS "${PROJECT_SOURCE_DIR}/submodules/openvdb/nanovdb")

    set(WITH_TBB OFF)
endif()

if(WITH_PLUTO)
    # PLUTO requires VTK (set before the VTK lookup below)
    set(WITH_VTK ON)
endif()

if(WITH_VTK)
    # A manual VTK can be supplied with -DVTK_INCLUDE_DIRS=... -DVTK_LIBRARIES=...
    # (e.g. the VTK bundled inside a ParaView installation, which ships the
    # libraries and headers but no standalone vtk-config.cmake).
    if(NOT VTK_LIBRARIES)
        # If you know exactly which modules you need, list them here (recommended).
        find_package(VTK REQUIRED COMPONENTS
            CommonCore
            CommonDataModel
            IOCore
            IOLegacy
            IOXML
            IOXMLParser
            IOParallelXML
        )
        # vtk-config.cmake declares option(BUILD_SHARED_LIBS ON); keep the
        # project's own libraries static
        set(BUILD_SHARED_LIBS OFF)
    else()
        message(STATUS "Using manually specified VTK: ${VTK_LIBRARIES}")
    endif()
endif()

if(WITH_MPI)
    find_package(MPI)
    if(NOT MPI_FOUND)
      set(WITH_MPI OFF)
    endif()

    set(MPI_CUSTOM_LIBRARIES "" CACHE FILEPATH "")
endif()

if(WITH_TBB)
  set(TBB_INCLUDE_DIRS "" CACHE PATH "")
  set(TBB_LIBRARIES "" CACHE FILEPATH "")
  set(TBB_LIBRARIES_DEBUG "" CACHE FILEPATH "")
endif()

if(WITH_NANOVDB)   
    set(NANOVDB_INCLUDE_DIRS "" CACHE PATH "")
endif()

if(WITH_GPU_CUDA OR WITH_CUDAKDTREE)
    # ==================================================================
    # configure and enable cuda
    # ==================================================================
    if (CMAKE_CUDA_ARCHITECTURES)
        # set on the cmdline
        set (CUKD_INIT_ARCHS "${CMAKE_CUDA_ARCHITECTURES}")
    elseif (${CMAKE_VERSION} VERSION_LESS 3.24)
        set (CUKD_INIT_ARCHS "70;80")
    else()
        set (CUKD_INIT_ARCHS "all-major")
    endif()
    set(CUKD_CUDA_ARCHITECTURES "${CUKD_INIT_ARCHS}"
        CACHE STRING "CUDA Arch(s) to build against")
    set(CMAKE_CUDA_ARCHITECTURES ${CUKD_CUDA_ARCHITECTURES})
    
    enable_language(CUDA)
endif()

if(WITH_GPU_HIP)
    # ==================================================================
    # configure and enable HIP (AMD ROCm)
    # ==================================================================
    if(WITH_GPU_CUDA)
        message(FATAL_ERROR "WITH_GPU_HIP and WITH_GPU_CUDA are mutually exclusive")
    endif()

    # gfx90a = AMD MI250X (LUMI-G)
    if(NOT CMAKE_HIP_ARCHITECTURES)
        set(CMAKE_HIP_ARCHITECTURES gfx90a)
    endif()

    enable_language(HIP)

    # Without -munsafe-fp-atomics, float/double atomicAdd is compiled to a compare-and-swap loop on
    # gfx90a (MI250X). Under high contention (e.g. dense SPH deposition of a densely populated grid)
    # this makes the GPU voxelization ~25x slower. The hardware atomics require coarse-grained device
    # memory (hipMalloc), so they are not enabled together with managed memory.
    if(WITH_HIP_UNSAFE_FP_ATOMICS AND NOT WITH_HIP_MALLOCMANAGED)
        add_compile_options($<$<COMPILE_LANGUAGE:HIP>:-munsafe-fp-atomics>)
    elseif(WITH_HIP_UNSAFE_FP_ATOMICS)
        message(STATUS "WITH_HIP_UNSAFE_FP_ATOMICS ignored: not compatible with WITH_HIP_MALLOCMANAGED")
    endif()

    # hip::host carries the HIP include dirs and libamdhip64 for plain C++ TUs;
    # hipCUB/rocPRIM/rocThrust are header-only and live in the same ROCm prefix.
    find_package(hip REQUIRED CONFIG HINTS "$ENV{ROCM_PATH}/lib/cmake/hip")
endif()

if(WITH_HACC)
    set(BUILD_SHARED OFF)
    set(BUILD_TESTS OFF)
    set(BUILD_TESTS OFF)
    set(BUILD_BENCHMARKS OFF)
    set(BUILD_FUZZERS OFF)

    add_subdirectory(submodules/c-blosc)

    set(BLOSC_INCLUDE_DIRS "${PROJECT_SOURCE_DIR}/submodules/c-blosc/include")
    set(BLOSC_LIBRARIES blosc_static)
    
    # Set zlib and zstd include directories for SZ library
    set(ZLIB_INCLUDE_DIRS "${PROJECT_SOURCE_DIR}/submodules/c-blosc/internal-complibs/zlib-1.3.1")
    set(ZSTD_INCLUDE_DIRS "${PROJECT_SOURCE_DIR}/submodules/c-blosc/internal-complibs/zstd-1.5.6")
endif()

if(WITH_IPIC3D)
    # IPIC3D requires HDF5
    set(WITH_HDF5 ON)
endif()

if(WITH_FIL)
    # FIL (Carpet HDF5) requires HDF5
    set(WITH_HDF5 ON)
endif()

if(WITH_FIL_GRACE)
    # FIL_GRACE (GRACE HDF5 volume output) requires HDF5
    set(WITH_HDF5 ON)
endif()

if(WITH_HDF5)
    find_package(HDF5 REQUIRED COMPONENTS C)
    if(HDF5_FOUND)
        set(HDF5_INCLUDE_DIRS ${HDF5_INCLUDE_DIRS})
        set(HDF5_LIBRARIES ${HDF5_LIBRARIES})
    endif()
endif()

########################################################
add_subdirectory(src)
########################################################

# Smoke tests (registered with CTest, never run at build time). The test
# driver launches MPI jobs itself, so run ctest FROM A COMPUTE NODE, e.g.:
#   srun --jobid=<JOBID> --overlap -N1 -n1 -c16 ctest --test-dir build/... -V
option(SPACE_CONVERTER_TESTS "Register the smoke tests with CTest" ON)
if(SPACE_CONVERTER_TESTS)
    enable_testing()
    add_test(NAME smoke_tests
             COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_smoke_tests.sh)
    set_tests_properties(smoke_tests PROPERTIES
        ENVIRONMENT "SC_BIN=$<TARGET_FILE:space_converter>"
        TIMEOUT 900)
endif()
########################################################

# ==================================================================
# CMake Package Configuration for find_package() support
# ==================================================================
include(CMakePackageConfigHelpers)
include(GNUInstallDirs)

# Set the installation directory for CMake files
set(SPACE_CONVERTER_CMAKE_DIR ${CMAKE_INSTALL_LIBDIR}/cmake/space_converter)

# Install export targets file
install(EXPORT space_converter_targets
    FILE space_converterTargets.cmake
    NAMESPACE space_converter::
    DESTINATION ${SPACE_CONVERTER_CMAKE_DIR}
)

# Generate the config file that contains the exports
configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/space_converterConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/space_converterConfig.cmake"
    INSTALL_DESTINATION ${SPACE_CONVERTER_CMAKE_DIR}
)

# Generate the version file for the config file
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/space_converterConfigVersion.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY AnyNewerVersion
)

# Install the generated config and version files
install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/space_converterConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/space_converterConfigVersion.cmake"
    DESTINATION ${SPACE_CONVERTER_CMAKE_DIR}
)
