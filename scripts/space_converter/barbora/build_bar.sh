#!/bin/bash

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


# module use $PWD/easybuild_bar/modules/all/

# ml c-blosc/1.21.0-GCC-10.3.0
# ml tbb/2020.3-GCCcore-10.2.0
ml CMake/3.24.3-GCCcore-12.2.0
# ml Boost/1.81.0-GCC-12.2.0
ml intel/2022b

ROOT_DIR=${PWD}

lib_dir=${ROOT_DIR}/install
output=${ROOT_DIR}/install/space_converter_bar
src=${ROOT_DIR}/src

############DEPENDENCIES###############
# cd ${lib_dir}
# git-lfs clone -b blender-v4.5-release  https://projects.blender.org/blender/lib-linux_x64.git
#######################################

#rm -rf build/space_converter_bar
#-----------space_converter_bar--------------
mkdir -p ${ROOT_DIR}/build/space_converter_bar
cd ${ROOT_DIR}/build/space_converter_bar || exit 1

make_d="${src}/space-converter"

make_d="${make_d} -DTBB_INCLUDE_DIRS=$lib_dir/lib-linux_x64/tbb/include"
make_d="${make_d} -DOPENVDB_INCLUDE_DIRS=$lib_dir/lib-linux_x64/openvdb/include"
make_d="${make_d} -DOPENVDB_LIBRARIES=$lib_dir/lib-linux_x64/openvdb/lib/libopenvdb.so;$lib_dir/lib-linux_x64/tbb/lib/libtbb.so" #$lib_dir/lib-linux_x64/blosc/lib/libblosc.so.1

make_d="${make_d} -DWITH_HDF5=OFF"
make_d="${make_d} -DGADGET_READ_ID=OFF"

make_d="${make_d} -DWITH_OPENVDB=ON"

# cudaKDTree is compiled with nvcc (enable_language(CUDA)); turn it ON only with a
# CUDA module loaded (e.g. ml CUDA/12.6.0 on the qgpu partition).
make_d="${make_d} -DWITH_CUDAKDTREE=OFF"

make_d="${make_d} -DWITH_NANOFLANN=OFF"
make_d="${make_d} -DWITH_HACC=ON"

# Readers without external dependencies
make_d="${make_d} -DWITH_RAMSES=ON"
make_d="${make_d} -DWITH_BHAC=ON"
# Readers that need HDF5 (load an HDF5 module first, e.g. ml HDF5/1.14.6-gompi-2025b)
# make_d="${make_d} -DWITH_FIL=ON"
# make_d="${make_d} -DWITH_FIL_GRACE=ON"
# make_d="${make_d} -DWITH_IPIC3D=ON"
# Reader that needs VTK
# make_d="${make_d} -DWITH_PLUTO=ON"


#make_d="${make_d} -DCMAKE_BUILD_TYPE=Debug"
make_d="${make_d} -DCMAKE_BUILD_TYPE=RelWithDebInfo"
#make_d="${make_d} -DCMAKE_BUILD_TYPE=Release"
make_d="${make_d} -DCMAKE_INSTALL_PREFIX=${output}"

cmake ${make_d}
#make clean
make -j 24 install
