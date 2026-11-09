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

ml purge

# same modules as build_leo.sh
ml openmpi
ml cuda/12.2
ml gcc/12.2.0

ROOT_DIR=${PWD}

# NChilada data directory (can also be set from the environment)
cosmo25_nc_path=${cosmo25_nc_path:-}
if [ -z "${cosmo25_nc_path}" ]; then
    echo "run_leo.sh: set cosmo25_nc_path to the NChilada data directory" >&2
    exit 1
fi

echo "===================RUN"

lib_dir=${ROOT_DIR}/install
install=${ROOT_DIR}/install/space_converter
src=${ROOT_DIR}/src
data=${ROOT_DIR}/data
out=${ROOT_DIR}/out
mkdir -p ${out}

# OpenVDB/TBB from the Blender lib-linux_x64 package used by build_leo.sh
export LD_LIBRARY_PATH=${LD_LIBRARY_PATH}:${lib_dir}/lib-linux_x64/openvdb/lib:${lib_dir}/lib-linux_x64/tbb/lib

srun -u ${install}/bin/space_converter --data-type CHANGA_NCHILADA --nc-dir ${cosmo25_nc_path} --output-path ${out} --grid-dim 1000 --port 5000

