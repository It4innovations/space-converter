# Space Converter v2 user guide

**Document purpose:** user guide for installing and using SpaceConverter and the BSPACE Blender add-on (local, remote and batch workflows).
**Version:** 2.0.1 · Back to the [documentation index](index.md)

This guide is assembled from the project wiki (https://github.com/It4innovations/space-converter/wiki), pages in the order of the wiki sidebar. Installation and building are covered in the Installation sections; developer documentation is in the `docs/` folder of the repository.


---

## Space Converter

**SpaceConverter** turns astrophysical and cosmological simulation output into volumetric OpenVDB/NanoVDB grids that Blender and the Cycles renderer can display. It runs on anything from a laptop to many HPC nodes, either as a batch converter that writes files or as a TCP server that the **BSPACE** Blender add-on drives interactively.

### Key Features

- **Particle and grid input.** Readers for OpenGADGET3 (GADGET), ChaNGa (Tipsy and NChilada), HACC (GenericIO and binary), iPIC3D (HDF5), PLUTO (VTK), RAMSES (AMR, particles and sinks), BHAC, the Einstein Toolkit (Carpet HDF5) and GRACE. See [Supported Data Formats](https://github.com/It4innovations/space-converter/wiki/Supported-Data-Formats).
- **Particle-to-voxel conversion.** Sparse grids, or dense grids deposited with cubic, quintic or Wendland C2–C8 SPH kernels and several density normalizations. Per-particle radii can come from the data, a constant, or a k-nearest-neighbour search.
- **OpenVDB, NanoVDB and more.** Output as OpenVDB or NanoVDB, plus raw/VTK dense grids and raw/VDB-points/VTK particle exports.
- **Parallel.** MPI across nodes and OpenMP within a node, with optional NVIDIA (CUDA) and AMD (HIP) GPU acceleration, including GPU-aware MPI.
- **Interactive workflow in Blender.** The BSPACE add-on connects to a running converter, lists the particle types and data blocks, and imports the extracted volume with a ready-made material. In remote mode the grid goes straight to the **CyclesPhi** renderer on the cluster instead.
- **Animation.** Ranges of snapshots, one MPI rank per frame, written as separate files or merged.

### Getting Started

1. Build SpaceConverter: [Installation Guide](https://github.com/It4innovations/space-converter/wiki/Installation-Guide).
2. Check which data types and options you need: [Supported Data Formats](https://github.com/It4innovations/space-converter/wiki/Supported-Data-Formats) and [How to Use SpaceConverter](https://github.com/It4innovations/space-converter/wiki/How-to-Use-SpaceConverter).
3. Install the Blender add-on: [How to Use BSPACE](https://github.com/It4innovations/space-converter/wiki/How-to-Use-BSPACE-Add‐on).
4. Pick a workflow: [Local Mode](https://github.com/It4innovations/space-converter/wiki/Local-Mode) (render in Blender on your PC) or [Remote Mode](https://github.com/It4innovations/space-converter/wiki/Remote-Mode) (render with CyclesPhi on the cluster).

Developer documentation (architecture, protocol, test plans) is in the [docs/](https://github.com/It4innovations/space-converter/tree/main/docs) folder of the repository; see also the [Developer Guide](https://github.com/It4innovations/space-converter/wiki/Developer-Guide).

---

### License

SpaceConverter and the BSPACE add-on are released under the GNU General Public License, version 3 or later (GPL-3.0-or-later). Third-party components (OpenVDB/NanoVDB, c-blosc, nanoflann, cudaKDTree, GenericIO, SZ and others) keep their own licenses; see the [README](https://github.com/It4innovations/space-converter#license).

### References

- [Visualizing the Cosmos: Bridging Astrophysical Simulations with Volume Rendering](https://doi.org/10.2312/visgap.20261003). VisGap 2026.
- [SpaceConverter: Scientific Simulation Visualization Gallery](https://doi.org/10.5281/zenodo.23394314) [Video recording]. Zenodo, 2026.
- [Redesign of astrophysical codes for exascale computing: the SPACE experience](https://doi.org/10.1117/12.3020361) (2024). Proc. SPIE 13101, Software and Cyberinfrastructure for Astronomy VIII, 131010X.

---

## Installation Guide

SpaceConverter is a C++17 MPI application built with CMake. It needs:

- CMake 3.20 or newer and a C++17 compiler (GCC, Clang or MSVC)
- MPI (OpenMPI, MPICH, Cray MPICH, Intel MPI or Microsoft MPI) and OpenMP
- OpenVDB with TBB, Boost and Blosc. The easiest source is the set of precompiled libraries that Blender uses (`lib-linux_x64`, `lib-macos_arm64`, `lib-windows_x64`); NanoVDB and c-blosc are included as submodules.
- Optional, per reader or feature: HDF5 (iPIC3D, FIL, FIL_GRACE), VTK (PLUTO), CUDA or ROCm/HIP (GPU acceleration).

Instructions per operating system:

- [Linux Installation](https://github.com/It4innovations/space-converter/wiki/Linux-Installation) (workstations and HPC clusters)
- [macOS Installation](https://github.com/It4innovations/space-converter/wiki/MacOS-Installation) (Apple Silicon)
- [Windows Installation](https://github.com/It4innovations/space-converter/wiki/Windows-Installation)

The repository also contains build and run scripts for the clusters the code is used on, in [`scripts/space_converter/`](https://github.com/It4innovations/space-converter/tree/main/scripts/space_converter): Karolina and Barbora (IT4Innovations), LUMI, Leonardo, Polaris and Aurora, plus macOS. They are good starting points for a new system.


---

## Linux Installation

These steps build SpaceConverter on a Linux workstation or an HPC cluster. They follow [`scripts/space_converter/karolina/build_kar.sh`](https://github.com/It4innovations/space-converter/blob/main/scripts/space_converter/karolina/build_kar.sh); the same folder has scripts for Barbora, LUMI, Leonardo, Polaris, Aurora and an ARM system (`cs`).

### 1. Directory layout

The scripts expect one workspace folder with `src`, `build`, `install`, `data` and `out`:

```bash
mkdir -p ~/space_converter && cd ~/space_converter
mkdir -p src build install data out
```

The build and run scripts work from the current directory, or from the folder in the `SPACE_ROOT` environment variable if it is set.

### 2. Get the source

Clone the repository with its submodules (OpenVDB/NanoVDB, c-blosc, nanoflann, cudaKDTree, braas-hpc-renderengine):

```bash
cd ~/space_converter/src
git clone --recursive https://github.com/It4innovations/space-converter.git
```

In an existing clone, run `git submodule update --init --recursive`.

### 3. Prerequisites

- CMake 3.20 or newer
- GCC or Clang with C++17 and OpenMP
- MPI (OpenMPI, MPICH, Cray MPICH, Intel MPI)
- OpenVDB with TBB and Boost: the precompiled Blender libraries below, or your own OpenVDB build
- Optional: HDF5 (iPIC3D, FIL, FIL_GRACE readers), VTK (PLUTO reader), CUDA (NVIDIA GPUs) or ROCm (AMD GPUs)

On a cluster load them as modules, for example on Karolina:

```bash
ml CMake/3.24.3-GCCcore-12.2.0
ml GCC/12.2.0
ml OpenMPI/4.1.6-NVHPC-24.1-CUDA-12.4.0
```

#### Blender libraries (OpenVDB, TBB, Boost)

```bash
cd ~/space_converter/install
git lfs clone -b blender-v4.5-release https://projects.blender.org/blender/lib-linux_x64.git
```

This needs [Git LFS](https://git-lfs.com). Set `OPENVDB_VERSION` below to the major version of the OpenVDB in these libraries (12 for the Blender 4.5 libraries; see `openvdb/include/openvdb/version.h`).

### 4. Configure

```bash
cd ~/space_converter
ROOT_DIR=${PWD}
lib_dir=${ROOT_DIR}/install
CYCLES_DIR_LIB=${lib_dir}/lib-linux_x64
output=${ROOT_DIR}/install/space_converter

mkdir -p ${ROOT_DIR}/build/space_converter
cd ${ROOT_DIR}/build/space_converter

cmake ${ROOT_DIR}/src/space-converter \
    -DTBB_INCLUDE_DIRS=${CYCLES_DIR_LIB}/tbb/include \
    -DOPENVDB_INCLUDE_DIRS=${CYCLES_DIR_LIB}/openvdb/include \
    "-DOPENVDB_LIBRARIES=${CYCLES_DIR_LIB}/openvdb/lib/libopenvdb.so;${CYCLES_DIR_LIB}/tbb/lib/libtbb.so" \
    -DOPENVDB_VERSION=12 \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX=${output}
```

Add the options for the readers and features you need, for example:

- `-DWITH_HACC=ON -DWITH_RAMSES=ON -DWITH_BHAC=ON`
- `-DWITH_IPIC3D=ON -DWITH_FIL=ON -DWITH_FIL_GRACE=ON` (need HDF5, e.g. `ml HDF5`)
- `-DWITH_PLUTO=ON` (needs VTK)
- `-DWITH_NANOFLANN=ON` (CPU k-NN radii, `--calc-radius-neigh`)
- `-DGADGET_READ_ID=ON` (read GADGET particle IDs)

GPU builds:

| Hardware | Options |
|---|---|
| NVIDIA | `-DWITH_GPU_CUDA=ON` (and `-DWITH_CUDAKDTREE=ON` for GPU k-NN; `-DWITH_CUDA_AWARE_MPI=ON` with a CUDA-aware MPI) |
| AMD | `-DWITH_GPU_HIP=ON` (and `-DWITH_HIP_AWARE_MPI=ON` with a GPU-aware MPI such as Cray MPICH with GTL); see `scripts/space_converter/lumi/build_lumi.sh` |

The full list of options is in the [Developer Guide](https://github.com/It4innovations/space-converter/wiki/Developer-Guide#building-with-optional-features) and [Supported Data Formats](https://github.com/It4innovations/space-converter/wiki/Supported-Data-Formats).

### 5. Build and install

```bash
make -j 32 install
```

`${output}/bin` then contains `space_converter` and the tools `nano2vdb`, `vdb2nano`, `nano2float3`, `vdb_merge`, `vdb2histo` and `vdb2png`.

### 6. Run

The OpenVDB and TBB libraries must be on the library path:

```bash
export LD_LIBRARY_PATH=${CYCLES_DIR_LIB}/openvdb/lib:${CYCLES_DIR_LIB}/tbb/lib:$LD_LIBRARY_PATH
mpirun -n 4 ${output}/bin/space_converter -h
```

Continue with [How to Use SpaceConverter](https://github.com/It4innovations/space-converter/wiki/How-to-Use-SpaceConverter).

### Notes

- `CMAKE_BUILD_TYPE=RelWithDebInfo` keeps debug symbols at almost the same speed; `Debug` for development.
- Delete the build folder before re-configuring with different libraries.
- `ctest` in the build folder runs the smoke tests (`SPACE_CONVERTER_TESTS=ON`); on a cluster run it on a compute node.


---

## macOS Installation

These steps build SpaceConverter on macOS with Apple Silicon and Apple Clang. They follow [`scripts/space_converter/macos/build.sh`](https://github.com/It4innovations/space-converter/blob/main/scripts/space_converter/macos/build.sh) and [`run.sh`](https://github.com/It4innovations/space-converter/blob/main/scripts/space_converter/macos/run.sh).

### 1. Directory layout and source

```bash
mkdir -p ~/space_converter && cd ~/space_converter
mkdir -p src build install data out
cd src
git clone --recursive https://github.com/It4innovations/space-converter.git
```

### 2. Prerequisites

Install the tools with [Homebrew](https://brew.sh):

```bash
/bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
brew install cmake open-mpi git git-lfs libomp
```

Apple Clang has no OpenMP runtime of its own; `libomp` from Homebrew provides it (keg-only, in `$(brew --prefix libomp)`). The `libomp` builds from [mac.r-project.org/openmp](https://mac.r-project.org/openmp) work as well: unpack the release that matches your Xcode Clang and point `OMP` below to its `usr/local` directory.

#### Blender libraries (OpenVDB, TBB)

```bash
cd ~/space_converter/install
git lfs clone -b blender-v4.5-release https://projects.blender.org/blender/lib-macos_arm64.git
```

Any recent set of Blender libraries works (OpenVDB 12 for Blender 4.5, OpenVDB 13 for Blender 5.x).

#### Optional: HDF5 and VTK

The iPIC3D, FIL and FIL_GRACE readers need HDF5, the PLUTO reader needs VTK (modules CommonCore, CommonDataModel, IOLegacy, IOXML, IOParallelXML):

```bash
brew install hdf5 vtk
```

Both can also be built from source into any prefix, e.g. HDF5 with `./configure --prefix=<prefix> --disable-fortran` (this also installs `h5cc`, which the smoke tests use) and a VTK with only the modules above enabled.

### 3. Configure

```bash
cd ~/space_converter
ROOT_DIR=${PWD}
lib_dir=${ROOT_DIR}/install
CYCLES_DIR_LIB=${lib_dir}/lib-macos_arm64
OMP=$(brew --prefix libomp)
output=${ROOT_DIR}/install/space_converter_macos

mkdir -p ${ROOT_DIR}/build/space_converter_macos
cd ${ROOT_DIR}/build/space_converter_macos

cmake ${ROOT_DIR}/src/space-converter \
    -DCMAKE_C_FLAGS="-Xclang -fopenmp" \
    -DCMAKE_CXX_FLAGS="-Xclang -fopenmp" \
    -DOpenMP_C_FLAGS="-I${OMP}/include" \
    -DOpenMP_CXX_FLAGS="-I${OMP}/include" \
    -DOpenMP_C_LIB_NAMES="omp" \
    -DOpenMP_CXX_LIB_NAMES="omp" \
    -DOpenMP_omp_LIBRARY="${OMP}/lib/libomp.dylib" \
    -DTBB_INCLUDE_DIRS=${CYCLES_DIR_LIB}/tbb/include \
    -DOPENVDB_INCLUDE_DIRS=${CYCLES_DIR_LIB}/openvdb/include \
    "-DOPENVDB_LIBRARIES=${CYCLES_DIR_LIB}/openvdb/lib/libopenvdb.dylib;${CYCLES_DIR_LIB}/tbb/lib/libtbb.dylib" \
    -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DCMAKE_INSTALL_PREFIX=${output}
```

The `OpenMP_*` and `-Xclang -fopenmp` flags make Apple Clang use the external `libomp`. Homebrew LLVM (`brew install llvm`, configure with `CC=$(brew --prefix llvm)/bin/clang CXX=$(brew --prefix llvm)/bin/clang++` and without these flags) has OpenMP built in and works too.

Optional readers are enabled as on Linux (see [Linux Installation](https://github.com/It4innovations/space-converter/wiki/Linux-Installation#4-configure)), for example:

```bash
    -DWITH_HACC=ON -DWITH_RAMSES=ON -DWITH_BHAC=ON -DWITH_NANOFLANN=ON \
    -DWITH_IPIC3D=ON -DWITH_FIL=ON -DWITH_FIL_GRACE=ON -DHDF5_ROOT=$(brew --prefix hdf5) \
    -DWITH_PLUTO=ON -DVTK_DIR=$(brew --prefix vtk)/lib/cmake/vtk-<version>
```

GPU acceleration is not available on macOS.

### 4. Build and install

```bash
make -j 8 install
```

`${output}/bin` then contains `space_converter` and the tools `nano2vdb`, `vdb2nano`, `nano2float3`, `vdb_merge`, `vdb2histo` and `vdb2png` (plus `genericio_print` with `WITH_HACC`).

### 5. Run

The binary has no run path to the Blender libraries, so set `DYLD_LIBRARY_PATH` (add the HDF5 and VTK `lib` directories if they are not in a standard location):

```bash
export DYLD_LIBRARY_PATH=${CYCLES_DIR_LIB}/openvdb/lib:${CYCLES_DIR_LIB}/tbb/lib:${OMP}/lib:$DYLD_LIBRARY_PATH
mpirun -n 4 ${output}/bin/space_converter -h
```

Continue with [How to Use SpaceConverter](https://github.com/It4innovations/space-converter/wiki/How-to-Use-SpaceConverter).

### 6. Test (optional)

The smoke tests ([`tests/README.md`](https://github.com/It4innovations/space-converter/blob/main/tests/README.md)) run on macOS with `mpirun` from Homebrew. System Integrity Protection removes `DYLD_LIBRARY_PATH` when `/bin/bash` starts, so pass the library path as `SC_DYLD_LIBRARY_PATH`:

```bash
cd ${ROOT_DIR}/src/space-converter
SC_BIN=${output}/bin/space_converter \
SC_DYLD_LIBRARY_PATH=${CYCLES_DIR_LIB}/openvdb/lib:${CYCLES_DIR_LIB}/tbb/lib:${OMP}/lib \
SC_OUT=${ROOT_DIR}/out/tests \
    bash tests/run_smoke_tests.sh
```

The HDF5 readers are tested only when `h5cc` is in `PATH`.

### Notes

- If OpenMP fails to link, check the `libomp` path and the `OpenMP_*` variables.
- The macOS script in the repository takes the Blender libraries from a CyclesPhi checkout (`src/cyclesphi/lib/macos_arm64`); any set of Blender libraries works.
- If `space_converter` stops with `Library not loaded: @rpath/libopenvdb.dylib`, `DYLD_LIBRARY_PATH` is not set (or was removed by a `/bin/bash` or `/bin/sh` script).


---

## Windows Installation

These steps build SpaceConverter on Windows with Visual Studio, CMake, Microsoft MPI and the precompiled Blender libraries, optionally with CUDA (NVIDIA GPUs), HDF5 and VTK. The repository has no Windows build script; the commands below are the manual equivalent of the Linux build.

### 1. Directory layout and source

In a **x64 Native Tools Command Prompt for VS**:

```bat
mkdir %USERPROFILE%\space_converter
cd /d %USERPROFILE%\space_converter
mkdir src build install data out
cd src
git clone --recursive https://github.com/It4innovations/space-converter.git
```

Use a path without spaces (avoid `C:\Program Files`).

### 2. Prerequisites

- [CMake](https://cmake.org/) 3.20 or newer
- [Visual Studio 2019 or newer](https://visualstudio.microsoft.com/) with the C++ workload (OpenMP comes from MSVC's LLVM OpenMP runtime, `/openmp:llvm`)
- [Git](https://git-scm.com/) with [Git LFS](https://git-lfs.com)
- Microsoft MPI
- Optional: the [CUDA Toolkit](https://developer.nvidia.com/cuda-downloads) for NVIDIA GPUs (install it after Visual Studio, so that its Visual Studio integration is installed too)

#### Microsoft MPI

1. Download both the runtime (`msmpisetup.exe`) and the SDK (`msmpisdk.msi`) from the [Microsoft MPI page](https://learn.microsoft.com/en-us/message-passing-interface/microsoft-mpi).
2. Install both.
3. Check the installation in a new Command Prompt: `mpiexec -help` prints the usage.

#### Blender libraries (OpenVDB, TBB)

```bat
cd /d %USERPROFILE%\space_converter\install
git lfs clone -b blender-v4.5-release https://projects.blender.org/blender/lib-windows_x64.git
```

Any recent set of Blender libraries works (OpenVDB 12 for Blender 4.5, OpenVDB 13 for Blender 5.x).

#### Optional: HDF5 and VTK

- **HDF5** (iPIC3D, FIL and FIL_GRACE readers): the binary package from [The HDF Group](https://www.hdfgroup.org/download-hdf5/) (e.g. `HDF5-1.14.x-win64`), unpacked to a path without spaces.
- **VTK** (PLUTO reader): a **Release** build of VTK with the modules CommonCore, CommonDataModel, IOLegacy, IOXML and IOParallelXML. A Debug VTK (library names ending in `d`, e.g. `vtkCommonCore-9.6d.lib`) cannot be used for a Release build of SpaceConverter. A minimal VTK build:

```bat
cmake -S <vtk-source> -B <vtk-build> -DBUILD_SHARED_LIBS=ON -DVTK_BUILD_TESTING=OFF -DVTK_WRAP_PYTHON=OFF ^
    -DVTK_GROUP_ENABLE_StandAlone=DONT_WANT -DVTK_GROUP_ENABLE_Rendering=NO -DVTK_GROUP_ENABLE_Imaging=DONT_WANT ^
    -DVTK_GROUP_ENABLE_Views=NO -DVTK_GROUP_ENABLE_Web=NO -DVTK_GROUP_ENABLE_Qt=NO -DVTK_GROUP_ENABLE_MPI=NO ^
    -DVTK_MODULE_ENABLE_VTK_CommonCore=YES -DVTK_MODULE_ENABLE_VTK_CommonDataModel=YES ^
    -DVTK_MODULE_ENABLE_VTK_IOLegacy=YES -DVTK_MODULE_ENABLE_VTK_IOXML=YES -DVTK_MODULE_ENABLE_VTK_IOParallelXML=YES ^
    -DCMAKE_INSTALL_PREFIX=<vtk-install>
cmake --build <vtk-build> --config Release -j 8
cmake --install <vtk-build> --config Release
```

### 3. Configure

```bat
cd /d %USERPROFILE%\space_converter
set ROOT_DIR=%CD%
set lib_dir=%ROOT_DIR%\install
set CYCLES_DIR_LIB=%lib_dir%\lib-windows_x64
set output=%ROOT_DIR%\install\space_converter

if not exist %ROOT_DIR%\build\space_converter mkdir %ROOT_DIR%\build\space_converter
cd /d %ROOT_DIR%\build\space_converter

cmake %ROOT_DIR%\src\space-converter ^
    -DTBB_INCLUDE_DIRS=%CYCLES_DIR_LIB%\tbb\include ^
    -DOPENVDB_INCLUDE_DIRS=%CYCLES_DIR_LIB%\openvdb\include ^
    -DOPENVDB_LIBRARIES=%CYCLES_DIR_LIB%\openvdb\lib\openvdb.lib ^
    "-DTBB_LIBRARIES=%CYCLES_DIR_LIB%\tbb\lib\tbb.lib;%CYCLES_DIR_LIB%\tbb\lib\tbb12.lib" ^
    -DCMAKE_INSTALL_PREFIX=%output%
```

- `TBB_LIBRARIES` must contain `tbb12.lib`: the TBB headers request it by name (`#pragma comment(lib, "tbb12.lib")`), and the tools that do not link OpenVDB (`nano2float3`) take TBB only from this variable. Without it the link fails with `LNK1104: cannot open file 'tbb12.lib'`.
- Optional readers are enabled as on Linux (see [Linux Installation](https://github.com/It4innovations/space-converter/wiki/Linux-Installation#4-configure)). Add for example:

```bat
    -DWITH_HACC=ON -DWITH_RAMSES=ON -DWITH_BHAC=ON -DWITH_NANOFLANN=ON ^
    -DWITH_IPIC3D=ON -DWITH_FIL=ON -DWITH_FIL_GRACE=ON -DHDF5_DIR=<hdf5>\cmake ^
    -DWITH_PLUTO=ON -DVTK_DIR=<vtk-install>\lib\cmake\vtk-9.6
```

- NVIDIA GPU (CUDA):

```bat
    -DWITH_GPU_CUDA=ON -DWITH_CUDAKDTREE=ON -DCMAKE_CUDA_ARCHITECTURES=75
```

  `CMAKE_CUDA_ARCHITECTURES` is the compute capability of your GPU without the dot (75 for Turing, e.g. RTX 2080 Ti; 86 for Ampere RTX 30xx; 89 for Ada RTX 40xx) or `native` for the GPU in the build machine. Without it all major architectures are built, which takes much longer.

### 4. Build and install

```bat
cmake --build . --config Release -j 8
cmake --build . --target install --config Release
```

### 5. Copy the runtime DLLs

```bat
copy %CYCLES_DIR_LIB%\openvdb\bin\openvdb.dll %output%\bin
copy %CYCLES_DIR_LIB%\tbb\bin\*.dll %output%\bin
```

With the optional readers, also copy `<hdf5>\bin\hdf5.dll` and `<vtk-install>\bin\*.dll` (or add these directories to `PATH`). Do not copy the Visual C++ runtime DLLs shipped in the HDF5 `bin` directory.

Then `mpiexec -n 4 %output%\bin\space_converter.exe -h` should print the usage (and list `--gpu` in a CUDA build). Continue with [How to Use SpaceConverter](https://github.com/It4innovations/space-converter/wiki/How-to-Use-SpaceConverter).

### 6. Test (optional)

The smoke tests ([`tests/README.md`](https://github.com/It4innovations/space-converter/blob/main/tests/README.md)) and the GPU tests are bash scripts. They run in **Git Bash** when it finds:

- `mpirun`: a wrapper script in `PATH` that runs MS-MPI, e.g. `exec "/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" "$@"`
- `python3`: a Python 3 interpreter (the Microsoft Store alias does not work; use a wrapper like for `mpirun`)
- `h5cc` (only for the HDF5 reader tests): a wrapper that compiles the C test generators with `cl /DH5_BUILT_AS_DYNAMIC_LIB /I<hdf5>\include ... /link <hdf5>\lib\hdf5.lib` from a Visual Studio environment

```bash
export PATH=/path/to/wrappers:<output>/bin:$PATH
SC_BIN=<output>/bin/space_converter.exe SC_OUT=<scratch dir> bash tests/run_smoke_tests.sh
SC_BIN=<output>/bin/space_converter.exe SC_OUT=<scratch dir> bash tests/run_gpu_tests.sh
```

### Notes

- To use a different Visual Studio version, pass a generator with `-G`.
- If `space_converter.exe` reports missing DLLs, check that the copied `.dll` files are in `%output%\bin`.
- A Debug build (`--config Debug`) needs `-DOPENVDB_LIBRARIES_DEBUG=...\openvdb_d.lib` and `-DTBB_LIBRARIES_DEBUG=...\tbb_debug.lib;...\tbb12_debug.lib`, and Debug builds of HDF5 and VTK.


---

## Usage Guide

How to run the converter and the Blender add-on.

- [Supported Data Formats](https://github.com/It4innovations/space-converter/wiki/Supported-Data-Formats): the `--data-type` values, the CMake option that enables each reader, and what each reader exposes.
- [How to Use SpaceConverter](https://github.com/It4innovations/space-converter/wiki/How-to-Use-SpaceConverter): command line, run modes, options and examples.
- [How to Use BSPACE Add-on](https://github.com/It4innovations/space-converter/wiki/How-to-Use-BSPACE-Add‐on): installing the Blender add-on and a description of every panel.

For complete workflows see [Local Mode](https://github.com/It4innovations/space-converter/wiki/Local-Mode) and [Remote Mode](https://github.com/It4innovations/space-converter/wiki/Remote-Mode).


---

## Supported Data Formats

The reader is selected with `--data-type`. GADGET, GADGET_SIMPLE and the two ChaNGa readers are always built. The others need a CMake option when you build SpaceConverter; a binary built without it rejects that data type.

| `--data-type` | Simulation code / format | CMake option | Main input argument |
|---|---|---|---|
| `GADGET` | OpenGADGET3 snapshots (format 2), read with the bundled OpenGADGET3 I/O library | always | `--gadget-file FILE` |
| `GADGET_SIMPLE` | GADGET snapshots (single or multi-file), lightweight reader | always | `--gadget-file FILE` |
| `CHANGA_TIPSY` | ChaNGa Tipsy (standard/XDR) | always | `--tipsy-file FILE` |
| `CHANGA_NCHILADA` | ChaNGa NChilada directory | always | `--nc-dir DIR` |
| `HACC_GENERICIO` | HACC GenericIO | `WITH_HACC` | `--genericio-file FILE` |
| `HACC_BIN` | HACC binary particle files | `WITH_HACC` | `--haccbin-file FILE` |
| `HACC_VTU` | HACC particles in VTK XML `.vtu`/`.vtp` (one point per particle) or parallel `.pvtu`/`.pvtp` | `WITH_HACC` + `WITH_VTK` | `--haccvtu-file FILE` |
| `IPIC3D_HDF5` | iPIC3D HDF5 restart output (particles, fields, moments) | `WITH_IPIC3D` (needs HDF5) | `--hdf5-file FILE` |
| `PLUTO_VTK` | PLUTO legacy VTK rectilinear grid | `WITH_PLUTO` (needs VTK) | `--vtk-file FILE` |
| `RAMSES` | RAMSES AMR cells, particles and sinks | `WITH_RAMSES` | `--ramses-output DIR` |
| `BHAC` | BHAC native block-AMR snapshots | `WITH_BHAC` | `--bhac-file FILE --bhac-par FILE` |
| `FIL` | FIL / Einstein Toolkit Carpet HDF5 3D output | `WITH_FIL` (needs HDF5) | `--fil-file FILE` or `--fil-dir DIR` |
| `FIL_GRACE` | GRACE HDF5 volume output | `WITH_FIL_GRACE` (needs HDF5) | `--fil-grace-file FILE` |

### Particle types and data blocks

Every reader presents its data as **particle types** (for example gas, dark matter, stars, or the cells of a grid) and, for each type, a list of **data blocks** (position, mass, density, velocity, and so on). An extraction always picks one type and one block, by number on the command line (`--export-data TYPE BLOCK`) or from the list in the BSPACE add-on. Grid and AMR codes are converted the same way as particle codes: each cell becomes a "particle" at its centre, with the cell size as its radius.

`--info` prints the types and blocks of a dataset with their numbers and exits:

```bash
mpirun -n 4 space_converter --data-type GADGET_SIMPLE --gadget-file snap_081 --info
```

```text
Type: Gas (0)
	Coordinates (0)
	Velocities (1)
	ParticleIDs (2)
	Masses (3)
	InternalEnergy (5)
	Density (6)
	...
Type: DM Halos (1)
	Coordinates (0)
	...
```

Block numbers are the reader's own IDs, so they are not always consecutive.

### Readers

#### GADGET and GADGET_SIMPLE

Six standard GADGET particle types (Gas, DM Halos, Disk, Bulge, Stars, Black Holes) with the blocks present in the snapshot. Pass the snapshot base name (for multi-file snapshots `snap_081` reads `snap_081.0`, `snap_081.1`, ...).

- `GADGET` uses the OpenGADGET3 I/O library. Tuning options: `--param-file FILE` (OpenGADGET3 parameter file), `--max-mem-size N` (MB per rank), `--buffer-size N`, `--part-alloc-factor N` and `--bh-count N` (number of black holes to expect).
- `GADGET_SIMPLE` needs only `--gadget-file`. It also passes the redshift and Hubble parameter from the header to the SPH scaling.
- Build options: `GADGET_READ_ID` / `GADGET_READ_ID64` read particle IDs (32 or 64 bit).

#### CHANGA_TIPSY and CHANGA_NCHILADA

Types Gas, Dark and Stars. Tipsy blocks: Position, Mass, Velocity, Softening, Potential, Smoothing Length, Density, Temperature, Metals, Formation Time. NChilada exposes the attributes found in the dataset directory.

- `--filter-in FILE` (Tipsy): prefix of auxiliary files with additional per-particle fields.

#### HACC_GENERICIO, HACC_BIN and HACC_VTU

- GenericIO: one type (`HACC`), one block per variable in the file. `--pos-names x y z` and `--vel-names vx vy vz` name the position and velocity fields (defaults `x y z`), and `--mass-name`, `--rho-name` and `--hsml-name` name mass, density and smoothing length (otherwise 0).
- Binary: types DarkMatter, Baryon, BaryonStar, BaryonWind, BaryonGas and DarkMatterAGN (derived from the mask); blocks Pos, Vel, Mass, UU, HH (smoothing length), MU, Rho, Phi, Id, Mask.
- VTU: the same six types as the binary reader, from the `mask` point array (all DarkMatter without one). `--haccvtu-mask-bits B S W G A` sets the bit indices of the baryon, star, wind, star-forming-gas and AGN flags; the default `2 5 6 7 8` fits HACC hydro output, where bit 2 (value 4), not bit 1, separates baryons from dark matter. Blocks: 0 Positions, 1 Velocities (from `vx`, `vy`, `vz`), then every other point array under its own name in file order (for HACC hydro output: mass, uu, hh, mu, rho, zmet, yhe, phi, id, mask; use `--info` to list them). Mass, density and smoothing length come from the `mass`, `rho` and `hh` arrays. The file is read with VTK, in parallel: for a single-piece `.vtu`/`.vtp` each MPI rank reads only its contiguous slice of the point arrays (`vtkXMLDataParser::ReadAppendedData`/`ReadInlineData`, any encoding or compressor), the cells are never read; for a `.pvtu`/`.pvtp` each rank reads its share of the pieces.

#### IPIC3D_HDF5

Up to four particle species plus the grid points of the electromagnetic fields and moments. Blocks include Position, Velocity, Charge, ID, electric and magnetic field, charge density and the pressure tensor components. All species, fields and moments are loaded automatically.

- `--settings-file FILE`: grid geometry (default: `settings.hdf` next to `--hdf5-file`)
- `--num-files N`: number of restart files
- `--cycle N`: cycle to load (default: the latest)
- `--particles-group NAME`: particle group, for example `particles_DS` for downsampled output (default `particles`)
- `--no-grid`: read only the particles
- `--periodic-pad N`: add periodic images within N cells of periodic faces, so kernels up to N cells wide are correct at the boundary

#### PLUTO_VTK

One type (`PLUTO`) whose "particles" are the cell centres of the rectilinear grid; one block per cell array.

- `--scalar-names NAME...`: cell arrays to load (default: all)

#### RAMSES

| Type | Data |
|---:|---|
| 0 | AMR leaf cells |
| 1–5 | particle families DM, Star, Cloud, Debris, Other |
| 6 | sinks from `sink_NNNNN.csv` (extra blocks `birth_time`, `accretion_rate`) |

Blocks are Pos, Mass, Rho, Vel and Level, then the hydro variables and particle fields listed in the output's `*_file_descriptor.txt`. Values are in code units.

- `--ramses-levelmax N`: keep cells up to level N as leaves (0 = all)
- `--ramses-filter FIELD MIN MAX`: keep only cells/particles whose field lies in [MIN, MAX], applied while reading; repeatable (e.g. `--ramses-filter density 1e-6 1e30`)
- `--no-gas`, `--no-particles`: skip the AMR or the particle files
- With `--anim`, `--ramses-output` is a printf pattern of the output number.

#### BHAC

Type 0 = leaf cells. Blocks: Pos, Mass, Rho (`d/lfac`), B (`b1 b2 b3` as a Cartesian vector), Level, then the stored variables (`wnames`).

- `--bhac-par FILE` (required): the run's `.par` file (base grid, domain, `typeaxial`, `wnames`)
- `--bhac-coord C`: coordinates of a spherical grid: `mks` (default), `sph` (= `ks`, `bl`) or `cart`
- `--bhac-mks H R0`: MKS parameters `coordpar(h_)`, `coordpar(R0_)`
- `--bhac-rrange RMIN RMAX`: keep only cells with RMIN <= r <= RMAX (RMAX 0 = no limit)

#### FIL (Einstein Toolkit / Carpet HDF5)

Type 0 = grid points; where refinement levels overlap, the finest level wins. Blocks: Pos, Mass, Rho, Level, then one block per variable and per vector group.

- `--fil-file FILE` (repeatable) or `--fil-dir DIR` (every 3D output file in DIR; 1D/2D output and checkpoints are skipped)
- `--fil-vars rho,eps,alp,vel`: variables to read, with or without thorn prefix (default: all)
- `--fil-iteration N`: Cactus iteration (default: the latest); with `--anim` the frame number is the iteration and replaces `{}` in the file or directory name
- `--fil-levels MIN MAX`: refinement levels to read (finer levels are dropped, coarser points kept)
- `--fil-ghosts`: keep the inter-process ghost zones (dropped by default)

#### FIL_GRACE (GRACE)

Type 0 = cells of the AMR blocks (`volume_out_NNNNNN.h5`). Blocks: Pos, Mass, Rho, Level, then one block per scalar and per vector dataset.

- `--fil-grace-vars rho,press,alp,Bvec`: datasets to read, in this order (default: all)
- `--fil-grace-levels MIN MAX`: refinement levels (MAX -1 = finest)
- `--fil-grace-region X0 Y0 Z0 X1 Y1 Z1`: read only blocks intersecting this box (code units)
- `--fil-grace-mirror AXES`: add mirror images about the planes x, y, z = 0 (e.g. `z` for runs with reflection symmetry; the mirrored vector component changes sign)
- `--fil-grace-block-size N`: cells per block edge (default: derived from the file)
- With `--anim`, `{}` in the file name is replaced by the iteration, zero-padded to 6 digits.


---

## How to Use SpaceConverter

`space_converter` is an MPI program. Start it with `srun`, `mpirun` or `mpiexec` and as many ranks as you need; the input is split across the ranks, and the result is reduced on rank 0. Each rank also uses OpenMP threads (set `OMP_NUM_THREADS` or `srun -c`).

```bash
space_converter --data-type TYPE <reader arguments> <options>
```

`TYPE` is one of `GADGET`, `GADGET_SIMPLE`, `CHANGA_TIPSY`, `CHANGA_NCHILADA`, `HACC_GENERICIO`, `HACC_BIN`, `HACC_VTU`, `IPIC3D_HDF5`, `PLUTO_VTK`, `RAMSES`, `BHAC`, `FIL`, `FIL_GRACE`. The reader arguments are listed in [Supported Data Formats](https://github.com/It4innovations/space-converter/wiki/Supported-Data-Formats). `space_converter -h` prints the full option list of your build (options of features that were not compiled in are hidden).

Unknown flags, missing values and invalid numbers stop the program with an error.

### Run modes

| Mode | How to select it | What it does |
|---|---|---|
| Info | `--info` | Prints the particle types and data blocks (with their numbers) and exits. |
| Batch | `--export-data TYPE BLOCK` (alias `--export`) | Converts particle type `TYPE`, data block `BLOCK` and writes the result to `--output-path`, then exits. |
| Server | neither of the above | Loads the data, then listens on `--port` (default 5000) for the [BSPACE add-on](https://github.com/It4innovations/space-converter/wiki/How-to-Use-BSPACE-Add‐on) or `cyclesphi_space`. It handles any number of requests and runs until it is killed. |

In server mode the add-on sends, with every request, the region (bounding box), grid resolution, particle type and block, extraction type, kernel and normalization, radius multiplier and value filters. Options set on the command line that the protocol does not carry (for example `--nanovdb`, `--radius-const`, `--calc-radius-neigh`, `--block-comp`) still apply to every request.

### Coordinates

The converter maps the dataset's bounding box onto an *object space* cube of size 1000 (in server mode the add-on's **BBOX Size**). The cube's edge is the longest axis of the data, so the aspect ratio is kept. `--bbox` and the add-on's BBOX select a region in this object space; `--bbox-orig` fixes the data-space box that is mapped, which keeps the mapping identical across particle types, filters and animation frames.

### Options

Defaults are in brackets.

#### Grid and output

| Option | Description |
|---|---|
| `--grid-dim N` | Grid resolution per axis [100] |
| `-o`, `--output-path DIR` | Output directory |
| `-f`, `--output-file FILE` | Output base name without extension, instead of the automatic `<type>_<dataset>`. Frame/rank suffixes and the extension are still appended; a relative name is placed in `--output-path`. |
| `--nanovdb` | Write NanoVDB instead of OpenVDB |
| `--cub` | Write the GPU sort/reduce sparse format (`.cub`, GPU builds) |
| `--dense-file N` | Also write the dense grid: 0 = off, 1 = RAW, 2 = VTI [0] |
| `--raw-particles N` | Export the particles themselves: 0 = none, 1 = RAW, 2 = VDB points, 3 = VTP [0] |
| `--save-mpi-rank` | Also save each rank's partial grid |
| `--port N` | TCP port in server mode [5000] |

#### Extraction

| Option | Description |
|---|---|
| `--dense-type N` | 0 = sparse grid (each particle sets its voxel); 1 = Cubic, 2 = Quintic, 3–6 = Wendland C2, C4, C6, C8: dense grid with the particles splatted by that SPH kernel [0] |
| `--dense-norm N` | Normalization of the dense grid: 0 = none (sum of value × kernel weight), 1 = divide by particle count, 2 = SPH interpolation (divide by the kernel-weight sum), 3 = divide by the voxel volume (a physical density that does not change with zoom) [0] |
| `--simple-density` | Deposit 1 per particle instead of the block value (particle-number density; implies dense mode) |
| `--no-norm-value` | Store vector blocks as 3-component grids instead of their magnitude |
| `--block-comp N` | Use component N of a multi-component block (a vector component, or one bin of a spectrum) instead of the magnitude |
| `--block-exp10` | The block stores log10 of the quantity: decode it before depositing |
| `--block-scale K` | Multiply the block value by K before depositing (for units outside the float range) |
| `--filter-min V`, `--filter-max V` | Skip particles whose value is below / above V |

#### Region

| Option | Description |
|---|---|
| `--bbox x1 y1 z1 x2 y2 z2` | Zoom box in object space [the whole cube] |
| `--bbox-sphere x y z r` | Keep only particles inside this sphere (world space) |
| `--offset-position X Y Z` | Subtract this offset from all positions |
| `--bbox-orig x1 y1 z1 x2 y2 z2` | Fixed data-space box mapped onto the object space |

#### Particle radius

| Option | Description |
|---|---|
| `--radius-const R` | Fixed radius in voxels for all particles (0 = use the per-particle radius) [0] |
| `--radius-mult M` | Scale the per-particle radius (0 = leave it) [0] |
| `--calc-radius-neigh N` | Compute each particle's radius from its N nearest neighbours (needs nanoflann or cudaKDTree) |
| `--calc-radius-neigh-rho-kernel N` | Kernel for the k-NN density estimate, ids as `--dense-type` [5 = Wendland C6] |
| `--calc-radius-neigh-file FILE` | Read or write the computed radii (per-type `.N.bin` files) |
| `--nanoflann`, `--cudakdtree`, `--cudakdtree-cpu` | Choose the k-NN implementation |
| `--dense-loop-over-voxels` | Dense grid computed per voxel with KD-tree queries instead of per particle (needs `--calc-radius-neigh`) |

#### Animation

| Option | Description |
|---|---|
| `--anim START END STEP` | Process a range of snapshots. `{}` in the input file name is replaced by the frame number. Start one MPI rank per frame. |
| `--anim-merge` | Merge all frames into one output |

#### Performance

| Option | Description |
|---|---|
| `--gpu` | Use the GPU (CUDA or HIP, depending on the build) |
| `--skip-cache-manager` | Stream particles from the reader instead of caching them (CPU only, lower memory) |
| `--sort-by-radius` | Sort particles by radius before splatting |
| `--sort-by-non-overlap` | Sort particles spatially (Morton order) to reduce atomic contention |

### Output

Scalar grids are named `density` and stored as fog volumes; Blender and Cycles read them directly. Without `-f`, files are named after the particle type and block (for example `Gas_Density.vdb`). The run prints the number of particles used and the value range of the result.

### Examples

Dataset info:

```bash
mpirun -n 4 space_converter --data-type GADGET_SIMPLE --gadget-file data/snap_081 --info
```

Batch export of block 1 of particle type 0 (sparse OpenVDB):

```bash
srun -n 64 space_converter --data-type CHANGA_TIPSY --tipsy-file data/snap.00995 \
    --output-path out --grid-dim 500 --export-data 0 1
```

Dense SPH grid (Wendland C6, SPH interpolation) of a zoom region:

```bash
srun -n 64 space_converter --data-type GADGET_SIMPLE --gadget-file data/snap_091 --output-path out \
    --grid-dim 500 --export-data 0 6 --dense-type 5 --dense-norm 2 --bbox 450 500 470 510 560 530
```

Radii from the 32 nearest neighbours on the GPU (CUDA build with cudaKDTree), one rank per GPU:

```bash
srun -n 8 --gpus-per-node 8 scripts/space_converter/karolina/gpu.sh space_converter \
    --data-type CHANGA_TIPSY --tipsy-file data/snap.03280 --grid-dim 1000 --output-path out \
    --calc-radius-neigh 32 --cudakdtree --gpu --export-data 0 1 --dense-type 6
```

RAMSES gas density from the AMR cells above a density threshold:

```bash
srun -n 32 space_converter --data-type RAMSES --ramses-output data/output_00080 --output-path out \
    --grid-dim 512 --export-data 0 2 --dense-type 6 --dense-norm 2 --ramses-filter density 1e-3 1e30
```

Animation of 100 GADGET snapshots, one rank per frame:

```bash
srun -n 100 space_converter --data-type GADGET --gadget-file data/snapdir_{}/snap_{} \
    --grid-dim 500 --output-path out --anim 0 99 1 --export-data 0 0 --simple-density
```

Server for the BSPACE add-on:

```bash
srun -n 128 space_converter --data-type GADGET --gadget-file data/snap_091 \
    --max-mem-size 100000 --buffer-size 150.0 --part-alloc-factor 1.2 --output-path out --port 5000
```

#### Environment per platform

The build scripts in [`scripts/space_converter/`](https://github.com/It4innovations/space-converter/tree/main/scripts/space_converter) have matching `run_*.sh` scripts. What they set up:

**Linux cluster** (modules as used for the build; OpenVDB and TBB from the Blender libraries):

```bash
ml OpenMPI/4.1.6-NVHPC-24.1-CUDA-12.4.0   # the MPI used for the build
export LD_LIBRARY_PATH=${ROOT_DIR}/install/lib-linux_x64/openvdb/lib:${ROOT_DIR}/install/lib-linux_x64/tbb/lib:$LD_LIBRARY_PATH
srun -n 16 ${ROOT_DIR}/install/space_converter/bin/space_converter --data-type GADGET_SIMPLE \
    --gadget-file ${ROOT_DIR}/data/snap_081 --grid-dim 100 --output-path ${ROOT_DIR}/out --info
```

**macOS**:

```bash
export DYLD_LIBRARY_PATH=${CYCLES_DIR_LIB}/openvdb/lib:${CYCLES_DIR_LIB}/tbb/lib:$(brew --prefix libomp)/lib:$DYLD_LIBRARY_PATH
mpirun -n 4 ${ROOT_DIR}/install/space_converter_macos/bin/space_converter --data-type GADGET_SIMPLE \
    --gadget-file ${ROOT_DIR}/data/snap_081 --grid-dim 100 --output-path ${ROOT_DIR}/out --port 5000
```

**Windows** (the OpenVDB and TBB DLLs copied next to the executable, see [Windows Installation](https://github.com/It4innovations/space-converter/wiki/Windows-Installation)):

```bat
mpiexec -n 4 %ROOT_DIR%\install\space_converter\bin\space_converter.exe --data-type GADGET_SIMPLE ^
    --gadget-file %ROOT_DIR%\data\snap_081 --grid-dim 100 --output-path %ROOT_DIR%\out --port 5000
```


---

## BSPACE Blender Add-on

**BSPACE** (version 1.1.0, Blender 5.0 or newer) is the Blender front end of SpaceConverter. It connects to a running `space_converter` server, shows which particle types and data blocks the dataset contains, sends extraction requests (region, resolution, kernel, filters), and imports the returned volume into the scene with a ready-made material.

### Installation

The add-on is in the repository under [`blender_addons/bspace`](https://github.com/It4innovations/space-converter/tree/main/blender_addons/bspace).

1. Make a zip of the folder so that the archive contains `bspace/__init__.py` (the folder must stay named `bspace`):
   ```bash
   cd space-converter/blender_addons
   zip -r bspace.zip bspace -x "*/__pycache__/*"
   ```
2. In Blender open **Edit > Preferences > Add-ons**, click the **⌄** menu in the top-right corner and choose **Install from Disk…**, then select `bspace.zip`.
3. Enable **BSpace** in the add-on list.
4. Expand the add-on entry and set the preferences (below). Blender saves them automatically unless auto-save is off; then click **Save Preferences**.

BSPACE is a legacy add-on (it is not packaged as a Blender Extension), and it needs no Python packages beyond those bundled with Blender.

### Add-on Preferences

| Setting | Default | Meaning |
|---|---|---|
| **Temp** | empty (system temp directory) | Local folder where received volumes are written (`.vdb`, `.nvdb`, `.cub`). |
| **Server** | `localhost` | Host of the `space_converter` server, or of `cyclesphi_space` in remote mode, or `localhost` when you use an SSH tunnel. |
| **Port** | `5000` | Its port. |
| **NVDB Converter** | empty | Path to `nano2vdb`. Needed only when the server runs with `--nanovdb`: the add-on converts the received NanoVDB file to OpenVDB before importing it. |
| **VDB Merger** | empty | Path to `vdb_merge`, used by **MergeVDB**. |
| **VDB to Histogram** | empty | Path to `vdb2histo`, used by **Histogram VDB**. |
| **VDB to PNG** | empty | Path to `vdb2png`, used by **VDB to PNG**. |

The four tools are built and installed together with `space_converter` (in its `bin` directory). Buttons whose tool path is empty do nothing.

### The BSPACE panel

The add-on adds a **BSPACE** tab to the sidebar of the 3D Viewport (press **N** to show the sidebar). The tab holds seven sub-panels. The schematic shows them all expanded; in Blender, Local Settings, Remote Settings, Environment and Geometry start collapsed. Fields that depend on another setting appear only when that setting has the value noted in orange.

![Layout of the BSPACE panel](images/bspace_layout.svg)

#### 1. Local Settings

- **Temp**: the local folder for received files (the same setting as in the preferences).

#### 2. Remote Settings

- **Server**, **Port**: where the add-on connects (the same settings as in the preferences). The add-on always opens one TCP connection to this address: to `space_converter` in [Local Mode](https://github.com/It4innovations/space-converter/wiki/Local-Mode), to the `--space-port` of `cyclesphi_space` in [Remote Mode](https://github.com/It4innovations/space-converter/wiki/Remote-Mode), or to the local end of an SSH tunnel.

#### 3. Environment

- **Set World Environment**: prepares the scene for volume rendering: black world background with zero strength, the viewport in Rendered shading, EEVEE volumetrics (start 0.001, end 1000, tile size 4, 64 samples), Cycles volume step rate 0.1 and 64 steps, and view clipping 0.1–100000.

#### 4. Geometry

- **BBOX Size** [1000]: edge length of the object-space cube onto which the converter maps the whole dataset. It is sent with every request as the object size, and changing it rescales the `BSPACE_BBOX` empty.
- **Grid Dim** [100]: grid resolution per axis of the extracted region.
- **Create BBOX**: (re)creates `BSPACE_BBOX`, a cube-shaped empty that spans 0..BBOX Size on each axis. The region you extract is the volume of this empty: move and scale it to zoom into part of the data. It is created automatically when you first extract.

#### 5. Connection

- **Connect**: connects to Server:Port, asks for the dataset description and fills the list in **Extract**. It also reads the animation range of the dataset, if the server was started with `--anim`.
- **Disconnect** (shown while connected): closes the connection. The server keeps running.

If the connection fails, Blender reports "not connected to the BSpace server"; the reason (refused, unknown host) is printed in Blender's system console.

#### 6. Extract

The list shows every available **Type – Block** pair (for example `Gas - Density`); the filter field under the list searches it. Select one, set the options and click **Extract Data**.

| Setting | Default | Meaning |
|---|---|---|
| **Extracted Type** | Sparse | **Sparse**: each particle writes its value into one voxel. **Dense**: particles are splatted with an SPH kernel. **Particle**: the particles themselves are imported as a point cloud. |
| **Dense Type** | Cubic | Dense only. SPH kernel: Cubic, Quintic, WendlandC2, C4, C6, C8. |
| **Dense Norm** | NONE | Dense only. **NONE**: sum of value × kernel weight. **Count**: divided by the particle count. **SPHInterpolation**: divided by the kernel-weight sum (an SPH average). **VoxelVolume**: divided by the voxel volume, giving a physical density that stays consistent when you zoom or change the BBOX. |
| **Shader From Min / Max** | 0 / 0 | Only with VoxelVolume. Fixed colour-map range shared by all VoxelVolume extractions; when both are 0 they are taken from the first extraction. |
| **Particle Type** | Geometry Nodes | Particle only. **Geometry Nodes**: a mesh with one vertex per particle and a Geometry Nodes setup that instances spheres scaled by the `radius` attribute. **Point Cloud**: a native point cloud object. |
| **Radius Multiplier** | 0 | Scales each particle's radius; 0 keeps the radius from the data. |
| **Min. Value / Max. Value** | ±3.4·10³⁸ | Only particles whose value lies in this range are used. |
| **Mat. Density** | 1 | Strength of the material created for the result (the Math node that scales emission and alpha). |
| **Anim Type** | NONE, or as reported by the server | **NONE**: one snapshot. **ALL(path)**: the server writes one file per frame on its own file system and sends their path; Blender imports them as a volume sequence. **ALL(merge)**: all frames merged into one volume. **FRAME(extract)**: extract only the frame in **Frame**. |
| **Frame** | 0 | Frame to extract. |
| **Task Counter** | 0 | Increases by one with every extraction; the server uses it in the names of the files it writes. |
| **Start / End** | from the server | Read-only animation range of the dataset. |
| **Replace Path** | off | ALL(path) only. When Blender sees the server's output folder under a different path (for example a mounted cluster file system), replace **Orig Path** with **New Path** in the received file names. |
| **Register** | off | Extract again automatically on every frame change, with **Frame** set to the current frame. The setting is saved in the .blend file. |

**Extract Data** sends the request, waits for the result and imports it:

- The volume is saved to **Temp** as `<Type>-<Block>-out_<date-time>.vdb` and imported as a Volume object named after the data, with its transform locked. All earlier BSPACE objects are hidden, so only the latest result is visible.
- A material is created: the `density` grid → Map Range (set to the result's value range) → Color Ramp (blue–green–red) → emission plus absorption, with the strength from **Mat. Density**.
- A colour bar with the value range and the data name is drawn in the bottom-left corner of the viewport whenever a BSPACE object is active.
- The object stores the request in custom properties (`MIN_VALUE`, `MAX_VALUE`, `GRID_DIM`, `BBOX_MIN`, `BBOX_MAX`, `DENSE_TYPE`, `DENSE_NORM`, `FILTER_MIN`, ...), visible in **Object Properties > Custom Properties**.
- If the server returns no data (remote rendering with `cyclesphi_space`), only a wireframe box `BSPACE_INTERACTIVE_BBOX` is created to show the extracted region.

**Ctrl+W** in the viewport starts a box zoom (**Zoom Border**) and runs **Extract Data** again as soon as the view has changed.

#### 7. Data

- **Material › Density**: the material strength of the active BSPACE object, for adjusting it after extraction.
- **Find BBOX**: asks the server for the extent of the selected particle type and fits `BSPACE_BBOX` around it, as a cube.
- **Select BBOX**: selects `BSPACE_BBOX`.
- **Move BBOX to Cursor**: moves `BSPACE_BBOX` to the 3D cursor.
- **Select VDB**: all imported results. Clicking a row shows that object and hides the other BSPACE objects.
- **Merge VDB**: **Deselect All** hides all BSPACE objects; clicking rows in the list shows the objects to merge; **MergeVDB** runs `vdb_merge` on the visible volumes and imports the merged file.
- **Histogram › Histogram VDB**: runs `vdb2histo` on the first visible BSPACE volume and loads the histogram as an image (open it in the Image Editor).
- **2D Image**: **Slice Axis** (X, Y, Z) and **Slice Number** select a slice; **VDB to PNG** runs `vdb2png` on the first visible BSPACE volume, using the colours of its Color Ramp, and loads the PNG as an image.

### Typical session

1. Start `space_converter` in server mode on the cluster (see [How to Use SpaceConverter](https://github.com/It4innovations/space-converter/wiki/How-to-Use-SpaceConverter#run-modes)) and, if needed, an SSH tunnel to it.
2. In Blender: **Set World Environment**, check **Server** and **Port**, then **Connect**.
3. Select a Type – Block pair, keep **Sparse** for a quick look and click **Extract Data**. The whole dataset is shown at the chosen **Grid Dim**.
4. Move and scale `BSPACE_BBOX` around the interesting region (or use **Find BBOX** or Ctrl+W), raise **Grid Dim**, switch to **Dense** with a Wendland kernel and **SPHInterpolation**, and extract again.
5. Adjust **Mat. Density** and the Color Ramp in the Shader Editor; render with EEVEE or Cycles.

### Notes

- The output format is decided by the server: OpenVDB by default, NanoVDB with `--nanovdb` (needs **NVDB Converter**), CUB with `--cub` (saved to Temp but not importable).
- If **Extract Data** fails, the add-on reconnects once and retries the request before showing the error.


---

## Application Workflow Overview

SpaceConverter can be used from Blender in two modes. In both, `space_converter` runs as a server next to the data, and the BSPACE add-on decides what to extract. They differ in where the volume is rendered:

- [Local Mode](https://github.com/It4innovations/space-converter/wiki/Local-Mode): the extracted volume is sent to Blender on the user's PC and rendered there with EEVEE or Cycles.
- [Remote Mode](https://github.com/It4innovations/space-converter/wiki/Remote-Mode): the extracted volume goes to the CyclesPhi render server on a cluster; only the rendered images reach the PC, where the [BRaaS-HPC RenderEngine add-on](https://github.com/It4innovations/braas-hpc-renderengine-addon) shows them in the viewport.

In remote mode the data stays on the clusters, so much larger volumes can be explored. In both modes each request is converted in memory and sent directly to its destination, without writing files on the cluster, which keeps the turnaround short.

For batch conversion without Blender (writing OpenVDB/NanoVDB files), see [How to Use SpaceConverter](https://github.com/It4innovations/space-converter/wiki/How-to-Use-SpaceConverter).


---

## Local Mode (rendering in Blender on your PC)

In local mode SpaceConverter runs where the data is (usually a cluster), and every extracted volume is sent over TCP to Blender on your PC, which renders it with EEVEE or Cycles. Only the extracted grid travels over the network, not the simulation data.

### Step 1: Start SpaceConverter as a server

Run `space_converter` without `--info` and `--export-data`; it loads the dataset and then listens on `--port` (default `5000`):

```bash
srun -n 128 space_converter --data-type GADGET --gadget-file data/snap_091 \
    --max-mem-size 100000 --buffer-size 150.0 --part-alloc-factor 1.2 --output-path out --port 5000
```

See [How to Use SpaceConverter](https://github.com/It4innovations/space-converter/wiki/How-to-Use-SpaceConverter) for all options. Command-line options that the add-on cannot set (for example `--nanovdb`, `--radius-const`, `--calc-radius-neigh`) apply to every request.

### Step 2: Connect to the server

If your PC can reach the compute node directly, use the node's host name in the add-on. On clusters where only the login nodes are reachable, open an SSH tunnel through a login node:

```bash
ssh -L 5000:NODE:5000 user@login.cluster
```

- the first `5000` is the local port, which you enter in BSPACE (with Server `localhost`);
- `NODE:5000` is the compute node running `space_converter` and its `--port`.

### Step 3: Extract data in Blender

1. In the 3D Viewport open the sidebar (**N**) and the **BSPACE** tab ([add-on guide](https://github.com/It4innovations/space-converter/wiki/How-to-Use-BSPACE-Add‐on)).
2. In **Remote Settings** check **Server** and **Port** (`localhost` and `5000` with the tunnel above).
3. Click **Set World Environment**, then **Connect**. The **Extract** list fills with the dataset's Type – Block pairs.
4. Select an entry, choose the extraction options and click **Extract Data**.

The volume is written to the **Temp** folder, imported as a Volume object with a ready-made material, and listed under **Select VDB**. You can view it with EEVEE or Cycles and edit the material in the Shader Editor; the extraction parameters are stored in the object's custom properties. To look at a smaller region in more detail, move or scale `BSPACE_BBOX`, raise **Grid Dim** and extract again.

### Local Mode Overview

![Local mode workflow](images/spaceconverter_mode_local.png)

#### Workflow Description

The workflow starts on an HPC cluster, where the simulation data (particles, or the cells of a grid or AMR code, read by one of the [supported readers](https://github.com/It4innovations/space-converter/wiki/Supported-Data-Formats)) is **loaded** in parallel: each MPI rank reads part of the input.

In the **voxelization** stage each rank converts its particles into a volume grid, either sparse (one voxel per particle) or dense (particles splatted with an SPH kernel), on the CPU or the GPU. The **reducing** stage merges the partial grids of all ranks into one grid on rank 0.

Rank 0 then **converts** the result into OpenVDB (or NanoVDB, with `--nanovdb`) and sends it over TCP to the user's PC.

On the PC, BSPACE writes the received file, **converts** NanoVDB to OpenVDB if needed (with `nano2vdb`), and **imports** it into Blender. The user explores the data in the BSPACE panel and **renders** it with EEVEE or Cycles.

Nothing has to be written on the cluster: each request is converted in memory and sent directly to Blender.


---

## Remote Mode (rendering with CyclesPhi on the cluster)

Remote mode works like [Local Mode](https://github.com/It4innovations/space-converter/wiki/Local-Mode), but the extracted volume never comes to your PC. It goes to **`cyclesphi_space`**, a [CyclesPhi](https://github.com/It4innovations/cyclesphi) render server with a SpaceConverter extension. CyclesPhi renders the volume on the cluster and streams only the rendered images to Blender, where the **BRaaS-HPC RenderEngine** add-on displays them in the viewport. This suits datasets whose volumes are too large to transfer.

The components:

| Component | Where | Repository |
|---|---|---|
| `space_converter` | cluster, next to the data | [space-converter](https://github.com/It4innovations/space-converter) |
| `cyclesphi_space` | cluster (render nodes) | [cyclesphi](https://github.com/It4innovations/cyclesphi) |
| BSPACE add-on | Blender on your PC | `blender_addons/bspace` in this repository |
| BRaaS-HPC RenderEngine add-on | Blender on your PC | [braas-hpc-renderengine-addon](https://github.com/It4innovations/braas-hpc-renderengine-addon) |
| BRaaS-HPC RenderEngine library (client/server TCP, camera and pixel transfer, used by the add-on and by CyclesPhi) | both sides | [braas-hpc-renderengine](https://github.com/It4innovations/braas-hpc-renderengine) |

and their connections:

| From | To | Port |
|---|---|---|
| BSPACE add-on | `cyclesphi_space` | `--space-port` |
| `cyclesphi_space` | `space_converter` | `--space-server`, `--space-server-port` (= the converter's `--port`) |
| BRaaS-HPC RenderEngine add-on | `cyclesphi_space` | `--port` |

### Step 1: Start SpaceConverter on a remote node

Start `space_converter` in server mode on a node (here `nodeX`) with a known port, for example `--port 7000` (see [How to Use SpaceConverter](https://github.com/It4innovations/space-converter/wiki/How-to-Use-SpaceConverter#run-modes)).

### Step 2: Start `cyclesphi_space`

`cyclesphi_space` is built from CyclesPhi with `-DWITH_SPACE_CONVERTER=ON`, pointing CMake at the installed SpaceConverter package (`-Dspace_converter_DIR=<install>/lib64/cmake/space_converter`). On the rendering machine:

```bash
export CYCLES_VOLUME_GEOM=<volume object in the scene>
export CYCLES_VOLUME_ATTR=density
./cyclesphi_space --scene scene.xml --port 8000 --space-port 5000 --space-server nodeX --space-server-port 7000
```

- `--space-server nodeX`, `--space-server-port 7000`: where `space_converter` runs (defaults `localhost` and `7000`).
- `--space-port 5000`: where BSPACE connects (default `7001`).
- `--port 8000`: where the BRaaS-HPC RenderEngine add-on connects.
- `--scene`: the Cycles XML scene to render, including the camera, lights and the volume material. `CYCLES_VOLUME_GEOM` and `CYCLES_VOLUME_ATTR` name the volume object and attribute that every received grid replaces. The new grid is used from the next render request.

Use SSH tunnels for the ports you need to reach from your PC, as in [Local Mode](https://github.com/It4innovations/space-converter/wiki/Local-Mode#step-2-connect-to-the-server).

### Step 3: Connect BSPACE

In the BSPACE panel set **Server** and **Port** to `cyclesphi_space`'s `--space-port` (or the local end of its tunnel), then **Connect** and **Extract Data** as in local mode ([add-on guide](https://github.com/It4innovations/space-converter/wiki/How-to-Use-BSPACE-Add‐on)). The extracted grid stays on the cluster; Blender shows the extracted region as the wireframe box `BSPACE_INTERACTIVE_BBOX`.

### Step 4: Render with the BRaaS-HPC RenderEngine add-on

Install the add-on from its [releases](https://github.com/It4innovations/braas-hpc-renderengine-addon/releases) (requirements and preferences are described in its README), then:

1. In **Render Properties** select the render engine **BRaaS-HPC**.
2. In its **Server** section set **Server** and **Port** to `cyclesphi_space`'s `--port` (or the local end of its tunnel).
3. Switch the 3D Viewport to **Rendered** shading. The add-on connects, sends the camera, and shows the frames rendered by CyclesPhi, with the remote and local frame rates.

**Load BBox** creates a box object with the extent of the volume reported by the server. **Command Script** can name a Blender text block whose commands are sent to the render server.

### Remote Mode Overview

![Remote mode workflow](images/spaceconverter_mode_remote.png)

#### Workflow Description

On **HPC cluster 1** the simulation data is **loaded** in parallel by the MPI ranks, **voxelized** (sparse or dense, CPU or GPU), and **reduced** to one grid, as in local mode. The result is **converted** to OpenVDB, or to NanoVDB when the converter runs with `--nanovdb`, and sent over TCP.

On the **user's PC**, the BSPACE add-on is the interface for choosing what to extract. The BSPACE extension of CyclesPhi connects the two sides: it passes the requests from BSPACE to SpaceConverter and receives the volume.

On **HPC cluster 2** (which can be the same cluster), CyclesPhi **imports** the volume into the XML scene and **renders** it. The rendered images are streamed back over the BRaaS-HPC RenderEngine connection and displayed in Blender's viewport by the BRaaS-HPC RenderEngine add-on.

