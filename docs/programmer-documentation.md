# Space Converter v2: programmer documentation

**Document purpose:** practical guide for developers. It covers the repository layout, how to build, the command-line reference, how to extend the converter (new reader, new voxel manager), coding conventions, and annotated excerpts of the real source code.
**Version:** 2.0.1 · Back to the [documentation index](index.md)

The design rationale is in [technical-documentation.md](technical-documentation.md). Line numbers refer to version 2.0.1 of <https://github.com/It4innovations/space-converter>.

---

## 1. Repository layout

```text
space-converter/
├── CMakeLists.txt                 project space_converter VERSION 2.0.1, options, dependencies, CTest
├── cmake/space_converterConfig.cmake.in   package configuration (find_package support)
├── LICENSE, README.md
├── blender_addons/bspace/         BSPACE add-on 2.0.1 (__init__, bspace_pref, bspace_remote, bspace_panel)
├── docs/                          developer notes: Release1 spec, Release2 changes, code analysis 2026-08
├── scripts/
│   ├── space_converter/<cluster>/ build_*.sh / run_*.sh for aurora, barbora, cs, karolina, leonardo,
│   │                              lumi (+ gpu.sh, LUMI-D build), macos, polaris (+ gpu_bind_polaris.sh)
│   ├── build_*_lumic.sh           LUMI-C builds of CyclesPhi / BRaaS-HPC render engine
│   └── util/                      draw_raw.py (raw-volume diagnostics), nchilada_subset.py
├── src/
│   ├── main.cpp                   lifecycle and server loops
│   ├── args_processing.{h,cpp}    FromCL, parse_args, usage
│   ├── data_processing.{h,cpp}    pipeline stages (init_converter … save_*)
│   ├── data_communication.{h,cpp} MPI helpers and TCP message handlers
│   ├── common/                    data model, ConvertVDBBase, kernels, cache, dense/sparse managers, hip/ wrappers
│   ├── utility/                   SPH kernels, k-NN tools, GPU compat/logging, timing, VDB utilities
│   ├── gadget/ changa/ hacc/      readers (+ bundled third-party I/O in */utility)
│   └── ipic3d/ pluto/ ramses/ bhac/ fil/ fil_grace/   optional readers
├── submodules/                    openvdb, nanoflann, cudaKDTree, c-blosc, braas-hpc-renderengine
└── tests/                         generators, protocol_client.py, compare_raw.py, run_smoke_tests.sh, run_gpu_tests.sh
```

## 2. Building

### 2.1 Dependencies

| Dependency | Required | Notes |
|---|---|---|
| CMake ≥ 3.20, C++17 compiler | yes | GCC/Clang on Linux, Apple Clang (+ Homebrew `libomp`) on macOS, MSVC 2019+ on Windows |
| MPI | yes | OpenMPI, MPICH/Cray MPICH, Intel MPI, MS-MPI (runtime + SDK) |
| OpenMP | yes | Windows uses `/openmp:llvm` |
| OpenVDB + TBB | default (`WITH_OPENVDB=ON`) | The wiki recommends the prebuilt Blender library packages; set `OPENVDB_INCLUDE_DIRS`, `OPENVDB_LIBRARIES`, `TBB_*` |
| NanoVDB headers | yes | From `submodules/openvdb/nanovdb` |
| HDF5 | for iPIC3D, FIL, FIL_GRACE | |
| VTK (CommonCore, CommonDataModel, IOLegacy, IOXML, IOParallelXML) | for PLUTO and `.vti`/`.vtp` output | `find_package(VTK)`, or set `VTK_INCLUDE_DIRS`/`VTK_LIBRARIES` manually (e.g. VTK bundled in ParaView) |
| CUDA toolkit | `WITH_GPU_CUDA`, `WITH_CUDAKDTREE` | `CMAKE_CUDA_ARCHITECTURES` |
| ROCm/HIP + hipCUB | `WITH_GPU_HIP` | `CMAKE_HIP_ARCHITECTURES` (default gfx90a) |
| Blender ≥ 5.0 | for BSPACE | |

### 2.2 Typical configuration (Linux)

```bash
git clone --recursive https://github.com/It4innovations/space-converter.git
cmake -S space-converter -B build -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_INSTALL_PREFIX=$PWD/install \
      -DOPENVDB_INCLUDE_DIRS=<lib>/openvdb/include -DOPENVDB_LIBRARIES=<lib>/openvdb/lib/libopenvdb.so \
      -DTBB_INCLUDE_DIRS=<lib>/tbb/include -DTBB_LIBRARIES=<lib>/tbb/lib/libtbb.so \
      -DWITH_HACC=ON -DWITH_RAMSES=ON -DWITH_NANOFLANN=ON \
      [-DWITH_IPIC3D=ON -DWITH_FIL=ON -DWITH_FIL_GRACE=ON] [-DWITH_PLUTO=ON] \
      [-DWITH_GPU_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=80 [-DWITH_CUDA_AWARE_MPI=ON]] \
      [-DWITH_GPU_HIP=ON -DCMAKE_HIP_ARCHITECTURES=gfx90a [-DWITH_HIP_AWARE_MPI=ON]]
cmake --build build -j && cmake --install build
```

The full option table is in [technical-documentation.md §9](technical-documentation.md#9-build-system). Per-platform instructions are in the user guide:

- [Linux](user-guide.md#linux-installation): following `scripts/space_converter/karolina/build_kar.sh`;
- [macOS](user-guide.md#macos-installation): Apple Silicon, Homebrew `libomp`, `SC_DYLD_LIBRARY_PATH` for tests;
- [Windows](user-guide.md#windows-installation): Visual Studio, MS-MPI, runtime DLLs copied next to the executable.

The cluster profiles differ mainly in modules and options:

| Profile | Main options |
|---|---|
| `karolina/build_kar.sh`, `polaris/build_polaris.sh`, `cs/build_cs_p06.sh` | `WITH_CUDAKDTREE=ON`, `WITH_HACC=ON` |
| `leonardo/build_leo.sh` | `WITH_GPU_CUDA=ON`, `WITH_CUDA_AWARE_MPI=ON`, `WITH_CUDAKDTREE=ON`, `WITH_NANOFLANN=ON`, sm_80 |
| `lumi/build_lumi.sh` | `WITH_GPU_HIP=ON`, `WITH_HIP_AWARE_MPI=ON`, `WITH_NANOFLANN=ON`, gfx90a, LUMI/25.09, rocm 6.4.4 |
| `lumi/build_space_converter_lumid.sh` | minimal CPU build, NanoVDB only |
| `barbora/build_bar.sh` | all readers: `WITH_IPIC3D`, `WITH_PLUTO`, `WITH_RAMSES`, `WITH_BHAC`, `WITH_FIL`, `WITH_FIL_GRACE`, `WITH_HACC` |
| `aurora/build_aurora.sh` | `WITH_HACC=ON`, `WITH_NANOFLANN=ON` |

### 2.3 Tests

```bash
ctest --test-dir build --output-on-failure          # runs tests/run_smoke_tests.sh with SC_BIN set
SC_BIN=install/bin/space_converter bash tests/run_smoke_tests.sh
SC_BIN=install/bin/space_converter bash tests/run_gpu_tests.sh   # on a GPU node
```

Run the tests on a compute node. They start MPI jobs (`mpirun`, or `srun --overlap` inside an allocation). On Windows they run in Git Bash with `mpirun`, `python3` and `h5cc` shims; see [verification.md](verification.md).

## 3. Command-line reference

This is the `-h` output of the 2.0.1 build used for verification: Windows, all readers, CUDA, cudaKDTree and nanoflann. Options of features that are not compiled in are hidden by the help and rejected or ignored with a note.

```text
space_converter --data-type TYPE <reader args> <options>
TYPE = GADGET | GADGET_SIMPLE | CHANGA_TIPSY | CHANGA_NCHILADA | HACC_GENERICIO | HACC_BIN | HACC_VTU |
       IPIC3D_HDF5 | PLUTO_VTK | RAMSES | BHAC | FIL | FIL_GRACE
```

**Run mode.** These options select what the run does: print info, export once, or act as a server.

| Option | Meaning [default] |
|---|---|
| `--info` | Print the types and blocks and exit |
| `--export`, `--export-data TYPE BLOCK` | Batch mode: extract type/block, write files, exit |
| (neither) | TCP server mode |
| `--port N` | Server port [5000] |
| `-h`, `--help` / `-v`, `--version` | Usage / version |

**Grid and output.** Resolution, output format and file naming.

| Option | Meaning [default] |
|---|---|
| `--grid-dim N` | Resolution per axis [100] |
| `-o`, `--output-path DIR` | Output directory |
| `-f`, `--output-file FILE` | Base name without extension (replaces `<type>_<dataset>`) |
| `--nanovdb` / `--cub` | NanoVDB / CUB output instead of OpenVDB |
| `--dense-file N` | Also write the dense grid: 0 off, 1 RAW, 2 VTI [0] |
| `--raw-particles N` | Export particles: 0 none, 1 RAW, 2 VDB points, 3 VTP [0] |
| `--save-mpi-rank` | Also save each rank's partial grid |

**Extraction and value transforms.** Kernel, normalisation, and how block values are read and filtered.

| Option | Meaning [default] |
|---|---|
| `--dense-type N` | 0 sparse, 1 Cubic, 2 Quintic, 3 Wendland C2, 4 C4, 5 C6, 6 C8 [0] |
| `--dense-norm N` | 0 none, 1 count, 2 SPH, 3 voxel volume [0] |
| `--simple-density` | Unit weight per particle (implies dense) |
| `--no-norm-value` | Vector blocks as 3-component grids |
| `--block-comp N`, `--block-exp10`, `--block-scale K` | Component selection, log10 decoding, scaling |
| `--filter-min V`, `--filter-max V` | Inclusive value filter |

**Region.** The part of the dataset that is converted.

| Option | Meaning [default] |
|---|---|
| `--bbox x1 y1 z1 x2 y2 z2` | Zoom box in object space [whole cube 0–1000] |
| `--bbox-sphere x y z r` | World-space sphere |
| `--offset-position X Y Z` | Subtract from positions |
| `--bbox-orig x1 y1 z1 x2 y2 z2` | Fixed data-space box |

**Particle radius.** How the per-particle kernel radius is obtained.

| Option | Meaning [default] |
|---|---|
| `--radius-const R` | Fixed radius in voxels [0 = off] |
| `--radius-mult M` | Scale the per-particle radius [0 = off] |
| `--calc-radius-neigh N` | k-NN radius |
| `--calc-radius-neigh-rho-kernel N` | Kernel id for the k-NN density [default Wendland C6, enum value 5; the help prints "6=WendlandC6", see verification §6] |
| `--calc-radius-neigh-file FILE` | Read/write radii (`FILE.<type>.bin`) |
| `--nanoflann`, `--cudakdtree`, `--cudakdtree-cpu` | k-NN back end |
| `--dense-loop-over-voxels` | Voxel-centric dense loop |

**Animation.** Time series of snapshots, one frame per rank.

| Option | Meaning [default] |
|---|---|
| `--anim START END STEP` | One frame per rank, `{}` in the input path |
| `--anim-merge` | Merge the frames |

**Performance.** GPU use, streaming and particle ordering.

| Option | Meaning [default] |
|---|---|
| `--gpu` | CUDA/HIP |
| `--gpu-chunk N` | 0 automatic (stream only if needed), N > 0 chunk size, −1 never stream [0] |
| `--skip-cache-manager` | CPU streaming from the reader |
| `--sort-by-radius`, `--sort-by-non-overlap` | Particle ordering |

**Reader arguments.** These are accepted only together with their reader.

| Reader | Arguments |
|---|---|
| GADGET | `--param-file`, `--gadget-file`, `--max-mem-size`, `--buffer-size`, `--part-alloc-factor`, `--bh-count` |
| GADGET_SIMPLE | `--gadget-file` |
| CHANGA_TIPSY | `--tipsy-file`, `--filter-in` |
| CHANGA_NCHILADA | `--nc-dir` |
| HACC_GENERICIO | `--genericio-file`, `--pos-names x y z`, `--vel-names vx vy vz`, `--mass-name`, `--rho-name`, `--hsml-name` |
| HACC_BIN | `--haccbin-file` |
| HACC_VTU | `--haccvtu-file` (`.vtu`, `.vtp`, `.pvtu`, `.pvtp`; needs `WITH_VTK`), `--haccvtu-mask-bits B S W G A` |
| IPIC3D_HDF5 | `--hdf5-file`, `--num-files`, `--settings-file`, `--cycle`, `--periodic-pad`, `--particles-group`, `--no-grid` |
| PLUTO_VTK | `--vtk-file`, `--scalar-names NAME...` |
| RAMSES | `--ramses-output`, `--ramses-levelmax`, `--ramses-filter F MIN MAX` (repeatable), `--no-gas`, `--no-particles` |
| BHAC | `--bhac-file`, `--bhac-par`, `--bhac-coord mks\|sph\|cart`, `--bhac-mks H R0`, `--bhac-rrange RMIN RMAX` |
| FIL | `--fil-file` (repeatable), `--fil-dir` (repeatable), `--fil-vars`, `--fil-iteration`, `--fil-levels MIN MAX`, `--fil-ghosts` |
| FIL_GRACE | `--fil-grace-file`, `--fil-grace-vars`, `--fil-grace-levels`, `--fil-grace-region X0 Y0 Z0 X1 Y1 Z1`, `--fil-grace-mirror AXES`, `--fil-grace-block-size` |

**Environment variables read by the converter.**

| Variable | Effect |
|---|---|
| `OMP_NUM_THREADS` | Threads per rank |
| `CONVERTER_SPLIT_INIT_COUNT` | Initialise the readers in groups of N ranks (reduces I/O pressure; test feature) |
| `CONVERTER_KNN_MAX_RADIUS` | Maximum k-NN radius (CUDA KD-tree) |
| `CONVERTER_LARGE_TEST_FILE` | I/O stress hook at start-up |
| `SPACE_CONVERTER_VERBOSE` | Verbose per-chunk logging |
| `SOCKET_SERVER_PORT_DATA`, `SOCKET_SERVER_NAME_DATA` | Overrides read by the `TcpConnection` class |

**Exit behaviour.** Argument errors print `space_converter: <message>` and exit with code 1. Reader exceptions print `Error: <what>` and call `MPI_Abort`.

## 4. Extending the converter

### 4.1 Adding a reader

1. **I/O layer.** Create `src/<fmt>/<fmt>_extract_iolib.{h,cpp}` in its own namespace. It reads the rank's share of the data in `init_lib(file, world_rank, world_size)` and offers accessors by local particle id. Group particles by type, which all existing readers do and which `particles_ptype_offset` assumes. Start the `.cpp` with the standard *data-contract* header comment: what mass, rho and hsml mean, their units, and which types have them.
2. **Adapter.** Create `src/<fmt>/<fmt>_convert_vdb.{h,cpp}` with `class ConvertVDB<Fmt> : public space_converter::common::vdb::ConvertVDBBase`. Implement every pure virtual method of `src/common/convert_vdb.h` (lines 376–439):
   - `init_lib`, `finish_lib`;
   - particle counts, `get_particle_type`, `get_particle_position`;
   - `get_particle_value_internal` / `_norm_value_internal` / `_value_comp_internal`. Use the `RETURN_*` macros from `src/common/reader_return_macros.h`, so that scalars, 3-vectors and n-vectors behave uniformly;
   - `get_particle_hsml`, `get_particle_mass`, `get_particle_rho_internal`, `get_particle_rho_blocknr`;
   - `get_types_and_blocks_internal`. The availability vector is block-major: `types_and_blocks[numTypes*block + type]`;
   - the name and print functions, `get_num_types`, `get_num_blocks`.
3. **Animation.** In `init_lib`, parse `--anim`. Compute `frame = start + step·rank`, expand the path with `format_filename`, and then use `world_rank = 0`, `world_size = 1`. Excerpt 3 below shows the pattern.
4. **Build.**
   - Add `option(WITH_<FMT> ...)` to the root `CMakeLists.txt`.
   - Add `src/<fmt>/CMakeLists.txt` with `add_library(<fmt>_converter ...)`.
   - In `src/CMakeLists.txt` add `add_definitions(-DWITH_<FMT>)`, `add_subdirectory(<fmt>)` and `target_link_libraries(space_converter <fmt>_converter)` under `if(WITH_<FMT>)`. Copy the RAMSES lines (131, 191, 257) as a template.
5. **Registration.**
   - Add an `#ifdef WITH_<FMT>` branch to `init_converter` (`src/data_processing.cpp`, lines 303–363) and add the name to the error message.
   - Add the reader's flags with their arity to `kReaderFlags` (`src/args_processing.cpp`, lines 229–286). Otherwise `parse_args` rejects them as unknown.
   - Add a help section to `usage()`.
6. **Tests.**
   - Add a deterministic generator `tests/gen_<fmt>.py`, or a `.c` file built with `h5cc`.
   - Add `reader_case` lines to T10 in `tests/run_smoke_tests.sh`. Check the particle count, a known value, and a two-rank run that gives the same global count.
7. **BSPACE.** No change is needed. The add-on shows whatever type/block pairs the Info message lists.

### 4.2 Adding a voxel manager (sparse back end)

1. Derive from `common::vdb::VoxelSparseManager` (`src/common/data_common.h`). Implement `init`, `insertOrUpdate` and/or `insertOrUpdatePackedSequential` (packed keys, see `packCoord3`), `serialize`, `deserialize`, `merge(VoxelSparseManager*)`, `merge(std::vector<uint8_t>&)`, `mem_size`, `clear` and `set_transform`.
2. If it is a new output type:
   - add a `VDBParticleType` value and a `FileTypeIdentifier` (append it, never renumber);
   - select it in `create_grid` (`src/data_processing.cpp`, lines 755–849);
   - handle it in `merge_grid` (`src/common/convert_vdb.cpp`, lines 1017–1047). Note that eCUB currently lacks this branch, see [verification §6](verification.md#6-findings-and-open-issues);
   - handle it in `finalize_grid` and `save_vdb`.
3. Update the BSPACE `file_type_items` list and the import branch in `extract_data`.
4. Add CPU/GPU and 1/N-rank comparisons to the test drivers.

### 4.3 Adding a request parameter to the TCP protocol

1. Append the field to the end of the Data request, both in `recv_requested_data` (`src/data_communication.cpp`) and in `BSPACE.extract_data` (`bspace_panel.py`).
2. Add the `MPI_Bcast` and the validation.
3. Update the wire-format comments on both sides.
4. Coordinate the change with `cyclesphi_space`, which speaks the same protocol. There is no version negotiation, so an old client will desynchronise the stream.

## 5. Coding notes

- **Namespaces.** Core code uses `space_converter::common` (`::vdb`, `::cache`, `::vdb::dense`, `::vdb::sparse`, `::vdb::kernel`). Utilities use `space_converter::utility`. Newer readers keep their own I/O namespaces (`ramses`, `bhac`, `fil`).
- **Host/device code.** Functions used by both the CPU and GPU paths are `inline` in headers and marked `__host__ __device__` under `__CUDACC__`/`__HIPCC__`. They branch on `SPACE_GPU_DEVICE_COMPILE` for atomics and math. Keep them free of STL containers and exceptions.
- **Ids.** Never pass a compact cache index to a reader accessor (see excerpt 4).
- **Collectives.** Any MPI collective must be entered by all ranks. Decide on rank-local state, never on rank-0-only buffers, and keep barriers out of the logging calls.
- **Feature guards.** Wrap optional code in `#ifdef WITH_<FEATURE>`. Flags of features that are not compiled in should print a note instead of disappearing silently.
- **Logging.** Measure stages with `LOG_MeasureStart("name")` / `LOG_MeasureStop("name")` (`src/utility/logging.h`). Print summaries on rank 0 only. Put per-chunk output behind `LOG_Verbose()` (`SPACE_CONVERTER_VERBOSE`).
- **Formatting.** `.clang-format` is provided; there has been no bulk reformat.
- **Licence header.** Every source file starts with the GPL-3.0-or-later copyright notice; the copyright holder is named in `README.md`.

## 6. Source code excerpts

These excerpts are verbatim from the repository at version 2.0.1. `// …` marks lines omitted for brevity; the omitted lines are listed in the explanation.

### Excerpt 1: main request loop

`src/main.cpp`, lines 138–184.

```cpp
			if (space_data.message_type == space_converter::common::SpaceData::MessageType::eData || !from_cl.remote) {
				// Receive conversion parameters from client (particle type, resolution, etc.)
				space_converter::recv_requested_data(tcp_connection, from_cl, space_data);

				// Create empty VDB grid with specified dimensions and transform
				space_converter::common::vdb::VDBParticles grid_main;
				space_converter::create_grid(convert_vdb_base, grid_main, from_cl, space_data);
				
				// Convert raw particle data to volumetric grid using density estimation
				space_converter::convert_to_grid(convert_vdb_base, from_cl, space_data, grid_main);

				// Find local min/max values for this MPI rank
				space_converter::find_minmax_value(from_cl, space_data);

				// Save per-rank intermediate results if requested
				if (from_cl.use_save_mpirank) {					
					space_converter::save_vdb(convert_vdb_base, from_cl, space_data, grid_main, grid_main.type, false);
				}

				// Combine grids from all MPI ranks using reduction operations
				space_converter::common::vdb::VDBParticles grid_main_sum;
				space_converter::reduction(convert_vdb_base, from_cl, space_data, grid_main, grid_main_sum);

				// Apply final transformations, filtering, and optimizations
				space_converter::common::vdb::VDBParticles grid_main_final;
				space_converter::finalize_grid(convert_vdb_base, from_cl, space_data, grid_main_sum, grid_main_final);

				// Find global min/max values after reduction
				space_converter::find_minmax_reduced_value(from_cl, space_data);

				// Output results - either send to client or save to file
				if ((space_data.anim_type == space_converter::common::SpaceData::AnimType::eNone || 
				     space_data.anim_type == space_converter::common::SpaceData::AnimType::eAllMerge || 
				     space_data.anim_type == space_converter::common::SpaceData::AnimType::eFrameExtract) && from_cl.remote) {
					// Send VDB data directly to remote client
					space_converter::send_vdb(tcp_connection, from_cl, space_data, grid_main_final);
				}
				else {
					// Save VDB file to disk
					space_converter::save_vdb(convert_vdb_base, from_cl, space_data, grid_main_final, grid_main_final.type);
					
					// For animation sequences, send file path instead of full data
					if ((space_data.anim_type != space_converter::common::SpaceData::AnimType::eNone &&
					     space_data.anim_type != space_converter::common::SpaceData::AnimType::eAllMerge) && from_cl.remote) {
						space_converter::send_path(tcp_connection, from_cl, space_data, grid_main_final);
					}
				}
			}
```

*Explanation.* The same block serves batch mode (`!from_cl.remote`: parameters come from the command line) and server mode (Data message). Every rank executes every stage. `recv_requested_data` broadcasts the request; `reduction` and `finalize_grid` leave the result on rank 0, and only rank 0 sends it. In server mode, single results go back over the socket. Per-frame animation results are saved by every rank, and the path is returned.

### Excerpt 2: strict argument parsing and order-independent mode derivation

`src/args_processing.cpp`, lines 300–307 and 680–698.

```cpp
		/// Fetch the next value for `flag`, erroring out if the command line ends.
		const char* next_arg(int& i, int argc, char** argv, const char* flag)
		{
			if (i + 1 >= argc) {
				arg_error(std::string("missing value for ") + flag);
			}
			return argv[++i];
		}
// …
		// === Derive the extraction mode (independent of flag order) ===
		bool wants_dense = flag_simple_density || space_data.dense_type != common::SpaceData::DenseType::eNone;
		if (flag_raw_particles && wants_dense) {
			arg_error("--raw-particles cannot be combined with --dense-type/--simple-density");
		}
		if (flag_raw_particles) {
			space_data.extracted_type = common::SpaceData::ExtractedType::eParticle;
		}
		else if (wants_dense) {
			space_data.extracted_type = common::SpaceData::ExtractedType::eDense;
			// --simple-density alone still needs a splat kernel
			if (space_data.dense_type == common::SpaceData::DenseType::eNone) {
				space_data.dense_type = common::SpaceData::DenseType::eCubic;
			}
		}
		else {
			space_data.extracted_type = common::SpaceData::ExtractedType::eSparse;
		}
	}
```

*Explanation.* Every option value is fetched through `next_arg`. Numbers go through `parse_int`, `parse_float` and `parse_int_range`, which report the offending flag. `argv[argc]` is therefore never read. The extraction mode is derived once, after all flags have been seen, so `--dense-type 6 --raw-particles 1` is rejected regardless of order. In v1 the last flag silently won. This is test T1.

### Excerpt 3: a reader adapter (HACC binary)

`src/hacc/haccbin_convert_vdb.cpp`, lines 114–129; `src/hacc/haccbin_extract_iolib.cpp`, lines 319–322 and 505–536.

```cpp
		// Anim
		if (use_anim) {
			// Clamp to anim_end so trailing ranks do not address frames past the animation range
			int anim_frame = anim_start + anim_step * world_rank;
			if (anim_frame > anim_end)
				anim_frame = anim_end;
			haccbin_file = format_filename(haccbin_file, anim_frame);
			std::cout << "Reading timestep file: " << haccbin_file << std::endl;
		}

		if (use_anim) {
			world_rank = 0;
			world_size = 1;
		}

		haccbin::io::init_lib(haccbin_file, world_rank, world_size);
```

```cpp
			// Each process calculates its range of particles to read
			size_t particles_per_process = g_total_particles / world_size;
			g_start_particles = (size_t)world_rank * particles_per_process;
			g_num_particles = (world_rank == world_size - 1) ? g_total_particles - g_start_particles : particles_per_process;
// …
		int get_particle_type(uint64_t id) {

			static constexpr uint16_t BARYON_BIT = 1u << 1;  // 2nd bit
			static constexpr uint16_t STAR_BIT = 1u << 5;  // 6th bit
			static constexpr uint16_t WIND_BIT = 1u << 6;  // 7th bit
			static constexpr uint16_t STAR_FORM_BIT = 1u << 7;  // 8th bit
			static constexpr uint16_t AGN_FLAG_BIT = 1u << 8;  // 9th bit

			uint16_t mask = tf_data->particles[id].mask;

			//6th bit : Denotes if a baryon particle is also a star particle
			if ((mask & STAR_BIT) != 0)
				return HACCBinParticleType::BaryonStart;
			// … (wind, star-forming gas, AGN tests in the same pattern)
			//2nd bit : Denotes whether a particle is dark matter(0) or a baryon(1)
			if ((mask & BARYON_BIT) != 0)
				return HACCBinParticleType::Baryon;
			else
				return HACCBinParticleType::DarkMatter;
		}
```

*Explanation.* This is the general reader pattern:

1. The adapter parses its own flags and handles animation. Each rank opens its frame's file (`{}` replaced) and then reads it alone as a one-rank reader.
2. The I/O layer splits the records evenly over the ranks; the last rank takes the remainder.
3. It maps format-specific metadata, here the mask bits, onto the reader's particle types.

The voxeliser sees only the `ConvertVDBBase` accessors.

### Excerpt 4: particle cache id conventions

`src/common/data_cache.h`, lines 40–57.

```cpp
            // ── Particle id conventions ────────────────────────────────────────────
            // Two distinct id spaces exist and must never be mixed:
            //
            //  * GLOBAL reader id: the index the reader's accessors take
            //    (get_particle_position/type/mass/rho/hsml/norm_value). Grouped by
            //    particle type in every reader, but not required to be.
            //
            //  * COMPACT per-type index: 0..N_t-1, indexing the per-type arrays below
            //    (pos_particles_per_ptype[t], radius_particles_per_ptype[t], ...,
            //    values_particles). This is what the conversion kernels use.
            //
            //  particles_reader_id_per_ptype[t][k] maps compact slot k -> global id.
            //  particles_id_ordered_per_ptype[t]   is a PERMUTATION of the compact
            //  indices (iteration order; reordered by the sort_* methods) — it indexes
            //  the compact arrays and must never be passed to a reader accessor.
            //  particles_ptype_offset[t] is the number of cached particles of types
            //  < t (used by ConvertVDBBase::get_particle_rho to rebase global -> compact
            //  for readers that group particles by type).
```

*Explanation.* This comment is the central invariant of the v2 cache. Kernels iterate `particles_id_ordered_per_ptype[t]` and index the compact arrays. Reader calls go through `particles_reader_id_per_ptype`. Sorts and GPU upload operate only on compact data. Getting this wrong is what broke every particle type > 0 before the August 2026 fixes; tests T3 and G3 guard it.

### Excerpt 5: SPH kernel (Wendland C6)

`src/utility/dense_utility.h`, lines 447–459.

```cpp
                    CUDA_CALLABLE double kernel_value(double u) const override {
                        if (u < 1.0) {
                            double t1 = 1.0 - u;
                            t1 = t1 * t1;  // (1-u)^2
                            t1 = t1 * t1;  // (1-u)^4
                            t1 = t1 * t1;  // (1-u)^8
                            double u2 = u * u;
                            return t1 * (1.0 + 8.0 * u + 25.0 * u2 + 32.0 * u2 * u);
                        }
                        else {
                            return 0.0;
                        }
                    }
```

*Explanation.* `f(u) = (1−u)⁸ (1 + 8u + 25u² + 32u³)` for `u = r/h < 1`. The 3D normalisation `1365/(64π)·h⁻³` is applied separately by `kernel_norm`. `CUDA_CALLABLE` makes the same function available to CUDA/HIP kernels. Each of the six kernels also provides a derivative and a neighbour-count bias correction, which is used by the k-NN density estimate.

### Excerpt 6: dense deposition inner loop (CPU and GPU)

`src/common/convert_vdb_kernel.h`, lines 247–323.

```cpp
					// Kernel normalization is constant per particle (contains pow(h_inv, 3)) -> hoist it out of the voxel loops
					const double W_norm = utility::dense::sph_kernel::W_norm(dense_type, h_inv);

					// Iterate only the intersection of the kernel support sphere with the allocated grid window.
					// For zoomed-in extractions (small bbox) the support can span thousands of voxels while the
					// particle sits mostly outside the grid - clamping the ranges avoids walking all of that.
					int sz_lo = ifloor(dpz - h); if (sz_lo < off2) sz_lo = off2;
					int sz_hi = iceil(dpz + h); if (sz_hi > off2 + (int)dim2 - 1) sz_hi = off2 + (int)dim2 - 1;
					int sy_lo = ifloor(dpy - h); if (sy_lo < off1) sy_lo = off1;
					int sy_hi = iceil(dpy + h); if (sy_hi > off1 + (int)dim1 - 1) sy_hi = off1 + (int)dim1 - 1;
					const int sx_min = off0;
					const int sx_max = off0 + (int)dim0 - 1;

					for (int sz = sz_lo; sz <= sz_hi; sz++) {
						double dz = dpz - sz;
						double dz2 = dz * dz;
						if (dz2 >= h2) continue;

						size_t z_offset = (size_t)(sz - off2) * slice_size;

						for (int sy = sy_lo; sy <= sy_hi; sy++) {
							double dy = dpy - sy;
							double dy2 = dy * dy;
							double rem = h2 - dz2 - dy2;
							if (rem <= 0.0) continue; // whole row outside kernel support (W = 0)

							// Limit x to the kernel support: |dpx - sx| < sqrt(rem)
// … (sqrt for host / device)
							int sx_lo = iceil(dpx - xr); if (sx_lo < sx_min) sx_lo = sx_min;
							int sx_hi = ifloor(dpx + xr); if (sx_hi > sx_max) sx_hi = sx_max;

							size_t yz_offset = z_offset + (size_t)(sy - off1) * dim0;
							double dyz2 = dy2 + dz2;

							for (int sx = sx_lo; sx <= sx_hi; sx++) {
								double dx = dpx - sx;
// … (sqrt for host / device)
								double q = distance_norm * h_inv;
								double W = W_norm * utility::dense::sph_kernel::W_value(dense_type, q);

								float d = static_cast<float>(W * value);

								size_t gindex = yz_offset + (size_t)(sx - off0);

								if (!near_zero(d)) {
#ifdef SPACE_GPU_DEVICE_COMPILE
									atomicAdd(data_density + gindex, d);
#else
#pragma omp atomic
									data_density[gindex] += d;
#endif
								}
// … (weight buffer data_temp += 1 or W for --dense-norm 1/2, same atomic pattern)
```

*Explanation.* `fill_voxels` is the core of dense mode and is shared verbatim by the CPU loop (`convert_to_dense_grid_cpu`, `convert_vdb_kernel.cpp`, lines 361–482, OpenMP `schedule(dynamic, 64)`) and the CUDA/HIP kernel (`convert_to_dense_grid_kernel_cuda`, `convert_vdb_kernel.cu`, lines 369–467, one thread per particle). Three optimisations are visible:

- the hoisted normalisation;
- the clipping of the z/y ranges to the window;
- the analytic x range per row.

Only the atomic primitive differs between CPU and GPU. Lines 212–241, before this excerpt, contain the single-voxel fast path for supports below one voxel.

### Excerpt 7: choosing the voxel manager

`src/data_processing.cpp`, lines 759–779 and 805–823.

```cpp
		//Dense
		if (space_data.extracted_type == common::SpaceData::ExtractedType::eDense) {
			grid_main.type = common::vdb::VDBParticleType::eDense;

#ifdef WITH_GPU_CUDA
			if (from_cl.use_gpu) 
			{
				grid_main.dense_grid = std::make_shared<common::vdb::dense::VoxelGPUDenseManager>();
			}
			else 
#endif			
			{
				grid_main.dense_grid = std::make_shared<common::vdb::dense::VoxelCPUDenseManager>();
			}

			// Allocate data_temp only if per-voxel weight normalization is needed (must match grid_main_sum in reduction());
			// eVoxelVolume divides by a constant at finalize and needs no weight buffer
			bool allocate_data_temp = (space_data.dense_norm == common::SpaceData::DenseNorm::eCount ||
				space_data.dense_norm == common::SpaceData::DenseNorm::eSPHInterpolation);
			grid_main.dense_grid->create(space_data.bbox_dim, space_data.bbox_dim, space_data.bbox_dim, allocate_data_temp);
		}
// …
#ifdef WITH_GPU_CUDA			
			if (from_cl.use_gpu) {
				// …
				auto gpu_manager = std::make_shared<common::vdb::sparse::VoxelGPUManagerSortReduce>();
				if (cache.gpu_chunk > 0)
					gpu_manager->init_capacity(cache.gpu_chunk + std::min(n, grid_voxels));
				else
					gpu_manager->init_capacity(std::max(n + n / 2, (size_t)1));
				grid_main.sparse_grid = gpu_manager;
			}
```

*Explanation.* The managers are chosen at run time from the request (dense or sparse), the CLI (`--gpu`, `--nanovdb`, `--cub`) and the block type: scalar uses the `Float` managers, `--no-norm-value` vectors use the `Float3` managers. Everything after `create_grid` works through the `VoxelDenseManager` / `VoxelSparseManager` interfaces. With `HIP`, `WITH_GPU_CUDA` is defined internally and the same branch runs.

### Excerpt 8: GPU sparse accumulation with CUB

`src/common/sparse_common.cu`, lines 438–466.

```cpp
					// map -> key/value
					{
						int block = 256;
						int grid = (num_voxels + block - 1) / block;
						GPU_KERNEL_TIME_START(voxelsToKeyValue);
						voxelsToKeyValue <<<grid, block >>> (d_inVoxels, num_voxels, d_keys, d_vals);
						GPU_KERNEL_TIME_END(voxelsToKeyValue);
					}

					CUDA_CHECK_ERROR(cudaFree(d_inVoxels));

					// sort by key (pairs)
					GPU_CUB_TIME_START(DeviceRadixSort_SortPairs);
					cub::DeviceRadixSort::SortPairs(d_sort_temp, m_sort_temp_bytes,
						d_keys, d_keys_alt,
						d_vals, d_vals_alt,
						num_voxels);
					GPU_CUB_TIME_END(DeviceRadixSort_SortPairs);

					// reduce-by-key (sum values for identical keys)
					CustomSum op_sum;
					GPU_CUB_TIME_START(DeviceReduce_ReduceByKey);
					cub::DeviceReduce::ReduceByKey(d_reduce_temp, m_reduce_temp_bytes,
						d_keys_alt, d_keys_out,
						d_vals_alt, d_vals_out,
						d_num_out,
						op_sum,
						num_voxels);
					GPU_CUB_TIME_END(DeviceReduce_ReduceByKey);
```

*Explanation.* Particles become `(packed 63-bit voxel key, value)` pairs. A radix sort makes equal voxels adjacent, and reduce-by-key sums them. The result is a compact sorted voxel list without any hash table or atomics. On AMD, `cub::` resolves to `hipcub::` through `gpu_device_compat.h`. The temporary storage is sized once in `init_capacity`.

### Excerpt 9: request reception, broadcast and validation (TCP server)

`src/data_communication.cpp`, lines 467–471, 500–516 and 521–552.

```cpp
		// Every field received here MUST also be MPI_Bcast below — a field seen only
		// by rank 0 silently diverges across ranks (this happened to
		// particle_radius_multiplier before).
		if (from_cl.world_rank == 0) {
			if (from_cl.remote) {
// … (16 recv_data_data calls in wire order, see technical-documentation.md §7)
		// Broadcast all parameters to all MPI processes
		MPI_Bcast((char*)&space_data.bbox_min[0], sizeof(float) * 3, MPI_BYTE, 0, MPI_COMM_WORLD);
		MPI_Bcast((char*)&space_data.bbox_max[0], sizeof(float) * 3, MPI_BYTE, 0, MPI_COMM_WORLD);
		MPI_Bcast((char*)&space_data.bbox_dim, sizeof(int), MPI_BYTE, 0, MPI_COMM_WORLD);
// … (13 further MPI_Bcast lines, one per field)
		if (from_cl.remote) {
			if (space_data.bbox_dim < 1) {
				if (from_cl.world_rank == 0)
					printf("Warning: client requested grid dim %d, clamping to 1\n", space_data.bbox_dim);
				space_data.bbox_dim = 1;
			}
// … (object_size, dense_type and dense_norm range checks)
			// A dense extraction with no splat kernel would silently produce an
			// (almost) empty grid: W_norm(eNone) == 0 for every radius >= 1 voxel.
			if (space_data.extracted_type == common::SpaceData::ExtractedType::eDense &&
				space_data.dense_type == common::SpaceData::DenseType::eNone) {
				if (from_cl.world_rank == 0)
					printf("Warning: dense extraction with dense_type=none would be empty, using Cubic\n");
				space_data.dense_type = common::SpaceData::DenseType::eCubic;
			}
		}
```

*Explanation.* Only rank 0 owns the socket, but all ranks must run the conversion with identical parameters. Every field is therefore broadcast, and the validation is executed on every rank, so all ranks clamp in the same way. The comment records a real v1 defect: a field that was not broadcast made the ranks diverge.

### Excerpt 10: sparse binary-tree reduction

`src/data_processing.cpp`, lines 1128–1201 (the GPU-aware branches are omitted).

```cpp
				// Logarithmic reduction: pair-wise merging in a tree structure
				for (int step = 1; step < from_cl.world_size; step *= 2) {
					if (from_cl.world_rank % (2 * step) == 0) {
						// Receiving rank: merge data from partner
						if (from_cl.world_rank + step < from_cl.world_size) {
// … (#if WITH_CUDA_AWARE_MPI: receive into device memory and merge on the GPU)
							{
								common::vdb::VDBParticles nanogrid_recv;
								nanogrid_recv.type = common::vdb::VDBParticleType::eVector;
								
								size_t ns = 0;
								mpi_recv(&ns, sizeof(ns), MPI_BYTE, from_cl.world_rank + step, 0);
								nanogrid_recv.vector_grid.resize(ns);

								mpi_recv(nanogrid_recv.vector_grid.data(), ns, MPI_BYTE, from_cl.world_rank + step, 0);
								convert_vdb_base->merge_grid(grid_main_sum, nanogrid_recv);
							}
						}
					}
					else if (from_cl.world_rank % (2 * step) == step) {
						// Sending rank: serialize and send grid to partner
// … (raw particles: RawParticles::serialize; GPU-aware: serializeGPU into device memory)
							{
								std::vector<uint8_t> grid_handle_main;
								grid_main_sum.sparse_grid->serialize(grid_handle_main);

								size_t ns = grid_handle_main.size();
								mpi_send(&ns, sizeof(ns), MPI_BYTE, from_cl.world_rank - step, 0);
								mpi_send(grid_handle_main.data(), ns, MPI_BYTE, from_cl.world_rank - step, 0);
							}
						}

						break; // This rank is done participating
					}
				}
```

*Explanation.* At distance `step`, ranks whose index is an odd multiple of `step` send their serialised grid to `rank − step`, and then stop. After ⌈log₂ P⌉ steps, rank 0 holds the merged grid. Transfers are size-prefixed and chunked by `mpi_send` and `mpi_recv`. Merging is delegated to `merge_grid`, which dispatches on the grid type. That function lacks a CUB branch, which explains finding F-1 in [verification.md](verification.md#6-findings-and-open-issues).

### Excerpt 11: BSPACE operator and exact-length socket reads

`blender_addons/bspace/bspace_panel.py`, lines 594–610 and 2407–2415.

```python
class BSPACE_OT_ExtractData(bpy.types.Operator):
    bl_idname = "bspace.extract_data"
    bl_label = "Extract Data"

    def execute(self, context):
        try:
            context.scene.bspace.extract_data(context)
        except Exception as e:
            print(f"Error occurred: {e}")
            #reconnect
            context.scene.bspace.disconnect(context)
            context.scene.bspace.connect(context)

            #try again
            context.scene.bspace.extract_data(context)

        return {'FINISHED'}
```

```python
    def recvall(self, channel, expected_length):
        data = bytearray()
        while len(data) < expected_length:
            chunk = channel.recv(expected_length - len(data))
            if not chunk:
                raise ConnectionError(
                    "connection closed while reading %d bytes, got %d" % (expected_length, len(data)))
            data.extend(chunk)
        return data
```

*Explanation.* Operators are thin wrappers. The logic lives in the `BSPACE` class, stored as `context.scene.bspace`. `extract_data` packs the 80-byte request with `struct.pack` in the wire order and reads the response with `recvall`. It then writes the payload to the temporary directory and imports it according to the file type. Because the server answers each Data request in full before reading the next message, one reconnect and retry is enough to recover from a dropped tunnel. A truncated payload raises `ConnectionError` instead of producing a corrupt file.
