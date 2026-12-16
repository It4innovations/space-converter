# Space Converter v2: functional requirements analysis

**Document purpose:** states what Space Converter v2 (SpaceConverter + BSPACE) does and must do: scope, actors, use cases, functional and non-functional requirements, constraints. Every requirement is traced to the implementing source modules and to the tests that check it.
**Version:** 2.0.1 · Back to the [documentation index](index.md)

The requirements below were derived from the implemented code (version 2.0.1), the developer notes (`docs/release_notes/SpaceConverter_Dev_Notes_Release1.md`, `..._Release2.md`) and the project wiki. They describe the delivered behaviour of version 2.0.1, not a wish list. Where behaviour is limited or not verified, this is stated.

---

## 1. Purpose and scope

### 1.1 Problem

Astrophysical and cosmological simulation codes write very large snapshots: up to tens of billions of particles or AMR cells, in code-specific formats spread over many files. General-purpose visualisation tools cannot read most of these formats directly. Converting the data into a renderable volume needs three things:

- the domain science (SPH kernels, smoothing lengths, unit conventions);
- parallel computing (the data does not fit one node);
- a way to steer the conversion interactively from a 3D tool.

### 1.2 Purpose

Space Converter v2 converts such simulation output into volumetric grids (OpenVDB, NanoVDB and others) that Blender/Cycles, CyclesPhi and VTK tools can render. It provides:

1. a parallel converter, `space_converter` (C++17, MPI + OpenMP, optional CUDA/HIP), with readers for 12 input data types;
2. a TCP server mode for interactive, region-of-interest extraction;
3. a Blender add-on, BSPACE, which is the user interface for that interaction;
4. auxiliary command-line utilities for VDB/NanoVDB inspection and conversion.

### 1.3 Scope

| In scope | Out of scope |
|---|---|
| Reading the listed simulation formats on CPU nodes, distributed over MPI ranks | Running or modifying the simulations |
| Particle-to-voxel conversion (sparse, dense SPH), normalisation, filtering, region selection | Rendering itself (done by Blender/Cycles or CyclesPhi) |
| Output as files and over TCP | The CyclesPhi render server and the BRaaS-HPC RenderEngine add-on (separate projects; only their interface to SpaceConverter is described) |
| BSPACE: connection, extraction, import, shading helpers, VDB tools | Physical post-processing beyond deposition (e.g. unit conversion to cgs, radiative transfer) |
| Build and run profiles for the clusters used by the project | Packaging as binary installers |

### 1.4 Definitions

| Term | Meaning |
|---|---|
| Particle type | A family of particles or cells in a snapshot (e.g. Gas, Dark matter, AMR leaf cells); integer id defined by the reader |
| Block | A per-particle data field (e.g. Coordinates, Density, Velocities); integer id defined by the reader |
| Sparse grid | One voxel per particle (no smoothing), values of particles in the same voxel are summed |
| Dense grid | `grid-dim³` array; each particle is splatted with an SPH kernel over its support radius |
| Object space | The `[0, object_size]³` cube (default 1000) onto which the dataset's cube-symmetrised bounding box is mapped; BSPACE works in this space |
| Rank 0 | The MPI rank that owns the TCP socket and the final result |

---

## 2. Actors

| Actor | Description | Main interactions |
|---|---|---|
| **Simulation scientist** (domain user) | Produces the snapshots and wants to explore them visually: fields, regions, time evolution | `--info`; extraction from BSPACE (local mode); choosing kernels, normalisation, filters; animation |
| **Visualisation specialist** | Produces high-quality renders and videos (fly-throughs, galleries) | Batch conversion of selected regions at high resolution; BSPACE shading; remote rendering with CyclesPhi |
| **HPC operator / developer** | Builds and deploys the converter on clusters and maintains it | CMake configuration, cluster scripts, job launch, GPU binding, tests |
| BSPACE add-on (system actor) | Client of the TCP protocol | Info / BBOX / Data / Exit messages |
| `cyclesphi_space` (external system) | Render server that relays BSPACE requests and consumes the grids | Same TCP protocol as BSPACE, towards the converter |

---

## 3. Use cases

### UC-1 Batch conversion

- **Actor:** visualisation specialist or HPC operator.
- **Precondition:** SpaceConverter is built with the reader for the data type.
- **Flow:**
  1. Run `space_converter --data-type T <reader args> --info` to list particle types and blocks.
  2. Run with `--export-data TYPE BLOCK`, a grid size, the extraction mode (sparse, or dense with a kernel and normalisation), an optional region (`--bbox`, `--bbox-sphere`, `--bbox-orig`), value transforms and filters, and output options. The run uses P MPI ranks, optionally with `--gpu`.
  3. The converter loads its partition on every rank, converts, reduces on rank 0, writes the file(s) and exits.
- **Result:** `.vdb` / `.nvdb` / `.cub`, optional dense `.raw`/`.vti`, or particle `.bin`/`.part.vdb`/`.part.vtp` files.
- **Related:** FR-01…FR-38, FR-49…FR-51.

### UC-2 Interactive local mode with BSPACE

- **Actor:** simulation scientist.
- **Precondition:** the converter is started in server mode on the cluster, with no `--export`/`--info`. An SSH tunnel to its `--port` exists if needed. BSPACE is installed in Blender 5.0 or newer.
- **Flow:**
  1. In BSPACE, Connect. The add-on sends Info and lists the type/block pairs.
  2. Create a BBOX (a cube object), or use Find BBOX: the converter returns the extent of the selected particle type.
  3. Choose grid dimension, extraction type, kernel, normalisation, radius multiplier and value filters. Press Extract Data.
  4. All ranks convert the region and rank 0 returns the grid bytes with value ranges.
  5. BSPACE imports the volume (NanoVDB via the `nano2vdb` tool), attaches a generated volume material and draws a legend. Raw particles become a point cloud or Geometry-Nodes instances.
  6. Repeat with other regions or resolutions (zoom-in). The data stays loaded in the converter.
- **Result:** volumes in the Blender scene, rendered locally with EEVEE or Cycles.
- **Related:** FR-14, FR-39…FR-48.

### UC-3 Remote mode with CyclesPhi

- **Actors:** visualisation specialist; external system `cyclesphi_space`.
- **Flow:** as UC-2, with two differences:
  - BSPACE connects to `cyclesphi_space`, which forwards the requests to the converter and keeps the returned grid in its XML scene.
  - The BRaaS-HPC RenderEngine add-on sends the camera to `cyclesphi_space` and displays the rendered images. Blender shows only `BSPACE_INTERACTIVE_BBOX`.
- **Result:** interactive rendering of volumes too large to transfer to the PC.
- **Related:** FR-39…FR-41, FR-48. The relay and the rendering are implemented outside this repository.

### UC-4 Animation (time series)

- **Actor:** simulation scientist or visualisation specialist.
- **Flow:**
  1. Start the converter with `--anim START END STEP` and a snapshot path containing `{}` (printf-style patterns for RAMSES/BHAC). One MPI rank is used per frame.
  2. In batch mode, every rank converts its frame and writes its own file.
  3. In server mode, BSPACE chooses the animation type:
     - **AllPath:** files are written and their path is returned, and Blender imports a volume sequence;
     - **AllMerge:** the frames are merged into one result;
     - **FrameExtract:** one frame is extracted per request. BSPACE can register a `frame_change_post` handler that extracts automatically when the timeline frame changes.
- **Result:** a per-frame volume sequence in Blender, or files.
- **Related:** FR-49, FR-50.

### UC-5 Build, deploy and validate on a cluster

- **Actor:** HPC operator.
- **Flow:**
  1. Clone with submodules.
  2. Adapt a script from `scripts/space_converter/<cluster>/` and configure the CMake options (readers, GPU back end, GPU-aware MPI).
  3. Build and install.
  4. Run `tests/run_smoke_tests.sh` and, on GPU nodes, `tests/run_gpu_tests.sh`.
- **Related:** NFR-02, NFR-05, NFR-08.

---

## 4. Functional requirements

Priority: **M** = mandatory core function, **O** = optional, enabled by a build option. Status: **I** = implemented and covered by an automated or recorded test; **I\*** = implemented, covered only by the supplementary checks of this package or by recorded cluster validation; **L** = implemented with a known limitation (see [verification.md §6](verification.md#6-findings-and-open-issues)).

### 4.1 Input readers

| ID | Requirement | Prio | Status |
|---|---|---|---|
| FR-01 | The converter shall select the reader with `--data-type` from GADGET, GADGET_SIMPLE, CHANGA_TIPSY, CHANGA_NCHILADA, HACC_GENERICIO, HACC_BIN, HACC_VTU, IPIC3D_HDF5, PLUTO_VTK, RAMSES, BHAC, FIL, FIL_GRACE. An unknown type or a type not compiled in shall stop with an error. | M | I |
| FR-02 | Read OpenGADGET3 snapshots through the bundled OpenGADGET3 I/O layer (6 particle types, Format 2, tuning parameters `--max-mem-size`, `--buffer-size`, `--part-alloc-factor`, `--bh-count`). | M | I |
| FR-03 | Read GADGET Format-2 snapshots (single- or multi-file) with a simplified reader (`GADGET_SIMPLE`), including mass-table handling and per-type block presence. | M | I |
| FR-04 | Read ChaNGa Tipsy files (gas, dark, star; optional auxiliary arrays via `--filter-in`) in either byte order. | M | I |
| FR-05 | Read ChaNGa NChilada directories (XDR field files, gas/dark/star families). | M | I |
| FR-06 | Read HACC GenericIO files with configurable position, velocity, mass, density and smoothing-length field names. | O (`WITH_HACC`) | I |
| FR-07 | Read HACC binary files; derive the 6 particle types from the mask bits. | O (`WITH_HACC`) | I |
| FR-08 | Read iPIC3D HDF5 restart output: up to 4 species, electromagnetic fields, charge density, pressure tensor; options `--cycle`, `--particles-group`, `--no-grid`, `--periodic-pad`, `--num-files`, `--settings-file`. | O (`WITH_IPIC3D`) | I |
| FR-09 | Read PLUTO legacy VTK rectilinear grids (cell-centred scalars, optional `--scalar-names`). | O (`WITH_PLUTO`) | I |
| FR-10 | Read RAMSES output directories: AMR leaf cells, particle families (DM, Star, Cloud, Debris, Other) and sinks. Options: `--ramses-levelmax`, `--ramses-filter`, `--no-gas`, `--no-particles`. | O (`WITH_RAMSES`) | I |
| FR-11 | Read BHAC native block-AMR snapshots with the run's `.par` file; convert MKS/spherical/Cartesian coordinates; radial range selection. | O (`WITH_BHAC`) | I\* (validated against real snapshots per the developer notes; no automated test) |
| FR-12 | Read FIL / Einstein Toolkit Carpet HDF5 3D output with refinement hierarchy (finest level wins), ghost-zone handling, variable/iteration/level selection, vector groups. | O (`WITH_FIL`) | I |
| FR-13 | Read GRACE HDF5 volume output (block-structured AMR) with dataset, level and region selection, mirroring and block-size override. | O (`WITH_FIL_GRACE`) | I |
| FR-14 | `--info` (and the TCP Info message) shall list every available particle-type/block pair with names and ids, aggregated over all ranks. | M | I |
| FR-15 | Each reader shall distribute its input (particles, files, patches or blocks) over the MPI ranks; the result shall not depend on the number of ranks beyond floating-point rounding. | M | I |

### 4.2 Particle-to-voxel conversion

| ID | Requirement | Prio | Status |
|---|---|---|---|
| FR-16 | Compute the global bounding box of the exported type with MPI. Pad it by one unit and symmetrise it to a cube whose edge is the longest axis. `--bbox-orig` shall replace it with a fixed data-space box. | M | I |
| FR-17 | Restrict extraction to an object-space zoom box (`--bbox` / BSPACE BBOX) and optionally to a world-space sphere (`--bbox-sphere`); translate positions with `--offset-position`. | M | I |
| FR-18 | Deposit the selected block as a scalar: the reader's scalar value or vector magnitude, or component N (`--block-comp`), optionally decoded from log10 (`--block-exp10`) and scaled (`--block-scale`). With `--no-norm-value`, vector blocks shall be stored as 3-component grids. | M | I\* |
| FR-19 | Skip particles whose value is outside `[--filter-min, --filter-max]` (inclusive). | M | I\* |
| FR-20 | Sparse mode (`--dense-type 0`): map each particle to one voxel and sum the values of particles that share a voxel. | M | I |
| FR-21 | Dense mode: splat each particle over its support sphere with one of the SPH kernels Cubic (1), Quintic (2), Wendland C2 (3), C4 (4), C6 (5), C8 (6). The kernel weights are normalised in voxel units; a support below one voxel deposits into a single voxel. | M | I |
| FR-22 | Particle radius: native smoothing length by default; scaled by `--radius-mult`; replaced by `--radius-const` (voxels); or computed from the k nearest neighbours (`--calc-radius-neigh N` with nanoflann or cudaKDTree, including SPH density from the same neighbours). Radii can be saved and reloaded (`--calc-radius-neigh-file`). | M (k-NN: O) | I |
| FR-23 | Dense normalisation `--dense-norm`: 0 none, 1 divide by contributing-particle count, 2 SPH interpolation (divide by the kernel-weight sum), 3 divide by the voxel volume. Non-finite results shall become 0. | M | I |
| FR-24 | `--simple-density`: deposit weight 1 per particle (number density); implies dense mode. | M | I\* |
| FR-25 | `--dense-loop-over-voxels`: compute the dense grid per voxel from a KD-tree query of nearby particles. | O (`WITH_CUDAKDTREE`) | L (GPU path verified; CPU path produced an empty grid, see verification §6) |
| FR-26 | Optional particle ordering before deposition: by radius (`--sort-by-radius`) and/or Morton order (`--sort-by-non-overlap`); results shall equal the unsorted run within tolerance. | M | I |
| FR-27 | `--skip-cache-manager`: on the CPU path, stream particles from the reader in chunks instead of caching them, with results equal to the cached run. The option shall be ignored, with a note, when GPU, sorting, k-NN or raw export need the cache. | M | I |

### 4.3 Grids and output formats

| ID | Requirement | Prio | Status |
|---|---|---|---|
| FR-28 | Write OpenVDB files: scalar grid named `density`, fog-volume class, voxel size = object-space voxel edge, translation that preserves the region placement. | M (`WITH_OPENVDB`, default ON) | I |
| FR-29 | Write NanoVDB files (`--nanovdb`), also in builds without OpenVDB. | M | I |
| FR-30 | Write the CUB sparse format (`--cub`): GPU sort/reduce output for sparse grids; host-side serialisation for dense grids. | M | L (multi-rank sparse merge gap, see verification §6) |
| FR-31 | Additionally write the dense grid as RAW float32 (`--dense-file 1`) or VTK ImageData `.vti` (`--dense-file 2`, needs VTK). | M | I |
| FR-32 | Export particles instead of a grid (`--raw-particles 1` RAW, `2` OpenVDB points, `3` VTK PolyData). | M | I |
| FR-33 | Output location and naming: `-o/--output-path`, `-f/--output-file` (base name; frame/rank suffix and extension appended), `--save-mpi-rank` (per-rank partial grids). | M | I\* |

### 4.4 Parallel execution

| ID | Requirement | Prio | Status |
|---|---|---|---|
| FR-34 | Reduce dense grids with chunked `MPI_Reduce` to rank 0 (value and, for norms 1/2, weight buffers on all ranks). Reduce sparse grids and raw particles by a binary tree of serialise/send/merge steps. | M | I |
| FR-35 | Use OpenMP threads within each rank for caching, bbox, deposition and finalisation. | M | I |
| FR-36 | With `--gpu`, perform deposition on an NVIDIA (CUDA) or AMD (HIP) GPU. Results shall equal the CPU path of the same binary within floating-point tolerance. Raw-particle export falls back to the CPU. | O (`WITH_GPU_CUDA` / `WITH_GPU_HIP`) | I |
| FR-37 | With GPU-aware MPI enabled at build time, reduce dense grids and merge CUB sparse grids directly from device buffers. | O (`WITH_CUDA_AWARE_MPI` / `WITH_HIP_AWARE_MPI`) | I\* (recorded validation on Barbora and LUMI) |
| FR-38 | GPU streaming: when the particle cache does not fit the device, or with `--gpu-chunk N`, upload the particles in chunks with double buffering; results equal the resident run. | O | I\* |

### 4.5 TCP server and protocol

| ID | Requirement | Prio | Status |
|---|---|---|---|
| FR-39 | Without `--export`/`--info`, load the data once, listen on `--port` (default 5000) on rank 0 and serve any number of requests and successive client connections until the process is terminated. | M | I |
| FR-40 | Support the messages Info (1), BBOX (3), Data (2) and Exit (−1) with the fixed binary layout documented in [technical-documentation.md §7](technical-documentation.md#7-tcp-protocol). Rank 0 shall broadcast every request field to all ranks. | M | I |
| FR-41 | Validate request values on every rank: clamp grid dimension and object size, replace unknown kernel or normalisation ids, use Cubic for dense requests without a kernel. | M | I |
| FR-42 | Respond with file type (0–5), payload size and bytes, value ranges (particle values and reduced grid) and frame count; wait for the client acknowledgement. | M | I |

### 4.6 BSPACE add-on

| ID | Requirement | Prio | Status |
|---|---|---|---|
| FR-43 | Provide preferences for server, port (default 5000), temporary directory and the paths of `nano2vdb`, `vdb_merge`, `vdb2histo` and `vdb2png`. | M | I\* |
| FR-44 | Connect and disconnect, discover the type/block list (Find Types) and show it as a selectable list. | M | I\* |
| FR-45 | Manage the extraction region: Create BBOX, Select BBOX, Find BBOX (server-side extent of a type), BBOX from viewport, Move BBOX to cursor/click, zoom helper. | M | I\* |
| FR-46 | Extract Data with grid dimension, BBOX size, extraction type, kernel, normalisation, radius multiplier, value filters and animation settings. Import OpenVDB directly, NanoVDB via `nano2vdb`, paths as volume sequences, raw particles as native point cloud or Geometry-Nodes instances. Save CUB payloads as `.cub` with a "not importable" message. | M | I\* |
| FR-47 | Generate a volume material (Principled Volume, Map Range, Color Ramp) driven by the received min/max or by fixed "Shader From Min/Max". Draw a colour legend in the viewport. Store extraction metadata on the imported object. | M | I\* |
| FR-48 | Provide tools: merge selected VDB files, histogram of a VDB grid, slice to PNG with the material's colour ramp, dark world environment, interactive bbox object `BSPACE_INTERACTIVE_BBOX` when no volume is imported (remote mode). | M | I\* |

### 4.7 Animation and utilities

| ID | Requirement | Prio | Status |
|---|---|---|---|
| FR-49 | `--anim START END STEP`: rank r loads frame `START + STEP·r` (`{}` or printf pattern in the input path) as a single-rank reader. | M | I\* |
| FR-50 | Animation result types AllPath (per-frame files, path returned), AllMerge (merged result) and FrameExtract (one frame per request). BSPACE can extract on frame change. | M | I\* |
| FR-51 | Utilities: `vdb_merge`, `vdb2histo`, `vdb2png`, `vdb2nano`, `nano2vdb`, `nano2float3`. | M (OpenVDB-dependent ones need `WITH_OPENVDB`) | I\* |
| FR-52 | Command-line validation: unknown flags, missing operands, invalid numbers, out-of-range enum values and non-positive grid sizes shall stop with an error; the extraction mode shall be independent of flag order; conflicting modes shall be rejected. | M | I |

---

## 5. Non-functional requirements

| ID | Category | Requirement | Evidence |
|---|---|---|---|
| NFR-01 | Scalability | Load and convert datasets of 10¹⁰–10¹¹ particles by distributing them over many MPI ranks and nodes. Reductions are chunked to avoid the 2³¹ MPI count limit. | Published runs: HACC Farpoint 1.86·10¹⁰ particles, ChaNGa 1.22·10¹⁰, OpenGADGET3 6.7·10¹⁰ (figures in [index.md](index.md#5-selected-figures)); scaling charts on Karolina, Polaris and Aurora (LDAV 2025 / VisGap 2026 material). The developer notes mention 6144-rank runs. |
| NFR-02 | Platforms | Build on Linux (HPC and workstations), macOS (Apple Silicon) and Windows (MSVC, MS-MPI). Provide profiles for Karolina, Barbora, LUMI (G/C/D), Leonardo, Polaris, Aurora and CS P06. | `scripts/space_converter/*`, wiki installation pages; Windows build used in [verification.md](verification.md) |
| NFR-03 | GPU portability | One kernel source for CPU, CUDA and HIP. GPU-aware MPI is optional and off by default because unsupported MPI stacks fail at run time. | `src/utility/gpu_device_compat.h`, `src/common/hip/*.cpp` |
| NFR-04 | Memory | Particle cache about 32 B per particle, avoidable with `--skip-cache-manager`. Only the exported type is cached in batch mode. GPU streaming keeps device memory independent of the particle count. | Developer notes: 547 GB snapshot on 2 instead of 4 LUMI-G nodes; `data_cache.h` |
| NFR-05 | Accuracy | CPU vs GPU, 1 vs N ranks, cached vs streaming and sorted vs unsorted results agree within floating-point tolerance. Bit identity is not required, because the accumulation order differs. | T4, T6, T11, G1–G8, E17 |
| NFR-06 | Robustness | Invalid CLI input stops cleanly. Invalid TCP requests are clamped, not fatal. Reader exceptions abort all ranks with `MPI_Abort` instead of hanging. | `args_processing.cpp`, `data_communication.cpp`, `main.cpp` |
| NFR-07 | Interoperability | Standard outputs: OpenVDB, NanoVDB, VTK; the scalar grid is named `density` as a fog volume, which Blender and Cycles read directly. The protocol uses native little-endian fixed-size fields on 64-bit systems. | FR-28…FR-32, FR-40 |
| NFR-08 | Maintainability | Readers sit behind one abstract interface; feature-gated modules compile independently; CMake package export (`find_package(space_converter)`); smoke and GPU test drivers registered with CTest. | `src/common/convert_vdb.h`, `CMakeLists.txt`, `tests/` |
| NFR-09 | Usability | The BSPACE panel exposes all per-request parameters. `-h` prints every option with defaults and examples. Run-time notes are printed when an option has no effect. | `bspace_panel.py`, `usage()` |
| NFR-10 | Licensing | GPL-3.0-or-later for the project code. Third-party components keep compatible licences (Apache-2.0, BSD, Argonne open-source). | `LICENSE`, README, [index.md §7](index.md#7-licences) |
| NFR-11 | Observability | Rank-local timing of every pipeline stage (`LOG_MeasureStart/Stop`). Optional MERIC energy instrumentation. Verbose logging only on request (`SPACE_CONVERTER_VERBOSE`). | `src/utility/logging.*` |

---

## 6. Constraints and assumptions

1. **MPI is mandatory.** The executable always calls `MPI_Init`; a single process is a one-rank MPI job.
2. **Endianness and word size.** The TCP protocol and the raw-particle serialisation use native byte order and `size_t` = 8 bytes. Both endpoints must be 64-bit little-endian, which holds on all supported platforms. There is no protocol version field.
3. **Blender version.** BSPACE 2.0.1 requires Blender 5.0 or newer. Earlier versions of the add-on are not drop-in compatible.
4. **Units.** Values are deposited in the reader's code units. RAMSES, BHAC, FIL and GRACE expose code-unit quantities, and mass is computed from coordinate cell volume. Interpreting physical densities is the user's responsibility.
5. **Region semantics.** The zoom box is given in object space relative to the cube-symmetrised dataset box. For animations, `--bbox-orig` should be used to keep the mapping fixed across frames.
6. **Animation.** One MPI rank is used per frame. Dense grids are not reduced across frames.
7. **Remote mode.** It depends on the external `cyclesphi_space` and the BRaaS-HPC RenderEngine add-on. Their versions must be compatible with the protocol described here.
8. **Security.** The TCP server has no authentication or encryption. It is meant to be reached through SSH tunnels inside a cluster allocation.
9. **CUB output.** No client imports it: BSPACE saves it but does not load it. It is intended for GPU-side consumers.

---

## 7. Traceability matrix

Test identifiers:
- **T1–T11**: `tests/run_smoke_tests.sh`.
- **G1–G14**: `tests/run_gpu_tests.sh`.
- **E1–E20**: supplementary checks run for this package ([verification.md §4.3](verification.md#43-supplementary-functional-checks-e1e20)).
- **Rec.**: validation recorded in the developer notes on clusters.

"–" means no automated test.

| Requirement | Source module(s) | Test(s) |
|---|---|---|
| FR-01 | `src/data_processing.cpp` (`init_converter`), `src/args_processing.cpp` | T1, T10 |
| FR-02 | `src/gadget/gadget_convert_vdb.*`, `gadget_extract_iolib.*`, `src/gadget/utility/OpenGadget3` | T10 gadget_gas, gadget_dark_mass |
| FR-03 | `src/gadget/gadget_simple_*` | T2, T3, T4, T6, T9, T11 |
| FR-04 | `src/changa/changa_tipsy_*`, `src/changa/utility/structures` | T10 tipsy_gas, tipsy_dark |
| FR-05 | `src/changa/changa_nchilada_*`, `src/changa/utility/xdr` | T10 nchilada_gas, nchilada_dark |
| FR-06 | `src/hacc/hacc_genericio_*`, `src/hacc/utility/GenericIO` | T10 genericio |
| FR-07 | `src/hacc/haccbin_*` | T10 haccbin |
| FR-08 | `src/ipic3d/*` | T10 ipic3d_sp0, ipic3d_sp1 |
| FR-09 | `src/pluto/*` | T10 pluto |
| FR-10 | `src/ramses/*` | T10 ramses_gas/dm/old/young/sink |
| FR-11 | `src/bhac/*` | – (Rec.: real snapshots) |
| FR-12 | `src/fil/*` | T10 fil_* (10 checks) |
| FR-13 | `src/fil_grace/*` | T10 fil_grace_* (10 checks) |
| FR-14 | `src/data_processing.cpp` (`print_info`), `ConvertVDBBase::get_types_and_blocks`, `data_communication.cpp` (`send_info`) | T8, E20 |
| FR-15 | reader `init_lib` implementations | T4, T10 fil_np2, fil_grace_np2, G8 |
| FR-16 | `data_processing.cpp` (`find_bbox`), `ConvertVDBBase::iolib_find_bbox` | T9, E12 |
| FR-17 | `src/common/convert_vdb_kernel.h` (`process_particle`) | G2b, E10 |
| FR-18 | `ConvertVDBBase::find_particle_values`, `set_block_*` (`convert_vdb.cpp`) | T10 fil_vel / fil_grace_bvec (magnitude), E7, E8 |
| FR-19 | `process_particle` | E9 |
| FR-20 | `convert_vdb_kernel.{cpp,cu}` (`convert_to_sparse_grid_*`), `sparse_common.*` | T2, T3, G1 |
| FR-21 | `convert_vdb_kernel.h` (`fill_voxels`), `src/utility/dense_utility.h` (kernels) | T4, G2, E1 |
| FR-22 | `get_particle_radius` (`convert_vdb_kernel.h`), `ConvertVDBBase::calculate_radius_by_*`, `src/utility/nanoflann_tool.*`, `cudakdtree_tool.cu` | T5, G5, G6, E15, E16 |
| FR-23 | `normalize_dense_values` (`convert_vdb.cpp`), `finalize_grid` | T11 (norm 2), T4 (norm 0), E2 (norms 1, 3) |
| FR-24 | `process_particle`, `fill_voxels` | E11 |
| FR-25 | `convert_to_dense_grid_loop_over_voxels_*` (`convert_vdb_kernel.{cpp,cu}`), `ConvertVDBBase::build_voxel_kdtree` | G9, E18 (CPU, fails), E18b (GPU) |
| FR-26 | `CacheManager::sort_particles_by_*` (`data_cache.{cpp,cu}`) | G4 |
| FR-27 | `init_converter` (streaming decision), `ConvertVDBBase::convert_iolib_to_grid` | T6 |
| FR-28 | `sparse_common.cpp` (`VoxelOpenVDBManager`), `ConvertVDBBase::dense_to_openvdb`, `save_vdb` | T2, E5 |
| FR-29 | `VoxelNanoVDBManager`, `dense_to_nanovdb` | G10, E6 |
| FR-30 | `sparse_common.cu` (`VoxelGPUManagerSortReduce`), `serialize_dense_to_cub` (`data_processing.cpp`) | G13 (1 rank); multi-rank check in verification §4.4 (fails, F-1) |
| FR-31 | `save_raw_volume`, `save_vti_volume` (`data_processing.cpp`) | T4, T6 (RAW), E3 (VTI) |
| FR-32 | `raw_common.h`, `save_raw_particles_to_vdb/_vtp`, `convert_to_raw_particles_cpu` | G14, E4 |
| FR-33 | `save_vdb`, `FromCL::output_file` | E5, E13 |
| FR-34 | `data_processing.cpp` (`reduction`), `data_communication.cpp` (`mpi_reduce`, `mpi_send/recv`), `ConvertVDBBase::merge_grid` | T4, T11, G8 |
| FR-35 | OpenMP pragmas in `convert_vdb*.cpp`, `data_cache.cpp` | timing runs (verification §5) |
| FR-36 | `convert_vdb_kernel.cu`, `dense_common.cu`, `sparse_common.cu`, `data_cache.cu`, `src/common/hip/*` | G1–G14 |
| FR-37 | `reduction` (CUDA-aware branches), `mpi_reduce` | Rec. (Barbora build B, LUMI build C) |
| FR-38 | `CacheManager` stream buffers, `choose_gpu_chunk` (`data_processing.cpp`) | E17 |
| FR-39 | `src/main.cpp` (server loops), `init_communication`, `TcpConnection` (`submodules/braas-hpc-renderengine`) | T8, G11 |
| FR-40 | `wait_on_message`, `send_info`, `recv_requested_bbox`, `send_bbox`, `recv_requested_data` | T8, G11 |
| FR-41 | `recv_requested_data` (validation block) | – (August 2026 code review, [verification.md §3](verification.md#3-code-review-of-august-2026)) |
| FR-42 | `send_vdb`, `send_path` | T8, G11 |
| FR-43 | `blender_addons/bspace/bspace_pref.py` | – (manual) |
| FR-44 | `bspace_panel.py` (`BSPACE_OT_Connect`, `find_particle_data_types`), `bspace_remote.py` | – (manual; protocol side T8) |
| FR-45 | `bspace_panel.py` (`create_bbox`, `find_bbox`, `BSPACE_OT_*BBOX*`) | – (manual) |
| FR-46 | `bspace_panel.py` (`extract_data`, `extract_raw_part`) | – (manual; videos in [index.md §4](index.md#4-videos)) |
| FR-47 | `bspace_panel.py` (`set_vdb_shader*`, `draw_callback_px`) | – (manual) |
| FR-48 | `bspace_panel.py` (`merge_vdb`, `vdb2histo`, `vdb2png`, `set_world_environment`) | – (manual); utilities E19 |
| FR-49 | reader `init_lib` (anim branches), `format_filename` | E14 |
| FR-50 | `main.cpp`, `reduction`, `send_path`, BSPACE `frame_change_callback` | – (AllMerge/FrameExtract via TCP not tested) |
| FR-51 | `src/utility/vdb_merge.cpp`, `vdb2histo.cpp`, `vdb2png.cpp`, `vdb2nano.cpp`, `nano2vdb.cpp`, `nano2float3.cpp` | E6b, E6c, E19 |
| FR-52 | `src/args_processing.cpp` (`parse_args`, `next_arg`, `kReaderFlags`) | T1 |

**Coverage summary.** All 12 readers except BHAC, the core sparse/dense paths, MPI reduction, GPU equivalence and the TCP protocol are covered by the repository's automated suites. The supplementary checks E1–E20 add coverage for:

- the remaining kernels and normalisations;
- block decoding and filters;
- output formats and naming;
- animation;
- the radius file;
- GPU streaming;
- the utilities.

Two areas have no automated coverage: the BSPACE add-on, which is verified manually (the videos show it in use), and the remote-mode chain through `cyclesphi_space`.
