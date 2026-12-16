# Space Converter v2: technical documentation (design and principles)

**Document purpose:** describes how Space Converter v2 is designed and why: architecture, modules, data structures, algorithms, GPU design, communication protocol, BSPACE add-on, build system, changes from version 1 and the main design decisions.
**Version:** 2.0.1 · Back to the [documentation index](index.md)

Sources:

- the code of version 2.0.1;
- the developer notes in the repository: `docs/release_notes/SpaceConverter_Dev_Notes_Release1.md` (v1 specification), `docs/release_notes/SpaceConverter_Dev_Notes_Release2.md` (v1 → v2 changes).

File references are relative to the repository root.

---

## 1. System context

The software has three parts in this repository and uses two external systems:

| Part | Language | Location | Role |
|---|---|---|---|
| `space_converter` | C++17, CUDA/HIP | `src/` | Parallel reader, voxeliser and server |
| BSPACE add-on 2.0.1 | Python (Blender `bpy`) | `blender_addons/bspace/` | Interactive client and scene builder in Blender ≥ 5.0 |
| Utilities | C++17 | `src/utility/*.cpp` | `vdb_merge`, `vdb2histo`, `vdb2png`, `vdb2nano`, `nano2vdb`, `nano2float3` |
| *CyclesPhi `cyclesphi_space`* | external | github.com/It4innovations/cyclesphi | Remote render server; relays BSPACE requests and renders the grids (remote mode) |
| *BRaaS-HPC RenderEngine* | external | `submodules/braas-hpc-renderengine` + separate add-on | TCP transport class `TcpConnection` used by the converter; remote viewport add-on |

![Operating modes](images/architecture_modes.svg)

*Figure 1. Batch, local and remote operating modes.*

## 2. Architecture

### 2.1 Process model

`space_converter` is a single SPMD MPI program.

- Every rank runs the same `main()` (`src/main.cpp`), loads a disjoint part of the input and processes every request on its part.
- Rank 0 has two extra roles. It is the only TCP endpoint, and it owns the final reduced result, which it sends or saves. In animation mode every rank saves its own frame.
- Inside each rank, OpenMP threads parallelise the loops over particles and voxels. Alternatively, with `--gpu`, the deposition runs on one GPU per rank.

The program lifecycle (`src/main.cpp`, `run()`):

1. `init_mpi`. With a GPU build, a CUDA context is created on device 0 *before* `MPI_Init`, so that UCX/MPI can probe CUDA safely.
2. `parse_args` fills `FromCL` (run configuration) and `SpaceData` (request state).
3. `init_converter` creates the reader adapter, calls `init_lib` (each rank reads its part) and builds the particle cache. It then optionally computes k-NN radii, uploads to the GPU, sorts particles and builds the voxel KD-tree.
4. `print_info` aggregates the type/block availability matrix over all ranks.
5. Outer loop (one iteration per TCP client; a single iteration in batch mode):
   1. `init_communication`: rank 0 listens on `--port`.
   2. `find_bbox`: global bounding box.
   3. Inner loop: `wait_on_message`. Rank 0 receives a message type and broadcasts it, then:
      - **Info:** `send_info`.
      - **BBOX:** `recv_requested_bbox` → `find_bbox(type)` → `send_bbox`.
      - **Data** (or batch mode): `recv_requested_data` → `create_grid` → `convert_to_grid` → `find_minmax_value` → optional per-rank save → `reduction` → `finalize_grid` → `find_minmax_reduced_value` → `send_vdb`, or `save_vdb` (+ `send_path` for per-frame animation).
      - **Exit** or socket error: leave the inner loop, close the socket and wait for the next client.
6. `deinit_converter`, `close_mpi`. Any `std::exception` is reported and turned into `MPI_Abort`, so the other ranks do not wait forever in a collective.

### 2.2 Conversion pipeline

![Conversion pipeline](images/conversion_pipeline.svg)

*Figure 2. Readers → particle cache → per-request conversion → voxel managers → MPI reduction → finalisation → output.*

The pipeline has two levels:

- **Once per run** (expensive I/O and preprocessing): reading, caching, k-NN radii, sorting, GPU upload.
- **Once per request** (cheap, so it can be repeated interactively): region, resolution, kernel, normalisation, filters → conversion → reduction → output.

This split is what makes interactive zooming possible on datasets that take minutes to load.

### 2.3 Module map

Sizes are line counts in version 2.0.1.

| Module | Files | Lines | Responsibility |
|---|---|---|---|
| Entry point | `src/main.cpp` | 231 | Lifecycle, server loops, exception → `MPI_Abort` |
| Arguments | `src/args_processing.{h,cpp}` | 905 | `FromCL`, `parse_args`, `usage`, validation, reader-flag whitelist, extraction-mode derivation |
| Pipeline | `src/data_processing.{h,cpp}` | 2 266 | `init_converter`, `find_bbox`, `create_grid`, `convert_to_grid`, `reduction`, `finalize_grid`, `save_*`, GPU chunk sizing, dense → CUB serialisation |
| Communication | `src/data_communication.{h,cpp}` | 969 | Chunked MPI send/recv/reduce, MPI init/finalise, TCP message handlers |
| Data model | `src/common/data_common.h`, `raw_common.h` | 666 | `SpaceData`, enums, `VDBParticles`, `VoxelDenseManager`, `VoxelSparseManager`, `RawParticles`, file-type ids |
| Converter base | `src/common/convert_vdb.{h,cpp}` | 2 092 | `ConvertVDBBase`: reader interface, cache filling, k-NN radius drivers, conversion dispatch, merge, dense → OpenVDB/NanoVDB, bbox |
| Conversion kernels | `src/common/convert_vdb_kernel.{h,cpp,cu}` | 2 883 | Shared host/device functions (`get_particle_radius`, `fill_voxels`, `process_particle`), CPU loops, CUDA kernels, voxel-centric loops |
| Particle cache | `src/common/data_cache.{h,cpp,cu}` | 867 | `CacheManager`: per-type arrays, GPU mirrors, streaming buffers, sorts |
| Dense managers | `src/common/dense_common.{h,cpp,cu}` | ~450 | `VoxelCPUDenseManager`, `VoxelGPUDenseManager` |
| Sparse managers | `src/common/sparse_common.{h,cpp,cu}` | 2 300 | OpenMP hash, NanoVDB, OpenVDB and GPU sort/reduce (CUB) managers; voxel key packing |
| HIP wrappers | `src/common/hip/*.cpp` | 4 files | `#include` the `.cu` sources for the AMD build |
| Readers | `src/gadget`, `changa`, `hacc`, `ipic3d`, `pluto`, `ramses`, `bhac`, `fil`, `fil_grace` | ~17 000 own code | One `ConvertVDB<Format>` adapter + `*_extract_iolib` I/O layer per format; bundled third-party I/O under `*/utility` |
| Utilities | `src/utility/` | ~5 000 | SPH kernels (`dense_utility.h`), k-NN tools (`nanoflann_tool`, `cudakdtree_tool.cu`), GPU compatibility and logging, timing (`logging.*`), stand-alone VDB tools |
| Add-on | `blender_addons/bspace/*.py` | 3 002 | Preferences, panel, operators, TCP client, import, shading |
| Tests | `tests/` | 2 719 | Generators, protocol client, comparison tool, smoke and GPU drivers |

## 3. Data structures

![Data model](images/data_model.svg)

*Figure 3. Core classes and their relations.*

### 3.1 Configuration and request state

- **`FromCL`** (`src/args_processing.h`). Settings fixed for the run: data type, output path/file, port (default 5000), output format switches (`use_nanovdb`, `use_cub`), GPU switches (`use_gpu`, `gpu_chunk`), k-NN back end, streaming and sorting switches, and MPI rank/size.
- **`common::SpaceData`** (`src/common/data_common.h`). Everything that can change per request (the TCP fields) plus derived state.

| Enum | Values |
|---|---|
| `MessageType` | Exit −1, Empty 0, Info 1, Data 2, BBOX 3 |
| `DenseType` | None 0, Cubic 1, Quintic 2, WendlandC2 3, WendlandC4 4, WendlandC6 5, WendlandC8 6 |
| `DenseNorm` | None 0, Count 1, SPHInterpolation 2, VoxelVolume 3 |
| `ExtractedType` | Sparse 0, Dense 1, Particle 2 |
| `ExtractedParticleType` | None 0, RAW 1, VDB 2, VTP 3 |
| `ExtractedDenseType` | None 0, RAW 1, VTI 2 |
| `AnimType` | None 0, AllPath 1, AllMerge 2, FrameExtract 3 |
| `FileTypeIdentifier` (wire) | NONE 0, OPENVDB 1, NANOVDB 2, PATH 3, RAW_PART 4, CUB 5 |

### 3.2 Coordinate spaces

The kernel header documents the coordinate spaces (`src/common/convert_vdb_kernel.h`, lines 72–95). There are four:

| Space | Definition |
|---|---|
| World | Reader positions (minus `--offset-position`) |
| Normalised | `p_norm = (p − bbox_min_orig) / bbox_size_orig ∈ [0,1]` over the cube-symmetrised dataset box |
| Object | `p_norm · object_size` (default 1000). BSPACE's BBOX and `--bbox` live here. |
| Voxel | `p_vox = p_norm · bbox_dim / s`, with `s = ‖bbox_max − bbox_min‖ / (object_size·√3)` the zoom factor (1 for the full box) |

The derived quantities are:

- `len2pix = bbox_dim / (s · bbox_size_orig)`, the world → voxel factor;
- `transform_scale = s · object_size / bbox_dim`, the voxel edge in object units, used as the VDB voxel size.

A dense grid is a `bbox_dim³` window at `offset = bbox_min_norm · bbox_dim / s` inside the full voxel space. Sparse grids store absolute voxel coordinates.

### 3.3 Particle cache (`CacheManager`, `src/common/data_cache.h`)

The cache is filled once by `ConvertVDBBase::find_particle_positions()`. For each particle type it holds compact arrays:

- positions (float xyz);
- radii, masses and densities;
- `particles_reader_id_per_ptype[t][k]`, which maps the compact slot k back to the reader's global id;
- `particles_id_ordered_per_ptype[t]`, the iteration order: a permutation of compact slots, rewritten by the sorts.

`values_particles` holds the selected block for the exported type. It is cached by `(type, block)` so repeated requests do not re-read it.

The code keeps two id spaces strictly apart. Reader accessors take global ids; kernels index the cache with compact slots. Mixing them was the cause of the "particle type > 0 is broken" defect found in the August 2026 review, fixed in v2.

GPU mirrors (`d_*`) are created by `copy_particles_to_gpu()` *after* the k-NN radius computation. Streaming buffers (two pinned host sets and two device sets) support chunked GPU conversion. In batch mode only the exported type is cached (`cache_ptype`), and only it is uploaded (`gpu_ptype`). The cache costs about 32 B per particle. `--skip-cache-manager` leaves the arrays empty and pulls particles from the reader in chunks of 1 M.

### 3.4 Result containers and voxel managers

`VDBParticles` (`data_common.h`) is the per-request result. It holds:

- `type`: eDense, eVector (serialised bytes), eNanoVDB, eOpenVDB, eCUB or eRawParticles;
- `dense_grid`: `shared_ptr<VoxelDenseManager>`;
- `sparse_grid`: `shared_ptr<VoxelSparseManager>`;
- `raw_particles` and `vector_grid` (bytes).

The pipeline holds three instances, `grid_main` (local), `grid_main_sum` (reduced) and `grid_main_final` (serialised).

The managers are:

- **Dense:** `VoxelDenseManager` holds `data_density`, optionally `data_temp` (the weight sum, allocated only for norms 1 and 2), `dims[3]` and `offset[3]`. The index is `x + y·X + z·X·Y`. Subclasses: `VoxelCPUDenseManager`, and `VoxelGPUDenseManager` (device buffers `d_data_density`/`d_data_temp`, optionally managed memory, host↔device synchronisation).
- **Sparse:** the `VoxelSparseManager` interface: `init`, `insertOrUpdate`, `serialize`/`deserialize`, `merge` (with another manager or with bytes), `set_transform`, `mem_size`, `clear`. Implementations (`src/common/sparse_common.h`):
  - `VoxelOpenVDBManager<Float|Float3>`: an OpenVDB grid, used by default on the CPU.
  - `VoxelNanoVDBManager<Float|Float3>`: a NanoVDB build grid, selected with `--nanovdb`.
  - `VoxelGPUManagerSortReduce`: a GPU key/value array reduced with CUB, used with `--gpu`.
  - `VoxelOpenMPManager`: a hash table with open addressing. It is in the code but `create_grid` does not currently select it.
- **Voxel key:** `packCoord3(x,y,z)` packs three signed coordinates into a 64-bit key with 21 bits per axis, biased by 2²⁰. Coordinates outside ±2²⁰ are clamped, not wrapped (`sparse_common.h`, lines 49–122).
- **CUB serialisation:** a metadata header, followed by 64-bit-aligned keys and float values. Keys start at byte offset 80; the voxel count is read from bytes 72–75 by the test driver.
- **Raw particles:** `RawParticles` is a vector of `ParticleData {name, num_comp, values}`. It serialises with `size_t` counts in native byte order, and merging appends fields by name (`src/common/raw_common.h`).

## 4. Algorithms

### 4.1 Global bounding box (`find_bbox`, `src/data_processing.cpp`, lines 675–747)

Each rank scans the cached positions of the requested type; this is OpenMP min/max, or a CUDA kernel. The results are combined with `MPI_Allreduce`. The box is padded by one unit outward (floor/ceil) and turned into a cube whose integer edge is the longest axis. The cube is centred on the original box: the centre is computed before either bound is overwritten, which fixed a v1 bug. `--bbox-orig` replaces the data box without padding. For a BBOX request the type's box is mapped into the full dataset's object space with the same uniform scale.

### 4.2 Per-particle filtering (`process_particle`, `convert_vdb_kernel.h`)

The same inline function runs on the CPU and the GPU. It:

1. skips particles not in the requested frame (FrameExtract);
2. applies the position offset;
3. normalises the position;
4. rejects particles outside the zoom box, extended by the particle radius for dense grids so that kernels reaching into the box still contribute;
5. applies the optional sphere (`--bbox-sphere`);
6. reads the value: block value, or 1 in simple-density mode or for block 0 (positions);
7. rejects values outside `[filter_min, filter_max]`;
8. returns normalised and voxel coordinates.

Block decoding happens earlier, when `values_particles` is filled (`find_particle_values`). It selects the component (`--block-comp`) or the scalar/magnitude, decodes `10^v` (`--block-exp10`, with −∞ → 0) and applies `--block-scale`.

### 4.3 Sparse deposition

Each accepted particle produces one `(voxel key, value)` pair; values of identical keys are summed.

- On the CPU, the OpenVDB and NanoVDB managers accumulate the values directly.
- On the GPU, all pairs are written to device arrays. `VoxelGPUManagerSortReduce::insertOrUpdate` then runs `cub::DeviceRadixSort::SortPairs` and `cub::DeviceReduce::ReduceByKey` (`src/common/sparse_common.cu`, lines 419–473). The result is a compact array of unique voxels.

### 4.4 Dense SPH deposition (`fill_voxels`, `convert_vdb_kernel.h`, lines 146–324)

For a particle at voxel-space position **p**, with support radius *h* in voxels (§4.5) and value *v*, the function adds to every voxel centre **x** with `|p − x| < h`:

```
data_density[x] += v · W(|p − x| / h, 1/h)
data_temp[x]    += 1            (norm 1, count)  or  W  (norm 2, SPH weight)
W(u, 1/h) = C_d · h^(−3) · f(u),   u = r / h ∈ [0, 1)
```

Kernel shapes `f(u)` and 3D normalisation constants `C_d` (`src/utility/dense_utility.h`). All kernels have compact support `u < 1`.

| id | Kernel | f(u) for u < 1 | C₃ |
|---|---|---|---|
| 1 | Cubic spline | 1 − 6u² + 6u³ (u < ½); 2(1 − u)³ (u ≥ ½) | 8/π |
| 2 | Quintic spline | (1−u)⁵ − 6(⅔−u)⁵ + 15(⅓−u)⁵, piecewise | 2187/(40π) |
| 3 | Wendland C2 | (1−u)⁴ (1 + 4u) | 21/(2π) |
| 4 | Wendland C4 | (1−u)⁶ (1 + 6u + 35/3 u²) | 495/(32π) |
| 5 | Wendland C6 | (1−u)⁸ (1 + 8u + 25u² + 32u³) | 1365/(64π) |
| 6 | Wendland C8 | (1−u)¹⁰ (5 + 50u + 210u² + 450u³ + 429u⁴) | 357/(64π) |

Because the weights are normalised in voxel units, the sum of W over the voxels approximates 1 per particle. The implementation is optimised in four ways:

- `C_d · h^(−3)` is evaluated once per particle, not once per voxel.
- The z and y ranges are clipped to the intersection of the support sphere with the allocated window. Within each row, the x range is clipped analytically to `|x − p_x| < √(h² − dy² − dz²)`.
- A support below one voxel deposits the whole value into a single voxel with W = 1. This fast path keeps the total deposited value exact at low resolution.
- Updates use `#pragma omp atomic` on the CPU and `atomicAdd` on the GPU. The same source is compiled for both.

### 4.5 Particle radius (`get_particle_radius`)

The radius is chosen in this order:

1. `--radius-const R` (> 0): fixed R voxels.
2. Otherwise the per-particle radius from the cache: the reader's smoothing length, or the k-NN estimate. Non-finite or negative values become 0.
3. The radius is scaled by `--radius-mult M` (or the BSPACE "Radius Multiplier") when M ≠ 0, and converted to voxels with `len2pix`.

**k-NN radius and density** (`--calc-radius-neigh K`; `ConvertVDBBase::calculate_radius_by_nanoflann` / `_by_cudakdtree`; `src/utility/nanoflann_tool.cpp`, `cudakdtree_tool.cu`):

- A KD-tree is built per particle type.
- Each particle queries K + 1 neighbours, so the query particle itself is included.
- The radius is the distance to the K-th neighbour.
- The density is `ρ_i = Σ_j m_i · W(d_ij/h_i, 1/h_i)`, followed by the kernel-specific finite-neighbour bias correction. For Wendland C2 that correction is `ρ − 0.0294·(K/100)^(−0.977)·m·C·h^(−3)`. The query particle's mass stands in for every neighbour's mass, an approximation documented at all three estimate sites.
- With several ranks, the point clouds circulate around the ranks and every query keeps its candidate list across the rounds. The results are extracted after the last round; v1 discarded them each round. Transfers are chunked. On GPUs without GPU-aware MPI the exchange is staged through host memory.
- `CONVERTER_KNN_MAX_RADIUS` limits the radius in the CUDA KD-tree mode.
- Radii can be written to and read from per-type files `<base>.<type>.bin`.

### 4.6 Normalisation (`normalize_dense_values`, `src/common/convert_vdb.cpp`, lines 1156–1190)

This runs after the reduction, once per grid:

| `--dense-norm` | Operation | Typical meaning |
|---|---|---|
| 0 | none | Σ v·W: a kernel-weighted sum (e.g. mass → mass per voxel when *v* is mass) |
| 1 | ÷ Σ 1 | Mean value of the particles that touch the voxel |
| 2 | ÷ Σ W | SPH interpolation of a field (Shepard-normalised) |
| 3 | ÷ `transform_scale³` | Value per object-space voxel volume; independent of zoom and resolution |

Non-finite results (for example 0/0) are set to 0. Norm 3 needs no weight buffer.

### 4.7 Ordering, streaming and voxel-centric mode

- `--sort-by-radius` orders particles by radius. `--sort-by-non-overlap` orders them along a Morton (Z-order) curve, so that consecutive threads touch nearby voxels and atomic contention drops. Both permute only the compact order, so the result is unchanged within rounding. CPU and GPU (`thrust`) implementations exist.
- `--skip-cache-manager` (CPU only) streams 1 M-particle chunks from the reader through the same kernels. It costs a second pass over the input and saves the cache memory. It is ignored when GPU, sorting, k-NN or raw export need random access.
- GPU streaming (`--gpu-chunk N`, or automatic): `choose_gpu_chunk` (`data_processing.cpp`, from line 140) estimates the device memory of a resident cache. If that does not fit within 90 % of the free memory, or N > 0 is given, particles are gathered in sort order into pinned buffers. They are uploaded on a separate stream, double-buffered against the conversion of the previous chunk.
- `--dense-loop-over-voxels` (needs `--calc-radius-neigh`, `WITH_CUDAKDTREE`) inverts the dense loop. A float4 KD-tree of particle positions is built once. Each voxel then queries its K nearest particles and sums their SPH contributions, with no atomics. The GPU implementation (`fill_voxel_queries_kernel`, `runQuery_float4_kernel`, `accumulate_voxel_sph_kernel` in `convert_vdb_kernel.cu`) produced the expected grid in our checks. The CPU implementation produced an empty grid ([verification.md §6](verification.md#6-findings-and-open-issues)).

### 4.8 Value ranges

Two ranges travel with every result:

- `min/max_value`: the extrema of the particle values that passed the filters. They are the same on the CPU and the GPU, and empty ranks report neutral values.
- `min/max_value_reduced`: the extrema of the final grid.

BSPACE uses the reduced range for the shader mapping and the legend. Alternatively the user can fix the range ("Shader From Min/Max"), so that zooming does not change the colours.

## 5. Parallel and GPU design

![Parallel decomposition](images/parallel_decomposition.svg)

*Figure 4. Decomposition over MPI ranks, per-rank compute, and the two reduction schemes.*

### 5.1 MPI

- **Input decomposition** is reader-specific. Examples: contiguous particle ranges (HACC binary, where the last rank takes the remainder; Tipsy partial reads), AMR/hydro/particle files (RAMSES), patches balanced by point count (FIL), contiguous block ranges (GRACE), assigned leaf blocks (BHAC). In animation mode a rank reads one frame as a single-rank reader.
- **Collectives:**
  - `MPI_Bcast` of each request field;
  - `MPI_Allreduce` for the bbox, value ranges and particle count;
  - `MPI_Reduce(SUM)` for dense grids. Both buffers are reduced when present, and every rank must take part: the v1 code checked a rank-0-only buffer, which deadlocked.
- **Sparse/raw reduction:** a binary tree. At step `s = 1, 2, 4, …`, rank `r` with `r mod 2s = s` serialises its grid and sends it to `r − s`, which deserialises and merges it (`reduction`, `data_processing.cpp`, lines 1126–1201). This takes ⌈log₂ P⌉ steps for any P.
- **Large messages:** `mpi_send`, `mpi_recv` and `mpi_reduce` (`data_communication.cpp`, lines 58–148) split transfers into chunks of at most 2·10⁹ elements, because MPI counts are 32-bit.
- **Logging:** timing calls contain no barriers, so they can be used in stages entered by rank 0 only. Timings are rank-local.

### 5.2 GPU back ends

- **Single source.** `src/utility/gpu_device_compat.h` maps the CUDA runtime API onto HIP and aliases `cub` to `hipcub`. The AMD build compiles thin `src/common/hip/*.cpp` files that `#include` the corresponding `.cu` sources, so no kernel code is duplicated. `WITH_GPU_HIP` defines `WITH_GPU_CUDA` internally; the two options are mutually exclusive at configuration time.
- **Shared device code.** `fill_voxels`, `process_particle`, `get_particle_radius` and the SPH kernels are `__host__ __device__`, so the CPU and the GPU execute the same arithmetic. Device kernels use double-precision `pow` to match the CPU normalisation.
- **Kernels.** One thread per particle for sparse and dense deposition, with `atomicAdd` into the dense grid. Atomic CAS gives per-particle min/max with the same semantics as the CPU.
- **Dense GPU manager.** Device buffers, optional managed memory (`WITH_CUDA_MALLOCMANAGED` / `WITH_HIP_MALLOCMANAGED`), and explicit `to_device`/`from_device`.
- **Sparse GPU manager.** CUB radix sort and reduce-by-key (§4.3). Capacity is sized from the exported type's particle count (×1.5), or from chunk + unique voxels in streaming mode.
- **GPU-aware MPI** (`WITH_CUDA_AWARE_MPI` / `WITH_HIP_AWARE_MPI`). Dense `MPI_Reduce` runs on device pointers. CUB sparse grids are serialised into, and merged from, device buffers (`serializeGPU`/`deserializeGPU`). On non-root ranks a dummy receive buffer of the same memory type is passed, because Cray MPICH chose its algorithm from it and deadlocked on LUMI. Without these options the data is staged through host memory.
- **KD-trees.** cudaKDTree (`WITH_CUDAKDTREE`) works on GPU or host. It is CUDA-only; HIP builds use nanoflann.
- **Device binding** is left to the launch scripts, one rank per GPU or GCD: `scripts/space_converter/karolina/gpu.sh`, `lumi/gpu.sh` (`ROCR_VISIBLE_DEVICES`), `polaris/gpu_bind_polaris.sh`.

## 6. Output generation (`finalize_grid`, `save_*`)

- **Dense grids:** normalised, then converted to an OpenVDB `FloatGrid`, a NanoVDB build grid or the CUB layout. Zero and non-finite voxels are not activated. The grid is named `density`, has the fog-volume class and a transform of `transform_scale` with the window offset.
- **Sparse grids:** serialised by their manager. For CUB the reduced extrema are also computed.
- **Files:** `<output-path>/<Type>_<Block>` or `-f <name>`, plus a frame/rank suffix for per-rank and animation files (e.g. `Gas_Masses_0_00001.vdb`) and the extension: `.vdb`, `.nvdb`, `.cub`; dense `_<X>_<Y>_<Z>_float.raw` or `.vti`; particles `.bin`, `.part.vdb` or `.part.vtp`. The particle `.bin` is also written when another particle format is chosen.
- **Animation:** with AllPath every rank saves its frame and rank 0 returns the path of its file and the frame count. BSPACE imports the sequence.

## 7. TCP protocol

![TCP sequence](images/tcp_sequence.svg)

*Figure 5. Message sequence between BSPACE, the converter's rank 0 and the other ranks, and the remote-mode relay through `cyclesphi_space`.*

**Transport.** The converter uses `TcpConnection` from the braas-hpc-renderengine submodule; the add-on uses a Python `socket`.

- One IPv4 stream socket; rank 0 is the listening side and accepts one client at a time.
- `TCP_NODELAY` is set and send buffers are enlarged.
- Fields are native-endian: `int` and `float` are 4 bytes, `size_t` is 8 bytes. Both ends must be 64-bit little-endian.
- The client reads with an exact-length loop (`recvall`) and raises an error on a short read.
- The wire layout is mirrored as comments in `src/data_communication.cpp` (`recv_requested_data`) and `blender_addons/bspace/bspace_panel.py` (`extract_data`).

| Message (client → converter) | Payload | Response (converter → client) | Then |
|---|---|---|---|
| Info `int 1` | – | `int anim_type, anim_start, anim_end, text_size; char text[text_size]`, one line `particle;type_id;block;block_id` per available pair | client `int ack` |
| BBOX `int 3` | `int particle_type, block_name_id` | `float bbox_min[3], bbox_max[3]` (object space) | client `int ack` |
| Data `int 2` | 80 bytes: `float bbox_min[3], bbox_max[3]; int bbox_dim; float grid_transform; int particle_type, block_name_id, extracted_type, dense_type, dense_norm; float object_size, particle_radius_multiplier, filter_min, filter_max; int frame, anim_type, anim_task_counter` | `int file_type; size_t size; byte data[size]; float min, max, min_reduced, max_reduced; int frames` | client `int ack` |
| Exit `int −1` | – | – (socket closed; the server waits for the next client) | – |

**Validation.** Every request field is broadcast to all ranks and validated identically on every rank. Grid dimension < 1 becomes 1, object size ≤ 0 becomes 1000, unknown kernel or normalisation ids are replaced, and dense extraction without a kernel uses Cubic.

**What the CLI controls.** Options that the protocol does not carry still apply to every request. Examples are `--nanovdb`, `--cub`, `--radius-const`, `--block-*`, `--calc-radius-neigh`, `--gpu` and `--bbox-orig`.

**Versioning.** There is no protocol version field. Compatibility is kept by never reordering fields: the v1 `particle_fix_size` slot now carries the radius multiplier, and file type 5 was appended.

**Remote mode.** `cyclesphi_space` speaks the same protocol to the converter (`--space-server`, `--space-server-port`) and accepts BSPACE on `--space-port`. It replaces the volume object named by `CYCLES_VOLUME_GEOM`/`CYCLES_VOLUME_ATTR` in its scene with each received grid. Camera and image transfer to Blender use the separate BRaaS-HPC RenderEngine protocol.

## 8. BSPACE add-on architecture

| File | Content |
|---|---|
| `__init__.py` | `bl_info` (name BSpace, version 2.0.1, Blender 5.0.0, View3D > Sidebar > BSpace); registers preferences, then panels |
| `bspace_pref.py` | `AddonPreferences`: server name, port (default 5000), local temp directory, paths of `nano2vdb`, `vdb_merge`, `vdb2histo`, `vdb2png` |
| `bspace_remote.py` | `connect_to_server`: opens the socket |
| `bspace_panel.py` | Property groups, the `BSPACE` worker class, operators, UI lists, panels, handlers |

Main elements of `bspace_panel.py`:

- **`BSPACE_PG_SETTINGS`** (scene property `view_pg_bspace`). Grid dimension, BBOX size, extraction type, dense type and normalisation, particle visualisation mode (Geometry Nodes or Point Cloud), radius multiplier, filter min/max, density display scale, Shader From Min/Max, animation settings (type, frame, start, end, task counter, Register Export), slice axis and number, and path replacement. The path replacement is for paths returned by a remote file system.
- **`BSPACE` class** (scene attribute `bspace`). Holds the socket and implements:
  - `connect`/`disconnect` and `find_particle_data_types` (Info);
  - `find_bbox` (BBOX);
  - `extract_data` (Data request and import);
  - `extract_raw_part`, which deserialises `RawParticles` and builds a native point cloud or a Geometry-Nodes instancer with a generated material;
  - the shader builders `set_vdb_shader*`;
  - the VDB tools `merge_vdb`, `vdb2histo` and `vdb2png`, which call the C++ utilities through `subprocess`;
  - `set_world_environment`.
- **Operators** (`bspace.*`): `connect`, `disconnect`, `find_types`, `extract_data`, `load_data`, `create_bbox`, `select_bbox`, `find_bbox`, `calc_bbox_viewport`, `move_to_cursor`, `move_to_click`, `zoom`, `set_world_environment`, `merge_vdb`, `vdb2histo`, `vdb2png`, `merge_deselect_all`, `update_extracted_data`, `merge_select_data`, `select_from_list`. `extract_data` catches exceptions, reconnects once and retries.
- **Import paths by file type.**
  - OPENVDB: written to the temp dir, then `bpy.ops.object.volume_import`.
  - NANOVDB: `.nvdb` → `nano2vdb` → import.
  - PATH: optional prefix replacement, then a sequence import.
  - RAW_PART: point cloud or Geometry Nodes.
  - CUB: saved as `.cub` and reported as not importable.
  - With no payload (remote mode), the edge-only object `BSPACE_INTERACTIVE_BBOX` is created or updated.

  Every imported object carries the extraction metadata as custom properties: names, ids, ranges, frame and radius multiplier.
- **Shading.** A node material with Volume Info/Attribute → Map Range (min/max) → Color Ramp → Principled Volume/Emission. A `SpaceView3D` draw handler (`draw_callback_px`) samples the ramp and draws a legend with the reduced range and the field name.
- **Handlers.** `frame_change_post` triggers automatic extraction for animation; it is removed on unregister and restored on `load_post` when Register Export is enabled.

## 9. Build system

The root `CMakeLists.txt` requires CMake 3.20, C++17 and project version 2.0.1.

- **Always on:** `WITH_MPI`, `WITH_OPENMP`, `WITH_NANOVDB`. On Windows OpenMP uses `/openmp:llvm` and `/bigobj`.
- **Dependency paths** are cache variables: `OPENVDB_INCLUDE_DIRS`, `OPENVDB_LIBRARIES(_DEBUG)`, `TBB_*`, `NANOVDB_INCLUDE_DIRS`, `MPI_CUSTOM_LIBRARIES`, and optionally `VTK_INCLUDE_DIRS`/`VTK_LIBRARIES`. Debug or release libraries are selected with generator expressions.

| Option | Default | Effect |
|---|---|---|
| `WITH_OPENVDB` | ON | OpenVDB grids, OpenVDB-based utilities; needs TBB. OFF gives a NanoVDB-only build from the submodule headers |
| `WITH_HACC` | OFF | HACC GenericIO + binary readers, bundled GenericIO/SZ, static c-blosc |
| `WITH_IPIC3D`, `WITH_FIL`, `WITH_FIL_GRACE` | OFF | Readers; turn on `WITH_HDF5` |
| `WITH_PLUTO` | OFF | PLUTO reader; turns on `WITH_VTK` |
| `WITH_RAMSES`, `WITH_BHAC` | OFF | Readers (no external dependency) |
| `WITH_VTK`, `WITH_HDF5` | OFF | Lower-level switches (VTK also enables `.vti`/`.vtp` output) |
| `GADGET_READ_ID`, `GADGET_READ_ID64` | OFF | Read 32/64-bit GADGET particle ids |
| `WITH_NANOFLANN` | OFF | CPU k-NN (nanoflann submodule) |
| `WITH_CUDAKDTREE` | OFF | cudaKDTree k-NN and voxel-centric dense loop |
| `WITH_GPU_CUDA` | OFF | CUDA kernels and GPU managers (`CMAKE_CUDA_ARCHITECTURES`) |
| `WITH_CUDA_AWARE_MPI`, `WITH_CUDA_MALLOCMANAGED` | OFF | Device-buffer MPI; managed memory |
| `WITH_GPU_HIP` | OFF | Same kernels on AMD via HIP (`CMAKE_HIP_ARCHITECTURES`, default gfx90a); exclusive with CUDA |
| `WITH_HIP_AWARE_MPI`, `WITH_HIP_MALLOCMANAGED` | OFF | AMD equivalents |
| `WITH_MERIC` | OFF | MERIC energy instrumentation |
| `SPACE_CONVERTER_TESTS` | ON | Registers CTest `smoke_tests` (900 s timeout, `SC_BIN` set) |

**Targets.**

- Libraries: `space_common`, `gadget_converter`, `gadget_simple_converter`, `changa_tipsy_converter`, `changa_nchilada_converter`, `hacc_genericio_converter`, `haccbin_converter`, `ipic3d_hdf5_converter`, `pluto_vtk_converter`, `ramses_converter`, `bhac_converter`, `fil_converter`, `fil_grace_converter`, `nanoflann_tool`, `cudakdtree_tool`.
- Executables: `space_converter`, `vdb_merge`, `vdb2histo`, `vdb2png`, `vdb2nano`, `nano2vdb`, `nano2float3`.
- The install exports `space_converter_targets` with `space_converterConfig.cmake`, so that consumers (e.g. CyclesPhi) can call `find_package(space_converter CONFIG)`.

**Submodules.** `openvdb` (AcademySoftwareFoundation), `nanoflann` (jlblancoc), `cudaKDTree` (a fork), `c-blosc` (Blosc) and `braas-hpc-renderengine` (It4innovations).

## 10. Changes from version 1 to version 2

This section summarises `docs/release_notes/SpaceConverter_Dev_Notes_Release2.md`: the 107 commits after the Release1 baseline, plus later fixes up to version 2.0.1.

| Area | v1 | v2 |
|---|---|---|
| Grid containers | One monolithic container with embedded OpenVDB/NanoVDB/dense members | `VDBParticles` holding `VoxelDenseManager` / `VoxelSparseManager` implementations (CPU, OpenVDB, NanoVDB, GPU CUB) |
| Particle data | Arrays in `ConvertVDBBase`, repeated virtual reader calls | `CacheManager` with compact per-type indices, value caching, GPU mirrors, sorting, streaming |
| Kernels | CPU-only code paths | Shared `__host__ __device__` kernels for CPU, CUDA and HIP |
| GPU | cudaKDTree for k-NN only | Full GPU voxelisation (CUDA, HIP/ROCm), CUB sparse format, GPU-aware MPI, managed memory, chunked streaming |
| Readers | GADGET, GADGET_SIMPLE, CHANGA_TIPSY, CHANGA_NCHILADA, CSV, GENERICIO, HDF5, HACCBIN | CSV and generic HDF5 removed; HACC readers renamed `HACC_GENERICIO`/`HACC_BIN`; new IPIC3D_HDF5, PLUTO_VTK, RAMSES, BHAC, FIL, FIL_GRACE |
| Outputs | VDB, NanoVDB, dense raw, raw particles | + CUB, VTK ImageData (`.vti`), VTK PolyData (`.vtp`), OpenVDB points; custom names (`-f`) |
| Conversion options | particle fix size, 3 normalisations | radius multiplier vs constant radius, voxel-volume normalisation, block component/log10/scale, inclusive filters, fixed dataset bbox, voxel-centric loop, sorting modes, CPU streaming |
| CLI | permissive parsing (unknown flags ignored, order-dependent mode) | strict validation, order-independent mode derivation, feature-gated notes, default port 5000, `--server` removed |
| Transport | own `connection_tcp` | `TcpConnection` from braas-hpc-renderengine (submodule) |
| BSPACE | 0.3.0, Blender 4.2 | 2.0.1, Blender 5.0; point-cloud import, Geometry-Nodes instancing in the node tree, particle material, interactive bbox, fixed shader range, robust socket handling |
| Build | basic targets | installable CMake package, CTest registration, per-reader options, HIP, Windows/macOS fixes |
| Removed | – | multiresolution output (`WITH_MULTIRES`), `WITH_NO_DATA_TEMP`, Embree, `--rawpart2vdb`, `--dense2file` (now `--dense-file N`) |

**Correctness fixes in v2** (code review of August 2026, see [verification.md §3](verification.md#3-code-review-of-august-2026)):

- compact vs global particle ids, which broke every particle type > 0;
- k-NN candidate lists that were lost across MPI rounds;
- the radius multiplier that was not broadcast to all ranks;
- bbox symmetrisation;
- CPU/GPU min/max semantics;
- NanoVDB Float3 merge;
- stale GPU radii;
- multi-rank deadlocks: logging barriers, and the weight-grid reduction;
- several reader defects (PLUTO, GADGET_SIMPLE, NChilada, Tipsy, GenericIO, iPIC3D).

## 11. Design decisions

| Decision | Rationale | Consequence |
|---|---|---|
| Load once, serve many requests (server mode) | Reading 10¹⁰ particles takes minutes; region and resolution changes take seconds | Interactive zooming; the memory stays allocated while the server runs |
| Rank 0 is the only TCP endpoint; requests are broadcast | Simple, deterministic SPMD control flow | Rank 0 must hold the full reduced grid; the result size is bounded by rank-0 memory |
| Dense = window of `grid-dim³` in a zoomable voxel space | Fixed memory per request regardless of zoom; resolution follows the region | Deep zooms need large voxel indices (21-bit keys, clamped beyond ±2²⁰) |
| Sparse = one voxel per particle, sum | Cheap and exact for point-like data, needs no smoothing lengths | Not a continuous field; dense mode is used for smooth volumes |
| SPH weights normalised in voxel units, single-voxel fast path | Deposited totals are conserved at any resolution; small particles are not lost | `--dense-norm 3` converts to per-volume values |
| Shared host/device kernels and single-source HIP | Avoids CPU/GPU behavioural drift; one code for NVIDIA and AMD | Device code limits C++ features in those headers |
| Pluggable voxel managers behind small interfaces | CPU/GPU and output format chosen at run time without duplicating the pipeline | The interface still carries compatibility stubs; a full virtual redesign is deferred |
| Compact per-type cache with an explicit reader-id map | Sorting and GPU upload need dense arrays; readers keep their own ids | Two id spaces that must not be mixed (documented in `data_cache.h`) |
| Binary-tree reduction for sparse grids, `MPI_Reduce` for dense | Sparse grids have different topologies per rank; dense grids are aligned arrays | ⌈log₂ P⌉ serialise/merge steps |
| Native-endian binary protocol without a version field | Both endpoints are under project control; minimal overhead | New fields must be appended; clients must be updated together |
| Readers parse their own flags; `parse_args` whitelists them with their arity | Readers stay self-contained; unknown flags are still rejected | New reader flags must be added to `kReaderFlags` |
| Optional features as CMake switches | HPC sites lack some dependencies (HDF5, VTK, CUDA) | Smoke tests skip readers missing from the build |

## 12. Known limitations

These come from the code, the developer notes and the checks made for this package:

1. Dense grids are not reduced across animation frames. AllMerge merges only sparse and raw-particle results.
2. Sparse CUB output from several ranks is not merged without GPU-aware MPI: `merge_grid` has no CUB branch, and the effect was reproduced in [verification.md §6](verification.md#6-findings-and-open-issues).
3. The CPU variant of `--dense-loop-over-voxels` produced an empty grid in our checks; the GPU variant works.
4. BHAC has no synthetic test fixture.
5. BSPACE cannot import CUB, and its operation is verified manually only.
6. The protocol has no authentication or version negotiation.
7. Quantities are in code units. iPIC3D grid nodes are exposed as synthetic particles, which the review flagged as a design TODO (M5).
8. (Fixed) The help text and two test descriptions called `--dense-type 6` "Wendland C6"; they now follow the enum: 6 is Wendland C8, 5 is Wendland C6.
