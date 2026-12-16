# Space Converter v2: verification and validation

**Document purpose:** describes how Space Converter v2 is verified. It covers the test strategy and suites, the August 2026 code review and its fix status, the validation recorded on HPC clusters, and the test runs made for this documentation package on a Windows workstation, with the findings.
**Version:** 2.0.1 · Back to the [documentation index](index.md)

---

## 1. Summary

| Verification activity | Scope | Result |
|---|---|---|
| Code review "Full Code Analysis & Bug Hunt", August 2026 | All own sources, voxelisation path, readers, add-on, scripts | 5 HIGH + 12 MED core findings, 6 HIGH + 11 MED reader findings; all fixed except the deliberately deferred refactorings (§3) |
| Repository smoke suite (`tests/run_smoke_tests.sh`), current 2.0.1 build, this PC | T1–T6, T8–T11, all 12 readers except BHAC | **49 passed, 0 failed, 0 skipped** |
| Repository GPU suite (`tests/run_gpu_tests.sh`), current build, RTX 2080 Ti, this PC | G1–G6, G8–G14, CPU vs GPU of the same binary | **26 passed, 0 failed** |
| Supplementary functional checks E1–E20 (written for this package), current build, this PC | Options not exercised by the repository suites | **33 passed, 1 failed** (E18, CPU voxel-centric loop) |
| Additional multi-rank CUB check, this PC | `--gpu --cub` with 1 vs 2 ranks | Defect reproduced (F-1) |
| Same smoke suite against an older binary from June 2026 (pre-review), this PC | Regression baseline | 7 pass, 14 fail, 2 skip, 25 not applicable; the failures match the defects fixed in the review |
| Cluster validation recorded by the developers (Barbora, Karolina, LUMI-C, LUMI-G) | CPU, CUDA, CUDA-aware MPI, HIP + GPU-aware MPI | All recorded runs passed (§7) |
| Blender/BSPACE | Interactive use | Manual only (screen recordings in [index.md §4](index.md#4-videos)); no automated tests |

## 2. Test strategy and suites

### 2.1 Levels

1. **Static review.** Line-by-line review of the voxelisation path and the readers, with a priority fix list (§3).
2. **Deterministic end-to-end smoke tests.** Small synthetic datasets with known properties are generated, converted with the real executable, and checked by:
   - particle counts and known values;
   - self-consistency between runs: 1 vs N ranks, cached vs streaming, sorted vs unsorted.

   No golden binary files are stored.
3. **CPU/GPU equivalence.** Every GPU result is compared with the CPU path of the same binary, within a tolerance.
4. **Protocol test.** A Python client (`tests/protocol_client.py`) speaks the BSPACE wire protocol to a server instance. It covers Info and one extraction.
5. **Cluster validation.** The same drivers run on the production systems, with the full reader set and GPU-aware MPI.
6. **Manual validation in Blender.** Interactive sessions and production renders (videos and figures).

### 2.2 Test data generators (`tests/`)

| Generator | Produces |
|---|---|
| `gen_gadget_simple.py` | GADGET Format-2 snapshot: 1000 gas + 500 halo particles, jittered lattices, **non-cubic box** 100×200×400, unequal type masses; POS/VEL/ID/MASS for all, U/RHO/HSML gas only |
| `gen_tipsy.py` | Tipsy (XDR big-endian): 700 gas + 350 dark |
| `gen_haccbin.py` | HACC binary: 800 particles, 58-byte records |
| `gen_pluto_vtk.py` | PLUTO legacy VTK: 8×12×16 cells, non-uniform x spacing, `rho`, `prs` |
| `gen_ramses.py` | RAMSES output: 2 CPU files, 15 AMR leaf cells on 2 levels, 40 DM + 20 stars, 5 sinks |
| `gen_nchilada.py` | NChilada: 600 gas + 300 dark (+ empty star family) |
| `gen_ipic3d.c` (h5cc) | iPIC3D restart + settings: 400 e⁻ + 200 ions, 8³ grid with ghost layer |
| `gen_fil.c` (h5cc) | Carpet HDF5: 2 refinement levels, ghost zones, 2 iterations, per-process and per-group files, a 2D file that must be ignored |
| `gen_fil_grace.c` (h5cc) | GRACE volume output: 11 blocks of 4³ cells on 2 levels, `rho`, `alp`, vector `Bvec`, with and without `/Level` |
| `gen_genericio.cpp` (CMake target in `WITH_HACC` builds) | GenericIO: 900 particles |

Helpers: `compare_raw.py` is a tolerant comparison of float32 volumes, with relative/absolute tolerance and an optional allowed fraction of differing voxels. `protocol_client.py` is the TCP client.

### 2.3 Smoke suite (T1–T11)

| Test | Checks | Regression for |
|---|---|---|
| T1 | Unknown flag, truncated `--bbox`, `--grid-dim 0` are rejected | Silent argument errors |
| T2 | Sparse extraction of type 0 → `.vdb`, 1000 particles | – |
| T3 | Sparse extraction of type 1 → 500 particles | Global vs compact particle ids |
| T4 | Dense Wendland grid, RAW dump, equal within tolerance for 1, 2, 3 ranks | MPI reduction, logging-barrier deadlock |
| T5 | k-NN radius at 1 and 2 ranks gives finite values (skipped without nanoflann/cudaKDTree) | Lost candidate lists in MPI cycling |
| T6 | `--skip-cache-manager` equals the cached run (type 1) | Streaming path, id conventions |
| T8 | TCP round trip: Info + extraction | Wire format |
| T9 | Non-cubic box symmetrised to the longest axis (cube edge 386 for 100×200×400) | bbox symmetrisation |
| T10 | Per-reader extraction for every reader with a generator (37 checks in a full build) | Reader defects H1–H6, M1–M11 |
| T11 | `--dense-norm 2` at 1 and 2 ranks finishes and agrees | Weight-grid reduction deadlock |

### 2.4 GPU suite (G1–G14)

The GPU suite checks:

- **G1–G3:** sparse and dense CPU vs GPU, including a sub-region and type 1, plus min/max semantics;
- **G4:** the sorts;
- **G5, G6:** the k-NN back ends and cycling at 2 and 4 ranks;
- **G8:** GPU rank invariance;
- **G9:** the voxel-centric loop;
- **G10:** NanoVDB;
- **G11:** a GPU server round trip;
- **G12:** repeatability and an empty type;
- **G13:** CUB output;
- **G14:** raw export with `--gpu` (CPU fallback).

G7 is reserved for GPU-aware MPI and is run only with such builds.

### 2.5 Integration in the build

`SPACE_CONVERTER_TESTS=ON` (the default) registers `smoke_tests` with CTest. It has a 900 s timeout, and `SC_BIN` points to the built executable. The tests are not run during the build. Driver configuration is via environment variables: `SC_BIN`, `SC_OUT`, `SC_NP` (maximum ranks, default 3), `SC_NODE`, `SC_LUMI_PARTITION` and `SC_DYLD_LIBRARY_PATH`. The drivers' exit code is the number of failures.

## 3. Code review of August 2026

The review (completed 2026-08-28) covered the project's own C++ and Python sources and the cluster scripts. Third-party submodules were read only where the project calls into them.

**Findings.**

| Category | Count | Examples |
|---|---|---|
| HIGH, core | 5 | 2.1 per-type caches indexed with global reader ids (every type > 0 broken); 2.2 values fetched for the wrong particles; 2.3 k-NN candidate lists destroyed each MPI round; 2.4 radius multiplier not broadcast; 2.5 bbox symmetrisation mixed new min with old max |
| MED, core | 12 | CPU/GPU min/max semantics differ; simple-density disabled the sphere filter; NanoVDB Float3 merge reinterpreted as float; non-finite radius sentinels; negative zoom box wraps to `size_t`; `packCoord3` wraps beyond ±2²⁰; device `powf` vs host `pow` |
| HIGH, readers | 6 (H1–H6) | PLUTO cell/node mix-up and start offset; NChilada dark mass; GADGET_SIMPLE record tag, mass-table offset, per-type block presence |
| MED, readers | 11 (M1–M11) | GenericIO rho block, iPIC3D table convention and charge sign, rank remainder distribution, endianness of payloads/auxiliary files, CodeBase non-gas mass |
| LOW / engineering | many | No unknown-argument error, order-dependent mode flags, dead `--server`, `#if 0` blocks, 40-parameter signatures, missing tests |

**Fix plan and its status.** The fixes were committed on 2026-08-28.

| Plan item | Status |
|---|---|
| 1–9 Correctness: id convention (2.1/2.2/3.6), k-NN cycling (2.3), radius-multiplier broadcast (2.4), PLUTO H1/H2, GADGET_SIMPLE H4–H6 + M7, NChilada H3, bbox (2.5), min/max (3.1), nanoflann rho / GenericIO / iPIC3D (3.5, M1, M3, M4) | **Implemented** |
| 10 Scripts (`--gpu-cuda` → `--gpu`, `GENERICIO` → `HACC_GENERICIO`) + unknown-argument error | **Implemented** |
| 11 Add-on (CUB file type, port range, guards, port default 5000) | **Implemented** |
| 12 Guard rails (non-finite radii, request validation, `packCoord3` clamping, rank remainders) | **Implemented** |
| Cleanup, documentation comments, argument parsing and help overhaul | **Implemented** (no bulk reformat) |
| Smoke-test plan T1–T10 (+ T11 added later) | **Implemented** in `tests/` |
| 13 `ConversionRequest` struct + versioned TCP schema | **Deferred** (deliberately, separate iteration) |
| 14 Strong id types / cache accessor | **Deferred** |
| 15 Error propagation instead of `printf` + continue | **Deferred** (partly addressed: exceptions → `MPI_Abort` in `main`) |
| 16 Minimal test fixture | **Implemented** (superseded by the smoke-test plan) |
| 17 Remove `#if 0` archaeology; real virtual sparse-manager interfaces | Cleanup **implemented**; interface redesign **deferred** |
| iPIC3D M5 (separate real particles from synthetic grid nodes) | **Open**, documented TODO |

**Defects found by the new tests and fixed during the review:**

- `MPI_Barrier` inside the logging calls deadlocked every multi-rank run with a rank-0-only stage;
- `seek_block` called `exit()` on a missing block;
- the GPU cache was uploaded before the k-NN radii were computed;
- `read_radius_from_file` appended past the per-type slots;
- the k-NN cycling sent device pointers through non-GPU-aware MPI;
- the weight-grid reduction deadlocked with `--dense-norm 1/2`, because only rank 0 entered it. This was fixed later and is now covered by T11.

## 4. Test runs on a Windows workstation (this package)

### 4.1 Environment

| Item | Value |
|---|---|
| OS | Windows 11 Pro 10.0.26200, x64 |
| CPU / RAM | 2× Intel Xeon E5-2640 v3 (16 cores / 32 threads), 256 GB |
| GPU | NVIDIA GeForce RTX 2080 Ti, 11 GB, driver 610.88 (sm_75) |
| MPI | Microsoft MPI 10.1.12498.52 |
| Python | 3.13.13, NumPy 2.4.4 |
| Shell for the drivers | Git Bash 5.2.37 |
| Tools | CMake 4.2.1, CUDA 12.8, Visual Studio 2022 (used only to compile the HDF5 generators), HDF5 1.14.3 |
| Source | version 2.0.1 |

**Binaries.**

- **Current build (used for all v2 results).** `space_converter.exe` from an existing Release build tree of the repository (`build/win_gpu`, not tracked by Git), built from the 2.0.1 sources. It prints `SpaceConverter 2.0.1`. Options: OpenVDB 13, `WITH_GPU_CUDA` (sm_75, CUDA-aware MPI off), cudaKDTree, nanoflann, HACC, iPIC3D, PLUTO/VTK 9.6, RAMSES, BHAC, FIL, FIL_GRACE. SHA-256 `bb5e5c7b…876d5`. It was copied with its DLLs into the work area and run from there. It was not rebuilt from a clean checkout for this package.
- **Old installed build.** `space-converter-github_install/bin/space_converter.exe`, dated 2026-06-23 20:49. It predates the August review, the argument hardening and the RAMSES/BHAC/FIL/FIL_GRACE readers. It is **outdated** and not representative of v2.0.1. It does not start as installed, because it needs debug VTK DLLs and the HDF5 DLL, which were copied next to it for the test. It is used only as a before/after baseline.

**Driver adaptation.** The repository drivers were run **unmodified** in Git Bash. Shims placed first on `PATH` provide three commands:

- `mpirun` calls MS-MPI `mpiexec`. For the old binary it has an extra 180 s hang guard.
- `python3` calls the Windows Python.
- `h5cc` calls `cl.exe` with the HDF5 import library and a forced-include header that maps POSIX `mkdir(path, mode)` to `_mkdir`. This compiles the C generators without changing them.

`OMP_NUM_THREADS=2` and `SC_NP=3` were used.

### 4.2 Repository suites

**Current 2.0.1 build: smoke suite, 49/49 passed** (58 s wall time).

```text
== T1: argument validation              PASS ×3
== T2: sparse extraction, type 0        PASS: 1000 gas particles voxelized, .vdb written
== T3: sparse extraction, type 1        PASS: 500 halo particles voxelized
== T4: rank invariance 1..3 ranks       PASS: dense grid equal within tolerance
== T5: k-NN radius (nanoflann)          PASS: 1-rank and 2-rank cycling finite
== T6: cached vs streaming              PASS (type 1)
== T8: protocol round-trip              PASS: info + extraction over TCP
== T9: bbox symmetrisation              PASS: 386 for a 100×200×400 box
== T11: --dense-norm 2, 1..2 ranks      PASS
== T10: readers                         PASS ×37: GADGET (3), TIPSY (2), HACC_BIN, PLUTO (1536 cells),
                                        RAMSES (5), NCHILADA (2), IPIC3D (2), FIL (10), FIL_GRACE (10), GENERICIO
==== smoke tests: 49 passed, 0 failed ====
```

**Current build: GPU suite, 26/26 passed** (40 s). Results:

- G1: CPU vs GPU sparse gives 1000 particles and 999 voxels on both, with identical min/max.
- G2: CPU vs GPU dense is equal within tolerance; the same holds for the sub-box in G2b.
- G4: all sort combinations match the unsorted run.
- G5: the GPU tree agrees with the host tree and with nanoflann within 5 %.
- G6: cycling at 2 and 4 ranks matches 1 rank.
- G8: GPU 2-rank runs match 1-rank runs.
- G9–G14: pass.

Representative commands (`<out>` is the scratch directory):

```bash
# T4 (n = 1, 2, 3), then compare_raw.py on the three RAW dumps
mpiexec -n <n> space_converter --data-type GADGET_SIMPLE --gadget-file snap_test --output-path <out> \
        --grid-dim 64 --export-data 0 0 --dense-type 6 --dense-norm 0 --radius-const 2 --dense-file 1
# T8: server + Python client
space_converter --data-type GADGET_SIMPLE --gadget-file snap_test --output-path <out> --port <p> &
python tests/protocol_client.py localhost <p> 0 0
# T10 PLUTO
space_converter --data-type PLUTO_VTK --vtk-file pluto_test.vtk --output-path <out> --grid-dim 32 --export-data 0 0
```

**Old June 2026 build: smoke suite**. There were 7 passes, 14 failures and 2 skips. 25 checks were not applicable, because the RAMSES/FIL/FIL_GRACE readers did not exist yet; the driver counts these as failures, so its own total reads "7 passed, 39 failed". The failures reproduce defects listed as fixed in the review:

| Old-build failure | Corresponding defect (review item) |
|---|---|
| `--grid-dim 0` accepted | Argument validation |
| Type-1 extraction count 0; Tipsy dark 316 of 350 | Global vs compact ids (2.1/2.2), GADGET_SIMPLE H6 |
| T4 and T11 hang with 2 ranks | Logging barrier deadlock; weight-grid reduction (Release2 notes §9.6) |
| Type-1 dense run: access violation | Out-of-bounds access (2.1) |
| GADGET CodeBase reader aborts on a missing block | `seek_block` exit |
| PLUTO count 1989 (= 9×13×17 nodes) instead of 1536 cells | PLUTO H1/H2 |
| NChilada gas 300 of 600, dark crash; iPIC3D abort | H3; M3/M4 family |

The "unknown flag rejected" pass of the old binary is probably incidental: its parser ignored unknown flags, and the run most likely failed only because no input file was given. The GPU suite cannot run on the old build, which has no `--gpu`.

### 4.3 Supplementary functional checks (E1–E20)

The repository suites exercise only Wendland C8 (`--dense-type 6`), normalisations 0 and 2, and the default output naming. To cover the remaining user-visible options, a script was written for this package. It reuses the `gen_gadget_simple.py` fixture with the current build, 1–2 ranks and `OMP_NUM_THREADS=4`.

| ID | Check | Observed | Result |
|---|---|---|---|
| E1.1–E1.6 | All six kernels, dense, `--radius-const 3`, grid 32 | Finite non-empty grids, 1000 particles. The kernels differ as expected: max 0.489 (Cubic), 0.656 (Quintic), 0.542 (C2), 0.663 (C4), 0.767 (C6), 0.857 (C8); sums 959–967 of the 1000 deposited units, with the remainder outside the window | PASS ×6 |
| E2.1, E2.3 | `--dense-norm 1`, `--dense-norm 3` | Finite grids, `.vdb` written | PASS ×2 |
| E3 | `--dense-file 2` | `Gas_Density_32_32_32_float.vti` written | PASS |
| E4.1–E4.3 | `--raw-particles 1/2/3` | `.bin`, `.part.vdb`, `.part.vtp`, 1000 particles each | PASS ×3 |
| E5 | `-f my_density` | `my_density.vdb` | PASS |
| E6, E6b, E6c | `--nanovdb` on CPU; `nano2vdb` back to `.vdb`; `vdb2nano --print` lists `density` | As expected | PASS ×3 |
| E7.0, E7.1 | Baseline gas mass; `--block-scale 2` | min/max 1.0 → 2.0 | PASS ×2 |
| E8 | `--block-comp 0` on Velocities | \|v\| ∈ [0.164, 1.616] → v_x ∈ [−0.994, 0.996] | PASS |
| E9 | `--filter-min` / `--filter-max` at the mid value of \|v\| | 632 + 368 = 1000 particles, ranges respect the threshold | PASS |
| E10 | `--bbox-sphere 50 100 200 60` | 111 of 1000 particles | PASS |
| E11 | `--simple-density` | Grid sum 1000 (one per particle) | PASS |
| E12 | `--bbox-orig −100 −100 −100 500 500 500` | Box size 600, 1000 particles | PASS |
| E13 | `--save-mpi-rank` with 2 ranks | Result + 2 per-rank `.vdb` | PASS |
| E14 | `--anim 0 1 1` with 2 ranks, `snap_{}` | One file per frame | PASS |
| E15 | `--radius-mult 2` (grid 128) | Non-zero voxels 1000 → 7519 | PASS |
| E16 | k-NN radii written (`--nanoflann --calc-radius-neigh 8 --calc-radius-neigh-file`) and reloaded without k-NN | 6 per-type files; grids identical (0 voxels out of tolerance) | PASS |
| E17 | `--gpu --gpu-chunk 100` vs resident GPU cache | "GPU streaming" active; grids identical | PASS |
| E18 | `--dense-loop-over-voxels --cudakdtree-cpu --calc-radius-neigh 8` (CPU) | Exit 0, but **0 particles counted and an empty grid** | **FAIL** (F-2) |
| E18b | Same on the GPU (`--gpu --cudakdtree`) | 7932 non-zero voxels; max 1.3996 matches the particle-splat reference (1.39965) | PASS |
| E19.1–E19.3 | `vdb2histo`, `vdb2png`, `vdb_merge` | PNGs and merged VDB written | PASS ×3 |
| E20 | `--info` | Types and blocks listed | PASS |

During the first iteration of this script, three cases (E1, E9, E15) were badly designed. At grid 32 the native smoothing lengths were below one voxel, so every kernel took the single-voxel fast path; and the fixture's gas masses are all equal. Those cases were corrected (larger radius or grid, filtering on velocity) and the whole script was re-run. Only the final run is reported and logged.

### 4.4 Multi-rank CUB check

`--export-data 0 0 --gpu --cub` (grid 64) was run on 1 and on 2 ranks, which share the one GPU, together with the same runs writing OpenVDB:

| Output | 1 rank | 2 ranks |
|---|---|---|
| Sparse CUB file (voxels in header) | 12 068 B (999) | **6 068 B (499)** |
| Sparse OpenVDB file (active voxels) | 23 908 B (999) | 23 908 B (999) |

The rank-1 contribution is missing from the 2-rank CUB result; see F-1.

## 5. Performance measurements (indicative)

All runs used the current build on the workstation of §4.1. The input was a 3 M-particle GADGET_SIMPLE fixture (2 M gas + 1 M halo, 120 MB) generated by a helper script; the 2 M gas particles were exported. Each case was run once. Wall time includes process start-up and output writing.

| Case | Ranks × threads | Wall time [s] | `convert_to_grid` [s] |
|---|---|---|---|
| Sparse, grid 256 | 1 × 16 | 1.57 | 0.55 |
| Sparse, grid 256, `--gpu` | 1 | 1.08 | 0.03 |
| Dense Wendland C8, grid 256, radius 2 vx | 1 × 1 | 3.46 | 2.19 |
| same | 1 × 16 | 1.38 | 0.19 |
| same | 4 × 4 | 1.36 | 0.20 |
| same, `--skip-cache-manager` | 1 × 16 | 1.30 | 0.23 |
| same, `--dense-norm 2` | 1 × 16 | 1.30 | 0.22 |
| same, `--gpu` | 1 | 1.18 | 0.05 |
| Dense Wendland C8, grid 512, radius 8 vx | 1 × 1 | 87.24 | 84.42 |
| same | 1 × 16 | 8.45 | 5.91 |
| same | 1 × 32 | 7.04 | 4.34 |
| same | 4 × 4 | 9.02 | 5.93 |
| same | 8 × 4 | 8.28 | 4.29 |
| same, `--gpu` | 1 | 4.06 | 1.31 |

Interpretation:

- The dense deposition scales with OpenMP threads: 14× from 1 to 16 threads and 19× at 32 threads on 16 physical cores.
- On a single node, MPI ranks give no advantage over threads, and reduction and finalisation add 1–2 s at grid 512.
- The GPU kernel is about 64× faster than one CPU thread on this input. Total time is then dominated by reading (about 0.2 s), reduction, finalisation and VDB writing.
- Small cases (grid 128–256) are I/O-bound.

These are single-node workstation numbers for a small input. They do not replace the multi-node scaling results published for the Farpoint, Romulus and CosmoG datasets ([index.md §5](index.md#5-selected-figures)).

## 6. Findings and open issues

| ID | Finding | Evidence | Impact | Suggested action |
|---|---|---|---|---|
| **F-1** | Sparse CUB output from more than one rank loses the contributions of the sending ranks when the build has no GPU-aware MPI. `ConvertVDBBase::merge_grid` (`src/common/convert_vdb.cpp`, lines 1017–1047) merges received grids only for eNanoVDB/eOpenVDB and eRawParticles, not eCUB. The tree reduction calls it for every received grid. | §4.4: 499 instead of 999 voxels with 2 ranks; OpenVDB output is correct. G13 tests CUB with one rank only. | Wrong `.cub` results for multi-rank `--gpu --cub` runs on non-GPU-aware MPI stacks. Default OpenVDB/NanoVDB output is not affected. The GPU-aware path merges in the GPU manager and is unaffected; it could not be tested here. | Add an eCUB branch to `merge_grid` (`sparse_grid->merge(bytes)`); extend G13 to 2 ranks |
| **F-2** | `--dense-loop-over-voxels` on the CPU (cudaKDTree host tree) produces an empty grid, 0 particles counted, with exit code 0. The GPU variant is correct. | E18 / E18b (block 0 and block 6, CPU vs GPU) | The CPU voxel-centric mode is unusable; the documentation states the option "needs `--calc-radius-neigh`" but not that it is GPU-only. G9 checks only that the GPU grid is finite. | Investigate `convert_to_dense_grid_loop_over_voxels_cpu`; add a non-empty assertion to G9 and a CPU case |
| **F-3** | Kernel-id labelling is inconsistent. In the enum, `--dense-type 6` = Wendland **C8** and 5 = C6. However, the `-h` example ("Dense SPH grid (WendlandC6) … --dense-type 6"), `tests/README.md` (T4 "WendlandC6") and the help of `--calc-radius-neigh-rho-kernel` ("[6=WendlandC6]"; the actual default is enum value 5, C6) say otherwise. | `src/common/data_common.h` lines 203–211; help output; E1 results | Users following the example get C8 instead of C6. The numerical difference is small but the label is wrong. | **Fixed:** the C6 examples use `--dense-type 5`, the k-NN kernel help says `[5=WendlandC6]`, T4/G2 are labelled C8 |
| **F-4** | The installed Windows binary in `space-converter-github_install` (June 2026) is outdated (pre-review, missing v2 readers and options). As installed, it does not start without debug VTK DLLs. | §4.1 | Anyone using that folder gets v1-era behaviour and known defects | Reinstall from the current build tree |
| **F-5** | Coverage gaps. No automated tests for: the BSPACE add-on; the remote-mode chain through `cyclesphi_space`; BHAC; AllMerge/FrameExtract over TCP; GPU-aware MPI (not testable on this PC; recorded on clusters only). | Traceability in [functional-requirements.md §7](functional-requirements.md#7-traceability-matrix) | Regressions in these areas would be found only manually | Headless Blender test with `bpy`, a BHAC fixture, a protocol-client animation case |

No data-corrupting defect was found in the default paths: CPU and GPU, sparse and dense, OpenVDB and NanoVDB, 1–3 ranks.

## 7. Validation on clusters (recorded by the developers)

These results are quoted from `docs/release_notes/SpaceConverter_Dev_Notes_Release2.md` §18.1 and `tests/README.md`. They were not re-run for this package.

| Configuration | Date | Result |
|---|---|---|
| Barbora CPU build after the review fixes | 2026-08-28 | Smoke 9/9 (T5/T7 not applicable), then 18/18; "full" build with PLUTO/HACC/nanoflann 23/23 |
| Barbora qgpu, 4× V100, CUDA (GCC 13.3, OpenMPI 5.0.3, CUDA 12.6, sm_70), build A | 2026-08-28 | GPU 23/23, later 26/26 after CUB and raw-export completion; CPU 18/18 |
| Barbora, CUDA-aware MPI (OpenMPI 4.1.6 NVHPC 23.5, UCX 1.14.1), build B | 2026-08-28 | Device-pointer `MPI_Reduce`, sparse RDMA merge, GPU-direct k-NN cycling at 2/4 ranks: bit-clean against 1-rank references |
| LUMI-G, 8× MI250X GCD, HIP + GPU-aware Cray MPICH, build C | 2026-08-29 | CPU 20/20; GPU 19/19 (4 cudaKDTree cases skipped on HIP) |
| Full CPU reader set (Release2 notes: Karolina; `tests/README.md`: Barbora "full" build) | 2026-09-25 | 27 passed, none skipped |
| LUMI-C CPU build including FIL | 2026-09-29 | 32 passed, 0 failed |
| Barbora CPU build including FIL and FIL_GRACE | 2026-10-06 | 44 passed, 0 failed |

**Deployment profiles** in `scripts/space_converter/` (build and run scripts):

- **Karolina:** CPU and GPU nodes; `gpu.sh` for binding.
- **Barbora:** CPU, all readers.
- **LUMI:** G (HIP + GPU-aware MPI), C (CPU) and D (minimal).
- **Leonardo:** CUDA + CUDA-aware MPI, sm_80.
- **Polaris:** CUDA KD-tree, `gpu_bind_polaris.sh`.
- **Aurora.**
- **CS P06** (ARM).
- **macOS.**

The run scripts show the production command lines, for example:

- HACC GenericIO Farpoint on Aurora with 64 ranks and on Polaris with 128 ranks;
- ChaNGa Tipsy on Karolina with 128 ranks in server mode;
- an NChilada `cosmo25` server on Leonardo.

The production renders in [index.md §5](index.md#5-selected-figures) were produced with these deployments.

## 8. Conclusion

- **v2.0.1 on this workstation.** The current build passes all 49 smoke checks and all 26 GPU checks of the repository suites. These cover every reader except BHAC, MPI rank invariance, CPU/GPU agreement and the TCP protocol. It also passes 33 of 34 supplementary checks of the remaining options.
- **The August 2026 review.** The fixes are confirmed by contrast with the June 2026 binary, which fails exactly in the reviewed areas.
- **Open issues.** Three defects or inconsistencies were found by the work on this package. Two affect non-default modes: multi-rank `--cub` without GPU-aware MPI (F-1) and the CPU voxel-centric loop (F-2). The third, a labelling issue (F-3), has been fixed.
- **Not verified here.** The BSPACE add-on and remote mode are verified only manually.
