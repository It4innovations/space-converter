# Space Converter v2: documentation package

**Document purpose:** entry point to the documentation of the software result Space Converter v2 (SpaceConverter and the BSPACE Blender add-on). It describes the software and lists the documents, the download location, the videos, the publications and the licences.
**Version:** 2.0.1

---

## 1. What the software is

**SpaceConverter** is a C++17 MPI application. It converts the output of astrophysical and cosmological simulations into volumetric grids that Blender and Cycles can render. Supported outputs are OpenVDB, NanoVDB, a GPU-oriented "CUB" sparse format, dense RAW/VTK ImageData and particle RAW/VDB-points/VTK PolyData.

- **Inputs.** It reads particle data (SPH, N-body, particle-in-cell) and grid data (uniform and AMR). The supported codes are OpenGADGET3, ChaNGa (Tipsy and NChilada), HACC (GenericIO and binary), iPIC3D, PLUTO, RAMSES, BHAC, the Einstein Toolkit (Carpet HDF5, FIL) and GRACE.
- **Conversion.** The data is deposited onto a sparse grid (one voxel per particle) or a dense grid. The dense grid uses one of six SPH kernels (cubic and quintic spline, Wendland C2/C4/C6/C8) and four normalisation modes.
- **Hardware.** The converter runs on CPU nodes (MPI + OpenMP) and on NVIDIA (CUDA) or AMD (HIP/ROCm) GPUs.

**BSPACE** is a Blender add-on, version 2.0.1, for Blender 5.0 or newer. It connects to SpaceConverter over TCP. From the add-on, the user discovers the particle types and data fields, chooses a region, resolution, kernel and filters, and imports the result into the scene. The add-on also builds a volume shader with a colour legend.

There are three ways to use the software ([architecture](images/architecture_modes.svg)):

| Mode | What happens |
|---|---|
| Batch | `space_converter --export-data TYPE BLOCK ...` writes files and exits. |
| Local | The converter runs as a TCP server on the cluster. BSPACE in the user's Blender requests regions interactively and renders them locally. |
| Remote | BSPACE talks to `cyclesphi_space`, a [CyclesPhi](https://github.com/It4innovations/cyclesphi) render server. That server obtains the volumes from SpaceConverter and renders them on the cluster. Only images reach the PC, through the [BRaaS-HPC RenderEngine add-on](https://github.com/It4innovations/braas-hpc-renderengine-addon). |

![Operating modes](images/architecture_modes.svg)

*Figure 1. The three operating modes: batch, local (volume rendered in Blender on the PC) and remote (volume rendered by CyclesPhi on the cluster).*

## 2. Documents in this package

| Document | Content | Main audience |
|---|---|---|
| [index.md](index.md) | This overview: download, videos, publications, licences | everyone |
| [user-guide.md](user-guide.md) | Installation (Linux, macOS, Windows), command line, supported formats, BSPACE add-on, local and remote workflows. Assembled from the project wiki. | users, operators |
| [functional-requirements.md](functional-requirements.md) | Purpose and scope, actors, use cases, functional (FR) and non-functional (NFR) requirements, constraints, traceability to source modules and tests | evaluators, developers |
| [technical-documentation.md](technical-documentation.md) | Architecture, modules, data structures, algorithms (SPH deposition, k-NN radius, normalisation, sorting), GPU design, TCP protocol, BSPACE design, build system, changes from v1 to v2, design decisions | developers, evaluators |
| [programmer-documentation.md](programmer-documentation.md) | Repository layout, build instructions, CLI reference, how to add a reader or voxel manager, coding notes, annotated source code excerpts | developers |
| [verification.md](verification.md) | Test strategy and suites, cluster validation records, the August 2026 code review, and the test runs made for this package on a Windows workstation | evaluators, developers |
| `images/` | Diagrams (hand-written SVG), figures, video thumbnails | – |

## 3. Download and use

| Item | Value |
|---|---|
| Source code | <https://github.com/It4innovations/space-converter> (branch `main`; version 2.0.1 is set in `CMakeLists.txt`) |
| User documentation (wiki) | <https://github.com/It4innovations/space-converter/wiki> (the same content is in [user-guide.md](user-guide.md)) |
| Developer notes in the repository | `docs/release_notes/SpaceConverter_Dev_Notes_Release1.md`, `docs/release_notes/SpaceConverter_Dev_Notes_Release2.md` |
| Blender add-on | `blender_addons/bspace` in the repository. Install it as a Blender extension or add-on (see the user guide). |
| Licence | GNU General Public License v3.0 or later (GPL-3.0-or-later); the copyright notice is in the repository `README.md` and `LICENSE` |
| Related software (separate repositories) | [CyclesPhi](https://github.com/It4innovations/cyclesphi) (remote rendering), [braas-hpc-renderengine](https://github.com/It4innovations/braas-hpc-renderengine) (TCP transport, a submodule here), [braas-hpc-renderengine-addon](https://github.com/It4innovations/braas-hpc-renderengine-addon) |

**Build summary.** Clone the repository with its submodules (`git clone --recursive`). Configure with CMake 3.20 or newer and a C++17 compiler; MPI and OpenMP are always used. OpenVDB and TBB are needed for OpenVDB output; a NanoVDB-only build is also possible. Readers are enabled with `-DWITH_HACC`, `-DWITH_IPIC3D`, `-DWITH_PLUTO`, `-DWITH_RAMSES`, `-DWITH_BHAC`, `-DWITH_FIL` and `-DWITH_FIL_GRACE`. GPUs are enabled with `-DWITH_GPU_CUDA` or `-DWITH_GPU_HIP`. Install with `cmake --build . --target install`. Ready-made build and run scripts exist for the Karolina, Barbora, LUMI, Leonardo, Polaris, Aurora and CS clusters and for macOS, in `scripts/space_converter/`. Step-by-step instructions per operating system are in the [user guide](user-guide.md#installation-guide), and the options are listed in [programmer-documentation.md](programmer-documentation.md#2-building).

**Minimal use.**

```bash
# list particle types and data blocks of a snapshot
mpirun -n 4 space_converter --data-type GADGET_SIMPLE --gadget-file snap_091 --info
# batch: dense SPH grid (Wendland C6 = --dense-type 5) of type 0, block 1, 512^3 voxels, OpenVDB file
mpirun -n 4 space_converter --data-type GADGET_SIMPLE --gadget-file snap_091 \
    --output-path out --grid-dim 512 --export-data 0 1 --dense-type 5
# server for the BSPACE add-on (default port 5000)
mpirun -n 4 space_converter --data-type GADGET_SIMPLE --gadget-file snap_091 --output-path out
```

## 4. Videos

The videos are H.264 MP4 and have no audio commentary. A longer gallery of visualisations made with SpaceConverter is published on Zenodo:

> *SpaceConverter: Scientific Simulation Visualization Gallery* (2026) [Video recording]. Zenodo. <https://doi.org/10.5281/zenodo.23394314>

| Video | Length, resolution, size | Description |
|---|---|---|
| `spaceconverter_opengadget_shader_final.mp4`<br>![](images/thumb_spaceconverter_opengadget_shader_final.jpg) | 37 s, 1920×1080, 15.6 MB | **Interactive workflow (local mode).** A screen recording in Blender 4.3 with an earlier BSPACE version. The converter is started on the Karolina cluster with `scripts/space_converter/karolina/run_kar.sh`. BSPACE then sets the BBOX size (1000) and grid dimension (128), connects, and extracts "Gas – Velocities" of an OpenGADGET3 dataset. The generated volume shader (Map Range, Color Ramp, Principled Volume) is then edited. |
| `spaceconverter_hacc_timesteps_final.mp4`<br>![](images/thumb_spaceconverter_hacc_timesteps_final.jpg) | 56 s, 1280×720, 7.7 MB | **Animation workflow.** A screen recording titled "Multiple Timesteps": Blender with the BSPACE panel and a "DarkMatter – Velocities" volume with its legend. The volume changes as the timeline steps through the time steps. The data set is HACC according to the file name. |
| `galaxy_workflow.mp4`<br>![](images/thumb_galaxy_workflow.jpg) | 10 s, 1300×620, 0.7 MB | **Fly-through planning (diagnostic plot, not the Blender UI).** For the ChaNGa isolated galaxy it shows the whole object with its stellar disk, the export bounding box and the zoom target, plus the camera view. Frame number, zoom factor, bbox and voxel size are printed in code units. The export bbox shrinks as the camera zooms in. |
| `galaxy_flythrough.mp4`<br>![](images/thumb_galaxy_flythrough.jpg) | 10 s, 1920×1080, 41.4 MB | **Render result.** A rendered fly-through into the ChaNGa isolated galaxy; this is the render that belongs to the galaxy fly-through planning video above. |
| `nebula_workflow.mp4`<br>![](images/thumb_nebula_workflow.jpg) | 10 s, 1300×620, 0.7 MB | **Fly-through planning (diagnostic plot).** The same kind of plot for the OpenGADGET3 snapshot `snap_091` (gas halo, export bbox, view region, camera); zoom goes from 1.1× to 10.75×. |
| `nebula_flythrough.mp4`<br>![](images/thumb_nebula_flythrough.jpg) | 10 s, 1920×1080, 24.6 MB | **Render result.** A rendered fly-through into the OpenGADGET3 gas halo (`snap_091`): filaments, then the halo core. |
| `cosmoweb_zoom_v2.mp4`<br>![](images/thumb_cosmoweb_zoom_v2.jpg) | 12 s, 1920×1080, 90.6 MB | **Render result.** A greyscale volume render zooming from a full cosmic-web box into a single halo. The source dataset is not labelled in the video. |

The two screen recordings come from the LDAV 2025 submission material and were remuxed from `.mov` to `.mp4` without re-encoding. The other five videos come from the 2026 video material. Both recordings show an earlier BSPACE version (Blender 4.x). The current add-on 2.0.1 needs Blender 5.0 and renames, for example, "Particle radius" to "Radius Multiplier"; the workflow itself is unchanged.

## 5. Selected figures

| | |
|---|---|
| ![](images/fig_bspace_blender_changa_gas_velocity.png) | *BSPACE in Blender (an earlier add-on version in Blender 4.2). A ChaNGa cosmological box (NChilada format, gas velocity) was extracted with "Extract Data" and is shown with its generated volume shader node tree and legend.* |
| ![](images/fig_bspace_multiple_timesteps.png) | *BSPACE with a multi-timestep (animation) dataset; poster frame of the "Multiple Timesteps" recording.* |
| ![](images/bspace_screen.png) | *The BSPACE panel as shown in the project wiki, from an earlier add-on version; some labels have changed since, e.g. "Particle radius" is now "Radius Multiplier". The current layout is drawn in the [user guide](user-guide.md#the-bspace-panel).* |
| ![](images/fig_render_hacc_farpoint_roi.jpg) | *HACC Farpoint (GenericIO, 18 554 133 851 particles), full box rendered with Cycles. The small box marks the zoom region.* |
| ![](images/fig_render_hacc_farpoint_zoom17x.jpg) | *HACC Farpoint, 17× zoom into a sub-region (filaments).* |
| ![](images/fig_render_hacc_farpoint_zoom125x.jpg) | *HACC Farpoint, 125× zoom (an individual halo).* |
| ![](images/fig_render_changa_cosmo_gas_velocity.jpg) | *ChaNGa cosmological box (NChilada, 12 230 590 464 particles), gas velocity.* |
| ![](images/fig_render_opengadget3_cosmo_dm_halo_velocity.jpg) | *OpenGADGET3 cosmological box (Format 2, 67 108 864 000 particles), dark-matter halo velocities.* |
| ![](images/fig_render_opengadget3_cosmog.jpg) | *OpenGADGET3 "CosmoG" data set (67 billion particles) rendered with Cycles.* |
| ![](images/fig_render_changa_galaxy_bfield.jpg) | *Spiral galaxy render; probably the ChaNGa isolated MHD galaxy (the source slide carries no label).* |
| ![](images/fig_gallery_visualizations.jpg) | *Gallery, as listed in the LDAV 2025 paper: OpenGADGET3 dark-matter velocity, gas mass, gas velocity, dark-matter mass, stellar-disk mass; ChaNGa galaxy with magnetic field.* |
| ![](images/fig_scaling_farpoint.png) | *Published scaling result (LDAV 2025 / VisGap 2026 material, not re-measured here): Farpoint, voxelisation (V) and reduction + conversion (R+C) time against the number of MPI processes on Karolina, Polaris and Aurora. Further charts: [Romulus/ChaNGa](images/fig_scaling_romulus.png), [CosmoG/OpenGADGET3](images/fig_scaling_cosmog.png).* |

The particle counts and dataset names in these captions come from the source slides and the LDAV 2025 paper. They are quoted, not re-measured.

## 6. Publications

1. *Visualizing the Cosmos: Bridging Astrophysical Simulations with Volume Rendering* (2026). VisGap 2026 – The Gap between Visualization Research and Visualization Software. <https://doi.org/10.2312/visgap.20261003>
2. *SpaceConverter: Scientific Simulation Visualization Gallery* (2026) [Video recording]. Zenodo. <https://doi.org/10.5281/zenodo.23394314>
3. *Redesign of astrophysical codes for exascale computing: the SPACE experience* (2024). Proc. SPIE 13101, Software and Cyberinfrastructure for Astronomy VIII, 131010X. <https://doi.org/10.1117/12.3020361>
4. *Visualizing the Cosmos: Bridging Astrophysical Simulations with Interactive Rendering.* Full paper submitted to IEEE LDAV 2025 (online submission ID 1019). Item 1 has a closely related title. Several figure captions in Section 5 are based on this paper.

## 7. Licences

SpaceConverter and the BSPACE add-on are released under **GPL-3.0-or-later**; the full text is in `LICENSE` in the repository. Third-party components keep their own licences:

| Component | Location in the repository | Licence |
|---|---|---|
| OpenVDB / NanoVDB | `submodules/openvdb` | Apache-2.0 |
| c-blosc | `submodules/c-blosc` | BSD-3-Clause |
| nanoflann | `submodules/nanoflann` | BSD-2-Clause |
| cudaKDTree | `submodules/cudaKDTree` | Apache-2.0 |
| braas-hpc-renderengine | `submodules/braas-hpc-renderengine` | GPL-3.0-or-later |
| GenericIO, SZ (HACC reader) | `src/hacc/utility` | UChicago Argonne open-source licences, see `COPYING` and `SZ/COPYRIGHT.txt` there |

Code bundled under `src/*/utility` (the OpenGADGET3 I/O subset and the ChaNGa/Tipsy structures) comes from the respective simulation codes and remains under the terms of those projects. External build dependencies that are not part of the repository include MPI, OpenMP, TBB, HDF5, VTK, CUDA and ROCm. Each is used under its own licence.

The repository README states that AI agent harnesses were used for selected development, testing and optimisation tasks.
