/*
 * Copyright(C) 2023-2026 IT4Innovations National Supercomputing Center, VSB - Technical University of Ostrava
 *
 * This program is free software : you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 *
 */

// ============================================================================
// Header includes
// ============================================================================

#include "data_processing.h"
#include "data_communication.h"
#include "sparse_common.h"

#include <cmath>
#include <climits>

// Data format converters
#include "gadget/gadget_convert_vdb.h"
#include "gadget/gadget_simple_convert_vdb.h"
#include "changa/changa_nchilada_convert_vdb.h"
#include "changa/changa_tipsy_convert_vdb.h"
#include "common/convert_vdb.h"

#ifdef WITH_HACC
#	include "hacc/haccbin_convert_vdb.h"
#	include "hacc/hacc_genericio_convert_vdb.h"
#	ifdef WITH_VTK
#		include "hacc/haccvtu_convert_vdb.h"
#	endif
#endif

#ifdef WITH_IPIC3D
#	include "ipic3d/ipic3d_hdf5_convert_vdb.h"
#endif

#ifdef WITH_PLUTO
#	include "pluto/pluto_vtk_convert_vdb.h"
#endif

#ifdef WITH_RAMSES
#	include "ramses/ramses_convert_vdb.h"
#endif

#ifdef WITH_BHAC
#	include "bhac/bhac_convert_vdb.h"
#endif

#ifdef WITH_FIL
#	include "fil/fil_convert_vdb.h"
#endif

#ifdef WITH_FIL_GRACE
#	include "fil_grace/fil_grace_convert_vdb.h"
#endif

#ifdef WITH_OPENMP
#	include <omp.h>
#endif

#ifdef WITH_OPENVDB

#include <nanovdb/tools/NanoToOpenVDB.h>

#include <openvdb/openvdb.h>
#include <openvdb/points/PointConversion.h>
#include <openvdb/points/PointDataGrid.h>
#include <openvdb/tools/Count.h>

#include <fstream>
#include <filesystem>

#endif

#ifdef WITH_VTK
#	include <vtkCellArray.h>
#	include <vtkFloatArray.h>
#	include <vtkImageData.h>
#	include <vtkPointData.h>
#	include <vtkPoints.h>
#	include <vtkPolyData.h>
#	include <vtkSmartPointer.h>
#	include <vtkXMLImageDataWriter.h>
#	include <vtkXMLPolyDataWriter.h>
// The .pvtp index writer lives in the IOParallelXML module; a manually supplied VTK
// without it (e.g. the VTK inside a VisIt install) still builds, without the index.
#	if __has_include(<vtkXMLPPolyDataWriter.h>)
#		include <vtkXMLPPolyDataWriter.h>
#		define SPACE_HAVE_VTK_PXML
#	endif
#endif

#include "utility/logging.h"

#ifdef WITH_GPU_CUDA
#	include "utility/gpu_utility.h"
#endif

#ifdef _WIN32
#	undef max              // Disable Windows macro to avoid conflicts with std::max
#	undef min              // Disable Windows macro to avoid conflicts with std::min
#	include <algorithm>    // For std::max and std::min
#endif

// ============================================================================
// Macros
// ============================================================================

// /**
//  * @brief Synchronization barrier for all MPI processes
//  * @details Ensures all processes reach this point before any can proceed
//  */
// #define CALL_MPI_BARRIER \
// 	{ \
// 		MPI_Barrier(MPI_COMM_WORLD); \
// 	}

namespace space_converter {

#ifdef WITH_GPU_CUDA
	/**
	 * @brief Choose between a device-resident particle cache and GPU streaming.
	 *
	 * @return 0 = keep the exported particle type resident on the device (previous
	 *         behaviour), otherwise the number of particles per streamed chunk.
	 *
	 * @details Estimate per local particle of the exported type: resident cache
	 *          (pos 12 B, id 8 B, radius/rho/mass 4 B each) + values 4 B; for sparse
	 *          output the sort-reduce manager sized 1.5x the particles (keys + values
	 *          x3 = 36 B and ~12 B radix-sort temp per slot); for dense output the grid
	 *          (and the sum grid of the reduction on rank 0). Streaming keeps per chunk
	 *          particle 48 B of staging (two sets of pos/radius/value + ids) + 48 B of
	 *          sort-reduce slots, plus the unique
	 *          voxels (at most min(particles, grid voxels)) for sparse output.
	 */
	static size_t choose_gpu_chunk(const space_converter::FromCL& from_cl, const common::SpaceData& space_data,
		const common::cache::CacheManager& cache)
	{
		const int ptype = space_data.particle_type;
		if (ptype < 0 || ptype >= (int)cache.pos_particles_per_ptype.size())
			return 0;

		const size_t n = cache.pos_particles_per_ptype[ptype].size() / 3;
		const bool sparse = space_data.extracted_type == common::SpaceData::ExtractedType::eSparse;
		const size_t grid_voxels = (size_t)space_data.bbox_dim * space_data.bbox_dim * space_data.bbox_dim;
		const bool dense_temp = space_data.dense_norm == common::SpaceData::DenseNorm::eCount ||
			space_data.dense_norm == common::SpaceData::DenseNorm::eSPHInterpolation;
		const size_t dense_bytes = sparse ? 0 : 2 * grid_voxels * sizeof(float) * (dense_temp ? 2 : 1);
		const size_t unique_max = std::min(n, grid_voxels);

		if (from_cl.gpu_chunk > 0)
			return std::min((size_t)from_cl.gpu_chunk, std::max(n, (size_t)1));

		// The voxel-centric dense loop reads the particles through a device KD-tree
		bool keep_resident = from_cl.gpu_chunk < 0;
#ifdef WITH_CUDAKDTREE
		keep_resident = keep_resident || from_cl.use_dense_loop_over_voxels;
#endif

		size_t free_bytes = 0, total_bytes = 0;
		CUDA_CHECK_ERROR(cudaMemGetInfo(&free_bytes, &total_bytes));

		const size_t resident = n * 36 + (sparse ? (n + n / 2) * 48 : dense_bytes);
		// The sort-reduce manager counts its slots with int (CUB)
		const bool resident_fits = resident <= (size_t)(0.9 * free_bytes) && (!sparse || n + n / 2 <= (size_t)INT_MAX);
		if (keep_resident || resident_fits)
			return 0;

		const double budget = 0.8 * free_bytes - (sparse ? unique_max * 48.0 : (double)dense_bytes);
		const size_t per_particle = sparse ? 48 + 48 : 48;
		size_t chunk = budget > 0 ? (size_t)(budget / per_particle) : 0;
		if (sparse)
			chunk = std::min(chunk, (size_t)INT_MAX - unique_max);
		// Larger chunks gain nothing but cost page-locking time: 2^25 particles = 2 x 640 MB of
		// pinned staging per rank (a 357M-particle chunk took ~10 s to pin on Karolina)
		chunk = std::min(chunk, (size_t)1 << 25);
		chunk = std::max(chunk, (size_t)1 << 20);
		return std::min(chunk, n);
	}
#endif

	/**
	 * @brief Serialize a (normalized) dense grid to the CUB binary format.
	 *
	 * Layout matches VoxelGPUManagerSortReduce::get_header()/serializeCPU():
	 *   header: float index_bbox[6], float transform[12] (3x4, scale diagonal),
	 *           int32 voxel_count
	 *   payload: int32 voxel_count, uint64 keys[count] (packCoord3 of absolute
	 *            voxel coords), float values[count]
	 * Only non-zero voxels are stored. Also reports their value extrema.
	 */
	static void serialize_dense_to_cub(
		common::vdb::VoxelDenseManager* dense_manager,
		double transform_scale,
		std::vector<uint8_t>& bin_data,
		float& min_value_reduced,
		float& max_value_reduced)
	{
		using common::vdb::sparse::packCoord3;

		std::vector<uint64_t> keys;
		std::vector<float> vals;
		keys.reserve(1024);
		vals.reserve(1024);

		float bbox_min[3] = { FLT_MAX, FLT_MAX, FLT_MAX };
		float bbox_max[3] = { -FLT_MAX, -FLT_MAX, -FLT_MAX };
		float vmin = FLT_MAX, vmax = -FLT_MAX;

		const size_t off0 = dense_manager->offset[0];
		const size_t off1 = dense_manager->offset[1];
		const size_t off2 = dense_manager->offset[2];

		for (size_t z = 0; z < dense_manager->z(); z++) {
			for (size_t y = 0; y < dense_manager->y(); y++) {
				for (size_t x = 0; x < dense_manager->x(); x++) {
					float v = dense_manager->data_density[dense_manager->get_index(x, y, z)];
					if (v == 0.0f)
						continue;

					// Absolute voxel coordinates (same convention as the sparse path)
					int gx = (int)(x + off0), gy = (int)(y + off1), gz = (int)(z + off2);
					keys.push_back(packCoord3(gx, gy, gz));
					vals.push_back(v);

					if ((float)gx < bbox_min[0]) bbox_min[0] = (float)gx;
					if ((float)gy < bbox_min[1]) bbox_min[1] = (float)gy;
					if ((float)gz < bbox_min[2]) bbox_min[2] = (float)gz;
					if ((float)gx > bbox_max[0]) bbox_max[0] = (float)gx;
					if ((float)gy > bbox_max[1]) bbox_max[1] = (float)gy;
					if ((float)gz > bbox_max[2]) bbox_max[2] = (float)gz;
					if (v < vmin) vmin = v;
					if (v > vmax) vmax = v;
				}
			}
		}

		const int32_t count = (int32_t)keys.size();
		min_value_reduced = (count > 0) ? vmin : 0.0f;
		max_value_reduced = (count > 0) ? vmax : 0.0f;

		const size_t header_size = 6 * sizeof(float) + 12 * sizeof(float) + sizeof(int32_t);
		bin_data.resize(header_size + sizeof(int32_t)
			+ keys.size() * sizeof(uint64_t) + vals.size() * sizeof(float));

		uint8_t* ptr = bin_data.data();
		memcpy(ptr, bbox_min, 3 * sizeof(float)); ptr += 3 * sizeof(float);
		memcpy(ptr, bbox_max, 3 * sizeof(float)); ptr += 3 * sizeof(float);

		float transform[12] = { 0.0f };
		transform[0] = transform[5] = transform[10] = (float)transform_scale;
		memcpy(ptr, transform, 12 * sizeof(float)); ptr += 12 * sizeof(float);

		memcpy(ptr, &count, sizeof(int32_t)); ptr += sizeof(int32_t);
		// The payload repeats the count (see serializeCPU: it fills the padding
		// slot so the uint64 keys are 8-byte aligned at offset 80)
		memcpy(ptr, &count, sizeof(int32_t)); ptr += sizeof(int32_t);
		memcpy(ptr, keys.data(), keys.size() * sizeof(uint64_t)); ptr += keys.size() * sizeof(uint64_t);
		memcpy(ptr, vals.data(), vals.size() * sizeof(float));
	}

	/**
	 * @brief Test function for converter development and debugging
	 * @param argc Command line argument count
	 * @param argv Command line arguments
	 * @param from_cl Command line parameters structure
	 * @note This function is currently disabled and contains various test code
	 *       for VDB conversion, GenericIO reading, and format testing
	 */
	void test_converter(int argc, char** argv, space_converter::FromCL& from_cl)
	{
		//TODO: Implement test cases for converter functionality
	}

	/**
	 * @brief Initialize the appropriate data converter based on input data type
	 * @param argc Command line argument count
	 * @param argv Command line arguments
	 * @param from_cl Command line parameters structure
	 * @param space_data Spatial data configuration
	 * @return Pointer to the initialized converter (caller must delete)
	 * @throws std::runtime_error if data type is unknown
	 * 
	 * @details Supports multiple data formats:
	 *   - GADGET: Gadget simulation format
	 *   - GADGET_SIMPLE: Simplified Gadget format
	 *   - CHANGA_TIPSY: ChaNGa Tipsy format
	 *   - CHANGA_NCHILADA: ChaNGa NChilada format
	 *   - HACC_GENERICIO: HACC GenericIO format (if compiled with support)
	 *   - HDF5: HDF5 format (if compiled with support)
	 *   - HACC_BIN: HACC binary format
	 *   - HACC_VTU: HACC particles in VTK XML .vtu/.vtp (if compiled with HACC and VTK support)
	 *   - IPIC3D_HDF5: iPIC3D HDF5 format (if compiled with support)
	 *   - PLUTO_VTK: PLUTO VTK rectilinear grid format (if compiled with support)
	 *   - RAMSES: RAMSES AMR output directory (if compiled with support)
	 *   - BHAC: BHAC native .dat snapshot (if compiled with support)
	 *   - FIL: FIL / Einstein Toolkit Carpet HDF5 3D output (if compiled with support)
	 *   - FIL_GRACE: FIL_GRACE (GRACE) HDF5 volume output (if compiled with support)
	 */
	common::vdb::ConvertVDBBase* init_converter(int argc, char** argv, space_converter::FromCL& from_cl, common::SpaceData& space_data)
	{
		common::vdb::ConvertVDBBase* convert_vdb_base = nullptr;

		if (from_cl.world_rank == 0)
			printf("Data: %s\n", from_cl.data_type.c_str());

		// Initialize the appropriate converter based on data type
		if (from_cl.data_type == "GADGET") {
			convert_vdb_base = new gadget::ConvertVDBGadget();
		}
		else if (from_cl.data_type == "GADGET_SIMPLE") {
			convert_vdb_base = new gadget_simple::ConvertVDBGadgetSimple();
		}
		else if (from_cl.data_type == "CHANGA_TIPSY") {
			convert_vdb_base = new changa::ConvertVDBChangaTipsy();
		}
		else if (from_cl.data_type == "CHANGA_NCHILADA") {
			convert_vdb_base = new changa::ConvertVDBChangaNchilada();
		}
#ifdef WITH_HACC
		else if (from_cl.data_type == "HACC_GENERICIO") {
			convert_vdb_base = new genericio::ConvertVDBHACCGenericIO();
		}
		else if (from_cl.data_type == "HACC_BIN") {
			convert_vdb_base = new haccbin::ConvertVDBHACCBin();
		}
#	ifdef WITH_VTK
		else if (from_cl.data_type == "HACC_VTU") {
			convert_vdb_base = new haccvtu::ConvertVDBHACCVtu();
		}
#	endif
#endif
#ifdef WITH_IPIC3D
		else if (from_cl.data_type == "IPIC3D_HDF5") {
			convert_vdb_base = new ipic3d::ConvertVDBIPIC3DHDF5();
		}
#endif		
#ifdef WITH_PLUTO
		else if (from_cl.data_type == "PLUTO_VTK") {
			convert_vdb_base = new plutovtk::ConvertVDBPlutoVTK();
		}
#endif
#ifdef WITH_RAMSES
		else if (from_cl.data_type == "RAMSES") {
			convert_vdb_base = new ramses::ConvertVDBRamses();
		}
#endif
#ifdef WITH_BHAC
		else if (from_cl.data_type == "BHAC") {
			convert_vdb_base = new bhac::ConvertVDBBhac();
		}
#endif
#ifdef WITH_FIL
		else if (from_cl.data_type == "FIL") {
			convert_vdb_base = new fil::ConvertVDBFil();
		}
#endif
#ifdef WITH_FIL_GRACE
		else if (from_cl.data_type == "FIL_GRACE") {
			convert_vdb_base = new fil_grace::ConvertVDBFilGrace();
		}
#endif
		else {
			throw std::runtime_error("Unknown data type [GADGET, CHANGA_TIPSY, CHANGA_NCHILADA, HACC_GENERICIO, HACC_BIN, HACC_VTU, IPIC3D_HDF5, PLUTO_VTK, RAMSES, BHAC, FIL, FIL_GRACE]");
		}

		// Other params
#ifdef WITH_GPU_CUDA
		if (from_cl.use_gpu && from_cl.world_rank == 0) {
			printf("Using GPU CUDA for computations\n");
		}
		convert_vdb_base->cache_manager.use_gpu = from_cl.use_gpu;
#endif

		// Sparse CUB output is produced by the GPU sort-reduce manager; without
		// --gpu the sparse grid lives in a CPU manager that cannot serialize it.
		// Dense CUB is serialized host-side and works everywhere.
		{
			bool gpu_active = false;
#ifdef WITH_GPU_CUDA
			gpu_active = from_cl.use_gpu;
#endif
			if (from_cl.use_cub && !gpu_active && space_data.extracted_type != common::SpaceData::ExtractedType::eDense) {
				if (from_cl.world_rank == 0)
					printf("Note: sparse --cub requires --gpu, falling back to OpenVDB output\n");
				from_cl.use_cub = false;
			}
		}
#ifdef WITH_CUDAKDTREE
		convert_vdb_base->cache_manager.use_dense_loop_over_voxels = from_cl.use_dense_loop_over_voxels;
		if (space_data.calc_radius_neigh > 0) {
			convert_vdb_base->cache_manager.calc_radius_neigh = space_data.calc_radius_neigh;
		}
#endif

		// Streaming mode. It only replaces the cached CPU grid conversion, so anything that
		// needs random access to all particles at once keeps the cache: the GPU path reads
		// device copies of these arrays, k-NN radius search builds a KD-tree over them, the
		// sorts permute their ids, and raw-particle export writes them out directly.
		{
			bool skip = from_cl.skip_cache_manager;
#ifdef WITH_GPU_CUDA
			if (skip && from_cl.use_gpu) {
				if (from_cl.world_rank == 0)
					printf("Note: --skip-cache-manager is a CPU-only option, ignored because --gpu is set\n");
				skip = false;
			}
#endif
			if (skip && (from_cl.use_sort_by_radius || from_cl.use_sort_by_non_overlap)) {
				if (from_cl.world_rank == 0)
					printf("Note: --skip-cache-manager ignored, particle sorting needs the cached particle arrays\n");
				skip = false;
			}
#if defined(WITH_CUDAKDTREE) || defined(WITH_NANOFLANN)			
			if (skip && space_data.calc_radius_neigh > 0) {
				if (from_cl.world_rank == 0)
					printf("Note: --skip-cache-manager ignored, --calc-radius-neigh needs the cached particle arrays\n");
				skip = false;
			}
#endif
			// The radius/rho file holds compact per-type arrays; mapping a reader id onto its
			// slot needs the cached slot -> reader id map (types may be interleaved, e.g. HACC).
			if (skip && space_data.calc_radius_neigh_file.length() > 0) {
				if (from_cl.world_rank == 0)
					printf("Note: --skip-cache-manager ignored, --calc-radius-neigh-file needs the cached particle arrays\n");
				skip = false;
			}
			if (skip && space_data.extracted_type == common::SpaceData::ExtractedType::eParticle) {
				if (from_cl.world_rank == 0)
					printf("Note: --skip-cache-manager ignored, raw particle export needs the cached particle arrays\n");
				skip = false;
			}
			if (skip && from_cl.world_rank == 0)
				printf("Streaming particles from the reader (--skip-cache-manager), particle cache disabled\n");

			convert_vdb_base->cache_manager.skip_cache = skip;
		}
		// MPI
		convert_vdb_base->cache_manager.world_rank = from_cl.world_rank;
		convert_vdb_base->cache_manager.world_size = from_cl.world_size;

		// CALL_MPI_BARRIER;
		// Initialize the converter library with MPI rank and size
		LOG_MeasureStart("init_lib");

		const char* converter_split_init_count = getenv("CONVERTER_SPLIT_INIT_COUNT");
		if (converter_split_init_count) {
			printf("WARNING (use CONVERTER_SPLIT_INIT_COUNT): This is a test version of the converter!\n");

			// Split initialization across process groups to reduce memory pressure
			// This is useful for very large scale runs where simultaneous initialization
			// can cause memory or I/O bottlenecks
			
			//double t_init = omp_get_wtime();

			int group_size = atoi(converter_split_init_count);
			int num_groups = (from_cl.world_size + group_size - 1) / group_size;

			for (int g = 0; g < num_groups; ++g) {
				int start = g * group_size;
				int end = std::min(start + group_size, from_cl.world_size);

				// Initialize library for processes in current group
				if (from_cl.world_rank >= start && from_cl.world_rank < end) {
					convert_vdb_base->init_lib(argc, argv, from_cl.world_rank, from_cl.world_size);
				}

				// Synchronize before next group proceeds
				// CALL_MPI_BARRIER;
				MPI_Barrier(MPI_COMM_WORLD);
			}				
			// CALL_MPI_BARRIER;
			// double t_init_end = omp_get_wtime();
			// if (from_cl.world_rank == 0) {
			// 	printf("rank #%d: CONVERTER_SPLIT_INIT time: %f\n", from_cl.world_rank, t_init_end - t_init);
			// }

			//printf("rank #%d: init_lib done\n", from_cl.world_rank);			
		}
		else {
			// CALL_MPI_BARRIER;
			// double t_init = omp_get_wtime();

			convert_vdb_base->init_lib(argc, argv, from_cl.world_rank, from_cl.world_size);

			// CALL_MPI_BARRIER;
			// double t_init_end = omp_get_wtime();
			// if (from_cl.world_rank == 0) {
			// 	printf("rank #%d: FINAL INIT time: %f\n", from_cl.world_rank, t_init_end - t_init);
			// }
		}

		// CALL_MPI_BARRIER;
		// Initialize the converter library with MPI rank and size
		LOG_MeasureStop("init_lib");

		if (from_cl.info) {
			return convert_vdb_base;
		}

		// Batch export (--export-data) of one particle type: cache only that type. A server
		// (remote) run can be asked for any type, so it keeps all of them.
		if (!from_cl.remote && space_data.particle_type >= 0)
			convert_vdb_base->cache_manager.cache_ptype = space_data.particle_type;

		LOG_MeasureStart("find_particle_positions");
		convert_vdb_base->find_particle_positions();
		LOG_MeasureStop("find_particle_positions");

		// Calculate particle radius using KD-tree algorithms
		// Radius is needed for proper density estimation and particle size
		LOG_MeasureStart("calculate_radius");

		// Determine if we should use cycling mode (no animation or using merged animation)
		bool use_cycling = space_data.anim_type == common::SpaceData::AnimType::eNone;		

		std::string calc_radius_neigh_file = space_data.calc_radius_neigh_file;

		// Calculate particle radii using CUDA KD-tree (GPU or CPU fallback)
#ifdef WITH_CUDAKDTREE
		if ((from_cl.use_cudakdtree || from_cl.use_cudakdtree_cpu) && (space_data.calc_radius_neigh > 0 || calc_radius_neigh_file.length() > 0)) {
			// Maximum radius for KNN search (can be set via environment variable)
			float max_radius = std::numeric_limits<float>::infinity();
			const char* converter_knn_max_radius = getenv("CONVERTER_KNN_MAX_RADIUS");
			if (converter_knn_max_radius) {
				max_radius = static_cast<float>(atof(converter_knn_max_radius));
				printf("Using max_radius: %f\n", max_radius);
			}
			common::SpaceData::DenseType rho_kernel = space_data.calc_radius_neigh_rho_kernel;
			convert_vdb_base->calculate_radius_by_cudakdtree(space_data.calc_radius_neigh, calc_radius_neigh_file, use_cycling, from_cl.use_cudakdtree_cpu, max_radius, rho_kernel);
		}
		else
#endif

		// Calculate particle radii using Nanoflann KD-tree (CPU)
#ifdef WITH_NANOFLANN		
		if (from_cl.use_nanoflann && (space_data.calc_radius_neigh > 0 || calc_radius_neigh_file.length() > 0)) {
			common::SpaceData::DenseType rho_kernel = space_data.calc_radius_neigh_rho_kernel;
			convert_vdb_base->calculate_radius_by_nanoflann(space_data.calc_radius_neigh, calc_radius_neigh_file, use_cycling, rho_kernel);
		}
		else
#endif
		// Load pre-computed radii from file if no KD-tree calculation requested
		if (calc_radius_neigh_file.length() > 0) {
			convert_vdb_base->read_radius_from_file(calc_radius_neigh_file);
		}

		// Override with constant radius if specified via environment variable
		//const char* converter_radius_particle_const = getenv("CONVERTER_RADIUS_PARTICLE_CONST");
		//if (converter_radius_particle_const) {
		//	convert_vdb_base->cache_manager.particle_radius_const = atof(converter_radius_particle_const);
		//}
		convert_vdb_base->cache_manager.particle_radius_const = space_data.particle_radius_const;

#ifdef WITH_GPU_CUDA
		// Upload the particle cache AFTER the k-NN radius/density calculation so the
		// device copies hold the final radii. (Uploading right after
		// find_particle_positions, as an earlier version did, left the GPU kernels
		// and GPU sorts working with the initial hsml-based radii whenever
		// --calc-radius-neigh or --calc-radius-neigh-file was used.)
		if (convert_vdb_base->cache_manager.use_gpu) {
			auto& cache = convert_vdb_base->cache_manager;
			// Only the exported particle type is read by the GPU conversion; stream it in
			// chunks when the resident cache would not fit the device
			cache.gpu_ptype = space_data.particle_type;
			cache.gpu_chunk = choose_gpu_chunk(from_cl, space_data, cache);
			unsigned long long gpu_chunk_max = cache.gpu_chunk;
			MPI_Allreduce(MPI_IN_PLACE, &gpu_chunk_max, 1, MPI_UNSIGNED_LONG_LONG, MPI_MAX, MPI_COMM_WORLD);
			if (gpu_chunk_max > 0 && from_cl.world_rank == 0)
				printf("GPU streaming: particle cache kept in host memory, chunks of up to %llu particles\n", gpu_chunk_max);
			cache.copy_particles_to_gpu();
		}
#endif

		// Enable sorting by radius if specified via command-line argument
		if (from_cl.use_sort_by_radius) {
			// Sorting methods
			//void sort_particles_by_radius_cpu();                        ///< Sort particle IDs by radius on CPU (ascending)
			//void sort_particles_by_radius_gpu();                        ///< Sort particle IDs by radius on GPU (ascending)
			//void sort_particles_by_radius_gpu_inplace();                ///< Sort particle IDs by radius on GPU using device pointers (no CPU<->GPU copy)

			// GPU sorts permute the device ids; when streaming the host ids drive the chunks
			if (convert_vdb_base->cache_manager.use_gpu && convert_vdb_base->cache_manager.gpu_chunk == 0) {
				convert_vdb_base->cache_manager.sort_particles_by_radius_gpu_inplace();
			}
			else {
				convert_vdb_base->cache_manager.sort_particles_by_radius_cpu();
			}			
		}

		// Enable spatial sorting to avoid atomic operations if specified via command-line argument
		if (from_cl.use_sort_by_non_overlap) {
			// Sort particles using Morton codes (Z-order curve) for spatial coherence
			// This minimizes overlapping voxel regions, significantly reducing atomic operation overhead
			// Can reduce GPU processing time from 20s to ~0.005s by eliminating atomic contention
			
			if (convert_vdb_base->cache_manager.use_gpu && convert_vdb_base->cache_manager.gpu_chunk == 0) {
				convert_vdb_base->cache_manager.sort_particles_by_nonoverlap_gpu_inplace();
			}
			else {
				convert_vdb_base->cache_manager.sort_particles_by_nonoverlap_cpu();
			}
		}

		LOG_MeasureStop("calculate_radius");

#ifdef WITH_CUDAKDTREE
		if (from_cl.use_dense_loop_over_voxels) {
			LOG_MeasureStart("build_voxel_kdtree");
			convert_vdb_base->build_voxel_kdtree(space_data.offset_position);
			LOG_MeasureStop("build_voxel_kdtree");
		}
#endif

		return convert_vdb_base;
	}

	/**
	 * @brief Clean up and destroy the converter instance
	 * @param convert_vdb_base Pointer to converter to be destroyed
	 */
	void deinit_converter(common::vdb::ConvertVDBBase* convert_vdb_base)
	{
		convert_vdb_base->finish_lib();
		delete convert_vdb_base;
	}

#ifdef WITH_OPENVDB
	/**
	 * @brief Calculate minimum and maximum values in an OpenVDB grid
	 * @param grid OpenVDB float grid to analyze
	 * @param min_val Output parameter for minimum value
	 * @param max_val Output parameter for maximum value
	 */
	void eval_min_max(openvdb::FloatGrid::Ptr grid, float &min_val, float &max_val)
	{
		openvdb::math::MinMax<float> extrema = openvdb::tools::minMax(grid->tree());
		min_val = extrema.min();
		max_val = extrema.max();
	}
#endif

	/**
	 * @brief Print information about particle types and blocks across all MPI ranks
	 * @param convert_vdb_base Converter instance
	 * @param from_cl Command line parameters
	 * @param types_and_blocks_global Output vector for aggregated particle type/block counts
	 * @note If info flag is set, program will exit after printing
	 */
	void print_info(common::vdb::ConvertVDBBase* convert_vdb_base, space_converter::FromCL& from_cl, std::vector<int>& types_and_blocks_global)
	{
		std::vector<int> types_and_blocks_local;
		convert_vdb_base->get_types_and_blocks(types_and_blocks_local);

		types_and_blocks_global.resize(types_and_blocks_local.size());

		// Aggregate counts from all MPI ranks
		MPI_Allreduce(types_and_blocks_local.data(), types_and_blocks_global.data(), types_and_blocks_local.size(), MPI_INT, MPI_SUM, MPI_COMM_WORLD);

		if (from_cl.world_rank == 0) {
			convert_vdb_base->print_types_and_blocks(types_and_blocks_global);
		}

		if (from_cl.info) {
			convert_vdb_base->finish_lib();

			MPI_Finalize();
			exit(0);
		}

	}

	/**
	 * @brief Find bounding box of particles across all MPI ranks
	 * @param convert_vdb_base Converter instance
	 * @param from_cl Command line parameters
	 * @param space_data Spatial data configuration (updated with bbox info)
	 * @param particle_type Type of particles to process
	 * 
	 * @details Computes local bounding box on each rank, then uses MPI reduction
	 *          to find global min/max. The bbox is expanded by 1 unit in each
	 *          direction and made symmetric around the center point.
	 */
	void find_bbox(common::vdb::ConvertVDBBase* convert_vdb_base, space_converter::FromCL& from_cl, common::SpaceData& space_data, int particle_type)
	{
		//CALL_MPI_BARRIER;
		LOG_MeasureStart("find_bbox");

		// double t_message_type2 = omp_get_wtime();
		// double t_find_bbox = omp_get_wtime();

		float bbox_min_orig_local[3], bbox_max_orig_local[3], bbox_min_orig[3], bbox_max_orig[3];

		// Find local bounding box for this rank's particles
		convert_vdb_base->iolib_find_bbox(
			particle_type,
			bbox_min_orig_local,
			bbox_max_orig_local,
			space_data.offset_position
		);

		//CALL_MPI_BARRIER;

		// if (from_cl.world_rank == 0)
		// 	printf("rank #%d: find bbox local: %f\n", from_cl.world_rank, omp_get_wtime() - t_message_type2);

		// t_find_bbox = omp_get_wtime();

		// Find global min/max across all MPI ranks
		MPI_Allreduce(bbox_min_orig_local, bbox_min_orig, 3, MPI_FLOAT, MPI_MIN, MPI_COMM_WORLD);
		MPI_Allreduce(bbox_max_orig_local, bbox_max_orig, 3, MPI_FLOAT, MPI_MAX, MPI_COMM_WORLD);

		// Expand bounding box by 1 unit in each direction. floor/ceil (not int
		// truncation) so negative coordinates are padded outward, not inward.
		// A fixed --bbox-orig replaces the data bbox (no padding).
		const float pad = space_data.use_bbox_orig ? 0.0f : 1.0f;
		for (int a = 0; a < 3; a++) {
			if (space_data.use_bbox_orig) {
				bbox_min_orig[a] = space_data.bbox_orig_fixed_min[a];
				bbox_max_orig[a] = space_data.bbox_orig_fixed_max[a];
			}
			space_data.bbox_min_orig[a] = static_cast<int>(std::floor(bbox_min_orig[a] - pad));
			space_data.bbox_max_orig[a] = static_cast<int>(std::ceil(bbox_max_orig[a] + pad));
		}

		// Calculate the largest dimension to create a symmetric (cubic) bounding box
		space_data.bbox_size_orig = std::max((double)space_data.bbox_max_orig[0] - (double)space_data.bbox_min_orig[0], (double)space_data.bbox_max_orig[1] - (double)space_data.bbox_min_orig[1]);
		space_data.bbox_size_orig = std::max(space_data.bbox_size_orig, (double)space_data.bbox_max_orig[2] - (double)space_data.bbox_min_orig[2]);
		// Round the cube edge up to an integer so the int min/max corners below
		// can represent it exactly.
		space_data.bbox_size_orig = std::ceil(space_data.bbox_size_orig);

		// Make the bounding box a cube of edge bbox_size_orig around each axis
		// center. The center must be computed from the ORIGINAL min/max before
		// either is overwritten (a previous version reused the already-updated min
		// when computing max, producing a non-cubic box on all non-longest axes and
		// desynchronizing send_bbox's mapping from the conversion kernels).
		for (int a = 0; a < 3; a++) {
			double center = ((double)space_data.bbox_min_orig[a] + (double)space_data.bbox_max_orig[a]) / 2.0;
			space_data.bbox_min_orig[a] = static_cast<int>(std::floor(center - space_data.bbox_size_orig / 2.0));
			space_data.bbox_max_orig[a] = space_data.bbox_min_orig[a] + static_cast<int>(space_data.bbox_size_orig);
		}

		//CALL_MPI_BARRIER;

		if (from_cl.world_rank == 0)
			printf("rank #%d: find bbox mpi - box_size: %f\n", from_cl.world_rank, space_data.bbox_size_orig);

		LOG_MeasureStop("find_bbox");
	}

	/**
	 * @brief Create an empty VDB grid structure based on extraction type
	 * @param grid_main Grid structure to be initialized
	 * @param from_cl Command line parameters
	 * @param space_data Spatial data configuration
	 * 
	 * @details Creates different grid types based on extraction mode:
	 *   - Dense: Regular 3D grid for volume data
	 *   - Particle: Raw particle data storage
	 *   - NanoVDB: Compact sparse grid format
	 *   - OpenVDB: Full-featured sparse grid format
	 */
	void create_grid(common::vdb::ConvertVDBBase* convert_vdb_base, common::vdb::VDBParticles& grid_main, space_converter::FromCL& from_cl, common::SpaceData& space_data)
	{
		LOG_MeasureStart("create_grid");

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
		//Raw particle data
		else if (space_data.extracted_type == common::SpaceData::ExtractedType::eParticle) {
			grid_main.type = common::vdb::VDBParticleType::eRawParticles;
		}
		// NanoVDB (compact sparse format)
		// else if (from_cl.use_nanovdb) {
		// 	grid_main.type = common::vdb::VDBParticleType::eNanoVDB;		
// 			grid_main.nano_grid = std::make_shared<nanovdb::tools::build::FloatGrid>(0.0f, "density", nanovdb::GridClass::FogVolume);
		// }
		// Sparse
		else {
// #ifdef WITH_OPENVDB
			// grid_main.type = common::vdb::VDBParticleType::eOpenVDB;
// 			grid_main.vdb_grid = openvdb::FloatGrid::create(0.0f);
// 			grid_main.vdb_grid->setGridClass(openvdb::GridClass::GRID_FOG_VOLUME);
// 			grid_main.vdb_grid->setName("density");
// #endif			
			if (from_cl.use_nanovdb) {
				grid_main.type = common::vdb::VDBParticleType::eNanoVDB;				
			} else if (from_cl.use_cub) {
				grid_main.type = common::vdb::VDBParticleType::eCUB;
			} else {
				grid_main.type = common::vdb::VDBParticleType::eOpenVDB;
			}

#ifdef WITH_GPU_CUDA			
			if (from_cl.use_gpu) {
				// Capacity = input of one sort-reduce. Sized from the exported particle type
				// (get_local_num_particles() counts every type, e.g. CHANGA gas + dark matter):
				// resident cache -> all its particles (+50% as before); GPU streaming -> one
				// chunk + the unique voxels accumulated so far (at most min(particles, voxels))
				const auto& cache = convert_vdb_base->cache_manager;
				const int ptype = space_data.particle_type;
				const size_t n = (ptype >= 0 && ptype < (int)cache.pos_particles_per_ptype.size())
					? cache.pos_particles_per_ptype[ptype].size() / 3
					: convert_vdb_base->get_local_num_particles();
				const size_t grid_voxels = (size_t)space_data.bbox_dim * space_data.bbox_dim * space_data.bbox_dim;

				auto gpu_manager = std::make_shared<common::vdb::sparse::VoxelGPUManagerSortReduce>();
				if (cache.gpu_chunk > 0)
					gpu_manager->init_capacity(cache.gpu_chunk + std::min(n, grid_voxels));
				else
					gpu_manager->init_capacity(std::max(n + n / 2, (size_t)1));
				grid_main.sparse_grid = gpu_manager;
			}
			else 
#endif			
			{
				//grid_main.sparse_grid = std::make_shared<common::vdb::sparse::VoxelOpenMPManager>();

				if (from_cl.use_nanovdb) {
					if (space_data.use_norm_value)
						grid_main.sparse_grid = std::make_shared<common::vdb::sparse::VoxelNanoVDBManagerFloat>();
					else
						grid_main.sparse_grid = std::make_shared<common::vdb::sparse::VoxelNanoVDBManagerFloat3>();
				} else {
#ifdef WITH_OPENVDB
					if (space_data.use_norm_value)
						grid_main.sparse_grid = std::make_shared<common::vdb::sparse::VoxelOpenVDBManagerFloat>();
					else
						grid_main.sparse_grid = std::make_shared<common::vdb::sparse::VoxelOpenVDBManagerFloat3>();
#endif
				}

				grid_main.sparse_grid->init(convert_vdb_base->get_local_num_particles()); // TODO: convert_vdb_base->get_local_num_particles()
			}
		}

		LOG_MeasureStop("create_grid");
	}

	/**
	 * @brief Convert particle data to VDB grid format
	 * @param convert_vdb_base Converter instance
	 * @param from_cl Command line parameters
	 * @param space_data Spatial data configuration
	 * @param grid_main Grid to populate with converted data
	 * 
	 * @details Reads particle data from the converter's I/O library and
	 *          rasterizes it into the VDB grid based on the specified
	 *          density estimation method and filtering parameters.
	 */
	void convert_to_grid(common::vdb::ConvertVDBBase* convert_vdb_base, space_converter::FromCL& from_cl, common::SpaceData& space_data, common::vdb::VDBParticles& grid_main)
	{
		LOG_MeasureStart("convert_to_grid");

		//CALL_MPI_BARRIER;

		// double t_convert = omp_get_wtime();

		// Convert particles to grid using specified parameters
		convert_vdb_base->set_block_component(space_data.block_component);
		convert_vdb_base->set_block_exp10(space_data.block_exp10);
		convert_vdb_base->set_block_scale(space_data.block_scale);

		convert_vdb_base->convert_iolib_to_grid(
			space_data.particle_type,
			space_data.particle_radius_multiplier,
			space_data.bbox_min,
			space_data.bbox_max,
			space_data.bbox_dim,
			space_data.bbox_min_orig,
			space_data.bbox_size_orig,
			space_data.dense_type,
			space_data.dense_norm,
			space_data.block_name_id,
			space_data.object_size,
			space_data.min_value_local,
			space_data.max_value_local,
			space_data.particles_count_local,
			grid_main,
			space_data.transform_scale,
			space_data.filter_min,
			space_data.filter_max,
			space_data.anim_type,
			space_data.frame,
			space_data.anim_start + from_cl.world_rank,
			space_data.bbox_sphere_pos,
			space_data.bbox_sphere_r,
			space_data.use_simple_density,
			space_data.use_norm_value,
			space_data.offset_position
		);

		//CALL_MPI_BARRIER;

		if (from_cl.world_rank == 0) {
			// printf("rank #%d: grid convert time: %f\n", from_cl.world_rank, omp_get_wtime() - t_convert);

			// Calculate bounding sphere center in original coordinate space
			float bbox_x_mid_orig = ((((space_data.bbox_min[0] / (float)space_data.object_size) + 
				(space_data.bbox_max[0] / (float)space_data.object_size)) / 2.0) * ((double)space_data.bbox_max_orig[0] - (double)space_data.bbox_min_orig[0])) + (double)space_data.bbox_min_orig[0];

			float bbox_y_mid_orig = ((((space_data.bbox_min[1] / (float)space_data.object_size) +
				(space_data.bbox_max[1] / (float)space_data.object_size)) / 2.0) * ((double)space_data.bbox_max_orig[1] - (double)space_data.bbox_min_orig[1])) + (double)space_data.bbox_min_orig[1];

			float bbox_z_mid_orig = ((((space_data.bbox_min[2] / (float)space_data.object_size) +
				(space_data.bbox_max[2] / (float)space_data.object_size)) / 2.0) * ((double)space_data.bbox_max_orig[2] - (double)space_data.bbox_min_orig[2])) + (double)space_data.bbox_min_orig[2];

			float bbox_x_r_orig = ((((-space_data.bbox_min[0] / (float)space_data.object_size) +
				(space_data.bbox_max[0] / (float)space_data.object_size)) / 2.0) * ((double)space_data.bbox_max_orig[0] - (double)space_data.bbox_min_orig[0]));// +(double)space_data.bbox_min_orig[0];

			float bbox_y_r_orig = ((((-space_data.bbox_min[1] / (float)space_data.object_size) +
				(space_data.bbox_max[1] / (float)space_data.object_size)) / 2.0) * ((double)space_data.bbox_max_orig[1] - (double)space_data.bbox_min_orig[1]));// + (double)space_data.bbox_min_orig[1];

			float bbox_z_r_orig = ((((-space_data.bbox_min[2] / (float)space_data.object_size) +
				(space_data.bbox_max[2] / (float)space_data.object_size)) / 2.0) * ((double)space_data.bbox_max_orig[2] - (double)space_data.bbox_min_orig[2]));// + (double)space_data.bbox_min_orig[2];

			printf("rank #%d: bbox-sphere coord: %f, %f, %f, bbox-sphere radius: %f\n", 
				from_cl.world_rank, bbox_x_mid_orig, bbox_y_mid_orig, bbox_z_mid_orig,
				std::max(bbox_x_r_orig, std::max(bbox_y_r_orig, bbox_z_r_orig)));

			printf("rank #%d: bbox coord: %f %f %f %f %f %f\n",
				from_cl.world_rank, space_data.bbox_min[0], space_data.bbox_min[1], space_data.bbox_min[2],
				space_data.bbox_max[0], space_data.bbox_max[1], space_data.bbox_max[2]);
		}

		LOG_MeasureStop("convert_to_grid");
	}

	/**
	 * @brief Find global minimum and maximum density values across all MPI ranks
	 * @param from_cl Command line parameters
	 * @param space_data Spatial data configuration (updated with global min/max)
	 * 
	 * @details Uses MPI_Allreduce to aggregate local min/max values from all
	 *          ranks and also sums up the total particle count.
	 */
	void find_minmax_value(space_converter::FromCL& from_cl, common::SpaceData& space_data)
	{
		LOG_MeasureStart("find_minmax_value");
		// double t_find_minmax = omp_get_wtime();

		// Find global min/max across all MPI ranks
		MPI_Allreduce(&space_data.min_value_local, &space_data.min_value, 1, MPI_FLOAT, MPI_MIN, MPI_COMM_WORLD);
		MPI_Allreduce(&space_data.max_value_local, &space_data.max_value, 1, MPI_FLOAT, MPI_MAX, MPI_COMM_WORLD);

		// Sum up total particle count from all ranks
		MPI_Allreduce(&space_data.particles_count_local, &space_data.particles_count, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);

		if (from_cl.world_rank == 0)
			printf("rank #%d: find minmax mpi - particles_count: %zu\n", from_cl.world_rank, space_data.particles_count);

		LOG_MeasureStop("find_minmax_value");
	}

	/**
	 * @brief Find min/max values after grid reduction (for animation frames)
	 * @param from_cl Command line parameters
	 * @param space_data Spatial data configuration
	 * 
	 * @details Only applicable when using animation mode (not None or AllMerge)
	 */
	void find_minmax_reduced_value(space_converter::FromCL& from_cl, common::SpaceData& space_data)
	{	
		if (space_data.anim_type != common::SpaceData::AnimType::eNone && space_data.anim_type != common::SpaceData::AnimType::eAllMerge) {
			LOG_MeasureStart("find_minmax_reduced_value");
			// double t_find_minmax = omp_get_wtime();

			float min_value_reduced = space_data.min_value_reduced;
			float max_value_reduced = space_data.max_value_reduced;

			// Find global min/max for reduced grids
			MPI_Allreduce(&min_value_reduced, &space_data.min_value_reduced, 1, MPI_FLOAT, MPI_MIN, MPI_COMM_WORLD);
			MPI_Allreduce(&max_value_reduced, &space_data.max_value_reduced, 1, MPI_FLOAT, MPI_MAX, MPI_COMM_WORLD);

			// if (from_cl.world_rank == 0)
			// 	printf("rank #%d: find reduced minmax mpi: %f\n", from_cl.world_rank, omp_get_wtime() - t_find_minmax);
			LOG_MeasureStop("find_minmax_reduced_value");
		}		
	}

	/**
	 * @brief Reduce/merge VDB grids from all MPI ranks into a single grid
	 * @param convert_vdb_base Converter instance
	 * @param from_cl Command line parameters
	 * @param space_data Spatial data configuration
	 * @param grid_main Local grid from this rank
	 * @param grid_main_sum Output merged grid (valid on rank 0 or all ranks for animation)
	 * 
	 * @details For dense grids, uses MPI_Reduce to sum values. For sparse grids,
	 *          uses a logarithmic tree reduction pattern to merge grids efficiently.
	 *          In animation mode, each rank keeps its own grid.
	 */
	void reduction(common::vdb::ConvertVDBBase* convert_vdb_base, space_converter::FromCL& from_cl, common::SpaceData& space_data, common::vdb::VDBParticles& grid_main, common::vdb::VDBParticles& grid_main_sum)
	{
		LOG_MeasureStart("reduction");
		//CALL_MPI_BARRIER;

		// double t_grid = omp_get_wtime();

		// Dense grid reduction
		if (space_data.extracted_type == common::SpaceData::ExtractedType::eDense) {
			grid_main_sum.type = common::vdb::VDBParticleType::eDense;

#ifdef WITH_GPU_CUDA
			if (from_cl.use_gpu)
			{
				grid_main_sum.dense_grid = std::make_shared<common::vdb::dense::VoxelGPUDenseManager>();
			}
			else
#endif			
			{
				grid_main_sum.dense_grid = std::make_shared<common::vdb::dense::VoxelCPUDenseManager>();
			}

			if (from_cl.world_rank == 0 || space_data.anim_type != common::SpaceData::AnimType::eNone) {
				// Allocate data_temp only if per-voxel weight normalization is needed (eVoxelVolume needs none)
				bool allocate_data_temp = (space_data.dense_norm == common::SpaceData::DenseNorm::eCount ||
					space_data.dense_norm == common::SpaceData::DenseNorm::eSPHInterpolation);
				grid_main_sum.dense_grid->create(space_data.bbox_dim, space_data.bbox_dim, space_data.bbox_dim, allocate_data_temp);
				memcpy(grid_main_sum.dense_grid->offset, grid_main.dense_grid->offset, sizeof(grid_main.dense_grid->offset));
			}

#ifdef WITH_GPU_CUDA
			common::vdb::dense::VoxelGPUDenseManager* grid_main_gpu_sum = dynamic_cast<common::vdb::dense::VoxelGPUDenseManager*>(grid_main_sum.dense_grid.get());
			common::vdb::dense::VoxelGPUDenseManager* grid_main_gpu = dynamic_cast<common::vdb::dense::VoxelGPUDenseManager*>(grid_main.dense_grid.get());
#endif

			if (space_data.anim_type != common::SpaceData::AnimType::eNone) {
#ifdef WITH_GPU_CUDA
				if (grid_main_gpu && grid_main_gpu_sum) {
					// Animation mode: each rank keeps its own grid (no reduction)
					CUDA_CHECK_ERROR(cudaMemcpy(grid_main_gpu_sum->d_data_density, grid_main_gpu->d_data_density, grid_main_gpu->memsize(), cudaMemcpyDeviceToDevice));
					// Copy temp buffer if both grids have it allocated
					if (grid_main_gpu->d_data_temp != nullptr && grid_main_gpu_sum->d_data_temp != nullptr) {
						CUDA_CHECK_ERROR(cudaMemcpy(grid_main_gpu_sum->d_data_temp, grid_main_gpu->d_data_temp, grid_main_gpu->memsize(), cudaMemcpyDeviceToDevice));
					}

				}
				else 
#endif
				{
					// Animation mode: each rank keeps its own grid (no reduction)
					memcpy(grid_main_sum.dense_grid->data_density.data(), grid_main.dense_grid->data_density.data(), grid_main.dense_grid->memsize());
					// Copy temp buffer if both grids have it allocated
					if (!grid_main.dense_grid->data_temp.empty() && !grid_main_sum.dense_grid->data_temp.empty()) {
						memcpy(grid_main_sum.dense_grid->data_temp.data(), grid_main.dense_grid->data_temp.data(), grid_main.dense_grid->memsize());
					}
				}
			}
			else {
#if defined(WITH_GPU_CUDA) && defined(WITH_CUDA_AWARE_MPI)
				if (grid_main_gpu && grid_main_gpu_sum) {
					// Standard mode: sum all grids to rank 0
					mpi_reduce(grid_main_gpu->d_data_density, grid_main_gpu_sum->d_data_density, grid_main.dense_grid->size());
					
					// Debug logging: print first 10 values from both arrays
					// DEBUG_PRINT_GPU_ARRAY(grid_main_gpu->d_data_density, grid_main.dense_grid->size(), "grid_main_gpu->d_data_density after mpi_reduce");
					// DEBUG_PRINT_GPU_ARRAY(grid_main_gpu_sum->d_data_density, grid_main.dense_grid->size(), "grid_main_gpu_sum->d_data_density after mpi_reduce");
					
					// Reduce the temp (weight) buffer. Collective: every rank must take part,
					// so decide on the local grid only (the sum grid exists on rank 0 only;
					// the receive buffer is ignored on the other ranks)
					if (grid_main_gpu->d_data_temp != nullptr) {
						mpi_reduce(grid_main_gpu->d_data_temp, grid_main_gpu_sum->d_data_temp, grid_main.dense_grid->size());
					}
				}
				else
#endif
				{
#if defined(WITH_GPU_CUDA)
					if (grid_main_gpu && grid_main_gpu_sum) {
						grid_main_gpu->from_device();
						grid_main_gpu_sum->from_device();
					}
#endif
					// Standard mode: sum all grids to rank 0
					mpi_reduce(grid_main.dense_grid->data_density.data(), grid_main_sum.dense_grid->data_density.data(), grid_main.dense_grid->size());
					// Reduce the temp (weight) buffer. Collective: every rank must take part,
					// so decide on the local grid only (the sum grid exists on rank 0 only;
					// the receive buffer is ignored on the other ranks). Checking the sum
					// grid as well made rank 0 wait alone -> deadlock with --dense-norm 1/2.
					if (!grid_main.dense_grid->data_temp.empty()) {
						mpi_reduce(grid_main.dense_grid->data_temp.data(), grid_main_sum.dense_grid->data_temp.data(), grid_main.dense_grid->size());
					}

#if defined(WITH_GPU_CUDA)
					if (grid_main_gpu_sum) {
						grid_main_gpu_sum->to_device();
					}
#endif
				}

			}

			grid_main.dense_grid->clear();
		}
		// Sparse grid reduction (VDB/NanoVDB/Particles)
		else {
			grid_main_sum.type = grid_main.type;

			if (grid_main_sum.type == common::vdb::VDBParticleType::eOpenVDB ||
				grid_main_sum.type == common::vdb::VDBParticleType::eNanoVDB ||
				grid_main_sum.type == common::vdb::VDBParticleType::eCUB) {
				grid_main_sum.sparse_grid = grid_main.sparse_grid;
// #ifdef WITH_OPENVDB
// 				grid_main_sum.vdb_grid = grid_main.vdb_grid;
// #endif
 			}
// 			else if (grid_main_sum.type == common::vdb::VDBParticleType::eNanoVDB)
// 				grid_main_sum.nano_grid = grid_main.nano_grid;
			else if (grid_main_sum.type == common::vdb::VDBParticleType::eRawParticles) {
				grid_main_sum.raw_particles = grid_main.raw_particles;
			}

			// Perform logarithmic tree reduction for sparse grids
			if (space_data.anim_type == common::SpaceData::AnimType::eNone || space_data.anim_type == common::SpaceData::AnimType::eAllMerge || space_data.anim_type == common::SpaceData::AnimType::eFrameExtract) {
				// Logarithmic reduction: pair-wise merging in a tree structure
				for (int step = 1; step < from_cl.world_size; step *= 2) {
					if (from_cl.world_rank % (2 * step) == 0) {
						// Receiving rank: merge data from partner
						if (from_cl.world_rank + step < from_cl.world_size) {

#if defined(WITH_GPU_CUDA) && defined(WITH_CUDA_AWARE_MPI)
							if (auto* gpu_mgr = dynamic_cast<common::vdb::sparse::VoxelGPUManagerSortReduce*>(grid_main_sum.sparse_grid.get())) {
								// RDMA path: receive directly into device buffer, merge on GPU
								size_t ns = 0;
								mpi_recv(&ns, sizeof(ns), MPI_BYTE, from_cl.world_rank + step, 0);

								uint8_t* d_buf = nullptr;
								CUDA_CHECK_ERROR(CUDA_MALLOC(&d_buf, ns));
								mpi_recv(d_buf, ns, MPI_BYTE, from_cl.world_rank + step, 0);
								common::vdb::sparse::VoxelGPUManagerSortReduce recv_mgr;
								recv_mgr.deserializeGPU(d_buf);
								CUDA_CHECK_ERROR(cudaFree(d_buf));
								gpu_mgr->merge(&recv_mgr);
							}
							else
#endif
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
						if (space_data.extracted_type == common::SpaceData::ExtractedType::eParticle) {
							std::vector<uint8_t> grid_handle_main;
							grid_main_sum.raw_particles.serialize(grid_handle_main);
							size_t ns = grid_handle_main.size();
							mpi_send(&ns, sizeof(ns), MPI_BYTE, from_cl.world_rank - step, 0);

							// TODO: GPU
							mpi_send(grid_handle_main.data(), ns, MPI_BYTE, from_cl.world_rank - step, 0);
						}
						else {
							// Sparse particle data
#if defined(WITH_GPU_CUDA) && defined(WITH_CUDA_AWARE_MPI)
							if (auto* gpu_mgr = dynamic_cast<common::vdb::sparse::VoxelGPUManagerSortReduce*>(grid_main_sum.sparse_grid.get())) {
								// RDMA path: serialize directly into device buffer, send via GPU-direct
								uint8_t* d_buf = nullptr;
								size_t ns = gpu_mgr->gpu_mem_size();
								CUDA_CHECK_ERROR(CUDA_MALLOC(&d_buf, ns));
								gpu_mgr->serializeGPU(d_buf);
								mpi_send(&ns, sizeof(ns), MPI_BYTE, from_cl.world_rank - step, 0);
								mpi_send(d_buf, ns, MPI_BYTE, from_cl.world_rank - step, 0);
								CUDA_CHECK_ERROR(cudaFree(d_buf));
							}
							else
#endif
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
			}
		}

		//CALL_MPI_BARRIER;

		// if (from_cl.world_rank == 0) {
		// 	printf("rank #%d: merged time: %f\n", from_cl.world_rank, omp_get_wtime() - t_grid);
		// }

		LOG_MeasureStop("reduction");
	}
	
	void finalize_grid(common::vdb::ConvertVDBBase* convert_vdb_base, FromCL& from_cl, common::SpaceData& space_data, common::vdb::VDBParticles& grid_main_sum, common::vdb::VDBParticles& grid_main_final)
	{
		LOG_MeasureStart("finalize_grid");

		if (from_cl.world_rank == 0 || space_data.anim_type != common::SpaceData::AnimType::eNone) {
			//Dense
			if (space_data.extracted_type == common::SpaceData::ExtractedType::eDense) {

				// double t = omp_get_wtime();

				grid_main_final.type = common::vdb::VDBParticleType::eVector;

				// Convert dense grid to sparse NanoVDB format
				if (from_cl.use_nanovdb) {
					auto nanovdb_handleI = convert_vdb_base->dense_to_nanovdb(grid_main_sum.dense_grid.get(), space_data.transform_scale, space_data.dense_type, space_data.dense_norm);

					nanovdb::GridHandle<nanovdb::HostBuffer> grid_handle_final = nanovdb::tools::createNanoGrid(*nanovdb_handleI);

					// Serialize NanoVDB to binary vector
					grid_main_final.vector_grid.resize(grid_handle_final.bufferSize());
					memcpy(grid_main_final.vector_grid.data(), grid_handle_final.data(), grid_handle_final.bufferSize());

					nanovdb::NanoGrid<float>* nanogrid = (nanovdb::NanoGrid<float>*) grid_handle_final.data();

					// Extract min/max from NanoVDB tree
					nanogrid->tree().extrema(space_data.min_value_reduced, space_data.max_value_reduced);
				}
				else if (from_cl.use_cub) {
					// Convert dense grid to CUB format (host-side): normalize like the
					// NanoVDB/OpenVDB converters, then pack non-zero voxels
#ifdef WITH_GPU_CUDA
					if (auto* dense_gpu = dynamic_cast<common::vdb::dense::VoxelGPUDenseManager*>(grid_main_sum.dense_grid.get()))
						dense_gpu->from_device();
#endif
					common::vdb::normalize_dense_values(grid_main_sum.dense_grid.get(), space_data.transform_scale, space_data.dense_norm);
					serialize_dense_to_cub(grid_main_sum.dense_grid.get(), space_data.transform_scale,
						grid_main_final.vector_grid, space_data.min_value_reduced, space_data.max_value_reduced);
				}
				// Convert dense grid to sparse OpenVDB format
				else {

#ifdef WITH_OPENVDB
					auto openvdb_handleI = convert_vdb_base->dense_to_openvdb(grid_main_sum.dense_grid.get(), space_data.transform_scale, space_data.dense_type, space_data.dense_norm);
					
					convert_vdb_base->openvdb_to_vector(openvdb_handleI, grid_main_final.vector_grid);
					printf("rank #%d: Active voxels in input grid: %lld\n", from_cl.world_rank, openvdb_handleI->activeVoxelCount());

					eval_min_max(openvdb_handleI, space_data.min_value_reduced, space_data.max_value_reduced);
#endif
				}

				printf("rank #%d: minI: %e, maxI: %e, reduced: minI: %e, maxI: %e\n", from_cl.world_rank, space_data.min_value, space_data.max_value, space_data.min_value_reduced, space_data.max_value_reduced);
				//printf("rank #%d: final grid time (Dense): %f\n", from_cl.world_rank, omp_get_wtime() - t);

				// Optionally save raw volume data
				if (space_data.extracted_dense_type == common::SpaceData::ExtractedDenseType::eRAW)
					save_raw_volume(convert_vdb_base, from_cl, space_data, grid_main_sum);
				else if (space_data.extracted_dense_type == common::SpaceData::ExtractedDenseType::eVTI)
					save_vti_volume(convert_vdb_base, from_cl, space_data, grid_main_sum);
			}
			// Sparse grid finalization
			else {
				// double t = omp_get_wtime();

				grid_main_final.type = common::vdb::VDBParticleType::eVector;

				// Grid already in vector format (from reduction)
				if (grid_main_sum.type == common::vdb::VDBParticleType::eVector) {
					grid_main_final.vector_grid = std::move(grid_main_sum.vector_grid);
				}
				// Raw particle data
				else if (space_data.extracted_type == common::SpaceData::ExtractedType::eParticle) {
					grid_main_sum.raw_particles.serialize(grid_main_final.vector_grid);

					space_data.min_value_reduced = space_data.min_value;
					space_data.max_value_reduced = space_data.max_value;

					// Optionally save as VDB point cloud
					if (space_data.extracted_particle_type == common::SpaceData::ExtractedParticleType::eVDB)
						save_raw_particles_to_vdb(convert_vdb_base, from_cl, space_data, grid_main_sum);
					else if (space_data.extracted_particle_type == common::SpaceData::ExtractedParticleType::eVTP)
						save_raw_particles_to_vtp(convert_vdb_base, from_cl, space_data, grid_main_sum);

					printf("rank #%d: Particles count: %zu\n", from_cl.world_rank, (size_t)(grid_main_sum.raw_particles.data[0].values.size() / 3));
				}
				// Convert NanoVDB to binary format
				else if (from_cl.use_nanovdb) {

					common::vdb::sparse::VoxelNanoVDBManagerFloat* nanovdb_manager_float = dynamic_cast<common::vdb::sparse::VoxelNanoVDBManagerFloat*>(grid_main_sum.sparse_grid.get());
					common::vdb::sparse::VoxelNanoVDBManagerFloat3* nanovdb_manager_float3 = dynamic_cast<common::vdb::sparse::VoxelNanoVDBManagerFloat3*>(grid_main_sum.sparse_grid.get());

					if (nanovdb_manager_float) {
						auto nanovdb_handleI = nanovdb_manager_float->nano_grid;
						nanovdb::GridHandle<nanovdb::HostBuffer> grid_handle_final = nanovdb::tools::createNanoGrid(*nanovdb_handleI);

						// Serialize NanoVDB to binary vector
						grid_main_final.vector_grid.resize(grid_handle_final.bufferSize());
						memcpy(grid_main_final.vector_grid.data(), grid_handle_final.data(), grid_handle_final.bufferSize());
					}
					else if (nanovdb_manager_float3) {
						auto nanovdb_handleI = nanovdb_manager_float3->nano_grid;
						nanovdb::GridHandle<nanovdb::HostBuffer> grid_handle_final = nanovdb::tools::createNanoGrid(*nanovdb_handleI);

						// Serialize NanoVDB to binary vector
						grid_main_final.vector_grid.resize(grid_handle_final.bufferSize());
						memcpy(grid_main_final.vector_grid.data(), grid_handle_final.data(), grid_handle_final.bufferSize());
					}
					else {
						auto nanovdb_handleI = convert_vdb_base->sparse_to_nanovdb(grid_main_sum.sparse_grid.get());
						nanovdb::GridHandle<nanovdb::HostBuffer> grid_handle_final = nanovdb::tools::createNanoGrid(*nanovdb_handleI);

						// Serialize NanoVDB to binary vector
						grid_main_final.vector_grid.resize(grid_handle_final.bufferSize());
						memcpy(grid_main_final.vector_grid.data(), grid_handle_final.data(), grid_handle_final.bufferSize());
					}
				}
				else if (from_cl.use_cub) {
#ifdef WITH_GPU_CUDA
					// Convert to CUB format (header + packed keys/values from the GPU
					// sort-reduce manager). CUB with CPU managers is prevented up-front
					// in init_converter (falls back to OpenVDB), so the cast is guarded
					// only against logic errors.
					common::vdb::sparse::VoxelGPUManagerSortReduce* gpu_mgr = dynamic_cast<common::vdb::sparse::VoxelGPUManagerSortReduce*>(grid_main_sum.sparse_grid.get());
					if (gpu_mgr) {
						grid_main_final.vector_grid.resize(gpu_mgr->get_header_size() + gpu_mgr->mem_size());
						gpu_mgr->get_header(grid_main_final.vector_grid.data());
						gpu_mgr->serializeCPU(grid_main_final.vector_grid.data() + gpu_mgr->get_header_size());
						// Reduced extrema over the accumulated voxel values
						gpu_mgr->find_min_max(space_data.min_value_reduced, space_data.max_value_reduced);
					}
					else {
						printf("rank #%d: Error: CUB finalize requires the GPU sparse manager\n", from_cl.world_rank);
					}
#endif
				}
				// Convert OpenVDB to binary format
				else {

//#ifdef WITH_OPENVDB
//					convert_vdb_base->openvdb_to_vector(grid_main_sum.vdb_grid, grid_main_final.vector_grid);
//					eval_min_max(grid_main_sum.vdb_grid, space_data.min_value_reduced, space_data.max_value_reduced);
//					std::cout << "Active voxels in input grid: " << grid_main_sum.vdb_grid->activeVoxelCount() << std::endl;
//#endif

#ifdef WITH_OPENVDB
					common::vdb::sparse::VoxelOpenVDBManagerFloat* openvdb_manager_float = dynamic_cast<common::vdb::sparse::VoxelOpenVDBManagerFloat*>(grid_main_sum.sparse_grid.get());
					common::vdb::sparse::VoxelOpenVDBManagerFloat3* openvdb_manager_float3 = dynamic_cast<common::vdb::sparse::VoxelOpenVDBManagerFloat3*>(grid_main_sum.sparse_grid.get());

					if (openvdb_manager_float) {
						openvdb_manager_float->serialize(grid_main_final.vector_grid);
						auto openvdb_handleI = openvdb_manager_float->vdb_grid;
						//convert_vdb_base->openvdb_to_vector(openvdb_handleI, grid_main_final.vector_grid);
						eval_min_max(openvdb_handleI, space_data.min_value_reduced, space_data.max_value_reduced);
						printf("rank #%d: Active voxels in input grid: %lld\n", from_cl.world_rank, openvdb_handleI->activeVoxelCount());
					}
					else if (openvdb_manager_float3) {
						openvdb_manager_float3->serialize(grid_main_final.vector_grid);
						auto openvdb_handleI = openvdb_manager_float3->vdb_grid;

						//convert_vdb_base->openvdb_to_vector(openvdb_handleI, grid_main_final.vector_grid);
						//eval_min_max(openvdb_handleI, space_data.min_value_reduced, space_data.max_value_reduced);
						auto extrema = openvdb::tools::minMax(openvdb_handleI->tree());
						space_data.min_value_reduced = extrema.min().length();
						space_data.max_value_reduced = extrema.max().length();

						printf("rank #%d: Active voxels in input grid: %lld\n", from_cl.world_rank, openvdb_handleI->activeVoxelCount());
					}
					else {
						auto openvdb_handleI = convert_vdb_base->sparse_to_openvdb(grid_main_sum.sparse_grid.get());

						convert_vdb_base->openvdb_to_vector(openvdb_handleI, grid_main_final.vector_grid);
						eval_min_max(openvdb_handleI, space_data.min_value_reduced, space_data.max_value_reduced);
						printf("rank #%d: Active voxels in input grid: %lld\n", from_cl.world_rank, openvdb_handleI->activeVoxelCount());
					}
#endif
				}

				// CALL_MPI_BARRIER;

				printf("rank #%d: minI: %e, maxI: %e, reduced: minI: %e, maxI: %e\n", from_cl.world_rank, space_data.min_value, space_data.max_value, space_data.min_value_reduced, space_data.max_value_reduced);
				printf("rank #%d: grid_handle_merged_size: %zu\n", from_cl.world_rank, grid_main_final.vector_grid.size());
				// printf("rank #%d: final grid time: %f\n", from_cl.world_rank, omp_get_wtime() - t);
			}

			//printf("rank #%d: normalize_values: %f, voxels_count: %lld, voxels_count_zero: %lld\n", from_cl.world_rank, omp_get_wtime() - t, voxels_count, voxels_count_zero);

			if (space_data.extracted_type == common::SpaceData::ExtractedType::eDense) {
				grid_main_sum.dense_grid->clear();
			}
		}
		LOG_MeasureStop("finalize_grid");
	}


	/**
	 * @brief Build the base output file path (no frame/rank suffix or extension yet).
	 *
	 * Uses the user-provided --output-file when set, otherwise falls back to the
	 * automatic "<output-path>/<type-name>_<dataset-name>" naming. A relative
	 * --output-file is placed inside --output-path (when given) so the two flags
	 * compose; the result is made absolute so logs show where the file went.
	 */
	static std::string output_base_filepath(common::vdb::ConvertVDBBase* convert_vdb_base, const FromCL& from_cl, const common::SpaceData& space_data)
	{
		if (!from_cl.output_file.empty()) {
			std::filesystem::path file(from_cl.output_file);
			if (file.is_relative() && !from_cl.output_path.empty()) {
				file = std::filesystem::path(from_cl.output_path) / file;
			}
			std::error_code ec;
			std::filesystem::path abs = std::filesystem::absolute(file, ec);
			return ec ? file.string() : abs.string();
		}
		return from_cl.output_path + "/" + convert_vdb_base->get_type_name(space_data.particle_type) + "_" + convert_vdb_base->get_dataset_name(space_data.block_name_id);
	}

	/**
	 * @brief Save VDB grid to file
	 * @param convert_vdb_base Converter instance
	 * @param from_cl Command line parameters
	 * @param space_data Spatial data configuration
	 * @param grid_main_final Grid to save
	 * @param particle_type Type of particle data in grid
	 * @param only_rank0 If true, only rank 0 saves (default behavior for merged grids)
	 * 
	 * @details Saves in multiple formats based on grid type:
	 *   - .vdb: OpenVDB format
	 *   - .nvdb: NanoVDB format
	 *   - .bin: Binary particle data
	 *   - .part: Raw particle format
	 *   - .raw: Raw volume data
	 */
	void save_vdb(common::vdb::ConvertVDBBase* convert_vdb_base, FromCL& from_cl, common::SpaceData& space_data, common::vdb::VDBParticles& grid_main_final, common::vdb::VDBParticleType particle_type, bool only_rank0)
	{
		LOG_MeasureStart("save_vdb");

		if (!only_rank0 || from_cl.world_rank == 0 ||
			((space_data.anim_type != common::SpaceData::AnimType::eNone && space_data.anim_type != common::SpaceData::AnimType::eAllMerge) &&
			 ((space_data.anim_type == common::SpaceData::AnimType::eFrameExtract && space_data.frame == space_data.anim_start + from_cl.world_rank) ||
			  space_data.anim_type == common::SpaceData::AnimType::eAllPath))) {
			
			// Build output filename
			std::string full_filepath = output_base_filepath(convert_vdb_base, from_cl, space_data);

			// Add frame/rank suffix for animation sequences
			if (!only_rank0 || (space_data.anim_type != common::SpaceData::AnimType::eNone && space_data.anim_type != common::SpaceData::AnimType::eAllMerge)) {
				char temp[1024];
				snprintf(temp, sizeof(temp), "%d_%05d", space_data.anim_task_counter, from_cl.world_rank);
				full_filepath = full_filepath + "_" + std::string(temp);
			}

			// Determine file extension based on data type

			if (particle_type == common::vdb::VDBParticleType::eRawParticles) {
				full_filepath = full_filepath + std::string(".part");
			}
			else if (particle_type == common::vdb::VDBParticleType::eVector) {
				if (space_data.extracted_type == common::SpaceData::ExtractedType::eParticle) {
					full_filepath = full_filepath + std::string(".bin");
				}
				else if (from_cl.use_nanovdb) {
					full_filepath = full_filepath + std::string(".nvdb");
				}
				else if (from_cl.use_cub) {
					full_filepath = full_filepath + std::string(".cub");
				}
				else {
					full_filepath = full_filepath + std::string(".vdb");
				}				
			}
			else if (particle_type == common::vdb::VDBParticleType::eNanoVDB) {
				full_filepath = full_filepath + std::string(".nvdb");
			}
			else if (particle_type == common::vdb::VDBParticleType::eCUB) {
				full_filepath = full_filepath + std::string(".cub");
			}
			else {
				full_filepath = full_filepath + std::string(".vdb");
			}
			space_data.full_filepath = full_filepath;

			// Save based on particle type
			if (particle_type == common::vdb::VDBParticleType::eOpenVDB) {
#ifdef WITH_OPENVDB
				common::vdb::sparse::VoxelOpenVDBManagerFloat* openvdb_manager_float = dynamic_cast<common::vdb::sparse::VoxelOpenVDBManagerFloat*>(grid_main_final.sparse_grid.get());
				common::vdb::sparse::VoxelOpenVDBManagerFloat3* openvdb_manager_float3 = dynamic_cast<common::vdb::sparse::VoxelOpenVDBManagerFloat3*>(grid_main_final.sparse_grid.get());

				if (openvdb_manager_float) {
					auto openvdb_handleI = openvdb_manager_float->vdb_grid;
					openvdb::io::File(full_filepath).write({ openvdb_handleI });
				}
				else if (openvdb_manager_float3) {
					auto openvdb_handleI = openvdb_manager_float3->vdb_grid;
					openvdb::io::File(full_filepath).write({ openvdb_handleI });
				}
				else {
					auto openvdb_handleI = convert_vdb_base->sparse_to_openvdb(grid_main_final.sparse_grid.get());
					openvdb::io::File(full_filepath).write({ openvdb_handleI });
				}
#endif

				printf("rank #%d: finished: %s\n", from_cl.world_rank, full_filepath.c_str());
			}
			// Save serialized VDB data (NanoVDB or binary particle data)
			else if (particle_type == common::vdb::VDBParticleType::eVector) {

				// Open a file in binary mode
				std::ofstream output_file(full_filepath, std::ios::binary);
				if (!output_file) {
					printf("Unable to open file for writing: %s\n", full_filepath.c_str());
					return;
				}

				// Write the vector data to file
				output_file.write((char*)grid_main_final.vector_grid.data(), grid_main_final.vector_grid.size());

				// Close the file
				output_file.close();

				printf("rank #%d: finished: %s\n", from_cl.world_rank, full_filepath.c_str());

			}
			else if (particle_type == common::vdb::VDBParticleType::eNanoVDB) {
//				nanovdb::GridHandle<nanovdb::HostBuffer> grid_handle_final = nanovdb::tools::createNanoGrid(*grid_main_final.nano_grid);

				common::vdb::sparse::VoxelNanoVDBManagerFloat* nanovdb_manager_float = dynamic_cast<common::vdb::sparse::VoxelNanoVDBManagerFloat*>(grid_main_final.sparse_grid.get());
				common::vdb::sparse::VoxelNanoVDBManagerFloat3* nanovdb_manager_float3 = dynamic_cast<common::vdb::sparse::VoxelNanoVDBManagerFloat3*>(grid_main_final.sparse_grid.get());
				if (nanovdb_manager_float) {
					auto nanovdb_handleI = nanovdb_manager_float->nano_grid;
					nanovdb::GridHandle<nanovdb::HostBuffer> grid_handle_final = nanovdb::tools::createNanoGrid(*nanovdb_handleI);
					nanovdb::io::writeGrid(space_data.full_filepath, grid_handle_final);
				}
				else if (nanovdb_manager_float3) {
					auto nanovdb_handleI = nanovdb_manager_float3->nano_grid;
					nanovdb::GridHandle<nanovdb::HostBuffer> grid_handle_final = nanovdb::tools::createNanoGrid(*nanovdb_handleI);
					nanovdb::io::writeGrid(space_data.full_filepath, grid_handle_final);
				}
				else {
					auto nanovdb_handleI = convert_vdb_base->sparse_to_nanovdb(grid_main_final.sparse_grid.get());
					nanovdb::GridHandle<nanovdb::HostBuffer> grid_handle_final = nanovdb::tools::createNanoGrid(*nanovdb_handleI);
					nanovdb::io::writeGrid(space_data.full_filepath, grid_handle_final);
				}

				printf("rank #%d: finished: %s\n", from_cl.world_rank, full_filepath.c_str());
			}
			else if (particle_type == common::vdb::VDBParticleType::eCUB) {
				// Per-rank CUB save (use_save_mpirank path): same serialization as
				// finalize_grid's CUB branch
#ifdef WITH_GPU_CUDA
				common::vdb::sparse::VoxelGPUManagerSortReduce* gpu_mgr = dynamic_cast<common::vdb::sparse::VoxelGPUManagerSortReduce*>(grid_main_final.sparse_grid.get());
				if (gpu_mgr) {
					std::vector<uint8_t> cub_data(gpu_mgr->get_header_size() + gpu_mgr->mem_size());
					gpu_mgr->get_header(cub_data.data());
					gpu_mgr->serializeCPU(cub_data.data() + gpu_mgr->get_header_size());

					std::ofstream output_file(full_filepath, std::ios::binary);
					if (!output_file) {
						printf("Unable to open file for writing: %s\n", full_filepath.c_str());
						return;
					}
					output_file.write((char*)cub_data.data(), cub_data.size());
					printf("rank #%d: finished: %s\n", from_cl.world_rank, full_filepath.c_str());
				}
				else
#endif
				{
					printf("rank #%d: CUB save requires the GPU sparse manager, skipping %s\n", from_cl.world_rank, full_filepath.c_str());
				}
			}
			// Save raw particle format
			else if (particle_type == common::vdb::VDBParticleType::eRawParticles) {
				std::vector<uint8_t> grid_handle_main;
				grid_main_final.raw_particles.serialize(grid_handle_main);
				
				// Save serialized particle data
				std::ofstream output_file(full_filepath, std::ios::binary);
				if (!output_file) {
					printf("Unable to open file for writing: %s\n", full_filepath.c_str());
					return;
				}

				// Write the content of the vector to the file
				output_file.write((char*)grid_handle_main.data(), grid_handle_main.size());

				// Close the file
				output_file.close();

				printf("rank #%d: finished: %s\n", from_cl.world_rank, full_filepath.c_str());
			}
			// Save dense volume format
			else if (particle_type == common::vdb::VDBParticleType::eDense) {
				if (space_data.extracted_dense_type == common::SpaceData::ExtractedDenseType::eRAW)
					save_raw_volume(convert_vdb_base, from_cl, space_data, grid_main_final, only_rank0);
				else if (space_data.extracted_dense_type == common::SpaceData::ExtractedDenseType::eVTI)
					save_vti_volume(convert_vdb_base, from_cl, space_data, grid_main_final, only_rank0);				
			}
			else {
				printf("Unknown Type for Saving\n");
			}
		}

		LOG_MeasureStop("save_vdb");
	}

	/**
	 * @brief Save raw volume data to binary file
	 * @param convert_vdb_base Converter instance
	 * @param from_cl Command line parameters
	 * @param space_data Spatial data configuration
	 * @param grid_main Grid containing dense volume data
	 * @param only_rank0 If true, only rank 0 saves
	 * 
	 * @details Saves dense voxel data as raw binary float array.
	 *          Filename includes grid dimensions (e.g., _512_512_512_float.raw)
	 */
	void save_raw_volume(common::vdb::ConvertVDBBase* convert_vdb_base, FromCL& from_cl, common::SpaceData& space_data, common::vdb::VDBParticles& grid_main, bool only_rank0)
	{
		LOG_MeasureStart("save_raw_volume");

		if (grid_main.dense_grid->data_density.size() > 0) {
			if (!only_rank0 || from_cl.world_rank == 0) {
				// Build output filename with dimensions
				std::string full_filepath = output_base_filepath(convert_vdb_base, from_cl, space_data);
				if (!only_rank0 || (space_data.anim_type != common::SpaceData::AnimType::eNone && space_data.anim_type != common::SpaceData::AnimType::eAllMerge)) {
					char temp[1024];
					snprintf(temp, sizeof(temp), "%d_%05d", space_data.anim_task_counter, from_cl.world_rank);
					full_filepath = full_filepath + "_" + std::string(temp);
				}

				full_filepath = full_filepath
					+ std::string("_") + std::to_string(grid_main.dense_grid->x())
					+ std::string("_") + std::to_string(grid_main.dense_grid->y())
					+ std::string("_") + std::to_string(grid_main.dense_grid->z())
					+ std::string("_float.raw");

				space_data.full_filepath = full_filepath;

				// Write raw float data to file
				std::ofstream out(full_filepath.c_str(), std::ios::binary);
				out.write((const char*)grid_main.dense_grid->data_density.data(), grid_main.dense_grid->data_density.size() * sizeof(grid_main.dense_grid->data_density[0]));

				printf("rank #%d: finished: %s\n", from_cl.world_rank, full_filepath.c_str());
			}
		}

		LOG_MeasureStop("save_raw_volume");
	}

	/**
	 * @brief Save dense volume data to VTK ImageData (.vti) file
	 * @param convert_vdb_base Converter instance
	 * @param from_cl Command line parameters
	 * @param space_data Spatial data configuration
	 * @param grid_main Grid containing dense volume data
	 * @param only_rank0 If true, only rank 0 saves
	 */
	void save_vti_volume(common::vdb::ConvertVDBBase* convert_vdb_base, FromCL& from_cl, common::SpaceData& space_data, common::vdb::VDBParticles& grid_main, bool only_rank0)
	{
		LOG_MeasureStart("save_vti_volume");

		if (grid_main.dense_grid->data_density.size() > 0) {
			if (!only_rank0 || from_cl.world_rank == 0) {
				std::string full_filepath = output_base_filepath(convert_vdb_base, from_cl, space_data);
				if (!only_rank0 || (space_data.anim_type != common::SpaceData::AnimType::eNone && space_data.anim_type != common::SpaceData::AnimType::eAllMerge)) {
					char temp[1024];
					snprintf(temp, sizeof(temp), "%d_%05d", space_data.anim_task_counter, from_cl.world_rank);
					full_filepath = full_filepath + "_" + std::string(temp);
				}

				full_filepath = full_filepath
					+ std::string("_") + std::to_string(grid_main.dense_grid->x())
					+ std::string("_") + std::to_string(grid_main.dense_grid->y())
					+ std::string("_") + std::to_string(grid_main.dense_grid->z())
					+ std::string("_float.vti");

				space_data.full_filepath = full_filepath;

#ifdef WITH_VTK
				const size_t dim_x = grid_main.dense_grid->x();
				const size_t dim_y = grid_main.dense_grid->y();
				const size_t dim_z = grid_main.dense_grid->z();
				const vtkIdType num_points = static_cast<vtkIdType>(grid_main.dense_grid->data_density.size());

				auto image_data = vtkSmartPointer<vtkImageData>::New();
				image_data->SetDimensions(static_cast<int>(dim_x), static_cast<int>(dim_y), static_cast<int>(dim_z));
				const double spacing = static_cast<double>(space_data.transform_scale);
				image_data->SetOrigin(
					static_cast<double>(grid_main.dense_grid->offset[0]) * spacing,
					static_cast<double>(grid_main.dense_grid->offset[1]) * spacing,
					static_cast<double>(grid_main.dense_grid->offset[2]) * spacing);
				image_data->SetSpacing(spacing, spacing, spacing);

				auto density_array = vtkSmartPointer<vtkFloatArray>::New();
				density_array->SetName("density");
				density_array->SetNumberOfComponents(1);
				density_array->SetNumberOfTuples(num_points);

				for (vtkIdType i = 0; i < num_points; i++) {
					density_array->SetValue(i, grid_main.dense_grid->data_density[static_cast<size_t>(i)]);
				}

				image_data->GetPointData()->SetScalars(density_array);

				auto writer = vtkSmartPointer<vtkXMLImageDataWriter>::New();
				writer->SetFileName(full_filepath.c_str());
				writer->SetInputData(image_data);
				writer->SetDataModeToBinary();

				if (!writer->Write()) {
					printf("Unable to write file: %s\n", full_filepath.c_str());
					return;
				}

				printf("rank #%d: finished: %s\n", from_cl.world_rank, full_filepath.c_str());
#else
				printf("VTK support is not enabled, cannot write file: %s\n", full_filepath.c_str());
#endif
			}
		}

		LOG_MeasureStop("save_vti_volume");
	}

	/**
	 * @brief Save raw particle data as OpenVDB point cloud
	 * @param convert_vdb_base Converter instance
	 * @param from_cl Command line parameters
	 * @param space_data Spatial data configuration
	 * @param grid_main Grid containing raw particle data
	 * 
	 * @details Converts raw particle attributes to OpenVDB points format with
	 *          support for multiple attributes (position, density, velocity, etc.)
	 *          Only rank 0 performs the conversion and save.
	 */
	void save_raw_particles_to_vdb(common::vdb::ConvertVDBBase* convert_vdb_base, FromCL& from_cl, common::SpaceData& space_data, common::vdb::VDBParticles& grid_main)
	{
		LOG_MeasureStart("save_raw_particles_to_vdb");

#ifdef WITH_OPENVDB
		if (/*from_cl.use_rawpart2vdb &&*/ grid_main.raw_particles.data.size() > 0) {
			if (from_cl.world_rank == 0) {
				std::string full_filepath = output_base_filepath(convert_vdb_base, from_cl, space_data);

				if (space_data.anim_type != common::SpaceData::AnimType::eNone && space_data.anim_type != common::SpaceData::AnimType::eAllMerge) {
					char temp[1024];
					snprintf(temp, sizeof(temp), "%d_%05d", space_data.anim_task_counter, from_cl.world_rank);
					full_filepath = full_filepath + "_" + std::string(temp);
					//space_data.anim_task_counter++;
				}

				full_filepath = full_filepath + std::string(".part.vdb");
				space_data.full_filepath = full_filepath;

				// positions
				std::vector<openvdb::Vec3f> points;
				for (size_t type = 0; type < grid_main.raw_particles.data.size(); type++) {
					const std::string attrib_name = grid_main.raw_particles.data[type].name;
					if (attrib_name == "position") {
						const size_t num_points = grid_main.raw_particles.data[type].values.size() / 3;
						points.resize(num_points);
#pragma omp parallel for
						for (size_t i = 0; i < num_points; i++) {
							points[i] = openvdb::Vec3f(grid_main.raw_particles.data[type].values[i * 3 + 0], grid_main.raw_particles.data[type].values[i * 3 + 1], grid_main.raw_particles.data[type].values[i * 3 + 2]);
						}
						break;
					}
				}

				// Compute voxel size and create the transform				
				openvdb::points::PointAttributeVector positions_wrapper(points);
				float vSize = openvdb::points::computeVoxelSize(positions_wrapper, 8);
				openvdb::math::Transform::Ptr transform = openvdb::math::Transform::createLinearTransform(vSize);

				// Create a PointIndexGrid. This can be done automatically on creation of the grid, however as this index grid is
				// required for the position and radius attributes, we create one we can use for both attribute creations.
				openvdb::tools::PointIndexGrid::Ptr pt_index = openvdb::tools::createPointIndexGrid<openvdb::tools::PointIndexGrid>(positions_wrapper, *transform);

				// Create a PointDataGrid containing these four points and using the point index grid. This requires the positions
				// wrapper.
				openvdb::points::PointDataGrid::Ptr pt_grid = openvdb::points::createPointDataGrid<openvdb::points::NullCodec, openvdb::points::PointDataGrid>(
					*pt_index, positions_wrapper, *transform);

				pt_grid->setName("points");

				// Attribute definition
				const openvdb::NamePair vdb_var = openvdb::points::TypedAttributeArray<float>::attributeType();
				const openvdb::NamePair vdb_var3 = openvdb::points::TypedAttributeArray<openvdb::Vec3f>::attributeType();

				for (size_t type = 0; type < grid_main.raw_particles.data.size(); type++) {
					const std::string attrib_name = grid_main.raw_particles.data[type].name;
					if (attrib_name == "position") {
						continue;
					}

					if (grid_main.raw_particles.data[type].num_comp == 1) {
						// Add the density attribute to the grid
						openvdb::points::appendAttribute(pt_grid->tree(), attrib_name, vdb_var);
						openvdb::points::populateAttribute(pt_grid->tree(), pt_index->tree(), attrib_name, openvdb::points::PointAttributeVector(grid_main.raw_particles.data[type].values));
					}
					else if (grid_main.raw_particles.data[type].num_comp == 3) {
						const size_t num_points = grid_main.raw_particles.data[type].values.size() / 3;
						std::vector<openvdb::Vec3f> values_vector(num_points);

#pragma omp parallel for
						for (size_t i = 0; i < num_points; i++) {
							values_vector[i] = openvdb::Vec3f(grid_main.raw_particles.data[type].values[i * 3 + 0], grid_main.raw_particles.data[type].values[i * 3 + 1], grid_main.raw_particles.data[type].values[i * 3 + 2]);
						}

						// Add the density attribute to the grid
						openvdb::points::appendAttribute(pt_grid->tree(), attrib_name, vdb_var3);
						openvdb::points::populateAttribute(pt_grid->tree(), pt_index->tree(), attrib_name, openvdb::points::PointAttributeVector(values_vector));
					}
				}

				openvdb::io::File file(full_filepath);
				file.setCompression(openvdb::io::COMPRESS_BLOSC | openvdb::io::COMPRESS_ACTIVE_MASK);
				file.write({ pt_grid });
				file.close();

				printf("finished: %s\n", full_filepath.c_str());
			}
		}
#endif
		LOG_MeasureStop("save_raw_particles_to_vdb");
	}

	/**
	 * @brief Save raw particle data as VTK PolyData (.vtp)
	 * @param convert_vdb_base Converter instance
	 * @param from_cl Command line parameters
	 * @param space_data Spatial data configuration
	 * @param grid_main Grid containing raw particle data
	 *
	 * @details Converts raw particle attributes to VTK point data arrays.
	 *          Supports scalar (1 component) and vector (3 component) attributes.
	 *          Only rank 0 performs the conversion and save.
	 */
	void save_raw_particles_to_vtp(common::vdb::ConvertVDBBase* convert_vdb_base, FromCL& from_cl, common::SpaceData& space_data, common::vdb::VDBParticles& grid_main, bool only_rank0)
	{
		LOG_MeasureStart("save_raw_particles_to_vtp");

#ifdef WITH_VTK
		if (/*from_cl.use_rawpart2vdb &&*/ grid_main.raw_particles.data.size() > 0) {
			if (!only_rank0 || from_cl.world_rank == 0) {
				std::string full_filepath = output_base_filepath(convert_vdb_base, from_cl, space_data);

				if (!only_rank0 || (space_data.anim_type != common::SpaceData::AnimType::eNone && space_data.anim_type != common::SpaceData::AnimType::eAllMerge)) {
					char temp[1024];
				snprintf(temp, sizeof(temp), "%d_%05d", space_data.anim_task_counter, from_cl.world_rank);
					full_filepath = full_filepath + "_" + std::string(temp);
				}

				full_filepath = full_filepath + std::string(".part.vtp");
				space_data.full_filepath = full_filepath;

				const common::vdb::RawParticles::ParticleData* position_data = nullptr;
				for (size_t type = 0; type < grid_main.raw_particles.data.size(); type++) {
					if (grid_main.raw_particles.data[type].name == "position") {
						position_data = &grid_main.raw_particles.data[type];
						break;
					}
				}

				if (!position_data || position_data->values.size() < 3 || position_data->num_comp != 3) {
					printf("Unable to export VTP: missing valid 'position' attribute\n");
					return;
				}

				const size_t num_points = position_data->values.size() / 3;

				auto points = vtkSmartPointer<vtkPoints>::New();
				points->SetDataTypeToFloat();
				points->SetNumberOfPoints(num_points);

#pragma omp parallel for
				for (size_t i = 0; i < num_points; i++) {
					points->SetPoint(
						static_cast<vtkIdType>(i),
						position_data->values[i * 3 + 0],
						position_data->values[i * 3 + 1],
						position_data->values[i * 3 + 2]);
				}

				auto vertices = vtkSmartPointer<vtkCellArray>::New();
				for (size_t i = 0; i < num_points; i++) {
					vertices->InsertNextCell(1);
					vertices->InsertCellPoint(static_cast<vtkIdType>(i));
				}

				auto poly_data = vtkSmartPointer<vtkPolyData>::New();
				poly_data->SetPoints(points);
				poly_data->SetVerts(vertices);

				for (size_t type = 0; type < grid_main.raw_particles.data.size(); type++) {
					const std::string attrib_name = grid_main.raw_particles.data[type].name;
					if (attrib_name == "position") {
						continue;
					}

					if (grid_main.raw_particles.data[type].num_comp == 1) {
						auto values = vtkSmartPointer<vtkFloatArray>::New();
						values->SetName(attrib_name.c_str());
						values->SetNumberOfComponents(1);
						values->SetNumberOfTuples(num_points);

						const size_t max_points = std::min(num_points, grid_main.raw_particles.data[type].values.size());
						for (size_t i = 0; i < max_points; i++) {
							values->SetValue(static_cast<vtkIdType>(i), grid_main.raw_particles.data[type].values[i]);
						}

						poly_data->GetPointData()->AddArray(values);
					}
					else if (grid_main.raw_particles.data[type].num_comp == 3) {
						auto vectors = vtkSmartPointer<vtkFloatArray>::New();
						vectors->SetName(attrib_name.c_str());
						vectors->SetNumberOfComponents(3);
						vectors->SetNumberOfTuples(num_points);

						const size_t point_count = std::min(num_points, grid_main.raw_particles.data[type].values.size() / 3);
						for (size_t i = 0; i < point_count; i++) {
							vectors->SetTuple3(
								static_cast<vtkIdType>(i),
								grid_main.raw_particles.data[type].values[i * 3 + 0],
								grid_main.raw_particles.data[type].values[i * 3 + 1],
								grid_main.raw_particles.data[type].values[i * 3 + 2]);
						}

						poly_data->GetPointData()->AddArray(vectors);
					}
				}

				auto writer = vtkSmartPointer<vtkXMLPolyDataWriter>::New();
				writer->SetFileName(full_filepath.c_str());
				writer->SetInputData(poly_data);
				writer->SetDataModeToBinary();

				if (!writer->Write()) {
					printf("Unable to write file: %s\n", full_filepath.c_str());
					return;
				}

				printf("finished: %s\n", full_filepath.c_str());

#ifdef SPACE_HAVE_VTK_PXML
				if (!only_rank0 || (from_cl.world_rank == 0 && (space_data.anim_type != common::SpaceData::AnimType::eNone && space_data.anim_type != common::SpaceData::AnimType::eAllMerge))) {
					std::string pfull_filepath = full_filepath;
					const std::string part_ext = ".part.vtp";
					if (pfull_filepath.size() >= part_ext.size() && pfull_filepath.compare(pfull_filepath.size() - part_ext.size(), part_ext.size(), part_ext) == 0) {
						pfull_filepath.replace(pfull_filepath.size() - part_ext.size(), part_ext.size(), ".part.pvtp");
					}
					else {
						pfull_filepath += ".pvtp";
					}

					auto pwriter = vtkSmartPointer<vtkXMLPPolyDataWriter>::New();
					pwriter->SetFileName(pfull_filepath.c_str());
					pwriter->SetNumberOfPieces(from_cl.world_size);
					pwriter->SetStartPiece(0);
					pwriter->SetEndPiece(from_cl.world_size - 1);
					pwriter->SetInputData(poly_data);

					if (!pwriter->Write()) {
						printf("Unable to write file: %s\n", pfull_filepath.c_str());
						return;
					}

					printf("finished: %s\n", pfull_filepath.c_str());
				}
#else
				if (!only_rank0 && from_cl.world_rank == 0) {
					printf("note: VTK without IOParallelXML, no .pvtp index written\n");
				}
#endif
			}
		}
#endif
		LOG_MeasureStop("save_raw_particles_to_vtp");
	}
}