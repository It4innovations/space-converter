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

#pragma once

#include <cstdint>
#include <string>
#include <vector>

// Namespace haccvtu reads HACC particle snapshots written as VTK XML
// UnstructuredGrid (.vtu) or PolyData (.vtp) files, one point per particle,
// and the parallel .pvtu/.pvtp variants,
// with VTK (IOXML, IOParallelXML). Each MPI rank reads only its own particles.
// Requires WITH_VTK.
namespace haccvtu {

	// Particle types derived from the HACC "mask" field (bits set with io::set_mask_bits).
	// Without a mask array every particle is DarkMatter.
	enum HACCVtuParticleType {
		DarkMatter = 0,
		Baryon,
		BaryonStar,
		BaryonWind,
		BaryonGas,
		DarkMatterAGN,

		PTMax
	};

	namespace io {

		void print_CPU_steps();

		// Bit indices (0-based) of the "mask" flags. Defaults 2 5 6 7 8 fit the HACC
		// hydro .vtu output: only bit 2 separates baryons (real rho/uu/hh/zmet) from
		// dark matter (constant placeholder hh/uu/rho), bit 1 does not. Star 5, wind 6,
		// star-forming gas 7 and AGN 8 are the HACC_BIN flags (values 32, 64, 128, 256).
		void set_mask_bits(int baryon, int star, int wind, int sfgas, int agn);

		float get_particle_norm_value(int blocknr, uint64_t id);
		int get_particle_value(int blocknr, uint64_t id, float* out_value);
		int get_particle_value_comp(int blocknr, uint64_t id);

		int get_particle_type(uint64_t id);
		void get_particle_position(uint64_t id, double* pos);

		size_t get_local_num_particles();
		size_t get_global_num_particles();

		// Read this rank's particles of `file` with VTK: a contiguous slice of a single-piece
		// .vtu/.vtp, or this rank's pieces of a .pvtu/.pvtp.
		// Throws std::runtime_error when VTK cannot read the file.
		void init_lib(const std::string& file, int world_rank, int world_size);
		void finish_lib();

		// Block layout: 0 = Positions (the points), 1 = Velocities when the
		// file has vx, vy and vz point arrays, then every other point array in file order.
		void get_types_and_blocks(std::vector<int>& types_and_blocks);
		int get_num_blocks();
		std::string get_dataset_name(int blocknr);

		double get_particle_hsml(uint64_t id);   // "hh" array, 0 if missing
		double get_particle_mass(uint64_t id);   // "mass" array, 0 if missing
		double get_particle_rho(uint64_t id);    // "rho" array, 0 if missing
		int get_particle_rho_blocknr();          // -1 if there is no "rho" array

	} // namespace io

} // namespace haccvtu
