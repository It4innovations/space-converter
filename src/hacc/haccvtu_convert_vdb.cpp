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

#include "haccvtu_convert_vdb.h"
#include "haccvtu_extract_iolib.h"

#include <iostream>
#include <stdexcept>

namespace haccvtu {

	void ConvertVDBHACCVtu::print_CPU_steps() {
		haccvtu::io::print_CPU_steps();
	}

	float ConvertVDBHACCVtu::get_particle_norm_value_internal(int blocknr, uint64_t id) {
		return haccvtu::io::get_particle_norm_value(blocknr, id);
	}
	int ConvertVDBHACCVtu::get_particle_value_internal(int blocknr, uint64_t id, float* value) {
		return haccvtu::io::get_particle_value(blocknr, id, value);
	}
	int ConvertVDBHACCVtu::get_particle_value_comp_internal(int blocknr, uint64_t id) {
		return haccvtu::io::get_particle_value_comp(blocknr, id);
	}
	int ConvertVDBHACCVtu::get_particle_type(uint64_t id) {
		return haccvtu::io::get_particle_type(id);
	}
	void ConvertVDBHACCVtu::get_particle_position(uint64_t id, double* pos) const {
		haccvtu::io::get_particle_position(id, pos);
	}
	size_t ConvertVDBHACCVtu::get_local_num_particles() const {
		return haccvtu::io::get_local_num_particles();
	}
	size_t ConvertVDBHACCVtu::get_global_num_particles() const {
		return haccvtu::io::get_global_num_particles();
	}

	double ConvertVDBHACCVtu::get_particle_hsml(uint64_t id) {
		return haccvtu::io::get_particle_hsml(id);
	}

	double ConvertVDBHACCVtu::get_particle_mass(uint64_t id) {
		return haccvtu::io::get_particle_mass(id);
	}

	double ConvertVDBHACCVtu::get_particle_rho_internal(uint64_t id) {
		return haccvtu::io::get_particle_rho(id);
	}

	int ConvertVDBHACCVtu::get_particle_rho_blocknr() {
		return haccvtu::io::get_particle_rho_blocknr();
	}

	void ConvertVDBHACCVtu::init_lib(int argc, char** argv, int world_rank, int world_size) {
		std::string haccvtu_file;
		bool use_anim = false;
		int anim_start = -1;
		int anim_end = -1;
		int anim_step = -1;

		for (int i = 1; i < argc; i++) {
			const std::string arg = argv[i];
			if (arg == "--haccvtu-file" && i + 1 < argc) {
				haccvtu_file = argv[++i];
			}
			else if (arg == "--haccvtu-mask-bits" && i + 5 < argc) {
				const int b = std::stoi(argv[++i]);
				const int st = std::stoi(argv[++i]);
				const int w = std::stoi(argv[++i]);
				const int sf = std::stoi(argv[++i]);
				const int agn = std::stoi(argv[++i]);
				haccvtu::io::set_mask_bits(b, st, w, sf, agn);
			}
			else if (arg == "--anim" && i + 3 < argc) {
				use_anim = true;
				anim_start = std::stoi(argv[++i]);
				anim_end = std::stoi(argv[++i]);
				anim_step = std::stoi(argv[++i]);
			}
		}

		if (haccvtu_file.empty())
			throw std::runtime_error("HACC_VTU: --haccvtu-file FILE is required");

		// Anim: one frame per rank, each rank reads its whole frame
		if (use_anim) {
			// Clamp to anim_end so trailing ranks do not address frames past the animation range
			int anim_frame = anim_start + anim_step * world_rank;
			if (anim_frame > anim_end)
				anim_frame = anim_end;
			haccvtu_file = format_filename(haccvtu_file, anim_frame);
			std::cout << "Reading timestep file: " << haccvtu_file << std::endl;

			world_rank = 0;
			world_size = 1;
		}

		haccvtu::io::init_lib(haccvtu_file, world_rank, world_size);

		print_CPU_steps();
	}

	void ConvertVDBHACCVtu::finish_lib()
	{
		haccvtu::io::finish_lib();
	}

	void ConvertVDBHACCVtu::get_types_and_blocks_internal(std::vector<int>& types_and_blocks) {
		haccvtu::io::get_types_and_blocks(types_and_blocks);
	}

	void ConvertVDBHACCVtu::print_types_and_blocks_local() {
		std::vector<int> types_and_blocks;
		haccvtu::io::get_types_and_blocks(types_and_blocks);

		printf("\n");
		for (int type = 0; type < haccvtu::HACCVtuParticleType::PTMax; type++) {
			printf("Type: %s (%d)\n", get_type_name(type).c_str(), type);
			for (int blocknr = 0; blocknr < (int)types_and_blocks.size() / haccvtu::HACCVtuParticleType::PTMax; blocknr++) {
				if (types_and_blocks[haccvtu::HACCVtuParticleType::PTMax * blocknr + type] > 0) {
					printf("\t%s (%d)\n", get_dataset_name(blocknr).c_str(), blocknr);
				}
			}
		}
	}

	void ConvertVDBHACCVtu::print_types_and_blocks(std::vector<int>& types_and_blocks) {
		printf("\nAll snapshots contain:\n");

		for (int type = 0; type < haccvtu::HACCVtuParticleType::PTMax; type++) {
			printf("Type: %s (%d)\n", get_type_name(type).c_str(), type);
			for (int blocknr = 0; blocknr < (int)types_and_blocks.size() / haccvtu::HACCVtuParticleType::PTMax; blocknr++) {
				if (types_and_blocks[haccvtu::HACCVtuParticleType::PTMax * blocknr + type] > 0) {
					printf("\t%s (%d)\n", get_dataset_name(blocknr).c_str(), blocknr);
				}
			}
		}
	}

	std::string ConvertVDBHACCVtu::get_type_name(int type) {
		switch ((haccvtu::HACCVtuParticleType)type) {
		case haccvtu::HACCVtuParticleType::DarkMatter: return "DarkMatter";
		case haccvtu::HACCVtuParticleType::Baryon: return "Baryon";
		case haccvtu::HACCVtuParticleType::BaryonStar: return "BaryonStar";
		case haccvtu::HACCVtuParticleType::BaryonWind: return "BaryonWind";
		case haccvtu::HACCVtuParticleType::BaryonGas: return "BaryonGas";
		case haccvtu::HACCVtuParticleType::DarkMatterAGN: return "DarkMatterAGN";
		default: break;
		}
		return "Unknown";
	}

	std::string ConvertVDBHACCVtu::get_dataset_name(int blocknr) {
		return haccvtu::io::get_dataset_name(blocknr);
	}

	std::string ConvertVDBHACCVtu::get_particle_data_type_names(std::vector<int>& types_and_blocks) {
		std::string particle_data_types = "";

		for (int t = 0; t < haccvtu::HACCVtuParticleType::PTMax; t++) {
			for (int bnr = 0; bnr < (int)types_and_blocks.size() / haccvtu::HACCVtuParticleType::PTMax; bnr++) {
				if (types_and_blocks[haccvtu::HACCVtuParticleType::PTMax * bnr + t] == 0)
					continue;

				particle_data_types = particle_data_types + get_type_name(t) + ";" + std::to_string(t) + ";" + get_dataset_name(bnr) + ";" + std::to_string(bnr) + "\n";
			}
		}

		return particle_data_types;
	}

	int ConvertVDBHACCVtu::get_num_types() {
		return haccvtu::HACCVtuParticleType::PTMax;
	}

	int ConvertVDBHACCVtu::get_num_blocks() {
		return haccvtu::io::get_num_blocks();
	}
}
