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

#include "haccvtu_extract_iolib.h"

#include <cctype>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <locale>
#include <stdexcept>

#ifdef WITH_OPENMP
#include <omp.h>
#endif

#ifdef WITH_MPI
#include <mpi.h>
#endif

#include <vtkDataArray.h>
#include <vtkLZ4DataCompressor.h>
#include <vtkLZMADataCompressor.h>
#include <vtkPointData.h>
#include <vtkPointSet.h>
#include <vtkPoints.h>
#include <vtkSmartPointer.h>
#include <vtkType.h>
#include <vtkXMLDataElement.h>
#include <vtkXMLDataParser.h>
#if __has_include(<vtkXMLPUnstructuredGridReader.h>) && __has_include(<vtkXMLPPolyDataReader.h>)
#include <vtkXMLPPolyDataReader.h>
#include <vtkXMLPUnstructuredGridReader.h>
#define HACCVTU_HAVE_VTK_PXML 1
#endif
#include <vtkXMLPolyDataReader.h>
#include <vtkXMLReader.h>
#include <vtkXMLUnstructuredGridReader.h>
#include <vtkZLibDataCompressor.h>

#include "convert_common.h"

#include "reader_return_macros.h"

// Reader data contract (see docs/SpaceConverter_Code_Analysis_2026-08.md §7):
//   get_particle_mass(id) -> "mass" point array (HACC code units), 0 if missing
//   get_particle_rho(id)  -> "rho" point array, 0 if missing
//   get_particle_hsml(id) -> "hh" point array (SPH smoothing length), 0 if missing
//   particle id space     -> rank-local: ids index this rank's contiguous slice
//                            [g_start, g_start + g_count) of the file's points
//
// Everything is read with VTK (needs the IOXML and IOParallelXML modules), in parallel
// over the MPI ranks:
//   .vtu / .vtp with one <Piece> (HACC output): vtkXMLDataParser parses the XML header
//       and each rank reads only its contiguous slice of every point array with
//       vtkXMLDataParser::ReadAppendedData / ReadInlineData(startWord, numWords) - the
//       same calls vtkXMLDataReader uses, so raw/base64, appended/inline and
//       compressed (zlib, lz4, lzma) files all work. Cells are never read.
//   .pvtu / .pvtp: vtkXMLPUnstructuredGridReader / vtkXMLPPolyDataReader, rank r reads
//       its share of the pieces (UpdatePiece(r, size)). The array layout (and so the block
//       numbering) comes from the <PPointData> header, so it is the same on every rank,
//       also on ranks that get no piece. Needs VTK's IOParallelXML module.
//   .vtu / .vtp with several pieces: every rank reads the file with the serial VTK
//       reader and keeps its slice of the points.

namespace haccvtu {
	namespace io {

		struct VtuArray {
			std::string name;
			vtkSmartPointer<vtkDataArray> array;
			const void* ptr = nullptr;  // contiguous (AOS) storage, or nullptr -> GetComponent
			int vtk_type = VTK_VOID;
			int ncomp = 1;

			inline double value(size_t tuple, int comp) const {
				const size_t i = tuple * (size_t)ncomp + (size_t)comp;
				switch (ptr ? vtk_type : VTK_VOID) {
				case VTK_FLOAT: return ((const float*)ptr)[i];
				case VTK_DOUBLE: return ((const double*)ptr)[i];
				case VTK_CHAR: return ((const char*)ptr)[i];
				case VTK_SIGNED_CHAR: return ((const signed char*)ptr)[i];
				case VTK_UNSIGNED_CHAR: return ((const unsigned char*)ptr)[i];
				case VTK_SHORT: return ((const short*)ptr)[i];
				case VTK_UNSIGNED_SHORT: return ((const unsigned short*)ptr)[i];
				case VTK_INT: return ((const int*)ptr)[i];
				case VTK_UNSIGNED_INT: return ((const unsigned int*)ptr)[i];
				case VTK_LONG: return (double)((const long*)ptr)[i];
				case VTK_UNSIGNED_LONG: return (double)((const unsigned long*)ptr)[i];
				case VTK_LONG_LONG: return (double)((const long long*)ptr)[i];
				case VTK_UNSIGNED_LONG_LONG: return (double)((const unsigned long long*)ptr)[i];
				case VTK_ID_TYPE: return (double)((const vtkIdType*)ptr)[i];
				default: return array->GetComponent((vtkIdType)tuple, comp);
				}
			}

			// Bit-exact value of an integer array (masks); floating point values are
			// truncated, negative / NaN values give 0.
			inline uint64_t bits(size_t tuple) const {
				const size_t i = tuple * (size_t)ncomp;
				switch (ptr ? vtk_type : VTK_VOID) {
				case VTK_CHAR: return (uint64_t)(int64_t)((const char*)ptr)[i];
				case VTK_SIGNED_CHAR: return (uint64_t)(int64_t)((const signed char*)ptr)[i];
				case VTK_UNSIGNED_CHAR: return ((const unsigned char*)ptr)[i];
				case VTK_SHORT: return (uint64_t)(int64_t)((const short*)ptr)[i];
				case VTK_UNSIGNED_SHORT: return ((const unsigned short*)ptr)[i];
				case VTK_INT: return (uint64_t)(int64_t)((const int*)ptr)[i];
				case VTK_UNSIGNED_INT: return ((const unsigned int*)ptr)[i];
				case VTK_LONG: return (uint64_t)((const long*)ptr)[i];
				case VTK_UNSIGNED_LONG: return ((const unsigned long*)ptr)[i];
				case VTK_LONG_LONG: return (uint64_t)((const long long*)ptr)[i];
				case VTK_UNSIGNED_LONG_LONG: return ((const unsigned long long*)ptr)[i];
				case VTK_ID_TYPE: return (uint64_t)((const vtkIdType*)ptr)[i];
				default: {
					const double v = value(tuple, 0);
					return (v >= 1.0 && v < 18446744073709551616.0) ? (uint64_t)v : 0;
				}
				}
			}
		};

		// A block is one exported quantity: either one array (scalar or N components),
		// or three scalar arrays joined into a vector (vx, vy, vz -> Velocities).
		struct VtuBlock {
			std::string name;
			std::vector<int> arrays;
			int ncomp = 1;
		};

		static const int kMaxComp = 64;

		std::vector<VtuArray> g_arrays;   // point arrays; g_arrays[g_points_idx] holds the coordinates
		std::vector<VtuBlock> g_blocks;
		int g_points_idx = -1;
		int g_mass_idx = -1;
		int g_hh_idx = -1;
		int g_rho_idx = -1;
		int g_rho_block = -1;
		int g_mask_idx = -1;

		size_t g_total_particles = 0;
		size_t g_start_particles = 0;   // first global point of this rank
		size_t g_num_particles = 0;
		size_t g_start_particles_in_arrays = 0;  // index of this rank's first point in g_arrays

		double steps_time[2] = { 0.0, 0.0 };
		int g_rank = 0;

		// Case-insensitive file extension test
		static bool ends_with(const std::string& s, const std::string& suffix) {
			if (s.size() < suffix.size())
				return false;
			const size_t o = s.size() - suffix.size();
			for (size_t i = 0; i < suffix.size(); i++) {
				if (std::tolower((unsigned char)s[o + i]) != std::tolower((unsigned char)suffix[i]))
					return false;
			}
			return true;
		}

		// Plain numeric arrays only (no bit / string arrays), at most kMaxComp components.
		// Used by every read path, so a .vtu and the same data as .pvtu get the same blocks.
		static bool usable_array(int vtk_type, int ncomp) {
			return vtk_type != VTK_BIT && vtk_type != VTK_STRING && vtk_type != VTK_VOID && ncomp >= 1 && ncomp <= kMaxComp;
		}

		static VtuArray wrap(vtkDataArray* a, const std::string& name) {
			VtuArray v;
			v.name = name;
			v.array = a;
			v.vtk_type = a->GetDataType();
			v.ncomp = a->GetNumberOfComponents();
			v.ptr = (a->HasStandardMemoryLayout() && a->GetNumberOfTuples() > 0) ? a->GetVoidPointer(0) : nullptr;
			return v;
		}

		// ---------------------------------------------------------------- XML helpers

		static vtkXMLDataElement* find_nested(vtkXMLDataElement* e, const char* name) {
			if (e == nullptr)
				return nullptr;
			for (int i = 0; i < e->GetNumberOfNestedElements(); i++) {
				vtkXMLDataElement* n = e->GetNestedElement(i);
				if (n->GetName() && strcmp(n->GetName(), name) == 0)
					return n;
			}
			return nullptr;
		}

		static int count_nested(vtkXMLDataElement* e, const char* name) {
			int n = 0;
			for (int i = 0; e && i < e->GetNumberOfNestedElements(); i++) {
				if (e->GetNestedElement(i)->GetName() && strcmp(e->GetNestedElement(i)->GetName(), name) == 0)
					n++;
			}
			return n;
		}

		// Parses the XML structure of a VTK XML file. Character data (inline arrays) is not
		// kept: ReadInlineData seeks to it in the stream, so no rank holds the whole text.
		static vtkSmartPointer<vtkXMLDataParser> parse_header(std::ifstream& in, const std::string& file) {
			in.open(file, std::ios::in | std::ios::binary);
			if (!in)
				throw std::runtime_error("HACC_VTU: unable to open file " + file);
			in.imbue(std::locale::classic()); // as vtkXMLReader: ASCII numbers in the C locale

			auto parser = vtkSmartPointer<vtkXMLDataParser>::New();
			parser->SetStream(&in);
			parser->SetIgnoreCharacterData(1);
			if (!parser->Parse())
				throw std::runtime_error("HACC_VTU: VTK failed to parse the XML of " + file);

			vtkXMLDataElement* root = parser->GetRootElement();
			if (root == nullptr || root->GetName() == nullptr || strcmp(root->GetName(), "VTKFile") != 0)
				throw std::runtime_error("HACC_VTU: " + file + " is not a VTK XML file");
			return parser;
		}

		// ---------------------------------------------------------------- serial / piece readers

		struct ArraySpec {
			std::string name;
			int vtk_type = VTK_VOID;
			int ncomp = 1;
		};

		// Point array layout of a .pvtu / .pvtp from its <PPointData> / <PPoints> header.
		static std::vector<ArraySpec> read_pfile_layout(const std::string& file, ArraySpec& points) {
			std::ifstream in;
			vtkSmartPointer<vtkXMLDataParser> parser = parse_header(in, file);
			vtkXMLDataElement* root = parser->GetRootElement();
			const char* type = root->GetAttribute("type");
			if (type == nullptr || (strcmp(type, "PUnstructuredGrid") != 0 && strcmp(type, "PPolyData") != 0))
				throw std::runtime_error("HACC_VTU: VTKFile type of " + file + " must be PUnstructuredGrid or PPolyData");
			vtkXMLDataElement* primary = find_nested(root, type);

			auto spec_of = [](vtkXMLDataElement* da, ArraySpec& sp) {
				const char* n = da->GetAttribute("Name");
				sp.name = n ? n : "";
				if (!da->GetWordTypeAttribute("type", sp.vtk_type))
					sp.vtk_type = VTK_VOID;
				sp.ncomp = 1;
				da->GetScalarAttribute("NumberOfComponents", sp.ncomp);
			};

			std::vector<ArraySpec> layout;
			vtkXMLDataElement* ppd = find_nested(primary, "PPointData");
			for (int i = 0; ppd && i < ppd->GetNumberOfNestedElements(); i++) {
				vtkXMLDataElement* da = ppd->GetNestedElement(i);
				if (da->GetName() == nullptr || strcmp(da->GetName(), "PDataArray") != 0)
					continue;
				ArraySpec sp;
				spec_of(da, sp);
				layout.push_back(sp);
			}
			vtkXMLDataElement* pda = find_nested(find_nested(primary, "PPoints"), "PDataArray");
			if (pda == nullptr)
				throw std::runtime_error("HACC_VTU: " + file + " has no <PPoints>");
			spec_of(pda, points);
			if (points.ncomp != 3 || !usable_array(points.vtk_type, points.ncomp))
				throw std::runtime_error("HACC_VTU: points must be a 3-component numeric array");
			return layout;
		}

		static vtkSmartPointer<vtkDataArray> empty_array(const ArraySpec& sp) {
			vtkSmartPointer<vtkDataArray> a;
			a.TakeReference(vtkDataArray::CreateDataArray(sp.vtk_type));
			if (a == nullptr)
				throw std::runtime_error("HACC_VTU: cannot create an array of the type of '" + sp.name + "'");
			a->SetName(sp.name.c_str());
			a->SetNumberOfComponents(sp.ncomp);
			return a;
		}

		// Reads this rank's pieces of a .pvtu / .pvtp (parallel_pieces) or a whole serial
		// file with a VTK reader. Sets g_total_particles to the number of points read here.
		static void read_with_reader(const std::string& file, int world_rank, int world_size, bool parallel_pieces) {
			const bool pfile = ends_with(file, ".pvtp") || ends_with(file, ".pvtu");
			vtkSmartPointer<vtkXMLReader> reader;
			if (pfile) {
#ifdef HACCVTU_HAVE_VTK_PXML
				if (ends_with(file, ".pvtp"))
					reader = vtkSmartPointer<vtkXMLPPolyDataReader>::New();
				else
					reader = vtkSmartPointer<vtkXMLPUnstructuredGridReader>::New();
#else
				throw std::runtime_error("HACC_VTU: .pvtu/.pvtp need VTK built with the IOParallelXML module");
#endif
			}
			else if (ends_with(file, ".vtp"))
				reader = vtkSmartPointer<vtkXMLPolyDataReader>::New();
			else
				reader = vtkSmartPointer<vtkXMLUnstructuredGridReader>::New();

			reader->SetFileName(file.c_str());
			if (!reader->CanReadFile(file.c_str()))
				throw std::runtime_error("HACC_VTU: VTK cannot read " + file + " (expected a VTK XML .vtu/.vtp/.pvtu/.pvtp file)");
			if (pfile && parallel_pieces)
				reader->UpdatePiece(world_rank, world_size, 0);
			else
				reader->Update();
			if (reader->GetErrorCode() != 0)
				throw std::runtime_error("HACC_VTU: VTK failed to read " + file);
			vtkPointSet* ps = vtkPointSet::SafeDownCast(reader->GetOutputDataObject(0));
			// A rank without pieces gets an output without points and point arrays
			const bool empty = ps == nullptr || ps->GetPoints() == nullptr;

			g_arrays.clear();
			g_points_idx = -1;
			g_total_particles = empty ? 0 : (size_t)ps->GetNumberOfPoints();

			if (pfile) {
				// The same layout on every rank: the arrays of the header, in header order
				ArraySpec pts_spec;
				const std::vector<ArraySpec> layout = read_pfile_layout(file, pts_spec);
				for (const ArraySpec& sp : layout) {
					if (!usable_array(sp.vtk_type, sp.ncomp)) {
						if (g_rank == 0)
							printf("HACC_VTU: skipping point array '%s'\n", sp.name.c_str());
						continue;
					}
					vtkSmartPointer<vtkDataArray> a;
					if (empty) {
						a = empty_array(sp);
					}
					else {
						a = ps->GetPointData()->GetArray(sp.name.c_str());
						if (a == nullptr || a->GetNumberOfComponents() != sp.ncomp)
							throw std::runtime_error("HACC_VTU: point array '" + sp.name + "' of " + file + " does not match its <PPointData> header");
					}
					g_arrays.push_back(wrap(a, sp.name));
				}
				vtkSmartPointer<vtkDataArray> p;
				if (empty)
					p = empty_array(pts_spec);
				else
					p = ps->GetPoints()->GetData();
				g_points_idx = (int)g_arrays.size();
				g_arrays.push_back(wrap(p, "Points"));
				return;
			}

			if (empty)
				throw std::runtime_error("HACC_VTU: " + file + " has no points");
			vtkPointData* pd = ps->GetPointData();
			for (int i = 0; i < pd->GetNumberOfArrays(); i++) {
				vtkDataArray* a = pd->GetArray(i);
				if (a == nullptr || a->GetName() == nullptr)
					continue; // string / variant arrays
				if (!usable_array(a->GetDataType(), a->GetNumberOfComponents())) {
					if (g_rank == 0)
						printf("HACC_VTU: skipping point array '%s'\n", a->GetName());
					continue;
				}
				g_arrays.push_back(wrap(a, a->GetName()));
			}

			vtkDataArray* pts = ps->GetPoints()->GetData();
			if (pts->GetNumberOfComponents() != 3)
				throw std::runtime_error("HACC_VTU: points must have 3 components");
			g_points_idx = (int)g_arrays.size();
			g_arrays.push_back(wrap(pts, "Points"));

			// The smart pointers above keep the point arrays alive; the reader and
			// the data set (and with them the cells) are released on return.
		}

		// ---------------------------------------------------------------- sliced reading of one piece

		// Reads tuples [start, start + count) of the <DataArray> `da` into a new VTK array.
		static vtkSmartPointer<vtkDataArray> read_slice(vtkXMLDataParser* parser, vtkXMLDataElement* da,
			size_t start, size_t count, std::string& name)
		{
			const char* n = da->GetAttribute("Name");
			name = n ? n : "";

			int word_type = 0;
			if (!da->GetWordTypeAttribute("type", word_type))
				throw std::runtime_error("HACC_VTU: array '" + name + "' has no valid type");

			int ncomp = 1;
			da->GetScalarAttribute("NumberOfComponents", ncomp);
			if (!usable_array(word_type, ncomp))
				return nullptr;

			vtkSmartPointer<vtkDataArray> array;
			array.TakeReference(vtkDataArray::CreateDataArray(word_type));
			if (array == nullptr || !array->HasStandardMemoryLayout())
				return nullptr; // not a plain numeric array
			array->SetName(name.c_str());
			array->SetNumberOfComponents(ncomp);
			array->SetNumberOfTuples((vtkIdType)count);

			const vtkTypeUInt64 start_word = (vtkTypeUInt64)start * ncomp;
			const size_t num_words = count * (size_t)ncomp;
			void* data = array->GetVoidPointer(0);

			size_t got = 0;
			if (num_words == 0) {
				got = 0;
			}
			else if (da->GetAttribute("offset")) {
				vtkTypeInt64 offset = 0;
				da->GetScalarAttribute("offset", offset);
				got = parser->ReadAppendedData(offset, data, start_word, num_words, word_type);
			}
			else {
				const char* format = da->GetAttribute("format");
				const int is_ascii = (format && strcmp(format, "binary") == 0) ? 0 : 1;
				got = parser->ReadInlineData(da, is_ascii, data, start_word, num_words, word_type);
			}
			if (got != num_words)
				throw std::runtime_error("HACC_VTU: failed to read array '" + name + "' (" +
					std::to_string(got) + " of " + std::to_string(num_words) + " values)");
			return array;
		}

		// Returns false when the file cannot be read in slices (e.g. several pieces).
		static bool read_sliced(const std::string& file, int world_rank, int world_size) {
			std::ifstream in;
			vtkSmartPointer<vtkXMLDataParser> parser = parse_header(in, file);
			vtkXMLDataElement* root = parser->GetRootElement();

			// Same compressor setup as vtkXMLReader::SetupCompressor
			if (const char* compressor = root->GetAttribute("compressor")) {
				vtkSmartPointer<vtkDataCompressor> c;
				if (strcmp(compressor, "vtkZLibDataCompressor") == 0)
					c = vtkSmartPointer<vtkZLibDataCompressor>::New();
				else if (strcmp(compressor, "vtkLZ4DataCompressor") == 0)
					c = vtkSmartPointer<vtkLZ4DataCompressor>::New();
				else if (strcmp(compressor, "vtkLZMADataCompressor") == 0)
					c = vtkSmartPointer<vtkLZMADataCompressor>::New();
				else
					throw std::runtime_error(std::string("HACC_VTU: unsupported compressor ") + compressor);
				parser->SetCompressor(c);
			}

			const char* type = root->GetAttribute("type");
			if (type == nullptr || (strcmp(type, "UnstructuredGrid") != 0 && strcmp(type, "PolyData") != 0))
				throw std::runtime_error("HACC_VTU: VTKFile type must be UnstructuredGrid or PolyData");

			vtkXMLDataElement* primary = find_nested(root, type);
			if (count_nested(primary, "Piece") != 1)
				return false;
			vtkXMLDataElement* piece = find_nested(primary, "Piece");

			vtkTypeInt64 npoints = 0;
			if (!piece->GetScalarAttribute("NumberOfPoints", npoints) || npoints < 0)
				throw std::runtime_error("HACC_VTU: <Piece> has no NumberOfPoints");
			g_total_particles = (size_t)npoints;

			// This rank's contiguous slice
			const size_t per_rank = g_total_particles / (size_t)world_size;
			g_start_particles = (size_t)world_rank * per_rank;
			g_num_particles = (world_rank == world_size - 1) ? g_total_particles - g_start_particles : per_rank;

			g_arrays.clear();
			vtkXMLDataElement* point_data = find_nested(piece, "PointData");
			for (int i = 0; point_data && i < point_data->GetNumberOfNestedElements(); i++) {
				vtkXMLDataElement* da = point_data->GetNestedElement(i);
				if (da->GetName() == nullptr || strcmp(da->GetName(), "DataArray") != 0)
					continue;
				std::string name;
				vtkSmartPointer<vtkDataArray> a = read_slice(parser, da, g_start_particles, g_num_particles, name);
				if (a == nullptr) {
					if (world_rank == 0)
						printf("HACC_VTU: skipping point array '%s'\n", name.c_str());
					continue;
				}
				g_arrays.push_back(wrap(a, name));
			}

			vtkXMLDataElement* points = find_nested(piece, "Points");
			vtkXMLDataElement* pda = find_nested(points, "DataArray");
			if (pda == nullptr)
				throw std::runtime_error("HACC_VTU: " + file + " has no <Points>");
			std::string pname;
			vtkSmartPointer<vtkDataArray> p = read_slice(parser, pda, g_start_particles, g_num_particles, pname);
			if (p == nullptr || p->GetNumberOfComponents() != 3)
				throw std::runtime_error("HACC_VTU: points must be a 3-component numeric array");
			g_points_idx = (int)g_arrays.size();
			g_arrays.push_back(wrap(p, "Points"));

			// Data are already rank-local
			g_start_particles_in_arrays = 0;
			return true;
		}

		static int find_array(const std::string& name) {
			for (int i = 0; i < (int)g_arrays.size(); i++) {
				if (i != g_points_idx && g_arrays[i].name == name)
					return i;
			}
			return -1;
		}

		static int find_scalar(const std::string& name) {
			int i = find_array(name);
			return (i >= 0 && g_arrays[i].ncomp == 1) ? i : -1;
		}

		static void build_blocks() {
			g_blocks.clear();

			VtuBlock pos;
			pos.name = "Positions";
			pos.arrays = { g_points_idx };
			pos.ncomp = 3;
			g_blocks.push_back(pos);

			const int vx = find_scalar("vx"), vy = find_scalar("vy"), vz = find_scalar("vz");
			const bool has_vel = vx >= 0 && vy >= 0 && vz >= 0;
			if (has_vel) {
				VtuBlock vel;
				vel.name = "Velocities";
				vel.arrays = { vx, vy, vz };
				vel.ncomp = 3;
				g_blocks.push_back(vel);
			}

			g_mass_idx = find_scalar("mass");
			g_hh_idx = find_scalar("hh");
			g_rho_idx = find_scalar("rho");
			g_mask_idx = find_scalar("mask");

			g_rho_block = -1;
			for (int i = 0; i < (int)g_arrays.size(); i++) {
				if (i == g_points_idx)
					continue;
				if (has_vel && (i == vx || i == vy || i == vz))
					continue;
				VtuBlock b;
				b.name = g_arrays[i].name;
				b.arrays = { i };
				b.ncomp = g_arrays[i].ncomp;
				if (i == g_rho_idx)
					g_rho_block = (int)g_blocks.size();
				g_blocks.push_back(b);
			}
		}

		void init_lib(const std::string& file, int world_rank, int world_size) {
#ifdef WITH_OPENMP
			steps_time[0] = omp_get_wtime();
#endif
			g_rank = world_rank;
			const char* mode = "";

			if (ends_with(file, ".pvtu") || ends_with(file, ".pvtp")) {
				// Each rank reads its share of the pieces
				read_with_reader(file, world_rank, world_size, true);
				g_num_particles = g_total_particles;
				g_start_particles_in_arrays = 0;
				size_t local = g_num_particles, offset = 0, total = local;
#ifdef WITH_MPI
				unsigned long long l = local, o = 0, t = 0;
				MPI_Exscan(&l, &o, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
				MPI_Allreduce(&l, &t, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
				offset = world_rank == 0 ? 0 : (size_t)o;
				total = (size_t)t;
#endif
				g_start_particles = offset;
				g_total_particles = total;
				mode = "pieces per rank (vtkXMLP*Reader)";
			}
			else if (read_sliced(file, world_rank, world_size)) {
				mode = "slice per rank (vtkXMLDataParser)";
			}
			else {
				// Several pieces in one serial file: read all, serve this rank's slice
				read_with_reader(file, world_rank, world_size, false);
				const size_t per_rank = g_total_particles / (size_t)world_size;
				g_start_particles = (size_t)world_rank * per_rank;
				g_num_particles = (world_rank == world_size - 1) ? g_total_particles - g_start_particles : per_rank;
				g_start_particles_in_arrays = g_start_particles;
				mode = "whole file per rank (vtkXML*Reader)";
			}

			build_blocks();
#ifdef WITH_OPENMP
			steps_time[1] = omp_get_wtime();
#endif
			if (world_rank == 0) {
				printf("HACC_VTU: %s\n", file.c_str());
				printf("HACC_VTU: %zu particles, %zu point arrays, %d rank(s), %s, rank 0 holds %zu particles\n",
					g_total_particles, g_arrays.empty() ? (size_t)0 : g_arrays.size() - 1, world_size, mode, g_num_particles);
				for (int b = 0; b < (int)g_blocks.size(); b++) {
					printf("HACC_VTU:   block %d: %s (%d component%s)\n", b, g_blocks[b].name.c_str(),
						g_blocks[b].ncomp, g_blocks[b].ncomp > 1 ? "s" : "");
				}
				if (g_mass_idx < 0) printf("HACC_VTU: warning: no 'mass' array, mass = 0\n");
				if (g_hh_idx < 0) printf("HACC_VTU: warning: no 'hh' array, smoothing length = 0\n");
				if (g_mask_idx < 0) printf("HACC_VTU: no 'mask' array, all particles are DarkMatter\n");
			}
		}

		void finish_lib() {
			g_arrays.clear();
			g_arrays.shrink_to_fit();
			g_blocks.clear();
			g_points_idx = g_mass_idx = g_hh_idx = g_rho_idx = g_rho_block = g_mask_idx = -1;
			g_total_particles = g_start_particles = g_num_particles = g_start_particles_in_arrays = 0;
		}

		void print_CPU_steps() {
			if (g_rank == 0)
				printf("HACC_VTU: read time %.2f s\n", steps_time[1] - steps_time[0]);
		}

		// Fills out[0..ncomp) for block `blocknr`; returns ncomp (0 for an unknown block).
		static inline int block_values(int blocknr, uint64_t id, float* out) {
			if (blocknr < 0 || blocknr >= (int)g_blocks.size())
				return 0;
			const size_t t = g_start_particles_in_arrays + (size_t)id;
			const VtuBlock& b = g_blocks[blocknr];
			if (b.arrays.size() == 1) {
				const VtuArray& a = g_arrays[b.arrays[0]];
				for (int c = 0; c < a.ncomp; c++)
					out[c] = (float)a.value(t, c);
			}
			else {
				for (int c = 0; c < (int)b.arrays.size(); c++)
					out[c] = (float)g_arrays[b.arrays[c]].value(t, 0);
			}
			return b.ncomp;
		}

		float get_particle_norm_value(int blocknr, uint64_t id) {
			float v[kMaxComp];
			const int n = block_values(blocknr, id, v);
			if (n == 0) {
				RETURN_NORM_EMPTY;
			}
			if (n == 1) {
				RETURN_NORM_VALUE(v[0]);
			}
			RETURN_NORM_FVECTORN(v, n);
		}

		int get_particle_value(int blocknr, uint64_t id, float* out_value) {
			return block_values(blocknr, id, out_value);
		}

		int get_particle_value_comp(int blocknr, uint64_t id) {
			if (blocknr < 0 || blocknr >= (int)g_blocks.size()) {
				RETURN_COMP_EMPTY;
			}
			return g_blocks[blocknr].ncomp;
		}

		static uint64_t g_baryon_bit = 1ull << 2;
		static uint64_t g_star_bit = 1ull << 5;
		static uint64_t g_wind_bit = 1ull << 6;
		static uint64_t g_sfgas_bit = 1ull << 7;
		static uint64_t g_agn_bit = 1ull << 8;

		void set_mask_bits(int baryon, int star, int wind, int sfgas, int agn) {
			const int bits[5] = { baryon, star, wind, sfgas, agn };
			for (int b : bits) {
				if (b < 0 || b > 63)
					throw std::runtime_error("HACC_VTU: --haccvtu-mask-bits values must be bit indices 0..63");
			}
			g_baryon_bit = 1ull << baryon;
			g_star_bit = 1ull << star;
			g_wind_bit = 1ull << wind;
			g_sfgas_bit = 1ull << sfgas;
			g_agn_bit = 1ull << agn;
		}

		int get_particle_type(uint64_t id) {
			if (g_mask_idx < 0)
				return HACCVtuParticleType::DarkMatter;

			const uint64_t mask = g_arrays[g_mask_idx].bits(g_start_particles_in_arrays + (size_t)id);

			if (mask & g_star_bit) return HACCVtuParticleType::BaryonStar;
			if (mask & g_wind_bit) return HACCVtuParticleType::BaryonWind;
			if (mask & g_sfgas_bit) return HACCVtuParticleType::BaryonGas;
			if (mask & g_agn_bit) return HACCVtuParticleType::DarkMatterAGN;
			if (mask & g_baryon_bit) return HACCVtuParticleType::Baryon;
			return HACCVtuParticleType::DarkMatter;
		}

		void get_particle_position(uint64_t id, double* pos) {
			const VtuArray& a = g_arrays[g_points_idx];
			const size_t t = g_start_particles_in_arrays + (size_t)id;
			pos[0] = a.value(t, 0);
			pos[1] = a.value(t, 1);
			pos[2] = a.value(t, 2);
		}

		size_t get_local_num_particles() {
			return g_num_particles;
		}

		size_t get_global_num_particles() {
			return g_total_particles;
		}

		void get_types_and_blocks(std::vector<int>& types_and_blocks) {
			// Every block is present for every type (one record layout for all particles)
			types_and_blocks.assign((size_t)HACCVtuParticleType::PTMax * g_blocks.size(), 1);
		}

		int get_num_blocks() {
			return (int)g_blocks.size();
		}

		std::string get_dataset_name(int blocknr) {
			if (blocknr < 0 || blocknr >= (int)g_blocks.size())
				return "Unknown";
			return g_blocks[blocknr].name;
		}

		double get_particle_hsml(uint64_t id) {
			return g_hh_idx < 0 ? 0.0 : g_arrays[g_hh_idx].value(g_start_particles_in_arrays + (size_t)id, 0);
		}

		double get_particle_mass(uint64_t id) {
			return g_mass_idx < 0 ? 0.0 : g_arrays[g_mass_idx].value(g_start_particles_in_arrays + (size_t)id, 0);
		}

		double get_particle_rho(uint64_t id) {
			return g_rho_idx < 0 ? 0.0 : g_arrays[g_rho_idx].value(g_start_particles_in_arrays + (size_t)id, 0);
		}

		int get_particle_rho_blocknr() {
			return g_rho_block;
		}
	}
}
