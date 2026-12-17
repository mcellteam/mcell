/******************************************************************************
 *
 * Copyright (C) 2026 by
 * The Salk Institute for Biological Studies
 *
 * Use of this source code is governed by an MIT-style
 * license that can be found in the LICENSE file or at
 * https://opensource.org/licenses/MIT.
 *
******************************************************************************/

#ifndef SRC4_CHECKPOINT_STATE_HPP_
#define SRC4_CHECKPOINT_STATE_HPP_

// simulation_state.bin, the binary file of a checkpoint that holds the state
// of the simulation, which the checkpoint's Python files (the definitions) don't:
// iteration and time, both random generators, the species that existed and
// their IDs, every molecule of the partition and the order in which they are
// simulated, the pairs of surface molecules that bind walls together, the
// volumes counted for volume molecules, the positions in
// variable-rate tables, the reaction-count totals and the sizes of the count
// files, the numbers of registered callbacks, the checkpoint requests not saved
// yet, and the XXH64 checksums of the checkpoint's Python files and of this
// file's own contents.
//
// Values are written as they are in memory, so they are exact: times and
// positions in MCell's internal units, doubles bit for bit, in the byte order of
// the platform that saved them; the header records that order, and a file from
// a platform with the other order is refused.
//
// Layout:
//   header: magic "MCELLCKP", format version, byte-order mark, MCell version
//   the run: iteration, time, time step, length unit, seed
//   both random generators
//   the next molecule ID, the order in which molecules are simulated and the
//   pairs of surface molecules
//   the tables: species and the next species ID, geometry objects, counted
//   volumes, variable rates, counts with the sizes of their files
//   the moved-vertices flag and the numbers of registered callbacks
//   the checkpoint requests not saved yet
//   the checksums of the checkpoint's Python files
//   the number of molecules, then one fixed-size record per molecule
//   trailer: the XXH64 hash of all bytes before it
// Strings are a 32-bit length followed by their bytes.
//
// The writer is used by PythonExporter::save_checkpoint, the reader by
// Model::load_checkpoint and MCell4Converter, which map the tables to the
// model's species, geometry objects, rules and counts.

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

#include "xxh64.hpp"

namespace MCell {

/// the format version this MCell writes and reads; version 2 added the sizes of
/// the count files, version 3 the number of checkpoint functions and the
/// checkpoint requests not saved yet
constexpr std::uint32_t CHECKPOINT_STATE_FORMAT_VERSION = 3;

/// an index into a table of the file that refers to nothing
constexpr std::uint32_t CHECKPOINT_INDEX_NONE = UINT32_MAX;

/// the state of one random generator, as in isaac64_state (src/isaac64.h)
struct CheckpointRngState {
  /// how many 32-bit values of randrsl are not used yet
  std::uint32_t randcnt = 0;
  /// the generator's accumulator
  std::uint64_t aa = 0;
  /// the generator's last result
  std::uint64_t bb = 0;
  /// the generator's counter
  std::uint64_t cc = 0;
  /// the results of the last generation, used from the end
  std::array<std::uint64_t, 256> randrsl{};
  /// the generator's internal memory
  std::array<std::uint64_t, 256> mm{};
  /// how many times results were generated
  std::uint64_t rngblocks = 0;
};

/// a species that existed at the save; the table lists all of them in the order
/// of the species container, which is the order of their IDs; a resume gives
/// them the same IDs, because IDs order some outputs, e.g. visualization files
struct CheckpointSpecies {
  // flags
  static constexpr std::uint32_t DEFINED_IN_MODEL = 1 << 0; ///< the model has a Species object for it
  static constexpr std::uint32_t REMOVABLE = 1 << 1;        ///< created during the run, species cleanup may remove it
  static constexpr std::uint32_t WAS_INSTANTIATED = 1 << 2; ///< BNG::Species::was_instantiated()

  std::uint32_t id = 0; ///< its ID in the run that saved
  std::string name;     ///< BNGL name
  /// those of DEFINED_IN_MODEL, REMOVABLE and WAS_INSTANTIATED that apply
  std::uint32_t flags = 0;
};

/// a geometry object of the partition
struct CheckpointGeometryObject {
  /// its name, by which a resume finds the model's object
  std::string name;
  /// the number of its walls, which a resume checks
  std::uint32_t num_walls = 0;
};

/// the state of a reaction rule with a table of variable rates
struct CheckpointVariableRate {
  /// the reaction rule's ID, by which a resume finds the rule
  std::uint32_t rxn_rule_id = 0;
  std::uint32_t num_entries = 0;    ///< the size of the table, to check that it is the same rule
  std::uint32_t next_index = 0;     ///< the position of the next change, num_entries when all were applied
  double rate_constant = 0;         ///< the rate in force
};

/// one count of the model, in the order of Model.counts
struct CheckpointCount {
  /// the count's name (Count.name)
  std::string name;
  /// the count's file (Count.file_name)
  std::string file_name;
  /// true for a count of a single reaction term, whose total carries over
  bool has_reaction_total = false;
  /// the number of reactions counted from the start of the simulation,
  /// without the count's multiplier
  std::uint64_t reaction_total = 0;
  /// the size of the count's file after the save wrote its rows into it, 0 when
  /// the file didn't exist; a resume cuts the file back to it
  std::uint64_t file_size = 0;
};

/// a checkpoint request that the run had not saved yet when it saved this
/// checkpoint (Model.schedule_checkpoint for a later iteration, or a request
/// not taken up yet); a resumed run makes it again at Model.initialize()
struct CheckpointPendingRequest {
  /// the start of the iteration at which it is saved, as the scheduler holds it
  std::uint64_t iteration = 0;
  /// the iteration Model.schedule_checkpoint was called for, 0 when the request
  /// named none (CheckpointSaveEventContext::requested_iteration)
  std::uint64_t requested_iteration = 0;
  std::int32_t trigger = 0; ///< API::CheckpointTrigger, which also tells the method that made it
  /// whether the simulation continues after the save
  bool continue_simulation = true;
  /// false for the default folder `checkpoints/seed_<seed>/it_<iteration>`, which a
  /// resumed run names for its own seed
  bool has_custom_dir = false;
  /// the folder that the request named, when has_custom_dir is true
  std::string custom_dir;
};

/// the size and XXH64 checksum of one of the checkpoint's Python files
struct CheckpointFileChecksum {
  std::string name; ///< file name in the checkpoint directory
  /// its size in bytes
  std::uint64_t size = 0;
  /// the XXH64 checksum of its contents
  std::uint64_t xxh64 = 0;
};

/// everything but the molecules
struct CheckpointState {
  /// the version of the MCell that saved it
  std::string mcell_version;

  /// the iteration of the save, at which a resumed run starts
  std::uint64_t iteration = 0;
  double time = 0;         ///< in seconds, iteration * time_unit as the simulation computed it
  /// the time step in seconds, which a resume checks
  double time_unit = 0;
  /// 1/sqrt(surface_grid_density) in um, which a resume checks
  double length_unit = 0;
  /// the seed of the run that saved it
  std::int64_t seed = 0;

  /// the simulation's random generator (World::rng)
  CheckpointRngState rng;
  CheckpointRngState aux_rng;  ///< of the partition

  /// the ID the next new molecule gets
  std::uint32_t next_molecule_id = 0;
  /// may contain IDs of defunct molecules, which are removed only at a defragmentation
  std::vector<std::uint32_t> schedulable_molecule_ids;
  /// the partition's pairs of surface molecules (Model.pair_molecules) as its map
  /// holds them: each pair twice, as (id1, id2) and (id2, id1), in the order of the
  /// first ID; a pair stays when its molecules become defunct
  std::vector<std::array<std::uint32_t, 2>> paired_molecules;

  /// every species that existed at the save, in the order of their IDs
  std::vector<CheckpointSpecies> species;
  std::uint32_t next_species_id = 0;  ///< the ID the next new species gets
  /// the partition's geometry objects
  std::vector<CheckpointGeometryObject> geometry_objects;
  /// the partition's counted volumes, in the order of their indices: each is the
  /// set of geometry objects that contain it, as sorted indices into geometry_objects;
  /// a volume molecule's counted volume is kept as it was tracked during the run,
  /// instead of being computed again from its position
  std::vector<std::vector<std::uint32_t>> counted_volumes;
  /// one for each reaction rule with a table of variable rates
  std::vector<CheckpointVariableRate> variable_rates;
  /// the model's counts
  std::vector<CheckpointCount> counts;

  /// whether vertices of the geometry were moved during the run; such a checkpoint
  /// cannot be resumed
  bool vertices_moved = false;
  // the functions registered with Model.register_reaction_callback,
  // Model.register_mol_wall_hit_callback and Model.register_checkpoint_callback,
  // which a resumed run must register again
  /// the number of functions registered with Model.register_reaction_callback
  std::uint32_t num_rxn_callbacks = 0;
  /// the number of functions registered with Model.register_mol_wall_hit_callback
  std::uint32_t num_mol_wall_hit_callbacks = 0;
  /// the number of functions registered with Model.register_checkpoint_callback
  std::uint32_t num_checkpoint_callbacks = 0;

  /// in the order the scheduler holds them
  std::vector<CheckpointPendingRequest> pending_requests;

  /// the sizes and XXH64 checksums of the checkpoint's Python files, which a resume checks
  std::vector<CheckpointFileChecksum> file_checksums;

  /// all molecules of the partition, defunct ones too, in the order of the partition
  std::uint64_t num_molecules = 0;
};

/// one molecule, as in Molecule (src4/molecule.h), with times in iterations and
/// positions in internal length units
struct CheckpointMolecule {
  // checkpoint_flags
  static constexpr std::uint32_t NOT_DIFFUSING_AT_SAVE = 1 << 0; ///< its species couldn't diffuse

  /// its ID, which the resumed run keeps
  std::uint32_t id = 0;
  /// its species ID, which is in CheckpointState::species except for a defunct
  /// molecule whose species was removed by species cleanup
  std::uint32_t species_id = 0;
  std::uint32_t flags = 0; ///< Molecule::flags
  /// volume molecule: subpart_index; surface molecule: grid_tile_index
  std::uint32_t subpart_or_tile_index = 0;
  /// the time for which it is scheduled (Molecule::diffusion_time)
  double diffusion_time = 0;
  /// the time of its unimolecular reaction (Molecule::unimol_rxn_time)
  double unimol_rxn_time = 0;
  /// the time it was released or created (Molecule::birthday)
  double birthday = 0;
  /// volume molecule: x, y, z; surface molecule: u, v, 0
  std::array<double, 3> pos{};
  // surface molecule: its wall; volume molecule: previous_wall_index, which clamps use;
  // CHECKPOINT_INDEX_NONE when not set
  std::uint32_t geometry_object_index = CHECKPOINT_INDEX_NONE; ///< into CheckpointState::geometry_objects
  /// the wall's index in its geometry object (Wall::side)
  std::uint32_t wall_in_object = CHECKPOINT_INDEX_NONE;
  std::int32_t orientation = 0; ///< surface molecule
  /// volume molecule: index into CheckpointState::counted_volumes
  std::uint32_t counted_volume_index = CHECKPOINT_INDEX_NONE;
  /// NOT_DIFFUSING_AT_SAVE when it applies
  std::uint32_t checkpoint_flags = 0;
};


/// writes simulation_state.bin; any error throws std::runtime_error
class CheckpointStateWriter {
public:
  /// creates the file and writes everything in 'state' except the molecules,
  /// which follow through write_molecule, state.num_molecules of them
  CheckpointStateWriter(const std::string& file_name_, const CheckpointState& state);

  /// writes the next molecule's record
  void write_molecule(const CheckpointMolecule& m);

  /// writes the trailer and closes the file
  void finish();

private:
  void write_bytes(const void* data, std::size_t size);

  std::string file_name;
  std::ofstream out;
  Xxh64 hash;
  std::uint64_t num_molecules_expected;
  std::uint64_t num_molecules_written;
};


/// reads simulation_state.bin; any error throws std::runtime_error, with a
/// message that names the file
class CheckpointStateReader {
public:
  /// opens the file, checks its header and its length, and reads everything
  /// except the molecules; the trailer's hash is checked by check_trailer
  explicit CheckpointStateReader(const std::string& file_name_);

  /// reads the whole file again and refuses it when the XXH64 hash of its bytes
  /// before the trailer is not the hash in the trailer
  void check_trailer() const;

  /// the name of the file it reads
  const std::string& get_file_name() const {
    return file_name;
  }

  /// what the constructor read: everything but the molecules
  const CheckpointState& get_state() const {
    return state;
  }

  /// reads the next molecules into 'records', at most max_count of them;
  /// returns how many were read, 0 after the last one
  std::size_t read_molecules(std::vector<CheckpointMolecule>& records, std::size_t max_count);

private:
  std::string file_name;
  std::uint64_t file_size;
  std::ifstream in;
  CheckpointState state;
  std::uint64_t num_molecules_read;
};


/// XXH64 of a file's contents, its size is returned in 'size'; throws std::runtime_error
/// when the file cannot be read
std::uint64_t xxh64_of_file(const std::string& file_name, std::uint64_t& size);


// copies of a random generator's state (rng_state, src/rng.h), templates so that
// this header needn't include MCell3's headers
/// copies a random generator's state into a checkpoint's
template<typename Rng>
void copy_rng_to_checkpoint(const Rng& src, CheckpointRngState& dst) {
  static_assert(sizeof(src.randrsl) == sizeof(dst.randrsl) && sizeof(src.mm) == sizeof(dst.mm),
      "the random generator's arrays must have 256 entries");
  dst.randcnt = src.randcnt;
  dst.aa = src.aa;
  dst.bb = src.bb;
  dst.cc = src.cc;
  std::copy(std::begin(src.randrsl), std::end(src.randrsl), dst.randrsl.begin());
  std::copy(std::begin(src.mm), std::end(src.mm), dst.mm.begin());
  dst.rngblocks = src.rngblocks;
}

/// sets a random generator to the state from a checkpoint
template<typename Rng>
void copy_rng_from_checkpoint(const CheckpointRngState& src, Rng& dst) {
  static_assert(sizeof(src.randrsl) == sizeof(dst.randrsl) && sizeof(src.mm) == sizeof(dst.mm),
      "the random generator's arrays must have 256 entries");
  dst.randcnt = src.randcnt;
  dst.aa = src.aa;
  dst.bb = src.bb;
  dst.cc = src.cc;
  std::copy(src.randrsl.begin(), src.randrsl.end(), std::begin(dst.randrsl));
  std::copy(src.mm.begin(), src.mm.end(), std::begin(dst.mm));
  dst.rngblocks = src.rngblocks;
}

} // namespace MCell

#endif // SRC4_CHECKPOINT_STATE_HPP_
