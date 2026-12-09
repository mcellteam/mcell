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

// Built as C++23 (see src4/CMakeLists.txt). The layout of the file is described
// in checkpoint_state.hpp.

#include "checkpoint_state.hpp"

#include <algorithm>
#include <cstring>
#include <filesystem>
#include <limits>
#include <stdexcept>
#include <type_traits>

namespace fs = std::filesystem;

namespace MCell {

namespace {

constexpr std::array<char, 8> MAGIC = {'M', 'C', 'E', 'L', 'L', 'C', 'K', 'P'};

// written as it is in memory: a file from a platform with the other byte order
// reads it as 0x04030201
constexpr std::uint32_t BYTE_ORDER_MARK = 0x01020304;
constexpr std::uint32_t BYTE_ORDER_MARK_SWAPPED = 0x04030201;

constexpr std::size_t MOLECULE_RECORD_SIZE = 84;
constexpr std::size_t TRAILER_SIZE = sizeof(std::uint64_t);

template<typename T>
void store(unsigned char* p, const T value) {
  static_assert(std::is_trivially_copyable_v<T>);
  std::memcpy(p, &value, sizeof(T));
}

template<typename T>
T load(const unsigned char* p) {
  static_assert(std::is_trivially_copyable_v<T>);
  T value;
  std::memcpy(&value, p, sizeof(T));
  return value;
}

// the bytes of the header and the tables, built in memory and written at once
class Bytes {
public:
  template<typename T>
  void put(const T value) {
    const std::size_t pos = data.size();
    data.resize(pos + sizeof(T));
    store(data.data() + pos, value);
  }

  void put_string(const std::string& s) {
    if (s.size() > std::numeric_limits<std::uint32_t>::max()) {
      throw std::runtime_error("A name of " + std::to_string(s.size()) + " characters is too long for a checkpoint.");
    }
    put(static_cast<std::uint32_t>(s.size()));
    data.insert(data.end(), s.begin(), s.end());
  }

  void put_rng(const CheckpointRngState& rng) {
    put(rng.randcnt);
    put(rng.aa);
    put(rng.bb);
    put(rng.cc);
    for (const std::uint64_t v: rng.randrsl) {
      put(v);
    }
    for (const std::uint64_t v: rng.mm) {
      put(v);
    }
    put(rng.rngblocks);
  }

  std::vector<unsigned char> data;
};


void store_molecule(unsigned char* p, const CheckpointMolecule& m) {
  store(p + 0, m.id);
  store(p + 4, m.species_id);
  store(p + 8, m.flags);
  store(p + 12, m.subpart_or_tile_index);
  store(p + 16, m.diffusion_time);
  store(p + 24, m.unimol_rxn_time);
  store(p + 32, m.birthday);
  store(p + 40, m.pos[0]);
  store(p + 48, m.pos[1]);
  store(p + 56, m.pos[2]);
  store(p + 64, m.geometry_object_index);
  store(p + 68, m.wall_in_object);
  store(p + 72, m.orientation);
  store(p + 76, m.counted_volume_index);
  store(p + 80, m.checkpoint_flags);
}


CheckpointMolecule load_molecule(const unsigned char* p) {
  CheckpointMolecule m;
  m.id = load<std::uint32_t>(p + 0);
  m.species_id = load<std::uint32_t>(p + 4);
  m.flags = load<std::uint32_t>(p + 8);
  m.subpart_or_tile_index = load<std::uint32_t>(p + 12);
  m.diffusion_time = load<double>(p + 16);
  m.unimol_rxn_time = load<double>(p + 24);
  m.birthday = load<double>(p + 32);
  m.pos[0] = load<double>(p + 40);
  m.pos[1] = load<double>(p + 48);
  m.pos[2] = load<double>(p + 56);
  m.geometry_object_index = load<std::uint32_t>(p + 64);
  m.wall_in_object = load<std::uint32_t>(p + 68);
  m.orientation = load<std::int32_t>(p + 72);
  m.counted_volume_index = load<std::uint32_t>(p + 76);
  m.checkpoint_flags = load<std::uint32_t>(p + 80);
  return m;
}

} // namespace


// ------------------------------------ writer ------------------------------------

CheckpointStateWriter::CheckpointStateWriter(const std::string& file_name_, const CheckpointState& state)
  : file_name(file_name_), hash(0),
    num_molecules_expected(state.num_molecules), num_molecules_written(0) {

  out.open(file_name, std::ios::binary | std::ios::trunc);
  if (!out) {
    throw std::runtime_error("Could not create checkpoint file " + file_name + ".");
  }

  Bytes b;
  b.data.insert(b.data.end(), MAGIC.begin(), MAGIC.end());
  b.put(CHECKPOINT_STATE_FORMAT_VERSION);
  b.put(BYTE_ORDER_MARK);
  b.put_string(state.mcell_version);

  b.put(state.iteration);
  b.put(state.time);
  b.put(state.time_unit);
  b.put(state.length_unit);
  b.put(state.seed);

  b.put_rng(state.rng);
  b.put_rng(state.aux_rng);

  b.put(state.next_molecule_id);
  b.put(static_cast<std::uint64_t>(state.schedulable_molecule_ids.size()));
  for (const std::uint32_t id: state.schedulable_molecule_ids) {
    b.put(id);
  }
  b.put(static_cast<std::uint64_t>(state.paired_molecules.size()));
  for (const std::array<std::uint32_t, 2>& pair: state.paired_molecules) {
    b.put(pair[0]);
    b.put(pair[1]);
  }

  b.put(static_cast<std::uint32_t>(state.species.size()));
  for (const CheckpointSpecies& s: state.species) {
    b.put(s.id);
    b.put_string(s.name);
    b.put(s.flags);
  }
  b.put(state.next_species_id);

  b.put(static_cast<std::uint32_t>(state.geometry_objects.size()));
  for (const CheckpointGeometryObject& o: state.geometry_objects) {
    b.put_string(o.name);
    b.put(o.num_walls);
  }

  b.put(static_cast<std::uint32_t>(state.counted_volumes.size()));
  for (const std::vector<std::uint32_t>& objects: state.counted_volumes) {
    b.put(static_cast<std::uint32_t>(objects.size()));
    for (const std::uint32_t index: objects) {
      b.put(index);
    }
  }

  b.put(static_cast<std::uint32_t>(state.variable_rates.size()));
  for (const CheckpointVariableRate& vr: state.variable_rates) {
    b.put(vr.rxn_rule_id);
    b.put(vr.num_entries);
    b.put(vr.next_index);
    b.put(vr.rate_constant);
  }

  b.put(static_cast<std::uint32_t>(state.counts.size()));
  for (const CheckpointCount& c: state.counts) {
    b.put_string(c.name);
    b.put_string(c.file_name);
    b.put(static_cast<std::uint8_t>(c.has_reaction_total ? 1 : 0));
    b.put(c.reaction_total);
    b.put(c.file_size);
  }

  b.put(static_cast<std::uint8_t>(state.vertices_moved ? 1 : 0));
  b.put(state.num_rxn_callbacks);
  b.put(state.num_mol_wall_hit_callbacks);
  b.put(state.num_checkpoint_callbacks);

  b.put(static_cast<std::uint32_t>(state.pending_requests.size()));
  for (const CheckpointPendingRequest& r: state.pending_requests) {
    b.put(r.iteration);
    b.put(r.requested_iteration);
    b.put(r.trigger);
    b.put(static_cast<std::uint8_t>(r.continue_simulation ? 1 : 0));
    b.put(static_cast<std::uint8_t>(r.has_custom_dir ? 1 : 0));
    b.put_string(r.custom_dir);
  }

  b.put(static_cast<std::uint32_t>(state.file_checksums.size()));
  for (const CheckpointFileChecksum& fc: state.file_checksums) {
    b.put_string(fc.name);
    b.put(fc.size);
    b.put(fc.xxh64);
  }

  b.put(state.num_molecules);

  write_bytes(b.data.data(), b.data.size());
}


void CheckpointStateWriter::write_bytes(const void* data, const std::size_t size) {
  hash.update(data, size);
  out.write(static_cast<const char*>(data), static_cast<std::streamsize>(size));
  if (!out) {
    throw std::runtime_error("Could not write checkpoint file " + file_name + ".");
  }
}


void CheckpointStateWriter::write_molecule(const CheckpointMolecule& m) {
  if (num_molecules_written == num_molecules_expected) {
    throw std::runtime_error(
        "Internal error: more molecules than announced written to " + file_name + ".");
  }
  std::array<unsigned char, MOLECULE_RECORD_SIZE> record;
  store_molecule(record.data(), m);
  write_bytes(record.data(), record.size());
  num_molecules_written++;
}


void CheckpointStateWriter::finish() {
  if (num_molecules_written != num_molecules_expected) {
    throw std::runtime_error(
        "Internal error: " + std::to_string(num_molecules_written) + " molecules written to " +
        file_name + " instead of " + std::to_string(num_molecules_expected) + ".");
  }
  const std::uint64_t digest = hash.digest();
  out.write(reinterpret_cast<const char*>(&digest), sizeof(digest));
  out.close();
  if (!out) {
    throw std::runtime_error("Could not write checkpoint file " + file_name + ".");
  }
}


// ------------------------------------ reader ------------------------------------

namespace {

// reads the header and the tables, checking each length against the file's size
class TableReader {
public:
  TableReader(std::ifstream& in_, const std::string& file_name_, const std::uint64_t file_size_)
    : in(in_), file_name(file_name_), file_size(file_size_), offset(0) {
  }

  void damaged() const {
    throw std::runtime_error(
        "Checkpoint file " + file_name + " is incomplete or damaged, it ends too early.");
  }

  void read_bytes(void* data, const std::size_t size) {
    if (size > file_size - offset) {
      damaged();
    }
    in.read(static_cast<char*>(data), static_cast<std::streamsize>(size));
    if (!in) {
      throw std::runtime_error("Could not read checkpoint file " + file_name + ".");
    }
    offset += size;
  }

  template<typename T>
  T get() {
    std::array<unsigned char, sizeof(T)> bytes;
    read_bytes(bytes.data(), bytes.size());
    return load<T>(bytes.data());
  }

  bool get_bool() {
    return get<std::uint8_t>() != 0;
  }

  std::string get_string() {
    const std::uint32_t size = get<std::uint32_t>();
    if (size > file_size - offset) {
      damaged();
    }
    std::string s(size, '\0');
    read_bytes(s.data(), size);
    return s;
  }

  // the number of entries of a table whose entries take at least min_entry_size bytes
  std::uint64_t get_table_size(const std::uint64_t n, const std::uint64_t min_entry_size) {
    if (n > (file_size - offset) / min_entry_size) {
      damaged();
    }
    return n;
  }

  void get_rng(CheckpointRngState& rng) {
    rng.randcnt = get<std::uint32_t>();
    rng.aa = get<std::uint64_t>();
    rng.bb = get<std::uint64_t>();
    rng.cc = get<std::uint64_t>();
    for (std::uint64_t& v: rng.randrsl) {
      v = get<std::uint64_t>();
    }
    for (std::uint64_t& v: rng.mm) {
      v = get<std::uint64_t>();
    }
    rng.rngblocks = get<std::uint64_t>();
  }

  std::ifstream& in;
  const std::string& file_name;
  const std::uint64_t file_size;
  std::uint64_t offset;
};

} // namespace


CheckpointStateReader::CheckpointStateReader(const std::string& file_name_)
  : file_name(file_name_), file_size(0), num_molecules_read(0) {

  std::error_code ec;
  file_size = fs::file_size(file_name, ec);
  if (ec) {
    throw std::runtime_error("Could not read checkpoint file " + file_name + ".");
  }

  in.open(file_name, std::ios::binary);
  if (!in) {
    throw std::runtime_error("Could not read checkpoint file " + file_name + ".");
  }

  TableReader r(in, file_name, file_size);

  std::array<char, 8> magic;
  if (file_size < magic.size() + 2 * sizeof(std::uint32_t)) {
    throw std::runtime_error("File " + file_name + " is not an MCell checkpoint state file.");
  }
  r.read_bytes(magic.data(), magic.size());
  const std::uint32_t version = r.get<std::uint32_t>();
  const std::uint32_t byte_order_mark = r.get<std::uint32_t>();
  if (magic != MAGIC) {
    throw std::runtime_error("File " + file_name + " is not an MCell checkpoint state file.");
  }
  if (byte_order_mark == BYTE_ORDER_MARK_SWAPPED) {
    throw std::runtime_error(
        "Checkpoint file " + file_name + " was saved on a platform with the other byte order, " +
        "it cannot be resumed on this one.");
  }
  if (byte_order_mark != BYTE_ORDER_MARK) {
    throw std::runtime_error("File " + file_name + " is not an MCell checkpoint state file.");
  }
  if (version != CHECKPOINT_STATE_FORMAT_VERSION) {
    throw std::runtime_error(
        "Checkpoint file " + file_name + " has format version " + std::to_string(version) +
        ", this MCell reads version " + std::to_string(CHECKPOINT_STATE_FORMAT_VERSION) + ".");
  }

  state.mcell_version = r.get_string();

  state.iteration = r.get<std::uint64_t>();
  state.time = r.get<double>();
  state.time_unit = r.get<double>();
  state.length_unit = r.get<double>();
  state.seed = r.get<std::int64_t>();

  r.get_rng(state.rng);
  r.get_rng(state.aux_rng);

  state.next_molecule_id = r.get<std::uint32_t>();
  const std::uint64_t num_schedulable = r.get_table_size(r.get<std::uint64_t>(), sizeof(std::uint32_t));
  state.schedulable_molecule_ids.resize(num_schedulable);
  for (std::uint32_t& id: state.schedulable_molecule_ids) {
    id = r.get<std::uint32_t>();
  }
  const std::uint64_t num_pairs = r.get_table_size(r.get<std::uint64_t>(), 2 * sizeof(std::uint32_t));
  state.paired_molecules.resize(num_pairs);
  for (std::array<std::uint32_t, 2>& pair: state.paired_molecules) {
    pair[0] = r.get<std::uint32_t>();
    pair[1] = r.get<std::uint32_t>();
  }

  // a string takes at least 4 bytes
  state.species.resize(r.get_table_size(r.get<std::uint32_t>(), 4 + 4 + 4));
  for (CheckpointSpecies& s: state.species) {
    s.id = r.get<std::uint32_t>();
    s.name = r.get_string();
    s.flags = r.get<std::uint32_t>();
  }
  state.next_species_id = r.get<std::uint32_t>();

  state.geometry_objects.resize(r.get_table_size(r.get<std::uint32_t>(), 4 + 4));
  for (CheckpointGeometryObject& o: state.geometry_objects) {
    o.name = r.get_string();
    o.num_walls = r.get<std::uint32_t>();
  }

  state.counted_volumes.resize(r.get_table_size(r.get<std::uint32_t>(), 4));
  for (std::vector<std::uint32_t>& objects: state.counted_volumes) {
    objects.resize(r.get_table_size(r.get<std::uint32_t>(), 4));
    for (std::uint32_t& index: objects) {
      index = r.get<std::uint32_t>();
    }
  }

  state.variable_rates.resize(r.get_table_size(r.get<std::uint32_t>(), 3 * 4 + 8));
  for (CheckpointVariableRate& vr: state.variable_rates) {
    vr.rxn_rule_id = r.get<std::uint32_t>();
    vr.num_entries = r.get<std::uint32_t>();
    vr.next_index = r.get<std::uint32_t>();
    vr.rate_constant = r.get<double>();
  }

  state.counts.resize(r.get_table_size(r.get<std::uint32_t>(), 4 + 4 + 1 + 8 + 8));
  for (CheckpointCount& c: state.counts) {
    c.name = r.get_string();
    c.file_name = r.get_string();
    c.has_reaction_total = r.get_bool();
    c.reaction_total = r.get<std::uint64_t>();
    c.file_size = r.get<std::uint64_t>();
  }

  state.vertices_moved = r.get_bool();
  state.num_rxn_callbacks = r.get<std::uint32_t>();
  state.num_mol_wall_hit_callbacks = r.get<std::uint32_t>();
  state.num_checkpoint_callbacks = r.get<std::uint32_t>();

  state.pending_requests.resize(r.get_table_size(r.get<std::uint32_t>(), 8 + 8 + 4 + 1 + 1 + 4));
  for (CheckpointPendingRequest& pr: state.pending_requests) {
    pr.iteration = r.get<std::uint64_t>();
    pr.requested_iteration = r.get<std::uint64_t>();
    pr.trigger = r.get<std::int32_t>();
    pr.continue_simulation = r.get_bool();
    pr.has_custom_dir = r.get_bool();
    pr.custom_dir = r.get_string();
  }

  state.file_checksums.resize(r.get_table_size(r.get<std::uint32_t>(), 4 + 8 + 8));
  for (CheckpointFileChecksum& fc: state.file_checksums) {
    fc.name = r.get_string();
    fc.size = r.get<std::uint64_t>();
    fc.xxh64 = r.get<std::uint64_t>();
  }

  state.num_molecules = r.get<std::uint64_t>();

  // the molecules and the trailer must fill the rest of the file exactly
  const std::uint64_t rest = file_size - r.offset;
  if (rest < TRAILER_SIZE ||
      (rest - TRAILER_SIZE) % MOLECULE_RECORD_SIZE != 0 ||
      (rest - TRAILER_SIZE) / MOLECULE_RECORD_SIZE != state.num_molecules) {
    throw std::runtime_error(
        "Checkpoint file " + file_name + " is incomplete or damaged, it has " +
        std::to_string(file_size) + " bytes instead of " +
        std::to_string(r.offset + state.num_molecules * MOLECULE_RECORD_SIZE + TRAILER_SIZE) + ".");
  }
}


void CheckpointStateReader::check_trailer() const {
  // the constructor checked that the file holds the trailer
  std::ifstream f(file_name, std::ios::binary);
  if (!f) {
    throw std::runtime_error("Could not read checkpoint file " + file_name + ".");
  }
  Xxh64 hash(0);
  std::vector<char> buffer(1 << 16);
  std::uint64_t left = file_size - TRAILER_SIZE;
  while (left > 0) {
    const std::size_t n = static_cast<std::size_t>(std::min<std::uint64_t>(left, buffer.size()));
    f.read(buffer.data(), static_cast<std::streamsize>(n));
    if (!f) {
      throw std::runtime_error("Could not read checkpoint file " + file_name + ".");
    }
    hash.update(buffer.data(), n);
    left -= n;
  }
  std::array<unsigned char, TRAILER_SIZE> trailer;
  f.read(reinterpret_cast<char*>(trailer.data()), static_cast<std::streamsize>(trailer.size()));
  if (!f) {
    throw std::runtime_error("Could not read checkpoint file " + file_name + ".");
  }
  if (load<std::uint64_t>(trailer.data()) != hash.digest()) {
    throw std::runtime_error(
        "Checkpoint file " + file_name + " is damaged, its contents do not match the checksum saved with it.");
  }
}


std::size_t CheckpointStateReader::read_molecules(
    std::vector<CheckpointMolecule>& records, const std::size_t max_count) {

  records.clear();
  const std::uint64_t n = std::min<std::uint64_t>(max_count, state.num_molecules - num_molecules_read);
  if (n == 0) {
    return 0;
  }

  std::vector<unsigned char> bytes(n * MOLECULE_RECORD_SIZE);
  in.read(reinterpret_cast<char*>(bytes.data()), static_cast<std::streamsize>(bytes.size()));
  if (!in) {
    throw std::runtime_error("Could not read checkpoint file " + file_name + ".");
  }

  records.reserve(n);
  for (std::uint64_t i = 0; i < n; i++) {
    records.push_back(load_molecule(bytes.data() + i * MOLECULE_RECORD_SIZE));
  }
  num_molecules_read += n;
  return n;
}


std::uint64_t xxh64_of_file(const std::string& file_name, std::uint64_t& size) {
  std::ifstream in(file_name, std::ios::binary);
  if (!in) {
    throw std::runtime_error("Could not read file " + file_name + ".");
  }
  Xxh64 hash(0);
  size = 0;
  std::vector<char> buffer(1 << 16);
  while (in) {
    in.read(buffer.data(), static_cast<std::streamsize>(buffer.size()));
    const std::size_t n = static_cast<std::size_t>(in.gcount());
    hash.update(buffer.data(), n);
    size += n;
  }
  if (!in.eof()) {
    throw std::runtime_error("Could not read file " + file_name + ".");
  }
  return hash.digest();
}

} // namespace MCell
