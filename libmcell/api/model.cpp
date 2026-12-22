/******************************************************************************
 *
 * Copyright (C) 2020 by
 * The Salk Institute for Biological Studies
 *
 * Use of this source code is governed by an MIT-style
 * license that can be found in the LICENSE file or at
 * https://opensource.org/licenses/MIT.
 *
******************************************************************************/

#include "model.h"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "api/mcell4_converter.h"
#include "api/python_exporter.h"
#include "api/python_export_constants.h"
#include "api/api_utils.h"
#include "api/molecule.h"

#include "api/species.h"
#include "api/elementary_molecule_type.h"
#include "api/elementary_molecule.h"
#include "api/component_type.h"
#include "api/component.h"
#include "api/reaction_rule.h"
#include "api/release_site.h"
#include "api/geometry_object.h"
#include "api/surface_region.h"
#include "api/surface_class.h"
#include "api/surface_property.h"
#include "api/initial_surface_release.h"
#include "api/color.h"
#include "api/viz_output.h"
#include "api/count.h"
#include "api/wall.h"
#include "api/wall_wall_hit_info.h"
#include "api/checkpoint_signals.h"

#include "world.h"
#include "scheduler.h"
#include "diffuse_react_event.h"
#include "release_event.h"
#include "mesh_utils.hpp"
#include "rxn_utils.inl"
#include "molecule.h"
#include "viz_output_event.h"
#include "custom_function_call_event.h"
#include "bngl_exporter.h"
#include "checkpoint_state.hpp"
#include "checkpoint_files.hpp"
#include "simulation_config.h"
#include "xxh64.hpp"

#include "bng/rxn_class.h"


using namespace std;

namespace MCell {
namespace API {

class RngState;

Model::~Model() {
  unset_checkpoint_signals(this); // may be safely called multiple times
  delete world;
}


void Model::add_subsystem(std::shared_ptr<Subsystem> subsystem) {
  error_if_initialized(NAME_CLASS_SUBSYSTEM);
  // appended directly below, without add_surface_class
  if (!subsystem->surface_classes.empty()) {
    error_if_checkpoint_loaded(NAME_CLASS_SURFACE_CLASS);
  }

  append_vec_to_vec_canonical_name(elementary_molecule_types, subsystem->elementary_molecule_types);
  append_vec_to_vec_canonical_name(species, subsystem->species);
  append_vec_to_vec(surface_classes, subsystem->surface_classes);
  append_vec_to_vec_canonical_name(reaction_rules, subsystem->reaction_rules);
}


void Model::add_instantiation(std::shared_ptr<Instantiation> instantiation) {
  error_if_initialized(NAME_CLASS_INSTANTIATION);
  // appended directly below, without add_geometry_object
  if (!instantiation->geometry_objects.empty()) {
    error_if_checkpoint_loaded(NAME_CLASS_GEOMETRY_OBJECT);
  }

  append_vec_to_vec(release_sites, instantiation->release_sites);
  append_vec_to_vec(geometry_objects, instantiation->geometry_objects);
}


void Model::add_observables(std::shared_ptr<Observables> observables) {
  error_if_initialized(NAME_CLASS_OBSERVABLES);

  append_vec_to_vec(viz_outputs, observables->viz_outputs, true);
  append_vec_to_vec(counts, observables->counts, true);
}


namespace {

// what initialize() changes in the outputs of the run that saved the loaded
// checkpoint, once nothing can refuse the resume
struct ResumeOutputChanges {
  // count files longer than at the save, and their sizes at the save
  std::vector<std::pair<std::string, uint64_t>> files_to_cut;
  // frames of the visualization outputs at or after the checkpoint's iteration
  std::vector<std::string> frames_to_delete;

  // a resume with another seed than the checkpoint's (decisions 13A, 14A and 15B
  // of 2026-12-08): the new file names of the checkpoint's counts and the new
  // prefixes of its visualization outputs, set before the conversion; the count
  // files of the checkpoint's seed whose rows before its iteration start the
  // new seed's files; the line that says so, printed once nothing refuses the
  // resume
  std::vector<std::pair<std::shared_ptr<Count>, std::string>> count_file_names;
  std::vector<std::pair<std::shared_ptr<VizOutput>, std::string>> viz_prefixes;
  struct FileStart {
    std::string from;
    std::string to;
    uint64_t size;
  };
  std::vector<FileStart> files_to_copy;
  std::string new_seed_message;
};

} // namespace


// "a, b and c"
static std::string join_with_and(const std::vector<std::string>& items) {
  std::string res;
  for (size_t i = 0; i < items.size(); i++) {
    if (i > 0) {
      res += (i + 1 == items.size()) ? " and " : ", ";
    }
    res += items[i];
  }
  return res;
}


// whether the run whose report this is finished: its last entry, the last line
// that starts with "Simulation " (World::report_run_start, World::end_simulation),
// ends with RUN_REPORT_FINISHED; false when there is no report
static bool run_report_says_finished(const std::string& file_name) {
  std::ifstream in(file_name);
  std::string line;
  std::string last_entry;
  while (std::getline(in, line)) {
    if (line.compare(0, 11, "Simulation ") == 0) {
      last_entry = line;
    }
  }
  const std::string finished = RUN_REPORT_FINISHED;
  return last_entry.size() >= finished.size() &&
      last_entry.compare(last_entry.size() - finished.size(), finished.size(), finished) == 0;
}


// the count file of the checkpoint's seed has fewer bytes than at the save
[[noreturn]] static void throw_count_file_shorter(
    const std::string& checkpoint, const CheckpointState& state, const CheckpointCount& cc, const uint64_t size) {
  throw RuntimeError(checkpoint + " cannot be resumed: " + cc.file_name + " has " + to_string(size) +
      " bytes, fewer than the " + to_string(cc.file_size) + " it had when the checkpoint was saved, " +
      "so its rows before iteration " + to_string(state.iteration) + " are incomplete. " +
      "Restore the file from the run that saved the checkpoint.");
}


// whether the folder has a folder in it
static bool has_subfolder(const std::string& dir) {
  namespace fs = std::filesystem;
  std::error_code ec;
  if (!fs::is_directory(dir, ec)) {
    return false;
  }
  for (fs::directory_iterator it(dir, ec), end; !ec && it != end; it.increment(ec)) {
    if (it->is_directory(ec)) {
      return true;
    }
  }
  return false;
}


// A run resumed with another seed than the checkpoint's (decisions 13A, 14A and 15B
// of 2026-12-08) writes the checkpoint's outputs into the new seed's folders: each
// count file of the checkpoint starts with the checkpoint seed's rows before the
// checkpoint's iteration, and the run appends; frames start at the iteration.
// Refuses, before anything is written:
// - a count that would write a file of the checkpoint's seed;
// - a visualization output that would write frames with a prefix of the
//   checkpoint's seed;
// - a count file of the checkpoint's seed shorter than at the save (a missing file
//   makes the new seed's file start at the resume time);
// - results of the new seed: its run report, a file of its counts, a frame of its
//   visualization outputs or a folder in its checkpoints folder.
// The files of the checkpoint's seed stay as they are.
static ResumeOutputChanges check_outputs_for_new_seed(
    const std::string& checkpoint, const CheckpointState& state, const Model& model) {

  const int old_seed = static_cast<int>(state.seed);
  const int seed = model.config.seed;
  const std::string with_seed = checkpoint + " cannot be resumed with seed " + to_string(seed) + ": ";
  ResumeOutputChanges changes;

  std::set<std::string> old_seed_files;
  for (const CheckpointCount& cc: state.counts) {
    old_seed_files.insert(cc.file_name);
  }

  // the checkpoint's counts write into the new seed's folders, counts added
  // after load_checkpoint() where they say
  std::vector<std::string> count_files;
  for (size_t i = 0; i < model.counts.size(); i++) {
    const Count& c = *model.counts[i];
    std::string file_name = c.get_file_name_or_default(seed);
    if (i < state.counts.size()) {
      const std::string renamed = replace_seed_dir_name(file_name, old_seed, seed);
      if (renamed != file_name) {
        changes.count_file_names.push_back(std::make_pair(model.counts[i], renamed));
        file_name = renamed;
      }
    }
    if (old_seed_files.count(file_name) != 0) {
      throw RuntimeError(with_seed + (is_set(c.name) ? "count " + c.name : std::string("a count")) +
          " writes " + file_name + ", which holds results of seed " + to_string(old_seed) +
          ". Give it another " + NAME_CLASS_COUNT + "." + NAME_FILE_NAME + ".");
    }
    count_files.push_back(file_name);
  }

  // the same for the visualization outputs; a prefix without a seed folder keeps
  // its name (decision 6A of the third round of 2026-12-08)
  std::vector<std::pair<std::string, viz_mode_t>> viz_prefixes;
  for (const std::shared_ptr<VizOutput>& v: model.viz_outputs) {
    std::string prefix =
        is_set(v->output_files_prefix) ? v->output_files_prefix : get_default_viz_output_files_prefix(seed);
    if (model.is_checkpoint_viz_output(v)) {
      const std::string renamed = replace_seed_dir_name(prefix, old_seed, seed);
      if (renamed != prefix) {
        changes.viz_prefixes.push_back(std::make_pair(v, renamed));
        prefix = renamed;
      }
    }
    if (model.is_checkpoint_viz_prefix(prefix)) {
      throw RuntimeError(with_seed + "a visualization output writes frames with the prefix " + prefix +
          ", which holds results of seed " + to_string(old_seed) + ". Give it another " +
          NAME_CLASS_VIZ_OUTPUT + "." + NAME_OUTPUT_FILES_PREFIX + ".");
    }
    viz_prefixes.push_back(std::make_pair(prefix, (v->mode == VizMode::ASCII) ? ASCII_MODE : CELLBLENDER_MODE_V2));
  }

  // each file once, counts in .gdat format share theirs
  std::set<std::string> files_seen;
  for (const CheckpointCount& cc: state.counts) {
    if (!files_seen.insert(cc.file_name).second || cc.file_size == 0) {
      continue;
    }
    uint64_t size;
    if (!get_file_size(cc.file_name, size)) {
      continue;
    }
    if (size < cc.file_size) {
      throw_count_file_shorter(checkpoint, state, cc, size);
    }
    changes.files_to_copy.push_back(ResumeOutputChanges::FileStart{
        cc.file_name, replace_seed_dir_name(cc.file_name, old_seed, seed), cc.file_size});
  }

  // what the new seed has written, which MCell does not overwrite
  std::vector<std::string> results;
  const std::string report = get_run_report_file_name(seed);
  uint64_t size;
  if (get_file_size(report, size)) {
    results.push_back(report);
  }
  std::set<std::string> listed;
  for (const std::string& file_name: count_files) {
    if (listed.insert(file_name).second && get_file_size(file_name, size)) {
      results.push_back(file_name);
    }
  }
  std::set<std::pair<std::string, viz_mode_t>> outputs_seen;
  for (const std::pair<std::string, viz_mode_t>& prefix_and_mode: viz_prefixes) {
    if (!outputs_seen.insert(prefix_and_mode).second) {
      continue;
    }
    const std::string& prefix = prefix_and_mode.first;
    if (!VizOutputEvent::find_files_from_iteration(prefix, prefix_and_mode.second, 0).empty() &&
        listed.insert("frames of " + prefix).second) {
      results.push_back("frames of " + prefix);
    }
  }
  const std::string checkpoints_dir = DEFAULT_CHECKPOINTS_DIR + BNG::PATH_SEPARATOR + get_seed_dir_name(seed);
  if (has_subfolder(checkpoints_dir)) {
    results.push_back(checkpoints_dir);
  }
  if (!results.empty()) {
    throw RuntimeError(with_seed + "seed " + to_string(seed) + " already has results in " +
        join_with_and(results) + ". Resuming would overwrite them. Move them away, or resume with another " +
        NAME_CLASS_CONFIG + "." + NAME_SEED + ".");
  }

  changes.new_seed_message = checkpoint + ", saved with seed " + to_string(old_seed) +
      ", is resumed with seed " + to_string(seed) + ": the random number generators start from seed " +
      to_string(seed) + ", as in a run from the start.";
  return changes;
}


// The outputs of a run resumed at iteration T from a checkpoint that load_checkpoint
// loaded: count files continue from their sizes at the save, and visualization
// frames start at T. Refuses, before anything is written:
// - a count file shorter than at the save, whose rows before T are incomplete
//   (a missing file is created when the resumed run writes its first rows);
// - count files longer than at the save, or frames at or after T, when the run
//   report says that the run that wrote them finished.
// Otherwise returns the count files to cut back to their sizes at the save, and
// the frames at or after T to delete, which the crashed or stopped run wrote.
// A resume with another seed goes to check_outputs_for_new_seed.
static ResumeOutputChanges check_outputs_for_resume(
    const std::string& checkpoint_dir, const CheckpointState& state, const Model& model) {

  const std::string checkpoint = "Checkpoint " + checkpoint_dir;
  const int seed = model.config.seed;
  if (state.seed != seed) {
    return check_outputs_for_new_seed(checkpoint, state, model);
  }

  ResumeOutputChanges changes;

  // each file once, counts in .gdat format share theirs
  std::vector<std::string> longer_files;
  std::set<std::string> files_seen;
  for (const CheckpointCount& cc: state.counts) {
    if (!files_seen.insert(cc.file_name).second) {
      continue;
    }
    uint64_t size;
    if (!get_file_size(cc.file_name, size)) {
      continue;
    }
    if (size < cc.file_size) {
      throw_count_file_shorter(checkpoint, state, cc, size);
    }
    if (size > cc.file_size) {
      longer_files.push_back(cc.file_name);
      changes.files_to_cut.push_back(std::make_pair(cc.file_name, cc.file_size));
    }
  }

  // the counts past the checkpoint's are new and their files start at the resume
  // time (decision 9A of 2026-12-08): a file of the checkpoint's counts has rows
  // before it, and a file that an earlier resume wrote counts as one that was
  // empty at the save
  const std::set<std::string> checkpoint_files = files_seen;
  for (size_t i = state.counts.size(); i < model.counts.size(); i++) {
    const Count& c = *model.counts[i];
    const std::string file_name = c.get_file_name_or_default(seed);
    if (checkpoint_files.count(file_name) != 0) {
      throw RuntimeError(checkpoint + " cannot be resumed: " +
          (is_set(c.name) ? NAME_CLASS_COUNT + std::string(" ") + c.name : std::string("a ") + NAME_CLASS_COUNT) +
          ", which the checkpoint does not have, writes " + file_name +
          ", which holds results of the checkpoint's counts. Give it another " +
          NAME_CLASS_COUNT + "." + NAME_FILE_NAME + ".");
    }
    if (!files_seen.insert(file_name).second) {
      continue;
    }
    uint64_t size;
    if (get_file_size(file_name, size) && size > 0) {
      longer_files.push_back(file_name);
      changes.files_to_cut.push_back(std::make_pair(file_name, 0));
    }
  }

  // the frames of each prefix and type of files once
  std::vector<std::string> prefixes_with_frames;
  std::set<std::pair<std::string, viz_mode_t>> outputs_seen;
  for (const std::shared_ptr<VizOutput>& v: model.viz_outputs) {
    const std::string prefix =
        is_set(v->output_files_prefix) ? v->output_files_prefix : get_default_viz_output_files_prefix(seed);
    // only the type in the file names matters
    const viz_mode_t mode = (v->mode == VizMode::ASCII) ? ASCII_MODE : CELLBLENDER_MODE_V2;
    if (!outputs_seen.insert(std::make_pair(prefix, mode)).second) {
      continue;
    }
    const std::vector<std::string> frames =
        VizOutputEvent::find_files_from_iteration(prefix, mode, state.iteration);
    if (!frames.empty()) {
      if (std::find(prefixes_with_frames.begin(), prefixes_with_frames.end(), prefix) == prefixes_with_frames.end()) {
        prefixes_with_frames.push_back(prefix);
      }
      changes.frames_to_delete.insert(changes.frames_to_delete.end(), frames.begin(), frames.end());
    }
  }

  if (longer_files.empty() && prefixes_with_frames.empty()) {
    return changes;
  }
  const std::string report = get_run_report_file_name(seed);
  if (run_report_says_finished(report)) {
    std::string results;
    if (prefixes_with_frames.empty()) {
      results = join_with_and(longer_files);
    }
    else if (longer_files.empty()) {
      results = "frames of " + join_with_and(prefixes_with_frames);
    }
    else {
      for (const std::string& f: longer_files) {
        results += f + ", ";
      }
      results.resize(results.size() - 2);
      results += " and in frames of " + join_with_and(prefixes_with_frames);
    }
    throw RuntimeError(checkpoint + " cannot be resumed with seed " + to_string(seed) + ": according to " +
        report + ", the run of seed " + to_string(seed) + " finished, and its results in " + results +
        " go past iteration " + to_string(state.iteration) + ". Resuming would overwrite them. " +
        "To keep them, resume with another " + NAME_CLASS_CONFIG + "." + NAME_SEED + ".");
  }
  return changes;
}


// before the conversion, which uses them
static void rename_outputs_for_new_seed(const ResumeOutputChanges& changes) {
  for (const auto& count_and_file: changes.count_file_names) {
    count_and_file.first->file_name = count_and_file.second;
  }
  for (const auto& viz_and_prefix: changes.viz_prefixes) {
    viz_and_prefix.first->output_files_prefix = viz_and_prefix.second;
  }
}


static void change_outputs_for_resume(const ResumeOutputChanges& changes) {
  for (const auto& file_and_size: changes.files_to_cut) {
    truncate_file(file_and_size.first, file_and_size.second);
  }
  for (const std::string& frame: changes.frames_to_delete) {
    delete_file(frame);
  }
  for (const ResumeOutputChanges::FileStart& f: changes.files_to_copy) {
    copy_file_start(f.from, f.to, f.size);
  }
  if (!changes.new_seed_message.empty()) {
    std::cout << changes.new_seed_message << "\n";
  }
}


void Model::initialize(const bool print_copyright) {
  if (world != nullptr) {
    throw RuntimeError("Model.initialize() can be called only once");
  }

  // the outputs of the run that saved the loaded checkpoint
  ResumeOutputChanges output_changes;

  if (checkpoint_loaded) {
    // the restored molecules' times count from the checkpoint's iteration
    const CheckpointState& state = checkpoint_state->get_state();
    if (config.initial_iteration != state.iteration || config.initial_time != state.time) {
      throw RuntimeError(S(NAME_CLASS_CONFIG) + "." + NAME_INITIAL_ITERATION + " and " +
          NAME_CLASS_CONFIG + "." + NAME_INITIAL_TIME + " cannot be changed after " +
          NAME_CLASS_MODEL + "." + NAME_LOAD_CHECKPOINT + "() set them.");
    }
    if (!checkpointed_molecules.empty() || is_set(config.initial_rng_state)) {
      throw RuntimeError(S(NAME_CLASS_MODEL) + "." + NAME_LOAD_CHECKPOINT + "() cannot be combined with " +
          NAME_CLASS_MODEL + "." + NAME_CHECKPOINTED_MOLECULES + " or " +
          NAME_CLASS_CONFIG + "." + NAME_INITIAL_RNG_STATE + ", which only checkpoints of the older format use.");
    }
    check_reaction_rules_for_resume();
    check_kept_values_for_resume();
    // writes nothing
    output_changes = check_outputs_for_resume(checkpoint_dir, state, *this);
    rename_outputs_for_new_seed(output_changes);
  }

  // semantic checks of the following classes must be called manually because
  // their contents may have changed and check_semantics is automatically called only from their ctor
  config.check_semantics();
  warnings.check_semantics();
  notifications.check_semantics();

  // first add species superclasses
  std::vector<std::shared_ptr<Species>> superspecies = { AllMolecules, AllVolumeMolecules, AllSurfaceMolecules };
  species.insert(species.begin(), superspecies.begin(), superspecies.end());

  // Species objects might have created their own ElementaryMoleculeType
  // objects, we must unify it first (required for python export)
  unify_and_register_elementary_molecule_types();

  world = new World(callbacks);

  // semantic checks are done during conversion
  MCell4Converter converter(this, world);

  converter.convert_before_init();

  // set that all used objects were initialized
  vec_set_initialized(species);
  vec_set_initialized(reaction_rules);
  vec_set_initialized(release_sites);
  vec_set_initialized(geometry_objects);
  vec_set_initialized(viz_outputs);
  vec_set_initialized(counts);
  // molecule types that no species uses; the others are also marked through their species
  vec_set_initialized(elementary_molecule_types);
  // only run-control values of config stay settable, see Config in api_config.h
  config.set_initialized();
  clear_checkpoint_marks();

  world->init_simulation(world->config.get_simulation_start_time());

  // convert also rng state checkpointed molecules, or restore the state that
  // load_checkpoint loaded; must be done after world initialization
  converter.convert_after_init();
  if (checkpoint_loaded) {
    schedule_checkpoint_requests_not_saved_yet(checkpoint_state->get_state());
  }
  checkpoint_state.reset(); // closes simulation_state.bin

  // nothing refuses the model any more: the resumed run's count files continue
  // from the checkpoint, its frames start there, and the run report gets the
  // run's first entry
  change_outputs_for_resume(output_changes);
  world->report_run_start();

  // a resume of the older format, which restores the molecules without the rules'
  // rates; one that load_checkpoint loaded applies them (decision 12B of 2026-12-08)
  if (!checkpointed_molecules.empty()) {
    warn_about_rates_set_before_resume();
  }

  initialize_introspection(this);

  // set action for SIGUSR1 and SIGUSR2
  set_checkpoint_signals(this);

  initialized = true;

  if (print_copyright) {
    cout <<
      "Copyright (C) 2006-2025 by\n"
      "  The National Center for Multiscale Modeling of Biological Systems,\n"
      "  The Salk Institute for Biological Studies, and\n"
      "  Pittsburgh Supercomputing Center, Carnegie Mellon University,\n"
      "\n"
      "**********************************************************************\n"
      "MCell development is supported by the NIGMS-funded (P41GM103712)\n"
      "National Center for Multiscale Modeling of Biological Systems (MMBioS).\n"
      "Please acknowledge MCell in your publications.\n"
      "**********************************************************************\n\n";
  }

  // the simulation's CPU time starts after all of initialize(), so that the restore of a
  // checkpoint counts as initialization, as in MCell3 (decision 1B of 2026-12-14)
  world->start_simulation_cpu_time();
}


// A rate set before initialize() is used by every molecule that gets its
// unimolecular reaction time after the resume, but molecules restored from a
// checkpoint keep the times drawn with the previous rate. Bimolecular rates need
// no warning because their reaction probabilities are computed by initialize().
void Model::warn_about_rates_set_before_resume() {
  for (const auto& rr: reaction_rules) {
    if (rr->fwd_rate_changed_before_initialize()) {
      warn_about_rate_set_before_resume(rr->name, NAME_FWD_RATE, rr->fwd_rxn_rule_id);
    }
    if (rr->rev_rate_changed_before_initialize() && rr->rev_rxn_rule_id != BNG::RXN_RULE_ID_INVALID) {
      warn_about_rate_set_before_resume(rr->name, NAME_REV_RATE, rr->rev_rxn_rule_id);
    }
  }
}


void Model::warn_about_rate_set_before_resume(
    const std::string& rule_name, const char* rate_name, const BNG::rxn_rule_id_t rxn_rule_id) {

  BNG::RxnRule* rxn = world->get_all_rxns().get(rxn_rule_id);
  if (!rxn->is_unimol()) {
    return;
  }

  // all molecules present right after initialize() were restored from the checkpoint
  uint64_t num_restored = 0;
  for (Partition& p: world->get_partitions()) {
    for (const MCell::Molecule& m: p.get_molecules()) {
      if (!m.is_defunct() && rxn->species_can_be_reactant(m.species_id, world->get_all_species())) {
        num_restored++;
      }
    }
  }
  if (num_restored == 0) {
    return;
  }

  warns() <<
      rate_name << " of " << NAME_CLASS_REACTION_RULE << " " << rule_name << " was set before " <<
      NAME_CLASS_MODEL << "." << NAME_INITIALIZE << "() of a model resumed from a checkpoint. " <<
      num_restored << " molecules restored from the checkpoint keep the reaction times drawn with " <<
      "the previous rate. To apply the new rate to them, set " << rate_name << " after " <<
      NAME_CLASS_MODEL << "." << NAME_INITIALIZE << "().\n";
}


void Model::warn_about_callbacks_not_registered_again() {
  if (saved_callback_numbers.compared) {
    return;
  }
  saved_callback_numbers.compared = true;

  const struct {
    uint32_t saved;
    size_t now;
    const char* method_name;
  } kinds[] = {
      {saved_callback_numbers.rxn_callbacks, callbacks.get_num_rxn_callbacks(),
          NAME_REGISTER_REACTION_CALLBACK},
      {saved_callback_numbers.mol_wall_hit_callbacks, callbacks.get_num_mol_wall_hit_callbacks(),
          NAME_REGISTER_MOL_WALL_HIT_CALLBACK},
      {saved_callback_numbers.checkpoint_callbacks, callbacks.get_num_checkpoint_callbacks(),
          NAME_REGISTER_CHECKPOINT_CALLBACK}
  };
  for (const auto& kind: kinds) {
    if (kind.now < kind.saved) {
      warns() <<
          "Checkpoint " << checkpoint_dir << " was saved by a model with " << kind.saved <<
          (kind.saved == 1 ? " function" : " functions") << " registered with " <<
          NAME_CLASS_MODEL << "." << kind.method_name << ", and this resumed model has " << kind.now <<
          " when it starts running. Checkpoints do not save Python functions, so a resumed model " <<
          "must register them again, e.g. in " << CUSTOM_RESUME_AND_RUN << " of " <<
          CUSTOMIZATION << PY_EXT << ".\n";
    }
  }
}


// a number of iterations in the messages of Model.run_iterations: a whole number as an
// integer (1234567, which a stream's default 6 digits would print as 1.23457e+06), other
// values as the shortest text that reads back as the same value (2.7, 1e+30, inf, nan)
static std::string iterations_to_text(const double value) {
  std::array<char, 32> text;
  const std::to_chars_result res =
      (std::isfinite(value) && value == std::trunc(value) && std::fabs(value) < 1e18) ?
      std::to_chars(text.data(), text.data() + text.size(), static_cast<int64_t>(value)) :
      std::to_chars(text.data(), text.data() + text.size(), value);
  return std::string(text.data(), res.ptr);
}


// the number of iterations that Model.run_iterations runs: the value truncated to an
// integer; refused when negative or not a number, and when the call would end past
// the total that initialize() took, which config can't change after it (decisions 2A
// and 3A of 2026-12-18): the names of the run's files and folders have as many
// digits as that total, and a checkpoint's model.py resumes up to it
static uint64_t get_iterations_to_run(const double iterations, const World& world) {
  // also -0.5, which would truncate to 0
  if (!(iterations >= 0)) {
    throw ValueError(
        S(NAME_CLASS_MODEL) + "." + NAME_RUN_ITERATIONS + ": the number of iterations must be 0 or more, not " +
        iterations_to_text(iterations) + ".");
  }
  const double n = std::trunc(iterations);
  const uint64_t current = world.stats.get_current_iteration();
  const uint64_t total = world.total_iterations;
  if (current > total || n > static_cast<double>(total - current)) {
    throw RuntimeError(
        S(NAME_CLASS_MODEL) + "." + NAME_RUN_ITERATIONS + "(" + iterations_to_text(iterations) +
        ") would end at iteration " + iterations_to_text(static_cast<double>(current) + n) +
        ", after " + NAME_CONFIG + "." + NAME_TOTAL_ITERATIONS + ", " + std::to_string(total) +
        ". To run more iterations, set a larger " + NAME_CONFIG + "." + NAME_TOTAL_ITERATIONS + " before " +
        NAME_CLASS_MODEL + "." + NAME_INITIALIZE + "().");
  }
  return static_cast<uint64_t>(n);
}


void Model::error_if_iteration_half_done(const char* method_name) const {
  if (world != nullptr && world->scheduler.is_iteration_half_done()) {
    throw RuntimeError(S(NAME_CLASS_MODEL) + "." + method_name + "() cannot be called after an error ended " +
        "iteration " + std::to_string(world->stats.get_current_iteration()) + " before it was complete. " +
        NAME_CLASS_MODEL + "." + NAME_END_SIMULATION + "() writes the count rows up to this iteration.");
  }
}


uint64_t Model::run_iterations(const double iterations) {
  error_if_checkpoint_callback_running(NAME_RUN_ITERATIONS);
  error_if_iteration_half_done(NAME_RUN_ITERATIONS);
  // before anything that changes the state, so that a refused call changes nothing
  const uint64_t iterations_to_run =
      (world != nullptr) ? get_iterations_to_run(iterations, *world) : 0;
  if (world != nullptr) {
    // with the GIL held, which the registrations hold too
    warn_about_callbacks_not_registered_again();
  }

  // see iterations_running; destroyed after 'release', so the flag is cleared
  // when the GIL is held again, also when an exception leaves this method
  struct IterationsRunningFlag {
    explicit IterationsRunningFlag(bool& flag_) : flag(flag_) { flag = true; }
    ~IterationsRunningFlag() { flag = false; }
    bool& flag;
  } iterations_running_flag(iterations_running);

  // release GIL before calling into long-running C++ code, 
  // necessary for other Python threads to be allowed to run (e.g. a timer)
  py::gil_scoped_release release;

  if (world == nullptr) {
    throw RuntimeError("Model was not initialized, call Model.initialize() first");
  }
  return world->run_n_iterations(iterations_to_run, false);
}


void Model::end_simulation(const bool print_final_report) {
  error_if_checkpoint_callback_running(NAME_END_SIMULATION);
  error_if_not_initialized(NAME_END_SIMULATION);

  // the first argument specifies that the last mol/rxn count and viz_output events will be run
  // cannot call callbacks anymore (no diffusion event is executed)
  world->end_simulation(print_final_report);

  // unset action for SIGUSR1 and SIGUSR2
  unset_checkpoint_signals(this);
}


void Model::dump_internal_state(const bool with_geometry) {
  error_if_not_initialized(NAME_DUMP_INTERNAL_STATE);
  world->dump(with_geometry);
}


void Model::export_geometry(const std::string& output_files_prefix) {
  if (world == nullptr) {
    throw RuntimeError(S("Model must be initialized before a call to ") + NAME_EXPORT_DATA_MODEL + ".");
  }

  if (is_set(output_files_prefix)) {
    world->export_geometry_to_obj(output_files_prefix);
  }
  else {
    stringstream prefix;
    prefix <<
        get_first_viz_output_files_prefix(NAME_EXPORT_GEOMETRY) << ".geom." <<
        VizOutputEvent::iterations_to_string(world->stats.get_current_iteration(), config.total_iterations);

    world->export_geometry_to_obj(prefix.str());
  }
}


void Model::export_data_model_viz_or_full(
    const std::string& file,
    const bool only_for_visualization,
    const char* method_name) {

  if (world == nullptr) {
    throw RuntimeError(S("Model must be initialized before a call to ") + NAME_EXPORT_DATA_MODEL + ".");
  }

  if (is_set(file)) {
    world->export_data_model(file, only_for_visualization);
  }
  else {
    world->export_data_model_to_dir(get_first_viz_output_files_prefix(method_name), only_for_visualization);
  }
}


void Model::release_molecules(std::shared_ptr<ReleaseSite> release_site) {
  if (!initialized) {
    throw RuntimeError(S("Model must be initialized before calling ") + NAME_RELEASE_MOLECULES + ".");
  }

  // check that time is now or in the future
  double iteration_start_time = world->stats.get_current_iteration() * world->config.time_unit;
  if (release_site->release_time < iteration_start_time) {
    throw ValueError("Cannot release molecules for time " + to_string(release_site->release_time) +
        " before the start time of the current iteration " + to_string(iteration_start_time) + ".");
  }

  if (is_set(release_site->release_pattern)) {
    throw ValueError(S("Cannot release molecules with a release pattern, method ") + NAME_RELEASE_MOLECULES +
        " may be used only for immediate releases.");
  }

  // convert to a ReleaseEvent
  MCell4Converter converter(this, world);
  MCell::ReleaseEvent* rel_event = converter.convert_single_release_event(release_site);
  assert(rel_event != nullptr);

  // the usage errors of its region, as for the releases checked at
  // initialization; with one, nothing is released
  const std::string stop = MCell::MeshUtils::check_release_usage(world, *rel_event);
  if (!stop.empty()) {
    delete rel_event;
    throw ValueError(stop);
  }

  // TODO: we must improve handling of cases when the release is in the future
  rel_event->event_time = release_site->release_time / world->config.time_unit;

  // figure out whether the DiffuseAndReactEvent is running
  MCell::BaseEvent* current_event = world->scheduler.get_event_being_executed();

  MCell::DiffuseReactEvent* diffuse_event = nullptr;
  if (current_event != nullptr && current_event->type_index == EVENT_TYPE_INDEX_DIFFUSE_REACT) {
    diffuse_event = dynamic_cast<MCell::DiffuseReactEvent*>(current_event);
    assert(diffuse_event != nullptr);
  }
  
  // and execute the release
  rel_event->release_immediatelly(diffuse_event);
  delete rel_event;
}


std::vector<int> Model::run_reaction(
    std::shared_ptr<ReactionRule> reaction_rule,
    const std::vector<int> reactant_ids,
    const double time) {

  // need to release lock because we might be calling callbacks that are locking back
  py::gil_scoped_release release;

  if (!initialized) {
    throw RuntimeError(S("Model must be initialized before calling ") + NAME_RUN_REACTION + ".");
  }

  if (reaction_rule->reactants.size() != reactant_ids.size()) {
    throw RuntimeError("Reaction expects " + to_string(reaction_rule->reactants.size()) +
        " reactants but " + to_string(reactant_ids.size()) + " reactants were provided.");
  }

  if (reaction_rule->fwd_rxn_rule_id == BNG::RXN_RULE_ID_INVALID) {
    throw RuntimeError("Reaction rule is not present in model and was not initialized.");
  }

  if (reaction_rule->rev_rxn_rule_id != BNG::RXN_RULE_ID_INVALID) {
    throw RuntimeError(S("Method ") + NAME_RUN_REACTION + " can be used only with irreversible reactions.");
  }

  const BNG::RxnRule* rxn = world->get_all_rxns().get(reaction_rule->fwd_rxn_rule_id);

  if (!rxn->is_unimol()) {
    throw RuntimeError(S("Method ") + NAME_RUN_REACTION + " currently supports only unimolecular reactions.");
  }

  MCell::Partition& p = world->get_partition(PARTITION_ID_INITIAL);
  molecule_id_t id1 = reactant_ids[0];
  if (!p.does_molecule_exist(id1)) {
    throw RuntimeError("Molecule with id " + to_string(id1) + " does not exist.");
  }
  MCell::Molecule& m1 = p.get_m(id1);
  if (m1.is_defunct()) {
    throw RuntimeError("Molecule with id " + to_string(id1) + " was removed.");
  }
  if (callbacks.is_reactant_in_running_rxn_callback(id1)) {
    throw RuntimeError("Molecule with id " + to_string(id1) +
        " is a reactant of the reaction whose callback is running and cannot be used in another reaction.");
  }

  std::vector<int> res;
  if (rxn->is_unimol()) {
    // check if the requested rxn is applicable for our reactant
    // also determine pathway index
    BNG::RxnClass* rxn_class = world->bng_engine.get_all_rxns().get_unimol_rxn_class(m1.species_id);
    rxn_class->init_rxn_pathways_and_rates(); // initialize if needed
    BNG::rxn_class_pathway_index_t index = 0;
    while (index < (BNG::rxn_class_pathway_index_t)rxn_class->get_num_pathways() &&
        rxn_class->get_rxn_for_pathway(index)->id != rxn->id) {
      index++;
    }

    if (index >= (BNG::rxn_class_pathway_index_t)rxn_class->get_num_pathways()) {
      const BNG::Species& species = world->get_all_species().get(m1.species_id);
      throw RuntimeError("Reaction rule " + reaction_rule->to_bngl_str() +
          " cannot be applied on molecule with species " + species.name);
    }

    // if we are in a callback, we are probably in a diffuse react event
    BaseEvent* current_event = world->scheduler.get_event_being_executed();
    DiffuseReactEvent* diffuse_react_event;
    std::unique_ptr<DiffuseReactEvent> temporary_event;
    if (current_event != nullptr && current_event->type_index == EVENT_TYPE_INDEX_DIFFUSE_REACT) {
      diffuse_react_event = dynamic_cast<DiffuseReactEvent*>(current_event);
    }
    else {
      // otherwise we will instantiate a new event
      temporary_event = std::make_unique<DiffuseReactEvent>(world);
      diffuse_react_event = temporary_event.get();
    }

    MoleculeIdsVector product_ids;
    diffuse_react_event->outcome_unimolecular(p, m1, time / world->config.time_unit, rxn_class, index, &product_ids);

    res.insert(res.begin(), product_ids.begin(), product_ids.end());
  }
  else {
    // TODO
    release_assert(false);
  }

  return res;
}


void Model::add_vertex_move(
    std::shared_ptr<GeometryObject> object, const int vertex_index, const std::vector<double> displacement
) {
  // - currently, it is not expected that the user will have access to the scheduled vertex moves
  // - later we can use the object id to determine the partition

  object->check_is_initialized();

  // a RuntimeError for an index below 0 or not below the object's vertex count
  const vertex_index_t partition_vertex_index = object->get_partition_vertex_index(vertex_index);

  if (displacement.size() != 3) {
    throw ValueError(S("Argument ") + NAME_DISPLACEMENT + " must be a list of exactly three floats.");
  }
  Vec3 disp_vec = Vec3(displacement);

  vertex_moves.push_back(
      VertexMoveInfo(
          PARTITION_ID_INITIAL,
          object->geometry_object_id,
          partition_vertex_index,
          disp_vec * Vec3(world->config.rcp_length_unit) // convert to internal units
      )
  );
}


void Model::update_api_vertex_position_using_vertex_move(
    const VertexMoveInfo& move_info) {

  Partition& p = world->get_partition(PARTITION_ID_INITIAL);


  // get the new vertex coordinates
  assert(move_info.partition_id == PARTITION_ID_INITIAL);
  const Vec3& pos = p.get_geometry_vertex(move_info.vertex_index);

  // API object whose vertex we need to update
  std::shared_ptr<API::GeometryObject> obj =
      get_geometry_object_with_id(move_info.geometry_object_id);

  // API object's vertex index
  int obj_vertex_index = obj->get_object_vertex_index(move_info.vertex_index);

  Vec3 pos_um = pos * Vec3(world->config.length_unit);
  auto& pos_to_update = obj->vertex_list[obj_vertex_index];
  pos_to_update[0] = pos_um.x;
  pos_to_update[1] = pos_um.y;
  pos_to_update[2] = pos_um.z;
}


std::vector<std::shared_ptr<WallWallHitInfo>> Model::apply_vertex_moves(
    const bool collect_wall_wall_hits,
    const bool randomize_order) {
  error_if_not_initialized(NAME_APPLY_VERTEX_MOVES);

  // run the actual vertex update
  std::set<GeometryObjectWallUnorderedPair> colliding_walls;
  Partition& p = world->get_partition(PARTITION_ID_INITIAL);

  // may update vertex_move displacements due to collisions
  vector<VertexMoveInfo*> vertex_moves_due_to_paired_molecules;
  p.apply_vertex_moves(
      randomize_order, vertex_moves,
      colliding_walls, vertex_moves_due_to_paired_molecules);

  std::vector<std::shared_ptr<WallWallHitInfo>> res;

  // convert information on processed hits
  if (collect_wall_wall_hits) {
    for (const auto& wall_pair: colliding_walls) {
      auto obj1 = get_geometry_object_with_id(wall_pair.geometry_object_id1);
      int obj_wall_index1 = obj1->get_object_wall_index(wall_pair.wall_index1);
      auto obj2 = get_geometry_object_with_id(wall_pair.geometry_object_id2);
      int obj_wall_index2 = obj2->get_object_wall_index(wall_pair.wall_index2);

      auto pair = make_shared<WallWallHitInfo>(DefaultCtorArgType());
      pair->wall1 = get_wall(obj1, obj_wall_index1);
      pair->wall2 = get_wall(obj2, obj_wall_index2);

      res.push_back(pair);
    }
  }

  // also update the API copy of the geometry
  for (const VertexMoveInfo& move_info: vertex_moves) {
    update_api_vertex_position_using_vertex_move(move_info);
  }

  // also take into account the vertices moved due to paired molecules
  for (VertexMoveInfo* move_info: vertex_moves_due_to_paired_molecules) {
    update_api_vertex_position_using_vertex_move(*move_info);
    delete move_info;
  }

  // we processed all the moves
  vertex_moves.clear();

  return res;
}


void Model::pair_molecules(const int id1, const int id2) {
  error_if_not_initialized(NAME_PAIR_MOLECULES);
  Partition& p = world->get_partition(PARTITION_ID_INITIAL);

  string res = p.pair_molecules(id1, id2);
  if (res != "") {
    throw RuntimeError(res);
  }
}


void Model::unpair_molecules(const int id1, const int id2) {
  error_if_not_initialized(NAME_UNPAIR_MOLECULES);
  Partition& p = world->get_partition(PARTITION_ID_INITIAL);

  string res = p.unpair_molecules(id1, id2);
  if (res != "") {
    throw RuntimeError(res);
  }
}


int Model::get_paired_molecule(const int id) {
  error_if_not_initialized(NAME_GET_PAIRED_MOLECULE);
  Partition& p = world->get_partition(PARTITION_ID_INITIAL);

  molecule_id_t res = p.get_paired_molecule(id);
  if (res == MOLECULE_ID_INVALID) {
    return ID_INVALID;
  }
  else {
    return res;
  }
}


std::map<uint, uint> Model::get_paired_molecules() {
  error_if_not_initialized(NAME_GET_PAIRED_MOLECULES);
  Partition& p = world->get_partition(PARTITION_ID_INITIAL);

  return p.get_paired_molecules();
}


void Model::register_mol_wall_hit_callback(
    const std::function<void(std::shared_ptr<MolWallHitInfo>, py::object)> function,
    py::object context,
    std::shared_ptr<GeometryObject> object,
    std::shared_ptr<Species> species
) {
  if (!initialized) {
    throw RuntimeError("Model must be initialized before registering callbacks.");
  }

  geometry_object_id_t geometry_object_id = GEOMETRY_OBJECT_ID_INVALID;
  if (is_set(object)) {
    if (object->geometry_object_id == GEOMETRY_OBJECT_ID_INVALID) {
      throw RuntimeError("Geometry object " + object->name + " is not present in model.");
    }
    geometry_object_id = object->geometry_object_id;
  }

  species_id_t species_id = SPECIES_ID_INVALID;
  if (is_set(species)) {
    if (species->species_id == SPECIES_ID_INVALID) {
      throw RuntimeError("Species object " + object->name + " is not present in model.");
    }
    species_id = species->species_id;
  }

  callbacks.register_mol_wall_hit_callback(function, context, geometry_object_id, species_id);
}


void Model::register_reaction_callback(
    const std::function<py::object(std::shared_ptr<ReactionInfo>, py::object)> function,
    py::object context,
    std::shared_ptr<ReactionRule> reaction_rule
) {
  if (!initialized) {
    throw RuntimeError("Model must be initialized before registering callbacks.");
  }

  if (reaction_rule->is_reversible()) {
    throw RuntimeError(S("Reaction callback cannot be registered for reversible reactions. ") +
        "Split the reaction rule's forward and reverese direction into separate " +
        NAME_REACTION_RULE + " objects.");
  }

  BNG::rxn_rule_id_t rxn_id = reaction_rule->fwd_rxn_rule_id;
  if (rxn_id == BNG::RXN_RULE_ID_INVALID) {
    throw RuntimeError(S(NAME_REACTION_RULE) + reaction_rule->name + " with its BNGL representation " +
        reaction_rule->to_bngl_str() + " is not present in model.");
  }

  callbacks.register_rxn_callback(function, context, rxn_id);
}


void Model::register_checkpoint_callback(
    const std::function<void(std::shared_ptr<CheckpointInfo>, py::object)> function,
    py::object context
) {
  // unlike the other callbacks also before initialize(): it uses no ids
  callbacks.register_checkpoint_callback(function, context);
}


void Model::load_bngl(
    const std::string& file_name,
    const std::string& observables_path_or_file,
    std::shared_ptr<Region> default_release_region,
    const std::map<std::string, double>& parameter_overrides,
    const CountOutputFormat observables_output_format) {

  BNG::BNGData bng_data;

  int num_errors = BNG::parse_bngl_file(file_name, bng_data, parameter_overrides);
  if (num_errors != 0) {
    throw RuntimeError("Could not parse BNGL file " + file_name + ".");
  }

  // now convert everything we parsed into the API classes so that the user can
  // inspect or manipulate it if needed
  convert_bng_data_to_subsystem_data(bng_data);

  // needs subsystem data created in the last step
  convert_bng_data_to_instantiation(bng_data, default_release_region);

  convert_bng_data_to_observables_data(
      bng_data,
      get_count_output_format(observables_output_format, observables_path_or_file),
      observables_path_or_file);
}


void Model::export_to_bngl(const std::string& file_name,
    const BNGSimulationMethod simulation_method) {
  if (!initialized) {
    throw RuntimeError("Model must be initialized for BNGL export.");
  }

  if (simulation_method != BNGSimulationMethod::NONE &&
      simulation_method != BNGSimulationMethod::ODE &&
      simulation_method != BNGSimulationMethod::SSA &&
      simulation_method != BNGSimulationMethod::PLA &&
      simulation_method != BNGSimulationMethod::NF) {
    throw ValueError(S("Invalid ") + NAME_SIMULATION_METHOD + " argument value.");
  }

  MCell::BNGLExporter bngl_exporter;
  string err_msg = bngl_exporter.export_to_bngl(world, file_name, simulation_method);

  if (err_msg != "") {
    throw RuntimeError("BNGL export failed: " + err_msg);
  }
}


// for the checkpoint event, saved into custom_dir when set; method_name is the
// Model method that asks for it, and trigger tells it to the functions registered
// with register_checkpoint_callback
static CheckpointSaveEventContext create_checkpoint_save_event_context(
    Model* model, World* world, const std::string& custom_dir, const char* method_name,
    const CheckpointTrigger trigger) {

  CheckpointSaveEventContext ctx;
  ctx.model = model;
  ctx.method_name = method_name;
  ctx.trigger = trigger;

  if (is_set(custom_dir)) {
    ctx.dir_prefix = custom_dir;
    ctx.append_it_to_dir = false;
  }
  else {
    ctx.dir_prefix = world->config.get_default_checkpoint_dir_prefix();
    ctx.append_it_to_dir = true;
  }
  return ctx;
}


void Model::save_checkpoint(const std::string& custom_dir) {
  if (!initialized) {
    throw RuntimeError(S("Model must be initialized for ") + NAME_SAVE_CHECKPOINT + ".");
  }
  error_if_iteration_half_done(NAME_SAVE_CHECKPOINT);
  if (callbacks.is_checkpoint_callback_running_on_this_thread()) {
    throw RuntimeError(S(NAME_CLASS_MODEL) + "." + NAME_SAVE_CHECKPOINT + "() cannot be called from " +
        "a function registered with " + NAME_CLASS_MODEL + "." + NAME_REGISTER_CHECKPOINT_CALLBACK + ".");
  }
  if (is_set(custom_dir)) {
    check_checkpoint_custom_dir(custom_dir, NAME_SAVE_CHECKPOINT);
  }
  warn_about_callbacks_not_registered_again();

  if (iterations_running || callbacks.is_checkpoint_callback_running()) {
    // during an iteration, from a callback or from another thread: the simulation is in
    // the middle of an iteration, so the checkpoint is saved at the start of the next one;
    // the same from another thread while a function registered with
    // register_checkpoint_callback runs, so that a save never runs into another one
    world->schedule_checkpoint_event_at_next_iteration_start(
        create_checkpoint_save_event_context(
            this, world, custom_dir, NAME_SAVE_CHECKPOINT, CheckpointTrigger::SAVE_CHECKPOINT));
    return;
  }

  // prepare output directory name
  string dir;
  if (is_set(custom_dir)) {
    dir = custom_dir;
  }
  else {
    // TODO: move the VizOutputEvent::iterations_to_string to api_utils
    dir =
        world->config.get_default_checkpoint_dir_prefix() +
        VizOutputEvent::iterations_to_string(world->stats.get_current_iteration(), config.total_iterations) +
        BNG::PATH_SEPARATOR;
  }

  world->flush_and_sync_buffers();
  save_checkpoint_into(
      this, dir, is_set(custom_dir) ? NAME_SAVE_CHECKPOINT : nullptr,
      {CheckpointTrigger::SAVE_CHECKPOINT}, true);
}


// can be called asynchronously at any point of simulation, only single-threaded
// cannot be called from signal handlers
void Model::schedule_checkpoint(
    const uint64_t iteration,
    const bool continue_simulation,
    const std::string& custom_dir) {

  // checked first because world is null before initialization;
  // 'initialized' uses a simple type, therefore writes are atomic
  if (!initialized) {
    throw RuntimeError(S("Method ") + NAME_SCHEDULE_CHECKPOINT + " cannot be called before model initialization.");
  }
  error_if_iteration_half_done(NAME_SCHEDULE_CHECKPOINT);

  // NOTE: accessing current iteration value asynchronously,
  // it is a 64-bit integer so write is done atomically with a single instruction
  uint64_t current_it = world->stats.get_current_iteration();
  if (iteration != 0 && iteration < current_it) {
    throw RuntimeError(S("Method ") + NAME_SCHEDULE_CHECKPOINT + " - cannot schedule checkpoint to the past.");
  }

  // a function that asked again and again for the checkpoints that are being saved
  // would keep them from ending (another thread's requests join them, see the docs)
  if (callbacks.is_checkpoint_callback_running_on_this_thread() &&
      iteration == callbacks.get_running_checkpoint_callback_iteration()) {
    throw RuntimeError(S(NAME_CLASS_MODEL) + "." + NAME_SCHEDULE_CHECKPOINT + "() cannot ask for iteration " +
        std::to_string(iteration) + " from a function registered with " + NAME_CLASS_MODEL + "." +
        NAME_REGISTER_CHECKPOINT_CALLBACK + ", because the checkpoints of iteration " +
        std::to_string(iteration) + " are being saved. Ask for a later iteration.");
  }

  if (is_set(custom_dir)) {
    check_checkpoint_custom_dir(custom_dir, NAME_SCHEDULE_CHECKPOINT);
  }

  // prepare context for callback
  CheckpointSaveEventContext ctx = create_checkpoint_save_event_context(
      this, world, custom_dir, NAME_SCHEDULE_CHECKPOINT, CheckpointTrigger::SCHEDULE_CHECKPOINT);
  ctx.requested_iteration = iteration;

  world->schedule_checkpoint_event(iteration, continue_simulation, ctx);
}


// the default folder is named for this run's seed, which another seed changes;
// the trigger tells the method that made a request, which the save names when it
// refuses its custom_dir
void Model::schedule_checkpoint_requests_not_saved_yet(const CheckpointState& state) {
  for (const CheckpointPendingRequest& request: state.pending_requests) {
    const CheckpointTrigger trigger = static_cast<CheckpointTrigger>(request.trigger);
    const char* method_name = nullptr;
    if (trigger == CheckpointTrigger::SAVE_CHECKPOINT) {
      method_name = NAME_SAVE_CHECKPOINT;
    }
    else if (trigger == CheckpointTrigger::SCHEDULE_CHECKPOINT) {
      method_name = NAME_SCHEDULE_CHECKPOINT;
    }
    CheckpointSaveEventContext ctx = create_checkpoint_save_event_context(
        this, world, request.has_custom_dir ? request.custom_dir : STR_UNSET, method_name, trigger);
    ctx.requested_iteration = request.requested_iteration;
    world->schedule_checkpoint_event_not_saved_yet(request.iteration, request.continue_simulation, ctx);
  }
}


// refuses a checkpoint whose Python files were changed or removed after the
// save; simulation_state.bin holds their sizes and XXH64 checksums (DESIGN
// §3.3, decided 2026-12-02)
static void check_checkpoint_python_files(const std::string& dir, const CheckpointState& state) {
  namespace fs = std::filesystem;
  std::vector<std::string> changed;
  for (const CheckpointFileChecksum& fc: state.file_checksums) {
    const fs::path path = fs::path(dir) / fc.name;
    std::error_code ec;
    if (!fs::is_regular_file(path, ec)) {
      changed.push_back(fc.name + " (missing)");
      continue;
    }
    uint64_t size = 0;
    const uint64_t hash = xxh64_of_file(path.string(), size);
    if (size != fc.size || hash != fc.xxh64) {
      changed.push_back(fc.name);
    }
  }
  if (changed.empty()) {
    return;
  }
  std::sort(changed.begin(), changed.end());
  std::string changed_files;
  for (const std::string& name: changed) {
    changed_files += (changed_files.empty() ? "" : ", ") + name;
  }
  throw RuntimeError(
      S("Checkpoint ") + dir + " was modified after it was saved, changed files: " + changed_files + ". " +
      "A modified checkpoint cannot be resumed, undo the edits. " +
      "Any change to the resumed model must be made in " + CUSTOMIZATION + PY_EXT +
      ", through " + CUSTOM_RESUME_AND_RUN + ".");
}


void Model::load_checkpoint(const std::string& dir) {
  if (initialized) {
    throw RuntimeError(S(NAME_CLASS_MODEL) + "." + NAME_LOAD_CHECKPOINT +
        "() cannot be called after model is initialized.");
  }
  if (checkpoint_loaded) {
    throw RuntimeError(S(NAME_CLASS_MODEL) + "." + NAME_LOAD_CHECKPOINT + "() can be called only once.");
  }

  namespace fs = std::filesystem;
  const fs::path dir_path(dir);
  const fs::path state_file = dir_path / (S(SIMULATION_STATE) + BIN_EXT);
  std::error_code ec;
  if (!fs::is_regular_file(state_file, ec)) {
    if (fs::is_regular_file(dir_path / (S(SIMULATION_STATE) + PY_EXT), ec)) {
      throw RuntimeError(S("Checkpoint ") + dir + " was saved in the older format, without " +
          SIMULATION_STATE + BIN_EXT + ". Resume it by running its own " + MODEL + PY_EXT + ".");
    }
    throw RuntimeError(S("Directory ") + dir + " is not a checkpoint, it has no " +
        SIMULATION_STATE + BIN_EXT + ".");
  }

  // reads the header and the tables; initialize() reads the molecules
  std::shared_ptr<CheckpointStateReader> reader = make_shared<CheckpointStateReader>(state_file.string());
  const CheckpointState& state = reader->get_state();
  // the state file's own checksum, then those of the Python files that it holds
  // (decision 7A of 2026-12-09)
  reader->check_trailer();
  check_checkpoint_python_files(dir, state);

  if (state.vertices_moved) {
    throw RuntimeError(S("Checkpoint ") + dir + " cannot be resumed, vertices of its geometry were " +
        "moved during the run, and checkpoints do not save moved geometry.");
  }

  config.initial_iteration = state.iteration;
  config.initial_time = state.time;

  checkpoint_state = reader;
  checkpoint_dir = dir;
  checkpoint_loaded = true;

  saved_callback_numbers.compared = false;
  saved_callback_numbers.rxn_callbacks = state.num_rxn_callbacks;
  saved_callback_numbers.mol_wall_hit_callbacks = state.num_mol_wall_hit_callbacks;
  saved_callback_numbers.checkpoint_callbacks = state.num_checkpoint_callbacks;

  // before the marks, which then mark the list's molecule types that the species use
  link_species_to_listed_elementary_molecule_types();
  record_model_at_load_checkpoint();
  mark_objects_kept_from_checkpoint();
}


// the species that a release site or a visualization output names, one per line,
// as they define species when the converter converts them
static std::string get_species_names(const ReleaseSite& rs) {
  std::string res;
  if (is_set(rs.molecule_list)) {
    for (const std::shared_ptr<MoleculeReleaseInfo>& item: rs.molecule_list) {
      res += ((item && item->complex) ? item->complex->to_bngl_str() : "") + "\n";
    }
  }
  else if (is_set(rs.complex)) {
    res = rs.complex->to_bngl_str() + "\n";
  }
  return res;
}


static std::string get_species_names(const VizOutput& v) {
  std::string res;
  for (const std::shared_ptr<Species>& s: v.species_list) {
    res += (s ? s->to_bngl_str() : "") + "\n";
  }
  return res;
}


namespace {

// the XXH64 checksum of what a resumed model keeps (decision 3A of 2026-12-08);
// each list and string comes with its length, so that two different values
// cannot give the same bytes
class KeptValuesHash {
public:
  void add_size(const size_t size) {
    add_bytes(static_cast<uint64_t>(size));
  }
  void add_int(const int value) {
    add_bytes(static_cast<int64_t>(value));
  }
  void add_double(const double value) {
    add_bytes(value);
  }
  void add_string(const std::string& value) {
    add_size(value.size());
    hash.update(value.data(), value.size());
  }
  // with the orientation, which surface classes and reactions depend on
  void add_complex(const std::shared_ptr<Complex>& cplx) {
    add_string(cplx ? cplx->to_bngl_str_w_custom_orientation(true) : "");
  }
  void add_surface_class_name(const std::shared_ptr<SurfaceClass>& sc) {
    add_string(sc ? sc->name : "");
  }
  void add_surface_property(const std::shared_ptr<SurfaceProperty>& p) {
    add_size(p ? 1 : 0);
    if (p) {
      add_int(static_cast<int>(p->type));
      add_complex(p->affected_complex_pattern);
      add_double(p->concentration);
    }
  }
  void add_initial_surface_releases(const std::vector<std::shared_ptr<InitialSurfaceRelease>>& releases) {
    add_size(releases.size());
    for (const std::shared_ptr<InitialSurfaceRelease>& r: releases) {
      add_size(r ? 1 : 0);
      if (r) {
        add_complex(r->complex);
        add_int(r->number_to_release);
        add_double(r->density);
      }
    }
  }
  uint64_t digest() const {
    return hash.digest();
  }

private:
  template<typename T>
  void add_bytes(const T value) {
    hash.update(&value, sizeof(value));
  }

  Xxh64 hash;
};


// the vertices, the walls and the regions, and the initial surface releases of
// the object and of its regions, which a list's append() adds without a setter
// (decision 4A of the third round of 2026-12-08)
uint64_t get_geometry_checksum(const std::shared_ptr<GeometryObject>& o) {
  KeptValuesHash hash;
  if (!o) {
    return hash.digest();
  }
  hash.add_size(o->vertex_list.size());
  for (const std::vector<double>& vertex: o->vertex_list) {
    hash.add_size(vertex.size());
    for (const double coordinate: vertex) {
      hash.add_double(coordinate);
    }
  }
  hash.add_size(o->wall_list.size());
  for (const std::vector<int>& wall: o->wall_list) {
    hash.add_size(wall.size());
    for (const int vertex_index: wall) {
      hash.add_int(vertex_index);
    }
  }
  hash.add_size(o->surface_regions.size());
  for (const std::shared_ptr<SurfaceRegion>& region: o->surface_regions) {
    hash.add_string(region ? region->name : "");
    if (region) {
      hash.add_size(region->wall_indices.size());
      for (const int wall_index: region->wall_indices) {
        hash.add_int(wall_index);
      }
      hash.add_surface_class_name(region->surface_class);
      hash.add_initial_surface_releases(region->initial_surface_releases);
    }
  }
  hash.add_initial_surface_releases(o->initial_surface_releases);
  return hash.digest();
}


uint64_t get_surface_class_checksum(const std::shared_ptr<SurfaceClass>& sc) {
  KeptValuesHash hash;
  if (!sc) {
    return hash.digest();
  }
  hash.add_string(sc->name);
  hash.add_surface_property(sc);
  hash.add_size(sc->properties.size());
  for (const std::shared_ptr<SurfaceProperty>& p: sc->properties) {
    hash.add_surface_property(p);
  }
  return hash.digest();
}


uint64_t get_reactants_checksum(const std::shared_ptr<ReactionRule>& r) {
  KeptValuesHash hash;
  if (!r) {
    return hash.digest();
  }
  hash.add_size(r->reactants.size());
  for (const std::shared_ptr<Complex>& reactant: r->reactants) {
    hash.add_complex(reactant);
  }
  return hash.digest();
}

} // namespace


void Model::record_model_at_load_checkpoint() {
  checkpoint_record.reaction_rules = reaction_rules;
  checkpoint_record.species.insert(species.begin(), species.end());
  for (const std::shared_ptr<ReleaseSite>& rs: release_sites) {
    checkpoint_record.release_sites[rs] = get_species_names(*rs);
  }
  const int checkpoint_seed = static_cast<int>(checkpoint_state->get_state().seed);
  for (const std::shared_ptr<VizOutput>& v: viz_outputs) {
    checkpoint_record.viz_outputs[v] = get_species_names(*v);
    checkpoint_record.viz_prefixes.insert(
        is_set(v->output_files_prefix) ? v->output_files_prefix : get_default_viz_output_files_prefix(checkpoint_seed));
  }

  for (const std::shared_ptr<GeometryObject>& o: geometry_objects) {
    checkpoint_record.geometry_checksums.emplace_back(o ? o->name : "", get_geometry_checksum(o));
  }
  for (const std::shared_ptr<SurfaceClass>& sc: surface_classes) {
    checkpoint_record.surface_class_checksums.emplace_back(sc ? sc->name : "", get_surface_class_checksum(sc));
  }
  for (const std::shared_ptr<ReactionRule>& r: reaction_rules) {
    checkpoint_record.reactants_checksums.push_back(get_reactants_checksum(r));
  }
}


// marks what a resumed model keeps, so that the setters refuse changing it until
// initialize() (decision 1A of 2026-12-08): kept_from_checkpoint on the objects
// whose every value is kept, in_loaded_checkpoint on those whose hand-written
// setters refuse only some values
void Model::mark_objects_kept_from_checkpoint() {
  std::vector<std::shared_ptr<BaseDataClass>>& marked = checkpoint_record.marked_objects;
  const auto keep = [&marked](const std::shared_ptr<BaseDataClass>& o) {
    if (o) {
      o->kept_from_checkpoint = true;
      marked.push_back(o);
    }
  };
  const auto mark_in_loaded = [&marked](const std::shared_ptr<BaseDataClass>& o) {
    if (o) {
      o->in_loaded_checkpoint = true;
      marked.push_back(o);
    }
  };

  // the time step and the surface grid density
  config.in_loaded_checkpoint = true;

  // species names: the species, their molecule types with the component types,
  // and their molecules with the components
  const auto mark_molecule_type = [&](const std::shared_ptr<ElementaryMoleculeType>& mt) {
    mark_in_loaded(mt);
    if (mt) {
      for (const std::shared_ptr<ComponentType>& ct: mt->components) {
        keep(ct);
      }
    }
  };
  for (const std::shared_ptr<ElementaryMoleculeType>& mt: elementary_molecule_types) {
    mark_molecule_type(mt);
  }
  for (const std::shared_ptr<Species>& s: species) {
    mark_in_loaded(s);
    if (!s) {
      continue;
    }
    for (const std::shared_ptr<ElementaryMolecule>& em: s->elementary_molecules) {
      keep(em);
      if (!em) {
        continue;
      }
      mark_molecule_type(em->elementary_molecule_type);
      for (const std::shared_ptr<Component>& c: em->components) {
        keep(c);
        if (c) {
          keep(c->component_type);
        }
      }
    }
  }

  // the reactants and the reversibility of the checkpoint's rules
  for (const std::shared_ptr<ReactionRule>& r: reaction_rules) {
    mark_in_loaded(r);
  }

  // surface classes with their properties, also those that only the geometry names
  const auto keep_surface_class = [&](const std::shared_ptr<SurfaceClass>& sc) {
    keep(sc);
    if (sc) {
      for (const std::shared_ptr<SurfaceProperty>& p: sc->properties) {
        keep(p);
      }
    }
  };
  for (const std::shared_ptr<SurfaceClass>& sc: surface_classes) {
    keep_surface_class(sc);
  }

  // geometry, with the regions, and the surface classes, initial surface
  // releases and colors of the objects and regions
  const auto keep_surface_parts = [&](const auto& o) {
    keep_surface_class(o->surface_class);
    keep(o->initial_color);
    for (const std::shared_ptr<InitialSurfaceRelease>& isr: o->initial_surface_releases) {
      keep(isr);
    }
  };
  for (const std::shared_ptr<GeometryObject>& o: geometry_objects) {
    keep(o);
    if (!o) {
      continue;
    }
    keep_surface_parts(o);
    for (const std::shared_ptr<SurfaceRegion>& region: o->surface_regions) {
      keep(region);
      if (region) {
        keep_surface_parts(region);
      }
    }
  }
}


void Model::clear_checkpoint_marks() {
  config.in_loaded_checkpoint = false;
  for (const std::shared_ptr<BaseDataClass>& o: checkpoint_record.marked_objects) {
    o->kept_from_checkpoint = false;
    o->in_loaded_checkpoint = false;
  }
  checkpoint_record.marked_objects.clear();
}


bool Model::is_checkpoint_species(const std::shared_ptr<Species>& s) const {
  return checkpoint_record.species.count(s) != 0;
}


bool Model::is_checkpoint_reaction_rule(const std::shared_ptr<ReactionRule>& r) const {
  return std::find(checkpoint_record.reaction_rules.begin(), checkpoint_record.reaction_rules.end(), r) !=
      checkpoint_record.reaction_rules.end();
}


bool Model::is_unchanged_checkpoint_release_site(const std::shared_ptr<ReleaseSite>& rs) const {
  auto it = checkpoint_record.release_sites.find(rs);
  return it != checkpoint_record.release_sites.end() && it->second == get_species_names(*rs);
}


bool Model::is_checkpoint_viz_output(const std::shared_ptr<VizOutput>& v) const {
  return checkpoint_record.viz_outputs.count(v) != 0;
}


bool Model::is_checkpoint_viz_prefix(const std::string& prefix) const {
  return checkpoint_record.viz_prefixes.count(prefix) != 0;
}


bool Model::is_unchanged_checkpoint_viz_output(const std::shared_ptr<VizOutput>& v) const {
  auto it = checkpoint_record.viz_outputs.find(v);
  return it != checkpoint_record.viz_outputs.end() && it->second == get_species_names(*v);
}


// the rule as messages name it
static std::string get_rule_description(const ReactionRule& r) {
  return S(NAME_CLASS_REACTION_RULE) + " " + (is_set(r.name) ? r.name : r.to_bngl_str());
}


// the BNG rules of the checkpoint's rules keep the numbers they had in the run
// that saved it: the restore finds variable rates by them, and the order of
// a reaction class's pathways follows them
void Model::check_reaction_rules_for_resume() const {
  const std::vector<std::shared_ptr<ReactionRule>>& saved = checkpoint_record.reaction_rules;
  for (size_t i = 0; i < saved.size(); i++) {
    if (i < reaction_rules.size() && reaction_rules[i] == saved[i]) {
      continue;
    }
    const bool still_there =
        std::find(reaction_rules.begin(), reaction_rules.end(), saved[i]) != reaction_rules.end();
    throw RuntimeError(get_rule_description(*saved[i]) + ", which the model had at " +
        NAME_CLASS_MODEL + "." + NAME_LOAD_CHECKPOINT + "(), was " +
        (still_there ? "moved" : "removed or replaced") + ". A resumed model keeps the " +
        "checkpoint's reaction rules in their order, and new rules come after them. " +
        "To switch a reaction off, set its rate to 0.");
  }

  // the converter builds the checkpoint's rules with the rates they were created
  // with, see convert_rxns; rev_rate set before load_checkpoint() to make a rule
  // reversible or irreversible, which only a script that builds the model itself
  // can do, would add no reverse reaction or keep one (decision 3A of the third
  // round of 2026-12-08)
  for (const std::shared_ptr<ReactionRule>& r: saved) {
    const bool reversible = is_set(r->rev_rate);
    if (is_set(r->get_rev_rate_before_sets()) != reversible) {
      throw RuntimeError(get_rule_description(*r) + " was made " + (reversible ? "reversible" : "irreversible") +
          " after it was created. A resumed model builds the checkpoint's reaction rules with the rates " +
          "they were created with, as the checkpoint's files create them. Create it " +
          (reversible ? "with" : "without") + " its reverse rate.");
    }
  }
}


// edits in place call no setter (decision 3A of 2026-12-08); a different number of
// geometry objects or surface classes is refused by the restore, and the
// checkpoint's rules are in their places, see check_reaction_rules_for_resume
void Model::check_kept_values_for_resume() const {
  const std::string changed_after_load =
      S(" changed after ") + NAME_CLASS_MODEL + "." + NAME_LOAD_CHECKPOINT + "(). ";

  const std::vector<std::pair<std::string, uint64_t>>& geometry = checkpoint_record.geometry_checksums;
  for (size_t i = 0; i < geometry.size() && i < geometry_objects.size(); i++) {
    if (get_geometry_checksum(geometry_objects[i]) != geometry[i].second) {
      throw RuntimeError(S("The geometry of ") + NAME_CLASS_GEOMETRY_OBJECT + " " + geometry[i].first +
          " was" + changed_after_load + MSG_RESUMED_MODEL_KEEPS);
    }
  }

  const std::vector<std::pair<std::string, uint64_t>>& classes = checkpoint_record.surface_class_checksums;
  for (size_t i = 0; i < classes.size() && i < surface_classes.size(); i++) {
    if (get_surface_class_checksum(surface_classes[i]) != classes[i].second) {
      throw RuntimeError(S("The definition of ") + NAME_CLASS_SURFACE_CLASS + " " + classes[i].first +
          " was" + changed_after_load + MSG_RESUMED_MODEL_KEEPS);
    }
  }

  const std::vector<uint64_t>& reactants = checkpoint_record.reactants_checksums;
  for (size_t i = 0; i < reactants.size() && i < reaction_rules.size(); i++) {
    if (get_reactants_checksum(reaction_rules[i]) != reactants[i]) {
      throw RuntimeError(S("The reactants of ") + get_rule_description(*reaction_rules[i]) +
          " were" + changed_after_load +
          "To change a reaction of a resumed model, set its rate to 0 and add a new rule.");
    }
  }
}


// overrides from derived classes Subsystem, Instantiation, and Observables,
// in .cpp because implementation in .h file would need too many headers to be included
void Model::add_species(std::shared_ptr<Species> s) {
  error_if_initialized(NAME_CLASS_SPECIES);
  Subsystem::add_species(s);
}

void Model::add_reaction_rule(std::shared_ptr<ReactionRule> r) {
  error_if_initialized(NAME_CLASS_REACTION_RULE);
  Subsystem::add_reaction_rule(r);
}

void Model::add_surface_class(std::shared_ptr<SurfaceClass> sc) {
  error_if_initialized(NAME_CLASS_SURFACE_CLASS);
  error_if_checkpoint_loaded(NAME_CLASS_SURFACE_CLASS);
  Subsystem::add_surface_class(sc);
}

void Model::add_elementary_molecule_type(std::shared_ptr<ElementaryMoleculeType> mt) {
  error_if_initialized(NAME_CLASS_ELEMENTARY_MOLECULE_TYPE);
  Subsystem::add_elementary_molecule_type(mt);
}

void Model::add_release_site(std::shared_ptr<ReleaseSite> s) {
  error_if_initialized(NAME_CLASS_RELEASE_SITE);
  Instantiation::add_release_site(s);
}

void Model::add_geometry_object(std::shared_ptr<GeometryObject> o) {
  error_if_initialized(NAME_CLASS_GEOMETRY_OBJECT);
  error_if_checkpoint_loaded(NAME_CLASS_GEOMETRY_OBJECT);
  Instantiation::add_geometry_object(o);
}

void Model::add_viz_output(std::shared_ptr<VizOutput> viz_output) {
  error_if_initialized(NAME_CLASS_VIZ_OUTPUT);
  Observables::add_viz_output(viz_output);
};

void Model::add_count(std::shared_ptr<Count> count) {
  error_if_initialized(NAME_CLASS_OBSERVABLES);
  Observables::add_count(count);
};


std::shared_ptr<GeometryObject> Model::get_geometry_object_with_id(const geometry_object_id_t id) {

  // map for caching
  auto it = geometry_object_id_to_obj_cache.find(id);
  if (it != geometry_object_id_to_obj_cache.end()) {
    return it->second;
  }

  for (auto o: geometry_objects) {
    if (o->geometry_object_id == id) {
      geometry_object_id_to_obj_cache[o->geometry_object_id] = o;
      return o;
    }
  }
  return std::shared_ptr<GeometryObject>(nullptr);
}


std::shared_ptr<ReactionRule> Model::get_reaction_rule_with_fwd_id(const BNG::rxn_rule_id_t id) {
  // not very efficient, we may need some caching/map later
  for (auto r: reaction_rules) {
    if (r->fwd_rxn_rule_id == id) {
      return r;
    }
  }
  return std::shared_ptr<ReactionRule>(nullptr);
}

void Model::dump() const {
  cout << to_str();
}

}
}

