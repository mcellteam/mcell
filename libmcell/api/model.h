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

#ifndef API_MODEL_H
#define API_MODEL_H

#include "generated/gen_model.h"
#include "api/api_common.h"
#include "api/globals.h"
#include "api/subsystem.h"
#include "api/instantiation.h"
#include "api/observables.h"
#include "api/api_config.h"
#include "api/warnings.h"
#include "api/notifications.h"
#include "api/shared_structs.h"
#include "api/callbacks.h"
#include "api/introspection.h"
#include "api/geometry_object.h"

namespace MCell {

class World;
class CheckpointStateReader;
struct CheckpointState;

namespace API {

class MolWallHitInfo;
class WallWallHitInfo;

class Model: public GenModel {
public:

  Model() : initialized(false), world(nullptr), callbacks(this) {
  }
  Model(DefaultCtorArgType) : initialized(false), world(nullptr), callbacks(this) {
  }
  virtual ~Model();

  // from generated template
  void initialize(const bool print_copyright = true) override;
  uint64_t run_iterations(const double iterations) override;
  void end_simulation(const bool print_final_report = true) override;

  void add_subsystem(std::shared_ptr<Subsystem> subsystem) override;
  void add_instantiation(std::shared_ptr<Instantiation> instantiation) override;
  void add_observables(std::shared_ptr<Observables> observables) override;

  void dump_internal_state(const bool with_geometry = false) override;

  void export_data_model(const std::string& file = STR_UNSET) override {
    export_data_model_viz_or_full(file, false, NAME_EXPORT_DATA_MODEL);
  }
  void export_viz_data_model(const std::string& file = STR_UNSET) override {
    export_data_model_viz_or_full(file, true, NAME_EXPORT_VIZ_DATA_MODEL);
  }
  void export_geometry(const std::string& output_files_prefix = STR_UNSET) override;

  void release_molecules(std::shared_ptr<ReleaseSite> release_site) override;

  std::vector<int> run_reaction(
      std::shared_ptr<ReactionRule> reaction_rule,
      const std::vector<int> reactant_ids,
      const double time) override;

  void add_vertex_move(
      std::shared_ptr<GeometryObject> object, const int vertex_index, const std::vector<double> displacement
  ) override;

  std::vector<std::shared_ptr<WallWallHitInfo>> apply_vertex_moves(
      const bool collect_wall_wall_hits = false,
      const bool randomize_order = true
  ) override;

  void pair_molecules(const int id1, const int id2) override;
  void unpair_molecules(const int id1, const int id2) override;
  int get_paired_molecule(const int id) override;
  std::map<uint, uint> get_paired_molecules() override;

  void register_mol_wall_hit_callback(
      const std::function<void(std::shared_ptr<MolWallHitInfo>, py::object)> function,
      py::object context,
      std::shared_ptr<GeometryObject> object = nullptr,
      std::shared_ptr<Species> species = nullptr
  ) override;

  void register_reaction_callback(
      const std::function<py::object(std::shared_ptr<ReactionInfo>, py::object)> function,
      py::object context,
      std::shared_ptr<ReactionRule> reaction_rule
  ) override;

  /// see Model.register_checkpoint_callback; accepted also before Model.initialize(),
  /// unlike the other callbacks
  void register_checkpoint_callback(
      const std::function<void(std::shared_ptr<CheckpointInfo>, py::object)> function,
      py::object context
  ) override;

  void load_bngl(
      const std::string& file_name,
      const std::string& observables_path_or_file = "",
      std::shared_ptr<Region> default_release_region = nullptr,
      const std::map<std::string, double>& parameter_overrides = std::map<std::string, double>(),
      const CountOutputFormat observables_output_format = CountOutputFormat::AUTOMATIC_FROM_EXTENSION
  ) override;

  void export_to_bngl(
      const std::string& file_name,
      const BNGSimulationMethod simulation_method = BNGSimulationMethod::NONE) override;

  void save_checkpoint(const std::string& custom_dir = STR_UNSET) override;

  void schedule_checkpoint(
      const uint64_t iteration = 0,
      const bool continue_simulation = false,
      const std::string& custom_dir = STR_UNSET) override;

  /// see Model.load_checkpoint; Model.initialize() then restores the checkpoint's state
  void load_checkpoint(const std::string& dir) override;

  /// the state file of the checkpoint that load_checkpoint loaded, until
  /// initialize() restores it; null otherwise
  std::shared_ptr<CheckpointStateReader> get_checkpoint_state() {
    return checkpoint_state;
  }

  // on a model that loaded a checkpoint: whether load_checkpoint found these
  // objects in the model, release sites and visualization outputs naming the
  // same species as then; the converter converts the others after the restore,
  // so that species added after load_checkpoint get IDs after the saved ones
  /// whether load_checkpoint found this species in the model
  bool is_checkpoint_species(const std::shared_ptr<Species>& s) const;
  /// whether load_checkpoint found this reaction rule in the model
  bool is_checkpoint_reaction_rule(const std::shared_ptr<ReactionRule>& r) const;
  /// whether load_checkpoint found this release site in the model, naming the same
  /// species as then
  bool is_unchanged_checkpoint_release_site(const std::shared_ptr<ReleaseSite>& rs) const;
  /// whether load_checkpoint found this visualization output in the model, naming the
  /// same species as then
  bool is_unchanged_checkpoint_viz_output(const std::shared_ptr<VizOutput>& v) const;
  /// whether load_checkpoint found this visualization output in the model
  bool is_checkpoint_viz_output(const std::shared_ptr<VizOutput>& v) const;
  /// whether the run that saved the checkpoint wrote frames with this prefix
  bool is_checkpoint_viz_prefix(const std::string& prefix) const;

  // overrides from derived classes Subsystem, Instantiation, and Observables
  void add_species(std::shared_ptr<Species> s) override;
  void add_reaction_rule(std::shared_ptr<ReactionRule> r) override;

  void add_surface_class(std::shared_ptr<SurfaceClass> sc) override;
  /// refused after Model.initialize()
  void add_elementary_molecule_type(std::shared_ptr<ElementaryMoleculeType> mt) override;
  void add_release_site(std::shared_ptr<ReleaseSite> s) override;
  void add_geometry_object(std::shared_ptr<GeometryObject> o) override;

  void add_viz_output(std::shared_ptr<VizOutput> viz_output) override;
  void add_count(std::shared_ptr<Count> count) override;

  // TODO: this belongs to Instantiation
  std::shared_ptr<GeometryObject> get_geometry_object_with_id(const geometry_object_id_t id);

  // TODO: this belongs to Subsystem
  std::shared_ptr<ReactionRule> get_reaction_rule_with_fwd_id(const BNG::rxn_rule_id_t id);

  bool is_initialized() const {
    return initialized;
  }

  void error_if_initialized(const char* what) {
    if (initialized) {
      throw RuntimeError(S("It is not possible to add ") + what + " after a model is initialized.");
    }
  }

  /// for what a resumed model keeps, from load_checkpoint() until initialize(),
  /// which refuses changes with its own messages
  void error_if_checkpoint_loaded(const char* what) const {
    if (checkpoint_loaded && !initialized) {
      throw RuntimeError(S("It is not possible to add ") + what + " after " +
          NAME_CLASS_MODEL + "." + NAME_LOAD_CHECKPOINT + "(). " + MSG_RESUMED_MODEL_KEEPS);
    }
  }

  /// refuses setting a value of Model from load_checkpoint() until initialize(); used
  /// by set_config, set_geometry_objects and set_surface_classes
  void error_if_checkpoint_loaded_value(const char* attr_name) const {
    if (checkpoint_loaded && !initialized) {
      throw RuntimeError(S("Value ") + attr_name + " of " + NAME_CLASS_MODEL + " cannot be set after " +
          NAME_CLASS_MODEL + "." + NAME_LOAD_CHECKPOINT + "(). " + MSG_RESUMED_MODEL_KEEPS);
    }
  }

  /// for the methods that use the simulation, which Model.initialize() creates;
  /// without this check they would dereference a null world
  void error_if_not_initialized(const char* method_name) const {
    if (!initialized) {
      throw RuntimeError(S("Model must be initialized before calling ") + method_name + ".");
    }
  }

  /// for the methods that run the simulation, which must wait while a checkpoint is
  /// being saved; called with the GIL held, from any thread
  void error_if_checkpoint_callback_running(const char* method_name) const {
    if (callbacks.is_checkpoint_callback_running()) {
      throw RuntimeError(S(NAME_CLASS_MODEL) + "." + method_name + "() cannot be called while a " +
          "function registered with " + NAME_CLASS_MODEL + "." + NAME_REGISTER_CHECKPOINT_CALLBACK + " runs.");
    }
  }

  /// for the methods that run the simulation or save it, after an error, such as one in a
  /// reaction callback, left an iteration half done; called from any thread
  void error_if_iteration_half_done(const char* method_name) const;

  /// a new Config would bypass the refusal of changes by the setters of Config
  void set_config(const Config& new_config_) override {
    if (initialized) {
      throw RuntimeError(S("Value ") + NAME_CONFIG + " of " + NAME_CLASS_MODEL +
          " cannot be set after model is initialized.");
    }
    error_if_checkpoint_loaded_value(NAME_CONFIG);
    GenModel::set_config(new_config_);
  }

  // as add_geometry_object and add_surface_class
  /// refused from Model.load_checkpoint() until Model.initialize()
  void set_geometry_objects(const std::vector<std::shared_ptr<GeometryObject>> new_geometry_objects_) override {
    error_if_checkpoint_loaded_value(NAME_GEOMETRY_OBJECTS);
    GenModel::set_geometry_objects(new_geometry_objects_);
  }

  /// refused from Model.load_checkpoint() until Model.initialize()
  void set_surface_classes(const std::vector<std::shared_ptr<SurfaceClass>> new_surface_classes_) override {
    error_if_checkpoint_loaded_value(NAME_SURFACE_CLASSES);
    GenModel::set_surface_classes(new_surface_classes_);
  }

  void dump() const;

  const World* get_world() const {
    return world;
  }
  World* get_world() {
    return world;
  }

private:
  void update_api_vertex_position_using_vertex_move(
      const VertexMoveInfo& move_info);

  void warn_about_rates_set_before_resume();
  void warn_about_rate_set_before_resume(
      const std::string& rule_name, const char* rate_name, const BNG::rxn_rule_id_t rxn_rule_id);

  void export_data_model_viz_or_full(
      const std::string& file,
      const bool only_for_visualization,
      const char* method_name
  );

  volatile bool initialized;
  World* world;

  // see get_checkpoint_state
  std::shared_ptr<CheckpointStateReader> checkpoint_state;
  // the folder that load_checkpoint was called with, as given
  std::string checkpoint_dir;
  bool checkpoint_loaded = false;

  // the numbers of functions that the model which saved the loaded checkpoint
  // had registered, compared with this model's when it first runs iterations or
  // saves a checkpoint (decision 6A of 2026-12-09); compared is set then
  struct SavedCallbackNumbers {
    bool compared = true;
    uint32_t rxn_callbacks = 0;
    uint32_t mol_wall_hit_callbacks = 0;
    uint32_t checkpoint_callbacks = 0;
  } saved_callback_numbers;
  // warns once for each kind of callback with fewer functions than the saved numbers
  void warn_about_callbacks_not_registered_again();

  // makes again the checkpoint requests that the run which saved the loaded
  // checkpoint had not saved yet (decision 2A of 2026-12-09)
  void schedule_checkpoint_requests_not_saved_yet(const CheckpointState& state);

  // the model as load_checkpoint found it, so that initialize() can tell what
  // was added or changed between them (decisions 9A and 10B of 2026-12-08)
  struct CheckpointModelRecord {
    std::vector<std::shared_ptr<ReactionRule>> reaction_rules;
    std::set<std::shared_ptr<Species>> species;
    // each with the species it names, see get_species_names in model.cpp
    std::map<std::shared_ptr<ReleaseSite>, std::string> release_sites;
    std::map<std::shared_ptr<VizOutput>, std::string> viz_outputs;
    // their prefixes, the default one with the checkpoint's seed when unset, so
    // that a resume with another seed refuses one that would still write frames
    // there (decision 6A of the third round of 2026-12-08)
    std::set<std::string> viz_prefixes;

    // the objects that load_checkpoint marked, see mark_objects_kept_from_checkpoint
    std::vector<std::shared_ptr<BaseDataClass>> marked_objects;

    // XXH64 checksums of what a resumed model keeps and an edit in place can
    // change without a setter (decision 3A of 2026-12-08), by position in
    // geometry_objects, surface_classes and reaction_rules; with the names that
    // the messages use
    std::vector<std::pair<std::string, uint64_t>> geometry_checksums;
    std::vector<std::pair<std::string, uint64_t>> surface_class_checksums;
    std::vector<uint64_t> reactants_checksums;
  };
  CheckpointModelRecord checkpoint_record;

  void record_model_at_load_checkpoint();
  void mark_objects_kept_from_checkpoint();
  // initialize() ends the marks; the setters then refuse with their own messages
  void clear_checkpoint_marks();
  // what an edit in place changed since load_checkpoint
  void check_kept_values_for_resume() const;
  // the checkpoint's rules stay, in their order, and new rules come after them
  void check_reaction_rules_for_resume() const;

  // true while run_iterations runs; set and cleared while the GIL is held, so that
  // save_checkpoint, which holds it too, also when called from another thread,
  // never sees false while an iteration runs
  bool iterations_running = false;

  Callbacks callbacks;

  std::vector<VertexMoveInfo> vertex_moves;

  // used in get_geometry_object_with_id
  std::map<geometry_object_id_t, std::shared_ptr<API::GeometryObject>> geometry_object_id_to_obj_cache;
};

} // namespace API
} // namespace MCell

#endif // API_MODEL_H
