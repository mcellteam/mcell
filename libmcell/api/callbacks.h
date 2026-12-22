/******************************************************************************
 *
 * Copyright (C) 2020-2021 by
 * The Salk Institute for Biological Studies
 *
 * Use of this source code is governed by an MIT-style
 * license that can be found in the LICENSE file or at
 * https://opensource.org/licenses/MIT.
 *
******************************************************************************/

#ifndef LIBMCELL_API_CALLBACKS_H_
#define LIBMCELL_API_CALLBACKS_H_

#include <algorithm>
#include <functional>
#include <thread>
#include <vector>

#ifdef _WIN64
// fix for _hypot compilation issue
#define _hypot hypot
#include <cmath>
#endif
#ifdef _MSC_VER
#undef HAVE_UNISTD_H
#undef HAVE_SYS_TIME_H
#endif
#include <nanobind/nanobind.h>

#include "api/api_common.h"
#include "defines.h"
#include "bng/bng_defines.h"

namespace MCell {
namespace API {

class Model;
class MolWallHitInfo;
class ReactionInfo;
class CheckpointInfo;

typedef std::function<void(std::shared_ptr<API::MolWallHitInfo>, py::object)>
  mol_wall_hit_callback_function_t;

// Return type is py::object (not bool) because nanobind's std::function caster
// strictly casts the return value, and None (a callback with no `return`) cannot
// be cast to bool — it would throw cast_error. do_rxn_callback interprets the
// returned object's truthiness instead (None/False/no-return => don't cancel).
typedef std::function<py::object(std::shared_ptr<API::ReactionInfo>, py::object)>
  rxn_callback_function_t;

typedef std::function<void(std::shared_ptr<API::CheckpointInfo>, py::object)>
  checkpoint_callback_function_t;


struct RxnCallbackInfo {
  RxnCallbackInfo() :
    callback_function(nullptr),
    rxn_rule_id(BNG::RXN_RULE_ID_INVALID) {
  }

  RxnCallbackInfo(
      const rxn_callback_function_t callback_function_,
      const py::object context_,
      const BNG::rxn_rule_id_t rxn_rule_id_) :
    callback_function(callback_function_),
    context(context_),
    rxn_rule_id(rxn_rule_id_) {
  }

  rxn_callback_function_t callback_function;
  py::object context;
  BNG::rxn_rule_id_t rxn_rule_id;
};


struct MolWallHitCallbackInfo {
  MolWallHitCallbackInfo() :
    callback_function(nullptr),
    geometry_object_id(GEOMETRY_OBJECT_ID_INVALID),
    species_id(BNG::SPECIES_ID_INVALID) {
  }

  MolWallHitCallbackInfo(
      const mol_wall_hit_callback_function_t callback_function_,
      const py::object context_,
      const geometry_object_id_t geometry_object_id_,
      const BNG::species_id_t species_id_) :
    callback_function(callback_function_),
    context(context_),
    geometry_object_id(geometry_object_id_),
    species_id(species_id_) {
  }

  mol_wall_hit_callback_function_t callback_function;
  py::object context;
  geometry_object_id_t geometry_object_id; // GEOMETRY_OBJECT_ID_INVALID - any object may be hit
  species_id_t species_id; // SPECIES_ID_INVALID - any species may be hit
};


/// a function registered with Model.register_checkpoint_callback
struct CheckpointCallbackInfo {
  /// called with each checkpoint's CheckpointInfo and context
  checkpoint_callback_function_t callback_function;
  /// the context registered with the function
  py::object context;
};


// not generated
class Callbacks {
public:
  // model_ is nullptr in MDL mode
  Callbacks(Model* model_);

  Model* model;

  // -------------------- mol-wall hit callbacks --------------------
  void register_mol_wall_hit_callback(
      const mol_wall_hit_callback_function_t func,
      py::object context,
      const geometry_object_id_t geometry_object_id,
      const species_id_t species_id);

  bool needs_callback_for_mol_wall_hit(
      const geometry_object_id_t geometry_object_id,
      const species_id_t species_id) const {

    if (mol_wall_hit_callbacks.empty()) {
      return false;
    }

    auto it_specific_geom_obj = mol_wall_hit_callbacks.find(geometry_object_id);
    if (it_specific_geom_obj != mol_wall_hit_callbacks.end() &&
        needs_callback_for_mol_wall_hit(it_specific_geom_obj->second, species_id)) {
      return true;
    }

    auto it_any_geom_obj = mol_wall_hit_callbacks.find(GEOMETRY_OBJECT_ID_INVALID);
    if (it_any_geom_obj != mol_wall_hit_callbacks.end() &&
        needs_callback_for_mol_wall_hit(it_any_geom_obj->second, species_id)) {
      return true;
    }

    // no match
    return false;
  }

  void do_mol_wall_hit_callbacks(std::shared_ptr<MolWallHitInfo> info);

  // -------------------- reaction callbacks --------------------
  void register_rxn_callback(
      const rxn_callback_function_t func,
      py::object context,
      const BNG::rxn_rule_id_t rxn_rule_id
  );

  bool needs_rxn_callback(
      const BNG::rxn_rule_id_t rxn_rule_id) const {
    if (rxn_callbacks.empty()) {
      return false;
    }
    else {
      return rxn_callbacks.count(rxn_rule_id) != 0;
    }
  }

  // returns true if reaction should be cancelled
  bool do_rxn_callback(std::shared_ptr<ReactionInfo> info);

  /// Returns true if the molecule `id` is a reactant of a reaction whose callback is running.
  /// Such a reaction isn't finished: it still removes the reactant, or the callback cancels it.
  bool is_reactant_in_running_rxn_callback(const molecule_id_t id) const {
    return std::find(running_rxn_reactant_ids.begin(), running_rxn_reactant_ids.end(), id) !=
        running_rxn_reactant_ids.end();
  }

  // how many callbacks are registered, recorded in a checkpoint because it
  // cannot save Python functions
  /// the number of functions registered with Model.register_reaction_callback
  size_t get_num_rxn_callbacks() const {
    return rxn_callbacks.size();
  }

  /// the number of functions registered with Model.register_mol_wall_hit_callback
  size_t get_num_mol_wall_hit_callbacks() const {
    size_t res = 0;
    for (const auto& object_and_species: mol_wall_hit_callbacks) {
      res += object_and_species.second.size();
    }
    return res;
  }

  // -------------------- checkpoint callbacks --------------------
  /// see Model.register_checkpoint_callback; called with the GIL held, also before
  /// Model.initialize()
  void register_checkpoint_callback(const checkpoint_callback_function_t func, py::object context);

  /// how many functions are registered, recorded in a checkpoint as
  /// get_num_rxn_callbacks and get_num_mol_wall_hit_callbacks are
  size_t get_num_checkpoint_callbacks() const {
    return checkpoint_callbacks.size();
  }

  /// calls the functions registered with Model.register_checkpoint_callback for a
  /// checkpoint that MCell has written into the temporary folder info->dir; takes
  /// the GIL, which the thread may hold already (Model.save_checkpoint between calls
  /// of Model.run_iterations, Model.end_simulation)
  void do_checkpoint_callbacks(std::shared_ptr<CheckpointInfo> info);

  // while do_checkpoint_callbacks calls the functions: whether they run, whether
  // they run on the current thread, and the iteration of their checkpoint; called
  // with the GIL held, as do_checkpoint_callbacks sets and clears them
  /// whether do_checkpoint_callbacks is calling the functions
  bool is_checkpoint_callback_running() const {
    return running_checkpoint_callbacks.running;
  }

  /// whether do_checkpoint_callbacks is calling the functions on the current thread
  bool is_checkpoint_callback_running_on_this_thread() const {
    return running_checkpoint_callbacks.running &&
        running_checkpoint_callbacks.thread == std::this_thread::get_id();
  }

  /// the iteration of the checkpoint whose functions do_checkpoint_callbacks is
  /// calling, while is_checkpoint_callback_running() is true
  uint64_t get_running_checkpoint_callback_iteration() const {
    return running_checkpoint_callbacks.iteration;
  }

private:
  // read and changed with the GIL held
  std::vector<CheckpointCallbackInfo> checkpoint_callbacks;

  // see is_checkpoint_callback_running
  struct RunningCheckpointCallbacks {
    bool running = false;
    std::thread::id thread;
    uint64_t iteration = 0;
  } running_checkpoint_callbacks;


  std::map<BNG::rxn_rule_id_t, RxnCallbackInfo> rxn_callbacks;

  // reactants of all reactions whose callbacks are running, a callback can run
  // another reaction that has a callback
  std::vector<molecule_id_t> running_rxn_reactant_ids;

  typedef std::map<BNG::species_id_t, MolWallHitCallbackInfo> SpeciesMolWallHitCallbackInfoMap;
  std::map<geometry_object_id_t, SpeciesMolWallHitCallbackInfoMap> mol_wall_hit_callbacks;

  bool needs_callback_for_mol_wall_hit(
      const SpeciesMolWallHitCallbackInfoMap& species_info_map,
      const BNG::species_id_t species_id) const {

    if (species_info_map.count(species_id) != 0) {
      return true;
    }
    if (species_info_map.count(BNG::SPECIES_ID_INVALID) != 0) {
      return true;
    }
    return false;
  }

  void do_mol_wall_hit_callback_for_specific_and_any_species(
      std::shared_ptr<MolWallHitInfo> info,
      const BNG::species_id_t specific_species_id,
      const SpeciesMolWallHitCallbackInfoMap& species_map);

  void do_individual_mol_wall_hit_callback(
      std::shared_ptr<MolWallHitInfo> info, MolWallHitCallbackInfo callback_function_and_context);
};

} /* namespace API */
} /* namespace MCell */

#endif /* LIBMCELL_API_CALLBACKS_H_ */
