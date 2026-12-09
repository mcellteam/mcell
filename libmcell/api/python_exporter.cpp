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

#include <algorithm>
#include <cmath>
#include <unordered_set>

#include "api/python_exporter.h"
#include "api/python_export_constants.h"
#include "api/python_export_utils.h"
#include "api/model.h"
#include "api/species.h"
#include "api/geometry_object.h"
#include "api/checkpoint_signals.h"

#include "src/util.h"
#include "version.h"
#include "src4/world.h"
#include "src4/partition.h"
#include "src4/molecule.h"
#include "src4/custom_function_call_event.h"
#include "src4/mol_or_rxn_count_event.h"
#include "src4/checkpoint_state.hpp"
#include "src4/checkpoint_files.hpp"

using namespace std;

namespace MCell {
namespace API {

PythonExporter::PythonExporter(Model* model_) :
  model(model_) {

  assert(model != nullptr);
  world = model->get_world();
  assert(world != nullptr);
}


void PythonExporter::open_and_check_file(
    const std::string file_name, std::ofstream& out,
    const bool for_append,
    const bool bngl) {

  open_and_check_file_w_prefix(output_dir, file_name, out, for_append, bngl);
}


void PythonExporter::save_checkpoint(const std::string& output_dir_) {
  output_dir = output_dir_;
  if (output_dir.back() != BNG::PATH_SEPARATOR) {
    output_dir += BNG::PATH_SEPARATOR;
  }

  ::make_parent_dir(output_dir.c_str());

  PythonExportContext ctx;

  // parameters - later, once we will maintain the association,

  string subsystem_name = export_subsystem(ctx);

  string geometry_objects_name = export_geometry(ctx);

  string instantiation_name = export_instantiation(ctx, geometry_objects_name);

  string observables_name = export_observables(ctx);

  // model
  // - config
  // - warnings
  // - notifications
  // - the call of load_checkpoint
  export_model(ctx, subsystem_name, instantiation_name, observables_name);

  // molecules, random generators, iteration and time, counts, ...;
  // written last because it holds the checksums of the files above
  write_simulation_state();
}


std::string PythonExporter::export_subsystem(PythonExportContext& ctx) {
  ofstream out;
  open_and_check_file(SUBSYSTEM, out);
  out << IMPORT_MCELL_AS_M;

  string res_name = model->Subsystem::export_to_python(out, ctx);

  out.close();
  return res_name;
}


std::string PythonExporter::export_geometry(PythonExportContext& ctx) {
  ofstream out;
  open_and_check_file(GEOMETRY, out);
  out << IMPORT_MCELL_AS_M;
  out << get_import_star(SUBSYSTEM);

  string res_name = model->export_vec_geometry_objects(out, ctx, "");

  out.close();
  return res_name;
}


std::string PythonExporter::export_instantiation(PythonExportContext& ctx, const std::string& geometry_objects_name) {
  // prints out everything, even past releases
  // for checkpointing, we always need to fully finish the current iteration and then start the new one
  std::ofstream out;
  open_and_check_file(INSTANTIATION, out);
  out << IMPORT_MCELL_AS_M;
  out << get_import_star(GEOMETRY);
  out << "\n";

  string release_sites_name = model->export_vec_release_sites(out, ctx, "");

  gen_ctor_call(out, INSTANTIATION, NAME_CLASS_INSTANTIATION);
  gen_param_id(out, NAME_RELEASE_SITES, release_sites_name, true);
  gen_param_id(out, NAME_GEOMETRY_OBJECTS, geometry_objects_name, false);
  out << CTOR_END;

  out.close();
  return INSTANTIATION;
}


std::string PythonExporter::export_observables(PythonExportContext& ctx) {
  ofstream out;
  open_and_check_file(OBSERVABLES, out);
  out << IMPORT_MCELL_AS_M;
  out << get_import_star(SUBSYSTEM);
  out << get_import_star(GEOMETRY);
  out << get_import_star(INSTANTIATION);
  out << "\n";

  // reaction counts are counted from the beginning of the simulation, the totals
  // of counts of a single reaction are saved in simulation_state.bin, and the
  // exported initial_reactions_count is 0 (CountTerm::export_to_python)
  for (auto& count: model->counts) {
    assert(is_set(count->expression));
    assert(count->count_event != nullptr);
    assert(count->count_event->mol_rxn_count_items.size() == 1);

    auto& mol_rxn_count_items = count->count_event->mol_rxn_count_items;
    for (size_t i = 0; i < mol_rxn_count_items.size(); i++) {
      if (mol_rxn_count_items[i].terms.size() == 1) {
        assert(count->expression->node_type == ExprNodeType::LEAF &&
            "There is just one term so there must be just one leaf node");
      }
      else {
        for (const auto& count_term: mol_rxn_count_items[i].terms) {
          if (count_term.is_rxn_count()) {
            throw RuntimeError(
              "Checkpointing of Count objects that use expressions containing reaction counts is not supported yet.");
          }
        }
      }
    }
  }

  string res_name = model->Observables::export_to_python(out, ctx);

  out.close();
  return res_name;
}


std::string PythonExporter::export_model(
    PythonExportContext& ctx,
    const std::string& subsystem_name,
    const std::string& instantiation_name,
    const std::string& observables_name) {

  // prints out everything, even past releases
  // for checkpointing, we always need to fully finish the current iteration and then start the new one
  std::ofstream out;
  open_and_check_file(MODEL, out);

  // imports
  out << INTERPRETER;
  out << IMPORT_SYS_OS;
  out << "\n";
  out << MCELL_PATH_SETUP;
  out << "\n";
  out << IMPORT_MCELL_AS_M;

  out << make_section_comment("import model");
  out << get_import(SUBSYSTEM);
  out << get_import(INSTANTIATION);
  out << get_import(OBSERVABLES);
  out << "\n";

  // create model object
  out << make_section_comment("model setup");

  gen_ctor_call(out, MODEL, NAME_CLASS_MODEL, false);
  out << "\n";

  // config, notifications, warnings; the config without the values that a
  // resume sets: load_checkpoint sets initial_iteration and initial_time, the
  // section of the saved state sets append_to_count_output_data, and
  // initial_rng_state is for checkpoints of the older format, which
  // load_checkpoint refuses together with it; so a run resumed from a checkpoint
  // saves the same model.py as the run that was not interrupted
  std::shared_ptr<Config> config = model->config.copy_config();
  config->initial_iteration = 0;
  config->initial_time = 0;
  config->initial_rng_state = nullptr;
  config->append_to_count_output_data = false;
  gen_assign(out, MODEL, NAME_CONFIG, config->export_to_python(out, ctx));
  out << "\n";
  gen_assign(out, MODEL, NAME_NOTIFICATIONS, model->notifications.export_to_python(out, ctx));
  out << "\n";
  gen_assign(out, MODEL, NAME_WARNINGS, model->warnings.export_to_python(out, ctx));
  out << "\n";

  // subsystem
  string subsystem_prefix = S(SUBSYSTEM) + "." + subsystem_name + ".";
  gen_assign(out, MODEL, NAME_SPECIES, subsystem_prefix + NAME_SPECIES);
  gen_assign(out, MODEL, NAME_REACTION_RULES, subsystem_prefix + NAME_REACTION_RULES);
  gen_assign(out, MODEL, NAME_SURFACE_CLASSES, subsystem_prefix + NAME_SURFACE_CLASSES);
  gen_assign(out, MODEL, NAME_ELEMENTARY_MOLECULE_TYPES, subsystem_prefix + NAME_ELEMENTARY_MOLECULE_TYPES);
  out << "\n";

  // instantiation
  string instantiation_prefix = S(INSTANTIATION) + "." + instantiation_name + ".";
  gen_assign(out, MODEL, NAME_RELEASE_SITES, instantiation_prefix + NAME_RELEASE_SITES);
  gen_assign(out, MODEL, NAME_GEOMETRY_OBJECTS, instantiation_prefix + NAME_GEOMETRY_OBJECTS);
  out << "\n";

  // observables
  string observables_prefix = S(OBSERVABLES) + "." + observables_name + ".";
  gen_assign(out, MODEL, NAME_VIZ_OUTPUTS, observables_prefix + NAME_VIZ_OUTPUTS);
  gen_assign(out, MODEL, NAME_COUNTS, observables_prefix + NAME_COUNTS);
  out << "\n";

  // checkpoint-specific config; Model.load_checkpoint, called by the section below,
  // sets config.initial_iteration and config.initial_time from simulation_state.bin
  // in the directory of this model.py
  out << make_section_comment("checkpoint config");
  gen_assign(out, MODEL, NAME_CONFIG, NAME_APPEND_TO_COUNT_OUTPUT_DATA, true);
  out << "\n";

  // the load and the run, through the hooks of the model's customization.py
  // (decision 1A of 2026-12-09, DESIGN §8.3); the checkpoint requests not saved
  // yet are in simulation_state.bin, Model.initialize makes them again
  out << make_section_comment("resume simulation");
  out << get_checkpoint_resume_code();
  out.close();
  return MODEL;
}


// the geometry object and the index in it of a partition's wall, as the
// tables of simulation_state.bin refer to them
static void set_checkpoint_wall(
    const Partition& p, const wall_index_t wall_index,
    const std::vector<uint32_t>& object_table_indices,
    CheckpointMolecule& cm) {

  const MCell::Wall& w = p.get_wall(wall_index);
  const MCell::GeometryObject& obj = p.get_geometry_object(w.object_index);
  release_assert(w.side < obj.wall_indices.size() && obj.wall_indices[w.side] == wall_index &&
      "Wall::side must be the index of the wall in its object");
  cm.geometry_object_index = object_table_indices[w.object_index];
  cm.wall_in_object = w.side;
}


void PythonExporter::write_simulation_state() {
  Partition& p = world->get_partition(PARTITION_ID_INITIAL);

  CheckpointState state;
  state.mcell_version = MCELL_VERSION;

  state.iteration = world->stats.get_current_iteration();
  // computed as the simulation_state.py of older checkpoints did
  state.time = world->stats.get_current_iteration() * world->config.time_unit;
  state.time_unit = world->config.time_unit;
  state.length_unit = world->config.length_unit;
  state.seed = world->config.initial_seed;

  copy_rng_to_checkpoint(world->rng, state.rng);
  copy_rng_to_checkpoint(p.aux_rng, state.aux_rng);

  state.next_molecule_id = p.get_next_molecule_id_no_increment();
  const std::vector<molecule_id_t>& order = p.get_schedulable_molecule_ids();
  state.schedulable_molecule_ids.assign(order.begin(), order.end());
  for (const auto& pair: p.get_paired_molecules()) {
    state.paired_molecules.push_back({pair.first, pair.second});
  }

  // every species, in the order of the container, which is the order of their
  // IDs; species removed by species cleanup are only marked as defunct until the
  // container is defragmented
  std::unordered_set<species_id_t> species_in_model;
  for (const auto& s: model->species) {
    species_in_model.insert(s->species_id);
  }
  const BNG::SpeciesContainer& all_species = world->get_all_species();
  for (const BNG::Species* sp: all_species.get_species_vector()) {
    if (sp->is_defunct()) {
      continue;
    }
    CheckpointSpecies cs;
    cs.id = sp->id;
    cs.name = sp->name;
    if (species_in_model.count(sp->id) != 0) {
      cs.flags |= CheckpointSpecies::DEFINED_IN_MODEL;
    }
    if (sp->is_removable()) {
      cs.flags |= CheckpointSpecies::REMOVABLE;
    }
    if (sp->was_instantiated()) {
      cs.flags |= CheckpointSpecies::WAS_INSTANTIATED;
    }
    state.species.push_back(cs);
  }
  state.next_species_id = all_species.get_next_species_id();

  // geometry objects of the partition, indexed by geometry_object_index_t
  std::vector<uint32_t> object_table_indices(p.get_geometry_objects().size(), CHECKPOINT_INDEX_NONE);
  for (const MCell::GeometryObject& obj: p.get_geometry_objects()) {
    CheckpointGeometryObject co;
    co.name = obj.name;
    co.num_walls = obj.wall_indices.size();
    release_assert(obj.index < object_table_indices.size());
    object_table_indices[obj.index] = state.geometry_objects.size();
    state.geometry_objects.push_back(co);
  }

  // counted volumes, indexed by counted_volume_index_t; uint_set is sorted
  for (const CountedVolume& cv: p.get_counted_volumes()) {
    release_assert(cv.index == state.counted_volumes.size());
    std::vector<uint32_t> objects;
    for (const geometry_object_index_t obj_index: cv.contained_in_objects) {
      release_assert(obj_index < object_table_indices.size());
      objects.push_back(object_table_indices[obj_index]);
    }
    std::sort(objects.begin(), objects.end());
    state.counted_volumes.push_back(objects);
  }

  for (const BNG::RxnRule* rxn: world->get_all_rxns().get_rxn_rules_vector()) {
    if (!rxn->base_variable_rates.empty()) {
      CheckpointVariableRate vr;
      vr.rxn_rule_id = rxn->id;
      vr.num_entries = rxn->base_variable_rates.size();
      vr.next_index = rxn->get_next_variable_rate_index();
      vr.rate_constant = rxn->base_rate_constant;
      state.variable_rates.push_back(vr);
    }
  }

  // the totals of counts of a single reaction, without their multipliers;
  // export_observables refused counts of expressions with reaction terms; and
  // the sizes of the count files, into which the save wrote their rows
  for (const auto& count: model->counts) {
    CheckpointCount cc;
    cc.name = count->name;
    cc.file_name = count->file_name;
    if (!get_file_size(cc.file_name, cc.file_size)) {
      cc.file_size = 0;
    }
    const auto& items = count->count_event->mol_rxn_count_items;
    if (items.size() == 1 && items[0].terms.size() == 1 && items[0].terms[0].is_rxn_count()) {
      // a single term has a positive sign, so its total is not negative
      release_assert(items[0].terms[0].sign_in_expression > 0);
      cc.has_reaction_total = true;
      // a whole number
      cc.reaction_total = static_cast<uint64_t>(count->count_event->get_single_count_value_without_multiplier());
    }
    state.counts.push_back(cc);
  }

  state.vertices_moved = p.get_vertex_moves_count() != 0;
  state.num_rxn_callbacks = world->callbacks.get_num_rxn_callbacks();
  state.num_mol_wall_hit_callbacks = world->callbacks.get_num_mol_wall_hit_callbacks();
  state.num_checkpoint_callbacks = world->callbacks.get_num_checkpoint_callbacks();

  // the checkpoint requests that are not saved yet, in the order of the scheduler's
  // calendar, into which it first takes the requests not taken up yet; a save at the
  // start of an iteration has taken that iteration's requests out of it already
  // (save_checkpoint_func)
  std::vector<BaseEvent*> checkpoint_events;
  world->scheduler.get_all_events_with_type_index(
      EVENT_TYPE_INDEX_CALL_START_ITERATION_CHECKPOINT, checkpoint_events);
  for (const BaseEvent* be: checkpoint_events) {
    const auto* ce = dynamic_cast<const CustomFunctionCallEvent<CheckpointSaveEventContext>*>(be);
    release_assert(ce != nullptr);
    release_assert(ce->event_time >= 0 && ce->event_time == std::floor(ce->event_time) &&
        "A checkpoint request is for the start of an iteration");
    CheckpointPendingRequest request;
    request.iteration = static_cast<uint64_t>(ce->event_time);
    request.requested_iteration = ce->function_arg.requested_iteration;
    request.trigger = static_cast<int32_t>(ce->function_arg.trigger);
    request.continue_simulation = !ce->return_from_run_n_iterations;
    // a custom folder has append_it_to_dir false, the default one keeps the prefix
    // of this run's seed, which a resume names for its own
    request.has_custom_dir = !ce->function_arg.append_it_to_dir;
    if (request.has_custom_dir) {
      request.custom_dir = ce->function_arg.dir_prefix;
    }
    state.pending_requests.push_back(request);
  }

  for (const char* name: {SUBSYSTEM, GEOMETRY, INSTANTIATION, OBSERVABLES, MODEL}) {
    CheckpointFileChecksum fc;
    fc.name = S(name) + PY_EXT;
    fc.xxh64 = xxh64_of_file(output_dir + fc.name, fc.size);
    state.file_checksums.push_back(fc);
  }

  // every molecule of the partition, also those defunct ones that are still in
  // the order in which molecules are simulated (see DefragmentationEvent)
  const std::vector<MCell::Molecule>& molecules = p.get_molecules();
  state.num_molecules = molecules.size();

  CheckpointStateWriter writer(output_dir + SIMULATION_STATE + BIN_EXT, state);
  for (const MCell::Molecule& m: molecules) {
    CheckpointMolecule cm;
    cm.id = m.id;
    cm.species_id = m.species_id;
    if (all_species.is_valid_id(m.species_id)) {
      if (!all_species.get(m.species_id).can_diffuse()) {
        cm.checkpoint_flags |= CheckpointMolecule::NOT_DIFFUSING_AT_SAVE;
      }
    }
    else {
      // only a defunct molecule can have a species that species cleanup removed
      release_assert(m.is_defunct());
    }
    cm.flags = m.flags;
    cm.diffusion_time = m.diffusion_time;
    cm.unimol_rxn_time = m.unimol_rxn_time;
    cm.birthday = m.birthday;
    if (m.is_vol()) {
      cm.subpart_or_tile_index = m.v.subpart_index;
      cm.pos = {m.v.pos.x, m.v.pos.y, m.v.pos.z};
      if (m.v.counted_volume_index != COUNTED_VOLUME_INDEX_INVALID) {
        release_assert(m.v.counted_volume_index < state.counted_volumes.size());
        cm.counted_volume_index = m.v.counted_volume_index;
      }
      if (m.v.previous_wall_index != WALL_INDEX_INVALID) {
        set_checkpoint_wall(p, m.v.previous_wall_index, object_table_indices, cm);
      }
    }
    else {
      assert(m.is_surf());
      cm.subpart_or_tile_index = m.s.grid_tile_index;
      cm.pos = {m.s.pos.x, m.s.pos.y, 0};
      cm.orientation = m.s.orientation;
      set_checkpoint_wall(p, m.s.wall_index, object_table_indices, cm);
    }
    writer.write_molecule(cm);
  }
  writer.finish();
}

} // namespace API
} // namespace MCell

