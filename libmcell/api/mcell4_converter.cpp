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
#include <array>
#include <charconv>
#include <sstream>
#include <iomanip>

#include "mcell4_converter.h"
#include "model.h"
#include "world.h"
#include "release_event.h"
#include "clamp_release_event.h"
#include "viz_output_event.h"
#include "mol_or_rxn_count_event.h"
#include "geometry.h"
#include "rng.h"
#include "isaac64.h"
#include "mcell_structs_shared.h"
#include "custom_function_call_event.h"
#include "mesh_utils.hpp"
#include "checkpoint_state.hpp"


#include "bng/bng.h"

#include "api/mcell.h"
#include "api/bindings.h"
#include "api/compartment_utils.h"
#include "api/rng_state.h"

using namespace std;

namespace MCell {
namespace API {


static viz_mode_t convert_viz_mode(const VizMode m) {
  switch (m) {
    case VizMode::ASCII:
      return ASCII_MODE;
    case VizMode::CELLBLENDER_V1:
      return CELLBLENDER_MODE_V1;
    case VizMode::CELLBLENDER:
      return CELLBLENDER_MODE_V2;
    default:
      throw ValueError("Invalid VizMode value " + to_string((int)m) + ".");
  }
}


MCell4Converter::MCell4Converter(Model* model_, World* world_) :
  model(model_), world(world_),
  bng_converter(world_->bng_engine.get_data(), world_->bng_engine.get_config()) {
}


void MCell4Converter::convert_before_init() {
  assert(model != nullptr);
  assert(world != nullptr);

  convert_simulation_setup();

  // before anything uses the meshes; needs the seed and the length unit
  check_geometry_objects();

  convert_compartments();

  convert_elementary_molecule_types();

  convert_species();

  convert_surface_classes();

  convert_rxns();

  // find out whether we have a vol vol rxn for all current species (for mcell3 compatibility)
  // in BNG mode this finds a reaction as well
  // this is an optimization to tell that we don't need to check the
  // surroundings of subpartitions in case when there are no vol-vol rxns
  // WARNING: must be done before geometry objects are converted because wall_subparts_collision_test
  // depends on it
  if (!world->get_all_rxns().has_bimol_vol_rxns()) {
    // the default is true (or read from user)
    world->config.use_expanded_list = false;
  }

  // at this point, we need to create the first (and for now the only) partition
  // create initial partition with center at 0,0,0
  partition_id_t index = world->add_partition(world->config.partition0_llf);
  assert(index == PARTITION_ID_INITIAL);

  convert_geometry_objects();

  // - update flags that tell whether we have reactions for all volume/surface species
  //   and also update molecule type compartment flag
  // - must be done after geometry object conversions because
  //   surface classes might have been defined
  world->get_all_rxns().update_all_mols_and_mol_type_compartments();

  // we need to schedule the initial release for surfaces before the other releases
  world->create_initial_surface_region_release_event();

  convert_release_events();

  convert_mol_or_rxn_count_events_and_init_counting_flags();

  convert_viz_output_events();

  // how the model uses its geometry objects, now that its releases and counts
  // are converted
  check_usage();

  // beside of the event checking for check ctrl-c, it is a periodic event for each
  // iteration so, in the following call, where time maybe be moved time for scheduler
  // when a checkpoint is resumed, we always end up at the starting iteration and do not skip it
  // so that later we are not inserting events to the past (from the scheduler's point of view)
  add_ctrl_c_termination_event();

  // sets up data loaded from checkpoint
  convert_initial_iteration_and_time_and_move_scheduler_time();

  // some general checks
  if (world->config.rxn_radius_3d * POS_SQRT2 >= world->config.subpart_edge_length / 2) {
    throw ValueError(S("Reaction radius multiplied by sqrt(2) ") +
        to_string(world->config.rxn_radius_3d * world->config.length_unit * POS_SQRT2) +
        " must be less than half of subpartition edge length " +
        to_string(world->config.subpart_edge_length * world->config.length_unit / 2) + ". " +
        "Increase the model's " + NAME_CONFIG + "." + NAME_SUBPARTITION_DIMENSION + ".");
  }

  check_all_mol_types_have_diffusion_const();
}


species_id_t MCell4Converter::get_species_id_for_complex(
    API::Complex& ci, const std::string error_msg, const bool check_orientation) {
  // check that the complex instance if fully qualified

  BNG::Cplx bng_ci = bng_converter.convert_complex(ci, true, !check_orientation);
  if (!bng_ci.is_fully_qualified()) {
    // TODO: add test
    throw ValueError(
        error_msg + ": " + NAME_COMPLEX + " '" + bng_ci.to_str() + "' must be fully qualified " +
        "(all components must be present and their state set).");
  }

  // check that all used elementary molecule types have diffusion constant
  for (const BNG::ElemMol& em: bng_ci.elem_mols) {
    const BNG::ElemMolType& emt = world->bng_engine.get_data().get_elem_mol_type(em.elem_mol_type_id);
    if (emt.D == FLT_INVALID) {
      throw RuntimeError("Molecule type '" + emt.name + "' does not have its diffusion constant specified.");
    }
  }

  // we need to define species for our complex instance
  BNG::Species s = BNG::Species(
      bng_ci,
      world->bng_engine.get_data(),
      world->bng_engine.get_config()
  );
  return world->bng_engine.get_all_species().find_or_add(s);
}


species_id_t MCell4Converter::get_species_id(
    API::Species& s, const std::string class_name, const std::string object_name) {
  if (s.species_id != SPECIES_ID_INVALID) {
    return s.species_id;
  }
  else {
    // we fist need to create a complex instance from our species
    API::Complex* s_as_cplx_inst = dynamic_cast<API::Complex*>(&s);
    return get_species_id_for_complex(*s_as_cplx_inst, class_name + " " + object_name);
  }
}


void MCell4Converter::get_geometry_bounding_box(Vec3& llf, Vec3& urb) {

  llf = Vec3(DBL_GIGANTIC);
  urb = Vec3(-DBL_GIGANTIC);

  for (std::shared_ptr<API::GeometryObject>& o: model->geometry_objects) {
    // go through all vertices
    for (auto& vert: o->vertex_list) {
      if (vert.size() != 3) {
        // check_geometry_objects, which runs next, stops the run on it
        continue;
      }
      Vec3 v(vert);

      if (v.x < llf.x) {
        llf.x = v.x;
      }
      if (v.x > urb.x) {
        urb.x = v.x;
      }
      if (v.y < llf.y) {
        llf.y = v.y;
      }
      if (v.y > urb.y) {
        urb.y = v.y;
      }
      if (v.z < llf.z) {
        llf.z = v.z;
      }
      if (v.z > urb.z) {
        urb.z = v.z;
      }

    }
  }
}


void MCell4Converter::convert_simulation_setup() {

  // notifications and reports
  const API::Notifications& notifications = model->notifications;

  world->config.rxn_and_species_report = notifications.rxn_and_species_report;
  world->config.iteration_report = notifications.iteration_report;
  world->config.wall_overlap_report = notifications.wall_overlap_report;
  world->config.simulation_stats_every_n_iterations = notifications.simulation_stats_every_n_iterations;

  world->config.notifications.bng_verbosity_level = notifications.bng_verbosity_level;
  world->config.notifications.rxn_probability_changed = notifications.rxn_probability_changed;


  // warnings
  const API::Warnings& warnings = model->warnings;

  assert(warnings.high_reaction_probability != WarningLevel::ERROR);
  world->config.warnings.warn_on_bimol_rxn_probability_over_05_less_1 =
      warnings.high_reaction_probability == WarningLevel::WARNING;
  world->config.molecule_placement_failure = warnings.molecule_placement_failure;


  // config
  const API::Config& config = model->config;

  world->total_iterations = config.total_iterations;
  world->config.time_unit = config.time_step;
  world->config.use_bng_units = config.use_bng_units;

  world->config.initial_time = config.initial_time;
  world->config.initial_iteration = config.initial_iteration;

  pos_t grid_density = config.surface_grid_density;
  world->config.grid_density = grid_density;

  pos_t length_unit = 1/sqrt_f(config.surface_grid_density);
  world->config.length_unit = length_unit;

  if (is_set(config.interaction_radius)) {
    // NOTE: mcell3 does not convert the unit of the interaction radius in parser which
    // seems a bit weird
    world->config.rxn_radius_3d = config.interaction_radius / length_unit;
  }
  else {
    world->config.rxn_radius_3d = world->config.get_default_rxn_radius_3d();
  }

  if (is_set(config.intermembrane_interaction_radius)) {
    // NOTE: mcell3 does not convert the unit of the interaction radius in parser which
    // seems a bit weird
    world->config.intermembrane_rxn_radius_3d = config.intermembrane_interaction_radius / length_unit;
  }
  else {
    world->config.intermembrane_rxn_radius_3d = (1.0 / sqrt_f(MY_PI * grid_density)) / length_unit;
  }

  pos_t vacancy_search_dist = config.vacancy_search_distance / length_unit; // Convert units
  world->config.vacancy_search_dist2 = vacancy_search_dist * vacancy_search_dist; // and take square

  world->config.randomize_smol_pos = !config.center_molecules_on_grid;

  world->config.sort_mols_by_subpart = config.sort_molecules;

  world->config.check_overlapped_walls = config.check_overlapped_walls;

  world->config.initial_seed = config.seed;
  rng_init(&world->rng, world->config.initial_seed);


  Vec3 llf, urb;
  get_geometry_bounding_box(llf, urb);
  Vec3 llf_w_margin = llf - Vec3(PARTITION_EDGE_EXTRA_MARGIN_UM);
  Vec3 urb_w_margin = urb + Vec3(PARTITION_EDGE_EXTRA_MARGIN_UM);

  pos_t llf_partition_dimension_diff = 0;

  // TODO: simplify this code to set origin and partition dimensions

  pos_t auto_partition_dimension = max3(urb_w_margin) - min3(llf_w_margin);
  bool auto_origin_set = false;
  if (!is_set(config.initial_partition_origin) && auto_partition_dimension > config.partition_dimension) {
    cout <<
        "Info: Value of " << NAME_CLASS_MODEL << "." << NAME_CONFIG << "." << NAME_PARTITION_DIMENSION <<
        " " << config.partition_dimension <<
        " is smaller than the automatically determined value " << auto_partition_dimension <<
        ", using the automatic value.\n";
    world->config.partition_edge_length = auto_partition_dimension / length_unit;
    // we need to move the origin, if specified, by half of this increment
    llf_partition_dimension_diff =
        -(world->config.partition_edge_length - (config.partition_dimension / length_unit)) / 2;

    // place origin to the llf of the bounding box
    world->config.partition0_llf = (llf - Vec3(PARTITION_EDGE_EXTRA_MARGIN_UM)) / Vec3(length_unit);

    auto_origin_set = true;
  }
  else if (is_set(config.initial_partition_origin) &&
      (config.initial_partition_origin[0] > llf_w_margin.x ||
       config.initial_partition_origin[1] > llf_w_margin.y ||
       config.initial_partition_origin[2] > llf_w_margin.z ||
       config.initial_partition_origin[0] + config.partition_dimension < urb_w_margin.x ||
       config.initial_partition_origin[1] + config.partition_dimension < urb_w_margin.y ||
       config.initial_partition_origin[2] + config.partition_dimension < urb_w_margin.z
      )
  ) {
    Vec3 origin(config.initial_partition_origin);
    Vec3 llf_diff(0);
    if (origin.x > llf_w_margin.x) {
      llf_diff.x = origin.x - llf_w_margin.x;
    }
    if (origin.y > llf_w_margin.y) {
      llf_diff.y = origin.y - llf_w_margin.y;
    }
    if (origin.z > llf_w_margin.z) {
      llf_diff.z = origin.z - llf_w_margin.z;
    }
    llf_partition_dimension_diff = max3(llf_diff);

    Vec3 opposite(Vec3(config.initial_partition_origin) + Vec3(config.partition_dimension));
    Vec3 urb_diff(0);
    if (opposite.x < urb_w_margin.x) {
      urb_diff.x = urb_w_margin.x - opposite.x;
    }
    if (opposite.y < urb_w_margin.y) {
      urb_diff.y = urb_w_margin.y - opposite.y;
    }
    if (opposite.z < urb_w_margin.z) {
      urb_diff.z = urb_w_margin.z - opposite.z;
    }
    pos_t max_urb_diff = max3(urb_diff);

    world->config.partition_edge_length =
        (config.partition_dimension + llf_partition_dimension_diff + max_urb_diff)/ length_unit;

    // we need to move the origin, if specified, by half of this increment
    cout <<
        "Info: Value of " << NAME_INITIAL_PARTITION_ORIGIN << " " << origin <<
        " does not provide enough margin"
        " for model's geometry bounding box lower, left, front point " << llf << " "
        " and upper, right, back " << urb << "."
        " Moving the origin to " << origin - Vec3(llf_partition_dimension_diff) << " and increasing " <<
        NAME_PARTITION_DIMENSION << " to " <<
        world->config.partition_edge_length * length_unit << ".\n";
  }
  else {
    world->config.partition_edge_length = config.partition_dimension / length_unit;
  }

  if (is_set(config.initial_partition_origin)) {
    // origin set manually
    world->config.partition0_llf =
        (Vec3(config.initial_partition_origin) - Vec3(llf_partition_dimension_diff)) / Vec3(length_unit);
  }
  else if (!auto_origin_set) {
    // place the partition to the center
	  world->config.partition0_llf = -Vec3(world->config.partition_edge_length) / Vec3(2);
  }

  // align the origin to a multiple of subpartition length
  pos_t sp_len = config.subpartition_dimension / length_unit;

  uint tentative_subparts = world->config.partition_edge_length / sp_len;
  if (tentative_subparts > MAX_SUBPARTS_PER_PARTITION) {
    cout <<
      "Info: Approximate number of subpartitions " << tentative_subparts <<
      " is too high, lowering it to a limit of " << MAX_SUBPARTS_PER_PARTITION << ".\n";
    sp_len = world->config.partition_edge_length / MAX_SUBPARTS_PER_PARTITION;
  }

  Vec3 orig_origin = world->config.partition0_llf;
  world->config.partition0_llf =
      floor_to_multiple_allow_negative_p(orig_origin, sp_len);

  // enlarge the partition by size we moved it in order to be aligned
  Vec3 llf_moved = orig_origin - world->config.partition0_llf;
  pos_t partition_edge_length_enlarged = world->config.partition_edge_length + max3(llf_moved);
  world->config.partition_edge_length = ceil_to_multiple_p(partition_edge_length_enlarged, sp_len);

  world->config.num_subparts_per_partition_edge =
      round_f(world->config.partition_edge_length / sp_len);

  // this option in MCell3 was removed in MCell4
  world->config.use_expanded_list = true;

  // TODO: check that the values are higher than 1
  world->config.rxn_class_cleanup_periodicity = config.reaction_class_cleanup_periodicity;
  world->config.species_cleanup_periodicity = config.species_cleanup_periodicity;
  world->config.molecules_order_random_shuffle_periodicity = config.molecules_order_random_shuffle_periodicity;

  world->config.memory_limit_gb = config.memory_limit_gb;

  world->config.continue_after_sigalrm = config.continue_after_sigalrm;

  world->config.checkpoint_at_run_iterations_end = config.checkpoint_at_run_iterations_end;

  // compute other constants and initialize reporting (if enabled)
  world->config.init();
}



void MCell4Converter::convert_elementary_molecule_types() {
  BNG::BNGData& bng_data = world->bng_engine.get_data();

  for (std::shared_ptr<API::ElementaryMoleculeType>& api_mt: model->elementary_molecule_types) {
    bng_converter.convert_elementary_molecule_type(*api_mt);
  }
}


void MCell4Converter::convert_species() {
  // on a model that loaded a checkpoint, the species that load_checkpoint didn't
  // find in it are converted after the restore, so that their IDs come after
  // the saved ones (decision 10B of 2026-12-08); the superclasses, which
  // initialize() adds, are the checkpoint's
  const bool resuming = model->get_checkpoint_state() != nullptr;
  for (std::shared_ptr<API::Species>& s: model->species) {
    if (resuming && !BNG::is_species_superclass(s->name) && !model->is_checkpoint_species(s)) {
      deferred_species.push_back(s);
      continue;
    }
    convert_species(*s);
  }
}


void MCell4Converter::convert_species(API::Species& species) {
  API::Species* s = &species;
  BNG::Species new_species(world->bng_engine.get_data());
  new_species.name = s->name;

  if (is_set(s->diffusion_constant_3d)) {
    new_species.D = s->diffusion_constant_3d;
    new_species.set_is_vol();
  }
  else if (is_set(s->diffusion_constant_2d)) {
    new_species.D = s->diffusion_constant_2d;
    new_species.set_is_surf();
  }
  else if (BNG::is_species_superclass(new_species.name)) {
    // these values are not really used, they are initialized for comparisons
    new_species.D = 0;
    new_species.space_step = 0;
    new_species.time_step = 0;
  }
  else {
    // this is a declaration of a possibly complex molecule, all used elementary molecules must be defined

    if (is_set(s->custom_time_step) || is_set(s->custom_space_step)) {
      throw ValueError("Species declaration " + new_species.name + " must not use " +
          NAME_CUSTOM_TIME_STEP + " nor " + NAME_CUSTOM_SPACE_STEP + " because it is derived from " +
          "its elementary molecule types."
      );
    }

    BNG::Cplx bng_cplx(&world->bng_engine.get_data());
    new_species.elem_mols = bng_converter.convert_complex(*s, false, false).elem_mols;

    new_species.finalize_species(world->config);

    if (!new_species.is_fully_qualified()) {
      throw ValueError("Species declaration " + new_species.name + " must use a fully qualified BNGL string for initialization.");
    }

    // check that all used elementary molecule types have their diffusion constant specified
    for (const BNG::ElemMol& em: new_species.elem_mols) {
      const BNG::ElemMolType& emt = world->bng_engine.get_data().get_elem_mol_type(em.elem_mol_type_id);

      if (emt.D == FLT_INVALID) {
        throw ValueError(S("Neither ") + NAME_DIFFUSION_CONSTANT_2D + " nor " +
            NAME_DIFFUSION_CONSTANT_3D + " was set for an elementary molecule " + emt.name +
            " used in " + NAME_CLASS_SPECIES + " " + s->to_bngl_str() + ".");
      }
    }

    // register and remember which species we created
    species_id_t new_species_id = world->get_all_species().find_or_add(new_species);
    s->species_id = new_species_id;

    // we completely converted this declaration
    return;
  }
	
  new_species.set_flag(BNG::SPECIES_MOL_FLAG_TARGET_ONLY, s->target_only); // default is false

  // FIXME: the MolType below is created correctly only for simple species
  release_assert(s->elementary_molecules.size() <= 1 && "TODO: Complex species");
  for (auto& mi: s->elementary_molecules) {
    release_assert(mi->components.empty());
  }

  // find elementary molecule type for our species
  // must exist because it was added in Subsystem::unify_and_register_elementary_molecule_types
  BNG::elem_mol_type_id_t mol_type_id = world->bng_engine.get_data().find_elem_mol_type_id(s->name);
  release_assert(mol_type_id != BNG::ELEM_MOL_TYPE_ID_INVALID);

  BNG::ElemMol mol_inst;
  mol_inst.elem_mol_type_id = mol_type_id;

  new_species.elem_mols.push_back(mol_inst);

  new_species.finalize_species(world->config);
  species_id_t new_species_id = world->get_all_species().find_or_add(new_species);

  // remember which species we created
  s->species_id = new_species_id;

  // and also set superclass id for container if needed
  if (new_species.name == ALL_MOLECULES) {
    world->get_all_species().set_all_molecules_ids(new_species_id, mol_type_id);
  }
  else if (new_species.name == ALL_VOLUME_MOLECULES) {
    world->get_all_species().set_all_volume_molecules_ids(new_species_id, mol_type_id);
  }
  else if (new_species.name == ALL_SURFACE_MOLECULES) {
    world->get_all_species().set_all_surface_molecules_ids(new_species_id, mol_type_id);
  }
}


void MCell4Converter::convert_surface_class_rxn(
    API::SurfaceProperty& sp, const BNG::Species& surface_reactant) {

  if (sp.type == SurfacePropertyType::REACTIVE) {
    // no need to add any reaction because reactions are defined manually
    return;
  }

  BNG::Cplx affected_pattern =
      bng_converter.convert_complex(*sp.affected_complex_pattern, false, true);

  BNG::RxnRule rxn(&world->bng_engine.get_data());

  rxn.name = affected_pattern.to_str() + "+" + surface_reactant.name;

  switch (sp.type) {
    case API::SurfacePropertyType::ABSORPTIVE:
      if (affected_pattern.is_surf()) {
        // we are using special type for surf + absorptive surf class
        rxn.type = BNG::RxnType::AbsorbRegionBorder;
      }
      else {
        // the type is standard for vol + absorptive surf class
        rxn.type = BNG::RxnType::Standard;
      }
      break;
    case API::SurfacePropertyType::CONCENTRATION_CLAMP:
      rxn.type = BNG::RxnType::Standard;
      rxn.set_flag(BNG::RXN_FLAG_CREATED_FOR_CONCENTRATION_CLAMP);
      break;
    case API::SurfacePropertyType::FLUX_CLAMP:
      rxn.type = BNG::RxnType::Reflect;
      rxn.set_flag(BNG::RXN_FLAG_CREATED_FOR_FLUX_CLAMP);
      break;
    case API::SurfacePropertyType::REFLECTIVE:
      rxn.type = BNG::RxnType::Reflect;
      break;
    case API::SurfacePropertyType::TRANSPARENT:
      rxn.type = BNG::RxnType::Transparent;
      break;
    default:
      throw ValueError("Invalid SurfaceProperty type for " + surface_reactant.name + ".");
  }

  // all these reactions happen always
  rxn.base_rate_constant = DBL_GIGANTIC;

  // any compartment of the
  affected_pattern.set_compartment_id(BNG::COMPARTMENT_ID_NONE);

  // NONE is ANY in rxns
  orientation_t orient = convert_api_orientation(sp.affected_complex_pattern->orientation, true);
  rxn.append_reactant(affected_pattern);

  rxn.append_reactant(surface_reactant); // copies the input reactant

  // this is the default orientation used for surfaces in a reaction
  rxn.reactants[1].set_orientation(ORIENTATION_UP);

  // add reaction and remember mapping
  sp.rxn_rule_id = world->get_all_rxns().add_and_finalize(rxn);
}


void MCell4Converter::convert_surface_classes() {
  for (std::shared_ptr<API::SurfaceClass>& sc: model->surface_classes) {
    // each surface class is represented by a species
    BNG::Species sc_species(world->bng_engine.get_data());
    sc_species.name = sc->name;

    sc_species.set_is_reactive_surface();
    // sets steps to 0
    sc_species.space_step = 0;
    sc_species.time_step = 0;
    sc_species.D = FLT_INVALID; // diffusion constant has no meaning for surface classes

    // we must add a complex instance as the single molecule type in the new species
    // define a molecule type with no components
    BNG::ElemMolType mol_type;
    mol_type.name = sc_species.name; // name of the mol type is the same as for our species
    mol_type.set_is_reactive_surface();
    BNG::elem_mol_type_id_t mol_type_id = world->bng_engine.get_data().find_or_add_elem_mol_type(mol_type);

    BNG::ElemMol mol_inst;
    mol_inst.elem_mol_type_id = mol_type_id;
    sc_species.elem_mols.push_back(mol_inst);

    // we do not care about compartments for surface classes
    sc_species.set_compartment_id(BNG::COMPARTMENT_ID_NONE);

    sc_species.finalize_species(world->config, false);

    species_id_t new_species_id = world->get_all_species().find_or_add(sc_species);

    // remember which species we created
    sc->species_id = new_species_id;

    // and we also need to add a reaction for each property
    if (sc->properties.empty()) {
      convert_surface_class_rxn(*dynamic_pointer_cast<SurfaceProperty>(sc), sc_species);
    }
    else {
      for (shared_ptr<SurfaceProperty>& sp: sc->properties) {
        convert_surface_class_rxn(*sp, sc_species);
      }
    }
  }
}


void MCell4Converter::check_intermembrane_surface_reaction(const BNG::RxnRule& rxn) {
  if (rxn.reactants.size() !=2 || rxn.products.size() != 2) {
    throw ValueError("Intermembrane reaction must have exactly 2 reactants and 2 products, error for " +
        rxn.to_str() + ".");
  }

  if (!rxn.reactants[0].is_surf() || !rxn.reactants[1].is_surf() ||
      !rxn.products[0].is_surf() || !rxn.products[1].is_surf()) {
      throw ValueError("Intermembrane reaction's reactants and products must be all surface complexes, error for " +
          rxn.to_str() + ".");
  }

  // TODO: check compartments?
}


// a table of variable rates, [time, rate] pairs, with times in internal units
static small_vector<BNG::RxnRateInfo> convert_variable_rates(
    const std::vector<std::vector<double>>& variable_rate, const double time_unit) {
  small_vector<BNG::RxnRateInfo> res;
  for (const std::vector<double>& time_and_rate: variable_rate) {
    assert(time_and_rate.size() == 2);
    BNG::RxnRateInfo info;
    info.time = time_and_rate[0] / time_unit;
    info.rate_constant = time_and_rate[1];
    res.push_back(info);
  }
  return res;
}


void MCell4Converter::convert_rxns() {
  BNG::BNGData& bng_data = world->bng_engine.get_data();

  // on a model that loaded a checkpoint, the checkpoint's rules are built with
  // its rates, the values before the first set, so that the restore finds them
  // as the run that saved it left them; apply_rate_changes_and_new_rules applies
  // the values set since after the restore (decision 8B of 2026-12-08)
  const bool resuming = model->get_checkpoint_state() != nullptr;

  for (std::shared_ptr<API::ReactionRule>& r: model->reaction_rules) {
    const bool checkpoint_rule = resuming && model->is_checkpoint_reaction_rule(r);
    const double fwd_rate = checkpoint_rule ? r->get_fwd_rate_before_sets() : r->fwd_rate;
    const std::vector<std::vector<double>>& variable_rate =
        checkpoint_rule ? r->get_variable_rate_before_sets() : r->variable_rate;
    const double rev_rate = checkpoint_rule ? r->get_rev_rate_before_sets() : r->rev_rate;

    bool is_reversible = is_set(rev_rate);

    BNG::RxnRule rxn(&bng_data);

    rxn.type = BNG::RxnType::Standard;

    if (is_set(fwd_rate)) {
      rxn.base_rate_constant = fwd_rate;
    }
    else {
      assert(!variable_rate.empty());
      rxn.base_variable_rates = convert_variable_rates(variable_rate, world->config.time_unit);
      rxn.update_variable_rxn_rate(0, nullptr);
    }

    for (std::shared_ptr<API::Complex>& rinst: r->reactants) {
      // convert to BNG::ComplexInstance using existing or new BNG::molecule_id
      BNG::Cplx reactant = bng_converter.convert_complex(*rinst, false, true);
      rxn.append_reactant(reactant);
    }

    for (std::shared_ptr<API::Complex>& pinst: r->products) {
      // convert to BNG::ComplexInstance using existing or new BNG::molecule_id
      BNG::Cplx product = bng_converter.convert_complex(*pinst, false, true);
      rxn.append_product(product);
    }

    // sets also flags for reactants and products
    rxn.finalize();

    if (r->is_intermembrane_surface_reaction) {
      check_intermembrane_surface_reaction(rxn);
      rxn.set_is_intermembrane_surf_rxn();
      // orientation is ANY in this case, we might need to update it later
      // TODO: add warning if user specified explicit orientation
      rxn.reactants[0].set_orientation(ORIENTATION_NONE);
      rxn.reactants[1].set_orientation(ORIENTATION_NONE);
    }

    string error_msg = BNG::process_compartments_and_set_orientations(bng_data, rxn);
    if (error_msg != "") {
      throw ValueError(error_msg);
    }
    if (is_set(r->name)) {
      rxn.name = r->name;
    }
    else {
      // must be called after conversion
      rxn.set_automatic_name(false);
    }

    // reverse reaction
    BNG::RxnRule rxn_rev(&bng_data);
    if (is_reversible) {
      rxn_rev.type = BNG::RxnType::Standard;
      rxn_rev.base_rate_constant = rev_rate;
      rxn_rev.reactants = rxn.products;
      rxn_rev.products = rxn.reactants;

      if (r->is_intermembrane_surface_reaction) {
        rxn.set_is_intermembrane_surf_rxn();
        rxn.reactants[0].set_orientation(ORIENTATION_NONE);
        rxn.reactants[1].set_orientation(ORIENTATION_NONE);
      }

      rxn_rev.finalize();
      string error_msg = BNG::process_compartments_and_set_orientations(bng_data, rxn_rev);
      if (error_msg != "") {
        throw ValueError(error_msg);
      }
      if (is_set(r->rev_name)) {
        rxn.name = r->rev_name;
      }
      else {
        rxn.set_automatic_name(false);
      }
    }

    // add reaction(s) and remember mapping
    r->fwd_rxn_rule_id = world->get_all_rxns().add_and_finalize(rxn);

    if (is_reversible) {
      r->rev_rxn_rule_id = world->get_all_rxns().add_and_finalize(rxn_rev);
    }

    // the ReactionRule object also need the world pointer
    r->world = world;
  }
}


MCell::wall_index_t MCell4Converter::convert_wall_and_add_to_geom_object(
    const API::GeometryObject& src_obj, const uint side,
    MCell::Partition& p, MCell::GeometryObject& dst_obj) {

  assert(src_obj.wall_list[side].size() == 3);

  // TODO LATER: there is really no reason to add walls in two steps,
  // can be simplified
  MCell::Wall& wall = p.add_uninitialized_wall(world->get_next_wall_id());

  wall.object_id = dst_obj.id;
  wall.object_index = dst_obj.index;
  wall.side = side;

  for (uint i = 0; i < VERTICES_IN_TRIANGLE; i++) {
    wall.vertex_indices[i] = src_obj.vertex_indices[src_obj.wall_list[side][i]];
  }

  wall.initialize_wall_constants(p);

  // add wall to subpartitions
  dst_obj.wall_indices.push_back(wall.index);

  return wall.index;
}


void MCell4Converter::convert_initial_surface_releases(
    const std::vector<std::shared_ptr<API::InitialSurfaceRelease>>& api_releases,
    std::vector<MCell::InitialSurfaceReleases>& mcell_releases
) {
  for (auto api_rel: api_releases) {
    species_id_t species_id =
        get_species_id_for_complex(*api_rel->complex, NAME_CLASS_INITIAL_SURFACE_RELEASE);

    orientation_t orientation = convert_api_orientation(api_rel->complex->orientation);

    if (is_set(api_rel->number_to_release)) {
      if (api_rel->number_to_release > (double)UINT32_MAX) {
        throw ValueError(S("Value for ") + NAME_NUMBER_TO_RELEASE + " of a " +
            NAME_CLASS_INITIAL_SURFACE_RELEASE + " " + to_string(api_rel->number_to_release) +
            " is too high, the maximum allowed is " + to_string(UINT32_MAX) + ".");
      }
      mcell_releases.push_back(
          InitialSurfaceReleases(species_id, orientation, true, (uint)api_rel->number_to_release)
      );
    }
    else if (is_set(api_rel->density)) {
      mcell_releases.push_back(
          InitialSurfaceReleases(species_id, orientation, false, (double)api_rel->density)
      );
    }
    else {
      assert(false);
    }
  }
}


// the model's concentration and flux clamps of volume molecules; MCell4 builds
// their events from the regions that carry the clamps' surface classes, as for
// MDL files (create_clamp_release_events)
void MCell4Converter::convert_clamps() {
  std::vector<ClampSpec> clamps;
  for (const std::shared_ptr<API::SurfaceClass>& sc: model->surface_classes) {
    if (!sc->is_clamp()) {
      continue;
    }
    release_assert(sc->properties.empty() && "TODO");
    assert(world->bng_engine.get_all_species().get(sc->species_id).is_reactive_surface());

    ClampSpec clamp;
    clamp.type = (sc->type == SurfacePropertyType::CONCENTRATION_CLAMP) ? ClampType::CONCENTRATION : ClampType::FLUX;
    clamp.surf_class_species_id = sc->species_id;
    clamp.species_id = get_species_id_for_complex(
        *sc->affected_complex_pattern,
        S(NAME_CLASS_SURFACE_CLASS) + ", attribute " + NAME_AFFECTED_COMPLEX_PATTERN,
        false);
    clamp.orientation = convert_api_orientation(sc->affected_complex_pattern->orientation, true, true);
    clamp.concentration = sc->concentration;
    clamps.push_back(clamp);
  }

  const std::vector<std::string> errors = create_clamp_release_events(world, clamps);
  if (!errors.empty()) {
    std::string text;
    for (const std::string& line: errors) {
      text += (text.empty() ? "" : "\n") + line;
    }
    throw ValueError(text);
  }
}


MCell::region_index_t MCell4Converter::convert_surface_region(
    MCell::Partition& p,
    API::SurfaceRegion& surface_region, API::GeometryObject& o,
    MCell::GeometryObject& obj, const MeshUtils::MeshTable& table) {

  MCell::Region reg;
  reg.name = obj.name + "," + surface_region.name;
  reg.geometry_object_id = obj.id;

  // simply add all walls
  for (const int wall_in_object: surface_region.wall_indices) {
    wall_index_t wi = o.wall_indices[wall_in_object];
    reg.add_wall_to_walls_and_edges(wi, false);
  }

  if (is_set(surface_region.surface_class)) {
    assert(surface_region.surface_class->species_id != SPECIES_ID_INVALID);
    reg.species_id = surface_region.surface_class->species_id;
  }
  if (is_set(surface_region.initial_surface_releases)) {
    convert_initial_surface_releases(
        surface_region.initial_surface_releases,
        reg.initial_region_molecules
    );
  }

  reg.init_border_edges(obj, table);

  reg.id = world->get_next_region_id();
  surface_region.region_id = reg.id;
  region_index_t ri = p.add_region_and_set_its_index(reg);
  return ri;
}


// Checks the mesh of every geometry object as the model gives it, its walls
// connected only through their vertex indices, before anything uses the meshes.
// Writes the geometry report and prints one line per object and problem, then
// stops once if any object has errors (MeshUtils::GeometryReport).
void MCell4Converter::check_geometry_objects() {
  MeshUtils::GeometryReport report(world->config.get_geometry_report_file_name(), world->config.length_unit);

  for (const std::shared_ptr<API::GeometryObject>& o: model->geometry_objects) {
    // the vertices in internal units, exactly as convert_geometry_objects adds
    // them; only when every vertex has three coordinates
    std::vector<MeshUtils::Point> points;
    const bool three_coordinates = std::all_of(o->vertex_list.begin(), o->vertex_list.end(),
        [](const std::vector<double>& v) { return v.size() == 3; });
    if (three_coordinates) {
      points.reserve(o->vertex_list.size());
      for (size_t i = 0; i < o->vertex_list.size(); i++) {
        const Vec3 v = o->get_vertex_in_internal_units(i, world->config.rcp_length_unit);
        points.push_back({v.x, v.y, v.z});
      }
    }

    std::vector<MeshUtils::SurfaceRegionWalls> regions;
    for (const std::shared_ptr<SurfaceRegion>& sr: o->surface_regions) {
      regions.push_back({sr->name, sr->wall_indices});
    }

    MeshUtils::MeshCheck check = MeshUtils::check_lists(o->vertex_list, o->wall_list, points, regions);
    report.add(o->name, check);
    mesh_checks[o.get()] = std::move(check);
  }

  const std::string stop = report.finish();
  if (!stop.empty()) {
    throw ValueError(stop);
  }
}


void MCell4Converter::convert_geometry_objects() {
  MCell::Partition& p = world->get_partition(PARTITION_ID_INITIAL); // only partition 0 is supported for now

  for (std::shared_ptr<API::GeometryObject>& o: model->geometry_objects) {

    // set surface region parents
    for (auto& sr: o->surface_regions) {
      // not using shared pointers here, any attempt so far resulted in bad_weak_ptr exception
      // this is safe because the geometry object (parent) has a reference to the surface region
      sr->parent = o.get();
    }

    MCell::GeometryObject& obj = p.add_uninitialized_geometry_object(world->get_next_geometry_object_id());

    obj.name = o->name;
    obj.parent_name = ""; // empty, we do not really care
    o->geometry_object_id = obj.id;

    if (is_set(o->initial_color)) {
      // set default color
      obj.default_color = o->initial_color->rgba;
    }

    // vertices
    // remember the "offset" from the first vertex in the target partition
    o->first_vertex_index = p.get_geometry_vertex_count();
    for (size_t i = 0; i < o->vertex_list.size(); i++) {
      // add to partition and remember its index
      // must use rcp_length_unit to be identical to mcell4 with mdl
      vertex_index_t vi =
          p.add_geometry_vertex(o->get_vertex_in_internal_units(i, world->config.rcp_length_unit));
      o->vertex_indices.push_back(vi);
    }

    // walls (their indices were checked in check_geometry_objects)
    o->first_wall_index = p.get_walls().size();
    for (size_t i = 0; i < o->wall_list.size(); i++) {
      wall_index_t wi = convert_wall_and_add_to_geom_object(*o, i, p, obj);
      o->wall_indices.push_back(wi);
    }

    // link the walls from the object's MeshTable, kept since check_geometry_objects
    auto check_it = mesh_checks.find(o.get());
    release_assert(check_it != mesh_checks.end() && check_it->second.table_built);
    const MeshUtils::MeshTable& table = check_it->second.table;
    obj.link_walls(p, table);

    vector<region_index_t> region_indices;
    // region "ALL"
    MCell::Region reg_all;
    reg_all.init_from_whole_geom_object(obj);
    reg_all.init_border_edges(obj, table);
    reg_all.id = world->get_next_region_id();

    // TODO: move surf class handling code to a function and share with convert_surface_region
    if (is_set(o->surface_class)) {
      if (o->surface_class->species_id == SPECIES_ID_INVALID) {
        throw RuntimeError("Geometry object " + o->name + " is using surface class " + o->surface_class->name +
            " but this surface class was not added to the model. To add it, use method Model.add_surface_class or Subsystem.add_surface_class.");
      }
      reg_all.species_id = o->surface_class->species_id;
    }
    if (is_set(o->initial_surface_releases)) {
      convert_initial_surface_releases(o->initial_surface_releases, reg_all.initial_region_molecules);
    }

    region_index_t ri_all = p.add_region_and_set_its_index(reg_all);
    region_indices.push_back(ri_all);

    // we must remember that this region represents the whole object
    obj.encompassing_region_id = reg_all.id;

    // regions from surface areas
    // mcell3 stores the regions in reverse, so we can too...
    // (maybe change this in the mcell3 converter)
    for (int k = (int)o->surface_regions.size() - 1; k >= 0; k--) {
      std::shared_ptr<SurfaceRegion> surface_region = o->surface_regions[k];
      region_index_t ri = convert_surface_region(p, *surface_region, *o, obj, table);
      region_indices.push_back(ri);

      // also set colors if they were specified
      if (is_set(surface_region->initial_color)) {
        rgba_t color = surface_region->initial_color->rgba;
        for (wall_index_t wi: surface_region->wall_indices) {
          obj.wall_specific_colors[o->get_partition_wall_index(wi)] = color;
        }
      }
    }

    // also set regions for walls
    for (wall_index_t wi: obj.wall_indices) {
      MCell::Wall& w = p.get_wall(wi);

      for (region_index_t ri: region_indices) {
        MCell::Region& reg = p.get_region(ri);
        if (reg.walls_and_edges.count(wi) == 1) {
          w.regions.insert(ri);
          obj.regions.insert(ri);
        }
      }
    }

    // the object's walls are linked and its regions have their borders; the
    // object keeps its checks for the run
    obj.first_vertex_index = o->first_vertex_index;
    obj.set_mesh_check(make_shared<const MeshUtils::MeshCheck>(std::move(check_it->second)));
    mesh_checks.erase(check_it);

    // set MCell:GeometryObject compartment ids
    if (o->is_bngl_compartment) {
      assert(o->vol_compartment_id != BNG::COMPARTMENT_ID_INVALID &&
          o->vol_compartment_id != BNG::COMPARTMENT_ID_NONE
      );

      obj.vol_compartment_id = o->vol_compartment_id;

      if (is_set(o->surface_compartment_name)) {
        assert(o->surf_compartment_id != BNG::COMPARTMENT_ID_INVALID);
        obj.surf_compartment_id = o->surf_compartment_id;
      }
    }
  }

  convert_clamps();

  for (MCell::GeometryObject& obj: p.get_geometry_objects()) {
    obj.initialize_is_fully_transparent(p);
  }

  // check overlapped walls
  // uses random generator state
  if (world->config.check_overlapped_walls) {
    bool ok = world->check_for_overlapped_walls();
    if (!ok) {
      throw ValueError("Walls in geometry overlap, more details were printed in the previous message.");
    }
  }

  // check that no overlapped object is a BNGL compartment
  for (MCell::GeometryObject& obj: p.get_geometry_objects()) {
    if (obj.has_overlapped_walls && obj.vol_compartment_id != BNG::COMPARTMENT_ID_NONE) {
      throw ValueError("Overlapped geometry object " + obj.name + " is set to be a BNGL compartment, this is not allowed.");
    }
  }

  p.finalize_walls();
}


void MCell4Converter::check_surface_compartment_name_collision(const std::string& surface_compartment_name) {
  for (std::shared_ptr<API::GeometryObject>& o: model->geometry_objects) {
    for (std::shared_ptr<API::SurfaceRegion>& s: o->surface_regions) {
      // o->wall_indices contains all the walls (with values counted from 0), so if size is the same
      // the contents are the same
      if (s->name == surface_compartment_name && o->wall_list.size() != s->wall_indices.size()) {
        throw RuntimeError("Geometry object's " + o->name + " surface region " + s->name + " uses the same name "
            "as a compartment, but the surface region does not represent the whole surface of the object. "
            "This is not allowed because it would lead to inconsistencies when comparing to BNGL variant of the model. "
            "Please use a different name either for the surface region or for the compartment.");
      }
    }
  }
}


void MCell4Converter::check_compartments_watertight(
    const std::vector<std::shared_ptr<API::GeometryObject>>& compartment_objects) {

  // whether a compartment faces outward is checked with the other uses, in
  // check_usage
  MeshUtils::UsageErrors errors(world->config.get_geometry_report_file_name());
  for (const std::shared_ptr<API::GeometryObject>& o: compartment_objects) {
    const auto it = mesh_checks.find(o.get());
    release_assert(it != mesh_checks.end());
    errors.add(o->name, it->second, MeshUtils::USE_COMPARTMENT, "");
  }
  const std::string stop = errors.finish();
  if (!stop.empty()) {
    throw ValueError(stop);
  }
}


void MCell4Converter::check_usage() {
  const std::string stop = MeshUtils::check_usage(world);
  if (!stop.empty()) {
    throw ValueError(stop);
  }
}


void MCell4Converter::convert_compartments() {
  // we determine the hierarchy of compartments here since all
  // we have are geometry objects

  // volume of compartments is not set
  BNG::BNGData& bng_data = world->bng_engine.get_data();

  vector<std::shared_ptr<API::GeometryObject>> compartment_objects;
  for (std::shared_ptr<API::GeometryObject>& o: model->geometry_objects) {
    if (o->is_bngl_compartment) {
      compartment_objects.push_back(o);
    }
  }

  // the tree needs watertight compartments
  check_compartments_watertight(compartment_objects);

  // set hierarchy of compartments, from the vertices in internal units
  // (rcp_length_unit was set by convert_simulation_setup)
  set_parent_and_children_compartments(compartment_objects, world->config.rcp_length_unit, mesh_checks);

  for (std::shared_ptr<API::GeometryObject>& o: compartment_objects) {

    BNG::Compartment bng_comp3d;
    bng_comp3d.name = o->name;
    bng_comp3d.is_3d = true;
    BNG::compartment_id_t comp3d_id = bng_data.add_compartment(bng_comp3d);
    o->vol_compartment_id = comp3d_id;

    // unlike as in BNG, we do not require that the only child of a 3d compartment is 2d compartment,
    // 2d compartments can be skipped completely
    if (is_set(o->surface_compartment_name)) {
      // check that there is no SurfaceRegion with this name
      // this might be supported one day but now the surface compartment must be the whole
      // surface of the object, reported in redmine as #28
      check_surface_compartment_name_collision(o->surface_compartment_name);


      BNG::Compartment bng_comp2d;
      bng_comp2d.name = o->surface_compartment_name;
      bng_comp2d.is_3d = false;

      // the only child of a 2D compartment is the 3D compartment it encompasses
      bng_comp2d.children_compartments.insert(comp3d_id);

      BNG::compartment_id_t comp2d_id = bng_data.add_compartment(bng_comp2d);
      o->surf_compartment_id = comp2d_id;

      // if a 2d compartment is defined, it is the parent of the 3D compartment
      bng_data.get_compartment(comp3d_id).parent_compartment_id = comp2d_id;
    }
  }

  // now define their parents and children
  for (std::shared_ptr<API::GeometryObject>& o: compartment_objects) {

    BNG::Compartment* bng_comp3d;

    bng_comp3d = bng_data.find_compartment(o->name);
    release_assert(bng_comp3d != nullptr);

    for (const std::shared_ptr<API::GeometryObject>& child: o->child_compartments) {
      BNG::Compartment* bng_comp_child;

      // the direct child is the 2d compartment if defined, 3d compartment otherwise
      if (is_set(child->surface_compartment_name)) {
        bng_comp_child = bng_data.find_compartment(child->surface_compartment_name);
        release_assert(bng_comp_child != nullptr);
      }
      else {
        bng_comp_child = bng_data.find_compartment(child->name);
        release_assert(bng_comp_child != nullptr);
      }

      bng_comp3d->children_compartments.insert(bng_comp_child->id);
      bng_comp_child->parent_compartment_id = bng_comp3d->id;
    }
  }
}


static MCell::RegionExprOperator convert_region_node_type(API::RegionNodeType t) {
  switch (t) {
    case API::RegionNodeType::LEAF_GEOMETRY_OBJECT:
      return MCell::RegionExprOperator::LEAF_GEOMETRY_OBJECT;
    case API::RegionNodeType::LEAF_SURFACE_REGION:
      return MCell::RegionExprOperator::LEAF_SURFACE_REGION;
    case API::RegionNodeType::UNION:
      return MCell::RegionExprOperator::UNION;
    case API::RegionNodeType::DIFFERENCE:
      return MCell::RegionExprOperator::DIFFERENCE;
    case API::RegionNodeType::INTERSECT:
      return MCell::RegionExprOperator::INTERSECT;
    default:
      assert(false);
      return MCell::RegionExprOperator::INVALID;
  }
}


RegionExprNode* MCell4Converter::convert_region_expr_recursively(
    const shared_ptr<API::Region>& region,
    const bool is_vol,
    const bool release_not_count, // for error message purposes
    MCell::RegionExpr& region_expr
) {
  string msg_detail;
  if (release_not_count) {
    msg_detail = S(" referenced by a ") + NAME_CLASS_RELEASE_SITE + " object";
  }
  else {
    msg_detail = S(" referenced by a ") + NAME_CLASS_COUNT + " object";
  }

  assert(is_set(region));
  if (region->node_type == RegionNodeType::LEAF_GEOMETRY_OBJECT) {
    shared_ptr<API::GeometryObject> geometry_object = dynamic_pointer_cast<API::GeometryObject>(region);
    assert(is_set(geometry_object));
    if (is_vol) {
      if (geometry_object->geometry_object_id == GEOMETRY_OBJECT_ID_INVALID) {
        throw RuntimeError("Could not find geometry object with name " + geometry_object->name + msg_detail +
            ", it might not have been added to the model.");
      }

      return region_expr.create_new_expr_node_leaf_geometry_object(geometry_object->geometry_object_id);
    }
    else {
      const MCell::Region* reg = world->find_region_by_name(geometry_object->name + MCell::REGION_ALL_SUFFIX_W_COMMA);
      if (reg == nullptr) {
        throw RuntimeError("Could not find region representing object with name " + geometry_object->name + msg_detail +
            ", it might not have been added to the model.");
      }
      return region_expr.create_new_expr_node_leaf_surface_region(reg->id);
    }
  }
  else if (region->node_type == RegionNodeType::LEAF_SURFACE_REGION) {
    if (is_vol) {
      // TODO: message needs more details
      string msg;
      if (release_not_count) {
        msg = "Cannot release volume molecule onto a surface region .";
      }
      else {
        msg = "Cannot count volume molecules or reactions on a surface region .";
      }

      throw RuntimeError(msg + "The problematic region is:\n" + region->to_str());
    }

    shared_ptr<API::SurfaceRegion> surface_region = dynamic_pointer_cast<API::SurfaceRegion>(region);
    assert(is_set(surface_region));
    const MCell::Region* reg = world->find_region_by_name(surface_region->parent->name + "," + surface_region->name);
    if (reg == nullptr) {
      throw RuntimeError("Could not find region with name " + surface_region->parent->name + msg_detail +
          ", it might not have been added to the model.");
    }
    return region_expr.create_new_expr_node_leaf_surface_region(reg->id);
  }
  else {
    return region_expr.create_new_region_expr_node_op(
        convert_region_node_type(region->node_type),
        convert_region_expr_recursively(region->left_node, is_vol, release_not_count, region_expr),
        convert_region_expr_recursively(region->right_node, is_vol, release_not_count, region_expr)
    );
  }
}


void MCell4Converter::convert_rel_site_region_expr(API::ReleaseSite& rel_site, MCell::ReleaseEvent* rel_event) {

  const BNG::Species& species = world->get_all_species().get(rel_event->species_id);

  if (rel_site.shape == Shape::COMPARTMENT && !is_set(rel_site.complex->compartment_name)) {
    // this should not happen
    throw RuntimeError("Compartment for release site " + rel_site.name + " was not set.");
  }

  if (rel_site.shape == Shape::REGION_EXPR) {
    if (!is_set(rel_site.region)) {
      throw RuntimeError("Region for release site " + rel_site.name + " was not set.");
    }
    rel_event->region_expr.root = convert_region_expr_recursively(
        rel_site.region, species.is_vol(), true, rel_event->region_expr);

    // add intersection with compartment if this is a volume compartment
    if (is_set(rel_site.complex->compartment_name)) {
      // TODO: how to handle surface compartment intersection?
      // obj is nullptr when this is not a volume compartment
      const auto& obj = model->find_volume_compartment_object(rel_site.complex->compartment_name);
      if (is_set(obj)) {
        auto region = model->get_compartment_region(rel_site.complex->compartment_name);
        RegionExprNode* compartment_region = convert_region_expr_recursively(
            region, species.is_vol(), true, rel_event->region_expr);

        // overwrite region expr with intersection with compartment
        rel_event->region_expr.root = rel_event->region_expr.create_new_region_expr_node_op(
            RegionExprOperator::INTERSECT,
            rel_event->region_expr.root,
            compartment_region
        );
      }
    }
  }
  else if (rel_site.shape == Shape::COMPARTMENT) {
    if (!is_set(rel_site.complex->compartment_name)) {
      throw RuntimeError("Compartment for release site " + rel_site.name + " was not set.");
    }

    // make region that represents the compartment
    auto region = model->get_compartment_region(rel_site.complex->compartment_name);
    if (!is_set(region)) {
      throw RuntimeError("Compartment " + rel_site.complex->compartment_name + " for " + rel_site.name + " was not found.");
    }

    rel_event->region_expr.root = convert_region_expr_recursively(
        region, species.is_vol(), true, rel_event->region_expr);
  }


  // also set llf and urb; whether the region's objects are watertight is a
  // usage error (MeshUtils::check_usage)
  bool ok = Geometry::compute_region_expr_bounding_box(world, rel_event->region_expr.root, rel_event->region_llf, rel_event->region_urb);
  release_assert(ok);
}



void MCell4Converter::convert_molecule_list(
    const std::vector<std::shared_ptr<MoleculeReleaseInfo>>& molecule_list,
    const std::string& rel_site_name,
    MCell::ReleaseEvent* rel_event) {

  for (auto& item: molecule_list) {
    MCell::SingleMoleculeReleaseInfo info;

    info.species_id = get_species_id_for_complex(
        *item->complex, S(NAME_CLASS_RELEASE_SITE) + " '" + rel_site_name + "'");

    assert(item->location.size() == 3);
    info.pos.x = item->location[0] * world->config.rcp_length_unit;
    info.pos.y = item->location[1] * world->config.rcp_length_unit;
    info.pos.z = item->location[2] * world->config.rcp_length_unit;
    bool is_vol = world->get_all_species().get(info.species_id).is_vol();
    info.orientation = convert_api_orientation(item->complex->orientation, true, is_vol); // not set is not allowed

    if (world->get_all_species().get(info.species_id).is_vol() &&
        rel_event->orientation != ORIENTATION_NONE && rel_event->orientation != ORIENTATION_NOT_SET) {
      throw ValueError(
          S(NAME_CLASS_RELEASE_SITE) + " " + rel_site_name + " releases a volume molecule but orientation is set.");
    }

    rel_event->molecule_list.push_back(info);
  }
}


MCell::ReleaseEvent* MCell4Converter::convert_single_release_event(
    const std::shared_ptr<API::ReleaseSite>& r) {

  MCell::ReleaseEvent* rel_event = new ReleaseEvent(world);

  rel_event->release_site_name = r->name;

  if (!is_set(r->molecule_list)) {

    assert(is_set(r->complex));
    rel_event->species_id = get_species_id_for_complex(
        *r->complex, S(NAME_CLASS_RELEASE_SITE) + " '" + r->name + "'");

    bool is_vol = world->get_all_species().get(rel_event->species_id).is_vol();
    rel_event->orientation = convert_api_orientation(r->complex->orientation, true, is_vol);

    if (world->get_all_species().get(rel_event->species_id).is_surf() &&
        rel_event->orientation != ORIENTATION_UP && rel_event->orientation != ORIENTATION_DOWN &&
        rel_event->orientation != ORIENTATION_NONE) { // none = random orientation
      throw ValueError(
          S(NAME_CLASS_RELEASE_SITE) + " " + r->name +
          " releases a surface molecule but orientation is not set to a valid value.");
    }

    if (is_vol &&
        rel_event->orientation != ORIENTATION_NONE && rel_event->orientation != ORIENTATION_NOT_SET) {
      throw ValueError(
          S(NAME_CLASS_RELEASE_SITE) + " " + r->name +
          " releases a volume molecule but orientation is set.");
    }
  }

  rel_event->delay = r->release_time / world->config.time_unit;

  // release pattern
  if (is_set(r->release_pattern)) {
    API::ReleasePattern rp = *r->release_pattern;
    rel_event->number_of_trains = rp.number_of_trains;
    rel_event->train_interval = rp.train_interval / world->config.time_unit;
    rel_event->train_duration = rp.train_duration / world->config.time_unit;
    rel_event->release_interval = rp.release_interval / world->config.time_unit;
  }

  // release_number_method
  if (is_set(r->number_to_release)) {
    // stored as int (negative numbers remove molecules)
    if (r->number_to_release > static_cast<double>(INT32_MAX)) {
      throw ValueError(S("Value ") + to_string(r->number_to_release) + " for " +
          NAME_NUMBER_TO_RELEASE + " of a " + NAME_CLASS_RELEASE_SITE + " '" + r->name +
          "' is too high, the maximum allowed is " + to_string(INT32_MAX) + ".");
    }
    if (r->number_to_release < -static_cast<double>(INT32_MAX)) {
      throw ValueError(S("Value ") + to_string(r->number_to_release) + " for " +
          NAME_NUMBER_TO_RELEASE + " of a " + NAME_CLASS_RELEASE_SITE + " '" + r->name +
          "' is too low, the minimum allowed is -" + to_string(INT32_MAX) + ".");
    }

    rel_event->release_number_method = ReleaseNumberMethod::CONST_NUM;
    rel_event->release_number = static_cast<int>(r->number_to_release);
  }
  else if (is_set(r->density)) {
    rel_event->release_number_method = ReleaseNumberMethod::DENSITY_NUM;
    rel_event->concentration = r->density;
  }
  else if (is_set(r->concentration)) {
    rel_event->release_number_method = ReleaseNumberMethod::CONCENTRATION_NUM;
    rel_event->concentration = r->concentration;
  }
  else if (is_set(r->molecule_list)) {
    rel_event->release_number_method = ReleaseNumberMethod::CONST_NUM;
    convert_molecule_list(r->molecule_list, r->name, rel_event);
  }
  else {
    throw RuntimeError(
        S("The only supported release number type now is constant number specified with ") + NAME_NUMBER_TO_RELEASE + "."
    );
  }

  // release_shape
  switch (r->shape) {
    case Shape::SPHERICAL:
      rel_event->release_shape = ReleaseShape::SPHERICAL;
      assert(r->location.size() == 3);
      rel_event->location = Vec3(r->location) * world->config.rcp_length_unit;
      rel_event->diameter = r->site_diameter * world->config.rcp_length_unit;
      break;
    case Shape::REGION_EXPR:
    case Shape::COMPARTMENT: {
        rel_event->release_shape = ReleaseShape::REGION;
        convert_rel_site_region_expr(*r, rel_event);
        bool ok = rel_event->initialize_walls_for_release();
        if (!ok) {
          throw RuntimeError("Only simple surface regions are supported for surface releases currently, error for " + r->name + ".");
        }
      }
      break;
    case Shape::LIST:
      rel_event->release_shape = ReleaseShape::LIST;
      rel_event->diameter = r->site_diameter * world->config.rcp_length_unit;
      break;
      rel_event->release_shape = ReleaseShape::REGION;
      break;
    default:
      // should be caught earlier
      throw RuntimeError(S("The only supported shapes now are ") +
          NAME_EV_SPHERICAL + ", " + NAME_EV_REGION_EXPR + ", " + NAME_EV_COMPARTMENT + " and " + NAME_EV_LIST + ".");
  }

  rel_event->release_probability = r->release_probability;

  return rel_event;
}


void MCell4Converter::convert_release_events() {
  // on a model that loaded a checkpoint, the release sites that load_checkpoint
  // didn't find in it, or that name other species than they did then, are converted after
  // the restore (decision 10B of 2026-12-08)
  const bool resuming = model->get_checkpoint_state() != nullptr;
  for (std::shared_ptr<API::ReleaseSite>& r: model->release_sites) {
    if (resuming && !model->is_unchanged_checkpoint_release_site(r)) {
      deferred_release_sites.push_back(r);
      continue;
    }
    world->scheduler.schedule_event(convert_release_event(r));
  }
}


// to be scheduled by the caller
MCell::ReleaseEvent* MCell4Converter::convert_release_event(const std::shared_ptr<API::ReleaseSite>& r) {
  MCell::ReleaseEvent* rel_event = convert_single_release_event(r);
  rel_event->update_event_time_for_next_scheduled_time();
  return rel_event;
}


static void set_geometry_objects_are_used_in_mol_rxn_counts_recursively(
    World* world, MCell::RegionExprNode* node) {

  if (node->op == RegionExprOperator::LEAF_GEOMETRY_OBJECT) {
    world->get_geometry_object(node->geometry_object_id).set_is_used_in_mol_rxn_counts();
  }
  else if (node->has_binary_op()) {
    set_geometry_objects_are_used_in_mol_rxn_counts_recursively(world, node->left);
    set_geometry_objects_are_used_in_mol_rxn_counts_recursively(world, node->right);
  }
  else {
    release_assert(false && "Surface regions cannot be used here");
  }
}


// appends new term to the vector terms, does not clear it
void MCell4Converter::convert_count_term_leaf_and_init_counting_flags(
    const std::shared_ptr<API::CountTerm> ct,
    const int sign,
    MolOrRxnCountTermVector& terms
) {
  MCell::MolOrRxnCountTerm res;
  res.sign_in_expression = sign;

  assert(is_set(ct));
  assert(ct->node_type == API::ExprNodeType::LEAF);

  if (is_set(ct->species_pattern) || is_set(ct->molecules_pattern)) {

    if (is_set(ct->species_pattern)) {
      res.species_pattern_type = SpeciesPatternType::SpeciesPattern;
      res.species_molecules_pattern = bng_converter.convert_complex(*ct->species_pattern, true);
    }
    else {
      res.species_pattern_type = SpeciesPatternType::MoleculesPattern;
      res.species_molecules_pattern = bng_converter.convert_complex(*ct->molecules_pattern, true);
    }

    // to maintain compatibility with BioNetGen counting, we must remove the primary compartment
    // from elementary molecules and keep it separately, e.g.: pattern @PM:V(s!1).S(v!1)
    // which is after being read from BNGL in reality V(s!1)@PM.S(v!1)@PM must match
    // V(s!1)@CP.S(v!1)@PM, therefore if we make the pattern to be V(s!1).S(v!1) + PM, it will match
    res.primary_compartment_id = res.species_molecules_pattern.get_primary_compartment_id();
    res.species_molecules_pattern.remove_compartment_from_elem_mols(res.primary_compartment_id);

    bool is_vol = res.species_molecules_pattern.is_vol();
    string name = res.species_molecules_pattern.to_str();

    res.orientation = res.species_molecules_pattern.get_orientation();

    if (is_set(ct->region)) {
      if (is_vol) {
        res.type = MCell::CountType::EnclosedInVolumeRegion;
        res.region_expr.root = convert_region_expr_recursively(ct->region, is_vol, false, res.region_expr);

        // and also mark the objects that we are counting molecules inside
        set_geometry_objects_are_used_in_mol_rxn_counts_recursively(world, res.region_expr.root);
      }
      else {
        // surf mols
        res.type = MCell::CountType::PresentOnSurfaceRegion;
        res.region_expr.root = convert_region_expr_recursively(ct->region, is_vol, false, res.region_expr);

        // these are only surface regions and there is no need to set that they are counted
      }
    }
    else {
      res.type = MCell::CountType::EnclosedInWorld;
    }
  }
  else if (is_set(ct->reaction_rule))
  {
    assert(!is_set(ct->reaction_rule->rev_rate));
    res.rxn_rule_id = ct->reaction_rule->fwd_rxn_rule_id;

    // is this a surface rxn? -> at least one of the reactants is a surface mol
    BNG::RxnRule* rxn = world->get_all_rxns().get(res.rxn_rule_id);

    if (is_set(ct->region)) {

      // TODO: what about counting reactions with surface classes?
      bool is_vol = !rxn->is_surf_rxn();

      if (is_vol) {
        // volume reaction
        res.type = MCell::CountType::RxnCountInVolumeRegion;
        rxn->set_is_counted_in_volume_regions();

        res.region_expr.root = convert_region_expr_recursively(ct->region, is_vol, false, res.region_expr);
        set_geometry_objects_are_used_in_mol_rxn_counts_recursively(world, res.region_expr.root);
      }
      else {
        // surface reaction
        res.type = MCell::CountType::RxnCountOnSurfaceRegion;
        rxn->set_is_counted_on_surface_regions();

        res.region_expr.root = convert_region_expr_recursively(ct->region, is_vol, false, res.region_expr);

        // these are only surface regions and there is no need to set that they are counted
      }
    }
    else {
      res.type = MCell::CountType::RxnCountInWorld;
      rxn->set_is_counted_in_world();
    }

    // remember the initial reactions count when resuming from a checkpoint, default is 0
    res.initial_reactions_count = ct->initial_reactions_count;
  }
  else {
    assert(false);
  }

  terms.push_back(res);
}


void MCell4Converter::convert_count_terms_recursively(
    const std::shared_ptr<API::Count> count, // only for warning printouts
    const std::shared_ptr<API::CountTerm> ct,
    const int sign,
    MCell::MolOrRxnCountItem& info
) {
  assert(is_set(ct));

  if (ct->node_type == API::ExprNodeType::LEAF) {
    convert_count_term_leaf_and_init_counting_flags(ct, sign, info.terms);
  }
  else if (ct->node_type == API::ExprNodeType::ADD || ct->node_type == API::ExprNodeType::SUB) {
    if (is_set(ct->region)) {
      warns() << "Object " << NAME_CLASS_COUNT << " with " << NAME_NAME << " '" << count->name <<
          "' and " << NAME_FILE_NAME << " '" << count->file_name << "' uses a " << NAME_CLASS_COUNT_TERM <<
          " that has a " << NAME_REGION << " set. This region will be ignored because regions are allowed" <<
          " only for leaf " << NAME_CLASS_COUNT_TERM << " objects.\n" <<
          "This is the problematic " << NAME_CLASS_COUNT << " object:\n" <<
          count->to_str() << "\n" <<
          "-- end of warning message reporting ignored region --\n";
    }

    convert_count_terms_recursively(count, ct->left_node, sign, info);

    int next_sign;
    if (ct->node_type == API::ExprNodeType::SUB) {
      next_sign = -sign;
    }
    else {
      next_sign = sign;
    }

    convert_count_terms_recursively(count, ct->right_node, next_sign, info);
  }
  else {
    // cannot really happen
    throw RuntimeError("Invalid node_type in CountTerm.");
  }
}


void MCell4Converter::convert_mol_or_rxn_count_events_and_init_counting_flags() {

  // a resume from a checkpoint that Model.load_checkpoint loaded continues the
  // count files, which Model.initialize() cut back to their sizes at the save
  const bool append_to_count_files =
      model->config.append_to_count_output_data || model->get_checkpoint_state() != nullptr;

  // collect counts with gdat format outputting to the same file
  std::map<std::string, vector<uint>> gdat_filename_to_count_indices;
  for (uint i = 0 ; i < model->counts.size(); i++) {
    std::shared_ptr<API::Count>& c = model->counts[i];

    // set default file_name if not set
    c->file_name = c->get_file_name_or_default(model->config.seed);

    if (c->output_format == CountOutputFormat::AUTOMATIC_FROM_EXTENSION) {
      throw RuntimeError(S(NAME_CLASS_COUNT) + "'s " + NAME_OUTPUT_FORMAT + " must not be " +
          NAME_ENUM_COUNT_OUTPUT_FORMAT + "." + NAME_EV_AUTOMATIC_FROM_EXTENSION + " when the model is initialized. "
          "The automatic detection should have already happened.");
    }

    if (c->output_format != CountOutputFormat::GDAT) {
      continue;
    }

    auto it = gdat_filename_to_count_indices.find(c->file_name);
    if (it == gdat_filename_to_count_indices.end()) {
      gdat_filename_to_count_indices[c->file_name].push_back(i);
    }
    else {
      it->second.push_back(i);
    }
  }

  // create GDAT output buffers
  std::map<std::string, pair<count_buffer_id_t, uint>> gdat_count_name_to_buffer_id_and_column_index;
  for (const auto& pair_fname_indices: gdat_filename_to_count_indices) {
    // prepare names for this single gdat buffer
    // also check that the sampling interval is the same
    assert(pair_fname_indices.second.size() >= 1);
    double every_n_timesteps = model->counts[pair_fname_indices.second[0]]->every_n_timesteps;

    vector<string> names;
    for (uint i: pair_fname_indices.second){
      std::shared_ptr<API::Count>& c = model->counts[i];

      if (c->every_n_timesteps != every_n_timesteps) {
        throw RuntimeError(S("When multiple ") + NAME_CLASS_COUNT + " objects output to the same .gdat file, " +
            "their sampling intervals set by " + NAME_EVERY_N_TIMESTEPS + " must be identical, error for " +
            c->name + ".");
      }

      names.push_back(c->name);
    }

    count_buffer_id_t buffer_id =
        world->create_gdat_count_buffer(
            pair_fname_indices.first, names,
            API::DEFAULT_COUNT_BUFFER_SIZE, append_to_count_files);

    // these are local column indices and must start from 0
    for (uint i = 0; i < pair_fname_indices.second.size(); i++){
      // however tpo get the count we must use the global index
      std::shared_ptr<API::Count>& c = model->counts[pair_fname_indices.second[i]];
      gdat_count_name_to_buffer_id_and_column_index[c->name] = make_pair(buffer_id, i);
    }
  }

  // and convert the count objects
  for (const std::shared_ptr<API::Count>& c: model->counts) {
    MCell::MolOrRxnCountEvent* count_event = new MCell::MolOrRxnCountEvent(world);

    count_event->event_time = 0;
    count_event->periodicity_interval = round_f(c->every_n_timesteps + EPS);

    // create buffer
    vector<string> column_names = {c->name};
    count_buffer_id_t buffer_id;
    uint column_index;

    if (c->output_format == CountOutputFormat::DAT) {
      buffer_id = world->create_dat_count_buffer(
            c->file_name, API::DEFAULT_COUNT_BUFFER_SIZE, append_to_count_files);
      column_index = 0;
    }
    else {
      auto it = gdat_count_name_to_buffer_id_and_column_index.find(c->name);
      assert(it != gdat_count_name_to_buffer_id_and_column_index.end());
      buffer_id = it->second.first;
      column_index = it->second.second;
    }

    MCell::MolOrRxnCountItem info(buffer_id, column_index);

    // process count terms
    convert_count_terms_recursively(c, c->expression, +1, info);

    info.multiplier = c->multiplier;

    // having multiple MolOrRxnCountInfo per MolOrRxnCountEvent
    // was useful for MCell3 conversion, however for pymcell4 each count is a separate event
    count_event->add_mol_count_item(info);

    // remember for get_current_value calls
    c->count_event = count_event;

    if (c->every_n_timesteps > 0) {
      // 0 means that the event won't be ever rescheduled,
      // if it were added to the schedule it would be executed once and then deleted
      world->scheduler.schedule_event(count_event);
    }
    else {
      world->add_unscheduled_count_event(count_event);
    }
  }
}


void MCell4Converter::convert_viz_output_events() {
  // on a model that loaded a checkpoint, the visualization outputs that
  // load_checkpoint didn't find in it, or that name other species than they did then, are
  // converted after the restore (decision 10B of 2026-12-08)
  const bool resuming = model->get_checkpoint_state() != nullptr;
  for (std::shared_ptr<API::VizOutput>& v: model->viz_outputs) {
    if (resuming && !model->is_unchanged_checkpoint_viz_output(v)) {
      deferred_viz_outputs.push_back(v);
      continue;
    }
    world->scheduler.schedule_event(convert_viz_output_event(*v));
  }
}


// to be scheduled by the caller
MCell::VizOutputEvent* MCell4Converter::convert_viz_output_event(API::VizOutput& viz_output) {
  API::VizOutput* v = &viz_output;
  MCell::VizOutputEvent* viz_event = new VizOutputEvent(world);

  viz_event->event_time = 0.0;
  viz_event->periodicity_interval = round_f(v->every_n_timesteps + EPS);
  viz_event->viz_mode = convert_viz_mode(v->mode);

  if (!is_set(v->output_files_prefix)) {
    v->output_files_prefix = get_default_viz_output_files_prefix(model->config.seed);
  }
  viz_event->file_prefix_name = v->output_files_prefix;

  if (is_set(v->species_list)) {
    for (std::shared_ptr<API::Species>& s: v->species_list) {
      viz_event->species_ids_to_visualize.insert(
          get_species_id(*s, NAME_CLASS_VIZ_OUTPUT, NAME_SPECIES_LIST));
    }
  }
  else {
    viz_event->visualize_all_species = true;
  }

  return viz_event;
}


// sets up data loaded from checkpoint, must be run after all events were added to the scheduler
// rng state is set after model initialization in Model::initialize
void MCell4Converter::convert_initial_iteration_and_time_and_move_scheduler_time() {

  if ((model->config.initial_iteration != 0) != (model->config.initial_time != 0)) {
    throw RuntimeError(S("Both ") + NAME_INITIAL_ITERATION + " and " + NAME_INITIAL_TIME +
        " must be either 0 or both must be greater than 0.");
  }

  world->stats.set_current_iteration(model->config.initial_iteration);

  // skips all events, fails if some periodic events are scheduled
  world->scheduler.skip_events_up_to_time(
      world->config.get_simulation_start_time()
  );
}


void MCell4Converter::add_ctrl_c_termination_event() {
  MCell::CustomFunctionCallEvent<World*>* event =
      new CustomFunctionCallEvent<World*>(check_ctrl_c, world);

  event->event_time = world->config.get_simulation_start_time();
  event->periodicity_interval = 1;

  world->scheduler.schedule_event(event);
}


void MCell4Converter::check_all_mol_types_have_diffusion_const() {
  for (const BNG::ElemMolType& mt: world->bng_engine.get_data().get_elem_mol_types()) {
    if (!mt.is_reactive_surface() && mt.D == FLT_INVALID) {
      throw RuntimeError("Molecule type '" + mt.name + "' does not have its diffusion constant specified.");
    }
  }
}


// must be called after world initialization
void MCell4Converter::convert_after_init() {
  std::shared_ptr<CheckpointStateReader> checkpoint_state = model->get_checkpoint_state();
  if (checkpoint_state) {
    // Model::initialize refuses Config.initial_rng_state and Model.checkpointed_molecules
    // together with Model.load_checkpoint
    restore_checkpoint_state(*checkpoint_state);
    // the changes made before initialize(), as changes after it would reach the
    // restored state; they draw no random numbers
    apply_rate_changes_and_new_rules();
    convert_deferred_objects();
  }
  else {
    convert_rng_state();
    convert_checkpointed_molecules();
  }
}


void MCell4Converter::convert_rng_state() {
  if (!is_set(model->config.initial_rng_state)) {
    return; // nothing to do
  }

  std::shared_ptr<RngState>& src = model->config.initial_rng_state;
  rng_state& dst = world->rng;

  dst.randcnt = src->randcnt;
  dst.aa = src->aa;
  dst.bb = src->bb;
  dst.cc = src->cc;

  assert(RANDSIZ == RNG_SIZE);
  assert(src->randslr.size() == RNG_SIZE);
  std::copy(src->randslr.begin(), src->randslr.end(), dst.randrsl);

  assert(src->mm.size() == RNG_SIZE);
  std::copy(src->mm.begin(), src->mm.end(), dst.mm);

  dst.rngblocks = src->rngblocks;
}


void MCell4Converter::convert_checkpointed_molecules() {
  // single partition for now
  Partition& p = world->get_partition(PARTITION_ID_INITIAL);

  uint_set<MCell::molecule_id_t> used_mol_ids;

  // add each mol
  for (const shared_ptr<BaseChkptMol>& m: model->checkpointed_molecules) {
    MCell::Molecule res_m;

    // base data
    if (used_mol_ids.count(m->id) != 0) {
      throw RuntimeError("Checkpointed molecule with ID " + to_string(m->id) + " was already added.");
    }

    res_m.id = m->id;

    if (m->species->species_id == SPECIES_ID_INVALID) {
      throw RuntimeError("Species " + m->species->name + " for checkpointed molecule is not present in the model.");
    }
    res_m.species_id = m->species->species_id;

    // TODO: check that the times are not in the past
    res_m.diffusion_time = m->diffusion_time / world->config.time_unit;
    res_m.birthday = m->birthday / world->config.time_unit;

    // TODO: check that the flags make sense
    res_m.flags = m->flags;

    if (is_set(m->unimol_rxn_time)) {
      res_m.unimol_rxn_time = m->unimol_rxn_time / world->config.time_unit;
    }
    else {
      res_m.unimol_rxn_time = TIME_INVALID;
    }

    if (m->type == MoleculeType::VOLUME) {
      res_m.reset_vol_data();

      const shared_ptr<ChkptVolMol>& vm = dynamic_pointer_cast<ChkptVolMol>(m);
      res_m.v.pos = vm->pos * Vec3(world->config.rcp_length_unit);

      p.add_volume_molecule(res_m, 0);
    }
    else {
      res_m.reset_surf_data();

      assert(m->type == MoleculeType::SURFACE);
      const shared_ptr<ChkptSurfMol>& sm = dynamic_pointer_cast<ChkptSurfMol>(m);

      res_m.s.pos = sm->pos * Vec2(world->config.rcp_length_unit);
      res_m.s.orientation = convert_api_orientation(sm->orientation, false);
      res_m.s.wall_index = sm->geometry_object->get_partition_wall_index(sm->wall_index);
      res_m.s.grid_tile_index = sm->grid_tile_index;

      // we must initialize grid and register the molecule there
      MCell::Wall& w = p.get_wall(res_m.s.wall_index);
      if (!w.has_initialized_grid()) {
        w.initialize_grid(p);
      }
      w.grid.set_molecule_tile(res_m.s.grid_tile_index, res_m.id);

      p.add_surface_molecule(res_m, 0);
    }
  }
}


// ------------------------------- resume from simulation_state.bin -------------------------------

// errors of a checkpoint that this model cannot resume; the checkpoint's own
// model.py resumes it with the model that saved it, so these occur only when a
// model differs from it
[[noreturn]] static void checkpoint_mismatch(const CheckpointStateReader& reader, const std::string& what) {
  throw RuntimeError("Checkpoint file " + reader.get_file_name() + " does not match the model, " + what + ".");
}


// errors of a file whose contents contradict themselves
[[noreturn]] static void checkpoint_damaged(const CheckpointStateReader& reader, const std::string& what) {
  throw RuntimeError("Checkpoint file " + reader.get_file_name() + " is damaged, " + what + ".");
}


// the shortest text that reads back as the same value
static std::string double_to_str(const double value) {
  std::array<char, 32> text;
  const std::to_chars_result res = std::to_chars(text.data(), text.data() + text.size(), value);
  return std::string(text.data(), res.ptr);
}


// a wall saved as its geometry object and its index in the object
static wall_index_t checkpoint_wall_index(
    const CheckpointStateReader& reader, const Partition& p, const CheckpointMolecule& cm,
    const std::vector<geometry_object_index_t>& object_indices) {

  if (cm.geometry_object_index >= object_indices.size()) {
    checkpoint_damaged(reader, "molecule " + to_string(cm.id) + " refers to a geometry object it does not list");
  }
  const MCell::GeometryObject& obj = p.get_geometry_object(object_indices[cm.geometry_object_index]);
  if (cm.wall_in_object >= obj.wall_indices.size()) {
    checkpoint_damaged(reader, "molecule " + to_string(cm.id) + " refers to wall " +
        to_string(cm.wall_in_object) + " of object " + obj.name + ", which has " +
        to_string(obj.wall_indices.size()) + " walls");
  }
  return obj.wall_indices[cm.wall_in_object];
}


// the state is restored exactly as it was saved, so that the resumed run continues
// as the run that saved it did: times and positions in internal units, the species
// with their IDs, the molecules with the order in which they are simulated, the
// volumes counted for them and their pairs, both random generators, the
// variable-rate positions and the reaction-count totals
void MCell4Converter::restore_checkpoint_state(CheckpointStateReader& reader) {
  const CheckpointState& state = reader.get_state();
  Partition& p = world->get_partition(PARTITION_ID_INITIAL);

  if (state.time_unit != world->config.time_unit) {
    checkpoint_mismatch(reader, "its time step is " + double_to_str(state.time_unit) +
        " s and the model's is " + double_to_str(world->config.time_unit) + " s");
  }
  if (state.length_unit != world->config.length_unit) {
    checkpoint_mismatch(reader, "its length unit, 1/sqrt(surface_grid_density), is " +
        double_to_str(state.length_unit) + " um and the model's is " +
        double_to_str(world->config.length_unit) + " um");
  }

  restore_checkpoint_species(reader);

  const std::vector<geometry_object_index_t> object_indices =
      restore_checkpoint_geometry_object_indices(reader);
  const std::vector<counted_volume_index_t> counted_volume_indices =
      restore_checkpoint_counted_volumes(reader, object_indices);

  restore_checkpoint_rates(reader);
  restore_checkpoint_molecules(reader, object_indices, counted_volume_indices);
  restore_checkpoint_count_totals(reader);

  // last, adding molecules must not draw from them; with another seed than the
  // checkpoint's, they start from it as in a run from the start (decision 13A
  // of 2026-12-08), and the restored molecules' unimolecular reaction times,
  // which were drawn with the checkpoint's seed, are drawn again at each
  // molecule's next step (decision 5B of the third round of 2026-12-08)
  if (state.seed == world->config.initial_seed) {
    copy_rng_from_checkpoint(state.rng, world->rng);
    copy_rng_from_checkpoint(state.aux_rng, p.aux_rng);
  }
  else {
    world->reset_unimol_rxn_times_of_all_molecules();
  }
}


// the species container gets the species and IDs it had at the save: in the
// saved run, species were created during the run, and species cleanup removed
// some of them, maybe also species that initialization had created
void MCell4Converter::restore_checkpoint_species(const CheckpointStateReader& reader) {
  const CheckpointState& state = reader.get_state();
  BNG::SpeciesContainer& all_species = world->get_all_species();

  std::map<species_id_t, const CheckpointSpecies*> saved_species;
  for (const CheckpointSpecies& cs: state.species) {
    if (!saved_species.emplace(cs.id, &cs).second) {
      checkpoint_damaged(reader, "it lists species ID " + to_string(cs.id) + " twice");
    }
  }

  // species that initialization created and that species cleanup removed in the
  // saved run; they may not be removable here, because SpeciesContainer::add marks
  // the species added before a removable one, and the run's later species are
  // not there yet
  std::vector<species_id_t> removed_species;
  for (const BNG::Species* sp: all_species.get_species_vector()) {
    auto it = saved_species.find(sp->id);
    if (it == saved_species.end()) {
      if (sp->get_num_instantiations() != 0) {
        checkpoint_mismatch(reader, "it does not have the model's species " + sp->name);
      }
      removed_species.push_back(sp->id);
    }
    else if (it->second->name != sp->name) {
      checkpoint_mismatch(reader, "species ID " + to_string(sp->id) + " is " + it->second->name +
          " in it and " + sp->name + " in the model");
    }
  }
  if (!removed_species.empty()) {
    // as SpeciesCleanupEvent removes them
    world->get_all_rxns().reset_caches();
    for (const species_id_t id: removed_species) {
      all_species.get(id).set_is_removable();
      if (all_species.get(id).is_vol()) {
        for (Partition& part: world->get_partitions()) {
          part.remove_from_known_vol_species(id);
        }
      }
      all_species.remove(id);
      world->get_all_rxns().remove_species_id_references(id);
    }
    all_species.defragment();
  }

  // species created during the saved run, in the order of their IDs, each with its ID
  BNG::BNGData& bng_data = world->bng_engine.get_data();
  for (const CheckpointSpecies& cs: state.species) {
    if (all_species.is_valid_id(cs.id)) {
      continue; // its name was compared above
    }
    if ((cs.flags & CheckpointSpecies::DEFINED_IN_MODEL) != 0) {
      checkpoint_mismatch(reader, "the model does not define its species " + cs.name);
    }
    if (cs.id < all_species.get_next_species_id()) {
      checkpoint_mismatch(reader, "the model has no species with ID " + to_string(cs.id) +
          ", which is " + cs.name + " in it");
    }
    BNG::Cplx cplx(&bng_data);
    if (BNG::parse_single_cplx_string(cs.name, bng_data, cplx) != 0) {
      checkpoint_mismatch(reader, "its species " + cs.name + " cannot be parsed with the model's definitions");
    }
    BNG::Species* new_species = new BNG::Species(cplx, bng_data, world->bng_engine.get_config());
    all_species.set_next_species_id(cs.id);
    // removability is set below
    const species_id_t id = all_species.find_or_add_delete_if_exist(new_species, false);
    if (id != cs.id || all_species.get(id).name != cs.name) {
      checkpoint_mismatch(reader, "its species " + cs.name + " with ID " + to_string(cs.id) +
          " is " + all_species.get(id).name + " with ID " + to_string(id) + " in the model");
    }
  }

  if (state.next_species_id < all_species.get_next_species_id()) {
    checkpoint_damaged(reader, "its next species ID " + to_string(state.next_species_id) +
        " is not above the IDs of its species");
  }
  all_species.set_next_species_id(state.next_species_id);

  // the flags as they were: which species cleanup may remove; SpeciesContainer::add
  // marks the species added before a removable one, so these flags depend on the
  // run's history; and whether reaction classes are created for a species with all
  // species or only with those instantiated
  for (const CheckpointSpecies& cs: state.species) {
    BNG::Species& sp = all_species.get(cs.id);
    sp.set_flag(BNG::SPECIES_FLAG_IS_REMOVABLE, (cs.flags & CheckpointSpecies::REMOVABLE) != 0);
    if (!sp.is_reactive_surface()) {
      sp.set_was_instantiated((cs.flags & CheckpointSpecies::WAS_INSTANTIATED) != 0);
    }
  }
}


std::vector<geometry_object_index_t> MCell4Converter::restore_checkpoint_geometry_object_indices(
    const CheckpointStateReader& reader) {

  const CheckpointState& state = reader.get_state();
  const Partition& p = world->get_partition(PARTITION_ID_INITIAL);

  if (state.geometry_objects.size() != p.get_geometry_objects().size()) {
    checkpoint_mismatch(reader, "it has " + to_string(state.geometry_objects.size()) +
        " geometry objects and the model has " + to_string(p.get_geometry_objects().size()));
  }
  std::map<std::string, const MCell::GeometryObject*> objects_by_name;
  for (const MCell::GeometryObject& obj: p.get_geometry_objects()) {
    objects_by_name[obj.name] = &obj;
  }

  std::vector<geometry_object_index_t> res;
  std::vector<bool> used(p.get_geometry_objects().size(), false);
  for (const CheckpointGeometryObject& co: state.geometry_objects) {
    auto it = objects_by_name.find(co.name);
    if (it == objects_by_name.end()) {
      checkpoint_mismatch(reader, "the model has no geometry object " + co.name);
    }
    const MCell::GeometryObject& obj = *it->second;
    if (obj.wall_indices.size() != co.num_walls) {
      checkpoint_mismatch(reader, "geometry object " + co.name + " has " + to_string(co.num_walls) +
          " walls in it and " + to_string(obj.wall_indices.size()) + " in the model");
    }
    if (used[obj.index]) {
      checkpoint_damaged(reader, "it lists geometry object " + co.name + " twice");
    }
    used[obj.index] = true;
    res.push_back(obj.index);
  }
  return res;
}


// the counted volumes of the saved run are added in their order, so they get
// the same indices when the model is the one that saved
std::vector<counted_volume_index_t> MCell4Converter::restore_checkpoint_counted_volumes(
    const CheckpointStateReader& reader, const std::vector<geometry_object_index_t>& object_indices) {

  Partition& p = world->get_partition(PARTITION_ID_INITIAL);
  std::vector<counted_volume_index_t> res;
  for (const std::vector<uint32_t>& objects: reader.get_state().counted_volumes) {
    CountedVolume cv;
    for (const uint32_t i: objects) {
      if (i >= object_indices.size()) {
        checkpoint_damaged(reader, "a counted volume refers to a geometry object it does not list");
      }
      cv.contained_in_objects.insert(object_indices[i]);
    }
    res.push_back(p.find_or_add_counted_volume(cv));
  }
  return res;
}


// the positions in the tables of variable rates of the checkpoint's rules, which
// convert_rxns built with the checkpoint's tables; their BNG rules have the
// numbers they had in the run that saved it (Model::check_reaction_rules_for_resume);
// rules added after load_checkpoint come after them, their tables start at the
// resume time
void MCell4Converter::restore_checkpoint_rates(const CheckpointStateReader& reader) {
  const CheckpointState& state = reader.get_state();
  BNG::RxnContainer& all_rxns = world->get_all_rxns();

  std::set<BNG::rxn_rule_id_t> with_tables;
  for (const std::shared_ptr<API::ReactionRule>& r: model->reaction_rules) {
    if (model->is_checkpoint_reaction_rule(r) && !all_rxns.get(r->fwd_rxn_rule_id)->base_variable_rates.empty()) {
      with_tables.insert(r->fwd_rxn_rule_id);
    }
  }
  if (with_tables.size() != state.variable_rates.size()) {
    checkpoint_mismatch(reader, "it has " + to_string(state.variable_rates.size()) +
        " reactions with variable rates and the model has " + to_string(with_tables.size()));
  }

  for (const CheckpointVariableRate& vr: state.variable_rates) {
    if (with_tables.count(vr.rxn_rule_id) == 0 ||
        all_rxns.get(vr.rxn_rule_id)->base_variable_rates.size() != vr.num_entries) {
      checkpoint_mismatch(reader, "the model has no reaction with ID " + to_string(vr.rxn_rule_id) +
          " and a table of " + to_string(vr.num_entries) + " variable rates");
    }
    if (vr.next_index > vr.num_entries) {
      checkpoint_damaged(reader, "a position in a table of variable rates is past its end");
    }
    all_rxns.get(vr.rxn_rule_id)->restore_variable_rate_state(vr.next_index, vr.rate_constant);
  }
}


void MCell4Converter::restore_checkpoint_molecules(
    CheckpointStateReader& reader,
    const std::vector<geometry_object_index_t>& object_indices,
    const std::vector<counted_volume_index_t>& counted_volume_indices) {

  const CheckpointState& state = reader.get_state();
  Partition& p = world->get_partition(PARTITION_ID_INITIAL);
  const BNG::SpeciesContainer& all_species = world->get_all_species();

  // releases before the resume time were skipped
  release_assert(p.get_molecules().empty() && "No molecules may exist before a checkpoint's are added");

  const double resume_time = world->config.get_simulation_start_time();

  // the file is read in parts, so that a large one needs little memory
  const size_t MOLECULES_PER_PART = 65536;

  std::vector<bool> used_ids(state.next_molecule_id, false);
  std::vector<CheckpointMolecule> records;
  while (reader.read_molecules(records, MOLECULES_PER_PART) != 0) {
    for (const CheckpointMolecule& cm: records) {
      if (cm.id >= state.next_molecule_id || used_ids[cm.id]) {
        checkpoint_damaged(reader, "molecule ID " + to_string(cm.id) +
            " is listed twice or is not below the next molecule ID");
      }
      used_ids[cm.id] = true;

      const bool is_vol = (cm.flags & MOLECULE_FLAG_VOL) != 0;
      if (is_vol == ((cm.flags & MOLECULE_FLAG_SURF) != 0)) {
        checkpoint_damaged(reader, "molecule " + to_string(cm.id) + " is not either a volume or a surface molecule");
      }
      const bool is_defunct = (cm.flags & MOLECULE_FLAG_DEFUNCT) != 0;
      if (!is_defunct && !(all_species.is_valid_id(cm.species_id) &&
          all_species.get(cm.species_id).is_vol() == is_vol)) {
        checkpoint_damaged(reader, "molecule " + to_string(cm.id) + " has an unknown species or one of the other kind");
      }

      MCell::Molecule m;
      m.id = cm.id;
      m.species_id = cm.species_id;
      m.flags = cm.flags;
      m.diffusion_time = cm.diffusion_time;
      m.unimol_rxn_time = cm.unimol_rxn_time;
      m.birthday = cm.birthday;
      // its species could not diffuse at the save, so its next step time was its
      // reaction time or none; when its species can diffuse now, it takes its
      // first step at the resume time
      if (!is_defunct && (cm.checkpoint_flags & CheckpointMolecule::NOT_DIFFUSING_AT_SAVE) != 0 &&
          all_species.get(cm.species_id).can_diffuse()) {
        m.diffusion_time = resume_time;
      }

      if (is_vol) {
        m.reset_vol_data();
        m.v.pos = Vec3(cm.pos[0], cm.pos[1], cm.pos[2]);
        // as it was tracked during the run, computing it again from the position
        // can give another volume close to a wall
        if (cm.counted_volume_index != CHECKPOINT_INDEX_NONE) {
          if (cm.counted_volume_index >= counted_volume_indices.size()) {
            checkpoint_damaged(reader, "molecule " + to_string(cm.id) + " refers to a counted volume it does not list");
          }
          m.v.counted_volume_index = counted_volume_indices[cm.counted_volume_index];
        }
        // used by clamps
        if (cm.geometry_object_index != CHECKPOINT_INDEX_NONE) {
          m.v.previous_wall_index = checkpoint_wall_index(reader, p, cm, object_indices);
        }

        if (is_defunct) {
          m.v.subpart_index = cm.subpart_or_tile_index;
          m.v.reactant_subpart_index = cm.subpart_or_tile_index;
          p.add_defunct_molecule_from_checkpoint(m);
        }
        else {
          if (m.v.counted_volume_index == COUNTED_VOLUME_INDEX_INVALID) {
            checkpoint_damaged(reader, "volume molecule " + to_string(cm.id) + " has no counted volume");
          }
          if (!p.in_this_partition(m.v.pos)) {
            checkpoint_mismatch(reader, "volume molecule " + to_string(cm.id) + " is outside the partition");
          }
          // computes the subpartition from the position, with the model's partition
          // sizes (decision 6A of 2026-12-08), and adds the molecule to the reactant maps
          const MCell::Molecule& added = p.add_volume_molecule(m);
          if (added.species_id != cm.species_id) {
            checkpoint_mismatch(reader, "volume molecule " + to_string(cm.id) +
                " gets another compartment in the model");
          }
        }
      }
      else {
        m.reset_surf_data();
        m.s.pos = Vec2(cm.pos[0], cm.pos[1]);
        m.s.orientation = cm.orientation;
        if (cm.geometry_object_index == CHECKPOINT_INDEX_NONE) {
          checkpoint_damaged(reader, "surface molecule " + to_string(cm.id) + " has no wall");
        }
        m.s.wall_index = checkpoint_wall_index(reader, p, cm, object_indices);
        m.s.grid_tile_index = cm.subpart_or_tile_index;

        if (is_defunct) {
          // its tile was freed when it became defunct
          p.add_defunct_molecule_from_checkpoint(m);
        }
        else {
          // the grid is initialized as when the first molecule was placed onto the wall
          MCell::Wall& w = p.get_wall(m.s.wall_index);
          if (!w.has_initialized_grid()) {
            w.initialize_grid(p);
          }
          if (m.s.grid_tile_index >= w.grid.num_tiles ||
              w.grid.get_molecule_on_tile(m.s.grid_tile_index) != MOLECULE_ID_INVALID) {
            checkpoint_damaged(reader, "surface molecule " + to_string(cm.id) +
                " is on a tile that does not exist or holds another molecule");
          }
          w.grid.set_molecule_tile(m.s.grid_tile_index, m.id);
          const MCell::Molecule& added = p.add_surface_molecule(m);
          if (added.species_id != cm.species_id) {
            checkpoint_mismatch(reader, "surface molecule " + to_string(cm.id) +
                " gets another compartment in the model");
          }
        }
      }
    }
  }

  // the order in which molecules are simulated: the saved order, with defunct
  // molecules that the next defragmentation removes, without the molecules that
  // need not be scheduled any more; then the molecules that need to be scheduled
  // now and were not in it, in the order of their IDs, with the resume time as
  // their next step time, as new molecules join the order during a run
  // (decision 11A of 2026-12-08); adding the molecules listed those that need to
  // be scheduled
  std::vector<bool> in_saved_order(state.next_molecule_id, false);
  for (const uint32_t id: state.schedulable_molecule_ids) {
    if (id >= state.next_molecule_id || !used_ids[id] || in_saved_order[id]) {
      checkpoint_damaged(reader, "the order in which molecules are simulated lists molecule ID " +
          to_string(id) + ", which is not a molecule or is listed twice");
    }
    in_saved_order[id] = true;
  }
  std::vector<bool> to_schedule(state.next_molecule_id, false);
  std::vector<molecule_id_t> not_in_saved_order;
  for (const molecule_id_t id: p.get_schedulable_molecule_ids()) {
    to_schedule[id] = true;
    if (!in_saved_order[id]) {
      not_in_saved_order.push_back(id);
    }
  }
  std::sort(not_in_saved_order.begin(), not_in_saved_order.end());

  std::vector<molecule_id_t> order;
  order.reserve(state.schedulable_molecule_ids.size() + not_in_saved_order.size());
  for (const uint32_t id: state.schedulable_molecule_ids) {
    if (to_schedule[id] || p.get_m(id).is_defunct()) {
      order.push_back(id);
    }
  }
  for (const molecule_id_t id: not_in_saved_order) {
    p.get_m(id).diffusion_time = resume_time;
    order.push_back(id);
  }
  p.restore_molecule_order_from_checkpoint(state.next_molecule_id, order);

  // the pairs of surface molecules that bind walls together, as they were, also
  // those of defunct molecules
  std::map<molecule_id_t, molecule_id_t> pairs;
  for (const std::array<uint32_t, 2>& pair: state.paired_molecules) {
    if (pair[0] >= state.next_molecule_id || pair[1] >= state.next_molecule_id) {
      checkpoint_damaged(reader, "the pair of molecules " + to_string(pair[0]) + " and " +
          to_string(pair[1]) + " has an ID that is not below the next molecule ID");
    }
    if (!pairs.emplace(pair[0], pair[1]).second) {
      checkpoint_damaged(reader, "molecule " + to_string(pair[0]) + " is in two pairs");
    }
  }
  p.restore_paired_molecules_from_checkpoint(std::move(pairs));
}


// counts are matched by their position in Model.counts, because their names are
// optional and need not be unique; counts past the checkpoint's are new and
// count reactions from the resume time (decision 9A of 2026-12-08)
void MCell4Converter::restore_checkpoint_count_totals(const CheckpointStateReader& reader) {
  const CheckpointState& state = reader.get_state();

  if (state.counts.size() > model->counts.size()) {
    checkpoint_mismatch(reader, "it has " + to_string(state.counts.size()) +
        " counts and the model has " + to_string(model->counts.size()));
  }
  for (size_t i = 0; i < state.counts.size(); i++) {
    const CheckpointCount& cc = state.counts[i];
    const std::shared_ptr<API::Count>& count = model->counts[i];
    // in the folders of the seed of the resumed run, see Model::initialize
    const std::string file_name =
        replace_seed_dir_name(cc.file_name, static_cast<int>(state.seed), static_cast<int>(world->config.initial_seed));
    if (cc.name != count->name || file_name != count->file_name) {
      checkpoint_mismatch(reader, "its count " + to_string(i) + " is " + cc.name + " with file " +
          file_name + " and the model's is " + count->name + " with file " + count->file_name);
    }
    if (!cc.has_reaction_total) {
      continue;
    }
    MolOrRxnCountItemVector& items = count->count_event->mol_rxn_count_items;
    if (items.size() != 1 || items[0].terms.size() != 1 || !items[0].terms[0].is_rxn_count()) {
      checkpoint_mismatch(reader, "its count " + cc.name + " counts a single reaction and the model's does not");
    }
    // compute_counts adds it before the count's multiplier
    items[0].terms[0].initial_reactions_count = cc.reaction_total;
  }
}

// the rates set before initialize() reach the restored molecules as a set after
// initialize() does, through update_rxn_rate and reset_unimol_rxn_times
// (decision 8B of 2026-12-08); a rule added after load_checkpoint resets the
// reaction times of the restored molecules that its unimolecular reactions
// apply to (9A)
void MCell4Converter::apply_rate_changes_and_new_rules() {
  BNG::RxnContainer& all_rxns = world->get_all_rxns();
  for (const std::shared_ptr<API::ReactionRule>& r: model->reaction_rules) {
    if (!model->is_checkpoint_reaction_rule(r)) {
      for (const BNG::rxn_rule_id_t id: {r->fwd_rxn_rule_id, r->rev_rxn_rule_id}) {
        if (id != BNG::RXN_RULE_ID_INVALID && all_rxns.get(id)->is_unimol()) {
          world->reset_unimol_rxn_times(id);
        }
      }
      continue;
    }

    if (r->fwd_rate != r->get_fwd_rate_before_sets() ||
        r->variable_rate != r->get_variable_rate_before_sets()) {
      apply_fwd_rate_change(*r);
    }
    if (r->rev_rxn_rule_id != BNG::RXN_RULE_ID_INVALID && r->rev_rate != r->get_rev_rate_before_sets()) {
      BNG::RxnRule* rxn = all_rxns.get(r->rev_rxn_rule_id);
      if (rxn->update_rxn_rate(r->rev_rate) && rxn->is_unimol()) {
        world->reset_unimol_rxn_times(r->rev_rxn_rule_id);
      }
    }
  }
}


// the entries of a table of variable rates after its position
static std::vector<std::pair<double, double>> get_later_variable_rates(const BNG::RxnRule& rxn) {
  std::vector<std::pair<double, double>> res;
  for (size_t i = rxn.get_next_variable_rate_index(); i < rxn.base_variable_rates.size(); i++) {
    res.push_back(std::make_pair(rxn.base_variable_rates[i].time, rxn.base_variable_rates[i].rate_constant));
  }
  return res;
}


// a forward rate or a table of variable rates set before initialize(): the rule
// gets the new table, an empty one for a fixed rate, with its position after the
// resume time, then the rate in force at the resume time; a unimolecular rule
// resets the reaction times of the restored molecules when its rate from the
// resume time on differs, at once or at a later entry of either table, because
// those times were drawn with the checkpoint's rate and capped at its table's
// next entry
void MCell4Converter::apply_fwd_rate_change(const API::ReactionRule& r) {
  BNG::RxnRule* rxn = world->get_all_rxns().get(r.fwd_rxn_rule_id);
  const std::vector<std::pair<double, double>> later_before = get_later_variable_rates(*rxn);

  small_vector<BNG::RxnRateInfo> new_table;
  if (!is_set(r.fwd_rate)) {
    new_table = convert_variable_rates(r.variable_rate, world->config.time_unit);
  }
  const double rate_in_force = rxn->replace_variable_rates(new_table, world->config.get_simulation_start_time());
  const bool rate_changed = rxn->update_rxn_rate(is_set(r.fwd_rate) ? r.fwd_rate : rate_in_force);

  if (rxn->is_unimol() && (rate_changed || get_later_variable_rates(*rxn) != later_before)) {
    world->reset_unimol_rxn_times(r.fwd_rxn_rule_id);
  }
}


// the calendar starts at the resume time, so the occurrences of an event before
// it are skipped first, as Scheduler::skip_events_up_to_time skipped those of
// the events converted before the restore; the event's own
// update_event_time_for_next_scheduled_time also advances its state, such as a
// release pattern's trains
static void schedule_event_from_resume_time(World& world, BaseEvent* event) {
  const double start_time = world.config.get_simulation_start_time();
  // with the tolerance of skip_events_up_to_time
  while (event->event_time < start_time - EPS) {
    if (!event->update_event_time_for_next_scheduled_time()) {
      delete event;
      return;
    }
  }
  world.scheduler.schedule_event(event);
}


// the species, release sites and visualization outputs that load_checkpoint
// didn't find in the model, or that name other species than they did then, in the order
// of convert_before_init: a new species gets an ID after the saved ones, and one
// that the saved run created is found by its name (decision 10B of 2026-12-08)
void MCell4Converter::convert_deferred_objects() {
  for (const std::shared_ptr<API::Species>& s: deferred_species) {
    convert_species(*s);
  }
  for (const std::shared_ptr<API::ReleaseSite>& r: deferred_release_sites) {
    schedule_event_from_resume_time(*world, convert_release_event(r));
  }
  for (const std::shared_ptr<API::VizOutput>& v: deferred_viz_outputs) {
    schedule_event_from_resume_time(*world, convert_viz_output_event(*v));
  }
}

} // namespace API
} // namespace MCell
