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

#ifndef LIBMCELL_API_MCELL4_CONVERTER_H_
#define LIBMCELL_API_MCELL4_CONVERTER_H_

#include <map>
#include <vector>
#include "defines.h"
#include "mol_or_rxn_count_event.h"
#include "mesh_table.hpp"
#include "api/bng_converter.h"

namespace BNG {
class ComponentType;
class Component;
class ElemMolType;
class ElemMol;
class Cplx;
class Species;
}

namespace MCell {

class World;
class Partition;
class InitialSurfaceReleases;
class GeometryObject;
class RegionExprNode;
class ReleaseEvent;
class VizOutputEvent;
class MolOrRxnCountTerm;
class MolOrRxnCountItem;
class Region;
class CheckpointStateReader;

namespace API {


class Model;
class ComponentType;
class Component;
class ElementaryMoleculeType;
class ElementaryMolecule;
class Complex;
class SurfaceProperty;
class InitialSurfaceRelease;
class Region;
class SurfaceRegion;
class GeometryObject;
class MoleculeReleaseInfo;
class ReleaseSite;
class VizOutput;
class ReactionRule;
class Count;
class CountTerm;
class Species;
class SurfaceClass;
class RngState;

class MCell4Converter {
public:
  MCell4Converter(Model* model_, World* world_);

  // convert all items in Model into the World representation
  // throws exception if anything went wrong
  // modifies model as well where it stores information for cases
  // when a value such a reaction rate was updated by the user
  void convert_before_init();

  void convert_after_init();

  // converter can be also used to convert individual objects
  // throws exception if anything went wrong
  MCell::ReleaseEvent* convert_single_release_event(
      const std::shared_ptr<API::ReleaseSite>& r);

private:
  species_id_t get_species_id(API::Species& s, const std::string class_name, const std::string object_name);
  species_id_t get_species_id_for_complex(API::Complex& ci, const std::string error_msg, const bool check_orientation = true);

  void get_geometry_bounding_box(Vec3& llf, Vec3& urb);
  void convert_simulation_setup();

  void check_geometry_objects();

  void convert_elementary_molecule_types();
  void convert_species();

  void convert_surface_class_rxn(API::SurfaceProperty& sp, const BNG::Species& surface_reactant);
  void convert_surface_classes();

  void check_surface_compartments(const BNG::RxnRule& r, BNG::compartment_id_t& surf_comp_id);
  void set_vol_rxn_substance_orientation_from_compartment(
      BNG::RxnRule& r, const BNG::Compartment& surf_comp, BNG::Cplx& substance);
  void check_intermembrane_surface_reaction(const BNG::RxnRule& rxn);
  void convert_rxns();

  MCell::wall_index_t convert_wall_and_add_to_geom_object(
      const API::GeometryObject& src_obj, const uint side,
      MCell::Partition& p, MCell::GeometryObject& dst_obj
  );

  void convert_initial_surface_releases(
      const std::vector<std::shared_ptr<API::InitialSurfaceRelease>>& api_releases,
      std::vector<MCell::InitialSurfaceReleases>& mcell_releases
  );

  void convert_clamps();

  MCell::region_index_t convert_surface_region(
      MCell::Partition& p,
      API::SurfaceRegion& surface_region, API::GeometryObject& o,
      MCell::GeometryObject& obj, const MeshUtils::MeshTable& table
  );
  void convert_geometry_objects();

  void check_surface_compartment_name_collision(const std::string& surface_compartment_name);
  // the usage errors of compartments that aren't watertight, before their tree
  // is built; raises one ValueError after the lines
  void check_compartments_watertight(const std::vector<std::shared_ptr<API::GeometryObject>>& compartment_objects);
  void convert_compartments();

  // the usage errors of the converted model (MeshUtils::check_usage); raises one
  // ValueError after the lines
  void check_usage();

  MCell::RegionExprNode* convert_region_expr_recursively(
      const std::shared_ptr<API::Region>& region,
      const bool is_vol,
      const bool release_not_count,
      MCell::RegionExpr& region_expr
  );
  void convert_rel_site_region_expr(API::ReleaseSite& rel_site, MCell::ReleaseEvent* rel_event);
  void convert_molecule_list(
      const std::vector<std::shared_ptr<MoleculeReleaseInfo>>& molecule_list,
      const std::string& rel_site_name,
      MCell::ReleaseEvent* rel_event);
  void convert_release_events();

  void convert_count_term_leaf_and_init_counting_flags(
      const std::shared_ptr<API::CountTerm> ct, const int sign,
      MolOrRxnCountTermVector& terms
  );
  void convert_count_terms_recursively(
      const std::shared_ptr<API::Count> count, // only for warning printouts
      const std::shared_ptr<API::CountTerm> ct,
      const int sign,
      MCell::MolOrRxnCountItem& info
  );
  void convert_mol_or_rxn_count_events_and_init_counting_flags();
  void init_species_counting_flags();

  void convert_viz_output_events();

  void convert_initial_iteration_and_time_and_move_scheduler_time();

  void add_ctrl_c_termination_event();

  void check_all_mol_types_have_diffusion_const();

  // the parts of convert_species, convert_release_events and
  // convert_viz_output_events for one object
  void convert_species(API::Species& s);
  MCell::ReleaseEvent* convert_release_event(const std::shared_ptr<API::ReleaseSite>& r);
  MCell::VizOutputEvent* convert_viz_output_event(API::VizOutput& v);

  // after init
  void convert_rng_state();
  void convert_checkpointed_molecules();

  // the state saved in a checkpoint's simulation_state.bin, which
  // Model::load_checkpoint read; replaces the two methods above
  void restore_checkpoint_state(CheckpointStateReader& reader);
  void restore_checkpoint_species(const CheckpointStateReader& reader);
  // return the partition's indices for the file's tables
  std::vector<geometry_object_index_t> restore_checkpoint_geometry_object_indices(
      const CheckpointStateReader& reader);
  std::vector<counted_volume_index_t> restore_checkpoint_counted_volumes(
      const CheckpointStateReader& reader, const std::vector<geometry_object_index_t>& object_indices);
  void restore_checkpoint_rates(const CheckpointStateReader& reader);
  void restore_checkpoint_molecules(
      CheckpointStateReader& reader,
      const std::vector<geometry_object_index_t>& object_indices,
      const std::vector<counted_volume_index_t>& counted_volume_indices);
  void restore_checkpoint_count_totals(const CheckpointStateReader& reader);

  // the changes made before initialize() that reach the restored state once it is
  // restored: rates and new rules, then the objects added after load_checkpoint
  void apply_rate_changes_and_new_rules();
  void apply_fwd_rate_change(const API::ReactionRule& r);
  void convert_deferred_objects();

  Model* model;
  World* world;
  BNGConverter bng_converter;

  // on a model that loaded a checkpoint: the species, release sites and
  // visualization outputs that load_checkpoint didn't find in the model, or
  // that name other species than they did then; they are converted after the restore,
  // so that new species get IDs after the saved ones (decision 10B of 2026-12-08)
  std::vector<std::shared_ptr<API::Species>> deferred_species;
  std::vector<std::shared_ptr<API::ReleaseSite>> deferred_release_sites;
  std::vector<std::shared_ptr<API::VizOutput>> deferred_viz_outputs;

  // the checks of each geometry object, with its MeshTable, from
  // check_geometry_objects until convert_geometry_objects has linked the
  // object's walls and set its regions' borders
  std::map<const API::GeometryObject*, MeshUtils::MeshCheck> mesh_checks;
};

} // namespace API
} // namespace MCell

#endif /* LIBMCELL_API_MCELL4_CONVERTER_H_ */
