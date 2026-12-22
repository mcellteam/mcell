/******************************************************************************
 *
 * Copyright (C) 2021 by
 * The Salk Institute for Biological Studies
 *
 * Use of this source code is governed by an MIT-style
 * license that can be found in the LICENSE file or at
 * https://opensource.org/licenses/MIT.
 *
******************************************************************************/

#include <sstream>
#include "api/nanobind_stl_include.h"
#include "api/python_export_utils.h"
#include "gen_model.h"
#include "api/model.h"
#include "api/base_chkpt_mol.h"
#include "api/checkpoint_info.h"
#include "api/color.h"
#include "api/complex.h"
#include "api/api_config.h"
#include "api/count.h"
#include "api/elementary_molecule_type.h"
#include "api/geometry_object.h"
#include "api/instantiation.h"
#include "api/mol_wall_hit_info.h"
#include "api/molecule.h"
#include "api/notifications.h"
#include "api/observables.h"
#include "api/reaction_info.h"
#include "api/reaction_rule.h"
#include "api/region.h"
#include "api/release_site.h"
#include "api/species.h"
#include "api/subsystem.h"
#include "api/surface_class.h"
#include "api/viz_output.h"
#include "api/wall.h"
#include "api/wall_wall_hit_info.h"
#include "api/warnings.h"

namespace MCell {
namespace API {

std::shared_ptr<Model> GenModel::copy_model() const {
  std::shared_ptr<Model> res = std::make_shared<Model>(DefaultCtorArgType());
  res->config = config;
  res->warnings = warnings;
  res->notifications = notifications;
  res->species = species;
  res->reaction_rules = reaction_rules;
  res->surface_classes = surface_classes;
  res->elementary_molecule_types = elementary_molecule_types;
  res->release_sites = release_sites;
  res->geometry_objects = geometry_objects;
  res->checkpointed_molecules = checkpointed_molecules;
  res->viz_outputs = viz_outputs;
  res->counts = counts;

  return res;
}

std::shared_ptr<Model> GenModel::deepcopy_model(py::dict) const {
  std::shared_ptr<Model> res = std::make_shared<Model>(DefaultCtorArgType());
  res->config = config;
  res->warnings = warnings;
  res->notifications = notifications;
  for (const auto& item: species) {
    res->species.push_back((is_set(item)) ? item->deepcopy_species() : nullptr);
  }
  for (const auto& item: reaction_rules) {
    res->reaction_rules.push_back((is_set(item)) ? item->deepcopy_reaction_rule() : nullptr);
  }
  for (const auto& item: surface_classes) {
    res->surface_classes.push_back((is_set(item)) ? item->deepcopy_surface_class() : nullptr);
  }
  for (const auto& item: elementary_molecule_types) {
    res->elementary_molecule_types.push_back((is_set(item)) ? item->deepcopy_elementary_molecule_type() : nullptr);
  }
  for (const auto& item: release_sites) {
    res->release_sites.push_back((is_set(item)) ? item->deepcopy_release_site() : nullptr);
  }
  for (const auto& item: geometry_objects) {
    res->geometry_objects.push_back((is_set(item)) ? item->deepcopy_geometry_object() : nullptr);
  }
  for (const auto& item: checkpointed_molecules) {
    res->checkpointed_molecules.push_back((is_set(item)) ? item->deepcopy_base_chkpt_mol() : nullptr);
  }
  for (const auto& item: viz_outputs) {
    res->viz_outputs.push_back((is_set(item)) ? item->deepcopy_viz_output() : nullptr);
  }
  for (const auto& item: counts) {
    res->counts.push_back((is_set(item)) ? item->deepcopy_count() : nullptr);
  }

  return res;
}

bool GenModel::__eq__(const Model& other) const {
  return
    config == other.config &&
    warnings == other.warnings &&
    notifications == other.notifications &&
    vec_ptr_eq(species, other.species) &&
    vec_ptr_eq(reaction_rules, other.reaction_rules) &&
    vec_ptr_eq(surface_classes, other.surface_classes) &&
    vec_ptr_eq(elementary_molecule_types, other.elementary_molecule_types) &&
    vec_ptr_eq(release_sites, other.release_sites) &&
    vec_ptr_eq(geometry_objects, other.geometry_objects) &&
    vec_ptr_eq(checkpointed_molecules, other.checkpointed_molecules) &&
    vec_ptr_eq(viz_outputs, other.viz_outputs) &&
    vec_ptr_eq(counts, other.counts);
}

bool GenModel::eq_nonarray_attributes(const Model& other, const bool ignore_name) const {
  return
    config == other.config &&
    warnings == other.warnings &&
    notifications == other.notifications &&
    true /*species*/ &&
    true /*reaction_rules*/ &&
    true /*surface_classes*/ &&
    true /*elementary_molecule_types*/ &&
    true /*release_sites*/ &&
    true /*geometry_objects*/ &&
    true /*checkpointed_molecules*/ &&
    true /*viz_outputs*/ &&
    true /*counts*/;
}

std::string GenModel::to_str(const bool all_details, const std::string ind) const {
  std::stringstream ss;
  ss << "Model" << ": " <<
      "\n" << ind + "  " << "config=" << "(" << config.to_str(all_details, ind + "  ") << ")" << ", " << "\n" << ind + "  " <<
      "warnings=" << "(" << warnings.to_str(all_details, ind + "  ") << ")" << ", " << "\n" << ind + "  " <<
      "notifications=" << "(" << notifications.to_str(all_details, ind + "  ") << ")" << ", " << "\n" << ind + "  " <<
      "species=" << vec_ptr_to_str(species, all_details, ind + "  ") << ", " << "\n" << ind + "  " <<
      "reaction_rules=" << vec_ptr_to_str(reaction_rules, all_details, ind + "  ") << ", " << "\n" << ind + "  " <<
      "surface_classes=" << vec_ptr_to_str(surface_classes, all_details, ind + "  ") << ", " << "\n" << ind + "  " <<
      "elementary_molecule_types=" << vec_ptr_to_str(elementary_molecule_types, all_details, ind + "  ") << ", " << "\n" << ind + "  " <<
      "release_sites=" << vec_ptr_to_str(release_sites, all_details, ind + "  ") << ", " << "\n" << ind + "  " <<
      "geometry_objects=" << vec_ptr_to_str(geometry_objects, all_details, ind + "  ") << ", " << "\n" << ind + "  " <<
      "checkpointed_molecules=" << vec_ptr_to_str(checkpointed_molecules, all_details, ind + "  ") << ", " << "\n" << ind + "  " <<
      "viz_outputs=" << vec_ptr_to_str(viz_outputs, all_details, ind + "  ") << ", " << "\n" << ind + "  " <<
      "counts=" << vec_ptr_to_str(counts, all_details, ind + "  ");
  return ss.str();
}

void define_pybinding_Model(py::module_& m) {
  py::class_<Model>(m, "Model", "This is the main class that is used to assemble all simulation input \nand configuration. It also provides methods to do initialization,\nrun simulation, and introspect the running simulation.\n")
      .def(
          py::init<
          >()
      )
      .def("__copy__", &Model::copy_model)
      .def("__deepcopy__", &Model::deepcopy_model, py::arg("memo"))
      .def("__str__", &Model::to_str, py::arg("all_details") = false, py::arg("ind") = std::string(""))
      .def("__eq__", &Model::__eq__, py::arg("other"))
      .def("initialize", &Model::initialize, py::arg("print_copyright") = true, "Initializes model, initialization blocks most of changes to \ncontained components. \n\n- print_copyright: Prints information about MCell.\n\n")
      .def("run_iterations", &Model::run_iterations, py::arg("iterations"), "Runs specified number of iterations. Returns the number of iterations\nexecuted (it might be less than the requested number of iterations when \na checkpoint was scheduled). \nA call that would end after iteration config.total_iterations is refused\nwith RuntimeError; to run more iterations, set a larger\nconfig.total_iterations before Model.initialize().\nCtrl-C is checked at the end of each iteration: the call ends there and\nraises KeyboardInterrupt. The simulation can go on or end, as after a call\nthat was asked for fewer iterations.\nAn error raised in a function registered with Model.register_reaction_callback\nor Model.register_mol_wall_hit_callback leaves the iteration half done: this\nmethod raises the error, and the simulation can't go on. Model.run_iterations,\nModel.save_checkpoint and Model.schedule_checkpoint then raise RuntimeError,\nand Model.end_simulation only writes the count rows up to that iteration.\nCtrl-C pressed while such a function runs raises KeyboardInterrupt in the\nfunction, which is such an error. A script that must be able to go on after\nany Ctrl-C can register its own SIGINT handler with signal.signal: when the\nhandler returns, nothing is raised and the call goes on.\n\n- iterations: Number of iterations to run. Value is truncated to an integer.\nA negative value, or one that is not a number, is refused with ValueError.\n\n\n")
      .def("end_simulation", &Model::end_simulation, py::arg("print_final_report") = true, "Generates the last visualization and reaction output (if they are included \nin the model), then flushes all buffers and optionally prints simulation report. \nBuffers are also flushed when the Model object is destroyed, and when Ctrl-C ends\na call of Model.run_iterations.\nAfter an error that left an iteration half done (see Model.run_iterations), the last\nvisualization and reaction output isn't generated.\n\n- print_final_report: Print information on simulation time and counts of selected events.\n\n")
      .def("add_subsystem", &Model::add_subsystem, py::arg("subsystem").none(), "Adds all components of a Subsystem object to the model.\n- subsystem\n")
      .def("add_instantiation", &Model::add_instantiation, py::arg("instantiation").none(), "Adds all components of an Instantiation object to the model.\n- instantiation\n")
      .def("add_observables", &Model::add_observables, py::arg("observables").none(), "Adds all counts and viz outputs of an Observables object to the model.\n- observables\n")
      .def("dump_internal_state", &Model::dump_internal_state, py::arg("with_geometry") = false, "Prints out the simulation engine's internal state, mainly for debugging.\n- with_geometry: Include geometry in the dump.\n\n")
      .def("export_data_model", &Model::export_data_model, py::arg("file") = STR_UNSET, "Exports the current state of the model into a data model JSON format.\nDoes not export state of molecules.\nMust be called after model initialization.\nAlways exports the current state, i.e. with the current geometry and reaction rates. \nEvents (ReleaseSites and VizOutputs) with scheduled time other than zero are not exported correctly yet.  \n\n- file: If file is not set, then uses the first VizOutput to determine the target directory \nand creates name using the current iteration. Fails if argument file is not set and \nthere is no VizOutput in the model.\n\n\n")
      .def("export_viz_data_model", &Model::export_viz_data_model, py::arg("file") = STR_UNSET, "Same as export_data_model, only the created data model will contain only information required for visualization\nin CellBlender. This makes the loading of the model by CellBlender faster and also allows to avoid potential\ncompatibility issues.\nMust be called after model initialization.\n\n- file: Optional path to the output data model file.\n\n")
      .def("export_geometry", &Model::export_geometry, py::arg("output_files_prefix") = STR_UNSET, "Exports model geometry as Wavefront OBJ format. \nEach geometry object is written as given: every vertex of its vertex_list, in that order,\nat its current position (after vertex moves) in um, and its walls in the order of its wall_list.\nMust be called after model initialization.\nDoes not export material colors (yet).\n\n- output_files_prefix: Optional prefix for .obj and .mtl files that will be created on export. \nIf output_files_prefix is not set, then uses the first VizOutput to determine the target directory \nand creates names using the current iteration. Fails if argument output_files_prefix is not set and \nthere is no VizOutput in the model.\n\n\n")
      .def("release_molecules", &Model::release_molecules, py::arg("release_site").none(), "Performs immediate release of molecules based on the definition of the release site argument.\nThe ReleaseSite.release_time must not be in the past and must be within the current iteration \nmeaning that the time must be greater or equal iteration * time_step and less than (iteration + 1) * time_step.\nThe ReleaseEvent must not use a release_pattern because this is an immediate release and it is not \nscheduled into the global scheduler.\n\n- release_site\n")
      .def("run_reaction", &Model::run_reaction, py::arg("reaction_rule").none(), py::arg("reactant_ids"), py::arg("time"), "Run a single reaction on reactants. Callbacks will be called if they are registered for the given reaction.\nReturns a list of product IDs, which is empty when a callback cancelled the reaction.\nWhen a callback raises an error, the reaction is cancelled and this method raises the error;\nthe simulation can go on.\nA reaction callback cannot run a reaction on the reactants of the reaction it was called for,\nthis is refused with RuntimeError.\nNote: only unimolecular reactions are currently supported.\n\n- reaction_rule: Reaction rule to run.\n\n- reactant_ids: The number of reactants for a unimolecular reaction must be 1 and for a bimolecular reaction must be 2.\nReactants for a bimolecular reaction do not have to be listed in the same order as in the reaction rule definition. \n\n\n- time: Precise time in seconds when this reaction occurs. Important to know for how long the products\nwill be diffused when they are created in a middle of a time step. \n\n\n")
      .def("add_vertex_move", &Model::add_vertex_move, py::arg("object").none(), py::arg("vertex_index"), py::arg("displacement"), "Appends information about a displacement for given object's vertex into an internal list of vertex moves. \nTo do the actual geometry change, call Model.apply_vertex_moves.\nThe reason why we first need to collect all changes and then apply them all at the same time is for performance\nreasons. \n\n- object: Object whose vertex will be changed.\n\n- vertex_index: Index of vertex in object's vertex list that will be changed.\n\n- displacement: Change of vertex coordinates [x, y, z] (in um) that will be added to the current \ncoordinates of the vertex.\n\n\n")
      .def("apply_vertex_moves", &Model::apply_vertex_moves, py::arg("collect_wall_wall_hits") = false, py::arg("randomize_order") = true, "Applies all the vertex moves specified with Model.add_vertex_move call.\n\nAll affected vertices are first divided based on to which geometery object they belong. \nThen each object is manipulated one by one. \n\nDuring vertex moves, collisions are checked:\na) When a moved vertex hits a wall of another object, it is stopped at the wall.\nb) When a second object's vertex would end up inside the moved object, the vertex move \nthat would cause it is canceled (its displacement set to 0) because finding the maximum \ndistance we can move is too computationally expensive. To minimize the impact of this \ncancellation, the vertices should be moved only by a small distance.\n\nApplying vertex moves also takes paired molecules into account: \nWhen moves are applied to an object, all moved molecules that are paired are collected.\nFor each of the paired molecules, we collect displacements for each \nof the vertices of the 'primary' wall where this molecule is located (that were provided by the user \nthrough add_vertex_move, and were possibly truncated due to collisions).\nThen we find the second wall where the second molecule of the pair is located.\nFor each of the vertices of all 'secondary' walls, we collect a list of displacements\nthat move the vertices of 'primary' walls. \nThen, an average displacement is computed for each vertex, and these average displacements\nare used to move the 'secondary' walls.\nWhen a 'primary' wall collides, its displacement is clamped or canceled. This is true even if \nit collides with a 'secondary' wall that would be otherwise moved. So, the displacement of the \n'primary' wall will mostly just pull the 'secondary' wall, not push. Therefore it is needed \nthat both objects are active and pull each other. \n\nThis process is well commented in MCell code: \n`partition.cpp <https://github.com/mcellteam/mcell/blob/master/src4/partition.cpp>`_ in functions\napply_vertex_moves, apply_vertex_moves_per_object, and move_walls_with_paired_molecules. \n     \nWhen argument collect_wall_wall_hits is True, a list of wall pairs that collided is returned,\nwhen collect_wall_wall_hits is False, an empty list is returned.\n\n- collect_wall_wall_hits: When set to True, a list of wall pairs that collided is returned,\notherwise an empty list is returned.\n\n\n- randomize_order: When set to True (default), the ordering of the vertex move list created by add_vertex_move\ncalls is randomized. This allows to avoid any bias in the resulting positions of surface\nmolecules.  \nHowever, the individual vertex moves are then sorted by the object to which the vertex belongs\nand the moves are applied object by object for correctness. Setting this to True also radomizes the \norder of objects to which the vertex moves are applied.\n\n\n")
      .def("pair_molecules", &Model::pair_molecules, py::arg("id1"), py::arg("id2"), "Sets that two surface molecules are paired. Paired molecules bind walls together\nand when one wall is moved, the wall that is bound through a paired molecule is moved as well.\nThrows exception if the molecule ids are not surface molecules.\nThrows exception if the molecules are on the same object.  \nThrows exception if any of the molecules is already paired.\nMay be called only after model initialization.\n\n- id1\n- id2\n")
      .def("unpair_molecules", &Model::unpair_molecules, py::arg("id1"), py::arg("id2"), "Sets that two surface molecules are not paired. \nThrows exception if the molecule ids are not surface molecules. \nThrows exception if the molecules are not paired together.\nMay be called only after model initialization.\n\n- id1\n- id2\n")
      .def("get_paired_molecule", &Model::get_paired_molecule, py::arg("id"), "Return id of the molecule to which the molecule with 'id' is paired.\nReturns ID_INVALID (-1) when the molecule is not paired.\nMay be called only after model initialization.\n\n- id\n")
      .def("get_paired_molecules", &Model::get_paired_molecules, "Returns a dictionary that contains all molecules that are paired.\nMolecule ids are keys and the value associated with the key is the second paired molecule.\nThe returned dictionary is a copy and any changes made to it are ignored by MCell.\nNote: The reason why uint32 is used as the base type for the dictionary but type int is used\neverywhere else for molecule ids is only for performance reasons. \n")
      .def("register_mol_wall_hit_callback", &Model::register_mol_wall_hit_callback, py::arg("function"), py::arg("context").none(), py::arg("object").none() = nullptr, py::arg("species").none() = nullptr, "Register a callback for event when a molecule hits a wall. \nMay be called only after model initialization because it internally uses geometry object\nand species ids that are set during the initialization. \nIf the function raises an error, the simulation can't go on, see Model.run_iterations.\n\n- function: Callback function to be called. \nThe function must have two arguments MolWallHitInfo and context.\nDo not modify the received MolWallHitInfo object since it may be reused for other \nwall hit callbacks (e.g. when the first callback is for a specific geometry object and \nthe second callback is for any geometry object). \nThe context object (py::object type argument) is on the other hand provided \nto be modified and one can for instance use it to count the number of hits.. \n\n\n- context: Context passed to the callback function, the callback function can store\ninformation to this object. Some context must be always passed, even when \nit is a useless python object. \n\n\n- object: Only hits of this object will be reported, any object hit is reported when not set.\n\n- species: Only hits of molecules of this species will be reported, any hit of volume molecules of \nany species is reported when this argument is not set.\nSets an internal flag for this species to make sure that the species id does not change \nduring simulation.           \n\n\n")
      .def("register_reaction_callback", &Model::register_reaction_callback, py::arg("function"), py::arg("context").none(), py::arg("reaction_rule").none(), "Defines a function to be called when a reaction was processed.\nIt is allowed to do state modifications except for removing reacting molecules, \nthey will be removed automatically after return from this callback. \nUnlimited number of reaction callbacks is allowed. \nMay be called only after model initialization because it internally uses \nreaction rule ids that are set during the initialization. \nIf the function raises an error, the reaction is cancelled, and Model.run_iterations or\nModel.run_reaction raises the error. When Model.run_iterations raised it, the simulation\ncan't go on, see there.\n\n- function: Callback function to be called. \nThe function must have two arguments ReactionInfo and context.\nCalled right after a reaction occured but before the reactants were removed.\nIt is also allowed to return a boolean value from the callbck function.\nIf False or None is returned the reaction proceeds and reactants are removed \n(unless they were kept by the reaction such as with reaction A + B -> A + C).\nIf True is returned, the reaction is cancelled as if it had not happened: the reactants\nstay as they were, the products are removed, and the reaction is not counted.\nNo return is needed in the callback function since Python \nautomatically returns None that is cast to False.\n\n\n- context: Context passed to the callback function, the callback function can store\ninformation to this object. Some context must be always passed, even when \nit is a useless python object. \n\n\n- reaction_rule: The callback function will be called whenever this reaction rule is applied.\n\n")
      .def("register_checkpoint_callback", &Model::register_checkpoint_callback, py::arg("function"), py::arg("context").none(), "Registers a function that is called at every checkpoint save, whatever\nasked for it: Model.save_checkpoint, Model.schedule_checkpoint, or the\nsignals SIGUSR1, SIGUSR2 and SIGALRM. The function saves what MCell does\nnot save itself, such as the state of a coupled simulator or the context\nobjects of other callbacks, as its own files in the checkpoint.\nIt is called once for each folder saved, after MCell has written its files\ninto the temporary folder .tmp_<name> (see Model.save_checkpoint) and\nbefore the folder gets its name, so its files become part of the same\ncomplete checkpoint. Several functions are called in the order they were\nregistered. Unlike the other callbacks, it may be registered before or\nafter Model.initialize(). Checkpoints do not save registered functions; a\nresumed simulation must register them again.\nIf the function raises an error, the checkpoint is not saved, and a warning\nsays so: its files stay in .tmp_<name>, which a resume ignores and the next\nsave into the same folder deletes. The error is raised by\nModel.run_iterations, Model.save_checkpoint or Model.end_simulation,\nwhichever was saving, as other errors of a save are (see\nModel.schedule_checkpoint).\nWhile the function runs, Model.run_iterations and Model.end_simulation\nraise RuntimeError. Called from the function, Model.save_checkpoint raises\nRuntimeError too, and so does Model.schedule_checkpoint for the\ncheckpoint's own iteration; called from another thread,\nModel.save_checkpoint saves at the start of the next iteration, as while\nModel.run_iterations runs. Changes that the function makes to the model\nare not part of this checkpoint.\n\n- function: The function to call, with two arguments, a CheckpointInfo and\nthe context. It may write its own files and folders into\nCheckpointInfo.dir, and must close them before it returns. It must not\nchange the files that MCell wrote there.\n\n\n- context: Context passed to the function, which can store information in it.\n\n")
      .def("load_bngl", &Model::load_bngl, py::arg("file_name"), py::arg("observables_path_or_file") = STR_UNSET, py::arg("default_release_region").none() = nullptr, py::arg("parameter_overrides") = std::map<std::string, double>(), py::arg("observables_output_format") = CountOutputFormat::AUTOMATIC_FROM_EXTENSION, "Loads sections: molecule types, reaction rules, seed species, and observables from a BNGL file\nand creates objects in the current model according to it.\nAll elementary molecule types used in the seed species section must be defined in subsystem.\nIf an item in the seed species section does not have its compartment set,\nthe argument default_region must be set and the molecules are released into or onto the \ndefault_region. \n\n- file_name: Path to the BNGL file to be loaded.\n\n- observables_path_or_file: Directory prefix or file name where observable values will be stored.\nIf a directory such as './react_data/seed_' + str(SEED).zfill(5) + '/' or an empty \nstring/unset is used, each observable gets its own file and the output file format for created Count \nobjects is CountOutputFormat.DAT.\nWhen not set, this path is used: './react_data/seed_' + str(model.config.seed).zfill(5) + '/'.\nIf a file has a .gdat extension such as \n'./react_data/seed_' + str(SEED).zfill(5) + '/counts.gdat', all observable are stored in this \nfile and the output file format for created Count objects is CountOutputFormat.GDAT.\nMust not be empty when observables_output_format is explicitly set to CountOutputFormat.GDAT.\n\n\n- default_release_region: Used as region for releases for seed species that have no compartments specified.\n\n\n- parameter_overrides: For each key k in the parameter_overrides, if it is defined in the BNGL's parameters section,\nits value is ignored and instead value parameter_overrides[k] is used.\n\n\n- observables_output_format: Selection of output format. Default setting uses automatic detection\nbased on contents of the 'observables_path_or_file' attribute.\n\n\n")
      .def("export_to_bngl", &Model::export_to_bngl, py::arg("file_name"), py::arg("simulation_method") = BNGSimulationMethod::ODE, "Exports all defined species, reaction rules and applicable observables\nas a BNGL file that can be then loaded by MCell4 or BioNetGen. \nThe resulting file should be validated that it produces expected results. \nMany MCell features cannot be exported into BNGL and when such a feature is \nencountered the export fails with a RuntimeError exception.\nHowever, the export code tries to export as much as possible and one can catch\nthe RuntimeError exception and use the possibly incomplete BNGL file anyway.   \n\n- file_name: Output file name.\n\n- simulation_method: Selection of the BioNetGen simulation method. \nSelects BioNetGen action to run with the selected simulation method.\nFor BNGSimulationMethod.NF the export is limited to a single volume and\na single surface and the enerated rates use volume and surface area so that \nsimulation with NFSim produces corect results. \n\n\n")
      .def("save_checkpoint", &Model::save_checkpoint, py::arg("custom_dir") = STR_UNSET, "Saves current model state as checkpoint. \nThe default directory structure is checkpoints/seed_<SEED>/it_<ITERATION>,\nit can be changed by setting 'custom_dir'.\nIf used during an iteration such as in a callback, an event is scheduled for the  \nbeginning of the next iteration. This scheduled event saves the checkpoint.  \nWith config.checkpoint_at_run_iterations_end, the event is scheduled for the end of\nthe running call of Model.run_iterations instead.\n\nEvery save, also one that Model.schedule_checkpoint or a signal asked for,\nfirst writes the rows that the count files wait for into them. It then\nwrites the checkpoint into the folder .tmp_<name> next to its folder, and\ngives it its name only when it is complete, replacing an existing folder\nof that name. Each file is written to the disk, so a crash of the process\nor of the machine leaves the previous or the new checkpoint complete under\nthe name, and the count files with all rows before its iteration. When the\nfolder has its name, the save prints \"Saved checkpoint in iteration\n<ITERATION> into <folder>\". If the folder it replaces cannot be deleted\nafterwards, a warning says so: the folder stays as .old_<name>, and the\nnext save into that folder deletes it first and fails if it still cannot.\n\n- custom_dir: Sets custom directory where the checkpoint will be stored. \nThe default is 'checkpoints/seed_<SEED>/it_<ITERATION>'. \nAn existing folder is replaced only when it is empty or holds an MCell\ncheckpoint. Any other existing folder, and a folder that is the current\nworking directory or contains it, is refused with RuntimeError, at the\ncall and again at the save.\n\n\n")
      .def("schedule_checkpoint", &Model::schedule_checkpoint, py::arg("iteration") = 0, py::arg("continue_simulation") = false, py::arg("custom_dir") = STR_UNSET, "Asks for a checkpoint: a folder from which the simulation can be resumed.\nThis method saves nothing itself; it records the request. Model.run_iterations\nsaves the checkpoint when the simulation reaches the start of the requested\niteration, before anything else happens in that iteration (releases, counts,\nvisualization output, diffusion and reactions of volume and surface\nmolecules). A checkpoint at the iteration where the last call of\nModel.run_iterations ends, usually config.total_iterations, is saved by\nModel.end_simulation.\n\nIterations are numbered from 0. Iteration N simulates the time from\nN * time_step to (N + 1) * time_step. A checkpoint at iteration N holds the\nstate after N iterations (0 to N - 1), at time N * time_step, and the resumed\nsimulation starts with iteration N.\n\nYou can call this method at any time after Model.initialize(): between calls\nof Model.run_iterations, from a callback, or from another Python thread while\nModel.run_iterations runs (for example with threading.Timer).\n\n\"Current iteration\" below means: while Model.run_iterations runs, the\niteration being simulated; between calls, the number of iterations finished,\nwhich is the iteration that runs next.\n\nRaises RuntimeError when called before Model.initialize(), or when iteration\nis not 0 and is lower than the current iteration.\n\nCheckpoints asked for the same iteration are saved together at its start. A\nfolder asked for more than once is saved once. If any of these requests has\ncontinue_simulation=False, the simulation stops after all of them are saved.\nWhen requests for the same folder disagree on continue_simulation, a warning\nsays so. If saving raises an error, Model.run_iterations raises it at the\nstart of that iteration, and the requests for that iteration that are not\nsaved yet are dropped. The simulation can go on with another call of\nModel.run_iterations.\n\nRequests for later iterations that are not saved yet are saved with the\ncheckpoint. A simulation resumed from it makes them again at\nModel.initialize(), so it saves those checkpoints too and stops where one of\nthem has continue_simulation=False. A script that resumes the simulation\nitself need not ask for them again; a checkpoint asked for again is still\nsaved once, but checkpoints saved before it list both requests. See also\nModel.save_checkpoint, which saves at once between calls of\nModel.run_iterations. The signals SIGUSR1, SIGUSR2 and SIGALRM request a\ncheckpoint as iteration = 0 does.\n\nWith config.checkpoint_at_run_iterations_end, a checkpoint whose iteration MCell\nchooses (iteration = 0, the signals, and a request moved because its iteration had\nstarted) is saved where a call of Model.run_iterations ends, for a model coupled to\nanother simulator that exchanges data with MCell between the calls.\n\n- iteration: N > 0 asks for the start of iteration N:\n- N above the current iteration: saved when iterations 0 to N - 1 are\n  finished. If a call of Model.run_iterations ends exactly there, the next\n  call saves it before doing anything else.\n- N equal to the current iteration, between calls: the next call of\n  Model.run_iterations saves it before doing anything else.\n- N equal to the current iteration while that iteration runs (from a\n  callback or another thread): iteration N has already started, so the\n  checkpoint is saved at the start of iteration N + 1 instead, with a\n  warning; with config.checkpoint_at_run_iterations_end, at the end of the\n  running call of Model.run_iterations instead.\n- N above the iteration where the last call of Model.run_iterations ends,\n  usually config.total_iterations: never saved, without a warning;\n  Model.run_iterations refuses to run past config.total_iterations.\n- Until the checkpoint is saved, each iteration between the current one\n  and N costs about 32 bytes of memory.\n0 asks for the start of the next iteration (current iteration + 1):\n- while iteration K runs: saved as soon as iteration K is finished;\n- between calls, after K iterations: saved after iteration K, so\n  iteration K runs first;\n- the start of iteration 0 can't be asked for.\nWith config.checkpoint_at_run_iterations_end, 0 asks for where a call of\nModel.run_iterations ends instead:\n- while a call runs: its end, which the next call saves before it simulates\n  anything, or Model.end_simulation;\n- between calls: the current iteration, which the next call saves first; at\n  iteration 0 also before the first call.\nFrom another thread, an explicit N may have started, or even finished, by\nthe time the simulation takes up the request. The checkpoint is then saved\nat the start of the first iteration that hasn't started, with the same\nwarning. The same holds for the iteration that 0 asks for, without a\nwarning. While the checkpoints at the start of iteration N are being\nsaved, N hasn't started yet: another thread's request for N, or its\nModel.save_checkpoint(), is saved with them, and 0 asks for N + 1.\nWith config.checkpoint_at_run_iterations_end, a request whose iteration had\nstarted, and the iteration that 0 asks for, go to where a call of\nModel.run_iterations ends instead, which while a call runs is its end. While\na call of Model.run_iterations saves the checkpoints of iteration N, 0 and\nanother thread's Model.save_checkpoint() ask for the end of that call; another\nthread's request for N is still saved with them.\n\n\n- continue_simulation: False: Model.run_iterations returns right after the save, without\nsimulating the checkpoint's iteration, and returns the number of\niterations it simulated. Calling Model.run_iterations again continues the\nsimulation. If Model.end_simulation is called instead, it simulates nothing\nmore, so the counts and visualization output of the checkpoint's iteration\nare written only by the resumed simulation.\nTrue: the simulation continues after the save.\n\n\n- custom_dir: The folder to save into, used as given. The default is\ncheckpoints/seed_<SEED>/it_<ITERATION>, with the checkpoint's iteration\nwritten with as many digits as config.total_iterations (it_01 when\ntotal_iterations is 40).\nIt is saved as Model.save_checkpoint describes, and an existing folder is\nreplaced only when it is empty or holds an MCell checkpoint. Any other\nexisting folder, and a folder that is the current working directory or\ncontains it, is refused with RuntimeError, at the call and again at the\nsave.\n\n\n")
      .def("load_checkpoint", &Model::load_checkpoint, py::arg("dir"), "Loads the state saved in a checkpoint into this model, so that the next initialize()\nresumes the simulation from it. The checkpoint supplies the molecules, the random\nnumber generator state, iteration and time, and reaction-count totals. This method\nsets config.initial_iteration and config.initial_time to the checkpoint's iteration\nand time.\nIt also records the model as it is at the call: the objects it holds then count as\nthe checkpoint's, and objects added later count as new in the resumed run. So when\nit is called, the model must hold the checkpoint's definitions, and changes for the\nresumed run come after the call. The checkpoint's model.py builds the model from the\ncheckpoint's own files and then calls this method; a script that builds the model\nitself must do the same. Then the checkpoint's model.py calls\ncustom_resume_and_run(model, checkpoint_dir) of the model's customization.py when\nthat defines it, which makes the changes for the resumed run, calls initialize()\nand runs the simulation; otherwise it calls initialize() and runs the remaining\niterations itself.\nIt must be called before initialize(). It refuses with RuntimeError a checkpoint\nthat was changed after it was saved: a changed or missing model.py, subsystem.py,\ngeometry.py, instantiation.py or observables.py, whose checksums\nsimulation_state.bin holds, or a damaged simulation_state.bin. Changes for the\nresumed run are made after this call instead, e.g. in custom_resume_and_run of\ncustomization.py.\n\nBetween this call and initialize(), the model may be changed, and the changes\napply from the checkpoint's iteration T on:\n- rates and variable_rate tables of the checkpoint's reaction rules; the restored\n  molecules' unimolecular reaction times are drawn again when their rate changes;\n- new reaction rules, which come after the checkpoint's;\n- new species, release sites, visualization outputs and counts; their events\n  before T are skipped, and the files of new counts start at T;\n- diffusion constants, custom time steps and custom space steps, set on the\n  ElementaryMoleculeType of a species, e.g.\n  model.find_elementary_molecule_type('a').diffusion_constant_3d = 1e-6;\n- partition sizes and the other physics values of config.\nUntil initialize(), RuntimeError refuses changes to config.time_step and\nconfig.surface_grid_density, the geometry, the surface classes, the names of\nspecies and molecule types, and the reactants of the checkpoint's reaction rules\nand whether they are reversible. initialize() also refuses these when they were\nchanged without a setter, e.g. a vertex changed in place; a checkpoint's reaction\nrule that was removed, replaced or moved; and a new count that writes a file of\nthe checkpoint's counts. To change a reaction, set its rate to 0 and add a new\nrule.\n\nWith the checkpoint's seed, initialize() continues the count files and\nvisualization files of the run that saved the checkpoint, from T on:\n- each count file is cut back to its size at the save and appended to,\n  whatever config.append_to_count_output_data is; a count file that\n  doesn't exist is created and starts at T, a .gdat file with its header;\n- visualization files of iterations T and later are deleted.\nBefore it changes any file, initialize() refuses with RuntimeError:\n- a count file shorter than at the save, whose rows before T are\n  incomplete;\n- count files longer than at the save, or visualization files of\n  iterations T and later, when reports/run_report_<SEED>.txt says that\n  the run of this seed finished; resuming would overwrite its results.\nOnly the sizes of count files are compared: a count file that another\nrun wrote again after the save, at least as long, is not detected.\n\nWith another config.seed, the random number generators start from the new\nseed, as in a run from the start, and the restored molecules' unimolecular\nreaction times are drawn again. The count files and visualization files go\ninto the new seed's folders: the folder of the checkpoint's seed in their\nnames, such as seed_00001, becomes the new seed's, also in the Count and\nVizOutput objects. Each count file starts with the rows before T of the\ncheckpoint's seed, whose files stay as they are. Before it changes any file,\ninitialize() refuses with RuntimeError:\n- a count or a visualization output that would still write a file of the\n  checkpoint's seed, e.g. one whose name has no seed folder;\n- a count file of the checkpoint's seed shorter than at the save;\n- results that the new seed already has: its run report, a count file,\n  visualization files, or a folder in its checkpoints folder.\n\nCheckpoints do not save callbacks: when the resumed model first runs\niterations or saves a checkpoint, a warning says so if it has fewer functions\nregistered with register_reaction_callback, register_mol_wall_hit_callback or\nregister_checkpoint_callback than the model that saved the checkpoint.\n\n- dir: Checkpoint directory, e.g. 'checkpoints/seed_00001/it_06000'.\n\n")
      .def("add_species", &Model::add_species, py::arg("s").none(), "Add a reference to a Species object to the species list.\n- s\n")
      .def("find_species", &Model::find_species, py::arg("name"), "Find a Species object using name in the species list. \nReturns None if no such species is found.\n\n- name\n")
      .def("add_reaction_rule", &Model::add_reaction_rule, py::arg("r").none(), "Add a reference to a ReactionRule object to the reaction_rules list.\n- r\n")
      .def("find_reaction_rule", &Model::find_reaction_rule, py::arg("name"), "Find a ReactionRule object using name in the reaction_rules list. \nReturns None if no such reaction rule is found.\n\n- name\n")
      .def("add_surface_class", &Model::add_surface_class, py::arg("sc").none(), "Add a reference to a SurfaceClass object to the surface_classes list.\n- sc\n")
      .def("find_surface_class", &Model::find_surface_class, py::arg("name"), "Find a SurfaceClass object using name in the surface_classes list. \nReturns None if no such surface class is found.\n\n- name\n")
      .def("add_elementary_molecule_type", &Model::add_elementary_molecule_type, py::arg("mt").none(), "Add a reference to an ElementaryMoleculeType object to the elementary_molecule_types list.\n- mt\n")
      .def("find_elementary_molecule_type", &Model::find_elementary_molecule_type, py::arg("name"), "Find an ElementaryMoleculeType object using name in the elementary_molecule_types list.\nWhen the list has none, it looks for one of that name among the molecule types of\nthe simple species, e.g. the one made by Species(name='a', diffusion_constant_3d=1e-6),\nwhich Model.initialize() adds to the list. Changes to it, e.g. of diffusion_constant_3d,\napply to the species.\nReturns None when neither the list nor a simple species has a molecule type of that name.\n\n- name\n")
      .def("load_bngl_molecule_types_and_reaction_rules", &Model::load_bngl_molecule_types_and_reaction_rules, py::arg("file_name"), py::arg("parameter_overrides") = std::map<std::string, double>(), "Parses a BNGL file, only reads molecule types and reaction rules sections, \ni.e. ignores observables and seed species. \nParameter values are evaluated and the result value is directly used.  \nCompartments names are stored in rxn rules as strings because compartments belong \nto geometry objects and the subsystem is independent on specific geometry.\nHowever, the compartments and their objects must be defined before initialization.\n\n- file_name: Path to the BNGL file to be loaded.\n\n- parameter_overrides: For each key k in the parameter_overrides, if it is defined in the BNGL's parameters section,\nits value is ignored and instead value parameter_overrides[k] is used.\n\n\n")
      .def("add_release_site", &Model::add_release_site, py::arg("s").none(), "Adds a reference to the release site s to the list of release sites.\n- s\n")
      .def("find_release_site", &Model::find_release_site, py::arg("name"), "Finds a release site by its name, returns None if no such release site is present.\n- name\n")
      .def("add_geometry_object", &Model::add_geometry_object, py::arg("o").none(), "Adds a reference to the geometry object o to the list of geometry objects.\n- o\n")
      .def("find_geometry_object", &Model::find_geometry_object, py::arg("name"), "Finds a geometry object by its name, returns None if no such geometry object is present.\n- name\n")
      .def("find_volume_compartment_object", &Model::find_volume_compartment_object, py::arg("name"), "Finds a geometry object by its name, the geometry object must be a BNGL compartment.\nReturns None if no such geometry object is present.\n\n- name\n")
      .def("find_surface_compartment_object", &Model::find_surface_compartment_object, py::arg("name"), "Finds a geometry object that is a BNGL compartment and its surface name is name.\nReturns None if no such geometry object is present.\n\n- name\n")
      .def("load_bngl_compartments_and_seed_species", &Model::load_bngl_compartments_and_seed_species, py::arg("file_name"), py::arg("default_release_region").none() = nullptr, py::arg("parameter_overrides") = std::map<std::string, double>(), "First loads section compartments and for each 3D compartment that does not \nalready exist as a geometry object in this Instantiation object, creates a \nbox with compartment's volume and also sets its 2D (membrane) compartment name.\nWhen multiple identical geometry objects are added to the final Model object, \nonly one copy is left so one can merge multiple Instantiation objects that created \ncompartments assuming that their volume is the same.        \nThen loads section seed species from a BNGL file and creates release sites according to it.\nAll elementary molecule types used in the seed species section must be already defined in subsystem.\nIf an item in the BNGL seed species section does not have its compartment set,\nthe argument default_region must be set and the molecules are then released into or onto the \ndefault_region. \n\n- file_name: Path to the BNGL file.\n\n- default_release_region: Used as region for releases for seed species that have no compartments specified.\n\n\n- parameter_overrides: For each key k in the parameter_overrides, if it is defined in the BNGL's parameters section,\nits value is ignored and instead value parameter_overrides[k] is used.\n\n\n")
      .def("add_viz_output", &Model::add_viz_output, py::arg("viz_output").none(), "Adds a reference to the viz_output object to the list of visualization output specifications.\n- viz_output\n")
      .def("add_count", &Model::add_count, py::arg("count").none(), "Adds a reference to the count object to the list of count specifications.\n- count\n")
      .def("find_count", &Model::find_count, py::arg("name"), "Finds a count object by its name, returns None if no such count is present.\n- name\n")
      .def("load_bngl_observables", &Model::load_bngl_observables, py::arg("file_name"), py::arg("observables_path_or_file") = STR_UNSET, py::arg("parameter_overrides") = std::map<std::string, double>(), py::arg("observables_output_format") = CountOutputFormat::AUTOMATIC_FROM_EXTENSION, "Loads section observables from a BNGL file and creates Count objects according to it.\nAll elementary molecule types used in the seed species section must be defined in subsystem.\n\n- file_name: Path to the BNGL file.\n\n- observables_path_or_file: Directory prefix or file name where observable values will be stored.\nIf a directory such as './react_data/seed_' + str(SEED).zfill(5) + '/' or an empty \nstring/unset is used, each observable gets its own file and the output file format for created Count \nobjects is CountOutputFormat.DAT.\nWhen not set, this path is used: './react_data/seed_' + str(model.config.seed).zfill(5) + '/'.\nIf a file has a .gdat extension such as \n'./react_data/seed_' + str(SEED).zfill(5) + '/counts.gdat', all observable are stored in this \nfile and the output file format for created Count objects is CountOutputFormat.GDAT.\nMust not be empty when observables_output_format is explicitly set to CountOutputFormat.GDAT.\n\n\n- parameter_overrides: For each key k in the parameter_overrides, if it is defined in the BNGL's parameters section,\nits value is ignored and instead value parameter_overrides[k] is used.\n\n\n- observables_output_format: Selection of output format. Default setting uses automatic detection\nbased on contents of the 'observables_path_or_file' attribute.\n             \n\n\n")
      .def("get_molecule_ids", &Model::get_molecule_ids, py::arg("pattern").none() = nullptr, "Returns a list of ids of molecules.\nIf the arguments pattern is not set, the list of all molecule ids is returned.  \nIf the argument pattern is set, the list of all molecule ids whose species match \nthe pattern is returned. \n\n- pattern: BNGL pattern to select molecules based on their species, might use compartments.\n\n")
      .def("get_molecule", &Model::get_molecule, py::arg("id"), "Returns information on a molecule from the simulated environment.\nRaises a RuntimeError if the molecule does not exist.\n\n- id: Unique id of the molecule to be retrieved.\n\n")
      .def("get_species_name", &Model::get_species_name, py::arg("species_id"), "Returns a string representing canonical species name in the BNGL format.\n\n- species_id: Id of the species.\n\n")
      .def("get_vertex", &Model::get_vertex, py::arg("object").none(), py::arg("vertex_index"), "Returns coordinates of a vertex.\n- object\n- vertex_index: This is the index of the vertex in the geometry object's vertex_list.\n\n")
      .def("get_wall", &Model::get_wall, py::arg("object").none(), py::arg("wall_index"), "Returns information about a wall belonging to a given object.\n- object: Geometry object whose wall to retrieve.\n\n- wall_index: This is the index of the wall in the geometry object's walls (wall_list).\n\n")
      .def("get_vertex_unit_normal", &Model::get_vertex_unit_normal, py::arg("object").none(), py::arg("vertex_index"), "Returns sum of all wall normals that use this vertex converted to a unit vector of \nlength 1 um (micrometer).\nThis represents the unit vector pointing outwards from the vertex.\n\n- object: Geometry object whose vertex to retrieve.\n\n- vertex_index: This is the index of the vertex in the geometry object's vertex_list.\n\n")
      .def("get_wall_unit_normal", &Model::get_wall_unit_normal, py::arg("object").none(), py::arg("wall_index"), "Returns wall normal converted to a unit vector of length 1um.\n- object: Geometry object whose wall's normal to retrieve.\n\n- wall_index: This is the index of the wall in the geometry object's walls (wall_list).\n\n")
      .def("get_object_area", &Model::get_object_area, py::arg("object").none(), "Returns the area of the object in um^2: the sum of the areas of its walls,\nat their current positions (after vertex moves).\nThe model must be initialized.\n\n- object: Geometry object whose area to retrieve.\n\n")
      .def("get_object_volume", &Model::get_object_volume, py::arg("object").none(), "Returns the signed volume of the object in um^3, at the current positions of its\nvertices (after vertex moves).\nIt is positive when the walls face outward (right-hand rule) and negative for an\ninside-out object. For an object of several shells it is the sum of their signed\nvolumes, so a cavity is subtracted.\nRaises a ValueError when the object is non-watertight, that is, when one of its\nedges belongs to only one wall.\nThe model must be initialized.\n\n- object: Geometry object whose volume to retrieve.\n\n")
      .def("get_wall_color", &Model::get_wall_color, py::arg("object").none(), py::arg("wall_index"), "Returns color of a wall.\n- object: Geometry object whose wall's color to retrieve.\n\n- wall_index: This is the index of the wall in the geometry object's walls (wall_list).\n\n")
      .def("set_wall_color", &Model::set_wall_color, py::arg("object").none(), py::arg("wall_index"), py::arg("color").none(), "Sets color of a wall.\n- object: Geometry object whose wall's color to set.\n\n- wall_index: This is the index of the wall in the geometry object's walls (wall_list).\n\n- color: Color to be set.\n\n")
      .def("dump", &Model::dump)
      .def_prop_rw("config", &Model::get_config, &Model::set_config, "Simulation configuration.")
      .def_prop_rw("warnings", &Model::get_warnings, &Model::set_warnings, "Configuration on how to report warnings.")
      .def_prop_rw("notifications", &Model::get_notifications, &Model::set_notifications, "Configuration on how to report certain notifications.")
      .def_prop_rw("species", &Model::get_species, &Model::set_species, py::rv_policy::reference_internal, "List of species to be included in the model for initialization.\nUsed usually only for simple species (species that are defined using a\nsingle molecule type without components such as 'A').\nOther species may be created inside simulation  \n")
      .def_prop_rw("reaction_rules", &Model::get_reaction_rules, &Model::set_reaction_rules, py::rv_policy::reference_internal)
      .def_prop_rw("surface_classes", &Model::get_surface_classes, &Model::set_surface_classes, py::rv_policy::reference_internal)
      .def_prop_rw("elementary_molecule_types", &Model::get_elementary_molecule_types, &Model::set_elementary_molecule_types, py::rv_policy::reference_internal, "Contains list of elementary molecule types with their diffusion constants and other information. \nPopulated when a BNGL file is loaded and also on initialization from Species objects present in \nthe species list.\n")
      .def_prop_rw("release_sites", &Model::get_release_sites, &Model::set_release_sites, py::rv_policy::reference_internal, "List of release sites to be included in the model.  \n")
      .def_prop_rw("geometry_objects", &Model::get_geometry_objects, &Model::set_geometry_objects, py::rv_policy::reference_internal, "List of geometry objects to be included in the model.  \n")
      .def_prop_rw("checkpointed_molecules", &Model::get_checkpointed_molecules, &Model::set_checkpointed_molecules, py::rv_policy::reference_internal, "Used when resuming simulation from a checkpoint.\n")
      .def_prop_rw("viz_outputs", &Model::get_viz_outputs, &Model::set_viz_outputs, py::rv_policy::reference_internal, "List of visualization outputs to be included in the model.\nThere is usually just one VizOutput object.   \n")
      .def_prop_rw("counts", &Model::get_counts, &Model::set_counts, py::rv_policy::reference_internal, "List of counts to be included in the model.\n")
    ;
}

std::string GenModel::export_to_python(std::ostream& out, PythonExportContext& ctx) {
# if 0 // not to be used
  std::string exported_name = "model";

  bool str_export = export_as_string_without_newlines();
  std::string nl = "";
  std::string ind = " ";
  std::stringstream ss;
  if (!str_export) {
    nl = "\n";
    ind = "    ";
    ss << exported_name << " = ";
  }
  ss << "m.Model(" << nl;
  if (species != std::vector<std::shared_ptr<Species>>() && !skip_vectors_export()) {
    ss << ind << "species = " << export_vec_species(out, ctx, exported_name) << "," << nl;
  }
  if (reaction_rules != std::vector<std::shared_ptr<ReactionRule>>() && !skip_vectors_export()) {
    ss << ind << "reaction_rules = " << export_vec_reaction_rules(out, ctx, exported_name) << "," << nl;
  }
  if (surface_classes != std::vector<std::shared_ptr<SurfaceClass>>() && !skip_vectors_export()) {
    ss << ind << "surface_classes = " << export_vec_surface_classes(out, ctx, exported_name) << "," << nl;
  }
  if (elementary_molecule_types != std::vector<std::shared_ptr<ElementaryMoleculeType>>() && !skip_vectors_export()) {
    ss << ind << "elementary_molecule_types = " << export_vec_elementary_molecule_types(out, ctx, exported_name) << "," << nl;
  }
  if (release_sites != std::vector<std::shared_ptr<ReleaseSite>>() && !skip_vectors_export()) {
    ss << ind << "release_sites = " << export_vec_release_sites(out, ctx, exported_name) << "," << nl;
  }
  if (geometry_objects != std::vector<std::shared_ptr<GeometryObject>>() && !skip_vectors_export()) {
    ss << ind << "geometry_objects = " << export_vec_geometry_objects(out, ctx, exported_name) << "," << nl;
  }
  if (checkpointed_molecules != std::vector<std::shared_ptr<BaseChkptMol>>() && !skip_vectors_export()) {
    ss << ind << "checkpointed_molecules = " << export_vec_checkpointed_molecules(out, ctx, exported_name) << "," << nl;
  }
  if (viz_outputs != std::vector<std::shared_ptr<VizOutput>>() && !skip_vectors_export()) {
    ss << ind << "viz_outputs = " << export_vec_viz_outputs(out, ctx, exported_name) << "," << nl;
  }
  if (counts != std::vector<std::shared_ptr<Count>>() && !skip_vectors_export()) {
    ss << ind << "counts = " << export_vec_counts(out, ctx, exported_name) << "," << nl;
  }
  if (config != Config()) {
    ss << ind << "config = " << config.export_to_python(out, ctx) << "," << nl;
  }
  if (warnings != Warnings()) {
    ss << ind << "warnings = " << warnings.export_to_python(out, ctx) << "," << nl;
  }
  if (notifications != Notifications()) {
    ss << ind << "notifications = " << notifications.export_to_python(out, ctx) << "," << nl;
  }
  ss << ")" << nl << nl;
  if (!str_export) {
    out << ss.str();
    return exported_name;
  }
  else {
    return ss.str();
  }
#else // # if 0
  assert(false);
  return "";
#endif
}

std::string GenModel::export_vec_species(std::ostream& out, PythonExportContext& ctx, const std::string& parent_name) {
  // prints vector into 'out' and returns name of the generated list
  std::stringstream ss;
  std::string exported_name;
  if (parent_name != ""){
    exported_name = parent_name+ "_species";
  }
  else {
    exported_name = "species";
  }

  ss << exported_name << " = [\n";
  for (size_t i = 0; i < species.size(); i++) {
    const auto& item = species[i];
    if (i == 0) {
      ss << "    ";
    }
    else if (i % 16 == 0) {
      ss << "\n  ";
    }
    if (!item->skip_python_export()) {
      std::string name = item->export_to_python(out, ctx);
      ss << name << ", ";
    }
  }
  ss << "\n]\n\n";
  out << ss.str();
  return exported_name;
}

std::string GenModel::export_vec_reaction_rules(std::ostream& out, PythonExportContext& ctx, const std::string& parent_name) {
  // prints vector into 'out' and returns name of the generated list
  std::stringstream ss;
  std::string exported_name;
  if (parent_name != ""){
    exported_name = parent_name+ "_reaction_rules";
  }
  else {
    exported_name = "reaction_rules";
  }

  ss << exported_name << " = [\n";
  for (size_t i = 0; i < reaction_rules.size(); i++) {
    const auto& item = reaction_rules[i];
    if (i == 0) {
      ss << "    ";
    }
    else if (i % 16 == 0) {
      ss << "\n  ";
    }
    if (!item->skip_python_export()) {
      std::string name = item->export_to_python(out, ctx);
      ss << name << ", ";
    }
  }
  ss << "\n]\n\n";
  out << ss.str();
  return exported_name;
}

std::string GenModel::export_vec_surface_classes(std::ostream& out, PythonExportContext& ctx, const std::string& parent_name) {
  // prints vector into 'out' and returns name of the generated list
  std::stringstream ss;
  std::string exported_name;
  if (parent_name != ""){
    exported_name = parent_name+ "_surface_classes";
  }
  else {
    exported_name = "surface_classes";
  }

  ss << exported_name << " = [\n";
  for (size_t i = 0; i < surface_classes.size(); i++) {
    const auto& item = surface_classes[i];
    if (i == 0) {
      ss << "    ";
    }
    else if (i % 16 == 0) {
      ss << "\n  ";
    }
    if (!item->skip_python_export()) {
      std::string name = item->export_to_python(out, ctx);
      ss << name << ", ";
    }
  }
  ss << "\n]\n\n";
  out << ss.str();
  return exported_name;
}

std::string GenModel::export_vec_elementary_molecule_types(std::ostream& out, PythonExportContext& ctx, const std::string& parent_name) {
  // prints vector into 'out' and returns name of the generated list
  std::stringstream ss;
  std::string exported_name;
  if (parent_name != ""){
    exported_name = parent_name+ "_elementary_molecule_types";
  }
  else {
    exported_name = "elementary_molecule_types";
  }

  ss << exported_name << " = [\n";
  for (size_t i = 0; i < elementary_molecule_types.size(); i++) {
    const auto& item = elementary_molecule_types[i];
    if (i == 0) {
      ss << "    ";
    }
    else if (i % 16 == 0) {
      ss << "\n  ";
    }
    if (!item->skip_python_export()) {
      std::string name = item->export_to_python(out, ctx);
      ss << name << ", ";
    }
  }
  ss << "\n]\n\n";
  out << ss.str();
  return exported_name;
}

std::string GenModel::export_vec_release_sites(std::ostream& out, PythonExportContext& ctx, const std::string& parent_name) {
  // prints vector into 'out' and returns name of the generated list
  std::stringstream ss;
  std::string exported_name;
  if (parent_name != ""){
    exported_name = parent_name+ "_release_sites";
  }
  else {
    exported_name = "release_sites";
  }

  ss << exported_name << " = [\n";
  for (size_t i = 0; i < release_sites.size(); i++) {
    const auto& item = release_sites[i];
    if (i == 0) {
      ss << "    ";
    }
    else if (i % 16 == 0) {
      ss << "\n  ";
    }
    if (!item->skip_python_export()) {
      std::string name = item->export_to_python(out, ctx);
      ss << name << ", ";
    }
  }
  ss << "\n]\n\n";
  out << ss.str();
  return exported_name;
}

std::string GenModel::export_vec_geometry_objects(std::ostream& out, PythonExportContext& ctx, const std::string& parent_name) {
  // prints vector into 'out' and returns name of the generated list
  std::stringstream ss;
  std::string exported_name;
  if (parent_name != ""){
    exported_name = parent_name+ "_geometry_objects";
  }
  else {
    exported_name = "geometry_objects";
  }

  ss << exported_name << " = [\n";
  for (size_t i = 0; i < geometry_objects.size(); i++) {
    const auto& item = geometry_objects[i];
    if (i == 0) {
      ss << "    ";
    }
    else if (i % 16 == 0) {
      ss << "\n  ";
    }
    if (!item->skip_python_export()) {
      std::string name = item->export_to_python(out, ctx);
      ss << name << ", ";
    }
  }
  ss << "\n]\n\n";
  out << ss.str();
  return exported_name;
}

std::string GenModel::export_vec_checkpointed_molecules(std::ostream& out, PythonExportContext& ctx, const std::string& parent_name) {
  // prints vector into 'out' and returns name of the generated list
  std::stringstream ss;
  std::string exported_name;
  if (parent_name != ""){
    exported_name = parent_name+ "_checkpointed_molecules";
  }
  else {
    exported_name = "checkpointed_molecules";
  }

  ss << exported_name << " = [\n";
  for (size_t i = 0; i < checkpointed_molecules.size(); i++) {
    const auto& item = checkpointed_molecules[i];
    if (i == 0) {
      ss << "    ";
    }
    else if (i % 16 == 0) {
      ss << "\n  ";
    }
    if (!item->skip_python_export()) {
      std::string name = item->export_to_python(out, ctx);
      ss << name << ", ";
    }
  }
  ss << "\n]\n\n";
  out << ss.str();
  return exported_name;
}

std::string GenModel::export_vec_viz_outputs(std::ostream& out, PythonExportContext& ctx, const std::string& parent_name) {
  // prints vector into 'out' and returns name of the generated list
  std::stringstream ss;
  std::string exported_name;
  if (parent_name != ""){
    exported_name = parent_name+ "_viz_outputs";
  }
  else {
    exported_name = "viz_outputs";
  }

  ss << exported_name << " = [\n";
  for (size_t i = 0; i < viz_outputs.size(); i++) {
    const auto& item = viz_outputs[i];
    if (i == 0) {
      ss << "    ";
    }
    else if (i % 16 == 0) {
      ss << "\n  ";
    }
    if (!item->skip_python_export()) {
      std::string name = item->export_to_python(out, ctx);
      ss << name << ", ";
    }
  }
  ss << "\n]\n\n";
  out << ss.str();
  return exported_name;
}

std::string GenModel::export_vec_counts(std::ostream& out, PythonExportContext& ctx, const std::string& parent_name) {
  // prints vector into 'out' and returns name of the generated list
  std::stringstream ss;
  std::string exported_name;
  if (parent_name != ""){
    exported_name = parent_name+ "_counts";
  }
  else {
    exported_name = "counts";
  }

  ss << exported_name << " = [\n";
  for (size_t i = 0; i < counts.size(); i++) {
    const auto& item = counts[i];
    if (i == 0) {
      ss << "    ";
    }
    else if (i % 16 == 0) {
      ss << "\n  ";
    }
    if (!item->skip_python_export()) {
      std::string name = item->export_to_python(out, ctx);
      ss << name << ", ";
    }
  }
  ss << "\n]\n\n";
  out << ss.str();
  return exported_name;
}

} // namespace API
} // namespace MCell

