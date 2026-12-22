.. _api-model:

*****
Model
*****
Model
=====

This is the main class that is used to assemble all simulation input 
and configuration. It also provides methods to do initialization,
run simulation, and introspect the running simulation.

Example: `1400_rel_site_for_each_it/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4/1400_rel_site_for_each_it/model.py>`_ 

Attributes:
***********
.. _Model__config:

config: Config
--------------

  | Simulation configuration.
  | - default argument value in constructor: Config()

.. _Model__warnings:

warnings: Warnings
------------------

  | Configuration on how to report warnings.
  | - default argument value in constructor: Warnings()

.. _Model__notifications:

notifications: Notifications
----------------------------

  | Configuration on how to report certain notifications.
  | - default argument value in constructor: Notifications()

.. _Model__species:

species: List[Species]
----------------------

  | List of species to be included in the model for initialization.
  | Used usually only for simple species (species that are defined using a
  | single molecule type without components such as 'A').
  | Other species may be created inside simulation
  | - default argument value in constructor: None

.. _Model__reaction_rules:

reaction_rules: List[ReactionRule]
----------------------------------

  | - default argument value in constructor: None

.. _Model__surface_classes:

surface_classes: List[SurfaceClass]
-----------------------------------

  | - default argument value in constructor: None

.. _Model__elementary_molecule_types:

elementary_molecule_types: List[ElementaryMoleculeType]
-------------------------------------------------------

  | Contains list of elementary molecule types with their diffusion constants and other information. 
  | Populated when a BNGL file is loaded and also on initialization from Species objects present in 
  | the species list.
  | - default argument value in constructor: None

.. _Model__release_sites:

release_sites: List[ReleaseSite]
--------------------------------

  | List of release sites to be included in the model.
  | - default argument value in constructor: None

.. _Model__geometry_objects:

geometry_objects: List[GeometryObject]
--------------------------------------

  | List of geometry objects to be included in the model.
  | - default argument value in constructor: None

.. _Model__checkpointed_molecules:

checkpointed_molecules: List[BaseChkptMol]
------------------------------------------

  | Used when resuming simulation from a checkpoint.
  | - default argument value in constructor: None

.. _Model__viz_outputs:

viz_outputs: List[VizOutput]
----------------------------

  | List of visualization outputs to be included in the model.
  | There is usually just one VizOutput object.
  | - default argument value in constructor: None

.. _Model__counts:

counts: List[Count]
-------------------

  | List of counts to be included in the model.
  | - default argument value in constructor: None


Methods:
*********
.. _Model__initialize:

initialize (print_copyright: bool=True)
---------------------------------------


  | Initializes model, initialization blocks most of changes to 
  | contained components.

* | print_copyright: bool = True
  | Prints information about MCell.


.. _Model__run_iterations:

run_iterations (iterations: float) -> int
-----------------------------------------


  | Runs specified number of iterations. Returns the number of iterations
  | executed (it might be less than the requested number of iterations when 
  | a checkpoint was scheduled). 
  | A call that would end after iteration config.total_iterations is refused
  | with RuntimeError; to run more iterations, set a larger
  | config.total_iterations before Model.initialize().
  | Ctrl-C is checked at the end of each iteration\: the call ends there and
  | raises KeyboardInterrupt. The simulation can go on or end, as after a call
  | that was asked for fewer iterations.
  | An error raised in a function registered with Model.register_reaction_callback
  | or Model.register_mol_wall_hit_callback leaves the iteration half done\: this
  | method raises the error, and the simulation can't go on. Model.run_iterations,
  | Model.save_checkpoint and Model.schedule_checkpoint then raise RuntimeError,
  | and Model.end_simulation only writes the count rows up to that iteration.
  | Ctrl-C pressed while such a function runs raises KeyboardInterrupt in the
  | function, which is such an error. A script that must be able to go on after
  | any Ctrl-C can register its own SIGINT handler with signal.signal\: when the
  | handler returns, nothing is raised and the call goes on.

* | iterations: float
  | Number of iterations to run. Value is truncated to an integer.
  | A negative value, or one that is not a number, is refused with ValueError.


.. _Model__end_simulation:

end_simulation (print_final_report: bool=True)
----------------------------------------------


  | Generates the last visualization and reaction output (if they are included 
  | in the model), then flushes all buffers and optionally prints simulation report. 
  | Buffers are also flushed when the Model object is destroyed, and when Ctrl-C ends
  | a call of Model.run_iterations.
  | After an error that left an iteration half done (see Model.run_iterations), the last
  | visualization and reaction output isn't generated.

* | print_final_report: bool = True
  | Print information on simulation time and counts of selected events.


.. _Model__add_subsystem:

add_subsystem (subsystem: Subsystem)
------------------------------------


  | Adds all components of a Subsystem object to the model.

* | subsystem: Subsystem

.. _Model__add_instantiation:

add_instantiation (instantiation: Instantiation)
------------------------------------------------


  | Adds all components of an Instantiation object to the model.

* | instantiation: Instantiation

.. _Model__add_observables:

add_observables (observables: Observables)
------------------------------------------


  | Adds all counts and viz outputs of an Observables object to the model.

* | observables: Observables

.. _Model__dump_internal_state:

dump_internal_state (with_geometry: bool=False)
-----------------------------------------------


  | Prints out the simulation engine's internal state, mainly for debugging.

* | with_geometry: bool = False
  | Include geometry in the dump.


.. _Model__export_data_model:

export_data_model (file: str=None)
----------------------------------


  | Exports the current state of the model into a data model JSON format.
  | Does not export state of molecules.
  | Must be called after model initialization.
  | Always exports the current state, i.e. with the current geometry and reaction rates. 
  | Events (ReleaseSites and VizOutputs) with scheduled time other than zero are not exported correctly yet.

* | file: str = None
  | If file is not set, then uses the first VizOutput to determine the target directory 
  | and creates name using the current iteration. Fails if argument file is not set and 
  | there is no VizOutput in the model.


.. _Model__export_viz_data_model:

export_viz_data_model (file: str=None)
--------------------------------------


  | Same as export_data_model, only the created data model will contain only information required for visualization
  | in CellBlender. This makes the loading of the model by CellBlender faster and also allows to avoid potential
  | compatibility issues.
  | Must be called after model initialization.

* | file: str = None
  | Optional path to the output data model file.

  | Example: `1520_sphere_collision/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/1520_sphere_collision/model.py>`_ 


.. _Model__export_geometry:

export_geometry (output_files_prefix: str=None)
-----------------------------------------------


  | Exports model geometry as Wavefront OBJ format. 
  | Each geometry object is written as given: every vertex of its vertex_list, in that order,
  | at its current position (after vertex moves) in um, and its walls in the order of its wall_list.
  | Must be called after model initialization.
  | Does not export material colors (yet).

* | output_files_prefix: str = None
  | Optional prefix for .obj and .mtl files that will be created on export. 
  | If output_files_prefix is not set, then uses the first VizOutput to determine the target directory 
  | and creates names using the current iteration. Fails if argument output_files_prefix is not set and 
  | there is no VizOutput in the model.


.. _Model__release_molecules:

release_molecules (release_site: ReleaseSite)
---------------------------------------------


  | Performs immediate release of molecules based on the definition of the release site argument.
  | The ReleaseSite.release_time must not be in the past and must be within the current iteration 
  | meaning that the time must be greater or equal iteration \* time_step and less than (iteration + 1) \* time_step.
  | The ReleaseEvent must not use a release_pattern because this is an immediate release and it is not 
  | scheduled into the global scheduler.

* | release_site: ReleaseSite
  | Example: `2300_immediate_release/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4/2300_immediate_release/model.py>`_ 


.. _Model__run_reaction:

run_reaction (reaction_rule: ReactionRule, reactant_ids: List[int], time: float) -> List[int]
---------------------------------------------------------------------------------------------


  | Run a single reaction on reactants. Callbacks will be called if they are registered for the given reaction.
  | Returns a list of product IDs, which is empty when a callback cancelled the reaction.
  | When a callback raises an error, the reaction is cancelled and this method raises the error;
  | the simulation can go on.
  | A reaction callback cannot run a reaction on the reactants of the reaction it was called for,
  | this is refused with RuntimeError.
  | Note\: only unimolecular reactions are currently supported.

* | reaction_rule: ReactionRule
  | Reaction rule to run.

* | reactant_ids: List[int]
  | The number of reactants for a unimolecular reaction must be 1 and for a bimolecular reaction must be 2.
  | Reactants for a bimolecular reaction do not have to be listed in the same order as in the reaction rule definition.

* | time: float
  | Precise time in seconds when this reaction occurs. Important to know for how long the products
  | will be diffused when they are created in a middle of a time step.

  | Example: `1850_run_unimol_rxn_in_callback/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/1850_run_unimol_rxn_in_callback/model.py>`_ 


.. _Model__add_vertex_move:

add_vertex_move (object: GeometryObject, vertex_index: int, displacement: List[float])
--------------------------------------------------------------------------------------


  | Appends information about a displacement for given object's vertex into an internal list of vertex moves. 
  | To do the actual geometry change, call Model.apply_vertex_moves.
  | The reason why we first need to collect all changes and then apply them all at the same time is for performance
  | reasons.

* | object: GeometryObject
  | Object whose vertex will be changed.

* | vertex_index: int
  | Index of vertex in object's vertex list that will be changed.

* | displacement: List[float]
  | Change of vertex coordinates [x, y, z] (in um) that will be added to the current 
  | coordinates of the vertex.

  | Example: `1510_tetrahedron_box_collision_moving_3_verts/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/1510_tetrahedron_box_collision_moving_3_verts/model.py>`_ 


.. _Model__apply_vertex_moves:

apply_vertex_moves (collect_wall_wall_hits: bool=False, randomize_order: bool=True) -> List[WallWallHitInfo]
------------------------------------------------------------------------------------------------------------


  | Applies all the vertex moves specified with Model.add_vertex_move call.
  | 
  | All affected vertices are first divided based on to which geometery object they belong. 
  | Then each object is manipulated one by one. 
  | 
  | During vertex moves, collisions are checked\:
  | a) When a moved vertex hits a wall of another object, it is stopped at the wall.
  | b) When a second object's vertex would end up inside the moved object, the vertex move 
  | that would cause it is canceled (its displacement set to 0) because finding the maximum 
  | distance we can move is too computationally expensive. To minimize the impact of this 
  | cancellation, the vertices should be moved only by a small distance.
  | 
  | Applying vertex moves also takes paired molecules into account\: 
  | When moves are applied to an object, all moved molecules that are paired are collected.
  | For each of the paired molecules, we collect displacements for each 
  | of the vertices of the 'primary' wall where this molecule is located (that were provided by the user 
  | through add_vertex_move, and were possibly truncated due to collisions).
  | Then we find the second wall where the second molecule of the pair is located.
  | For each of the vertices of all 'secondary' walls, we collect a list of displacements
  | that move the vertices of 'primary' walls. 
  | Then, an average displacement is computed for each vertex, and these average displacements
  | are used to move the 'secondary' walls.
  | When a 'primary' wall collides, its displacement is clamped or canceled. This is true even if 
  | it collides with a 'secondary' wall that would be otherwise moved. So, the displacement of the 
  | 'primary' wall will mostly just pull the 'secondary' wall, not push. Therefore it is needed 
  | that both objects are active and pull each other. 
  | 
  | This process is well commented in MCell code\: 
  | `partition.cpp <https://github.com/mcellteam/mcell/blob/master/src4/partition.cpp>`_ in functions
  | apply_vertex_moves, apply_vertex_moves_per_object, and move_walls_with_paired_molecules. 
  |      
  | When argument collect_wall_wall_hits is True, a list of wall pairs that collided is returned,
  | when collect_wall_wall_hits is False, an empty list is returned.

* | collect_wall_wall_hits: bool = False
  | When set to True, a list of wall pairs that collided is returned,
  | otherwise an empty list is returned.

* | randomize_order: bool = True
  | When set to True (default), the ordering of the vertex move list created by add_vertex_move
  | calls is randomized. This allows to avoid any bias in the resulting positions of surface
  | molecules.  
  | However, the individual vertex moves are then sorted by the object to which the vertex belongs
  | and the moves are applied object by object for correctness. Setting this to True also radomizes the 
  | order of objects to which the vertex moves are applied.

  | Examples: `1510_tetrahedron_box_collision_moving_3_verts/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/1510_tetrahedron_box_collision_moving_3_verts/model.py>`_ `3200_sphere_collision_against_each_other/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4/3200_sphere_collision_against_each_other/model.py>`_ `3150_dyn_vert_intramembrane_rxns_and_paired_mols/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4/3150_dyn_vert_intramembrane_rxns_and_paired_mols/model.py>`_ 


.. _Model__pair_molecules:

pair_molecules (id1: int, id2: int)
-----------------------------------


  | Sets that two surface molecules are paired. Paired molecules bind walls together
  | and when one wall is moved, the wall that is bound through a paired molecule is moved as well.
  | Throws exception if the molecule ids are not surface molecules.
  | Throws exception if the molecules are on the same object.  
  | Throws exception if any of the molecules is already paired.
  | May be called only after model initialization.

* | id1: int
* | id2: int
  | Examples: `2900_pair_unpair_molecules/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/nutmeg4_pymcell4/2900_pair_unpair_molecules/model.py>`_ `3160_dyn_vert_paired_mols_box_box/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/3160_dyn_vert_paired_mols_box_box/model.py>`_ 


.. _Model__unpair_molecules:

unpair_molecules (id1: int, id2: int)
-------------------------------------


  | Sets that two surface molecules are not paired. 
  | Throws exception if the molecule ids are not surface molecules. 
  | Throws exception if the molecules are not paired together.
  | May be called only after model initialization.

* | id1: int
* | id2: int
  | Example: `2900_pair_unpair_molecules/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/nutmeg4_pymcell4/2900_pair_unpair_molecules/model.py>`_ 


.. _Model__get_paired_molecule:

get_paired_molecule (id: int) -> int
------------------------------------


  | Return id of the molecule to which the molecule with 'id' is paired.
  | Returns ID_INVALID (-1) when the molecule is not paired.
  | May be called only after model initialization.

* | id: int
  | Example: `2900_pair_unpair_molecules/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/nutmeg4_pymcell4/2900_pair_unpair_molecules/model.py>`_ 


.. _Model__get_paired_molecules:

get_paired_molecules () -> Dict[uint32, uint32]
-----------------------------------------------


  | Returns a dictionary that contains all molecules that are paired.
  | Molecule ids are keys and the value associated with the key is the second paired molecule.
  | The returned dictionary is a copy and any changes made to it are ignored by MCell.
  | Note\: The reason why uint32 is used as the base type for the dictionary but type int is used
  | everywhere else for molecule ids is only for performance reasons.

  | Example: `3170_get_paired_molecules/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/3170_get_paired_molecules/model.py>`_ 


.. _Model__register_mol_wall_hit_callback:

register_mol_wall_hit_callback (function: Callable, # std::function<void(std::shared_ptr<MolWallHitInfo>, py::object)>, context: Any, # py::object, object: GeometryObject=None, species: Species=None)
-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------


  | Register a callback for event when a molecule hits a wall. 
  | May be called only after model initialization because it internally uses geometry object
  | and species ids that are set during the initialization. 
  | If the function raises an error, the simulation can't go on, see Model.run_iterations.

* | function: Callable, # std::function<void(std::shared_ptr<MolWallHitInfo>, py::object)>
  | Callback function to be called. 
  | The function must have two arguments MolWallHitInfo and context.
  | Do not modify the received MolWallHitInfo object since it may be reused for other 
  | wall hit callbacks (e.g. when the first callback is for a specific geometry object and 
  | the second callback is for any geometry object). 
  | The context object (py::object type argument) is on the other hand provided 
  | to be modified and one can for instance use it to count the number of hits..

* | context: Any, # py::object
  | Context passed to the callback function, the callback function can store
  | information to this object. Some context must be always passed, even when 
  | it is a useless python object.

* | object: GeometryObject = None
  | Only hits of this object will be reported, any object hit is reported when not set.

* | species: Species = None
  | Only hits of molecules of this species will be reported, any hit of volume molecules of 
  | any species is reported when this argument is not set.
  | Sets an internal flag for this species to make sure that the species id does not change 
  | during simulation.

  | Example: `1300_wall_hit_callback/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/1300_wall_hit_callback/model.py>`_ 


.. _Model__register_reaction_callback:

register_reaction_callback (function: Callable, # std::function<py::object(std::shared_ptr<ReactionInfo>, py::object)>, context: Any, # py::object, reaction_rule: ReactionRule)
--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------


  | Defines a function to be called when a reaction was processed.
  | It is allowed to do state modifications except for removing reacting molecules, 
  | they will be removed automatically after return from this callback. 
  | Unlimited number of reaction callbacks is allowed. 
  | May be called only after model initialization because it internally uses 
  | reaction rule ids that are set during the initialization. 
  | If the function raises an error, the reaction is cancelled, and Model.run_iterations or
  | Model.run_reaction raises the error. When Model.run_iterations raised it, the simulation
  | can't go on, see there.

* | function: Callable, # std::function<py::object(std::shared_ptr<ReactionInfo>, py::object)>
  | Callback function to be called. 
  | The function must have two arguments ReactionInfo and context.
  | Called right after a reaction occured but before the reactants were removed.
  | It is also allowed to return a boolean value from the callbck function.
  | If False or None is returned the reaction proceeds and reactants are removed 
  | (unless they were kept by the reaction such as with reaction A + B -> A + C).
  | If True is returned, the reaction is cancelled as if it had not happened\: the reactants
  | stay as they were, the products are removed, and the reaction is not counted.
  | No return is needed in the callback function since Python 
  | automatically returns None that is cast to False.

* | context: Any, # py::object
  | Context passed to the callback function, the callback function can store
  | information to this object. Some context must be always passed, even when 
  | it is a useless python object.

* | reaction_rule: ReactionRule
  | The callback function will be called whenever this reaction rule is applied.

  | Example: `1800_vol_rxn_callback/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/1800_vol_rxn_callback/model.py>`_ 


.. _Model__register_checkpoint_callback:

register_checkpoint_callback (function: Callable, # std::function<void(std::shared_ptr<CheckpointInfo>, py::object)>, context: Any, # py::object)
-------------------------------------------------------------------------------------------------------------------------------------------------


  | Registers a function that is called at every checkpoint save, whatever
  | asked for it\: Model.save_checkpoint, Model.schedule_checkpoint, or the
  | signals SIGUSR1, SIGUSR2 and SIGALRM. The function saves what MCell does
  | not save itself, such as the state of a coupled simulator or the context
  | objects of other callbacks, as its own files in the checkpoint.
  | It is called once for each folder saved, after MCell has written its files
  | into the temporary folder .tmp_<name> (see Model.save_checkpoint) and
  | before the folder gets its name, so its files become part of the same
  | complete checkpoint. Several functions are called in the order they were
  | registered. Unlike the other callbacks, it may be registered before or
  | after Model.initialize(). Checkpoints do not save registered functions; a
  | resumed simulation must register them again.
  | If the function raises an error, the checkpoint is not saved, and a warning
  | says so\: its files stay in .tmp_<name>, which a resume ignores and the next
  | save into the same folder deletes. The error is raised by
  | Model.run_iterations, Model.save_checkpoint or Model.end_simulation,
  | whichever was saving, as other errors of a save are (see
  | Model.schedule_checkpoint).
  | While the function runs, Model.run_iterations and Model.end_simulation
  | raise RuntimeError. Called from the function, Model.save_checkpoint raises
  | RuntimeError too, and so does Model.schedule_checkpoint for the
  | checkpoint's own iteration; called from another thread,
  | Model.save_checkpoint saves at the start of the next iteration, as while
  | Model.run_iterations runs. Changes that the function makes to the model
  | are not part of this checkpoint.

* | function: Callable, # std::function<void(std::shared_ptr<CheckpointInfo>, py::object)>
  | The function to call, with two arguments, a CheckpointInfo and
  | the context. It may write its own files and folders into
  | CheckpointInfo.dir, and must close them before it returns. It must not
  | change the files that MCell wrote there.

* | context: Any, # py::object
  | Context passed to the function, which can store information in it.

  | Example: `2730_checkpoint_callback_triggers/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/2730_checkpoint_callback_triggers/model.py>`_ 


.. _Model__load_bngl:

load_bngl (file_name: str, observables_path_or_file: str=None, default_release_region: Region=None, parameter_overrides: Dict[str, float]=None, observables_output_format: CountOutputFormat=CountOutputFormat.AUTOMATIC_FROM_EXTENSION)
----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------


  | Loads sections\: molecule types, reaction rules, seed species, and observables from a BNGL file
  | and creates objects in the current model according to it.
  | All elementary molecule types used in the seed species section must be defined in subsystem.
  | If an item in the seed species section does not have its compartment set,
  | the argument default_region must be set and the molecules are released into or onto the 
  | default_region.

* | file_name: str
  | Path to the BNGL file to be loaded.

* | observables_path_or_file: str = None
  | Directory prefix or file name where observable values will be stored.
  | If a directory such as './react_data/seed_' + str(SEED).zfill(5) + '/' or an empty 
  | string/unset is used, each observable gets its own file and the output file format for created Count 
  | objects is CountOutputFormat.DAT.
  | When not set, this path is used: './react_data/seed_' + str(model.config.seed).zfill(5) + '/'.
  | If a file has a .gdat extension such as 
  | './react_data/seed_' + str(SEED).zfill(5) + '/counts.gdat', all observable are stored in this 
  | file and the output file format for created Count objects is CountOutputFormat.GDAT.
  | Must not be empty when observables_output_format is explicitly set to CountOutputFormat.GDAT.

* | default_release_region: Region = None
  | Used as region for releases for seed species that have no compartments specified.

* | parameter_overrides: Dict[str, float] = None
  | For each key k in the parameter_overrides, if it is defined in the BNGL's parameters section,
  | its value is ignored and instead value parameter_overrides[k] is used.

* | observables_output_format: CountOutputFormat = CountOutputFormat.AUTOMATIC_FROM_EXTENSION
  | Selection of output format. Default setting uses automatic detection
  | based on contents of the 'observables_path_or_file' attribute.

  | Example: `1400_rel_site_for_each_it/model.py <https://github.com/mcellteam/mcell_tests/blob/master/pymcell4/1400_rel_site_for_each_it/model.py>`_ 


.. _Model__export_to_bngl:

export_to_bngl (file_name: str, simulation_method: BNGSimulationMethod=BNGSimulationMethod.ODE)
-----------------------------------------------------------------------------------------------


  | Exports all defined species, reaction rules and applicable observables
  | as a BNGL file that can be then loaded by MCell4 or BioNetGen. 
  | The resulting file should be validated that it produces expected results. 
  | Many MCell features cannot be exported into BNGL and when such a feature is 
  | encountered the export fails with a RuntimeError exception.
  | However, the export code tries to export as much as possible and one can catch
  | the RuntimeError exception and use the possibly incomplete BNGL file anyway.

* | file_name: str
  | Output file name.

* | simulation_method: BNGSimulationMethod = BNGSimulationMethod.ODE
  | Selection of the BioNetGen simulation method. 
  | Selects BioNetGen action to run with the selected simulation method.
  | For BNGSimulationMethod.NF the export is limited to a single volume and
  | a single surface and the enerated rates use volume and surface area so that 
  | simulation with NFSim produces corect results.


.. _Model__save_checkpoint:

save_checkpoint (custom_dir: str=None)
--------------------------------------


  | Saves current model state as checkpoint. 
  | The default directory structure is checkpoints/seed_<SEED>/it_<ITERATION>,
  | it can be changed by setting 'custom_dir'.
  | If used during an iteration such as in a callback, an event is scheduled for the  
  | beginning of the next iteration. This scheduled event saves the checkpoint.  
  | With config.checkpoint_at_run_iterations_end, the event is scheduled for the end of
  | the running call of Model.run_iterations instead.
  | 
  | Every save, also one that Model.schedule_checkpoint or a signal asked for,
  | first writes the rows that the count files wait for into them. It then
  | writes the checkpoint into the folder .tmp_<name> next to its folder, and
  | gives it its name only when it is complete, replacing an existing folder
  | of that name. Each file is written to the disk, so a crash of the process
  | or of the machine leaves the previous or the new checkpoint complete under
  | the name, and the count files with all rows before its iteration. When the
  | folder has its name, the save prints "Saved checkpoint in iteration
  | <ITERATION> into <folder>". If the folder it replaces cannot be deleted
  | afterwards, a warning says so\: the folder stays as .old_<name>, and the
  | next save into that folder deletes it first and fails if it still cannot.

* | custom_dir: str = None
  | Sets custom directory where the checkpoint will be stored. 
  | The default is 'checkpoints/seed_<SEED>/it_<ITERATION>'. 
  | An existing folder is replaced only when it is empty or holds an MCell
  | checkpoint. Any other existing folder, and a folder that is the current
  | working directory or contains it, is refused with RuntimeError, at the
  | call and again at the save.

  | Example: `2700_save_checkpoint_rxn_in_box/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/2700_save_checkpoint_rxn_in_box/model.py>`_ 


.. _Model__schedule_checkpoint:

schedule_checkpoint (iteration: int=0, continue_simulation: bool=False, custom_dir: str=None)
---------------------------------------------------------------------------------------------


  | Asks for a checkpoint\: a folder from which the simulation can be resumed.
  | This method saves nothing itself; it records the request. Model.run_iterations
  | saves the checkpoint when the simulation reaches the start of the requested
  | iteration, before anything else happens in that iteration (releases, counts,
  | visualization output, diffusion and reactions of volume and surface
  | molecules). A checkpoint at the iteration where the last call of
  | Model.run_iterations ends, usually config.total_iterations, is saved by
  | Model.end_simulation.
  | 
  | Iterations are numbered from 0. Iteration N simulates the time from
  | N \* time_step to (N + 1) \* time_step. A checkpoint at iteration N holds the
  | state after N iterations (0 to N - 1), at time N \* time_step, and the resumed
  | simulation starts with iteration N.
  | 
  | You can call this method at any time after Model.initialize()\: between calls
  | of Model.run_iterations, from a callback, or from another Python thread while
  | Model.run_iterations runs (for example with threading.Timer).
  | 
  | "Current iteration" below means\: while Model.run_iterations runs, the
  | iteration being simulated; between calls, the number of iterations finished,
  | which is the iteration that runs next.
  | 
  | Raises RuntimeError when called before Model.initialize(), or when iteration
  | is not 0 and is lower than the current iteration.
  | 
  | Checkpoints asked for the same iteration are saved together at its start. A
  | folder asked for more than once is saved once. If any of these requests has
  | continue_simulation=False, the simulation stops after all of them are saved.
  | When requests for the same folder disagree on continue_simulation, a warning
  | says so. If saving raises an error, Model.run_iterations raises it at the
  | start of that iteration, and the requests for that iteration that are not
  | saved yet are dropped. The simulation can go on with another call of
  | Model.run_iterations.
  | 
  | Requests for later iterations that are not saved yet are saved with the
  | checkpoint. A simulation resumed from it makes them again at
  | Model.initialize(), so it saves those checkpoints too and stops where one of
  | them has continue_simulation=False. A script that resumes the simulation
  | itself need not ask for them again; a checkpoint asked for again is still
  | saved once, but checkpoints saved before it list both requests. See also
  | Model.save_checkpoint, which saves at once between calls of
  | Model.run_iterations. The signals SIGUSR1, SIGUSR2 and SIGALRM request a
  | checkpoint as iteration = 0 does.
  | 
  | With config.checkpoint_at_run_iterations_end, a checkpoint whose iteration MCell
  | chooses (iteration = 0, the signals, and a request moved because its iteration had
  | started) is saved where a call of Model.run_iterations ends, for a model coupled to
  | another simulator that exchanges data with MCell between the calls.

* | iteration: int = 0
  | N > 0 asks for the start of iteration N\:
  | - N above the current iteration\: saved when iterations 0 to N - 1 are
  |   finished. If a call of Model.run_iterations ends exactly there, the next
  |   call saves it before doing anything else.
  | - N equal to the current iteration, between calls\: the next call of
  |   Model.run_iterations saves it before doing anything else.
  | - N equal to the current iteration while that iteration runs (from a
  |   callback or another thread)\: iteration N has already started, so the
  |   checkpoint is saved at the start of iteration N + 1 instead, with a
  |   warning; with config.checkpoint_at_run_iterations_end, at the end of the
  |   running call of Model.run_iterations instead.
  | - N above the iteration where the last call of Model.run_iterations ends,
  |   usually config.total_iterations\: never saved, without a warning;
  |   Model.run_iterations refuses to run past config.total_iterations.
  | - Until the checkpoint is saved, each iteration between the current one
  |   and N costs about 32 bytes of memory.
  | 0 asks for the start of the next iteration (current iteration + 1)\:
  | - while iteration K runs\: saved as soon as iteration K is finished;
  | - between calls, after K iterations\: saved after iteration K, so
  |   iteration K runs first;
  | - the start of iteration 0 can't be asked for.
  | With config.checkpoint_at_run_iterations_end, 0 asks for where a call of
  | Model.run_iterations ends instead\:
  | - while a call runs\: its end, which the next call saves before it simulates
  |   anything, or Model.end_simulation;
  | - between calls\: the current iteration, which the next call saves first; at
  |   iteration 0 also before the first call.
  | From another thread, an explicit N may have started, or even finished, by
  | the time the simulation takes up the request. The checkpoint is then saved
  | at the start of the first iteration that hasn't started, with the same
  | warning. The same holds for the iteration that 0 asks for, without a
  | warning. While the checkpoints at the start of iteration N are being
  | saved, N hasn't started yet\: another thread's request for N, or its
  | Model.save_checkpoint(), is saved with them, and 0 asks for N + 1.
  | With config.checkpoint_at_run_iterations_end, a request whose iteration had
  | started, and the iteration that 0 asks for, go to where a call of
  | Model.run_iterations ends instead, which while a call runs is its end. While
  | a call of Model.run_iterations saves the checkpoints of iteration N, 0 and
  | another thread's Model.save_checkpoint() ask for the end of that call; another
  | thread's request for N is still saved with them.

* | continue_simulation: bool = False
  | False\: Model.run_iterations returns right after the save, without
  | simulating the checkpoint's iteration, and returns the number of
  | iterations it simulated. Calling Model.run_iterations again continues the
  | simulation. If Model.end_simulation is called instead, it simulates nothing
  | more, so the counts and visualization output of the checkpoint's iteration
  | are written only by the resumed simulation.
  | True\: the simulation continues after the save.

* | custom_dir: str = None
  | The folder to save into, used as given. The default is
  | checkpoints/seed_<SEED>/it_<ITERATION>, with the checkpoint's iteration
  | written with as many digits as config.total_iterations (it_01 when
  | total_iterations is 40).
  | It is saved as Model.save_checkpoint describes, and an existing folder is
  | replaced only when it is empty or holds an MCell checkpoint. Any other
  | existing folder, and a folder that is the current working directory or
  | contains it, is refused with RuntimeError, at the call and again at the
  | save.

  | Example: `2760_schedule_checkpoint_async_w_timer/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/nutmeg4_pymcell4/2760_schedule_checkpoint_async_w_timer/model.py>`_ 


.. _Model__load_checkpoint:

load_checkpoint (dir: str)
--------------------------


  | Loads the state saved in a checkpoint into this model, so that the next initialize()
  | resumes the simulation from it. The checkpoint supplies the molecules, the random
  | number generator state, iteration and time, and reaction-count totals. This method
  | sets config.initial_iteration and config.initial_time to the checkpoint's iteration
  | and time.
  | It also records the model as it is at the call\: the objects it holds then count as
  | the checkpoint's, and objects added later count as new in the resumed run. So when
  | it is called, the model must hold the checkpoint's definitions, and changes for the
  | resumed run come after the call. The checkpoint's model.py builds the model from the
  | checkpoint's own files and then calls this method; a script that builds the model
  | itself must do the same. Then the checkpoint's model.py calls
  | custom_resume_and_run(model, checkpoint_dir) of the model's customization.py when
  | that defines it, which makes the changes for the resumed run, calls initialize()
  | and runs the simulation; otherwise it calls initialize() and runs the remaining
  | iterations itself.
  | It must be called before initialize(). It refuses with RuntimeError a checkpoint
  | that was changed after it was saved\: a changed or missing model.py, subsystem.py,
  | geometry.py, instantiation.py or observables.py, whose checksums
  | simulation_state.bin holds, or a damaged simulation_state.bin. Changes for the
  | resumed run are made after this call instead, e.g. in custom_resume_and_run of
  | customization.py.
  | 
  | Between this call and initialize(), the model may be changed, and the changes
  | apply from the checkpoint's iteration T on\:
  | - rates and variable_rate tables of the checkpoint's reaction rules; the restored
  |   molecules' unimolecular reaction times are drawn again when their rate changes;
  | - new reaction rules, which come after the checkpoint's;
  | - new species, release sites, visualization outputs and counts; their events
  |   before T are skipped, and the files of new counts start at T;
  | - diffusion constants, custom time steps and custom space steps, set on the
  |   ElementaryMoleculeType of a species, e.g.
  |   model.find_elementary_molecule_type('a').diffusion_constant_3d = 1e-6;
  | - partition sizes and the other physics values of config.
  | Until initialize(), RuntimeError refuses changes to config.time_step and
  | config.surface_grid_density, the geometry, the surface classes, the names of
  | species and molecule types, and the reactants of the checkpoint's reaction rules
  | and whether they are reversible. initialize() also refuses these when they were
  | changed without a setter, e.g. a vertex changed in place; a checkpoint's reaction
  | rule that was removed, replaced or moved; and a new count that writes a file of
  | the checkpoint's counts. To change a reaction, set its rate to 0 and add a new
  | rule.
  | 
  | With the checkpoint's seed, initialize() continues the count files and
  | visualization files of the run that saved the checkpoint, from T on\:
  | - each count file is cut back to its size at the save and appended to,
  |   whatever config.append_to_count_output_data is; a count file that
  |   doesn't exist is created and starts at T, a .gdat file with its header;
  | - visualization files of iterations T and later are deleted.
  | Before it changes any file, initialize() refuses with RuntimeError\:
  | - a count file shorter than at the save, whose rows before T are
  |   incomplete;
  | - count files longer than at the save, or visualization files of
  |   iterations T and later, when reports/run_report_<SEED>.txt says that
  |   the run of this seed finished; resuming would overwrite its results.
  | Only the sizes of count files are compared\: a count file that another
  | run wrote again after the save, at least as long, is not detected.
  | 
  | With another config.seed, the random number generators start from the new
  | seed, as in a run from the start, and the restored molecules' unimolecular
  | reaction times are drawn again. The count files and visualization files go
  | into the new seed's folders\: the folder of the checkpoint's seed in their
  | names, such as seed_00001, becomes the new seed's, also in the Count and
  | VizOutput objects. Each count file starts with the rows before T of the
  | checkpoint's seed, whose files stay as they are. Before it changes any file,
  | initialize() refuses with RuntimeError\:
  | - a count or a visualization output that would still write a file of the
  |   checkpoint's seed, e.g. one whose name has no seed folder;
  | - a count file of the checkpoint's seed shorter than at the save;
  | - results that the new seed already has\: its run report, a count file,
  |   visualization files, or a folder in its checkpoints folder.
  | 
  | Checkpoints do not save callbacks\: when the resumed model first runs
  | iterations or saves a checkpoint, a warning says so if it has fewer functions
  | registered with register_reaction_callback, register_mol_wall_hit_callback or
  | register_checkpoint_callback than the model that saved the checkpoint.

* | dir: str
  | Checkpoint directory, e.g. 'checkpoints/seed_00001/it_06000'.


.. _Model__add_species:

add_species (s: Species)
------------------------


  | Add a reference to a Species object to the species list.

* | s: Species

.. _Model__find_species:

find_species (name: str) -> Species
-----------------------------------


  | Find a Species object using name in the species list. 
  | Returns None if no such species is found.

* | name: str

.. _Model__add_reaction_rule:

add_reaction_rule (r: ReactionRule)
-----------------------------------


  | Add a reference to a ReactionRule object to the reaction_rules list.

* | r: ReactionRule

.. _Model__find_reaction_rule:

find_reaction_rule (name: str) -> ReactionRule
----------------------------------------------


  | Find a ReactionRule object using name in the reaction_rules list. 
  | Returns None if no such reaction rule is found.

* | name: str

.. _Model__add_surface_class:

add_surface_class (sc: SurfaceClass)
------------------------------------


  | Add a reference to a SurfaceClass object to the surface_classes list.

* | sc: SurfaceClass

.. _Model__find_surface_class:

find_surface_class (name: str) -> SurfaceClass
----------------------------------------------


  | Find a SurfaceClass object using name in the surface_classes list. 
  | Returns None if no such surface class is found.

* | name: str

.. _Model__add_elementary_molecule_type:

add_elementary_molecule_type (mt: ElementaryMoleculeType)
---------------------------------------------------------


  | Add a reference to an ElementaryMoleculeType object to the elementary_molecule_types list.

* | mt: ElementaryMoleculeType

.. _Model__find_elementary_molecule_type:

find_elementary_molecule_type (name: str) -> ElementaryMoleculeType
-------------------------------------------------------------------


  | Find an ElementaryMoleculeType object using name in the elementary_molecule_types list.
  | When the list has none, it looks for one of that name among the molecule types of
  | the simple species, e.g. the one made by Species(name='a', diffusion_constant_3d=1e-6),
  | which Model.initialize() adds to the list. Changes to it, e.g. of diffusion_constant_3d,
  | apply to the species.
  | Returns None when neither the list nor a simple species has a molecule type of that name.

* | name: str

.. _Model__load_bngl_molecule_types_and_reaction_rules:

load_bngl_molecule_types_and_reaction_rules (file_name: str, parameter_overrides: Dict[str, float]=None)
--------------------------------------------------------------------------------------------------------


  | Parses a BNGL file, only reads molecule types and reaction rules sections, 
  | i.e. ignores observables and seed species. 
  | Parameter values are evaluated and the result value is directly used.  
  | Compartments names are stored in rxn rules as strings because compartments belong 
  | to geometry objects and the subsystem is independent on specific geometry.
  | However, the compartments and their objects must be defined before initialization.

* | file_name: str
  | Path to the BNGL file to be loaded.

* | parameter_overrides: Dict[str, float] = None
  | For each key k in the parameter_overrides, if it is defined in the BNGL's parameters section,
  | its value is ignored and instead value parameter_overrides[k] is used.

  | Example: `2100_gradual_bngl_load/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4/2100_gradual_bngl_load/model.py>`_ 


.. _Model__add_release_site:

add_release_site (s: ReleaseSite)
---------------------------------


  | Adds a reference to the release site s to the list of release sites.

* | s: ReleaseSite

.. _Model__find_release_site:

find_release_site (name: str) -> ReleaseSite
--------------------------------------------


  | Finds a release site by its name, returns None if no such release site is present.

* | name: str

.. _Model__add_geometry_object:

add_geometry_object (o: GeometryObject)
---------------------------------------


  | Adds a reference to the geometry object o to the list of geometry objects.

* | o: GeometryObject

.. _Model__find_geometry_object:

find_geometry_object (name: str) -> GeometryObject
--------------------------------------------------


  | Finds a geometry object by its name, returns None if no such geometry object is present.

* | name: str

.. _Model__find_volume_compartment_object:

find_volume_compartment_object (name: str) -> GeometryObject
------------------------------------------------------------


  | Finds a geometry object by its name, the geometry object must be a BNGL compartment.
  | Returns None if no such geometry object is present.

* | name: str

.. _Model__find_surface_compartment_object:

find_surface_compartment_object (name: str) -> GeometryObject
-------------------------------------------------------------


  | Finds a geometry object that is a BNGL compartment and its surface name is name.
  | Returns None if no such geometry object is present.

* | name: str

.. _Model__load_bngl_compartments_and_seed_species:

load_bngl_compartments_and_seed_species (file_name: str, default_release_region: Region=None, parameter_overrides: Dict[str, float]=None)
-----------------------------------------------------------------------------------------------------------------------------------------


  | First loads section compartments and for each 3D compartment that does not 
  | already exist as a geometry object in this Instantiation object, creates a 
  | box with compartment's volume and also sets its 2D (membrane) compartment name.
  | When multiple identical geometry objects are added to the final Model object, 
  | only one copy is left so one can merge multiple Instantiation objects that created 
  | compartments assuming that their volume is the same.        
  | Then loads section seed species from a BNGL file and creates release sites according to it.
  | All elementary molecule types used in the seed species section must be already defined in subsystem.
  | If an item in the BNGL seed species section does not have its compartment set,
  | the argument default_region must be set and the molecules are then released into or onto the 
  | default_region.

* | file_name: str
  | Path to the BNGL file.

* | default_release_region: Region = None
  | Used as region for releases for seed species that have no compartments specified.

* | parameter_overrides: Dict[str, float] = None
  | For each key k in the parameter_overrides, if it is defined in the BNGL's parameters section,
  | its value is ignored and instead value parameter_overrides[k] is used.

  | Example: `2100_gradual_bngl_load/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4/2100_gradual_bngl_load/model.py>`_ 


.. _Model__add_viz_output:

add_viz_output (viz_output: VizOutput)
--------------------------------------


  | Adds a reference to the viz_output object to the list of visualization output specifications.

* | viz_output: VizOutput

.. _Model__add_count:

add_count (count: Count)
------------------------


  | Adds a reference to the count object to the list of count specifications.

* | count: Count

.. _Model__find_count:

find_count (name: str) -> Count
-------------------------------


  | Finds a count object by its name, returns None if no such count is present.

* | name: str

.. _Model__load_bngl_observables:

load_bngl_observables (file_name: str, observables_path_or_file: str=None, parameter_overrides: Dict[str, float]=None, observables_output_format: CountOutputFormat=CountOutputFormat.AUTOMATIC_FROM_EXTENSION)
---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------


  | Loads section observables from a BNGL file and creates Count objects according to it.
  | All elementary molecule types used in the seed species section must be defined in subsystem.

* | file_name: str
  | Path to the BNGL file.

* | observables_path_or_file: str = None
  | Directory prefix or file name where observable values will be stored.
  | If a directory such as './react_data/seed_' + str(SEED).zfill(5) + '/' or an empty 
  | string/unset is used, each observable gets its own file and the output file format for created Count 
  | objects is CountOutputFormat.DAT.
  | When not set, this path is used: './react_data/seed_' + str(model.config.seed).zfill(5) + '/'.
  | If a file has a .gdat extension such as 
  | './react_data/seed_' + str(SEED).zfill(5) + '/counts.gdat', all observable are stored in this 
  | file and the output file format for created Count objects is CountOutputFormat.GDAT.
  | Must not be empty when observables_output_format is explicitly set to CountOutputFormat.GDAT.

* | parameter_overrides: Dict[str, float] = None
  | For each key k in the parameter_overrides, if it is defined in the BNGL's parameters section,
  | its value is ignored and instead value parameter_overrides[k] is used.

* | observables_output_format: CountOutputFormat = CountOutputFormat.AUTOMATIC_FROM_EXTENSION
  | Selection of output format. Default setting uses automatic detection
  | based on contents of the 'observables_path_or_file' attribute.

  | Example: `2100_gradual_bngl_load/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4/2100_gradual_bngl_load/model.py>`_ 


.. _Model__get_molecule_ids:

get_molecule_ids (pattern: Complex=None) -> List[int]
-----------------------------------------------------


  | Returns a list of ids of molecules.
  | If the arguments pattern is not set, the list of all molecule ids is returned.  
  | If the argument pattern is set, the list of all molecule ids whose species match 
  | the pattern is returned.

* | pattern: Complex = None
  | BNGL pattern to select molecules based on their species, might use compartments.

  | Example: `1910_get_molecule_ids_w_pattern/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/1910_get_molecule_ids_w_pattern/model.py>`_ 


.. _Model__get_molecule:

get_molecule (id: int) -> Molecule
----------------------------------


  | Returns information on a molecule from the simulated environment.
  | Raises a RuntimeError if the molecule does not exist.

* | id: int
  | Unique id of the molecule to be retrieved.

  | Example: `1900_molecule_introspection/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/1900_molecule_introspection/model.py>`_ 


.. _Model__get_species_name:

get_species_name (species_id: int) -> str
-----------------------------------------


  | Returns a string representing canonical species name in the BNGL format.

* | species_id: int
  | Id of the species.

  | Example: `1850_run_unimol_rxn_in_callback/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/1850_run_unimol_rxn_in_callback/model.py>`_ 


.. _Model__get_vertex:

get_vertex (object: GeometryObject, vertex_index: int) -> List[float]
---------------------------------------------------------------------


  | Returns coordinates of a vertex.

* | object: GeometryObject
* | vertex_index: int
  | This is the index of the vertex in the geometry object's vertex_list.

  | Example: `1340_get_vertex/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/1340_get_vertex/model.py>`_ 


.. _Model__get_wall:

get_wall (object: GeometryObject, wall_index: int) -> Wall
----------------------------------------------------------


  | Returns information about a wall belonging to a given object.

* | object: GeometryObject
  | Geometry object whose wall to retrieve.

* | wall_index: int
  | This is the index of the wall in the geometry object's walls (wall_list).

  | Example: `1330_get_wall/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/1330_get_wall/model.py>`_ 


.. _Model__get_vertex_unit_normal:

get_vertex_unit_normal (object: GeometryObject, vertex_index: int) -> List[float]
---------------------------------------------------------------------------------


  | Returns sum of all wall normals that use this vertex converted to a unit vector of 
  | length 1 um (micrometer).
  | This represents the unit vector pointing outwards from the vertex.

* | object: GeometryObject
  | Geometry object whose vertex to retrieve.

* | vertex_index: int
  | This is the index of the vertex in the geometry object's vertex_list.

  | Example: `1320_get_vertex_unit_normal/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/1320_get_vertex_unit_normal/model.py>`_ 


.. _Model__get_wall_unit_normal:

get_wall_unit_normal (object: GeometryObject, wall_index: int) -> List[float]
-----------------------------------------------------------------------------


  | Returns wall normal converted to a unit vector of length 1um.

* | object: GeometryObject
  | Geometry object whose wall's normal to retrieve.

* | wall_index: int
  | This is the index of the wall in the geometry object's walls (wall_list).

  | Example: `1310_get_wall_unit_normal/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/1310_get_wall_unit_normal/model.py>`_ 


.. _Model__get_object_area:

get_object_area (object: GeometryObject) -> float
-------------------------------------------------


  | Returns the area of the object in um^2: the sum of the areas of its walls,
  | at their current positions (after vertex moves).
  | The model must be initialized.

* | object: GeometryObject
  | Geometry object whose area to retrieve.

  | Example: `1350_get_object_area_volume/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/1350_get_object_area_volume/model.py>`_ 


.. _Model__get_object_volume:

get_object_volume (object: GeometryObject) -> float
---------------------------------------------------


  | Returns the signed volume of the object in um^3, at the current positions of its
  | vertices (after vertex moves).
  | It is positive when the walls face outward (right-hand rule) and negative for an
  | inside-out object. For an object of several shells it is the sum of their signed
  | volumes, so a cavity is subtracted.
  | Raises a ValueError when the object is non-watertight, that is, when one of its
  | edges belongs to only one wall.
  | The model must be initialized.

* | object: GeometryObject
  | Geometry object whose volume to retrieve.

  | Example: `1350_get_object_area_volume/model.py <https://github.com/mcellteam/mcell_tests/blob/master/tests/pymcell4_positive/1350_get_object_area_volume/model.py>`_ 


.. _Model__get_wall_color:

get_wall_color (object: GeometryObject, wall_index: int) -> Color
-----------------------------------------------------------------


  | Returns color of a wall.

* | object: GeometryObject
  | Geometry object whose wall's color to retrieve.

* | wall_index: int
  | This is the index of the wall in the geometry object's walls (wall_list).


.. _Model__set_wall_color:

set_wall_color (object: GeometryObject, wall_index: int, color: Color)
----------------------------------------------------------------------


  | Sets color of a wall.

* | object: GeometryObject
  | Geometry object whose wall's color to set.

* | wall_index: int
  | This is the index of the wall in the geometry object's walls (wall_list).

* | color: Color
  | Color to be set.



