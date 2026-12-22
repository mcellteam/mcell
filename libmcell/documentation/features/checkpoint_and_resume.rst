.. _checkpoint_and_resume_section:

*********************
Checkpoint and Resume
*********************

Overview
########

A checkpoint is a folder that holds the state of a simulation at the start of
an iteration. The simulation can be resumed from it in a new process, and it
then continues with that iteration.

Checkpoints work for models written with the Python API, and for models
exported from CellBlender, whose ``model.py`` is generated from the data model
by ``data_model_to_pymcell``. For MDL files, MCell3's engine
(``mcell model.mdl``) has checkpoints of its own, which this page doesn't
describe, and MCell4's MDL path (``mcell -mcell4 model.mdl``) can't save or
resume checkpoints.

A resumed simulation:

* gives the same count files and visualization files, byte for byte, as a
  simulation that wasn't stopped, under the conditions of `Identical results`_;
* calls the callbacks of the simulation that saved the checkpoint, once it has
  registered them again (`Callbacks on a resume`_);
* may run a changed model: the changes are made before the simulation
  continues (`Changing the model on a resume`_);
* may be coupled to another simulator, such as NEURON, that exchanges data
  with MCell between calls of ``model.run_iterations()``: the checkpoint is
  saved right after an exchange, and the other simulator saves its state into
  it (`Coupled simulations`_).

The `Example`_ shows the first three, and `Example: a coupled simulation`_ the
fourth.

NOTE: this documentation is not generated automatically and may get out of date.
Check the generated API reference when needed.


Saving a checkpoint
###################

A simulation asks for a checkpoint in one of these ways:

* :ref:`Model.schedule_checkpoint <Model__schedule_checkpoint>` asks for a
  checkpoint at the start of a given iteration, or of the next one, and says
  whether the simulation stops after the save or continues;
* :ref:`Model.save_checkpoint <Model__save_checkpoint>` saves at once when it is
  called between calls of :ref:`Model.run_iterations <Model__run_iterations>`,
  and at the start of the next iteration when it is called during one, for
  example from a callback; the simulation continues;
* the signal SIGUSR1 asks for a checkpoint at the start of the next iteration,
  after which the simulation continues; SIGUSR2 asks for the same, after which
  the simulation stops;
* the signal SIGALRM asks for the same as SIGUSR2, or as SIGUSR1 when
  :ref:`Config.continue_after_sigalrm <Config__continue_after_sigalrm>` is True.

When
:ref:`Config.checkpoint_at_run_iterations_end <Config__checkpoint_at_run_iterations_end>`
is True, the requests that would be saved at the start of the next iteration
are saved where the running call of
:ref:`Model.run_iterations <Model__run_iterations>` ends instead, for a
simulation coupled to another simulator (`Coupled simulations`_).

MCell handles these signals from :ref:`Model.initialize <Model__initialize>`
to :ref:`Model.end_simulation <Model__end_simulation>`, except on Windows. A
model exported from CellBlender can call the two methods from
``custom_init_and_run`` of its ``customization.py``, after
``model.initialize()``.

A checkpoint is saved at the start of an iteration, before anything else
happens in it: releases, counts, visualization output, and the diffusion and
reactions of volume and surface molecules. A checkpoint at iteration N holds
the state after iterations 0 to N - 1, at time N * time_step, and a simulation
resumed from it starts with iteration N. A request made while an iteration
runs, from a callback or from another thread, is saved at the start of a later
iteration; :ref:`Model.schedule_checkpoint <Model__schedule_checkpoint>` gives
the rules. Requests for later iterations that aren't saved yet are saved with
the checkpoint, and a simulation resumed from it makes them again: it saves
those checkpoints too, and stops where one of them asks to stop.

The checkpoint goes into the folder ``checkpoints/seed_<SEED>/it_<ITERATION>``,
for example ``checkpoints/seed_00001/it_10``, unless ``custom_dir`` names
another. MCell first writes the rows that the count files wait for, then writes
the checkpoint into a temporary folder ``.tmp_<name>`` next to it, and gives it
its name only when it is complete. A crash of the process or of the machine
then leaves the previous or the new checkpoint complete under that name. When
the folder has its name, MCell prints
``Saved checkpoint in iteration <ITERATION> into <folder>``.

A function registered with
:ref:`Model.register_checkpoint_callback <Model__register_checkpoint_callback>`
is called at every save, whatever asked for it, after MCell has written its
files and before the folder gets its name. It gets a
:ref:`CheckpointInfo <generated/callbacks:checkpointinfo>` and its context, and
can write files of its own into :ref:`CheckpointInfo.dir <CheckpointInfo__dir>`,
which become part of the checkpoint. This is how a model saves what MCell
doesn't save (`The hooks of customization.py`_).


What a checkpoint holds
#######################

* ``model.py``, ``subsystem.py``, ``geometry.py``, ``instantiation.py`` and
  ``observables.py``: the model as it was at the save, as Python code. The
  checkpoint's ``model.py`` resumes the simulation (`Resuming a simulation`_).
* ``simulation_state.bin``: the iteration, the time and the seed; every volume
  and surface molecule, with its position and times; the states of the random
  number generators; the counts, with the sizes of their files; the numbers of
  registered callbacks; the requests for later checkpoints; and checksums of
  the five Python files.
* The files that registered checkpoint functions wrote.

A checkpoint doesn't hold the Python objects of the script: the functions
registered as callbacks, their context objects, the script's own variables, or
the state of a simulator coupled to MCell. Nor does it hold the files that the
model's own code writes. The resumed simulation registers its callbacks again,
and a checkpoint function saves the rest (`Callbacks on a resume`_,
`The hooks of customization.py`_).

:ref:`Model.load_checkpoint <Model__load_checkpoint>` refuses a checkpoint that
was changed after the save: an edited or missing Python file, or a damaged
``simulation_state.bin``. Changes for the resumed simulation are made in code
instead (`Changing the model on a resume`_).

Checkpoints that earlier versions of MCell4 saved hold ``simulation_state.py``
instead of ``simulation_state.bin``. Their own ``model.py`` still resumes them
as those versions did: it sets the saved state through fields of the model,
without :ref:`Model.load_checkpoint <Model__load_checkpoint>`. So the checks,
the hooks of ``customization.py`` and the rules for output files on this page
don't apply to them, and their count files are appended to as they are.


Resuming a simulation
#####################

The checkpoint's own ``model.py`` resumes the simulation. It builds the model
from the checkpoint's files, calls
:ref:`Model.load_checkpoint <Model__load_checkpoint>`, and runs the rest of the
simulation.

* **Models exported from CellBlender:** the generated ``model.py`` looks for a
  checkpoint whenever it runs. When ``checkpoints/seed_<SEED>/`` holds one, for
  the seed of the run, it imports the ``model.py`` of the checkpoint with the
  highest iteration there
  (:ref:`run_utils.get_last_checkpoint_dir <run_utils__get_last_checkpoint_dir>`),
  which resumes the simulation, and exits when the simulation has finished. So
  running the model again with the same seed resumes it. To run it from the
  start again, move ``checkpoints/seed_<SEED>/`` away.
* **Python API models:** run the checkpoint's ``model.py`` from the model's
  folder, for example::

      python3 checkpoints/seed_00001/it_10/model.py

  It uses the ``customization.py`` of the folder it is run from, if there is
  one. The same command resumes an earlier checkpoint of a model exported from
  CellBlender.

After :ref:`Model.load_checkpoint <Model__load_checkpoint>`, the checkpoint's
``model.py`` does one of three things, depending on ``customization.py``:

#. Without ``custom_resume_and_run`` and ``custom_init_and_run``, or without
   ``customization.py``: it calls ``model.initialize()``, runs the remaining
   iterations in one call of ``model.run_iterations()``, and calls
   ``model.end_simulation()``.
#. With ``custom_init_and_run`` but not ``custom_resume_and_run``: the same,
   after a warning that the run loop of ``custom_init_and_run``, the callbacks
   it registers and a simulator it couples to MCell are not resumed.
#. With ``custom_resume_and_run``: it registers ``custom_save_checkpoint``, if
   ``customization.py`` defines it, and calls
   ``custom_resume_and_run(model, checkpoint_dir)``, which makes the changes
   for the resumed simulation, calls ``model.initialize()`` and runs the
   simulation (`The hooks of customization.py`_).

``custom_config`` of ``customization.py`` isn't run on a resume, and a warning
says so: the checkpoint's files hold the changes it made.

A script can also resume a checkpoint itself. It builds the model from the
checkpoint's definitions, calls
:ref:`Model.load_checkpoint <Model__load_checkpoint>` right away, and goes on
as ``custom_resume_and_run`` does.


The hooks of customization.py
#############################

Two functions of ``customization.py`` take part in checkpoints. For a model
exported from CellBlender, ``data_model_to_pymcell`` writes both into a new
``customization.py`` as commented-out templates. It never changes an existing
``customization.py``, so there they are added by hand.

``custom_save_checkpoint(model, info)``
   is called at every save, as a function registered with
   :ref:`Model.register_checkpoint_callback <Model__register_checkpoint_callback>`
   is, with ``info`` a :ref:`CheckpointInfo <generated/callbacks:checkpointinfo>`.
   It writes into ``info.dir`` what MCell doesn't save, for example the context
   objects of callbacks, the variables of the run loop, the state of a coupled
   simulator, and the sizes of the files that the model's own code writes. The
   generated ``model.py`` registers it in a run from the start, and the
   checkpoint's ``model.py`` on a resume through ``custom_resume_and_run``, so
   ``customization.py`` doesn't register it itself. A Python API model
   registers it in its own ``model.py``, as the `Example`_ does.

``custom_resume_and_run(model, checkpoint_dir)``
   gets the model built from the checkpoint's files, with the checkpoint
   loaded. It does the following, in this order:

   #. the changes that come before ``model.initialize()``
      (`Changing the model on a resume`_);
   #. ``model.initialize()``, which restores the saved state and applies these
      changes;
   #. restores what ``custom_save_checkpoint`` saved, reading it from
      ``checkpoint_dir``;
   #. registers the callbacks again (`Callbacks on a resume`_);
      ``custom_save_checkpoint`` is registered already;
   #. the changes that come after ``model.initialize()``;
   #. reopens the files that the model's own code writes, cut back to the
      checkpoint's time;
   #. runs the remaining iterations, with calls of ``model.run_iterations()``
      that end at the same iterations as the original simulation's
      (`Identical results`_), and calls ``model.end_simulation()``.

   :ref:`Config.initial_iteration <Config__initial_iteration>` holds the
   checkpoint's iteration, so the counters of a run loop start from it.


Callbacks on a resume
#####################

A checkpoint doesn't save the functions registered with
:ref:`Model.register_reaction_callback <Model__register_reaction_callback>`,
:ref:`Model.register_mol_wall_hit_callback <Model__register_mol_wall_hit_callback>`
and
:ref:`Model.register_checkpoint_callback <Model__register_checkpoint_callback>`,
nor their context objects. A resumed simulation registers its functions again
after ``model.initialize()``, before it runs iterations. Reactions and wall
hits happen only inside ``model.run_iterations()``, and saves only inside it,
``model.save_checkpoint()`` and ``model.end_simulation()``, so no call is
missed. A context object that the functions change, such as the count of the
`Example`_, is saved by ``custom_save_checkpoint`` and restored from
``checkpoint_dir`` before the function is registered again.

When the resumed model first runs iterations or saves a checkpoint, a warning
says so if fewer functions are registered with one of these methods than in
the model that saved the checkpoint.


Changing the model on a resume
##############################

``custom_resume_and_run`` may change the model before and after
``model.initialize()``. The changes apply from the checkpoint's iteration on.
These lists are those of the template that ``data_model_to_pymcell`` writes.

Before ``model.initialize()``; a change also applies to the molecules restored
from the checkpoint:

* rates of a ReactionRule: ``fwd_rate``, ``rev_rate`` and ``variable_rate``;
* diffusion, on the ElementaryMoleculeType of a species, for example
  ``model.find_elementary_molecule_type('a').diffusion_constant_3d = 1e-6``:
  ``diffusion_constant_3d``, ``diffusion_constant_2d``, ``custom_time_step``
  and ``custom_space_step`` (`Known limits`_);
* new species, molecule types, reaction rules, counts, visualization outputs
  and release sites; only releases timed at or after the checkpoint's time
  release molecules, and the files of new counts start at that time;
* config: a new seed, ``total_iterations``, partition sizes and the other
  physics values except those below; notifications and warnings.

These can't be changed on a resume, and MCell refuses changes to them with
RuntimeError: ``config.time_step``, ``config.surface_grid_density``, the
geometry, the surface classes, the names of species and molecule types, and
the reactants of the checkpoint's reaction rules and whether they are
reversible. A reaction rule of the checkpoint can't be removed: to switch it
off, set its rate to 0. To change a reaction, set the rule's rate to 0 and add
a new rule.

After ``model.initialize()``, as during a run:

* rates: ``fwd_rate`` and ``rev_rate`` of a ReactionRule;
* molecules: :ref:`Model.release_molecules <Model__release_molecules>`,
  :ref:`Molecule.remove <Molecule__remove>`;
* callbacks: registered again (`Callbacks on a resume`_).

With another :ref:`Config.seed <Config__seed>`, the resumed simulation is a
different random continuation of the checkpoint's state: the random number
generators start from the new seed, the restored molecules' unimolecular
reaction times are drawn again, and the output files go into the new seed's
folders (`Output files of a resumed run`_).

:ref:`Model.load_checkpoint <Model__load_checkpoint>` describes these changes
in full.


Output files of a resumed run
#############################

MCell continues its own count files and visualization files.
:ref:`Model.load_checkpoint <Model__load_checkpoint>` gives the rules in full;
in short:

* **The checkpoint's seed:** each count file is cut back to its size at the
  save and appended to, whatever
  :ref:`Config.append_to_count_output_data <Config__append_to_count_output_data>`
  is, and the visualization files of the checkpoint's iteration and later are
  deleted. Before it changes any file, ``model.initialize()`` refuses a count
  file shorter than at the save. It also refuses count files longer than at the
  save, and visualization files of the checkpoint's iteration and later, when
  the run of this seed finished: resuming would overwrite its results.
* **Another seed:** the count files and visualization files go into the new
  seed's folders. Each count file starts with the rows before the checkpoint's
  time from the checkpoint's seed, whose files stay as they are. Before it
  changes any file, ``model.initialize()`` refuses an output that would still
  write a file of the checkpoint's seed, and results that the new seed already
  has.

MCell manages only its own files. ``custom_resume_and_run`` reopens the files
that the model's own code writes, cut back to the checkpoint's time, from what
``custom_save_checkpoint`` saved.


Identical results
#################

A resumed simulation gives the same results as a simulation that wasn't
stopped: its count files and visualization files are identical byte for byte,
and so are the molecules and random number generator states of the
checkpoints it saves later. Run reports, logs and the text of a checkpoint's
``model.py`` are not part of this. It holds for every way of asking for a
checkpoint, when:

* the model isn't changed and the seed is the same;
* the resumed simulation ends its calls of ``model.run_iterations()`` at the
  same iterations as the original simulation did.

The end of each call of ``model.run_iterations()`` is a barrier, as releases,
counts and visualization outputs are: no diffusion step of a volume or surface
molecule runs past it. So splitting a simulation into calls in another way
changes its results. A checkpoint isn't a barrier. A checkpoint saved inside a
call can hold molecules already simulated past its time, such as reaction
products, or molecules whose custom time step is longer than the time step,
and the resumed simulation keeps their times. A stop at a checkpoint
(``continue_simulation=False``) therefore isn't the end of a call in this
sense: the resumed simulation continues as the call that stopped would have,
and the checkpoint's own ``model.py`` runs the remaining iterations in one
call. `The order of events in an iteration`_ gives the barriers with the other
events of an iteration.


The order of events in an iteration
###################################

Iteration N runs from time N * time_step to (N + 1) * time_step. What a model
sees of it happens in this order:

#. the checkpoints at iteration N are saved, and the functions registered with
   :ref:`Model.register_checkpoint_callback <Model__register_checkpoint_callback>`
   are called;
#. the releases timed in the iteration are made, in the order of their
   release times: with a time step of 1 µs, a release at 10.5 µs is made in
   iteration 10, and its molecules start at 10.5 µs;
#. the counts write their rows for time N * time_step;
#. the visualization outputs write their frames of iteration N;
#. the concentration and flux clamps of volume molecules release their
   molecules;
#. the volume and surface molecules diffuse and react up to
   (N + 1) * time_step, and the functions registered with
   :ref:`Model.register_reaction_callback <Model__register_reaction_callback>`
   and
   :ref:`Model.register_mol_wall_hit_callback <Model__register_mol_wall_hit_callback>`
   are called;
#. MCell checks for Ctrl-C: when it was pressed, MCell writes the count rows
   up to this iteration, and the call of ``model.run_iterations()`` ends and
   raises KeyboardInterrupt. The simulation can go on, end or be saved as after
   any other call.

A count row at time N * time_step therefore holds the releases of iteration N,
also those timed later in it, and the reactions of iterations 0 to N - 1.

Releases, counts, visualization outputs and the end of each call of
``model.run_iterations()`` are barriers: the diffusion step of a volume or
surface molecule ends at the next barrier at the latest. A checkpoint isn't a
barrier. A checkpoint at the iteration of a barrier holds no molecule
simulated past its time, while one at another iteration can
(`Identical results`_).

A call of :ref:`Model.run_iterations <Model__run_iterations>` that ends at
iteration N returns after iteration N - 1 and runs no event of iteration N.
:ref:`Model.initialize <Model__initialize>`
runs no event of iteration 0 either: the releases at time 0 come with the
first call. When a call returns:

* no volume or surface molecule is simulated past N * time_step;
* the counts have their rows up to iteration N - 1, and
  :ref:`Count.get_current_value <Count__get_current_value>` gives their values
  at N * time_step, before the releases of iteration N. MCell writes the rows
  into the files in batches, so a file may not hold the last ones yet;
* the next call starts with iteration N, and so with its checkpoint saves,
  which hold what code between the calls changed, such as rates, or molecules
  released or removed;
* :ref:`Model.save_checkpoint <Model__save_checkpoint>` called between the
  calls saves at once;
* after the last call, :ref:`Model.end_simulation <Model__end_simulation>`
  runs iteration N up to its visualization output: the checkpoint saves, the
  releases, the count rows and the frames. When the last call stopped at a
  checkpoint, it runs none of them.

An error raised in a function registered for reactions or wall hits ends the
call in the middle of an iteration: some molecules were simulated in it and
others weren't, so the simulation can neither go on nor be saved.
:ref:`Model.end_simulation <Model__end_simulation>` then only writes the count
rows up to that iteration. Ctrl-C pressed while such a function runs raises
KeyboardInterrupt in the function, which is such an error.


Coupled simulations
###################

In a coupled simulation, MCell runs together with another simulator, such as
NEURON. The two exchange data between calls of
:ref:`Model.run_iterations <Model__run_iterations>`, every n iterations: after
a call, MCell sends what the other simulator needs, such as a count, and sets
what it gets back, such as a rate, for the next call. The iterations at which
they exchange are the exchange steps.

At the end of a call, MCell's state, the run loop and the other simulator,
which waits for MCell's data, belong together, so a checkpoint saved there is
a consistent cut of the coupled simulation: a state from which both
simulators can continue together. A checkpoint at an exchange step N
is saved by the call that starts at N, before it simulates anything, so it
holds the result of the exchange at N
(`The order of events in an iteration`_). A coupled model gets its
checkpoints there in two ways:

* :ref:`Model.schedule_checkpoint <Model__schedule_checkpoint>` for an
  exchange step saves there;
* :ref:`Config.checkpoint_at_run_iterations_end <Config__checkpoint_at_run_iterations_end>`,
  when True, saves the checkpoints whose iteration MCell chooses where the
  running call ends: those of ``schedule_checkpoint`` with iteration 0, of the
  signals, of ``save_checkpoint`` called during an iteration, and requests for
  an iteration that had already started. They land on exchange steps when
  every call ends at one. It is set before ``model.initialize()``, in
  ``custom_config`` for a model exported from CellBlender, and a resumed model
  takes it from the checkpoint. Its API reference gives the full rules.

:ref:`Model.save_checkpoint <Model__save_checkpoint>` called between calls
saves at once, wherever the loop calls it: called before the exchange, it
saves a checkpoint without the exchange's result. A coupled model therefore
asks for its checkpoints with ``schedule_checkpoint`` or a signal.

MCell saves only its own state. ``custom_save_checkpoint``, which MCell calls
at every save, has the other simulator save its state into ``info.dir``, the
checkpoint's folder, and ``custom_resume_and_run`` starts the other simulator
from there before it runs the loop (`The hooks of customization.py`_). The
resumed simulation gives the same results as one that wasn't stopped
(`Identical results`_) when:

* the other simulator resumes exactly from the state it saved;
* the resumed loop makes the same exchanges as the original one, at the same
  iterations;
* the exchange at the checkpoint's iteration isn't made again: the checkpoint
  holds its result.

So a coupled loop doesn't exchange again before a call of
``model.run_iterations()`` has finished, also on a resume. A run from the
start may exchange once before its first call, to start from the other
simulator's initial values. A resumed run starts with the call that begins at
the checkpoint's iteration, and neither simulator sends or receives anything
before it. An exchange made again on a resume would give the other simulator
the same data twice: a state that changes at each exchange would then differ
from the original run's, and so would the results.

A call that stops at a checkpoint returns fewer iterations than it was asked
for, and the loop ends there. ``model.end_simulation()`` may save a checkpoint
too, at the last iteration, so the loop calls it before it stops the other
simulator. `Example: a coupled simulation`_ shows such a loop.


Known limits
############

* A Species made from a name ignores ``diffusion_constant_3d``,
  ``diffusion_constant_2d``, ``custom_time_step`` and ``custom_space_step``
  when they are set after the Species was created, in a run from the start
  too. On a resume, set them on its molecule type, found with
  :ref:`Model.find_elementary_molecule_type <Model__find_elementary_molecule_type>`.
* A molecule type with both a custom time step and a custom space step uses
  the time step, without a message. To change a custom time step into a custom
  space step on a resume, first set ``custom_time_step`` to ``m.FLT_UNSET``;
  0 counts as set.
* Values set on the molecule types inside reaction rules, releases, counts and
  surface classes are ignored without a message, in a run from the start too.
  Set them on the model's molecule type, found with
  :ref:`Model.find_elementary_molecule_type <Model__find_elementary_molecule_type>`.
* Only the sizes of count files are compared: a count file that another run of
  the same seed wrote again after the save, at least as long, isn't detected,
  and the resumed simulation appends to its rows.
* A checkpoint that misses one of its Python files stops with Python's
  ``ModuleNotFoundError`` before MCell's own message, because its ``model.py``
  imports the other files before it calls ``Model.load_checkpoint``.
* A resume can't change the time step, the surface grid density, the geometry
  or the surface classes, and a checkpoint saved after vertices were moved
  during the run can't be resumed.
* MCell4's MDL path (``mcell -mcell4 model.mdl``) can't save or resume
  checkpoints.


Example
#######

A Python API model in which volume molecules a and b react to c in a box. A
reaction callback counts the reactions in a dict, its context.
``custom_save_checkpoint`` saves the dict into each checkpoint, and
``custom_resume_and_run`` reads it back after ``model.initialize()`` and
registers the callback again. With an argument N, ``model.py`` stops at a
checkpoint at iteration N.

``model.py``:

.. code-block:: python

   import os
   import sys

   MCELL_PATH = os.environ.get('MCELL_PATH', '')
   if MCELL_PATH:
       sys.path.append(os.path.join(MCELL_PATH, 'lib'))
   else:
       print('Error: variable MCELL_PATH that is used to find the mcell library was not set.')
       sys.exit(1)

   import mcell as m

   import customization

   # with an argument N, the run stops at a checkpoint at iteration N
   STOP_AT = int(sys.argv[1]) if len(sys.argv) > 1 else 0

   model = m.Model()
   model.config.seed = 1
   model.config.time_step = 1e-6
   model.config.total_iterations = 20

   # volume molecules a and b react to c
   a = m.Species(name='a', diffusion_constant_3d=1e-6)
   b = m.Species(name='b', diffusion_constant_3d=1e-6)
   c = m.Species(name='c', diffusion_constant_3d=1e-6)
   model.add_species(a)
   model.add_species(b)
   model.add_species(c)

   a_b_to_c = m.ReactionRule(
       name='a_b_to_c', reactants=[a.inst(), b.inst()], products=[c.inst()], fwd_rate=1e9)
   model.add_reaction_rule(a_b_to_c)

   box = m.geometry_utils.create_box('box', 1)
   model.add_geometry_object(box)

   model.add_release_site(m.ReleaseSite(
       name='rel_a', complex=a.inst(), region=box, number_to_release=1000))
   model.add_release_site(m.ReleaseSite(
       name='rel_b', complex=b.inst(), region=box, number_to_release=1000))

   for s in [a, b, c]:
       model.add_count(m.Count(
           name=s.name, expression=m.CountTerm(species_pattern=s.inst()),
           file_name='./react_data/seed_00001/' + s.name + '.dat'))

   model.add_viz_output(m.VizOutput(
       output_files_prefix='./viz_data/seed_00001/Scene', every_n_timesteps=5))

   # custom_save_checkpoint saves into each checkpoint what MCell doesn't save
   model.register_checkpoint_callback(
       lambda info, model: customization.custom_save_checkpoint(model, info), model)

   model.initialize()

   # reaction callbacks are registered after initialize()
   model.register_reaction_callback(
       customization.count_reaction, customization.calls, a_b_to_c)

   if STOP_AT:
       model.schedule_checkpoint(STOP_AT, continue_simulation=False)

   model.run_iterations(model.config.total_iterations)
   model.end_simulation()
   print('reaction callback calls:', customization.calls['n'])

``customization.py``:

.. code-block:: python

   import json
   import os

   # the context of the reaction callback
   calls = {'n': 0}


   def count_reaction(info, context):
       context['n'] += 1


   def custom_save_checkpoint(model, info):
       # MCell doesn't save the callback's context: save it into the checkpoint
       with open(os.path.join(info.dir, 'calls.json'), 'w') as f:
           json.dump(calls, f)


   def custom_resume_and_run(model, checkpoint_dir):
       # changes for the resumed run come here, before initialize(), e.g.
       # model.find_reaction_rule('a_b_to_c').fwd_rate = 2e9
       model.initialize()

       # restore what custom_save_checkpoint saved, then register the callback again
       with open(os.path.join(checkpoint_dir, 'calls.json')) as f:
           calls.update(json.load(f))
       model.register_reaction_callback(
           count_reaction, calls, model.find_reaction_rule('a_b_to_c'))

       model.run_iterations(model.config.total_iterations - model.config.initial_iteration)
       model.end_simulation()
       print('reaction callback calls:', calls['n'])

With MCELL_PATH set (:ref:`setting_system_variables`), these commands run the
model once without a stop, and once stopped at iteration 10 and resumed, each
in its own folder, and then compare the results:

.. code-block:: text

   mkdir uninterrupted stopped
   cp model.py customization.py uninterrupted/
   cp model.py customization.py stopped/
   cd uninterrupted
   python3 model.py
   cd ../stopped
   python3 model.py 10
   python3 checkpoints/seed_00001/it_10/model.py
   cd ..
   diff -r uninterrupted/react_data stopped/react_data
   diff -r uninterrupted/viz_data stopped/viz_data

``python3 model.py 10`` prints, among other lines:

.. code-block:: text

   Saved checkpoint in iteration 10 into checkpoints/seed_00001/it_10/
   Iteration 10, simulation finished successfully, terminated with a checkpoint
   reaction callback calls: 12

The checkpoint's folder holds ``calls.json`` next to MCell's files. The resume
prints, among other lines:

.. code-block:: text

   Iterations: 10 of 20 (resuming a checkpoint)
   Iteration 20, simulation finished successfully
   reaction callback calls: 25

The run without a stop also ends with ``reaction callback calls: 25``, and both
``diff`` commands print nothing. Uncommented, the rate change in
``custom_resume_and_run`` applies from iteration 10 on: the rows of the count
files up to 10 µs stay the same, and the later ones change.


Example: a coupled simulation
#############################

A Python API model in which volume molecules a and b react to c in a box,
coupled to a partner process that stands in for another simulator, such as
NEURON. After each call of ``model.run_iterations(10)``, MCell sends the partner
the count of a, and the partner returns the rate of the reaction, from a state x
that it updates with each count. The first exchange, before the first call,
sends a count of 0: the releases at time 0 come with the first call
(`The order of events in an iteration`_).

``model.py`` sets
:ref:`Config.checkpoint_at_run_iterations_end <Config__checkpoint_at_run_iterations_end>`.
With an argument T, a reaction callback asks for a checkpoint and a stop at
its first reaction from T µs on, with
:ref:`Model.schedule_checkpoint <Model__schedule_checkpoint>` and iteration 0:
MCell chooses the iteration, the end of the running call, which is an exchange
step. ``custom_save_checkpoint`` has the partner save x into the checkpoint,
and ``custom_resume_and_run`` starts the partner from it and runs the loop
without a first exchange.

The partner runs in a process of its own, which ``multiprocessing`` starts
with its spawn method, available on every platform. The new process imports
``model.py`` again, so ``model.py`` builds and runs the model only under
``if __name__ == '__main__':``, and the partner's function is in
``customization.py``. The checkpoint's own ``model.py`` doesn't resume the
simulation when the partner's process imports it.

``model.py``:

.. code-block:: python

   import os
   import sys

   MCELL_PATH = os.environ.get('MCELL_PATH', '')
   if MCELL_PATH:
       sys.path.append(os.path.join(MCELL_PATH, 'lib'))
   else:
       print('Error: variable MCELL_PATH that is used to find the mcell library was not set.')
       sys.exit(1)

   import mcell as m

   import customization

   # the partner's process imports this file again: the model is built and run only
   # when the file is run
   if __name__ == '__main__':
       # with an argument T, the run stops at a checkpoint that the first reaction
       # from T µs on asks for
       T = float(sys.argv[1]) * 1e-6 if len(sys.argv) > 1 else None

       model = m.Model()
       model.config.seed = 1
       model.config.time_step = 1e-6
       model.config.total_iterations = 40
       # checkpoints whose iteration MCell chooses are saved where the running call of
       # run_iterations ends, an exchange step
       model.config.checkpoint_at_run_iterations_end = True

       # volume molecules a and b react to c, at the rate that the partner sets
       a = m.Species(name='a', diffusion_constant_3d=1e-6)
       b = m.Species(name='b', diffusion_constant_3d=1e-6)
       c = m.Species(name='c', diffusion_constant_3d=1e-6)
       model.add_species(a)
       model.add_species(b)
       model.add_species(c)
       model.add_reaction_rule(m.ReactionRule(
           name='a_b_to_c', reactants=[a.inst(), b.inst()], products=[c.inst()], fwd_rate=1e8))

       box = m.geometry_utils.create_box('box', 1)
       model.add_geometry_object(box)

       model.add_release_site(m.ReleaseSite(
           name='rel_a', complex=a.inst(), region=box, number_to_release=5000))
       model.add_release_site(m.ReleaseSite(
           name='rel_b', complex=b.inst(), region=box, number_to_release=5000))

       for s in [a, b, c]:
           model.add_count(m.Count(
               name=s.name, expression=m.CountTerm(species_pattern=s.inst()),
               file_name='./react_data/seed_00001/' + s.name + '.dat'))

       model.add_viz_output(m.VizOutput(
           output_files_prefix='./viz_data/seed_00001/Scene', every_n_timesteps=10))

       # custom_save_checkpoint has the partner save its state into each checkpoint
       model.register_checkpoint_callback(
           lambda info, model: customization.custom_save_checkpoint(model, info), model)

       model.initialize()
       customization.run_coupled(model, None, T)

``customization.py``:

.. code-block:: python

   import json
   import multiprocessing
   import os

   # MCell and the partner exchange data after each call of run_iterations
   EXCHANGE_EVERY = 10

   # MCell's end of the pipe to the partner
   partner_conn = None


   def partner(mcell_conn, checkpoint_dir):
       # stands in for another simulator: its state x follows MCell's count of a,
       # and gives the rate of a_b_to_c
       x = 0.0
       if checkpoint_dir is not None:
           # a resumed partner starts from the state it saved into the checkpoint
           with open(os.path.join(checkpoint_dir, 'partner.json')) as f:
               x = json.load(f)['x']
       while True:
           message = mcell_conn.recv()
           if message[0] == 'count':
               x += 0.1 * (message[1] - x)
               mcell_conn.send(1e8 * (1 + x / 1000))
           elif message[0] == 'save':
               with open(os.path.join(message[1], 'partner.json'), 'w') as f:
                   json.dump({'x': x}, f)
               mcell_conn.send('saved')
           else:
               return


   def exchange(model, iteration):
       # MCell sends the count of a, the partner returns the rate of a_b_to_c
       count = model.find_count('a').get_current_value()
       partner_conn.send(('count', count))
       rate = partner_conn.recv()
       model.find_reaction_rule('a_b_to_c').fwd_rate = rate
       print(f'exchange at iteration {iteration}: count of a {count:g}, rate of a_b_to_c {rate:g}')


   def stop_at_time(info, context):
       # asks once for a checkpoint at an iteration that MCell chooses, and a stop there
       if context['T'] is not None and info.time >= context['T']:
           context['T'] = None
           context['model'].schedule_checkpoint(0, continue_simulation=False)


   def run_coupled(model, checkpoint_dir, T):
       global partner_conn
       # spawn starts the partner in a new Python process, on every platform; a daemon
       # process ends with this one, also after an error
       ctx = multiprocessing.get_context('spawn')
       partner_conn, mcell_conn = ctx.Pipe()
       partner_process = ctx.Process(
           target=partner, args=(mcell_conn, checkpoint_dir), daemon=True)
       partner_process.start()

       # registered in every run: a resumed run registers again the callbacks of the
       # run that saved its checkpoint
       model.register_reaction_callback(
           stop_at_time, {'model': model, 'T': T}, model.find_reaction_rule('a_b_to_c'))

       iteration = model.config.initial_iteration
       if checkpoint_dir is None:
           # a run from the start exchanges before its first call; a resumed run doesn't:
           # its checkpoint holds the result of the exchange at its iteration
           exchange(model, iteration)
       while iteration < model.config.total_iterations:
           done = model.run_iterations(EXCHANGE_EVERY)
           iteration += done
           if done < EXCHANGE_EVERY:
               break  # stopped at a checkpoint
           exchange(model, iteration)

       # end_simulation() may save a checkpoint, which needs the partner
       model.end_simulation()
       partner_conn.send(('stop',))
       partner_process.join()


   def custom_save_checkpoint(model, info):
       # MCell saves only its own state: the partner saves its state into the checkpoint
       partner_conn.send(('save', info.dir))
       partner_conn.recv()


   def custom_resume_and_run(model, checkpoint_dir):
       model.initialize()
       run_coupled(model, checkpoint_dir, None)

With MCELL_PATH set (:ref:`setting_system_variables`), these commands run the
model once without a stop, and once stopped at the checkpoint that the first
reaction from 13 µs on asks for and resumed, each in its own folder, and then
compare the results:

.. code-block:: text

   mkdir uninterrupted stopped
   cp model.py customization.py uninterrupted/
   cp model.py customization.py stopped/
   cd uninterrupted
   python3 model.py
   cd ../stopped
   python3 model.py 13
   python3 checkpoints/seed_00001/it_20/model.py
   cd ..
   diff -r uninterrupted/react_data stopped/react_data
   diff -r uninterrupted/viz_data stopped/viz_data

``python3 model.py 13`` prints, among other lines:

.. code-block:: text

   exchange at iteration 0: count of a 0, rate of a_b_to_c 1e+08
   exchange at iteration 10: count of a 4960, rate of a_b_to_c 1.496e+08
   exchange at iteration 20: count of a 4892, rate of a_b_to_c 1.9356e+08
   Saved checkpoint in iteration 20 into checkpoints/seed_00001/it_20/
   Iteration 20, simulation finished successfully, terminated with a checkpoint

That reaction asked for the checkpoint during the call from 10 to 20, so it was
saved at 20, after the exchange at 20. Without the switch, it would have been
saved at 14, inside the call, and the resumed loop would exchange at 24 and 34
instead of 20 and 30. Its next call would then end at 44, after
``config.total_iterations``, 40, and
:ref:`Model.run_iterations <Model__run_iterations>` would refuse it with
RuntimeError. The checkpoint's folder holds ``partner.json`` next to MCell's
files. The resume prints, among other lines:

.. code-block:: text

   Iterations: 20 of 40 (resuming a checkpoint)
   exchange at iteration 30: count of a 4828, rate of a_b_to_c 2.32484e+08
   exchange at iteration 40: count of a 4729, rate of a_b_to_c 2.66526e+08
   Iteration 40, simulation finished successfully

The resumed run doesn't exchange at 20 again: its first exchange follows its
first call. The run without a stop prints the same five exchanges, and both
``diff`` commands print nothing.
