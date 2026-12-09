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

#include "api/python_export_constants.h"
#include "generated/gen_names.h"

namespace MCell {
namespace API {

std::string get_customization_import(const std::string& customization_module) {
  return
      std::string("if os.path.exists(os.path.join(") + MODEL_PATH + ", '" + customization_module + ".py')):\n"
      "    import " + customization_module + "\n"
      "else:\n"
      "    " + customization_module + " = None\n"
  ;
}

std::string get_argparse_w_customization_begin(const std::string& customization_module) {

  return
      "if " + customization_module + " and '" + CUSTOM_ARGPARSE_AND_PARAMETERS + "' in dir(" + customization_module + "):\n"
      "    # custom argument processing and parameter setup\n"
      "    " + customization_module + "." + CUSTOM_ARGPARSE_AND_PARAMETERS + "()\n"
      "else:\n"
      "    if len(sys.argv) == 1:\n"
      "        # no arguments\n"
      "        pass\n"
      "    elif len(sys.argv) == 3 and sys.argv[1] == '-seed':\n"
      "        # overwrite value of seed defined in module parameters\n"
      "        " + SHARED + "." + PARAMETER_OVERRIDES + "['" + PARAM_SEED + "'] = int(sys.argv[2])\n"
  ;
}

std::string get_argparse_checkpoint_iteration() {

  return
      std::string("    elif len(sys.argv) == 3 and sys.argv[1] == '-chkpt':\n") +
      "        " + CHECKPOINT_ITERATION + " = int(sys.argv[2])\n" +
      "    elif len(sys.argv) == 5 and sys.argv[1] == '-seed' and sys.argv[3] == '-chkpt':\n" +
      "        " + SHARED + "." + PARAMETER_OVERRIDES + "['" + PARAM_SEED + "'] = int(sys.argv[2])\n" +
      "        " + CHECKPOINT_ITERATION + " = int(sys.argv[4])\n"
  ;
}

std::string get_resume_from_checkpoint_code() {

  // Guarded like the "initialization and execution" block of the generated
  // model.py: a multiprocessing 'spawn' child re-imports model.py under
  // __name__ == '__mp_main__' and must not resume the simulation from a
  // checkpoint written by the parent.
  // sys.path must stay a list: remove_cwd returns an mcell.VectorStr, and
  // code running after the resume may need list methods, e.g. a
  // multiprocessing 'spawn' start calls sys.path.copy().
  return
      "# resume simulation if a checkpoint was created\n"
      "# (not when re-imported by a multiprocessing 'spawn' child)\n"
      "if __name__ != '__mp_main__':\n"
      "    checkpoint_dir = m.run_utils.get_last_checkpoint_dir(" PARAM_SEED ")\n"
      "    if checkpoint_dir:\n"
      "        # change sys.path so that the only the checkpointed files are loaded,\n"
      "        # sys.path must stay a list (remove_cwd returns an mcell.VectorStr)\n"
      "        sys.path = list(m.run_utils.remove_cwd(sys.path))\n"
      "        sys.path.append(checkpoint_dir)\n"
      "        \n"
      "        # prepare import of the 'model' module from the checkpoint\n"
      "        model_spec = importlib.util.spec_from_file_location(\n"
      "            'model', os.path.join(checkpoint_dir, 'model.py'))\n"
      "        model_module = importlib.util.module_from_spec(model_spec)\n"
      "        \n"
      "        # run import, this also resumes simulation from the checkpoint\n"
      "        model_spec.loader.exec_module(model_module)\n"
      "\n"
      "        # exit after simulation has finished successfully\n"
      "        sys.exit(0)\n\n"
 ;
}

std::string get_register_custom_save_checkpoint(const std::string& indent) {
  return
      indent + "# called at each checkpoint save, saves what MCell does not save\n" +
      indent + MODEL + "." + NAME_REGISTER_CHECKPOINT_CALLBACK + "(\n" +
      indent + IND4 + "lambda info, " + MODEL + ": " + CUSTOMIZATION + "." + CUSTOM_SAVE_CHECKPOINT +
          "(" + MODEL + ", info), " + MODEL + ")\n";
}


std::string get_checkpoint_resume_code() {
  const std::string module = CUSTOMIZATION;
  const std::string file = module + PY_EXT;
  const std::string defines = module + "_defines";
  const std::string config = CUSTOM_CONFIG;
  const std::string init_and_run = CUSTOM_INIT_AND_RUN;
  const std::string resume_and_run = CUSTOM_RESUME_AND_RUN;
  const std::string m = MODEL;

  return
      std::string(
          "# the checkpoint is loaded and the simulation resumed when this file is run, or\n"
          "# imported by the model's model.py, but not when a multiprocessing 'spawn' child\n"
          "# imports it\n"
          "if __name__ != '__mp_main__':\n"
          "    checkpoint_dir = os.path.dirname(os.path.abspath(__file__))\n") +
      IND4 + m + "." + NAME_LOAD_CHECKPOINT + "(checkpoint_dir)\n"
      "\n"
      "    # the model's " + file + ": when this file is run, the one in the folder it is\n"
      "    # run from, imported after this checkpoint's own modules; when the model's model.py\n"
      "    # imports this file, the one that it imported; the folder goes back into sys.path,\n"
      "    # so that the hooks can import the model's other modules\n"
      "    " + module + " = None\n"
      "    if __name__ == '__main__':\n"
      "        if os.path.isfile('" + file + "'):\n"
      "            sys.path.append(os.getcwd())\n"
      "            import " + module + "\n"
      "    else:\n"
      "        " + module + " = sys.modules.get('" + module + "')\n"
      "        sys.path.append(os.getcwd())\n"
      "\n"
      "    def " + defines + "(name):\n"
      "        return " + module + " is not None and name in dir(" + module + ")\n"
      "\n"
      "    if " + defines + "('" + config + "'):\n"
      "        print('warning: " + config + " of " + file + " is not run when the simulation '\n"
      "              'resumes from checkpoint ' + checkpoint_dir + ': the model is built from the '\n"
      "              'checkpoint\\'s files, which hold the changes that " + config + " made. Make '\n"
      "              'changes for the resumed run in " + resume_and_run + ".', file=sys.stderr)\n"
      "\n"
      "    if " + defines + "('" + resume_and_run + "'):\n"
      "        if " + defines + "('" + CUSTOM_SAVE_CHECKPOINT + "'):\n" +
      get_register_custom_save_checkpoint(std::string(IND8) + IND4) +
      "        # makes the changes for the resumed run, calls model.initialize() and runs\n"
      "        " + module + "." + resume_and_run + "(" + m + ", checkpoint_dir)\n"
      "    else:\n"
      "        if " + defines + "('" + init_and_run + "'):\n"
      "            print('warning: " + file + " defines " + init_and_run + " but not '\n"
      "                  '" + resume_and_run + ", so the simulation resumes from checkpoint ' +\n"
      "                  checkpoint_dir + ' without it: its run loop, the callbacks it registers and '\n"
      "                  'any simulator it couples to MCell are not resumed. To resume them, define '\n"
      "                  '" + resume_and_run + " in " + file + ".', file=sys.stderr)\n" +
      IND8 + m + "." + NAME_INITIALIZE + "()\n" +
      IND8 + m + "." + NAME_RUN_ITERATIONS + "(" +
          m + "." + NAME_CONFIG + "." + NAME_TOTAL_ITERATIONS + " - " +
          m + "." + NAME_CONFIG + "." + NAME_INITIAL_ITERATION + ")\n" +
      IND8 + m + "." + NAME_END_SIMULATION + "()\n"
  ;
}


std::string get_argparse_w_customization_end() {
  return
      "    else:\n"
      "        print(\"Error: invalid command line arguments\")\n"
      "        print(\"  usage: \" + sys.argv[0] + \"[-seed N]\")\n"
      "        sys.exit(1)\n";
}


std::string get_user_defined_configuration(const std::string& customization_module) {
  return
      "if " + customization_module + " and '" + CUSTOM_CONFIG + "' in dir(" + customization_module + "):\n"
      "    # user-defined model configuration\n"
      "    " + customization_module + "." + CUSTOM_CONFIG + "(" + MODEL + ")\n"
  ;
}

std::string get_abs_path(const std::string file) {
  return std::string("os.path.join(") + MODEL_PATH + ", '" + file + "')";
}

std::string get_import(const std::string module) {
  return "import " + module + "\n";
}

std::string get_import_star(const std::string module) {
  return "from " + module + " import *\n";
}


std::string get_template_custom_init_and_run(const std::string& parameters_module) {
  return
      "\"\"\"\n"
      "def custom_init_and_run(model):\n"
      "    # When uncommented, this function is called after all the model\n"
      "    # components defined in CellBlender were added to the model.\n"
      "    # It allows to add additional model components before initialization \n"
      "    # is done and then to customize how simulation is ran.\n"
      "    # The module parameters must be imported locally otherwise\n"
      "    # changes to shared.parameter_overrides done elsewhere won't be applied.\n"
      "    #\n"
      "    # Before model.initialize(), anything in the model can be added or changed:\n"
      "    #   - species, molecule types, reaction rules, surface classes, geometry\n"
      "    #     objects with their regions, release sites, counts and viz outputs,\n"
      "    #     with all their values, e.g. names, reaction rates and variable_rate,\n"
      "    #     release times and vertex positions\n"
      "    #   - diffusion, on the molecule type of a species, e.g.\n"
      "    #     model.find_elementary_molecule_type('a').diffusion_constant_3d:\n"
      "    #     diffusion_constant_3d, diffusion_constant_2d, custom_time_step and\n"
      "    #     custom_space_step\n"
      "    #   - model.config, e.g. config.time_step, config.seed and\n"
      "    #     config.surface_grid_density\n"
      "    #   - model.notifications and model.warnings\n"
      "    import " + parameters_module + " as " + PARAMETERS + "\n" +
      "    model.initialize()\n"
      "    # After model.initialize(), as during a run:\n"
      "    #   - reaction rates: fwd_rate and rev_rate of a ReactionRule\n"
      "    #   - molecules: model.release_molecules(), Molecule.remove()\n"
      "    #   - geometry: model.add_vertex_move(), model.apply_vertex_moves()\n"
      "    #   - callbacks: model.register_reaction_callback(),\n"
      "    #     model.register_mol_wall_hit_callback()\n"
      "    #   - checkpoints: model.save_checkpoint(), model.schedule_checkpoint()\n"
      "    #   - queries and exports, e.g. model.get_molecule_ids(),\n"
      "    #     Count.get_current_value(), model.export_data_model()\n"
      "    # Everything else is read by model.initialize(), so set it before.\n"
      "    model.run_iterations(parameters.ITERATIONS)\n"
      "    model.end_simulation()\n"
      "\"\"\"\n";
}


std::string get_template_custom_resume_and_run(const std::string& parameters_module) {
  return
      "\"\"\"\n"
      "def custom_resume_and_run(model, checkpoint_dir):\n"
      "    # When uncommented, this function is called instead of custom_init_and_run\n"
      "    # when the model resumes from the checkpoint in checkpoint_dir.\n"
      "    # The model was built from the files saved in the checkpoint, so it is the\n"
      "    # model as it was at the save, and the checkpoint is loaded.\n"
      "    # model.initialize() then restores the saved state.\n"
      "    # custom_config is not called on a resume.\n"
      "    #\n"
      "    # Before model.initialize(), these can be changed; a change applies from\n"
      "    # the checkpoint's iteration on, also to the molecules restored from it:\n"
      "    #   - reaction rates of a ReactionRule: fwd_rate, rev_rate and variable_rate\n"
      "    #   - diffusion, on the ElementaryMoleculeType of a species, e.g.\n"
      "    #     model.find_elementary_molecule_type('a').diffusion_constant_3d:\n"
      "    #     diffusion_constant_3d, diffusion_constant_2d, custom_time_step and\n"
      "    #     custom_space_step\n"
      "    #   - new species, molecule types, reaction rules, counts, viz outputs and\n"
      "    #     release sites; only releases timed at or after the resume time release\n"
      "    #   - config: seed (a new seed), total_iterations, partition sizes and the\n"
      "    #     other physics values except those below; notifications and warnings\n"
      "    # These cannot be changed on a resume: config.time_step,\n"
      "    # config.surface_grid_density, the geometry, the surface classes, the names\n"
      "    # of species and molecule types, and the reactants of the checkpoint's\n"
      "    # reaction rules and whether they are reversible. A reaction rule of the\n"
      "    # checkpoint cannot be removed: to switch it off, set its rate to 0.\n"
      "    import " + parameters_module + " as " + PARAMETERS + "\n" +
      "    model.initialize()\n"
      "    # model.initialize() asks again for the checkpoints that the original run\n"
      "    # had asked for and not saved yet.\n"
      "    # After model.initialize(), as during a run:\n"
      "    #   - restore what custom_save_checkpoint saved, e.g. the state of a coupled\n"
      "    #     simulator, then register again the functions registered with\n"
      "    #     register_reaction_callback, register_mol_wall_hit_callback and\n"
      "    #     register_checkpoint_callback; custom_save_checkpoint is registered\n"
      "    #     already\n"
      "    #   - reaction rates: fwd_rate and rev_rate of a ReactionRule\n"
      "    #   - molecules: model.release_molecules(), Molecule.remove()\n"
      "    # End the run_iterations() calls at the same iterations as the original\n"
      "    # run did, so that the results stay identical.\n"
      "    model.run_iterations(parameters.ITERATIONS - model.config.initial_iteration)\n"
      "    model.end_simulation()\n"
      "\"\"\"\n";
}

} // namespace API
} // namespace MCell

