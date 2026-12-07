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
#include "gen_checkpoint_info.h"
#include "api/checkpoint_info.h"

namespace MCell {
namespace API {

std::shared_ptr<CheckpointInfo> GenCheckpointInfo::copy_checkpoint_info() const {
  std::shared_ptr<CheckpointInfo> res = std::make_shared<CheckpointInfo>(DefaultCtorArgType());
  res->dir = dir;
  res->iteration = iteration;
  res->time = time;
  res->continue_simulation = continue_simulation;
  res->triggers = triggers;

  return res;
}

std::shared_ptr<CheckpointInfo> GenCheckpointInfo::deepcopy_checkpoint_info(py::dict) const {
  std::shared_ptr<CheckpointInfo> res = std::make_shared<CheckpointInfo>(DefaultCtorArgType());
  res->dir = dir;
  res->iteration = iteration;
  res->time = time;
  res->continue_simulation = continue_simulation;
  res->triggers = triggers;

  return res;
}

bool GenCheckpointInfo::__eq__(const CheckpointInfo& other) const {
  return
    dir == other.dir &&
    iteration == other.iteration &&
    time == other.time &&
    continue_simulation == other.continue_simulation &&
    triggers == other.triggers;
}

bool GenCheckpointInfo::eq_nonarray_attributes(const CheckpointInfo& other, const bool ignore_name) const {
  return
    dir == other.dir &&
    iteration == other.iteration &&
    time == other.time &&
    continue_simulation == other.continue_simulation &&
    true /*triggers*/;
}

std::string GenCheckpointInfo::to_str(const bool all_details, const std::string ind) const {
  std::stringstream ss;
  ss << "CheckpointInfo" << ": " <<
      "dir=" << dir << ", " <<
      "iteration=" << iteration << ", " <<
      "time=" << time << ", " <<
      "continue_simulation=" << continue_simulation << ", " <<
      "triggers=" << vec_nonptr_to_str(triggers, all_details, ind + "  ");
  return ss.str();
}

void define_pybinding_CheckpointInfo(py::module_& m) {
  py::class_<CheckpointInfo>(m, "CheckpointInfo", "Data passed to a function registered with\nModel.register_checkpoint_callback, about the checkpoint being saved.\n")
      .def(
          py::init<
          >()
      )
      .def("__copy__", &CheckpointInfo::copy_checkpoint_info)
      .def("__deepcopy__", &CheckpointInfo::deepcopy_checkpoint_info, py::arg("memo"))
      .def("__str__", &CheckpointInfo::to_str, py::arg("all_details") = false, py::arg("ind") = std::string(""))
      .def("__eq__", &CheckpointInfo::__eq__, py::arg("other"))
      .def("dump", &CheckpointInfo::dump)
      .def_prop_rw("dir", &CheckpointInfo::get_dir, &CheckpointInfo::set_dir, "The folder being saved: the temporary folder .tmp_<name> next\nto the checkpoint's folder, for example checkpoints/seed_00001/.tmp_it_20\nfor checkpoints/seed_00001/it_20. It gets the checkpoint's name after all\nfunctions have returned, so the path is valid only while the function runs.\n")
      .def_prop_rw("iteration", &CheckpointInfo::get_iteration, &CheckpointInfo::set_iteration, "The checkpoint's iteration N: the state after iterations\n0 to N - 1. A simulation resumed from the checkpoint starts with iteration N.\n")
      .def_prop_rw("time", &CheckpointInfo::get_time, &CheckpointInfo::set_time, "The checkpoint's simulated time in seconds,\niteration * config.time_step. A simulation resumed from the checkpoint\nstarts at this time.\n")
      .def_prop_rw("continue_simulation", &CheckpointInfo::get_continue_simulation, &CheckpointInfo::set_continue_simulation, "False when a request for this checkpoint asked\nthe simulation to stop; the simulation then stops after the checkpoints\nof this iteration are saved. When it is True, another checkpoint of the\nsame iteration can still stop it.\n")
      .def_prop_rw("triggers", &CheckpointInfo::get_triggers, &CheckpointInfo::set_triggers, py::rv_policy::reference_internal, "What asked for this checkpoint, one\nentry for each request, in the order the simulation took them up.\nRequests for the same folder and iteration are saved together, so there\ncan be several.\n")
    ;
}

} // namespace API
} // namespace MCell

