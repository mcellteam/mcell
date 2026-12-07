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

#ifndef API_GEN_CHECKPOINT_INFO_H
#define API_GEN_CHECKPOINT_INFO_H

#include "api/api_common.h"

namespace MCell {
namespace API {

class CheckpointInfo;
class PythonExportContext;

class GenCheckpointInfo {
public:
  GenCheckpointInfo() {
  }
  GenCheckpointInfo(DefaultCtorArgType) {
  }
  virtual ~GenCheckpointInfo() {}
  std::shared_ptr<CheckpointInfo> copy_checkpoint_info() const;
  std::shared_ptr<CheckpointInfo> deepcopy_checkpoint_info(py::dict = py::dict()) const;
  virtual bool __eq__(const CheckpointInfo& other) const;
  virtual bool eq_nonarray_attributes(const CheckpointInfo& other, const bool ignore_name = false) const;
  bool operator == (const CheckpointInfo& other) const { return __eq__(other);}
  bool operator != (const CheckpointInfo& other) const { return !__eq__(other);}
  std::string to_str(const bool all_details=false, const std::string ind="") const ;

  // --- attributes ---
  std::string dir;
  virtual void set_dir(const std::string& new_dir_) {
    dir = new_dir_;
  }
  virtual const std::string& get_dir() const {
    return dir;
  }

  uint64_t iteration;
  virtual void set_iteration(const uint64_t new_iteration_) {
    iteration = new_iteration_;
  }
  virtual uint64_t get_iteration() const {
    return iteration;
  }

  double time;
  virtual void set_time(const double new_time_) {
    time = new_time_;
  }
  virtual double get_time() const {
    return time;
  }

  bool continue_simulation;
  virtual void set_continue_simulation(const bool new_continue_simulation_) {
    continue_simulation = new_continue_simulation_;
  }
  virtual bool get_continue_simulation() const {
    return continue_simulation;
  }

  std::vector<CheckpointTrigger> triggers;
  virtual void set_triggers(const std::vector<CheckpointTrigger> new_triggers_) {
    triggers = new_triggers_;
  }
  virtual std::vector<CheckpointTrigger>& get_triggers() {
    return triggers;
  }

  // --- methods ---
}; // GenCheckpointInfo

class CheckpointInfo;
void define_pybinding_CheckpointInfo(py::module_& m);
} // namespace API
} // namespace MCell

#endif // API_GEN_CHECKPOINT_INFO_H
