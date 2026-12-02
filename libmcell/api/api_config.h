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

// NOTE: this file should be called config.h, however with MSVC, there is
// an include collision and the Python binding library (historically pybind11)
// includes it instead of some other file


#ifndef LIBMCELL_API_CONFIG_H
#define LIBMCELL_API_CONFIG_H

#include "generated/gen_config.h"
#include "api/api_common.h"

namespace MCell {
namespace API {

class Config: public GenConfig {
public:
  CONFIG_CTOR()

  void check_semantics() const override {
    GenConfig::check_semantics();
    if (cmp_gt(subpartition_dimension, partition_dimension, EPS)) {
      throw ValueError(S("Value ") + NAME_SUBPARTITION_DIMENSION + " must be smaller or equal than " + NAME_PARTITION_DIMENSION + ".");
    }

    if (is_set(initial_partition_origin)) {
      if (initial_partition_origin.size() != 3) {
        throw ValueError(S("Value ") + NAME_INITIAL_PARTITION_ORIGIN + " must be a vector of three floating point values.");
      }
    }
  }

  // Model.initialize() marks Config as initialized, so the generated setters of
  // the other values refuse changes after it: initialize() copies them into the
  // simulation, so a later change would be ignored by the run but written into
  // the next checkpoint. These run-control values stay settable.
  // total_iterations is also read during the run, e.g. for checkpoint
  // directory names; memory_limit_gb and continue_after_sigalrm, like
  // notifications and warnings, apply from the next resume.
  void set_total_iterations(const double new_total_iterations_) override {
    cached_data_are_uptodate = false;
    total_iterations = new_total_iterations_;
  }

  void set_memory_limit_gb(const int new_memory_limit_gb_) override {
    cached_data_are_uptodate = false;
    memory_limit_gb = new_memory_limit_gb_;
  }

  void set_continue_after_sigalrm(const bool new_continue_after_sigalrm_) override {
    cached_data_are_uptodate = false;
    continue_after_sigalrm = new_continue_after_sigalrm_;
  }
};

} // namespace API
} // namespace MCell

#endif // LIBMCELL_API_CONFIG_H
