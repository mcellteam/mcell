/******************************************************************************
 *
 * Copyright (C) 2026 by
 * The Salk Institute for Biological Studies
 *
 * Use of this source code is governed by an MIT-style
 * license that can be found in the LICENSE file or at
 * https://opensource.org/licenses/MIT.
 *
******************************************************************************/

#ifndef API_CHECKPOINT_INFO_H
#define API_CHECKPOINT_INFO_H

#include "generated/gen_checkpoint_info.h"
#include "api/api_common.h"

namespace MCell {
namespace API {

/// passed to the functions registered with Model.register_checkpoint_callback,
/// see Callbacks::do_checkpoint_callbacks
class CheckpointInfo: public GenCheckpointInfo {
public:
  CheckpointInfo() {
    set_all_attributes_to_default();
  }

  /// for the generated copy_checkpoint_info and deepcopy_checkpoint_info; sets the
  /// defaults, as the constructor without arguments does
  CheckpointInfo(DefaultCtorArgType) {
    set_all_attributes_to_default();
  }

  /// writes to_str() to the standard output
  void dump() {
    std::cout << to_str();
  }

private:
  // MCell sets every attribute before it calls the functions; these values are
  // for an object created in Python
  void set_all_attributes_to_default() {
    dir = STR_UNSET;
    iteration = 0;
    time = FLT_UNSET;
    continue_simulation = true;
    triggers.clear();
  }
};

} // namespace API
} // namespace MCell

#endif // API_CHECKPOINT_INFO_H
