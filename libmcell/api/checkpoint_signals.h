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

#ifndef LIBMCELL_API_CHECKPOINT_SIGNALS_H_
#define LIBMCELL_API_CHECKPOINT_SIGNALS_H_

#include "defines.h"
#include <string>
#include <vector>

namespace MCell {
namespace API {

class Model;

// libmcell/generated/gen_constants.h; this declaration keeps the header light
// (src4/world.h includes it), its underlying type is int as there
enum class CheckpointTrigger;

const int SIGNO_NOT_SIGNALED = -1;

// used as a template argument for CustomFunctionCallEvent
struct CheckpointSaveEventContext {
  Model* model;
  std::string dir_prefix;
  bool append_it_to_dir;
  /// the iteration that Model.schedule_checkpoint was called for, 0 when the request
  /// didn't name one (iteration 0, signals, Model.save_checkpoint during an iteration);
  /// the save warns when the scheduler moved the request to a later iteration
  uint64_t requested_iteration = 0;
  /// the Model method that made the request, NAME_SAVE_CHECKPOINT or
  /// NAME_SCHEDULE_CHECKPOINT, named when the save refuses its custom_dir; null
  /// for a signal
  const char* method_name = nullptr;
  /// what made the request, see CheckpointInfo.triggers; each creator of a context
  /// sets it (create_checkpoint_save_event_context, World::check_checkpointing_signal)
  CheckpointTrigger trigger{};
};

// refuses a custom_dir that a save must not replace: a folder that exists and is
// neither empty nor an MCell checkpoint, or that is the current working directory
// or contains it; method_name is the Model method that was called with it
void check_checkpoint_custom_dir(const std::string& custom_dir, const char* method_name);

// saves a checkpoint of the current iteration into dir, whose count files were
// written and synced by World::flush_and_sync_buffers: checks a custom_dir again
// (custom_dir_method_name is the method that asked for it, null for the default
// folder), writes the files under a temporary name (save_checkpoint_folder), calls
// the functions registered with Model.register_checkpoint_callback with triggers
// and continue_simulation for their CheckpointInfo, and prints the line
// "Saved checkpoint ..." when the folder has its name
void save_checkpoint_into(
    Model* model, const std::string& dir, const char* custom_dir_method_name,
    const std::vector<CheckpointTrigger>& triggers, const bool continue_simulation);

// may be called only once
void set_checkpoint_signals(Model* model);

// may be safely called multiple times
void unset_checkpoint_signals(Model* model);

// called from CustomFunctionCallEvent
void save_checkpoint_func(const double time, CheckpointSaveEventContext ctx);

} // namespace API
} // namespace MCell

#endif // LIBMCELL_API_CHECKPOINT_SIGNALS_H_
