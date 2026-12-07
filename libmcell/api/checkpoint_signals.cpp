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

#include "checkpoint_signals.h"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <memory>
#include <set>
#include <string>
#include <system_error>
#include <vector>
#include <signal.h>

#ifndef _MSC_VER
#include <unistd.h>
#endif

#include "api/api_common.h"
#include "api/model.h"
#include "api/checkpoint_info.h"
#include "api/python_exporter.h"
#include "api/python_export_constants.h"
#include "src4/world.h"
#include "src4/custom_function_call_event.h"
#include "src4/viz_output_event.h"
#include "src4/checkpoint_files.hpp"

using namespace std;

#ifndef _WIN64
struct sigaction g_previous_sigaction_sigusr1;
struct sigaction g_previous_sigaction_sigusr2;
struct sigaction g_previous_sigaction_sigalrm;
#endif

namespace MCell {
namespace API {

// WARNING: not multithread-safe
std::set<Model*> g_models;

// WARNING: only limited set of calls is allowed in signal handlers,
// e.g. no malloc
void checkpoint_signal_handler(int signo) {
  // checkpoint can be requested multiple times even when the
  // scheduling of a checkpoint is running

  for (Model* m: g_models) {
    if (m->get_world() != nullptr) {
      m->get_world()->set_to_create_checkpoint_event_from_signal_hadler(signo, m);
    }
  }
}


// Set signal handlers for checkpointing on SIGUSR signals.
void set_checkpoint_signals(Model* model) {

  bool already_set = !g_models.empty();

  g_models.insert(model);

  // Windows does not support USR signals
  if (!already_set) {
#ifndef _WIN64
    struct sigaction sa;
    sa.sa_sigaction = NULL;
    sa.sa_handler = &checkpoint_signal_handler;
    sa.sa_flags = SA_RESTART;
    sigfillset(&sa.sa_mask);

    if (::sigaction(SIGUSR1, &sa, &g_previous_sigaction_sigusr1) != 0) {
      throw RuntimeError("Failed to install SIGUSR1 signal handler.");
    }
    if (::sigaction(SIGUSR2, &sa, &g_previous_sigaction_sigusr2) != 0) {
      throw RuntimeError("Failed to install SIGUSR2 signal handler.");
    }
    if (::sigaction(SIGALRM, &sa, &g_previous_sigaction_sigalrm) != 0) {
      throw RuntimeError("Failed to install SIGUSR2 signal handler.");
    }
#endif
  }
}


void unset_checkpoint_signals(Model* model) {
  if (g_models.count(model) == 0) {
    // either not set or unset twice, ignore
    return;
  }

  g_models.erase(model);

  // Windows does not support USR signals
  // SIGALRM should be supported somehow but it does not work yet
  if (g_models.empty()) {
#ifndef _WIN32
    if (sigaction(SIGUSR1, &g_previous_sigaction_sigusr1, nullptr) != 0) {
      cout << "Warning: failed to uninstall SIGUSR1 signal handler.\n";
    }
    if (sigaction(SIGUSR2, &g_previous_sigaction_sigusr2, nullptr) != 0) {
      cout << "Warning: failed to uninstall SIGUSR2 signal handler.\n";
    }
    if (sigaction(SIGALRM, &g_previous_sigaction_sigalrm, nullptr) != 0) {
      cout << "Warning: failed to uninstall SIGALRM signal handler.\n";
    }
#endif
  }
}


namespace {

// one request for a checkpoint of the iteration that is being saved
struct CheckpointRequest {
  CheckpointSaveEventContext ctx;
  bool stops; // continue_simulation is false
};


// a folder that requests for the iteration that is being saved ask for
struct CheckpointFolder {
  std::string dir; // as the first request for it gives it
  std::string key; // the same for every spelling of the folder
  // for a custom_dir, the method that the first request for it came from
  const char* custom_dir_method_name = nullptr;
  // of the requests for it, in the order they were taken up
  std::vector<CheckpointTrigger> triggers;
  bool continues = false;
  bool stops = false;
  bool warned = false;
  bool saved = false;
};

} // namespace


// the folder that a request saves into, in the iteration that is being saved
static std::string get_checkpoint_dir(const World* world, const CheckpointSaveEventContext& ctx) {
  if (ctx.append_it_to_dir) {
    return
        ctx.dir_prefix +
        VizOutputEvent::iterations_to_string(world->stats.get_current_iteration(), ctx.model->config.total_iterations) +
        BNG::PATH_SEPARATOR;
  }
  else {
    return ctx.dir_prefix;
  }
}


// the same folder written in different ways (relative or absolute, with or without
// "./" or a trailing separator) gives the same key
static std::string get_checkpoint_folder_key(const std::string& dir) {
  std::error_code ec;
  std::filesystem::path path = std::filesystem::absolute(std::filesystem::path(dir), ec);
  if (ec) {
    path = std::filesystem::path(dir);
  }
  path = path.lexically_normal();
  if (!path.has_filename()) {
    path = path.parent_path();
  }
  return path.string();
}


void check_checkpoint_custom_dir(const std::string& custom_dir, const char* method_name) {
  const CheckpointFolderState state = get_checkpoint_folder_state(
      custom_dir, {S(SIMULATION_STATE) + BIN_EXT, S(SIMULATION_STATE) + PY_EXT});

  if (state == CheckpointFolderState::OTHER) {
    throw RuntimeError(S(NAME_CLASS_MODEL) + "." + method_name + " cannot save into " + custom_dir +
        ": the folder exists and is not an MCell checkpoint, and saving would replace it. " +
        "Choose a " + NAME_CUSTOM_DIR + " that does not exist yet or that holds a checkpoint.");
  }
  if (state == CheckpointFolderState::CURRENT_FOLDER) {
    throw RuntimeError(S(NAME_CLASS_MODEL) + "." + method_name + " cannot save into " + custom_dir +
        ": the folder is the current working directory or contains it, and saving would replace it. " +
        "Choose another " + NAME_CUSTOM_DIR + ".");
  }
}


// calls the functions registered with Model.register_checkpoint_callback for the
// checkpoint that MCell has written into tmp_dir, the temporary folder of dir
static void do_checkpoint_callbacks(
    Model* model, const std::string& dir, const std::string& tmp_dir,
    const std::vector<CheckpointTrigger>& triggers, const bool continue_simulation) {

  World* world = model->get_world();
  auto info = std::make_shared<CheckpointInfo>();
  info->dir = tmp_dir;
  info->iteration = world->stats.get_current_iteration();
  // as the checkpoint's state file computes it (PythonExporter::write_simulation_state)
  info->time = static_cast<double>(info->iteration) * world->config.time_unit;
  info->continue_simulation = continue_simulation;
  info->triggers = triggers;

  try {
    world->get_callbacks().do_checkpoint_callbacks(info);
  }
  catch (...) {
    // the error leaves the folder under its temporary name (save_checkpoint_folder)
    warns() <<
        "Checkpoint in iteration " << info->iteration << " into " << dir << " was not saved, because " <<
        "a function registered with " << NAME_CLASS_MODEL << "." << NAME_REGISTER_CHECKPOINT_CALLBACK <<
        " raised an error. The files written so far stay in " << tmp_dir << ", which a resume " <<
        "ignores and the next save into " << dir << " deletes.\n";
    throw;
  }
}


void save_checkpoint_into(
    Model* model, const std::string& dir, const char* custom_dir_method_name,
    const std::vector<CheckpointTrigger>& triggers, const bool continue_simulation) {
  if (custom_dir_method_name != nullptr) {
    // the folder may have changed since the call
    check_checkpoint_custom_dir(dir, custom_dir_method_name);
  }

  save_checkpoint_folder(dir, [&](const std::string& tmp_dir) {
    PythonExporter exporter(model);
    exporter.save_checkpoint(tmp_dir);
    // their files join MCell's before the folder is synced and gets its name
    do_checkpoint_callbacks(model, dir, tmp_dir, triggers, continue_simulation);
  });

  cout << "Saved checkpoint in iteration " << model->get_world()->stats.get_current_iteration() <<
      " into " << dir << "\n";
}


// runs as the first checkpoint save of an iteration and serves every request for this
// iteration that the simulation has taken up, also those taken up while it saves: each
// folder is saved once, in the order of the requests, and the simulation stops after all
// of them when any request asked it to stop; so none of them is left to be written into
// these checkpoints as a request not saved yet
void save_checkpoint_func(const double time, CheckpointSaveEventContext ctx) {

  World* world = ctx.model->get_world();
  Scheduler& scheduler = world->scheduler;

  BaseEvent* running_event = scheduler.get_event_being_executed();
  release_assert(
      running_event->type_index == EVENT_TYPE_INDEX_CALL_START_ITERATION_CHECKPOINT &&
      "May be called only from event with index EVENT_TYPE_INDEX_CALL_START_ITERATION_CHECKPOINT, "
      " world/model data may be inconsistent otherwise"
  );
  auto* running_checkpoint_event =
      dynamic_cast<CustomFunctionCallEvent<CheckpointSaveEventContext>*>(running_event);
  release_assert(running_checkpoint_event != nullptr);

  const uint64_t current_it = world->stats.get_current_iteration();

  scheduler.begin_event_group(EVENT_TYPE_INDEX_CALL_START_ITERATION_CHECKPOINT, time);

  // when an error leaves this function, it ends the requests of this iteration that
  // are not saved yet, and the group; the iteration hasn't started, so its other
  // events run when Model.run_iterations is called again (Scheduler::handle_next_event
  // drops this event)
  struct EndGroupOnError {
    explicit EndGroupOnError(Scheduler& scheduler_) : scheduler(scheduler_), done(false) { }
    ~EndGroupOnError() {
      if (!done) {
        std::vector<BaseEvent*> members;
        scheduler.take_event_group_members(members);
        for (BaseEvent* member: members) {
          delete member;
        }
        scheduler.end_event_group(false);
      }
    }
    Scheduler& scheduler;
    bool done;
  } end_group_on_error(scheduler);

  // every checkpoint of this iteration records the sizes of the count files
  // with all rows before it
  world->flush_and_sync_buffers();

  std::vector<CheckpointRequest> requests;
  requests.push_back(CheckpointRequest{ctx, running_checkpoint_event->return_from_run_n_iterations});
  std::vector<CheckpointFolder> folders;
  bool stop = false;
  size_t first_new_request = 0;

  while (true) {
    // the requests that wait in the calendar, and those that joined since
    std::vector<BaseEvent*> members;
    scheduler.take_event_group_members(members);
    for (BaseEvent* member: members) {
      auto* member_checkpoint_event =
          dynamic_cast<CustomFunctionCallEvent<CheckpointSaveEventContext>*>(member);
      release_assert(member_checkpoint_event != nullptr);
      requests.push_back(CheckpointRequest{
          member_checkpoint_event->function_arg, member_checkpoint_event->return_from_run_n_iterations});
      delete member;
    }
    if (first_new_request == requests.size()) {
      break;
    }

    for (size_t i = first_new_request; i < requests.size(); i++) {
      const CheckpointRequest& request = requests[i];

      if (request.ctx.requested_iteration != 0 && request.ctx.requested_iteration != current_it) {
        // the scheduler moved the request, the start of the iteration asked for was past
        warns() <<
            NAME_CLASS_MODEL << "." << NAME_SCHEDULE_CHECKPOINT << " was called for iteration " <<
            request.ctx.requested_iteration << ", but iteration " << request.ctx.requested_iteration <<
            " had already started when the simulation took up the request. " <<
            "The checkpoint is saved at the start of iteration " << current_it << " instead.\n";
      }

      const std::string dir = get_checkpoint_dir(world, request.ctx);
      const std::string key = get_checkpoint_folder_key(dir);
      auto folder = std::find_if(folders.begin(), folders.end(),
          [&key](const CheckpointFolder& f) { return f.key == key; });
      if (folder == folders.end()) {
        CheckpointFolder new_folder;
        new_folder.dir = dir;
        new_folder.key = key;
        if (!request.ctx.append_it_to_dir) {
          new_folder.custom_dir_method_name = request.ctx.method_name;
        }
        folders.push_back(new_folder);
        folder = folders.end() - 1;
      }
      folder->triggers.push_back(request.ctx.trigger);
      if (request.stops) {
        folder->stops = true;
        stop = true;
      }
      else {
        folder->continues = true;
      }
    }
    first_new_request = requests.size();

    for (CheckpointFolder& folder: folders) {
      if (folder.continues && folder.stops && !folder.warned) {
        warns() <<
            "Checkpoints into " << folder.dir << " were requested more than once for iteration " <<
            current_it << ", some to continue the simulation and some to stop it. " <<
            "The checkpoint is saved once, and the simulation stops after the checkpoints of iteration " <<
            current_it << " are saved.\n";
        folder.warned = true;
      }
    }

    // the custom folders of these requests are checked again before any is saved
    for (const CheckpointFolder& folder: folders) {
      if (!folder.saved && folder.custom_dir_method_name != nullptr) {
        check_checkpoint_custom_dir(folder.dir, folder.custom_dir_method_name);
      }
    }
    for (CheckpointFolder& folder: folders) {
      if (!folder.saved) {
        cout << "Saving scheduled checkpoint in iteration " << current_it << " into " << folder.dir << "\n";
        save_checkpoint_into(
            ctx.model, folder.dir, folder.custom_dir_method_name, folder.triggers, !folder.stops);
        folder.saved = true;
      }
    }
  }

  // read by the scheduler after this event
  running_checkpoint_event->return_from_run_n_iterations = stop;
  // when the simulation continues, this iteration's other events run next, so it has started
  end_group_on_error.done = true;
  scheduler.end_event_group(!stop);
}

} // namespace API
} // namespace MCell

