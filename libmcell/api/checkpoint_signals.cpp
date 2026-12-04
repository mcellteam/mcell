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
#include "api/python_exporter.h"
#include "src4/world.h"
#include "src4/custom_function_call_event.h"
#include "src4/viz_output_event.h"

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
        folders.push_back(new_folder);
        folder = folders.end() - 1;
      }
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

    for (CheckpointFolder& folder: folders) {
      if (!folder.saved) {
        cout << "Saving scheduled checkpoint in iteration " << current_it << " into " << folder.dir << "\n";
        PythonExporter exporter(ctx.model);
        exporter.save_checkpoint(folder.dir);
        folder.saved = true;
      }
    }
  }

  // read by the scheduler after this event
  running_checkpoint_event->return_from_run_n_iterations = stop;
  // when the simulation continues, this iteration's other events run next, so it has started
  scheduler.end_event_group(!stop);
}

} // namespace API
} // namespace MCell

