/******************************************************************************
 *
 * Copyright (C) 2019 by
 * The Salk Institute for Biological Studies and
 * Pittsburgh Supercomputing Center, Carnegie Mellon University
 *
 * Use of this source code is governed by an MIT-style
 * license that can be found in the LICENSE file or at
 * https://opensource.org/licenses/MIT.
 *
******************************************************************************/

#include "scheduler.h"
#include "generated/gen_names.h"

namespace MCell {

void Bucket::insert(BaseEvent* event) {
  // check right away if the event belongs to the end
  if (events.empty() || cmp_lt(events.back()->event_time, event->event_time, SCHEDULER_COMPARISON_EPS)) {
    events.push_back(event);
  }
  else {
    // go through the list and put our item to the right time and right order
    auto it = events.begin();

    // find the right time
    while (it != events.end() && cmp_lt((*it)->event_time, event->event_time, SCHEDULER_COMPARISON_EPS)) {
      it++;
    }
    // find the right ordering among events with the same event_time
    while (it != events.end() && cmp_eq((*it)->event_time, event->event_time, SCHEDULER_COMPARISON_EPS)
        && (*it)->type_index <= event->type_index) {

      // if we already found events with our type, check secondary ordering
      if ((*it)->type_index == event->type_index && event->needs_secondary_ordering()) {
        assert((*it)->needs_secondary_ordering());

        // do we belong in front of the current event?
        if (event->get_secondary_ordering_value() < (*it)->get_secondary_ordering_value()) {
          // yes, terminate search
          break;
        }
      }

      it++;
    }

    events.insert(it, event);
  }
}


Bucket::~Bucket() {
  for (auto it = events.begin(); it != events.end(); it++) {
    // delete remaining events, usually there should be none
    delete *it;
  }
}


void Bucket::dump() const {
  for (const BaseEvent* event: events) {
    event->dump();
  }
}


// insert a new item with time event->event_time, create bucket if needed
void Calendar::insert(BaseEvent* event) {

  // update barrier cache if needed
  if (event->is_barrier() && event->event_time < cached_next_barrier_time) {
    cached_next_barrier_time = event->event_time;
  }

  // align time to multiple of one if the value is close to it
  // required for example for custom time step where 0.1 * 10 must be equal to 1
  double rounded_time = round_f(event->event_time);
  if (cmp_eq(round_f(event->event_time), event->event_time, SCHEDULER_COMPARISON_EPS)) {
    event->event_time = rounded_time;
  }

  double bucket_start_time = event_time_to_bucket_start_time(event->event_time);
  if (queue.empty()) {
    // no items yet - simply create new bucket and insert our event there
    queue.push_back( Bucket(bucket_start_time) );
    queue.front().insert(event);
  }
  else {
    // we first need to find out whether we already have a bucket for this event
    double first_start_time = get_first_bucket_start_time();
    release_assert(bucket_start_time - first_start_time >= 0 && "cannot schedule to the past"); // some eps?
    size_t buckets_from_first = (bucket_start_time - first_start_time) / BUCKET_TIME_INTERVAL;

    if (buckets_from_first < queue.size()) {
      // bucket exists
      queue[buckets_from_first].insert(event);
    }
    else {
      // we need to create new buckets
      size_t missing_buckets = buckets_from_first - queue.size() + 1;
      if (missing_buckets > SCHEDULER_MAX_BUCKETS_TO_FUTURE) {
        errs() << "An event such as " << API::NAME_CLASS_COUNT << " or " << API::NAME_CLASS_VIZ_OUTPUT <<
            " is scheduled too far into the future (" << missing_buckets << " time steps). " <<
            "This would require too much memory, please adjust its period with attribute " << API::NAME_EVERY_N_TIMESTEPS << "." <<
            " (event type index " << event->type_index << ")\n";
        exit(1);
      }
      double next_time = queue.back().start_time + BUCKET_TIME_INTERVAL;
      for (size_t i = 0; i < missing_buckets; i++) {
        queue.push_back(Bucket(next_time));
        next_time += BUCKET_TIME_INTERVAL;
      }
      assert(buckets_from_first < queue.size());
      queue[buckets_from_first].insert(event);
    }
  }
}


void Calendar::clear_empty_buckets() {
  while (queue.front().events.empty()) {
    queue.pop_front();
  }
}


void Calendar::pop_events_at_front(
    const event_type_index_t event_type_index, const double time, std::vector<BaseEvent*>& events) {

  if (queue.empty()) {
    return;
  }
  std::list<BaseEvent*>& front_events = queue.front().events;
  while (!front_events.empty() &&
      front_events.front()->type_index == event_type_index &&
      cmp_eq(front_events.front()->event_time, time, SCHEDULER_COMPARISON_EPS)) {
    events.push_back(front_events.front());
    front_events.pop_front();
  }
}


BaseEvent* Calendar::pop_next() {
  clear_empty_buckets();
  BaseEvent* next_event = queue.front().events.front();
  queue.front().events.pop_front();
  return next_event;
}


double Calendar::get_next_time() {
  clear_empty_buckets();
  assert(!queue.empty() && !queue.front().events.empty());
  BaseEvent* next_event = queue.front().events.front();
  return next_event->event_time;
}


void Calendar::dump() const {
  for (const Bucket& bucket: queue) {
    bucket.dump();
  }
}


void Calendar::to_data_model(Json::Value& mcell_node, const bool only_for_viz) const {
  for (const Bucket& bucket: queue) {
    for (const BaseEvent* event: bucket.events) {
      if (only_for_viz && event->type_index != EVENT_TYPE_INDEX_MOL_OR_RXN_COUNT) {
        // include only visualization-related events
        continue;
      }
      event->to_data_model(mcell_node);
    }
  }
}


const BaseEvent* Calendar::find_next_event_with_type_index(
    const event_type_index_t event_type_index) const {

  for (const Bucket& bucket: queue) {
    for (const BaseEvent* event: bucket.events) {
      if (event->type_index == event_type_index) {
        return event;
      }
    }
  }
  return nullptr;
}


void Calendar::get_all_events_with_type_index(
    const event_type_index_t event_type_index,
    std::vector<BaseEvent*>& events
) {

  for (const Bucket& bucket: queue) {
    for (BaseEvent* event: bucket.events) {
      if (event->type_index == event_type_index) {
        events.push_back(event);
      }
    }
  }
}


void Calendar::get_all_events_with_type_index(
    const event_type_index_t event_type_index,
    std::vector<const BaseEvent*>& events
) const {

  for (const Bucket& bucket: queue) {
    for (BaseEvent* event: bucket.events) {
      if (event->type_index == event_type_index) {
        events.push_back(event);
      }
    }
  }
}


// returns max_time_step if no barrier is scheduled for interval
// current_time .. current_time+max_time_step
// if such a barrier exists, returns barrier time - current_time
double Calendar::get_time_up_to_next_barrier(
    const double current_time, const double max_time_step) {

  if (cached_next_barrier_time != TIME_INVALID &&
      current_time < cached_next_barrier_time
  ) {
    return std::min(cached_next_barrier_time - current_time, max_time_step);
  }

  // go through the whole schedule and find the first barrier
  cached_next_barrier_time = TIME_FOREVER;

  // expecting that there are only events that are scheduled
  // for the future
  bool found = false;
  for (const Bucket& bucket: queue) {
    for (const BaseEvent* event: bucket.events) {
      if (event->is_barrier()) {
        assert(event->event_time >= current_time);
        cached_next_barrier_time = event->event_time;
        found = true;
        break;
      }
    }
    if (found) {
      break;
    }
  }

  return std::min(cached_next_barrier_time - current_time, max_time_step);
}


void Scheduler::schedule_event(BaseEvent* event) {
  release_assert(event->event_time != TIME_INVALID);
  calendar.insert(event);
}


void Scheduler::schedule_event_asynchronously(BaseEvent* event) {
  // may be called multiple times at the same moment e.g. when
  // adding a checkpointing event based on some timer in Python
  std::lock_guard<std::mutex> guard(async_event_queue_mutex);
  async_event_queue.push_back(event);
  have_async_events_to_schedule = true;
}


void Scheduler::schedule_events_from_async_queue() {
  if (!have_async_events_to_schedule) {
    return;
  }

  std::lock_guard<std::mutex> guard(async_event_queue_mutex);
  for (BaseEvent* e: async_event_queue) {
    // the start of an iteration that has already started is past: e.g. a checkpoint
    // asked for the running iteration from a callback, or asked for from another thread
    // and taken from the queue only after its iteration started, or even finished;
    // such an event gets the start of the first iteration that hasn't started
    // (scheduling it into the past would fail); with checkpoint_at_run_iterations_end, a
    // checkpoint save gets the first one at which a call of run_n_iterations starts or ends
    const double first_open_iteration_time = last_started_iteration_time + BUCKET_TIME_INTERVAL;
    if (cmp_lt(e->event_time, first_open_iteration_time, SCHEDULER_COMPARISON_EPS)) {
      if (checkpoint_at_run_iterations_end &&
          e->type_index == EVENT_TYPE_INDEX_CALL_START_ITERATION_CHECKPOINT) {
        e->event_time = get_first_open_run_iterations_time(first_open_iteration_time);
      }
      else {
        e->event_time = first_open_iteration_time;
      }
    }
    if (event_group_time != TIME_INVALID &&
        e->type_index == event_group_type_index &&
        cmp_eq(e->event_time, event_group_time, SCHEDULER_COMPARISON_EPS)) {
      // the group that is running serves it
      event_group_joined.push_back(e);
    }
    else {
      schedule_event(e);
    }
  }
  async_event_queue.clear();
  have_async_events_to_schedule = false;
}


double Scheduler::get_first_open_run_iterations_time(const double first_open_iteration_time) const {
  // the iteration whose checkpoints are being saved isn't open for a request taken up
  // meanwhile, which may come from a function that the save calls: the call's first
  // iteration hasn't started while its checkpoints are saved
  const bool start_is_being_saved =
      event_group_time != TIME_INVALID &&
      event_group_type_index == EVENT_TYPE_INDEX_CALL_START_ITERATION_CHECKPOINT &&
      cmp_eq(run_iterations_start_time, event_group_time, SCHEDULER_COMPARISON_EPS);
  if (cmp_ge(run_iterations_start_time, first_open_iteration_time, SCHEDULER_COMPARISON_EPS) &&
      !start_is_being_saved) {
    // the first iteration of the running call before it starts, or between calls the one
    // at which the last call returned: a request made between calls, or taken up there
    return run_iterations_start_time;
  }
  if (run_iterations_end_time != TIME_INVALID) {
    // the end of the running call, saved by the next call before its other events, or by
    // World::end_simulation
    return run_iterations_end_time;
  }
  // between calls, when the iteration at which the last call returned has started: an error
  // left it half done, or World::end_simulation ran its events up to the last visualization
  // output; no call of World::run_n_iterations should follow
  return first_open_iteration_time;
}


void Scheduler::begin_run_iterations(const double start_time, const double end_time) {
  run_iterations_start_time = start_time;
  run_iterations_end_time = end_time;
}


void Scheduler::end_run_iterations(const double time) {
  run_iterations_start_time = time;
  run_iterations_end_time = TIME_INVALID;
}


void Scheduler::begin_event_group(const event_type_index_t event_type_index, const double time) {
  release_assert(event_group_time == TIME_INVALID && "Event groups cannot be nested");
  release_assert(event_group_joined.empty());
  event_group_type_index = event_type_index;
  event_group_time = time;
}


void Scheduler::take_event_group_members(std::vector<BaseEvent*>& members) {
  release_assert(event_group_time != TIME_INVALID);
  // those taken from the async queue before the group began wait in the calendar,
  // right after the event that runs the group
  calendar.pop_events_at_front(event_group_type_index, event_group_time, members);
  // those taken from it since then
  schedule_events_from_async_queue();
  members.insert(members.end(), event_group_joined.begin(), event_group_joined.end());
  event_group_joined.clear();
}


void Scheduler::end_event_group(const bool iteration_started) {
  release_assert(event_group_time != TIME_INVALID);
  release_assert(event_group_joined.empty() && "All members of an event group must be taken");
  if (iteration_started) {
    last_started_iteration_time = floor_to_multiple_f(event_group_time, BUCKET_TIME_INTERVAL);
  }
  event_group_type_index = EVENT_TYPE_INDEX_INVALID;
  event_group_time = TIME_INVALID;
}


double Scheduler::get_next_event_time(const bool skip_async_events_check) {
  if (!skip_async_events_check) {
    schedule_events_from_async_queue();
  }

  return calendar.get_next_time();
}


// pop next scheduled event and run its step method
EventExecutionInfo Scheduler::handle_next_event() {

  // first check if there are any
  schedule_events_from_async_queue();

  BaseEvent* event = calendar.pop_next();
  assert(event != NULL && "Empty event queue - at least end simulation event should be present");
  double event_time = event->event_time;

  if (event->may_be_blocked_by_barrier_and_needs_set_time_step()) {
    double max_time_step = calendar.get_time_up_to_next_barrier(
        event->event_time, event->get_max_time_up_to_next_barrier());
    event->set_barrier_time_for_next_execution(max_time_step);
  }

#ifdef DEBUG_SCHEDULER
  event->dump("");
#endif
  // set before the event runs, its callbacks may ask for a checkpoint
  if (event->type_index != EVENT_TYPE_INDEX_CALL_START_ITERATION_CHECKPOINT) {
    last_started_iteration_time = floor_to_multiple_f(event_time, BUCKET_TIME_INTERVAL);
  }

  event_being_executed = event;
  try {
    event->step();
  }
  catch (...) {
    // the error goes to the caller of Model.run_iterations
    event_being_executed = nullptr;
    if (event->type_index != EVENT_TYPE_INDEX_CALL_START_ITERATION_CHECKPOINT) {
      iteration_half_done = true;
    }
    // else a checkpoint save, which comes before the iteration's other events: the simulation
    // may go on, and the save has ended its requests and its event group (save_checkpoint_func)
    delete event;
    throw;
  }
  event_being_executed = nullptr;

  event_type_index_t type_index = event->type_index;
  bool return_from_run_iterations = event->return_from_run_n_iterations_after_execution();

  // schedule itself for the next period or just delete
  double next_time;
  bool to_schedule = event->update_event_time_for_next_scheduled_time();
  if (to_schedule) {
    calendar.insert(event);
  }
  else {
    delete event;
  }

  return EventExecutionInfo(event_time, type_index, return_from_run_iterations);
}


void Scheduler::skip_events_up_to_time(const double start_time) {

  // need to deal with imprecisions, e.g. 0.0000005 * 10^6 ~= 5.0000000000008
  while (calendar.get_next_time() < start_time - EPS) {
    BaseEvent* event = calendar.pop_next();
    bool to_schedule = event->update_event_time_for_next_scheduled_time();
    if (to_schedule) {
      calendar.insert(event);
    }
    else {
      delete event;
    }
  }

  // the simulation starts with the iteration that starts at start_time, where the first
  // call of run_n_iterations starts
  last_started_iteration_time = floor_to_multiple_f(start_time, BUCKET_TIME_INTERVAL) - BUCKET_TIME_INTERVAL;
  run_iterations_start_time = floor_to_multiple_f(start_time, BUCKET_TIME_INTERVAL);
}


void Scheduler::dump() const {
  calendar.dump();
}


void Scheduler::to_data_model(Json::Value& mcell_node, const bool only_for_viz) const {
  // go through all events and run their conversion,
  // for many events, the conversion does nothing
  calendar.to_data_model(mcell_node, only_for_viz);
}


} // namespace mcell
