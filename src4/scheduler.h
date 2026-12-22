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

#ifndef SRC4_SCHEDULER_H_
#define SRC4_SCHEDULER_H_

#include <atomic>
#include <deque>
#include <list>
#include <mutex>
#include <vector>

#include "base_event.h"

namespace Json {
class Value;
}

namespace MCell {

// we should represent the time interval with a precisely
// represented floating point value
const double BUCKET_TIME_INTERVAL = 1;

class Bucket {
public:
  Bucket(double start_time_) :
    start_time(start_time_) {
  }
  ~Bucket();
  void insert(BaseEvent* event);

  void dump() const;

  double start_time;
  std::list<BaseEvent*> events;
};


typedef std::deque<Bucket> BucketDeque;


class Calendar {
public:
  Calendar() :
    cached_next_barrier_time(TIME_INVALID) {
    // create at least one item?
    queue.push_back(Bucket(TIME_SIMULATION_START));
  }
  ~Calendar() {
    // implicitly calls destructors of items in queue and
    // deletes all events
  }

  void insert(BaseEvent* event);
  double get_next_time();
  BaseEvent* pop_next();

  void dump() const;
  void to_data_model(Json::Value& mcell_node, const bool only_for_viz) const;
  const BaseEvent* find_next_event_with_type_index(
      const event_type_index_t event_type_index) const;
  void get_all_events_with_type_index(
      const event_type_index_t event_type_index, std::vector<BaseEvent*>& events);
  void get_all_events_with_type_index(
      const event_type_index_t event_type_index, std::vector<const BaseEvent*>& events) const;

  double get_time_up_to_next_barrier(const double current_time, const double max_time_step);

  /// moves the events with this type index and time that are at the front of the first
  /// bucket into events, in their order; used for the events that run together with the
  /// event that was just popped from that bucket
  void pop_events_at_front(
      const event_type_index_t event_type_index, const double time, std::vector<BaseEvent*>& events);

  void print_periodic_stats() const {
    std::cout << "Calendar: queue.size() = " << queue.size() << "\n";
  }

private:
  // differs from get_next_time - does not clear empty buckets
  // and returns bucket start time, not the next event time
  double get_first_bucket_start_time() {
    assert(queue.size() != 0);
    return queue.front().start_time;
  }

  double event_time_to_bucket_start_time(const double time) {
    // flooring to a multiple of BUCKET_TIME_INTERVAL
    return floor_to_multiple_f(time, BUCKET_TIME_INTERVAL);
  }

  BucketDeque::iterator get_or_create_bucket(const double time);

  void clear_empty_buckets();

  // queue might be empty
  BucketDeque queue;

  // used in get_time_up_to_next_barrier
  double cached_next_barrier_time;
};

// Structure used to return information about the event that was just handled
struct EventExecutionInfo {
  EventExecutionInfo(
      const double time_, const event_type_index_t type_index_, const bool return_from_run_iterations_) :
      time(time_), type_index(type_index_), return_from_run_iterations(return_from_run_iterations_) {
  }
  double time;
  event_type_index_t type_index;
  bool return_from_run_iterations;
};

class Scheduler {
public:
  Scheduler() :
    event_being_executed(nullptr),
    last_started_iteration_time(TIME_SIMULATION_START - BUCKET_TIME_INTERVAL),
    event_group_type_index(EVENT_TYPE_INDEX_INVALID),
    event_group_time(TIME_INVALID),
    checkpoint_at_run_iterations_end(false),
    run_iterations_start_time(TIME_SIMULATION_START),
    run_iterations_end_time(TIME_INVALID),
    have_async_events_to_schedule(false),
    iteration_half_done(false) {
  }

  // - scheduler becomes owner of the base_event object
  // - event's time must be valid and not be in the past
  void schedule_event(BaseEvent* event);

  // - similar as schedule_event only guarded by a critical section and
  //   inserts the event into a separate queue of events,
  // - every method whose outcome might be changed by the events in the async queue
  //   must call schedule_events_from_async_queue to schedule these events correctly
  // - an event whose time is in an iteration that has already started when it is taken
  //   from the queue, or in an earlier one, gets the start of the first iteration that
  //   hasn't started; with set_checkpoint_at_run_iterations_end, a checkpoint save gets
  //   the first such iteration at which a call of World::run_n_iterations starts or ends,
  //   other than one whose checkpoints are being saved
  void schedule_event_asynchronously(BaseEvent* event);

  // returns the time of next event
  double get_next_event_time(const bool skip_async_events_check = false);

  // returns time of the event that was handled
  EventExecutionInfo handle_next_event();

  // skip events for checkpointing,
  // may take long time if periodic events are scheduled
  void skip_events_up_to_time(const double start_time);

  // a group of events with one type index and one time, run by the first of them, which
  // takes the others out of the calendar so that they don't run on their own (the
  // checkpoint saves of an iteration); while the group runs, an event with this type
  // index and time that is taken from the async queue joins the group instead of the
  // calendar; only the simulation thread calls these
  /// starts a group of the events with this type index and time; groups can't be nested
  void begin_event_group(const event_type_index_t event_type_index, const double time);
  /// moves into members the group's events that are still in the calendar and those that
  /// joined it from the async queue, in their order; empty when there are no more
  void take_event_group_members(std::vector<BaseEvent*>& members);
  /// ends the group, which must have no members left; with iteration_started, the group's
  /// iteration counts as started (an event for it taken from the async queue later is moved
  /// to the next iteration)
  void end_event_group(const bool iteration_started);

  // the calls of World::run_n_iterations, for Config.checkpoint_at_run_iterations_end: a
  // checkpoint save that schedule_events_from_async_queue moves goes to where a call starts or
  // ends, an exchange point of a model coupled to another simulator; only the simulation
  // thread calls these
  /// with true, a checkpoint save that is moved goes to where a call starts or ends
  void set_checkpoint_at_run_iterations_end(const bool value) {
    checkpoint_at_run_iterations_end = value;
  }
  /// a call of World::run_n_iterations runs from the iteration that starts at start_time up
  /// to end_time, where it ends
  void begin_run_iterations(const double start_time, const double end_time);
  /// the call of World::run_n_iterations returned, before the events of the iteration that
  /// starts at time or in the middle of it; the next call starts there
  void end_run_iterations(const double time);

  void dump() const;

  void to_data_model(Json::Value& mcell_node, const bool only_for_viz) const;

  const BaseEvent* find_next_event_with_type_index(
      const event_type_index_t event_type_index) {
    schedule_events_from_async_queue();

    return calendar.find_next_event_with_type_index(event_type_index);
  }

  void get_all_events_with_type_index(
      const event_type_index_t event_type_index, std::vector<BaseEvent*>& events) {
    schedule_events_from_async_queue();

    return calendar.get_all_events_with_type_index(event_type_index, events);
  }

  BaseEvent* get_event_being_executed() {
    return event_being_executed;
  }

  const BaseEvent* get_event_being_executed() const {
    return event_being_executed;
  }

  /// true once an error has ended the step of an event other than a checkpoint save, such as
  /// an error in a reaction or wall-hit callback: some molecules were simulated in that
  /// iteration and others weren't, so the simulation can't go on; may be read from any thread
  bool is_iteration_half_done() const {
    return iteration_half_done;
  }

  void print_periodic_stats() const {
    calendar.print_periodic_stats();
  }

private:
  // checks if there are events in the async queue and schedules them
  // not really const but maintains the consistency of events visible to the outside
  void schedule_events_from_async_queue();

  // for a checkpoint save that is moved with checkpoint_at_run_iterations_end: the first
  // iteration that hasn't started, and whose checkpoints aren't being saved, at which a call
  // of World::run_n_iterations starts or ends
  double get_first_open_run_iterations_time(const double first_open_iteration_time) const;


  Calendar calendar;

  // callback might need to query which event is being executed right now
  // is nullptr when no event is running
  BaseEvent* event_being_executed;

  // start time of the latest iteration in which an event other than a checkpoint save
  // was executed, or, before the first one, of the iteration before the simulation's
  // first; a checkpoint save changes nothing in the simulation, so it doesn't start
  // its iteration
  double last_started_iteration_time;

  // the group of events that runs, see begin_event_group; time is TIME_INVALID when none runs
  event_type_index_t event_group_type_index;
  double event_group_time;
  std::vector<BaseEvent*> event_group_joined;

  // see set_checkpoint_at_run_iterations_end
  bool checkpoint_at_run_iterations_end;
  // the start of the running call's first iteration, or between calls, of the iteration at
  // which the last call returned, where the next one starts (end_run_iterations)
  double run_iterations_start_time;
  // the end of the running call; TIME_INVALID between calls
  double run_iterations_end_time;

  // asynchronous scheduling of events: every thread that schedules an event and the
  // simulation thread that takes the events lock the mutex itself, each with its own guard
  std::mutex async_event_queue_mutex;
  std::vector<BaseEvent*> async_event_queue;
  // for a fast check without the mutex whether async_event_queue may have events;
  // set and cleared only with the mutex locked
  std::atomic<bool> have_async_events_to_schedule;

  // see is_iteration_half_done
  std::atomic<bool> iteration_half_done;
};

} // namespace mcell

#endif // SRC4_SCHEDULER_H_
