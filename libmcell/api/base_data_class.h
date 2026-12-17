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

#ifndef LIBMCELL_API_BASE_DATA_CLASS_H_
#define LIBMCELL_API_BASE_DATA_CLASS_H_

#include "api/api_common.h"
#include "api/base_export_class.h"

namespace MCell {
namespace API {

class PythonExportContext;

// the second sentence of the messages that refuse a change between
// Model.load_checkpoint() and Model.initialize() (decision 2A of 2026-12-08)
const char* const MSG_RESUMED_MODEL_KEEPS =
    "A resumed model keeps the checkpoint's time step, geometry, surface classes, "
    "surface grid density and species names.";

// base class for all classes that hold the model input data
class BaseDataClass: public BaseExportClass {
public:
  BaseDataClass()
    : class_name(STR_UNSET), name(STR_UNSET), initialized(false),
      kept_from_checkpoint(false), in_loaded_checkpoint(false), cached_data_are_uptodate(false) {
  }
  virtual ~BaseDataClass() {
  }

  // we are storing class name for reporting
  std::string class_name;
  virtual void set_class_name(const std::string& class_name_) {
    class_name = class_name_;
  }
  virtual const std::string& get_class_name() const {
    return class_name;
  }

  // every object defined by the MCell API might have its name
  std::string name;
  virtual void set_name(const std::string& name_) {
    // refused like the other values: the simulation keeps the name that
    // Model.initialize() read, while the next checkpoint would save the new one
    if (initialized) {
      throw RuntimeError("Value 'name' of " + get_object_description() + " cannot be set after model is initialized.");
    }
    if (kept_from_checkpoint) {
      throw_kept_from_checkpoint("name");
    }
    cached_data_are_uptodate = false;
    name = name_;
  }

  /// names this object in the messages of setters that refuse a change after
  /// Model.initialize(): "object with name a (class Species)" when it has a name,
  /// "Config" when it has none
  std::string get_object_description() const {
    if (is_set(name)) {
      return "object with name " + name + " (class " + class_name + ")";
    }
    else {
      return class_name;
    }
  }
  virtual const std::string& get_name() const {
    cached_data_are_uptodate = false; // might be modified in theory
    return name;
  }

  bool initialized;
  virtual void set_initialized() = 0;

  // set by Model.load_checkpoint() on the model's objects, until Model.initialize():
  // kept_from_checkpoint on the objects that the restored state depends on as a
  // whole, whose generated setters refuse every change; in_loaded_checkpoint on
  // the objects whose hand-written setters refuse only some values, such as a
  // species name
  /// whether its generated setters refuse every change, from Model.load_checkpoint()
  /// until Model.initialize()
  bool kept_from_checkpoint;
  /// whether its hand-written setters refuse some values, from Model.load_checkpoint()
  /// until Model.initialize()
  bool in_loaded_checkpoint;

  /// a value that a resumed model keeps
  [[noreturn]] void throw_kept_from_checkpoint(const std::string& attr_name) const {
    throw RuntimeError("Value '" + attr_name + "' of " + get_object_description() + " "
        "cannot be set after Model.load_checkpoint(). " + MSG_RESUMED_MODEL_KEEPS);
  }

  /// for the hand-written setters of the values that a resumed model keeps; after
  /// Model.initialize() the setters refuse every change with their own message
  void error_if_in_loaded_checkpoint(const char* attr_name) const {
    if (!initialized && in_loaded_checkpoint) {
      throw_kept_from_checkpoint(attr_name);
    }
  }

  // attribute used when some caching is employed
  mutable bool cached_data_are_uptodate;

  // this method is used to identify this particular object in error messages
  virtual std::string get_object_name() const {
    return get_class_name() + " '" + get_name() + "'";
  }

  // empty implementation, to be overridden in actual derived classes
  virtual void postprocess_in_ctor() { };

  // empty implementation, to be overridden in actual derived classes
  virtual void check_semantics() const { };

  // empty implementation, to be overridden in actual derived classes
  virtual std::string to_str(const bool all_details=false, const std::string ind="") const {
    assert(false);
    return "String dump for a derived class is not implemented.";
  }

  // initialization for custom constructors
  virtual void set_all_attributes_as_default_or_unset() {
    name = STR_UNSET;
    initialized = false;
    kept_from_checkpoint = false;
    in_loaded_checkpoint = false;
    cached_data_are_uptodate = false;
  };

  // calls virtual method, usually no need to override
  virtual void dump() const {
    std::cout << to_str() << "\n";
  }
};

} // namespace API
} // namespace MCell

#endif /* LIBMCELL_API_BASE_DATA_CLASS_H_ */
