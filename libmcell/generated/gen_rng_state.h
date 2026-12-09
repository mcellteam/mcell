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

#ifndef API_GEN_RNG_STATE_H
#define API_GEN_RNG_STATE_H

#include "api/api_common.h"
#include "api/base_data_class.h"

namespace MCell {
namespace API {

class RngState;
class PythonExportContext;

#define RNG_STATE_CTOR() \
    RngState( \
        const uint64_t randcnt_, \
        const uint64_t aa_, \
        const uint64_t bb_, \
        const uint64_t cc_, \
        const std::vector<uint64_t> randslr_, \
        const std::vector<uint64_t> mm_, \
        const uint64_t rngblocks_ \
    ) { \
      class_name = "RngState"; \
      randcnt = randcnt_; \
      aa = aa_; \
      bb = bb_; \
      cc = cc_; \
      randslr = randslr_; \
      mm = mm_; \
      rngblocks = rngblocks_; \
      postprocess_in_ctor(); \
      check_semantics(); \
    } \
    RngState(DefaultCtorArgType) : \
      GenRngState(DefaultCtorArgType()) { \
      set_all_attributes_as_default_or_unset(); \
      set_all_custom_attributes_to_default(); \
    }

class GenRngState: public BaseDataClass {
public:
  GenRngState() {
  }
  GenRngState(DefaultCtorArgType) {
  }
  void postprocess_in_ctor() override {}
  void check_semantics() const override;
  void set_initialized() override;
  void set_all_attributes_as_default_or_unset() override;

  std::shared_ptr<RngState> copy_rng_state() const;
  std::shared_ptr<RngState> deepcopy_rng_state(py::dict = py::dict()) const;
  virtual bool __eq__(const RngState& other) const;
  virtual bool eq_nonarray_attributes(const RngState& other, const bool ignore_name = false) const;
  bool operator == (const RngState& other) const { return __eq__(other);}
  bool operator != (const RngState& other) const { return !__eq__(other);}
  std::string to_str(const bool all_details=false, const std::string ind="") const override;

  std::string export_to_python(std::ostream& out, PythonExportContext& ctx) override;
  virtual std::string export_vec_randslr(std::ostream& out, PythonExportContext& ctx, const std::string& parent_name);
  virtual std::string export_vec_mm(std::ostream& out, PythonExportContext& ctx, const std::string& parent_name);


  // --- attributes ---
  uint64_t randcnt;
  virtual void set_randcnt(const uint64_t new_randcnt_) {
    if (initialized) {
      throw RuntimeError("Value 'randcnt' of " + get_object_description() + " "
                         "cannot be set after model is initialized.");
    }
    if (kept_from_checkpoint) {
      throw_kept_from_checkpoint("randcnt");
    }
    cached_data_are_uptodate = false;
    randcnt = new_randcnt_;
  }
  virtual uint64_t get_randcnt() const {
    cached_data_are_uptodate = false; // arrays and other data can be modified through getters
    return randcnt;
  }

  uint64_t aa;
  virtual void set_aa(const uint64_t new_aa_) {
    if (initialized) {
      throw RuntimeError("Value 'aa' of " + get_object_description() + " "
                         "cannot be set after model is initialized.");
    }
    if (kept_from_checkpoint) {
      throw_kept_from_checkpoint("aa");
    }
    cached_data_are_uptodate = false;
    aa = new_aa_;
  }
  virtual uint64_t get_aa() const {
    cached_data_are_uptodate = false; // arrays and other data can be modified through getters
    return aa;
  }

  uint64_t bb;
  virtual void set_bb(const uint64_t new_bb_) {
    if (initialized) {
      throw RuntimeError("Value 'bb' of " + get_object_description() + " "
                         "cannot be set after model is initialized.");
    }
    if (kept_from_checkpoint) {
      throw_kept_from_checkpoint("bb");
    }
    cached_data_are_uptodate = false;
    bb = new_bb_;
  }
  virtual uint64_t get_bb() const {
    cached_data_are_uptodate = false; // arrays and other data can be modified through getters
    return bb;
  }

  uint64_t cc;
  virtual void set_cc(const uint64_t new_cc_) {
    if (initialized) {
      throw RuntimeError("Value 'cc' of " + get_object_description() + " "
                         "cannot be set after model is initialized.");
    }
    if (kept_from_checkpoint) {
      throw_kept_from_checkpoint("cc");
    }
    cached_data_are_uptodate = false;
    cc = new_cc_;
  }
  virtual uint64_t get_cc() const {
    cached_data_are_uptodate = false; // arrays and other data can be modified through getters
    return cc;
  }

  std::vector<uint64_t> randslr;
  virtual void set_randslr(const std::vector<uint64_t> new_randslr_) {
    if (initialized) {
      throw RuntimeError("Value 'randslr' of " + get_object_description() + " "
                         "cannot be set after model is initialized.");
    }
    if (kept_from_checkpoint) {
      throw_kept_from_checkpoint("randslr");
    }
    cached_data_are_uptodate = false;
    randslr = new_randslr_;
  }
  virtual std::vector<uint64_t>& get_randslr() {
    cached_data_are_uptodate = false; // arrays and other data can be modified through getters
    return randslr;
  }

  std::vector<uint64_t> mm;
  virtual void set_mm(const std::vector<uint64_t> new_mm_) {
    if (initialized) {
      throw RuntimeError("Value 'mm' of " + get_object_description() + " "
                         "cannot be set after model is initialized.");
    }
    if (kept_from_checkpoint) {
      throw_kept_from_checkpoint("mm");
    }
    cached_data_are_uptodate = false;
    mm = new_mm_;
  }
  virtual std::vector<uint64_t>& get_mm() {
    cached_data_are_uptodate = false; // arrays and other data can be modified through getters
    return mm;
  }

  uint64_t rngblocks;
  virtual void set_rngblocks(const uint64_t new_rngblocks_) {
    if (initialized) {
      throw RuntimeError("Value 'rngblocks' of " + get_object_description() + " "
                         "cannot be set after model is initialized.");
    }
    if (kept_from_checkpoint) {
      throw_kept_from_checkpoint("rngblocks");
    }
    cached_data_are_uptodate = false;
    rngblocks = new_rngblocks_;
  }
  virtual uint64_t get_rngblocks() const {
    cached_data_are_uptodate = false; // arrays and other data can be modified through getters
    return rngblocks;
  }

  // --- methods ---
}; // GenRngState

class RngState;
void define_pybinding_RngState(py::module_& m);
} // namespace API
} // namespace MCell

#endif // API_GEN_RNG_STATE_H
