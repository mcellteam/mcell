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

#ifndef API_REACTION_RULE_H
#define API_REACTION_RULE_H

#include "generated/gen_reaction_rule.h"
#include "api/api_common.h"
#include "bng/bng.h"

namespace MCell {

class World;

namespace API {

class ReactionRule: public GenReactionRule {
public:
  REACTION_RULE_CTOR()

  void postprocess_in_ctor() override {
    set_all_custom_attributes_to_default();
  }

  void set_all_custom_attributes_to_default() override {
    fwd_rxn_rule_id = BNG::RXN_RULE_ID_INVALID;
    rev_rxn_rule_id = BNG::RXN_RULE_ID_INVALID;
    // is_initialized() tests world, so it must not be left uninitialized
    world = nullptr;
    fwd_rate_set_before_initialize = false;
    fwd_rate_replaced_before_initialize = FLT_UNSET;
    rev_rate_set_before_initialize = false;
    rev_rate_replaced_before_initialize = FLT_UNSET;
    fwd_values_set_before_initialize = false;
    fwd_rate_before_sets = FLT_UNSET;
  }

  void check_semantics() const override {
    GenReactionRule::check_semantics();

    if (is_set(name) && is_set(rev_rate)) {
      if (!is_set(rev_name)) {
        throw ValueError(
            S("If name of a reaction is set, reversible reaction must have its ") + NAME_REV_NAME + " set as well."
            " Error for " + name + "."
        );
      }
    }

    if (is_set(rev_name) && !is_set(rev_rate)) {
      throw ValueError(
          S("Parameter ") + NAME_REV_NAME + " must not be set when " + NAME_REV_RATE + " is not set."
          " Error for " + name + "."
      );
    }

    if (is_set(variable_rate)) {
      if (is_set(fwd_rate) || is_set(rev_rate)) {
        throw ValueError(S("Variable rates cannot be set along with fwd_rate or rev_rate in the constructor of ") +
            NAME_CLASS_REACTION_RULE + ".");
      }

      check_variable_rate();
    }
  }

  void check_variable_rate() const {
    for (auto& time_and_rate: variable_rate) {
      if (time_and_rate.size() != 2) {
        std::string msg = "[]";
        if (time_and_rate.size() >= 1) {
          msg = " item with time " + std::to_string(time_and_rate[0]);
        }
        throw ValueError("Variable rate array must contain pairs [time, rate], error for " + msg + ".");
      }
    }
  }

  bool __eq__(const ReactionRule& other) const override;

  std::string to_bngl_str() const override {
    return to_bngl_str_w_orientation();
  }

  void set_fwd_rate(const double new_fwd_rate_) override;
  void set_rev_rate(const double new_rev_rate_) override;
  void set_variable_rate(const std::vector<std::vector<double>> new_variable_rate_) override;
  /// refused while in_loaded_checkpoint is set, as well as after Model.initialize()
  void set_reactants(const std::vector<std::shared_ptr<Complex>> new_reactants_) override;

  // added methods
  bool is_reversible() const {
    return is_set(rev_rate);
  }

  bool eq_reactants_and_products(const ReactionRule& other) const;

  std::string to_bngl_str_w_orientation(bool replace_orientation_w_up_down_compartments = false) const;

  std::string get_canonical_name() const;

  bool warn_if_adding_identical_object() const { return true; }

  // simulation engine mapping
  bool is_initialized() const {
    assert((fwd_rxn_rule_id == BNG::RXN_RULE_ID_INVALID) == (world == nullptr) &&
        "When initialized, both values must be set");
    return world != nullptr;
  }
  BNG::rxn_rule_id_t fwd_rxn_rule_id;
  BNG::rxn_rule_id_t rev_rxn_rule_id;
  World* world;

  // whether fwd_rate or rev_rate was set before Model.initialize() to a value
  // different from the one the first such set replaced; Model.initialize() of a
  // model resumed with Model.checkpointed_molecules warns about these, because
  // molecules restored from such a checkpoint keep their saved unimolecular
  // reaction times
  /// whether fwd_rate was set before Model.initialize() and now differs from the value
  /// that its first set replaced
  bool fwd_rate_changed_before_initialize() const {
    return fwd_rate_set_before_initialize && fwd_rate != fwd_rate_replaced_before_initialize;
  }
  /// whether rev_rate was set before Model.initialize() and now differs from the value
  /// that its first set replaced
  bool rev_rate_changed_before_initialize() const {
    return rev_rate_set_before_initialize && rev_rate != rev_rate_replaced_before_initialize;
  }

  // fwd_rate, variable_rate and rev_rate before the first set of each before
  // Model.initialize(): the values that the constructor gave; the converter builds
  // the rules of a checkpoint that Model.load_checkpoint() loaded with these, the
  // checkpoint's rates, and applies the values set since after the restore
  /// fwd_rate before the first set of fwd_rate or variable_rate before
  /// Model.initialize(); the current fwd_rate when neither was set
  double get_fwd_rate_before_sets() const {
    return fwd_values_set_before_initialize ? fwd_rate_before_sets : fwd_rate;
  }
  /// variable_rate before the first set of fwd_rate or variable_rate before
  /// Model.initialize(); the current variable_rate when neither was set
  const std::vector<std::vector<double>>& get_variable_rate_before_sets() const {
    return fwd_values_set_before_initialize ? variable_rate_before_sets : variable_rate;
  }
  /// rev_rate before its first set before Model.initialize(); the current rev_rate
  /// when it wasn't set
  double get_rev_rate_before_sets() const {
    return rev_rate_set_before_initialize ? rev_rate_replaced_before_initialize : rev_rate;
  }

private:
  void update_reaction_rate(const BNG::rxn_rule_id_t rxn_rule_id, const double new_rate);
  void record_fwd_values_before_first_set();

  // the value replaced by the first set of fwd_rate or rev_rate before Model.initialize()
  bool fwd_rate_set_before_initialize;
  double fwd_rate_replaced_before_initialize;
  bool rev_rate_set_before_initialize;
  double rev_rate_replaced_before_initialize;

  // the values of fwd_rate and variable_rate that the first set of either before
  // Model.initialize() replaced; a set of one changes the other one's meaning,
  // see set_variable_rate
  bool fwd_values_set_before_initialize;
  double fwd_rate_before_sets;
  std::vector<std::vector<double>> variable_rate_before_sets;
};

} // namespace API
} // namespace MCell

#endif // API_REACTION_RULE_H
