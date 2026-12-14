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

#include "api/complex.h"
#include "api/species.h"
#include "api/elementary_molecule.h"
#include "api/elementary_molecule_type.h"
#include "api/python_export_utils.h"

using namespace std;

namespace MCell {
namespace API {

std::string Species::to_str(const bool all_details, const std::string ind) const {
  if (!all_details) {
    return ind + to_bngl_str();
  }
  else {
    return GenComplex::to_str(true, ind);
  }
}


// TODO: how to make this consistent with API definition?
bool Species::__eq__(const Species& other) const {
  return
    name == other.name &&
    diffusion_constant_2d == other.diffusion_constant_2d &&
    diffusion_constant_3d == other.diffusion_constant_3d &&
    custom_time_step == other.custom_time_step &&
    custom_space_step == other.custom_space_step &&
    target_only == other.target_only &&
    orientation == other.orientation &&
    compartment_name == other.compartment_name &&

    Complex::__eq__(other) // make canonical comparison
    ;
}


// a species is written by its name, which the resumed model parses as a declaration; one
// made from elementary_molecules without a name is written under its BNGL string, and the
// object keeps its unset name; compartment_name is written when it is set, because the
// name may lack it, as in Species(name = 'E', compartment_name = 'CP'); where the name has
// it too, the two are the same (decisions 2A and 3A of 2026-12-14)
std::string Species::export_to_python(std::ostream& out, PythonExportContext& ctx) {
  if (ctx.already_exported(this)) {
    return ctx.get_exported_name(this);
  }

  if (is_species_superclass()) {
    if (name == BNG::ALL_MOLECULES) {
      return S(MDOT) + NAME_CV_AllMolecules;
    }
    else if (name == BNG::ALL_VOLUME_MOLECULES) {
      return S(MDOT) + NAME_CV_AllVolumeMolecules;
    }
    else if (name == BNG::ALL_SURFACE_MOLECULES) {
      return S(MDOT) + NAME_CV_AllSurfaceMolecules;
    }
    else {
      assert(false);
    }
  }

  const std::string exported_species_name = is_set(name) ? name : to_bngl_str();

  std::string exported_name = "species_";
  if (exported_species_name.size() > MAX_SPECIES_NAME_LENGTH) {
    exported_name += to_string(ctx.postinc_counter("species"));
  }
  else {
    exported_name += fix_id(exported_species_name);
  }
  ctx.add_exported(this, exported_name);

  std::stringstream ss;
  ss << exported_name << " = m.Species(\n";
  ss << "  name = " << "'" << exported_species_name << "'";
  if (is_set(compartment_name)) {
    ss << ",\n  compartment_name = " << "'" << compartment_name << "'";
  }
  ss << "\n)\n\n";
  out << ss.str();
  return exported_name;
}

} // namespace API
} // namespace MCell
