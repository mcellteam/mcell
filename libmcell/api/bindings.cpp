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

#include "mcell.h"

#include "generated/gen_component_type.h"
#include "generated/gen_component.h"
#include "generated/gen_elementary_molecule_type.h"
#include "generated/gen_elementary_molecule.h"
#include "generated/gen_species.h"
#include "generated/gen_surface_class.h"
#include "generated/gen_reaction_rule.h"
#include "generated/gen_subsystem.h"

#include "generated/gen_color.h"
#include "generated/gen_region.h"
#include "generated/gen_initial_surface_release.h"
#include "generated/gen_surface_region.h"
#include "generated/gen_geometry_object.h"
#include "generated/gen_release_pattern.h"
#include "generated/gen_molecule_release_info.h"
#include "generated/gen_release_site.h"
#include "generated/gen_instantiation.h"

#include "generated/gen_count_term.h"
#include "generated/gen_count.h"
#include "generated/gen_viz_output.h"
#include "generated/gen_observables.h"

#include "generated/gen_config.h"
#include "generated/gen_notifications.h"
#include "generated/gen_warnings.h"
#include "generated/gen_model.h"

#include "generated/gen_region.h"

#include "generated/gen_molecule.h"
#include "generated/gen_wall.h"
#include "generated/gen_introspection.h"

#include "generated/gen_mol_wall_hit_info.h"

#include "generated/gen_wall_wall_hit_info.h"
#include "generated/gen_reaction_info.h"
#include "generated/gen_checkpoint_info.h"

#include "generated/gen_chkpt_vol_mol.h"
#include "generated/gen_chkpt_surf_mol.h"
#include "generated/gen_rng_state.h"

#include "generated/gen_bngl_utils.h"
#include "generated/gen_geometry_utils.h"
#include "generated/gen_run_utils.h"
#include "generated/gen_data_utils.h"


#include "generated/gen_constants.h"

#include "world.h"
#include "version.h"


#if __cplusplus < 201402L && !defined(_MSC_VER)
#error "overload_cast requires at least C++14"
#endif

#include "nanobind_stl_include.h"

namespace MCell {
namespace API {

// defined in gen_vectors_bind.cpp
void gen_vectors_bind(py::module_& m);

void define_pybinding_Vec3(py::module_& m) {
  py::class_<MCell::Vec3>(m, "Vec3")
      .def(
          py::init<>()
      )
      .def(
          py::init<const double>(),
          py::arg("xyz")
      )
      .def(
          py::init<const double, const double, const double>(),
          py::arg("x"), py::arg("y"), py::arg("z")
      )
      .def("__add__", [](const Vec3& a, const Vec3& b) { return Vec3(a + b); } )
      .def("__sub__", [](const Vec3& a, const Vec3& b) { return Vec3(a - b); } )
      .def("__mul__", [](const Vec3& a, const Vec3& b) { return Vec3(a * b); } )
      .def("__truediv__", [](const Vec3& a, const Vec3& b) { return Vec3(a / b); } )
      .def("__eq__",  [](const Vec3& a, const Vec3& b) { return a == b; } )
      .def("__str__",  [](const Vec3& a)
          { return "(" + std::to_string(a.x) + ", " + std::to_string(a.y) + ", " + std::to_string(a.z) + ")"; } )
      .def("__repr__",  [](const Vec3& a)
          { return "(" + std::to_string(a.x) + ", " + std::to_string(a.y) + ", " + std::to_string(a.z) + ")"; } )
      .def("to_list",  [](const Vec3& a) { return py::cast(std::vector<double>{a.x, a.y, a.z}); } )
      .def_rw("x", &Vec3::x)
      .def_rw("y", &Vec3::y)
      .def_rw("z", &Vec3::z)
  ;
}

void define_pybinding_Vec2(py::module_& m) {
  py::class_<MCell::Vec2>(m, "Vec2")
      .def(
          py::init<>()
      )
      .def(
          py::init<const double>(),
          py::arg("xy")
      )
      .def(
          py::init<const double, const double>(),
          py::arg("x"), py::arg("y")
      )
      .def("__add__", [](const Vec2& a, const Vec2& b) { return Vec2(a + b); } )
      .def("__sub__", [](const Vec2& a, const Vec2& b) { return Vec2(a - b); } )
      .def("__mul__", [](const Vec2& a, const Vec2& b) { return Vec2(a * b); } )
      .def("__truediv__", [](const Vec2& a, const Vec2& b) { return Vec2(a / b); } )
      .def("__eq__",  [](const Vec2& a, const Vec2& b) { return a == b; } )
      .def("__str__",  [](const Vec2& a)
          { return "(" + std::to_string(a.x) + ", " + std::to_string(a.y) + ")"; } )
      .def("__repr__",  [](const Vec2& a)
          { return "(" + std::to_string(a.x) + ", " + std::to_string(a.y) + ")"; } )
      .def("to_list",  [](const Vec2& a) { return std::vector<double>{a.x, a.y}; } )
      .def_rw("x", &Vec2::x)
      .def_rw("y", &Vec2::y)
      .def_rw("u", &Vec2::u)
      .def_rw("v", &Vec2::v)
  ;
}

void define_pybinding_IVec3(py::module_& m) {
  py::class_<MCell::IVec3>(m, "IVec3")
      .def(
          py::init<>()
      )
      .def(
          py::init<const double>(),
          py::arg("xyz")
      )
      .def(
          py::init<const int, const int, const int>(),
          py::arg("x"), py::arg("y"), py::arg("z")
      )
      // FIXME: enabling these operator breaks debug build for unknown reason,
      // release is build ok, one of tests to reproduce:
      // mdl_data_model_pymcell4/tests/mdl/0051_largest_partition_size
      // reenable parts of testing in mcell_tests/tests/pymcell4_positive/0050_vec_operators
      // once fixed
      /*.def(
          py::init<const double, const double, const double>(),
          py::arg("x"), py::arg("y"), py::arg("z")
      )
      .def("__add__", [](const IVec3& a, const IVec3& b) { return IVec3(a + b); } )
      .def("__sub__", [](const IVec3& a, const IVec3& b) { return IVec3(a - b); } )
      .def("__mul__", [](const IVec3& a, const IVec3& b) { return IVec3(a * b); } )
      .def("__truediv__", [](const IVec3& a, const IVec3& b) { return IVec3(a / b); } )
      .def("__eq__",  [](const IVec3& a, const IVec3& b) { return a == b; } )
      */
      .def_rw("x", &IVec3::x)
      .def_rw("y", &IVec3::y)
      .def_rw("z", &IVec3::z)
  ;
}

// all define_binding_* functions are called here
NB_MODULE(mcell, m) {

  // version
  m.attr("__version__") = MCELL_VERSION;  // nanobind casts const char*/std::string -> str

  // bindings of custom vector types
  gen_vectors_bind(m);

  // some classes use enums, must be defined first
  define_pybinding_enums(m);

  define_pybinding_Vec3(m);
  define_pybinding_Vec2(m);
  define_pybinding_IVec3(m);

  define_pybinding_ComponentType(m);
  define_pybinding_Component(m);
  define_pybinding_ElementaryMoleculeType(m);
  define_pybinding_ElementaryMolecule(m);
  define_pybinding_Complex(m);
  define_pybinding_Species(m);
  define_pybinding_SurfaceProperty(m);
  define_pybinding_SurfaceClass(m);
  define_pybinding_ReactionRule(m);
  define_pybinding_Subsystem(m);

  define_pybinding_ReleasePattern(m);
  define_pybinding_MoleculeReleaseInfo(m);
  define_pybinding_ReleaseSite(m);

  define_pybinding_Color(m);
  define_pybinding_Region(m);
  define_pybinding_InitialSurfaceRelease(m);
  define_pybinding_SurfaceRegion(m);
  define_pybinding_GeometryObject(m);
  define_pybinding_Instantiation(m);

  define_pybinding_CountTerm(m);
  define_pybinding_Count(m);
  define_pybinding_VizOutput(m);
  define_pybinding_Observables(m);

  define_pybinding_Config(m);
  define_pybinding_Notifications(m);
  define_pybinding_Warnings(m);
  define_pybinding_Model(m);

  define_pybinding_Molecule(m);
  define_pybinding_Wall(m);
  define_pybinding_WallWallHitInfo(m);

  define_pybinding_MolWallHitInfo(m);
  define_pybinding_ReactionInfo(m);
  define_pybinding_CheckpointInfo(m);

  define_pybinding_BaseChkptMol(m);
  define_pybinding_ChkptVolMol(m);
  define_pybinding_ChkptSurfMol(m);
  define_pybinding_RngState(m);

  // constants may reference existing types, must be "bound" later
  define_pybinding_constants(m);

  define_pybinding_bngl_utils(m);
  define_pybinding_geometry_utils(m);
  define_pybinding_run_utils(m);
  define_pybinding_data_utils(m);
}


void check_ctrl_c(const double current_time, World* world) {
  // make sure to re-acquire lock, PyErr_CheckSignals segfaults otherwise
  py::gil_scoped_acquire acquire;
  if (PyErr_CheckSignals() != 0) {
    std::cout << "Caught Ctrl-C signal in iteration " << current_time << ".\n";
    std::cout << "Flushing buffers.\n";
    release_assert(world != nullptr);
    // the files stay open, the simulation may go on
    world->flush_buffers();
    world->end_run_n_iterations_with_error(std::make_exception_ptr(py::python_error()));
  }
}


} // API
} // MCell


