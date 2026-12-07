cmake_minimum_required(VERSION 3.25...4.3)

project(mcell4 CXX)

set(SRC4_SOURCE_FILES

    base_event.cpp
    collision_structs.cpp
    defines.cpp
    diffuse_react_event.cpp
    mcell3_world_converter.cpp
    mcell4_iface_for_mcell3.cpp
    molecule.cpp
    partition.cpp
    release_event.cpp
    clamp_release_event.cpp
    scheduler.cpp
    count_buffer.cpp
    mol_or_rxn_count_event.cpp
    viz_output_event.cpp
    defragmentation_event.cpp
    sort_mols_by_subpart_event.cpp
    rxn_class_cleanup_event.cpp
    species_cleanup_event.cpp
    mol_order_shuffle_event.cpp
    wall_overlap.cpp
    grid_position.cpp
    region_expr.cpp
    geometry.cpp
    wall.cpp
    memory_limit_checker.cpp
    world.cpp
    simulation_stats.cpp
    simulation_config.cpp
    counted_volume_utils.cpp
    mesh_utils.cpp
    region_utils.cpp
    bng_data_to_datamodel_converter.cpp
    bngl_exporter.cpp
    checkpoint_state.cpp
    checkpoint_files.cpp
)

# The geometry analysis that replaced VTK, and the mesh table and checks that
# work from vertex indices. They depend on nothing else in MCell, so tools such
# as data_model_to_pymcell and mesh_utils_test can link them alone.
set(GEOMETRY_SOURCE_FILES
    predicates.cpp
    geometry_analysis.cpp
    mesh_table.cpp
)

# The geometry code that replaced VTK is written for C++23, while the rest
# of MCell is still built as C++17 (MCELL_CXX_STANDARD). Its headers stay valid
# C++17 so that the rest of MCell can include them, and objects built by the
# same compiler with different standards link normally. Drop this flag once
# MCELL_CXX_STANDARD is 23.
if(CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
  set(MCELL_CXX23 /std:c++latest)
else()
  set(MCELL_CXX23 -std=gnu++2b) # the C++23 spelling that GCC 11+ and Clang 13+ accept
endif()

# Shewchuk's exact predicates rely on error-free floating-point transformations.
# Fused multiply-add (floating-point contraction) breaks them and gives wrong
# signs, and it would change the last bits of the volume formula from one
# platform to another, so contraction is switched off for these files. Clang
# contracts by default where FMA is native (ARM64: macOS, Windows), and
# clang-cl does so even with /fp:precise; MSVC 2022 contracts only with
# /fp:contract or /fp:fast.
if(CMAKE_CXX_COMPILER_ID STREQUAL "MSVC")
  set(MCELL_NO_FP_CONTRACTION /fp:precise)
elseif(CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
  set(MCELL_NO_FP_CONTRACTION /clang:-ffp-contract=off)
else()
  set(MCELL_NO_FP_CONTRACTION -ffp-contract=off)
endif()
set_source_files_properties(${GEOMETRY_SOURCE_FILES} PROPERTIES COMPILE_OPTIONS
    "${MCELL_CXX23};${MCELL_NO_FP_CONTRACTION}")

# New MCell files that include MCell's C++17 headers are C++23 too. Through
# them they include glm, whose detail/type_half.inl uses a compound assignment
# to a volatile variable, deprecated since C++20; that warning is switched off
# for these files.
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  set(MCELL_CXX23_GLM -Wno-volatile)
elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
  set(MCELL_CXX23_GLM -Wno-deprecated-volatile)
else()
  set(MCELL_CXX23_GLM "")
endif()
set_source_files_properties(mesh_utils.cpp PROPERTIES COMPILE_OPTIONS
    "${MCELL_CXX23};${MCELL_CXX23_GLM}")

# The state file of a checkpoint, simulation_state.bin, and the files and
# folders of checkpoints; they include no MCell header but xxh64.hpp, so they
# need only the C++23 flag.
set_source_files_properties(checkpoint_state.cpp checkpoint_files.cpp PROPERTIES COMPILE_OPTIONS "${MCELL_CXX23}")

# The exported volume of a compartment, its volume times length_unit^3 minus
# the volumes of its children, is one multiply-subtract
# (BNGLExporter::set_compartment_volumes_and_areas). Contracted, as Clang does
# by default on ARM64, it is rounded once instead of twice, and the exported
# volumes would differ in the last bit between platforms (found on Apple
# silicon; x86-64 has no fused multiply-add without -mfma).
set_source_files_properties(bngl_exporter.cpp PROPERTIES COMPILE_OPTIONS
    "${MCELL_NO_FP_CONTRACTION}")

# add_more_tile_neighbors_to_list_fast (grid_utils.inl, used only through
# find_neighbor_tiles in this file) places the tiles of two walls along their
# shared edge from the edge's length (distance3, a sum of squares) and compares
# the positions exactly. Contracted, the last bit of that length can differ
# between platforms and change which tiles of the neighboring wall are searched
# for a reaction partner or a product's place, so simulations diverge (tests
# 2800 and 0820 failed on Apple silicon).
set_source_files_properties(diffuse_react_event.cpp PROPERTIES COMPILE_OPTIONS
    "${MCELL_NO_FP_CONTRACTION}")

add_library(mcell_geometry STATIC
    ${GEOMETRY_SOURCE_FILES}
)
add_library(MCell::geometry ALIAS mcell_geometry)
target_include_directories(mcell_geometry PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

# XXH64, the hash of the checksums of a checkpoint's files. It depends on
# nothing else in MCell, so xxh64_test can link it alone. C++23, as the other
# new files.
add_library(mcell_xxh64 STATIC
    xxh64.cpp
)
add_library(MCell::xxh64 ALIAS mcell_xxh64)
target_include_directories(mcell_xxh64 PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
set_source_files_properties(xxh64.cpp PROPERTIES COMPILE_OPTIONS "${MCELL_CXX23}")

add_library(${PROJECT_NAME} STATIC
    ${SRC4_SOURCE_FILES}
)
add_library(MCell::mcell4 ALIAS ${PROJECT_NAME})
target_link_libraries(${PROJECT_NAME} PUBLIC MCell::geometry MCell::xxh64)

# Usage requirements (PUBLIC dirs propagate to mcell / mcell4_so which link mcell4).
target_include_directories(${PROJECT_NAME} PUBLIC
    ${CMAKE_SOURCE_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}/../src
    ${CMAKE_CURRENT_SOURCE_DIR}/../include
    ${CMAKE_CURRENT_SOURCE_DIR}/../libmcell
    ${CMAKE_CURRENT_SOURCE_DIR}/../libs
    ${CMAKE_CURRENT_SOURCE_DIR}/../../libbng
    ${CMAKE_CURRENT_SOURCE_DIR}/../../nfsimCInterface/src)
target_include_directories(${PROJECT_NAME} PRIVATE
    ${CMAKE_BINARY_DIR}/deps)            # generated config.h / version.h
# Third-party bundled headers: SYSTEM, so they never shadow our own headers.
# (sparsehash ships its own config.h, which must NOT win over deps/config.h.)
target_include_directories(${PROJECT_NAME} SYSTEM PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/../../libbng/libs
    ${CMAKE_CURRENT_SOURCE_DIR}/../../libbng/libs/sparsehash/src)
target_include_directories(${PROJECT_NAME} SYSTEM PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/../libs/jsoncpp/include)
target_compile_features(${PROJECT_NAME} PUBLIC cxx_std_17)
