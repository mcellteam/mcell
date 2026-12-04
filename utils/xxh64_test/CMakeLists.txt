cmake_minimum_required(VERSION 3.25...4.3)

project(xxh64_test CXX)

# Checks MCell's XXH64 (src4/xxh64.hpp) against xxHash's published test vectors,
# stored in mcell_tests/tests/utils_tests/xxh64; the test set xxh64 of
# mcell_tests/test_configs/external.toml runs it. It needs only the xxh64
# library.
add_executable(${PROJECT_NAME}
  xxh64_test.cpp
)

# New code is C++23 while MCell is built as C++17 (MCELL_CXX_STANDARD); as in
# src4/CMakeLists.txt, the flag is set on the source file so that it comes after
# the project-wide -std option.
if(CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
  set(XXH64_TEST_CXX23 /std:c++latest)
else()
  set(XXH64_TEST_CXX23 -std=gnu++2b)
endif()
set_source_files_properties(xxh64_test.cpp PROPERTIES COMPILE_OPTIONS "${XXH64_TEST_CXX23}")

target_link_libraries(${PROJECT_NAME}
    PRIVATE MCell::xxh64
)
