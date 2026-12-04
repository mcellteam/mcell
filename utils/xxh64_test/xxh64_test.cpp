/******************************************************************************
 *
 * Copyright (C) 2026 by
 * The Salk Institute for Biological Studies
 *
 * Use of this source code is governed by an MIT-style
 * license that can be found in the LICENSE file or at
 * https://opensource.org/licenses/MIT.
 *
******************************************************************************/

// Built as C++23 (see CMakeLists.txt next to this file).
//
// xxh64_test <data dir>
//
// Checks MCell's XXH64 (src4/xxh64.hpp) against xxHash's published test
// vectors, stored in <data dir>/xxh64_vectors.txt
// (mcell_tests/tests/utils_tests/xxh64), whose header names their source: the
// hashes, with seed 0 and with seed 2654435761, of the first 0 to 4160 bytes of
// xxHash's sanity buffer, which this program fills as xxHash does. Each hash is
// computed four ways: by xxh64() in one call, with null data for length 0; by
// Xxh64 with all bytes in one update(); byte by byte; and in parts of 1 to 37
// bytes in turn, with a digest() after each part, which must not change the
// result.
//
// It prints one line per difference and a summary, and exits with 0 when
// everything agrees, 1 otherwise. It reads only the file given.

#include "xxh64.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace fs = std::filesystem;
using MCell::Xxh64;
using MCell::xxh64;

namespace {

// the fill of xxHash's sanity buffer (tests/sanity_test_vectors_generator.c,
// fillTestBuffer)
constexpr std::uint64_t PRIME32 = 2654435761ULL;
constexpr std::uint64_t PRIME64 = 11400714785074694797ULL;

std::vector<unsigned char> sanity_buffer(const std::size_t size) {
  std::vector<unsigned char> buffer(size);
  std::uint64_t byte_gen = PRIME32;
  for (unsigned char& b: buffer) {
    b = static_cast<unsigned char>(byte_gen >> 56);
    byte_gen *= PRIME64;
  }
  return buffer;
}

struct TestVector {
  std::size_t length;
  std::uint64_t hash_seed_0;
  std::uint64_t hash_seed_prime32;
};

template<typename T>
T parse_number(const std::string_view text, const int base, const std::string& where) {
  T value{};
  const auto [end, ec] = std::from_chars(text.data(), text.data() + text.size(), value, base);
  if (ec != std::errc() || end != text.data() + text.size()) {
    throw std::runtime_error(where + ": '" + std::string(text) + "' is not a number");
  }
  return value;
}

// one line per length: the length, then both hashes in hexadecimal; lines
// starting with # are comments
std::vector<TestVector> read_vectors(const fs::path& path) {
  std::ifstream in(path);
  if (!in) {
    throw std::runtime_error("cannot open " + path.string());
  }
  std::vector<TestVector> vectors;
  std::string line;
  int line_number = 0;
  while (std::getline(in, line)) {
    line_number++;
    if (line.empty() || line[0] == '#') {
      continue;
    }
    const std::string where = path.filename().string() + ":" + std::to_string(line_number);
    std::array<std::string_view, 3> fields;
    std::string_view rest = line;
    for (std::string_view& field: fields) {
      const std::size_t start = rest.find_first_not_of(' ');
      if (start == std::string_view::npos) {
        throw std::runtime_error(where + ": expected three values");
      }
      rest.remove_prefix(start);
      const std::size_t end = std::min(rest.find(' '), rest.size());
      field = rest.substr(0, end);
      rest.remove_prefix(end);
    }
    if (rest.find_first_not_of(' ') != std::string_view::npos) {
      throw std::runtime_error(where + ": expected three values");
    }
    const TestVector v{
      parse_number<std::size_t>(fields[0], 10, where),
      parse_number<std::uint64_t>(fields[1], 16, where),
      parse_number<std::uint64_t>(fields[2], 16, where)};
    if (v.length != vectors.size()) {
      throw std::runtime_error(where + ": expected the length " + std::to_string(vectors.size()));
    }
    vectors.push_back(v);
  }
  return vectors;
}

// 16 hexadecimal digits in upper case, as in xxh64_vectors.txt
std::string hex(const std::uint64_t value) {
  std::array<char, 16> digits;
  digits.fill('0');
  std::array<char, 16> text;
  const auto [end, ec] = std::to_chars(text.data(), text.data() + text.size(), value, 16);
  const std::size_t n = static_cast<std::size_t>(end - text.data());
  std::transform(text.data(), end, digits.data() + digits.size() - n,
      [](const char c) { return c >= 'a' && c <= 'f' ? static_cast<char>(c - 'a' + 'A') : c; });
  return std::string(digits.data(), digits.size());
}

int n_checks = 0;
int n_failures = 0;

void check(const std::size_t length, const std::uint64_t seed, const char* how,
    const std::uint64_t result, const std::uint64_t expected) {
  n_checks++;
  if (result != expected) {
    n_failures++;
    std::cout << "FAIL: length " << length << ", seed " << seed << ", " << how << ": "
              << hex(result) << " instead of " << hex(expected) << '\n';
  }
}

void check_vector(const TestVector& v, const std::vector<unsigned char>& buffer) {
  const std::array<std::pair<std::uint64_t, std::uint64_t>, 2> seeds_and_hashes{{
    {0, v.hash_seed_0}, {PRIME32, v.hash_seed_prime32}}};

  for (const auto& [seed, expected]: seeds_and_hashes) {
    const unsigned char* data = v.length == 0 ? nullptr : buffer.data();
    check(v.length, seed, "xxh64()", xxh64(data, v.length, seed), expected);

    Xxh64 whole(seed);
    whole.update(data, v.length);
    check(v.length, seed, "one update()", whole.digest(), expected);

    Xxh64 bytes(seed);
    for (std::size_t i = 0; i < v.length; i++) {
      bytes.update(buffer.data() + i, 1);
    }
    check(v.length, seed, "byte by byte", bytes.digest(), expected);

    Xxh64 parts(seed);
    std::size_t pos = 0;
    std::size_t part = 1;
    while (pos < v.length) {
      const std::size_t n = std::min(part, v.length - pos);
      parts.update(buffer.data() + pos, n);
      static_cast<void>(parts.digest());
      pos += n;
      part = part % 37 + 1;
    }
    check(v.length, seed, "in parts, digest() between them", parts.digest(), expected);
  }
}

} // namespace


int main(int argc, char** argv) {
  if (argc != 2) {
    std::cerr << "usage: xxh64_test <data dir>\n";
    return 1;
  }
  try {
    const std::vector<TestVector> vectors = read_vectors(fs::path(argv[1]) / "xxh64_vectors.txt");
    if (vectors.empty()) {
      throw std::runtime_error("no test vectors found");
    }
    const std::vector<unsigned char> buffer = sanity_buffer(vectors.back().length);
    for (const TestVector& v: vectors) {
      check_vector(v, buffer);
    }
    std::cout << "xxh64_test: lengths 0 to " << vectors.back().length << ", 2 seeds, " << n_checks
              << " checks, " << n_failures << " failed\n";
  }
  catch (const std::exception& e) {
    std::cout << "FAIL: " << e.what() << '\n';
    return 1;
  }
  return n_failures == 0 ? 0 : 1;
}
