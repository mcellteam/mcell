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

// Built as C++23 (see src4/CMakeLists.txt).
//
// The steps of the XXH64 section of xxHash's doc/xxhash_spec.md: four
// accumulators take the input in stripes of 32 bytes (steps 1 and 2) and are
// merged into one (step 3); the input length is added (step 4); the bytes after
// the last stripe are mixed in by 8, 4 and 1 bytes (step 5); a final mix
// spreads every input bit (step 6). An input shorter than 32 bytes has no
// stripes and starts from seed + PRIME64_5. Lanes are read little-endian on
// every platform.

#include "xxh64.hpp"

#include <algorithm>
#include <bit>
#include <cstring>

namespace MCell {

namespace {

constexpr std::uint64_t PRIME64_1 = 0x9E3779B185EBCA87ULL;
constexpr std::uint64_t PRIME64_2 = 0xC2B2AE3D27D4EB4FULL;
constexpr std::uint64_t PRIME64_3 = 0x165667B19E3779F9ULL;
constexpr std::uint64_t PRIME64_4 = 0x85EBCA77C2B2AE63ULL;
constexpr std::uint64_t PRIME64_5 = 0x27D4EB2F165667C5ULL;

constexpr std::size_t STRIPE_SIZE = 32;

template<typename T>
T read_little_endian(const unsigned char* p) {
  T value;
  std::memcpy(&value, p, sizeof(T));
  if constexpr (std::endian::native == std::endian::big) {
    value = std::byteswap(value);
  }
  return value;
}

std::uint64_t xxh64_round(std::uint64_t acc, const std::uint64_t lane) {
  acc += lane * PRIME64_2;
  acc = std::rotl(acc, 31);
  return acc * PRIME64_1;
}

std::uint64_t merge_accumulator(std::uint64_t acc, const std::uint64_t acc_n) {
  acc ^= xxh64_round(0, acc_n);
  acc *= PRIME64_1;
  return acc + PRIME64_4;
}

void consume_stripe(std::uint64_t* acc, const unsigned char* stripe) {
  for (int i = 0; i < 4; i++) {
    acc[i] = xxh64_round(acc[i], read_little_endian<std::uint64_t>(stripe + 8 * i));
  }
}

} // namespace


Xxh64::Xxh64(const std::uint64_t seed_)
  : seed(seed_), total_size(0),
    acc{seed_ + PRIME64_1 + PRIME64_2, seed_ + PRIME64_2, seed_, seed_ - PRIME64_1},
    buffer{}, buffered(0) {
}


void Xxh64::update(const void* data, std::size_t size) {
  if (size == 0) {
    return;
  }
  const unsigned char* p = static_cast<const unsigned char*>(data);
  total_size += size;

  // complete the stripe that an earlier call started
  if (buffered > 0) {
    const std::size_t n = std::min(size, STRIPE_SIZE - buffered);
    std::memcpy(buffer + buffered, p, n);
    buffered += n;
    p += n;
    size -= n;
    if (buffered < STRIPE_SIZE) {
      return;
    }
    consume_stripe(acc, buffer);
    buffered = 0;
  }

  while (size >= STRIPE_SIZE) {
    consume_stripe(acc, p);
    p += STRIPE_SIZE;
    size -= STRIPE_SIZE;
  }

  if (size > 0) {
    std::memcpy(buffer, p, size);
    buffered = size;
  }
}


std::uint64_t Xxh64::digest() const {
  std::uint64_t h;
  if (total_size >= STRIPE_SIZE) {
    h = std::rotl(acc[0], 1) + std::rotl(acc[1], 7) + std::rotl(acc[2], 12) + std::rotl(acc[3], 18);
    for (int i = 0; i < 4; i++) {
      h = merge_accumulator(h, acc[i]);
    }
  }
  else {
    h = seed + PRIME64_5;
  }
  h += total_size;

  // the bytes after the last stripe, all of them when there was no stripe
  const unsigned char* p = buffer;
  std::size_t rest = buffered;
  while (rest >= 8) {
    h ^= xxh64_round(0, read_little_endian<std::uint64_t>(p));
    h = std::rotl(h, 27) * PRIME64_1 + PRIME64_4;
    p += 8;
    rest -= 8;
  }
  if (rest >= 4) {
    h ^= static_cast<std::uint64_t>(read_little_endian<std::uint32_t>(p)) * PRIME64_1;
    h = std::rotl(h, 23) * PRIME64_2 + PRIME64_3;
    p += 4;
    rest -= 4;
  }
  while (rest > 0) {
    h ^= static_cast<std::uint64_t>(*p) * PRIME64_5;
    h = std::rotl(h, 11) * PRIME64_1;
    p++;
    rest--;
  }

  h ^= h >> 33;
  h *= PRIME64_2;
  h ^= h >> 29;
  h *= PRIME64_3;
  h ^= h >> 32;
  return h;
}


std::uint64_t xxh64(const void* data, const std::size_t size, const std::uint64_t seed) {
  Xxh64 hash(seed);
  hash.update(data, size);
  return hash.digest();
}

} // namespace MCell
