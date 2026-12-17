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

#ifndef SRC4_XXH64_HPP_
#define SRC4_XXH64_HPP_

// XXH64, the 64-bit hash of xxHash (https://github.com/Cyan4973/xxHash),
// written from its specification, doc/xxhash_spec.md of that repository. MCell
// uses it for the checksums of the files of a checkpoint. utils/xxh64_test
// checks it against xxHash's published test vectors, stored in
// mcell_tests/tests/utils_tests/xxh64.
//
// The hash of a sequence of bytes doesn't depend on how the bytes are split
// into parts, so a file can be hashed while it is written or read in chunks.

#include <cstddef>
#include <cstdint>

namespace MCell {

/// computes the XXH64 hash of a sequence of bytes added in parts
class Xxh64 {
public:
  /// starts a hash with this seed, of no bytes yet
  explicit Xxh64(std::uint64_t seed_ = 0);

  /// adds 'size' bytes at 'data'; 'data' may be null when 'size' is 0
  void update(const void* data, std::size_t size);

  /// the hash of all bytes added so far; more bytes can be added afterwards
  std::uint64_t digest() const;

private:
  std::uint64_t seed;
  std::uint64_t total_size;
  std::uint64_t acc[4];          // the accumulators of the 32-byte stripes
  unsigned char buffer[32];      // the bytes of the stripe not yet complete
  std::size_t buffered;          // how many there are, fewer than 32
};

/// the hash of 'size' bytes at 'data'
std::uint64_t xxh64(const void* data, std::size_t size, std::uint64_t seed = 0);

} // namespace MCell

#endif // SRC4_XXH64_HPP_
