#pragma once

#include <cstdint>

namespace nddgen {

using uint128_t = unsigned __int128;

// Mask with lower $n$ bits set.
inline uint128_t uint128_mask(int n) {
  if (n == 128) {
    return ~uint128_t{0};
  }
  return (uint128_t{1} << n) - 1;
}

} // namespace nddgen
