#pragma once

#include <array>
#include <cstdint>
#include <vector>

#include "upauli.hpp"

namespace nddgen {

struct BenchInstance {
  int id;
  int n;
  int k;
  int num_solutions;
  bool must_anticommute;
  std::array<double, 9> costs;
  std::vector<Upauli128> symp_basis;
  uint64_t seed;
};

/// Generate exactly 100 benchmark instances satisfying the following:
///
/// 1. 4 instances with n=4; 4 instances with n+k=129.
/// 2. 92 instances with n>=5, n+k<=128, unique (n,k) pairs.
/// 3. 1 <= k < n, n+k <= 129 always.
/// 4. Exactly 80 instances with k=1; 20 with k>=2.
/// 5. Exactly 80 instances with num_solutions=6; 20 with uniform [1,12].
/// 6. ~50% must_anticommute=true, ~50% false.
/// 7. Sorted by non-decreasing (n+k, k).
///
/// Each instance's costs and symplectic basis are generated deterministically
/// from seed = master_seed + id (where id is the 0-based sorted index).
///
/// Deterministic for a given master_seed.
std::vector<BenchInstance> make_instances(uint64_t master_seed);

} // namespace nddgen
