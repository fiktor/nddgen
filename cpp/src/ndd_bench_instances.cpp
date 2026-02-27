#include "ndd_bench_instances.hpp"
#include "costs3x3.hpp"

#include <algorithm>
#include <cassert>
#include <random>
#include <ranges>
#include <set>
#include <utility>
#include <vector>

namespace nddgen {

namespace {
// k >= 2 distribution
int generate_k2(std::mt19937_64 &rng, int kmax) {
  if (kmax <= 2) {
    assert(kmax == 2);
    return 2;
  }
  // Use geometric distribution for k >= 2.
  const int m = kmax - 2; // t = k-2 in [0, m]

  for (;;) {
    int t = 0;

    // Count trailing zeros in an effectively infinite random bitstream
    // (64-bit blocks; x==0 means 64 zeros, continue).
    for (;;) {
      uint64_t x = rng();
      int z = std::countr_zero(x); // returns 64 when x==0
      t += z;

      if (z < 64) {
        break; // encountered a 1-bit
      }
      if (t > m) {
        break; // already beyond truncation => reject early
      }
    }

    if (t <= m) {
      return 2 + t; // accept
    }
    // else reject and resample (happens with prob 2^{-(m+1)} <= 1/4)
  }
}
} // namespace

std::vector<BenchInstance> make_instances(uint64_t master_seed) {
  // Master RNG for structural decisions (n,k allocation, etc.)
  std::mt19937_64 rng(master_seed);

  // We'll collect (n, k) pairs for all 100 instances.
  std::vector<std::pair<int, int>> nk_pairs;
  nk_pairs.reserve(100);

  // ---- Assign (n, k) pairs ----

  // Allocation across buckets:
  //   n=4 bucket (4):          3 with k=1,  1 with k=2
  //   n+k=129 bucket (4):      3 with k=1,  1 with k>=2
  //   4<n,n+k<129 bucket (92): 74 with k=1, 18 with k>=2
  //   Total:                   80 k=1,      20 k>=2

  // --- n=4 bucket (4 instances) ---
  {
    for (int i = 0; i < 3; ++i) {
      nk_pairs.emplace_back(4, 1);
    }
    nk_pairs.emplace_back(4, 2);
  }

  // --- n+k=129 bucket (4 instances) ---
  // k=1 means n=128. k>=2 means n in [65, 127].
  {
    // 3 instances with (128, 1)
    for (int i = 0; i < 3; ++i) {
      nk_pairs.emplace_back(128, 1);
    }
    // 1 instance with k >= 2, n + k = 129;
    int k = generate_k2(rng, 32);
    nk_pairs.emplace_back(129 - k, k);
  }

  // --- k=1, 5 <= n <= 127 bucket (74 instances) ---
  {
    std::vector<int> pool_k1(128 - 5);
    std::iota(pool_k1.begin(), pool_k1.end(), 5);
    std::ranges::shuffle(pool_k1, rng);
    assert(pool_k1.size() >= 74);
    for (int i = 0; i < 74; ++i) {
      nk_pairs.emplace_back(pool_k1[static_cast<std::size_t>(i)], 1);
    }
  }

  // --- k >= 2, 5 <= n, n+k <= 128 bucket (18 instances) ---
  {
    // Avoid collisions by resampling if needed:
    std::set<std::pair<int, int>> used_nk;
    int remaining = 18;
    // Each attempt succeeds with prob > 1/2,
    // max_attempts bound should never be reached.
    for (int max_attempts = 2048; remaining > 0 && max_attempts > 0;
         --max_attempts) {
      int k = generate_k2(rng, 32);
      // n < 2k is unrealistic for practical QECCs:
      int nmin = std::max(5, 2 * k);
      int n = std::uniform_int_distribution<int>(nmin, 128 - k)(rng);
      bool is_unique = used_nk.emplace(n, k).second;
      if (is_unique) {
        nk_pairs.emplace_back(n, k);
        --remaining;
      }
    }
    assert(remaining == 0 &&
           "Failed to generate enough unique (n,k) pairs for k>=2 bucket");
  }

  assert(nk_pairs.size() == 100);

  // 80 get num_solutions=6, 20 get uniform [1,12].
  std::vector<int> num_solutions_vec(100);
  for (int i = 0; i < 80; ++i) {
    num_solutions_vec[static_cast<std::size_t>(i)] = 6;
  }
  for (int i = 80; i < 100; ++i) {
    num_solutions_vec[static_cast<std::size_t>(i)] =
        std::uniform_int_distribution<int>(1, 12)(rng);
  }
  std::ranges::shuffle(num_solutions_vec, rng);

  // Assign must_anticommute
  // 50 true, 50 false.
  std::vector<bool> anticommute_vec(100);
  {
    for (int i = 0; i < 50; ++i) {
      anticommute_vec[static_cast<std::size_t>(i)] = true;
    }
    for (int i = 50; i < 100; ++i) {
      anticommute_vec[static_cast<std::size_t>(i)] = false;
    }
    std::ranges::shuffle(anticommute_vec, rng);
  }

  // Build instances and sort
  std::vector<BenchInstance> instances(100);
  for (int i = 0; i < 100; ++i) {
    auto &inst = instances[static_cast<std::size_t>(i)];
    inst.id = 0; // will be assigned after sorting
    inst.n = nk_pairs[static_cast<std::size_t>(i)].first;
    inst.k = nk_pairs[static_cast<std::size_t>(i)].second;
    inst.num_solutions = num_solutions_vec[static_cast<std::size_t>(i)];
    inst.must_anticommute = anticommute_vec[static_cast<std::size_t>(i)];
    inst.seed = 0; // will be assigned after sorting
  }

  // Sort by non-decreasing (n+k, k)
  std::sort(instances.begin(), instances.end(),
            [](const BenchInstance &a, const BenchInstance &b) {
              int sa = a.n + a.k, sb = b.n + b.k;
              if (sa != sb)
                return sa < sb;
              return a.k < b.k;
            });

  // Assign IDs, seeds, and generate per-instance data
  for (int i = 0; i < 100; ++i) {
    auto &inst = instances[static_cast<std::size_t>(i)];
    inst.id = i;
    inst.seed = master_seed + static_cast<uint64_t>(i);

    std::mt19937_64 inst_rng(inst.seed);
    inst.costs = sample_costs(inst_rng);
    inst.symp_basis = gen_symplectic_basis(inst.n, inst_rng);
  }

  return instances;
}

} // namespace nddgen
