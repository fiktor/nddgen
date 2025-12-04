#include "upauli.hpp"
#include "utils_bench.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>

using namespace std::chrono;
using nddgen::BenchStats;
using nddgen::uint128_t;
using nddgen::Upauli128;

namespace {
Upauli128 permute_bits(const Upauli128 &p, const std::array<int, 128> &perm) {
  Upauli128 out{};
  for (int j = 0; j < 128; ++j) {
    if ((p.x >> j) & uint128_t{1}) {
      out.x |= uint128_t{1} << perm[static_cast<std::size_t>(j)];
    }
    if ((p.z >> j) & uint128_t{1}) {
      out.z |= uint128_t{1} << perm[static_cast<std::size_t>(j)];
    }
  }
  return out;
}

std::vector<uint8_t> build_f_mapping() {
  // Map 0..63 to subsets of {0..6} of size up to 3 represented as 7-bit masks.
  std::vector<uint8_t> res;
  res.reserve(64);
  for (int mask = 0; mask < 128; ++mask) {
    if (std::popcount(static_cast<unsigned>(mask)) <= 3) {
      res.push_back(static_cast<uint8_t>(mask));
    }
  }
  return res; // size 64
}

void build_structured_basis(std::vector<Upauli128> &vs,
                            std::vector<Upauli128> &ws) {
  vs.assign(128, {});
  ws.assign(128, {});

  const auto mapping = build_f_mapping();

  for (int j = 0; j < 64; ++j) {
    const uint8_t subset = mapping[static_cast<std::size_t>(j)];
    for (int i = 0; i < 128; ++i) {
      const uint8_t i_mask = static_cast<uint8_t>(i & 0x7fu);
      const bool is_superset = (i_mask & subset) == subset;
      const bool is_subset = (i_mask | subset) == subset;

      if (is_superset) {
        vs[j].x |= uint128_t{1} << i;
        vs[64 + j].z |= uint128_t{1} << i;
      }
      if (is_subset) {
        ws[j].z |= uint128_t{1} << i;
        ws[64 + j].x |= uint128_t{1} << i;
      }
    }
  }
}

void apply_random_permutations(std::vector<Upauli128> &vs,
                               std::vector<Upauli128> &ws,
                               std::mt19937_64 &rng) {
  // bit permutation
  std::array<int, 128> bit_perm{};
  for (int i = 0; i < 128; ++i) {
    bit_perm[static_cast<std::size_t>(i)] = i;
  }
  std::shuffle(bit_perm.begin(), bit_perm.end(), rng);

  for (auto &p : vs) {
    p = permute_bits(p, bit_perm);
  }
  for (auto &p : ws) {
    p = permute_bits(p, bit_perm);
  }

  // pair permutation
  std::vector<int> pair_perm(128);
  std::iota(pair_perm.begin(), pair_perm.end(), 0);
  std::shuffle(pair_perm.begin(), pair_perm.end(), rng);

  std::vector<Upauli128> vs_perm(128), ws_perm(128);
  for (int i = 0; i < 128; ++i) {
    const int dst = pair_perm[static_cast<std::size_t>(i)];
    vs_perm[static_cast<std::size_t>(i)] = vs[static_cast<std::size_t>(dst)];
    ws_perm[static_cast<std::size_t>(i)] = ws[static_cast<std::size_t>(dst)];
  }
  vs.swap(vs_perm);
  ws.swap(ws_perm);
}

bool verify_solution(int n, const std::vector<Upauli128> &vs,
                     const std::vector<Upauli128> &ws,
                     const std::vector<Upauli128> &out) {
  if (out.size() < 2 || out.size() % 2 != 0) {
    return false;
  }
  const uint128_t mask = nddgen::uint128_mask(n);
  const auto y_free = [](const Upauli128 &u) { return (u.x & u.z) == 0; };

  for (const auto &u : out) {
    if (!y_free(u)) {
      return false;
    }
    for (int i = 0; i < n - 1; ++i) {
      if (nddgen::omega(u, vs[static_cast<std::size_t>(i)]) != 0) {
        return false;
      }
    }
  }
  const Upauli128 &u1 = out[0];
  const Upauli128 &u2 = out[1];
  const uint128_t coverage = ((u1.x | u1.z) | (u2.x | u2.z)) & mask;
  return coverage == mask && !(u1 == u2);
}

BenchStats bench_random_inputs(int trials, std::mt19937_64 &rng) {
  std::vector<double> timings_us;
  timings_us.reserve(trials);

  for (int t = 0; t < trials; ++t) {
    auto basis = nddgen::gen_symplectic_basis(128, rng);
    std::vector<Upauli128> v_part(basis.begin(), basis.begin() + 128);
    std::vector<Upauli128> w_part(basis.begin() + 128, basis.end());
    std::vector<Upauli128> out;

    const int max_attempts = 8;
    bool success = false;
    for (int attempt = 0; attempt < max_attempts; ++attempt) {
      const auto start = steady_clock::now();
      const bool ok = nddgen::gen_ndd_slow(128, basis.data(),
                                           basis.data() + 128, 1, rng, out);
      const auto end = steady_clock::now();
      if (ok && verify_solution(128, v_part, w_part, out)) {
        timings_us.push_back(duration<double, std::micro>(end - start).count());
        success = true;
        break;
      }
    }
    if (!success) {
      std::cerr << "Verification failed for random input run " << t << "\n";
      std::exit(1);
    }
  }
  return nddgen::compute_bench_stats(timings_us);
}

BenchStats bench_structured_inputs(int trials, std::mt19937_64 &rng) {
  std::vector<double> timings_us;
  timings_us.reserve(trials);

  for (int t = 0; t < trials; ++t) {
    std::vector<Upauli128> vs, ws;
    build_structured_basis(vs, ws);
    apply_random_permutations(vs, ws, rng);

    std::vector<Upauli128> out;
    const int max_attempts = 16;
    bool success = false;
    for (int attempt = 0; attempt < max_attempts; ++attempt) {
      if (attempt > 0) {
        apply_random_permutations(vs, ws, rng);
      }
      const auto start = steady_clock::now();
      const bool ok =
          nddgen::gen_ndd_slow(128, vs.data(), ws.data(), 1, rng, out);
      const auto end = steady_clock::now();
      if (ok && verify_solution(128, vs, ws, out)) {
        timings_us.push_back(duration<double, std::micro>(end - start).count());
        success = true;
        break;
      }
    }
    if (!success) {
      std::cerr << "Verification failed for structured input run " << t << "\n";
      std::exit(1);
    }
  }
  return nddgen::compute_bench_stats(timings_us);
}

} // namespace

int main() {
  constexpr int trials = 100;
  std::mt19937_64 rng(1234);

  BenchStats random_stats = bench_random_inputs(trials, rng);
  BenchStats structured_stats = bench_structured_inputs(trials, rng);
  std::cout << "gen_ndd_slow random basis (n=128, runs=100)\n";
  nddgen::print_stats(random_stats);
  std::cout << "gen_ndd_slow structured basis (n=128, runs=100)\n";
  nddgen::print_stats(structured_stats);
  return 0;
}
