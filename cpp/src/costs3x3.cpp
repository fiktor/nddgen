#include "costs3x3.hpp"

#include <algorithm>
#include <cassert>
#include <limits>
#include <vector>

namespace nddgen {
namespace {

// The 5 condition flags for a given (l1, l2) pair:
//   0: l1 != I
//   1: l2 != I
//   2: l1 == X or l2 == X
//   3: l1 == Z or l2 == Z
//   4: l1 != l2
std::array<bool, 5> cond_flags(Label3 l1, Label3 l2) {
  return {l1 != Label3::I, l2 != Label3::I,
          (l1 == Label3::X) || (l2 == Label3::X),
          (l1 == Label3::Z) || (l2 == Label3::Z), l1 != l2};
}

int choose_from(const std::vector<int> &cand, std::mt19937_64 &rng) {
  assert(!cand.empty());
  std::uniform_int_distribution<std::size_t> d(0, cand.size() - 1);
  return cand[d(rng)];
}

} // namespace

std::array<double, 9> sample_costs(std::mt19937_64 &rng) {
  constexpr double kHard10 = 10.0;
  const double kInf = std::numeric_limits<double>::infinity();

  std::uniform_real_distribution<double> u01(0.0, 1.0);

  // --- Choose the unique "high cost" (or none) ---
  // 60%: c_II = +inf
  // 20%: c_II = 10
  // 16%: one of the other 8 entries is +inf or 10 (50/50)
  //  4%: no entry > 1
  int high_idx = -1;
  double high_val = 0.0;

  const double u = u01(rng);
  if (u < 0.60) {
    high_idx = costs3x3_idx(Label3::I, Label3::I);
    high_val = kInf;
  } else if (u < 0.80) {
    high_idx = costs3x3_idx(Label3::I, Label3::I);
    high_val = kHard10;
  } else if (u < 0.96) {
    std::uniform_int_distribution<int> pick_other(1, 8); // exclude II (index 0)
    high_idx = pick_other(rng);
    high_val = (u01(rng) < 0.5) ? kInf : kHard10;
  }
  const bool has_high = (high_idx >= 0);

  // --- Base draw for all entries in [0,1], with small atoms at {0,1} ---
  constexpr double p_atom0 = 0.02;
  constexpr double p_atom1 = 0.02;

  std::array<double, 9> c{};
  for (double &x : c) {
    const double r = u01(rng);
    if (r < p_atom0)
      x = 0.0;
    else if (r < p_atom0 + p_atom1)
      x = 1.0;
    else
      x = u01(rng); // [0,1)
  }

  // For each condition, ensure at least one (l1,l2) has c=0 and satisfies it:
  std::vector<int> forced_zero;
  forced_zero.reserve(8);

  std::array<bool, 5> satisfied{}; // per-condition coverage by forced zeros

  auto add_zero = [&](int i) {
    if (std::find(forced_zero.begin(), forced_zero.end(), i) !=
        forced_zero.end())
      return;
    forced_zero.push_back(i);
    const auto [l1, l2] = kLabel3Pairs[static_cast<std::size_t>(i)];
    const auto f = cond_flags(l1, l2);
    for (std::size_t k = 0; k < 5; ++k)
      satisfied[k] = satisfied[k] || f[k];
  };

  std::array<int, 5> order{0, 1, 2, 3, 4};
  std::shuffle(order.begin(), order.end(), rng);

  for (int cond : order) {
    if (satisfied[static_cast<std::size_t>(cond)])
      continue;

    std::vector<int> cand;
    cand.reserve(9);
    for (int i = 0; i < 9; ++i) {
      if (i == high_idx)
        continue; // will be 10/+inf, cannot be 0
      const auto [l1, l2] = kLabel3Pairs[static_cast<std::size_t>(i)];
      const auto f = cond_flags(l1, l2);
      if (f[static_cast<std::size_t>(cond)])
        cand.push_back(i);
    }
    add_zero(choose_from(cand, rng));
  }

  for (int i : forced_zero)
    c[static_cast<std::size_t>(i)] = 0.0;

  // --- Enforce: at least one entry equals 1 (not high, not forced-zero) ---
  std::vector<int> one_cand;
  one_cand.reserve(9);
  for (int i = 0; i < 9; ++i) {
    if (i == high_idx)
      continue;
    if (std::find(forced_zero.begin(), forced_zero.end(), i) !=
        forced_zero.end())
      continue;
    one_cand.push_back(i);
  }
  assert(!one_cand.empty());
  const int one_idx = choose_from(one_cand, rng);
  c[static_cast<std::size_t>(one_idx)] = 1.0;

  // --- Optional extra forced zeros ---
  std::bernoulli_distribution add_more_zero(0.25);
  while (add_more_zero(rng)) {
    std::vector<int> extra_cand;
    extra_cand.reserve(9);
    for (int i = 0; i < 9; ++i) {
      if (i == high_idx || i == one_idx)
        continue;
      if (std::find(forced_zero.begin(), forced_zero.end(), i) !=
          forced_zero.end())
        continue;
      extra_cand.push_back(i);
    }
    if (extra_cand.empty())
      break;
    const int z = choose_from(extra_cand, rng);
    forced_zero.push_back(z);
    c[static_cast<std::size_t>(z)] = 0.0;
  }

  // --- Apply the "high cost" override last ---
  if (has_high) {
    c[static_cast<std::size_t>(high_idx)] = high_val;
  }

#ifndef NDEBUG
  // Sanity checks
  int gt1 = 0;
  int eq1 = 0;
  std::array<bool, 5> seen{};
  for (int i = 0; i < 9; ++i) {
    const double v = c[static_cast<std::size_t>(i)];
    if (v > 1.0)
      ++gt1;
    if (v == 1.0)
      ++eq1;

    if (v == 0.0) {
      const auto [l1, l2] = kLabel3Pairs[static_cast<std::size_t>(i)];
      const auto f = cond_flags(l1, l2);
      for (std::size_t k = 0; k < 5; ++k)
        seen[k] = seen[k] || f[k];
    }

    if (i != high_idx) {
      assert(v >= 0.0 && v <= 1.0);
    }
  }
  assert(eq1 >= 1);
  for (bool b : seen)
    assert(b);
  assert(gt1 == (has_high ? 1 : 0));
#endif

  return c;
}

} // namespace nddgen
