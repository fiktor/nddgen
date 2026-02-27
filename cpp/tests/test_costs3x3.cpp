#include "costs3x3.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <random>

using nddgen::costs3x3_idx;
using nddgen::kLabel3Pairs;
using nddgen::Label3;
using nddgen::sample_costs;

// Helper: the 5 condition flags for (l1, l2), matching the R8 spec.
static std::array<bool, 5> cond_flags(Label3 l1, Label3 l2) {
  return {l1 != Label3::I, l2 != Label3::I,
          (l1 == Label3::X) || (l2 == Label3::X),
          (l1 == Label3::Z) || (l2 == Label3::Z), l1 != l2};
}

TEST_CASE("costs3x3_idx covers 0..8 row-major") {
  CHECK(costs3x3_idx(Label3::I, Label3::I) == 0);
  CHECK(costs3x3_idx(Label3::I, Label3::X) == 1);
  CHECK(costs3x3_idx(Label3::I, Label3::Z) == 2);
  CHECK(costs3x3_idx(Label3::X, Label3::I) == 3);
  CHECK(costs3x3_idx(Label3::X, Label3::X) == 4);
  CHECK(costs3x3_idx(Label3::X, Label3::Z) == 5);
  CHECK(costs3x3_idx(Label3::Z, Label3::I) == 6);
  CHECK(costs3x3_idx(Label3::Z, Label3::X) == 7);
  CHECK(costs3x3_idx(Label3::Z, Label3::Z) == 8);
}

TEST_CASE("kLabel3Pairs matches costs3x3_idx") {
  for (int i = 0; i < 9; ++i) {
    const auto [l1, l2] = kLabel3Pairs[static_cast<std::size_t>(i)];
    CHECK(costs3x3_idx(l1, l2) == i);
  }
}

TEST_CASE("sample_costs is deterministic for a fixed seed") {
  std::mt19937_64 rng1(42);
  std::mt19937_64 rng2(42);
  const auto c1 = sample_costs(rng1);
  const auto c2 = sample_costs(rng2);
  for (int i = 0; i < 9; ++i) {
    CAPTURE(i);
    // Exact bitwise equality (same seed, same sequence).
    CHECK(c1[static_cast<std::size_t>(i)] ==
          c2[static_cast<std::size_t>(i)]);
  }
}

// Run N samples and verify hard R8 constraints on every single one.
TEST_CASE("R8 hard constraints hold for every sample") {
  constexpr int N = 10'000;
  std::mt19937_64 rng(12345);

  for (int trial = 0; trial < N; ++trial) {
    CAPTURE(trial);
    const auto c = sample_costs(rng);

    // Count entries > 1 and entries == 1.
    int gt1 = 0;
    int eq1 = 0;
    bool has_high = false;

    // Check which conditions are satisfied by zero-cost entries.
    std::array<bool, 5> cond_satisfied{};

    for (int i = 0; i < 9; ++i) {
      const double v = c[static_cast<std::size_t>(i)];

      if (v > 1.0) {
        ++gt1;
        has_high = true;
        // High values must be +inf or 10.
        CHECK((std::isinf(v) || v == 10.0));
      }
      if (v == 1.0)
        ++eq1;

      if (v == 0.0) {
        const auto [l1, l2] = kLabel3Pairs[static_cast<std::size_t>(i)];
        const auto f = cond_flags(l1, l2);
        for (std::size_t k = 0; k < 5; ++k)
          cond_satisfied[k] = cond_satisfied[k] || f[k];
      }

      // Non-high entries must be in [0, 1].
      if (v <= 1.0) {
        CHECK(v >= 0.0);
        CHECK(v <= 1.0);
      }
    }

    // At most one entry > 1.
    CHECK(gt1 <= 1);

    // At least one entry == 1.
    CHECK(eq1 >= 1);

    // All 5 conditions satisfied by zero-cost entries.
    for (std::size_t k = 0; k < 5; ++k) {
      CAPTURE(k);
      CHECK(cond_satisfied[k]);
    }

    // In the 96% bucket (has_high), exactly one entry > 1.
    if (has_high) {
      CHECK(gt1 == 1);
    } else {
      CHECK(gt1 == 0);
    }
  }
}

// Statistical distribution bucket test (sanity check, not exact p-values).
TEST_CASE("Distribution buckets approximate expected frequencies") {
  constexpr int N = 100'000;
  std::mt19937_64 rng(99999);

  int count_ii_inf = 0;  // c_II = +inf  (expect ~60%)
  int count_ii_10 = 0;   // c_II = 10    (expect ~20%)
  int count_other = 0;   // other entry high (expect ~16%)
  int count_no_high = 0; // no entry > 1 (expect ~4%)

  for (int i = 0; i < N; ++i) {
    const auto c = sample_costs(rng);

    // Find the high entry (if any).
    int high_idx = -1;
    for (int j = 0; j < 9; ++j) {
      if (c[static_cast<std::size_t>(j)] > 1.0) {
        high_idx = j;
        break;
      }
    }

    if (high_idx < 0) {
      ++count_no_high;
    } else if (high_idx == 0 && std::isinf(c[0])) {
      ++count_ii_inf;
    } else if (high_idx == 0 && c[0] == 10.0) {
      ++count_ii_10;
    } else {
      ++count_other;
    }
  }

  // Allow generous tolerance: within [expected - 3%, expected + 3%].
  const double tol = 0.03;
  const double f_ii_inf = static_cast<double>(count_ii_inf) / N;
  const double f_ii_10 = static_cast<double>(count_ii_10) / N;
  const double f_other = static_cast<double>(count_other) / N;
  const double f_no_high = static_cast<double>(count_no_high) / N;

  CAPTURE(f_ii_inf, f_ii_10, f_other, f_no_high);

  CHECK(f_ii_inf > 0.60 - tol);
  CHECK(f_ii_inf < 0.60 + tol);

  CHECK(f_ii_10 > 0.20 - tol);
  CHECK(f_ii_10 < 0.20 + tol);

  CHECK(f_other > 0.16 - tol);
  CHECK(f_other < 0.16 + tol);

  CHECK(f_no_high > 0.04 - tol);
  CHECK(f_no_high < 0.04 + tol);
}
