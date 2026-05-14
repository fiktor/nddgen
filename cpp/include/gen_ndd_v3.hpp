#pragma once

#include <array>
#include <chrono>
#include <cstdint>
#include <vector>

#include "gen_ndd_v2.hpp"
#include "upauli.hpp"

struct GenNddV3Options {
  // Max iters in the outer loop (over values of u1).
  int max_iters = 400;

  // Randomly flip preferred per-qubit orientation with this probability.
  double orient_flip_prob = 0.1;

  // Time budget (anytime behavior).
  std::chrono::nanoseconds time_budget = std::chrono::milliseconds(800);

  uint64_t seed = 0xC0FFEE1234ULL;
};

/// gen_ndd_v3
/// Similar API as gen_ndd_v2, but a different algorithm.
GenNddResult gen_ndd_v3(int n, int k, const Upauli128 *vs, const Upauli128 *ws,
                        const std::array<double, 9> &u12_costs,
                        bool must_anticommute, int max_sols,
                        const GenNddV3Options &opt);
