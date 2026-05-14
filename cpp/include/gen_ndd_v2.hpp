#pragma once

#include <array>
#include <chrono>
#include <cstdint>
#include <vector>

#include "upauli.hpp"

namespace nddgen {

struct GenNddV2Options {
  // Hard stop. Typical: 200-1000 for k=1, smaller for large k.
  int max_u1_trials = 400;

  // Per u1 candidate, how many randomized u2 systems to try.
  int max_u2_trials_per_u1 = 80;

  // Keep at most this many u1 candidates per u1-trial.
  int keep_u1_per_trial = 6;

  // Enumerate exactly if affine dimension <= enum_dim_limit, else
  // random-sample.
  int enum_dim_limit = 20;

  // Random samples if dimension too large for enumeration.
  int max_random_samples = 6000;

  // Randomly flip preferred per-qubit orientation with this probability.
  double orient_flip_prob = 0.1;

  // Time budget (anytime behavior).
  std::chrono::nanoseconds time_budget = std::chrono::milliseconds(800);

  uint64_t seed = 0xC0FFEE1234ULL;
};

struct GenNddResult {
  // Flattened as [u1_0, u2_0, u1_1, u2_1, ...]
  std::vector<Upauli128> pairs;
  std::vector<double> costs; // aligned with pairs/2
  bool proven_optimal = false;
  int u1_trials_run = 0;
  int u2_trials_run = 0;
};

/**
 * gen_ndd_v2:
 *   Heuristic-anytime generator of min-cost (or near-minimal-cost) Y-free pairs
 *   of logical ops (u1,u2) with optional anticommutation constraint.
 *
 * Inputs:
 *   - n: number of physical qubits, 1 <= n <= 128
 *   - k: constraint parameter, 1 <= k < n, and n+k <= 129
 *   - vs, ws: arrays of length n providing a symplectic basis {v_j,w_j}.
 *     The algorithm uses generators g0..g_{n-1}=v0..v_{n-1}, and
 *     g_n..g_{n+k-1}=w_{n-k}..w_{n-1}. Nontrivial logical operators are linear
 *     combinations of these generators with at least one of the coefficients of
 *     g_{n-k}..g_{n+k-1} nonzero. Linear combinations of $v_0..v_{n-k-1}$
 *     are stabilizers.
 *   - u12_costs: 9 costs for (u1(j),u2(j)) in {I,X,Z}^2 with index (a*3+b),
 *     where a,b: 0=I, 1=X, 2=Z. (Order: II, IX, IZ, XI, XX, XZ, ZI, ZX, ZZ).
 *     Any entry may be +inf to forbid a local pattern.
 *   - must_anticommute: if true, enforce omega(u1,u2)=1.
 *   - max_sols: return up to this many distinct pairs.
 *   - opt: hyperparameters/time budget.
 *
 * Output:
 *   - GenNddResult:
 *       * pairs: flattened [u1_0,u2_0,u1_1,u2_1,...]
 *       * costs: corresponding costs
 *       * proven_optimal: true only if we achieve the trivial global lower
 *         bound Σ_j min_{a,b} c_{ab} (a sufficient condition for optimality,
 *         not necessary).
 *
 * Behavior/Guarantees:
 *   - Always returns Y-free pairs (by construction).
 *   - Each u_l satisfies C2 unless must_anticommute=true and the system proves
 *     it implicitly; implementation still filters for C2 to be safe.
 *   - Anytime: within the time budget it searches many "Y-free orientations";
 *     increasing budgets improves solution quality.
 */
GenNddResult gen_ndd_v2(int n, int k, const Upauli128 *vs, const Upauli128 *ws,
                        const std::array<double, 9> &u12_costs,
                        bool must_anticommute, int max_sols,
                        const GenNddV2Options &opt = {});

} // namespace nddgen
