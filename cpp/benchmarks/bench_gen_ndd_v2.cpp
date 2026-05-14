#include "gen_ndd_v2.hpp"
#include "ndd_bench_instances.hpp"
#include "upauli.hpp"
#include "utils_bench.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <unordered_set>
#include <vector>

using nddgen::BenchInstance;
using nddgen::GenNddResult;
using nddgen::uint128_t;
using nddgen::Upauli128;
using std::chrono::duration;
using std::chrono::steady_clock;

namespace {

// Check Y-free: no coordinate with (x,z)=(1,1)
bool is_y_free(const Upauli128 &u) { return (u.x & u.z) == 0; }

// Pauli letter at position j: I=0, X=1, Z=2.
// Precondition: u must be Y-free at position j.
int pauli_letter_at(const Upauli128 &u, int j) {
  bool xb = (bool)((u.x >> j) & 1);
  bool zb = (bool)((u.z >> j) & 1);
  if (xb)
    return 1; // X
  if (zb)
    return 2; // Z
  return 0;   // I
}

// Evaluate cost of a single (u1, u2) pair.
// Returns +inf if any per-qubit cost is infinite.
// Precondition: both u1, u2 must be Y-free.
double eval_pair_cost(const Upauli128 &u1, const Upauli128 &u2,
                      const std::array<double, 9> &c, int n) {
  double sum = 0.0;
  for (int j = 0; j < n; ++j) {
    int a = pauli_letter_at(u1, j);
    int b = pauli_letter_at(u2, j);
    double w = c[a * 3 + b];
    if (!std::isfinite(w))
      return std::numeric_limits<double>::infinity();
    sum += w;
  }
  return sum;
}

// Hash for (u1, u2) pairs used for deduplication.
struct PairHash {
  size_t operator()(const std::pair<int, int> &) const = delete;
  size_t operator()(const std::pair<Upauli128, Upauli128> &p) const {
    auto h64 = [](uint128_t v) -> size_t {
      uint64_t lo = static_cast<uint64_t>(v);
      uint64_t hi = static_cast<uint64_t>(v >> 64);
      return lo * 0x9E3779B97F4A7C15ULL ^ hi * 0x517CC1B727220A95ULL;
    };
    size_t h = h64(p.first.x);
    h ^= h64(p.first.z) + 0x9E3779B9 + (h << 6) + (h >> 2);
    h ^= h64(p.second.x) + 0x9E3779B9 + (h << 6) + (h >> 2);
    h ^= h64(p.second.z) + 0x9E3779B9 + (h << 6) + (h >> 2);
    return h;
  }
};
struct PairEqual {
  bool operator()(const std::pair<Upauli128, Upauli128> &a,
                  const std::pair<Upauli128, Upauli128> &b) const {
    return a.first == b.first && a.second == b.second;
  }
};

// Compute costs for all pairs in res, validating and deduplicating.
// Returns one cost per pair (aligned with res.pairs/2).
// Invalid or duplicate pairs get +infinity.
//
// A pair (u1, u2) is invalid if:
//   - u1 or u2 is not Y-free,
//   - u1 == u2,
//   - u1 or u2 does not commute with stabilizers vs[0..n-k-1], or
//   - the cost is +infinity (a forbidden label pattern occurs).
// A pair is a duplicate if the same (u1, u2) appeared earlier in the list.
std::vector<double> compute_costs(const BenchInstance &inst,
                                  const GenNddResult &res) {
  const int n = inst.n;
  const int k = inst.k;
  const int num_pairs = static_cast<int>(res.pairs.size()) / 2;
  const auto &costs = inst.costs;
  const Upauli128 *vs = inst.symp_basis.data(); // vs[0..n-1]

  constexpr double INF = std::numeric_limits<double>::infinity();
  std::vector<double> result(num_pairs, INF);

  std::unordered_set<std::pair<Upauli128, Upauli128>, PairHash, PairEqual> seen;
  seen.reserve(num_pairs);

  for (int i = 0; i < num_pairs; ++i) {
    const Upauli128 &u1 = res.pairs[2 * i];
    const Upauli128 &u2 = res.pairs[2 * i + 1];

    // Check Y-free
    if (!is_y_free(u1) || !is_y_free(u2))
      continue;

    // Check u1 != u2
    if (u1 == u2)
      continue;

    // Check commutation with stabilizers vs[0..n-k-1]
    bool commutes = true;
    for (int j = 0; j < n - k; ++j) {
      if (nddgen::omega(u1, vs[j]) != 0 || nddgen::omega(u2, vs[j]) != 0) {
        commutes = false;
        break;
      }
    }
    if (!commutes)
      continue;

    // Compute cost
    double c = eval_pair_cost(u1, u2, costs, n);
    if (!std::isfinite(c))
      continue;

    // Check for duplicate
    auto key = std::make_pair(u1, u2);
    if (!seen.insert(key).second)
      continue;

    result[i] = c;
  }
  return result;
}

// Computes cost part of the loss
double compute_costs_loss(const BenchInstance &inst, const GenNddResult &res) {
  const int num_sols_requested = inst.num_solutions;
  std::vector<double> costs = res.costs; // copy
  std::ranges::sort(costs);
  const int num_sols_found = static_cast<int>(costs.size());
  const int num_sols = std::min(num_sols_requested, num_sols_found);
  const double cost_cap = inst.n * 1.0 / (128 * 6);
  double loss = cost_cap * (num_sols_requested - num_sols);
  for (int i = 0; i < num_sols; ++i) {
    loss += std::min(costs[i] * 1.0 / (128 * 6), cost_cap);
  }
  return loss;
}

GenNddResult run_noop(const BenchInstance &inst) { return GenNddResult{}; }
GenNddResult run_gen_ndd_slow(const BenchInstance &inst) {
  GenNddResult out;
  std::mt19937_64 rng(inst.seed);
  gen_ndd_slow(inst.n, inst.symp_basis.data(), inst.symp_basis.data() + inst.n,
               inst.num_solutions, rng, out.pairs);
  out.costs = compute_costs(inst, out);
  return out;
}
GenNddResult run_gen_ndd_v2(const BenchInstance &inst) {
  nddgen::GenNddV2Options options;
  options.time_budget = std::chrono::nanoseconds(static_cast<int64_t>(
      0.120e9 * inst.num_solutions * inst.n * 1.0 / (128 * 6)));
  return nddgen::gen_ndd_v2(inst.n, inst.k, /*vs=*/inst.symp_basis.data(),
                            /*ws=*/inst.symp_basis.data() + inst.n,
                            /*u12_consts=*/inst.costs,
                            /*must_anticommute=*/inst.must_anticommute,
                            /*max_sols=*/inst.num_solutions, options);
}
constexpr std::array<std::string_view, 3> algo_names = {"noop", "gen_ndd_slow",
                                                        "gen_ndd_v2"};
GenNddResult run_algo(const BenchInstance &inst, int algo_idx) {
  switch (algo_idx) {
  case 0:
    return run_noop(inst);
  case 1:
    return run_gen_ndd_slow(inst);
  case 2:
    return run_gen_ndd_v2(inst);
  default:
    throw std::invalid_argument("Invalid algo_idx");
  }
}
} // namespace

int main() {
  const auto t0 = steady_clock::now();
  std::vector<nddgen::BenchInstance> instances = nddgen::make_instances(1);
  const auto t1 = steady_clock::now();
  std::cout << "Generated " << instances.size() << " instances in "
            << duration<double, std::micro>(t1 - t0).count() << "us\n";
  for (int algo_idx = 0; algo_idx < static_cast<int>(algo_names.size());
       ++algo_idx) {
    const auto t1 = steady_clock::now();
    const std::string_view algo_name = algo_names[algo_idx];
    duration<double> total_time = duration<double>::zero();
    double total_costs_loss = 0.0;
    double total_costs_loss_cap = 0.0;
    int total_sols_requested = 0;
    int total_sols_found = 0;
    for (const auto &inst : instances) {
      const auto t2 = steady_clock::now();
      const GenNddResult res = run_algo(inst, algo_idx);
      const auto t3 = steady_clock::now();
      total_time += t3 - t2;
      total_costs_loss += compute_costs_loss(inst, res);
      total_costs_loss_cap += (inst.n * 1.0 / (128 * 6)) * inst.num_solutions;
      total_sols_requested += inst.num_solutions;
      // Do not count unsolicited solutions
      total_sols_found +=
          std::min(inst.num_solutions, static_cast<int>(res.costs.size()));
    }
    const auto t4 = steady_clock::now();
    duration<double> time_overhead = (t4 - t1) - total_time;
    double total_time_loss = total_time.count();
    std::cout << std::setw(12) << algo_name
              << ": #instances=" << instances.size()
              << " #sols_requested=" << total_sols_requested
              << " #sols_found=" << std::setw(3) << total_sols_found
              << " total_time=" << std::fixed << std::setprecision(3)
              << std::setw(6) << total_time.count() << "s"
              << " time_overhead=" << std::fixed << std::setprecision(0)
              << std::setw(3) << time_overhead.count() * 1e6 << "us"
              << " total_costs_loss=" << std::fixed << std::setprecision(3)
              << total_costs_loss << " cap="
              << total_costs_loss_cap
              // Profit is how much lower our loss is compared to doing nothing
              // instantly.
              << " profit="
              << total_costs_loss_cap - total_costs_loss - total_time_loss
              << "\n";
  }
}
