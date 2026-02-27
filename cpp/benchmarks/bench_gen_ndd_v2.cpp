#include "gen_ndd_v2.hpp"
#include "ndd_bench_instances.hpp"
#include "upauli.hpp"
#include "utils_bench.hpp"

#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <vector>

using nddgen::BenchInstance;
using nddgen::GenNddResult;
using nddgen::uint128_t;
using nddgen::Upauli128;
using std::chrono::duration;
using std::chrono::steady_clock;

namespace {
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
  // TODO: compute costs for the pairs and fill out.costs. For now we just
  // return
  return GenNddResult{};
}
GenNddResult run_gen_ndd_v2(const BenchInstance &inst) {
  nddgen::GenNddOptions options;
  options.time_budget = std::chrono::nanoseconds(static_cast<int64_t>(
      0.13e9 * inst.num_solutions * inst.n * 1.0 / (128 * 6)));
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
              << " #sols_found=" << total_sols_found
              << " total_time=" << std::fixed << std::setprecision(5)
              << total_time.count() << "s"
              << " time_overhead=" << time_overhead.count() * 1e6 << "us"
              << " total_costs_loss=" << total_costs_loss
              << " cap=" << total_costs_loss_cap << " profit="
              << total_costs_loss_cap - total_costs_loss - total_time_loss
              << "\n";
  }
}
