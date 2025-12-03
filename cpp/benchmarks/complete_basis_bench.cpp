#include "upauli.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <vector>

using namespace std::chrono;
using nddgen::uint128_t;

int main() {
  constexpr int n = 128;
  constexpr int k = 127;
  constexpr int trials = 1000;

  std::vector<nddgen::Upauli128> base;
  base.reserve(k);
  for (int i = 0; i < k; ++i) {
    const int bit_index = n - i - 1;
    base.emplace_back(uint128_t(1) << (bit_index - 64), 0);
  }

  std::vector<double> timings_us;
  timings_us.reserve(trials);
  for (int t = 0; t < trials; ++t) {
    auto work = base;
    const auto start = steady_clock::now();
    nddgen::complete_symplectic_basis(n, work, false);
    const auto end = steady_clock::now();
    timings_us.push_back(duration<double, std::micro>(end - start).count());
  }

  const auto [min_it, max_it] =
      std::minmax_element(timings_us.begin(), timings_us.end());
  const double mean =
      std::accumulate(timings_us.begin(), timings_us.end(), 0.0) /
      timings_us.size();

  std::vector<double> sorted = timings_us;
  std::sort(sorted.begin(), sorted.end());
  const double median =
      0.5 * (sorted[sorted.size() / 2 - 1] + sorted[sorted.size() / 2]);

  double var_acc = 0.0;
  for (double t : timings_us) {
    const double diff = t - mean;
    var_acc += diff * diff;
  }
  const double variance = var_acc / timings_us.size();
  const double stddev = std::sqrt(variance);
  const double sem = stddev / std::sqrt(static_cast<double>(timings_us.size()));

  std::cout << std::fixed << std::setprecision(3);
  std::cout << "complete_symplectic_basis benchmark (n=128, k=127, "
               "trials=1000)\n";
  std::cout << "min(us): " << *min_it << "\n";
  std::cout << "max(us): " << *max_it << "\n";
  std::cout << "mean(us): " << mean << "\n";
  std::cout << "median(us): " << median << "\n";
  std::cout << "std(us): " << stddev << "\n";
  std::cout << "sem(us): " << sem << "\n";

  return 0;
}
