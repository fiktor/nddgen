#include "utils_bench.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <vector>

namespace nddgen {
BenchStats compute_bench_stats(const std::vector<double> &data) {
  constexpr double NaN = std::numeric_limits<double>::quiet_NaN();
  BenchStats s{};
  if (data.empty()) {
    s.mean = s.min = s.max = s.median = s.stddev = s.sem = NaN;
    return s;
  }
  auto n = data.size();
  if (n == 1) {
    s.stddev = s.sem = NaN;
    s.mean = s.min = s.max = s.median = data[0];
    return s;
  }
  std::vector<double> xs(data); // work on a copy

  // ---- mean, stddev, min, max in one pass (Welford) ----
  double mean = 0.0;
  double M2 = 0.0; // sum((x - mean)^2)
  s.min = s.max = xs[0];

  std::size_t k = 0;
  for (double x : xs) {
    ++k;
    const double delta = x - mean;
    mean += delta / static_cast<double>(k);
    const double delta2 = x - mean;
    M2 += delta * delta2;

    s.min = std::min(x, s.min);
    s.max = std::max(x, s.max);
  }
  s.mean = mean;
  s.stddev = std::sqrt(M2 / static_cast<double>(n - 1));
  s.sem = s.stddev / std::sqrt(static_cast<double>(n));

  // ---- median via nth_element on a copy ----
  auto mid_it = xs.begin() + n / 2;
  std::nth_element(xs.begin(), mid_it, xs.end());

  if (n % 2 == 0) {
    // lower median: max of the lower half [begin, mid_it)
    auto lower_mid_it = std::max_element(xs.begin(), mid_it);
    s.median = (*lower_mid_it + *mid_it) * 0.5;
  } else {
    s.median = *mid_it;
  }

  return s;
}

void print_stats(const BenchStats &s) {
  std::cout << std::fixed << std::setprecision(3);
  std::cout << " range(us): [" << s.min << ", " << s.max << "]\n";
  std::cout << "  mean(us): " << s.mean << " ± " << 2 * s.sem << "\n";
  std::cout << "median(us): " << s.median << "\n\n";
}

} // namespace nddgen
