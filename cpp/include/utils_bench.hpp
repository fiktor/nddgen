#include <vector>

namespace nddgen {
struct BenchStats {
  double min{};
  double max{};
  double mean{};
  double median{};
  double stddev{};
  double sem{};
};

// Compute stats from data.
BenchStats compute_bench_stats(const std::vector<double> &data);
void print_stats(const BenchStats &s);

} // namespace nddgen
