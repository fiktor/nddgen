#include "ndd_bench_instances.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <set>
#include <utility>

using nddgen::BenchInstance;
using nddgen::make_instances;

// Helper: generate instances with a fixed seed for all tests.
static const std::vector<BenchInstance> &get_instances() {
  static const auto insts = make_instances(42);
  return insts;
}

TEST_CASE("Exactly 100 instances") {
  const auto &insts = get_instances();
  CHECK(insts.size() == 100);
}

TEST_CASE("IDs are 0..99") {
  const auto &insts = get_instances();
  for (int i = 0; i < 100; ++i) {
    CAPTURE(i);
    CHECK(insts[static_cast<std::size_t>(i)].id == i);
  }
}

TEST_CASE("R4.3: 1 <= k < n, n+k <= 129 for all instances") {
  const auto &insts = get_instances();
  for (const auto &inst : insts) {
    CAPTURE(inst.id, inst.n, inst.k);
    CHECK(inst.k >= 1);
    CHECK(inst.k < inst.n);
    CHECK(inst.n + inst.k <= 129);
  }
}

TEST_CASE("R4.1: 4 instances with n=4") {
  const auto &insts = get_instances();
  int count = 0;
  for (const auto &inst : insts) {
    if (inst.n == 4)
      ++count;
  }
  CHECK(count == 4);
}

TEST_CASE("R4.1: 4 instances with n+k=129") {
  const auto &insts = get_instances();
  int count = 0;
  for (const auto &inst : insts) {
    if (inst.n + inst.k == 129)
      ++count;
  }
  CHECK(count == 4);
}

TEST_CASE("R4.2: 92 instances with n>=5, n+k<=128") {
  const auto &insts = get_instances();
  int count = 0;
  for (const auto &inst : insts) {
    if (inst.n != 4 && inst.n + inst.k != 129) {
      CAPTURE(inst.id, inst.n, inst.k);
      CHECK(inst.n >= 5);
      CHECK(inst.n + inst.k <= 128);
      ++count;
    }
  }
  CHECK(count == 92);
}

TEST_CASE("R4.2: unique (n,k) pairs among 92 R4.2 instances") {
  const auto &insts = get_instances();
  std::set<std::pair<int, int>> seen;
  for (const auto &inst : insts) {
    // Only check uniqueness for R4.2 instances
    if (inst.n != 4 && inst.n + inst.k != 129) {
      auto [it, inserted] = seen.emplace(inst.n, inst.k);
      CAPTURE(inst.id, inst.n, inst.k);
      CHECK(inserted);
    }
  }
}

TEST_CASE("R6: exactly 80 instances with k=1, 20 with k>=2") {
  const auto &insts = get_instances();
  int k1_count = 0;
  int k2_count = 0;
  for (const auto &inst : insts) {
    if (inst.k == 1)
      ++k1_count;
    else
      ++k2_count;
  }
  CHECK(k1_count == 80);
  CHECK(k2_count == 20);
}

TEST_CASE("R7: at least 80 instances with num_solutions=6, all in [1,12]") {
  const auto &insts = get_instances();
  int ns6_count = 0;
  for (const auto &inst : insts) {
    if (inst.num_solutions == 6)
      ++ns6_count;

    // All num_solutions must be in [1, 12]
    CAPTURE(inst.id, inst.num_solutions);
    CHECK(inst.num_solutions >= 1);
    CHECK(inst.num_solutions <= 12);
  }
  // 80 are explicitly set to 6; some of the 20 random draws from [1,12]
  // may also be 6, so count >= 80.
  CHECK(ns6_count >= 80);
  // But not all 100 (that would be extremely unlikely with 20 random draws)
  CHECK(ns6_count < 100);
}

TEST_CASE("must_anticommute: exactly 50 true, 50 false") {
  const auto &insts = get_instances();
  int true_count = 0;
  int false_count = 0;
  for (const auto &inst : insts) {
    if (inst.must_anticommute)
      ++true_count;
    else
      ++false_count;
  }
  CHECK(true_count == 50);
  CHECK(false_count == 50);
}

TEST_CASE("R1: sorted by non-decreasing (n+k, k)") {
  const auto &insts = get_instances();
  for (std::size_t i = 1; i < insts.size(); ++i) {
    const auto &prev = insts[i - 1];
    const auto &curr = insts[i];
    int s_prev = prev.n + prev.k;
    int s_curr = curr.n + curr.k;
    CAPTURE(prev.id, prev.n, prev.k, curr.id, curr.n, curr.k);
    CHECK((s_prev < s_curr || (s_prev == s_curr && prev.k <= curr.k)));
  }
}

TEST_CASE("Seeds are master_seed + id") {
  constexpr uint64_t master_seed = 42;
  const auto &insts = get_instances();
  for (const auto &inst : insts) {
    CAPTURE(inst.id);
    CHECK(inst.seed == master_seed + static_cast<uint64_t>(inst.id));
  }
}

TEST_CASE("symp_basis has size 2*n for each instance") {
  const auto &insts = get_instances();
  for (const auto &inst : insts) {
    CAPTURE(inst.id, inst.n);
    CHECK(inst.symp_basis.size() == static_cast<std::size_t>(2 * inst.n));
  }
}

TEST_CASE("Deterministic: same master_seed produces identical output") {
  const auto insts1 = make_instances(42);
  const auto insts2 = make_instances(42);
  REQUIRE(insts1.size() == insts2.size());
  for (std::size_t i = 0; i < insts1.size(); ++i) {
    CAPTURE(i);
    CHECK(insts1[i].id == insts2[i].id);
    CHECK(insts1[i].n == insts2[i].n);
    CHECK(insts1[i].k == insts2[i].k);
    CHECK(insts1[i].num_solutions == insts2[i].num_solutions);
    CHECK(insts1[i].must_anticommute == insts2[i].must_anticommute);
    CHECK(insts1[i].seed == insts2[i].seed);
    REQUIRE(insts1[i].symp_basis.size() == insts2[i].symp_basis.size());
    for (std::size_t j = 0; j < insts1[i].symp_basis.size(); ++j) {
      CHECK(insts1[i].symp_basis[j] == insts2[i].symp_basis[j]);
    }
    for (int j = 0; j < 9; ++j) {
      CHECK(insts1[i].costs[static_cast<std::size_t>(j)] ==
            insts2[i].costs[static_cast<std::size_t>(j)]);
    }
  }
}

TEST_CASE("Different master_seed produces different output") {
  const auto insts1 = make_instances(42);
  const auto insts2 = make_instances(123);
  // At minimum, the (n,k) assignments should differ.
  bool any_differ = false;
  for (std::size_t i = 0; i < 100; ++i) {
    if (insts1[i].n != insts2[i].n || insts1[i].k != insts2[i].k) {
      any_differ = true;
      break;
    }
  }
  CHECK(any_differ);
}
