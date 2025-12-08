#include "gf2_system.hpp"

#include <catch2/catch_test_macros.hpp>

using nddgen::GF2System;
using nddgen::uint128_t;

TEST_CASE("GF2System simple and inconsistent equations") {
  const auto bit = [](int i) { return uint128_t{1} << i; };
  {
    GF2System sys(3);
    // x0 = 1, x1 + x2 = 0
    REQUIRE(sys.maybe_add_equation(bit(0), true));
    REQUIRE(sys.maybe_add_equation(bit(1) | bit(2), false));
    const auto sols = sys.get_solutions();
    REQUIRE(sols.size() == 2); // 1D affine
    const uint128_t t0 = sols[0];
    const uint128_t t1 = sols[1];
    // Check that x0 = 1 in all solutions.
    CHECK((t0 & bit(0)) == bit(0));
    CHECK((t1 & bit(0)) == uint128_t{0});

    // Two solutions differ by adding 1 to both x1 and x2:
    CHECK(t1 == uint128_t{6});
  }

  {
    GF2System sys(5);
    // equations; some are inconsistent/redundant
    CHECK(sys.maybe_add_equation(bit(0) ^ bit(1), true));       // x0 + x1 = 1
    CHECK(sys.maybe_add_equation(bit(0) ^ bit(2), true));       // x0 + x2 = 1
    CHECK_FALSE(sys.maybe_add_equation(bit(1) ^ bit(2), true)); // inconsistent
    CHECK(sys.maybe_add_equation(bit(1) ^ bit(3), true));       // x1 + x3 = 1
    CHECK(sys.maybe_add_equation(bit(3) ^ bit(0), false));      // redundant
    CHECK(sys.maybe_add_equation(bit(3) ^ bit(4), true));       // x3 + x4 = 1
    CHECK_FALSE(sys.maybe_add_equation(bit(4) ^ bit(1), true)); // inconsistent

    const auto sols = sys.get_solutions();
    REQUIRE(sols.size() == 2); // 1D affine subspace
    const uint128_t t0 = sols[0];
    const uint128_t t1 = sols[1];

    const uint128_t p1 = bit(0) ^ bit(3);          // (1,0,0,1,0)
    const uint128_t p2 = bit(1) ^ bit(2) ^ bit(4); // (0,1,1,0,1)
    const uint128_t q1 = t0;
    const uint128_t q2 = t0 ^ t1;
    // compare unordered
    CHECK(((q1 == p1 && q2 == p2) || (q1 == p2 && q2 == p1)));
  }
}
