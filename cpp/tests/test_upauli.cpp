#include "upauli.hpp"

#include <catch2/catch_test_macros.hpp>

#include <string>
#include <vector>

using nddgen::Upauli128;
using nddgen::make_uint128;
using nddgen::pauli_string_to_upauli;
using nddgen::split_uint128;
using nddgen::upauli_to_pauli_string;

TEST_CASE("Single pauli string round-trip") {
  const std::string s = "IXYZ";
  const Upauli128 p = pauli_string_to_upauli(s);
  const auto [x_high, x_low] = split_uint128(p.x);
  const auto [z_high, z_low] = split_uint128(p.z);
  REQUIRE(x_high == 0);
  REQUIRE(z_high == 0);
  // Bits are listed in the same order when read left to right
  // in the string "IXYZ" and in the binary notation 0b0110.
  // That means that their indices are reversed: s[0] corresponds
  // to (x_low >> 3) & 1 and (z_low >> 3) & 1.
  CHECK(x_low == 0b0110); // Y and X set.
  CHECK(z_low == 0b0011); // Y and Z set.
  const std::string recovered = upauli_to_pauli_string(p, s.size());
  REQUIRE(recovered == s);
}

TEST_CASE("Multiple pauli strings round-trip") {
  std::vector<std::string> strings = {"XXXX", "ZZZZ", "YYYY"};
  auto packed = nddgen::pauli_strings_to_upauli(strings);
  REQUIRE(packed.size() == strings.size());
  for (std::size_t i = 0; i < strings.size(); ++i) {
    CHECK(upauli_to_pauli_string(packed[i], 4) == strings[i]);
  }
}

TEST_CASE("Supports high bits") {
  Upauli128 p{};
  p.x = make_uint128(1, 0); // bit 64 set.
  std::string s = upauli_to_pauli_string(p, 65);
  REQUIRE(s.size() == 65);
  // Highest bit corresponds to s[0].
  CHECK(s[0] == 'X');
  CHECK(s.back() == 'I');
}
