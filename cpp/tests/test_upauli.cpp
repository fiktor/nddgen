#include "upauli.hpp"

#include <cassert>
#include <string>
#include <vector>

using nddgen::make_uint128;
using nddgen::pauli_string_to_upauli;
using nddgen::split_uint128;
using nddgen::Upauli128;
using nddgen::upauli_to_pauli_string;

int main() {
  {
    const std::string s = "IXYZ";
    const Upauli128 p = pauli_string_to_upauli(s);
    const auto [x_high, x_low] = split_uint128(p.x);
    const auto [z_high, z_low] = split_uint128(p.z);
    assert(x_high == 0);
    assert(z_high == 0);
    // Bits are listed in the same order in binary notation
    // and in the string (from left to right):
    assert(x_low == 0b0110); // Y and X set.
    assert(z_low == 0b0011); // Y and Z set.
    const std::string recovered = upauli_to_pauli_string(p, s.size());
    assert(recovered == s);
  }

  {
    std::vector<std::string> strings = {"XXXX", "ZZZZ", "YYYY"};
    auto packed = nddgen::pauli_strings_to_upauli(strings);
    assert(packed.size() == strings.size());
    for (std::size_t i = 0; i < strings.size(); ++i) {
      assert(upauli_to_pauli_string(packed[i], 4) == strings[i]);
    }
  }

  {
    // High bits are also supported.
    Upauli128 p{};
    p.x = make_uint128(1, 0);
    std::string s = upauli_to_pauli_string(p, 65);
    assert(s.size() == 65);
    // Highest bit corresponds to s[0].
    assert(s[0] == 'X');
    assert(s.back() == 'I');
  }

  return 0;
}
