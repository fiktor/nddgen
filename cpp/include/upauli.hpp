#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace nddgen {

using uint128_t = unsigned __int128;

struct Upauli128 {
  uint128_t x{};
  uint128_t z{};
};

// Convert a single Pauli string (characters I, X, Y, Z) into its binary
// representation. The bit j of x/z encodes s[n - j - 1].
Upauli128 pauli_string_to_upauli(const std::string &s);

// Convert multiple Pauli strings into compact form.
std::vector<Upauli128>
pauli_strings_to_upauli(const std::vector<std::string> &strings);

// Convert a single compact Pauli back to string form given the string length n.
std::string upauli_to_pauli_string(const Upauli128 &p, std::size_t n);

// Convert multiple compact Paulis back to strings given the string length n.
std::vector<std::string>
upauli_to_pauli_strings(const std::vector<Upauli128> &p, std::size_t n);

// Returns {high64, low64}
std::pair<std::uint64_t, std::uint64_t> split_uint128(uint128_t value);

uint128_t make_uint128(std::uint64_t high64, std::uint64_t low64);

} // namespace nddgen
