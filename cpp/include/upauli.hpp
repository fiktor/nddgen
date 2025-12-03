#pragma once

#include <bit>
#include <cstddef>
#include <cstdint>
#include <random>
#include <string>
#include <utility>
#include <vector>

namespace nddgen {

using uint128_t = unsigned __int128;

struct Upauli128 {
  uint128_t x{}; // n-bit vector
  uint128_t z{}; // n-bit vector

  void add(const Upauli128 &o) {
    x ^= o.x;
    z ^= o.z;
  }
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

inline int omega(const Upauli128 &a, const Upauli128 &b) {
  const auto pair = (a.x & b.z) ^ (a.z & b.x);
  const auto [high, low] = split_uint128(pair);
  return (std::popcount(low) + std::popcount(high)) & 1;
}

// Complete an isotropic partial basis to a full symplectic basis in-place.
// `partial_basis` must have size k <= n; on return it has size 2n where the
// first n entries are v_0..v_{n-1} and the remaining are w_0..w_{n-1}.
void complete_symplectic_basis(int n, std::vector<Upauli128> &partial_basis,
                               bool check = true);

// Generate a random symplectic basis (v_0..v_{n-1}, w_0..w_{n-1}).
std::vector<Upauli128> gen_symplectic_basis(int n, std::mt19937_64 &rng);

} // namespace nddgen
