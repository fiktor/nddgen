#pragma once

#include <bit>
#include <cstddef>
#include <cstdint>
#include <random>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "common.hpp"

namespace nddgen {

struct alignas(32) Upauli128 {
  uint128_t x{}; // n-bit vector
  uint128_t z{}; // n-bit vector

  Upauli128 &operator^=(const Upauli128 &o) {
    x ^= o.x;
    z ^= o.z;
    return *this;
  }
  Upauli128 operator^(const Upauli128 &o) const {
    return Upauli128(x ^ o.x, z ^ o.z);
  }

  int weight() const { return std::popcount(x | z); }

  // Apply transform that maps operator `c` into Y (used to enforce avoidance).
  inline void apply_ctoY_transform(char c) {
    switch (c) {
    case 'X':
      z ^= x;
      break;
    case 'x': {
      const uint128_t tmp = z ^ x;
      z = x;
      x = tmp;
      break;
    }
    case 'Z':
      x ^= z;
      break;
    case 'z': {
      const uint128_t tmp = x ^ z;
      x = z;
      z = tmp;
      break;
    }
    case 'y':
      std::swap(x, z);
      break;
    default: // 'Y' or unsupported -> identity
      break;
    }
  }

  // Inverse of apply_ctoY_transform: map Y back to requested operator `c`.
  inline void apply_Ytoc_transform(char c) {
    switch (c) {
    case 'X':
      z ^= x;
      break;
    case 'x': {
      const uint128_t tmp = z ^ x;
      x = z;
      z = tmp;
      break;
    }
    case 'Z':
      x ^= z;
      break;
    case 'z': {
      const uint128_t tmp = x ^ z;
      z = x;
      x = tmp;
      break;
    }
    case 'y':
      std::swap(x, z);
      break;
    default: // 'Y' or unsupported -> identity
      break;
    }
  }
};

inline bool operator==(const Upauli128 &a, const Upauli128 &b) {
  return a.x == b.x && a.z == b.z;
}

// Convert a single Pauli string (characters I, X, Y, Z) into its binary
// representation. The bit j of x/z encodes s[n - j - 1].
Upauli128 pauli_string_to_upauli(const std::string &s);

// Convert multiple Pauli strings into compact form.
std::vector<Upauli128>
pauli_strings_to_upauli(const std::vector<std::string> &strings);

// Convert a single compact Pauli back to string form given string length n.
std::string upauli_to_pauli_string(const Upauli128 &p, std::size_t n);

// Convert multiple compact Paulis back to strings given the string length n.
std::vector<std::string>
upauli_to_pauli_strings(const std::vector<Upauli128> &p, std::size_t n);

// Returns {high64, low64}
std::pair<std::uint64_t, std::uint64_t> split_uint128(uint128_t value);

uint128_t make_uint128(std::uint64_t high64, std::uint64_t low64);

inline int omega(const Upauli128 &a, const Upauli128 &b) {
  return std::popcount((a.x & b.z) ^ (a.z & b.x)) & 1;
}

// Complete an isotropic partial basis to a full symplectic basis in-place.
// `partial_basis` must have size k <= n; on return it has size 2n where the
// first n entries are v_0..v_{n-1} and the remaining are w_0..w_{n-1}.
void complete_symplectic_basis(int n, std::vector<Upauli128> &partial_basis,
                               bool check = true);

// Generate a random symplectic basis (v_0..v_{n-1}, w_0..w_{n-1}).
std::vector<Upauli128> gen_symplectic_basis(int n, std::mt19937_64 &rng);

// Mask with lower $n$ bits set.

// Finds Y-free pairs $(u_1, u_2)$ in S⟂ achieving full bit coverage.
//
// Definitions:
// * $V = \mathbb{F}_4^n$, $\mathbb{F}_4 = \{0, 1, a, 1+a\}$.
// * Symplecitc basis $\{v_i, w_i\}_{i=0}^{n-1}$ satisfies
//     + $\omega(v_i, v_j) = \omega(w_i, w_j) = 0$,
//     + $\omega(v_i, w_j) = \delta_{ij}$.
// * $\mathcal{S} = \span(v_0, \dots, v_{n-2})$,
// * $\mathcal{S}^{\perp} = \span(\mathcal{S}, v_{n-1}, w_{n-1})$,
// * $u \in V$ is Y-free if all its components are in $\{0, 1, a\}$.
// * Coverage of $U \subset V$ is the set of indices $j$ for which there is
//   $u \in U$ with $u_j \neq 0$. Coverage is full if it is $\{0, \dots, n-1\}$.
//
// Args:
//   n - dimension of $V = \mathbb{F}_4^n$.
//   vs, ws - symplectic basis in $\mathbb{F}_4^n$ (each half contains $n$
//   elements) num_solutions - desired number of solutions rng - pseudo-random
//   number generator out - resulting solutions are
//       (out[0], out[1]), (out[2], out[3]), ...
//       The number of pairs is not guaranteed to be equal to num_solutions.
bool gen_ndd_slow(int n, const Upauli128 *vs, const Upauli128 *ws,
                  int num_solutions, std::mt19937_64 &rng,
                  std::vector<Upauli128> &out);

// Find weight-1 logical operators (commuting with given stabilizers).
// Returns (rx, ry, rz) masks with bits set where X/Y/Z single-qubit operators
// commute with all stabilizers. Bits outside n are zeroed.
std::tuple<uint128_t, uint128_t, uint128_t>
find_w1_lops(int n, const std::vector<Upauli128> &stab_gens);
} // namespace nddgen
