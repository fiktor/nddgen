#include "upauli.hpp"

#include <stdexcept>
#include <utility>

namespace nddgen {

namespace {

constexpr char to_char(int x_bit, int z_bit) {
  switch ((x_bit << 1) | z_bit) {
  case 0:
    return 'I';
  case 1:
    return 'Z';
  case 2:
    return 'X';
  case 3:
    return 'Y';
  }
  std::unreachable();
}

void set_bits(char pauli, std::size_t bit_index, uint128_t &x, uint128_t &z) {
  const uint128_t mask = static_cast<uint128_t>(1) << bit_index;
  switch (pauli) {
  case 'I':
  case 'i':
    break;
  case 'X':
  case 'x':
    x |= mask;
    break;
  case 'Z':
  case 'z':
    z |= mask;
    break;
  case 'Y':
  case 'y':
    x |= mask;
    z |= mask;
    break;
  default:
    throw std::invalid_argument("Pauli string must contain only I, X, Y, or Z");
  }
}

void validate_length(std::size_t n) {
  if (n == 0 || n > 128) {
    throw std::invalid_argument("Pauli strings must have length in [1, 128]");
  }
}

} // namespace

std::pair<std::uint64_t, std::uint64_t> split_uint128(uint128_t value) {
  return {static_cast<std::uint64_t>(value >> 64),
          static_cast<std::uint64_t>(value)};
}

uint128_t make_uint128(std::uint64_t high64, std::uint64_t low64) {
  return (static_cast<uint128_t>(high64) << 64) | static_cast<uint128_t>(low64);
}

Upauli128 pauli_string_to_upauli(const std::string &s) {
  const std::size_t n = s.size();
  validate_length(n);

  Upauli128 out{};
  for (std::size_t idx = 0; idx < n; ++idx) {
    const std::size_t bit_index = n - idx - 1;
    set_bits(s[idx], bit_index, out.x, out.z);
  }
  return out;
}

std::vector<Upauli128>
pauli_strings_to_upauli(const std::vector<std::string> &strings) {
  if (strings.empty()) {
    return {};
  }
  const std::size_t n = strings.front().size();
  validate_length(n);
  std::vector<Upauli128> out;
  out.reserve(strings.size());
  for (const auto &s : strings) {
    if (s.size() != n) {
      throw std::invalid_argument(
          "All Pauli strings must have the same length");
    }
    out.push_back(pauli_string_to_upauli(s));
  }
  return out;
}

std::string upauli_to_pauli_string(const Upauli128 &p, std::size_t n) {
  validate_length(n);
  std::string out(n, 'I');
  for (std::size_t bit_index = 0; bit_index < n; ++bit_index) {
    const auto x_bit = (p.x >> bit_index) & static_cast<uint128_t>(1);
    const auto z_bit = (p.z >> bit_index) & static_cast<uint128_t>(1);
    const std::size_t str_index = n - bit_index - 1;
    out[str_index] = to_char(static_cast<int>(x_bit), static_cast<int>(z_bit));
  }
  return out;
}

std::vector<std::string>
upauli_to_pauli_strings(const std::vector<Upauli128> &p, std::size_t n) {
  validate_length(n);
  std::vector<std::string> out;
  out.reserve(p.size());
  for (const auto &pauli : p) {
    out.push_back(upauli_to_pauli_string(pauli, n));
  }
  return out;
}

std::tuple<uint128_t, uint128_t, uint128_t>
find_w1_lops(int n, const std::vector<Upauli128> &stab_gens) {
  validate_length(static_cast<std::size_t>(n));
  const uint128_t mask = uint128_mask(n);
  uint128_t acc_x = 0;
  uint128_t acc_z = 0;
  uint128_t acc_xor = 0;
  for (const auto &g : stab_gens) {
    acc_x |= (g.x & mask);
    acc_z |= (g.z & mask);
    acc_xor |= ((g.x ^ g.z) & mask);
  }
  const uint128_t rx = (~acc_z) & mask;
  const uint128_t ry = (~acc_xor) & mask;
  const uint128_t rz = (~acc_x) & mask;
  return {rx, ry, rz};
}

} // namespace nddgen
