#pragma once

#include <array>
#include <cstdint>
#include <random>
#include <utility>

namespace nddgen {

/// Pauli label for a single qubit in the Y-free {I, X, Z} alphabet.
enum class Label3 : std::uint8_t { I = 0, X = 1, Z = 2 };

/// Row-major index into the 3x3 cost array: (l1, l2) -> 0..8.
/// Layout: II=0, IX=1, IZ=2, XI=3, XX=4, XZ=5, ZI=6, ZX=7, ZZ=8.
constexpr int costs3x3_idx(Label3 l1, Label3 l2) {
  return static_cast<int>(l1) * 3 + static_cast<int>(l2);
}

/// All 9 (l1, l2) pairs in row-major order (matching the cost array layout).
constexpr std::array<std::pair<Label3, Label3>, 9> kLabel3Pairs = {{
    {Label3::I, Label3::I}, {Label3::I, Label3::X}, {Label3::I, Label3::Z},
    {Label3::X, Label3::I}, {Label3::X, Label3::X}, {Label3::X, Label3::Z},
    {Label3::Z, Label3::I}, {Label3::Z, Label3::X}, {Label3::Z, Label3::Z},
}};

/// Sample a 9-component cost vector c = (c_II, c_IX, c_IZ, c_XI, c_XX, c_XZ,
/// c_ZI, c_ZX, c_ZZ) according to the R8 distribution:
///
///   - 60% of cases: c_II = +inf
///   - 20% of cases: c_II = 10
///   - 16% of cases: one of the other 8 entries is +inf or 10
///   -  4% of cases: all costs in [0, 1]
///   - Non-high costs are in [0, 1]
///   - For each of the 5 conditions (l1!=I, l2!=I, l1==X||l2==X,
///     l1==Z||l2==Z, l1!=l2), at least one (l1,l2) has c_{l1,l2}=0 and
///     satisfies the condition.
///   - At least one cost equals exactly 1.
///
/// Deterministic for a given RNG state.
std::array<double, 9> sample_costs(std::mt19937_64 &rng);

} // namespace nddgen
