#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <vector>

#include "common.hpp"

namespace nddgen {

// The class GF2System represents a non-empty affine subspace in
// $\mathbb{F}_2^n$. On initialization, the subspace is the whole space. Then,
// users can intersect it with hyperplanes using `maybe_add_equation`.
// If such intersection would result in an empty subspace,
// it fails and subspace is unchanged. Finally, users can extract the resulting
// subspace in parametric form $\{c^T t: c \in \mathbb{F}^{m+1}, c_0 = 1\}$.
class GF2System {
public:
  // Initializes an empty system of equations in n variables (1 <= n <= 128).
  explicit GF2System(int n) : n_(n), rows_(), rhs_(), pivot_col_() {
    assert(1 <= n_ && n_ <= 128);
    rows_.reserve(n_);
    rhs_.reserve(n_);
    pivot_col_.reserve(n_);
  }

  // Try to add an equation lhs^T x = rhs over GF(2).
  // All bits of lhs except the lowest n_ should be zero.
  // Returns false and leaves the system unchanged iff this would make it
  // inconsistent.
  bool maybe_add_equation(uint128_t lhs, bool rhs) {
    assert(rows_.size() == get_rank());
    assert(rhs_.size() == get_rank());
    assert(pivot_col_.size() == get_rank());
    uint8_t rbit = rhs ? 1u : 0u;
    assert((lhs & ~uint128_mask(n_)) == 0);

    // Reduce new equation by existing pivot rows.
    for (int prow = 0; prow < get_rank(); ++prow) {
      int col = pivot_col_[prow];
      if (((lhs >> col) & uint128_t{1}) == 0) {
        continue;
      }
      lhs ^= rows_[prow];
      rbit ^= rhs_[prow];
    }

    // After reduction, check if the row is zero.
    if (lhs == 0) {
      // 0 * x = rbit  -> inconsistent iff rbit == 1.
      return (rbit == 0);
    }
    // Commit to adding a new row.

    // New pivot column:
    int col = std::countr_zero(lhs);
    for (int row = 0; row < get_rank(); ++row) {
      if (((rows_[row] >> col) & uint128_t{1}) == 0) {
        continue;
      }
      rows_[row] ^= lhs;
      rhs_[row] ^= rbit;
    }
    rows_.push_back(lhs);
    rhs_.push_back(rbit);
    // col in [0, 127] => fits uint8_t:
    pivot_col_.push_back(static_cast<uint8_t>(col));
    return true;
  }

  // Returns t representing the solution space:
  // each solution x is c^T t with c_0 = 1.
  // If solution space dimension is m, t has m+1 elements (t[0] is a particular
  // solution, t[1..m] form a basis of the homogeneous solutions).
  std::vector<uint128_t> get_solutions() const;

  // Number of variables n.
  [[nodiscard]] int get_num_vars() const { return n_; }

  // Number of independent equations.
  // The same as the affine codimension of the solution space.
  [[nodiscard]] int get_rank() const { return rows_.size(); }

  // Dimension m of the solution space (affine dimension).
  [[nodiscard]] int get_sol_dim() const {
    return n_ - get_rank(); // since system is always kept consistent
  }

private:
  int n_;                          // number of variables
  std::vector<uint128_t> rows_;    // lhs rows (only lowest n_ bits used)
  std::vector<uint8_t> rhs_;       // rhs bits in {0,1}
  std::vector<uint8_t> pivot_col_; // pivot column for each row
};
} // namespace nddgen
