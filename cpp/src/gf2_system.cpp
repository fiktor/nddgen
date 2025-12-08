#include "gf2_system.hpp"

#include <vector>

namespace nddgen {
std::vector<uint128_t> GF2System::get_solutions() const {
  uint128_t m_cols = uint128_mask(n_); // Bitmask marking m free cols (vars)
  uint128_t t0 = 0;
  for (int r = 0; r < get_rank(); ++r) {
    m_cols ^= uint128_t{1} << pivot_col_[r];
    if (rhs_[r]) {
      t0 ^= uint128_t{1} << pivot_col_[r];
    }
  }
  int m = get_sol_dim();
  assert(std::popcount(m_cols) == m);
  std::vector<uint128_t> res;
  res.reserve(m + 1);
  res.push_back(t0);
  while (m_cols != 0) {
    int free_col = std::countr_zero(m_cols);
    const uint128_t free_col_mask = uint128_t{1} << free_col;
    uint128_t tj = free_col_mask;
    m_cols ^= tj;
    for (int r = 0; r < get_rank(); ++r) {
      assert((rows_[r] & free_col_mask) == (rows_[r] & tj));
      if (rows_[r] & free_col_mask) {
        tj ^= uint128_t{1} << pivot_col_[r];
      }
    }
    res.push_back(tj);
  }
  return res;
}
} // namespace nddgen
