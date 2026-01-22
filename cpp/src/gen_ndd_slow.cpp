// gen_ndd_slow.cpp: slow implementation of gen_ndd

#include <algorithm>
#include <bit>
#include <cstdint>
#include <random>
#include <vector>

#include "upauli.hpp"

namespace nddgen {
namespace {
// f4 value from (x,z) bits: 0 -> 0, (1,0)->1, (0,1)->2, (1,1)->3
static inline uint8_t f4_val(int xb, int zb) {
  return (xb << 1) | zb; // actually 2*x + z, values {0,1,2,3} up to permutation
}

// check Y-free: no coordinate with (x,z)=(1,1)
static inline bool is_y_free(const Upauli128 &u) { return (u.x & u.z) == 0; }

// full-coverage for a pair: every coordinate non-zero in at least one
static inline bool full_coverage_pair(const Upauli128 &u1, const Upauli128 &u2,
                                      uint128_t mask_n) {
  uint128_t m1 = (u1.x | u1.z);
  uint128_t m2 = (u2.x | u2.z);
  uint128_t uni = (m1 | m2) & mask_n;
  return uni == mask_n;
}

// ----- GF(2) linear system -----
//
// We solve A t = d over GF(2) where A is n x n, t is n bits (t_0..t_{n-1}),
// and t_n is fixed = 1 (already absorbed into d).
//
struct GF2Row {
  uint64_t lo{0}, hi{0};
  uint8_t rhs{0};

  bool is_zero_row() const { return (lo | hi) == 0; }

  bool get_bit(int col) const {
    if (col < 64)
      return (lo >> col) & 1u;
    return (hi >> (col - 64)) & 1u;
  }

  void toggle_bit(int col) {
    if (col < 64) {
      lo ^= (uint64_t(1) << col);
    } else {
      hi ^= (uint64_t(1) << (col - 64));
    }
  }

  void xor_row(const GF2Row &o) {
    lo ^= o.lo;
    hi ^= o.hi;
    rhs ^= o.rhs;
  }
};

// Gaussian elimination to RREF; returns false if inconsistent, true otherwise.
// On success, fills t[0..n-1] with one solution (free vars = 0).
static bool solve_gf2_system(int n, GF2Row *rows, std::vector<uint8_t> &t) {
  t.assign(n, 0u);

  // RREF-style elimination
  int row_count = n;
  int pivot_row = 0;

  for (int col = 0; col < n && pivot_row < row_count; ++col) {
    int sel = -1;
    for (int r = pivot_row; r < row_count; ++r) {
      if (rows[r].get_bit(col)) {
        sel = r;
        break;
      }
    }
    if (sel == -1) {
      // no pivot in this column
      continue;
    }
    if (sel != pivot_row) {
      std::swap(rows[sel], rows[pivot_row]);
    }
    // eliminate this column from all other rows
    for (int r = 0; r < row_count; ++r) {
      if (r == pivot_row)
        continue;
      if (rows[r].get_bit(col)) {
        rows[r].xor_row(rows[pivot_row]);
      }
    }
    ++pivot_row;
  }

  // check inconsistency: 0 = 1 row
  for (int r = 0; r < row_count; ++r) {
    if (rows[r].is_zero_row() && rows[r].rhs) {
      return false;
    }
  }

  // read off solution: pivot rows have one 1; free vars are 0
  // we know the matrix is in row-echelon with possibly multiple 1s per row;
  // but our elimination annihilated pivot col in all other rows, so each
  // pivot row has a unique pivot column.
  std::vector<int> pivot_col(row_count, -1);
  for (int r = 0; r < row_count; ++r) {
    int pc = -1;
    for (int c = 0; c < n; ++c) {
      if (rows[r].get_bit(c)) {
        pc = c;
        break;
      }
    }
    if (pc != -1) {
      pivot_col[r] = pc;
      t[pc] = rows[r].rhs & 1u;
    }
  }
  // remaining (non-pivot) columns (if any) stay 0.
  return true;
}

// build and solve O6 system for a given q, basis choice (tilde1, tilde2)
// returns true and fills `u` if solution found; false otherwise.
static bool build_and_solve_O6(int n, const Upauli128 *vs,
                               const Upauli128 &tilde1, const Upauli128 &tilde2,
                               uint128_t qx, uint128_t qz, uint128_t mask_n,
                               Upauli128 &u_out) {
  // rows for A t = d
  std::vector<GF2Row> rows(n);

  for (int i = 0; i < n; ++i) {
    int qxb = int((qx >> i) & uint128_t(1));
    int qzb = int((qz >> i) & uint128_t(1));

    // c_i = 1 + omega((1+a), q_i) = 1 ^ (qx ^ qz)
    int w = qxb ^ qzb;
    int ci = 1 ^ w;

    // B_{i,n} = omega(tilde2_i, q_i)
    int x2 = int((tilde2.x >> i) & uint128_t(1));
    int z2 = int((tilde2.z >> i) & uint128_t(1));
    int Bin = (x2 & qzb) ^ (qxb & z2);

    rows[i].lo = rows[i].hi = 0;
    rows[i].rhs = static_cast<uint8_t>(ci ^ Bin);

    // columns 0..n-2: vs[j]
    for (int j = 0; j < n - 1; ++j) {
      const Upauli128 &bj = vs[j];
      int x = int((bj.x >> i) & uint128_t(1));
      int z = int((bj.z >> i) & uint128_t(1));
      int bit = (x & qzb) ^ (qxb & z);
      if (bit)
        rows[i].toggle_bit(j);
    }

    // column n-1: tilde1
    {
      int x = int((tilde1.x >> i) & uint128_t(1));
      int z = int((tilde1.z >> i) & uint128_t(1));
      int bit = (x & qzb) ^ (qxb & z);
      if (bit)
        rows[i].toggle_bit(n - 1);
    }
  }

  // Solve the system
  std::vector<uint8_t> t; // t[0..n-1]; t_n is fixed =1 and already absorbed
  if (!solve_gf2_system(n, rows.data(), t)) {
    return false;
  }

  // Form u = sum_{j=0}^{n-1} t_j * tilde_s_j + tilde2 (since t_n = 1)
  Upauli128 u{};
  for (int j = 0; j < n - 1; ++j) {
    if (t[j] & 1u) {
      u.add(vs[j]);
    }
  }
  if (t[n - 1] & 1u) {
    u.add(tilde1);
  }
  u.add(tilde2);

  u.x &= mask_n;
  u.z &= mask_n;
  u_out = u;
  return true;
}

// generate one u via random q, optionally guided by an existing u1 (for u2)
static bool find_u_random(int n, const Upauli128 *vs, const Upauli128 *ws,
                          std::mt19937_64 &rng, uint128_t mask_n,
                          bool guided_by_u1, const Upauli128 &u1,
                          Upauli128 &u_best) {
  // Prepare three candidates: v_{n-1}, w_{n-1}, v_{n-1}+w_{n-1}
  Upauli128 last_v = vs[n - 1];
  Upauli128 last_w = ws[n - 1];
  Upauli128 last_v_plus_w = last_v;
  last_v_plus_w.add(last_w);
  Upauli128 choices[3] = {last_v, last_w, last_v_plus_w};

  // 6 possible (tilde1,tilde2) choices (ordered)
  int pair_idx[6][2] = {{0, 1}, {0, 2}, {1, 0}, {1, 2}, {2, 0}, {2, 1}};

  const int MAX_Q_TRIES = 16;

  bool found_any = false;
  int best_weight = -1;

  for (int q_try = 0; q_try < MAX_Q_TRIES; ++q_try) {
    uint128_t qx = 0;
    uint128_t qz = 0;

    // generate q (weight n, no zeros); guided_by_u1 for u2
    for (int j = 0; j < n; ++j) {
      int xbit = 0, zbit = 0;
      if (!guided_by_u1) {
        // u1 generation: bias towards Y (1+a) to get high weight
        // say, P(Y)=0.7, P(X)=0.15, P(Z)=0.15
        // TODO:bug probabilites below are not as stated above.
        uint64_t r = rng() % 10;
        if (r < 7) { // Y
          xbit = 1;
          zbit = 1;
        } else if (r == 7 || r == 8) { // X
          xbit = 1;
          zbit = 0;
        } else { // Z
          xbit = 0;
          zbit = 1;
        }
      } else {
        // u2 generation: force non-zero where u1 is zero
        int u1_xb = int((u1.x >> j) & uint128_t(1));
        int u1_zb = int((u1.z >> j) & uint128_t(1));
        bool occupied = (u1_xb | u1_zb) != 0;
        if (!occupied) {
          // force Y => u2 non-zero here
          xbit = 1;
          zbit = 1;
        } else {
          // random X or Z
          if (rng() & 1u) {
            xbit = 1;
            zbit = 0;
          } else {
            xbit = 0;
            zbit = 1;
          }
        }
      }
      if (xbit)
        qx |= (uint128_t(1) << j);
      if (zbit)
        qz |= (uint128_t(1) << j);
    }

    // try all (tilde1,tilde2) choices; we can randomize order a bit
    for (int pi = 0; pi < 6; ++pi) {
      int idx1 = pair_idx[pi][0];
      int idx2 = pair_idx[pi][1];
      const Upauli128 &tilde1 = choices[idx1];
      const Upauli128 &tilde2 = choices[idx2];

      Upauli128 u{};
      if (!build_and_solve_O6(n, vs, tilde1, tilde2, qx, qz, mask_n, u)) {
        continue;
      }

      // Y-free check (should be guaranteed by construction, but we enforce)
      if (!is_y_free(u))
        continue;

      // For sanity, if guided_by_u1, ensure coordinates where q_j=Y are
      // non-zero
      if (guided_by_u1) {
        bool ok = true;
        for (int j = 0; j < n; ++j) {
          int qxb = int((qx >> j) & uint128_t(1));
          int qzb = int((qz >> j) & uint128_t(1));
          // Y is (1,1)
          if (qxb == 1 && qzb == 1) {
            int ux = int((u.x >> j) & uint128_t(1));
            int uz = int((u.z >> j) & uint128_t(1));
            if ((ux | uz) == 0) {
              ok = false;
              break;
            }
          }
        }
        if (!ok)
          continue;
      }

      int w = u.weight();
      if (!found_any || w > best_weight) {
        best_weight = w;
        u_best = u;
        found_any = true;
      }
    }
  }

  return found_any;
}

// generate one pair (u1,u2) satisfying Conjecture-1 requirements
static bool generate_pair(int n, const Upauli128 *vs, const Upauli128 *ws,
                          std::mt19937_64 &rng, uint128_t mask_n,
                          Upauli128 &u1_out, Upauli128 &u2_out) {
  const int MAX_PAIR_TRIES = 8;
  const int MAX_U2_TRIES = 8;

  for (int pair_try = 0; pair_try < MAX_PAIR_TRIES; ++pair_try) {
    Upauli128 u1{};
    if (!find_u_random(n, vs, ws, rng, mask_n, false, u1, u1)) {
      // failed to find u1 this round
      continue;
    }

    // try to find u2 guided by this u1
    for (int u2_try = 0; u2_try < MAX_U2_TRIES; ++u2_try) {
      Upauli128 u2{};
      if (!find_u_random(n, vs, ws, rng, mask_n, true, u1, u2)) {
        continue;
      }
      if (u1 == u2) {
        continue;
      }
      if (!full_coverage_pair(u1, u2, mask_n)) {
        continue;
      }

      u1_out = u1;
      u2_out = u2;
      return true;
    }
    // couldn't get u2 for this u1; try another u1
  }

  return false;
}
} // namespace

bool gen_ndd_slow(int n, const Upauli128 *vs, const Upauli128 *ws,
                  int num_solutions, std::mt19937_64 &rng,
                  std::vector<Upauli128> &out) {
  out.clear();
  if (n <= 1 || num_solutions <= 0) {
    return false;
  }

  uint128_t mask_n = uint128_mask(n);

  // Precondition check (Conjecture 1): for each coordinate j, the set
  // Σ_j(S) has full size 4; equivalently, we see at least two distinct
  // non-zero F4 values among vs[0..n-2] at coordinate j.
  for (int j = 0; j < n; ++j) {
    uint8_t mask = 0; // bit 0: val 0, 1: val 1, 2: val a, 3: val 1+a
    for (int i = 0; i < n - 1; ++i) {
      int xb = int((vs[i].x >> j) & uint128_t(1));
      int zb = int((vs[i].z >> j) & uint128_t(1));
      uint8_t v = f4_val(xb, zb);
      mask |= (uint8_t(1) << v);
    }
    // count non-zero distinct values: bits 1,2,3
    uint8_t nz_mask = mask & ~uint8_t(1); // clear bit for 0
    if (std::popcount(nz_mask) < 2) {
      // precondition fails, Conjecture 1 cannot hold
      return false;
    }
  }

  // Generate at least one pair
  Upauli128 u1{}, u2{};
  if (!generate_pair(n, vs, ws, rng, mask_n, u1, u2)) {
    return false;
  }
  out.push_back(u1);
  out.push_back(u2);

  // If more solutions are requested, try to generate more non-overlapping
  // pairs.
  int target_pairs = std::max(num_solutions, 1);
  const int EXTRA_PAIR_BUDGET = 4 + target_pairs * 4;

  for (int attempts = 1;
       attempts < EXTRA_PAIR_BUDGET && (int(out.size()) / 2) < target_pairs;
       ++attempts) {
    Upauli128 u1p{}, u2p{};
    if (!generate_pair(n, vs, ws, rng, mask_n, u1p, u2p)) {
      break;
    }

    // prefer non-overlapping: both new vectors distinct from all in out
    bool conflict = false;
    for (const auto &u_existing : out) {
      if ((u1p == u_existing) || (u2p == u_existing)) {
        conflict = true;
        break;
      }
    }
    if (conflict) {
      continue;
    }

    out.push_back(u1p);
    out.push_back(u2p);
  }

  // If we found at least one pair, say Conjecture 1 holds (for this S).
  return !out.empty();
}
} // namespace nddgen
