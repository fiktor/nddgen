#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <limits>
#include <random>
#include <unordered_set>
#include <utility>
#include <vector>

// gen_ndd_v2 next steps:
// 1. **Incremental / backtrackable linear system**: maintain the GF(2) system
//   with push/pop so you can do structured search over orientations
//   (branch-and-bound over qubits) instead of “restart on failure”. This
//   improves both speed and optimality in hard instances.
// 2. **Better orientation scoring**:
//   * For `u1`, use a *two-step lookahead*: estimate how each orientation
//     affects the rank (hence solution dimension) by probing `add_equation` on
//     a copy and preferring choices that reduce dimension without
//     inconsistency.
//   * For `u2`, include the anticommutation equation early and score
//     orientations by both cost and rank impact.
// 3. **Exact minimization inside an affine space** for larger `d`:
//   * Use meet-in-the-middle on the affine basis vectors’ *effect on the
//     physical Pauli* to do an exact weighted search up to `d≈40` in many
//     cases.
//   * Or do an A* / best-first search in basis-coordinate space with an
//     admissible lower bound from per-qubit costs.
// 4. **Bit-parallel cost accumulation**:
//   * Precompute bitmasks for qubits where `u1` is I/X/Z, and use masked
//     popcounts to accumulate costs faster than looping `j=0..n-1`.
//   * Particularly helpful if you evaluate many candidates.
// 5. **Diversity control**:
//   * Add a small “novelty” bonus/penalty in candidate selection to avoid
//     repeatedly exploring the same orientation neighborhood (important when
//     many costs are equal).

namespace nddgen {
namespace {
// ---------------------------
// Helpers on uint128_t
// ---------------------------
static inline uint64_t lo64(uint128_t v) { return (uint64_t)v; }
static inline uint64_t hi64(uint128_t v) { return (uint64_t)(v >> 64); }

static inline int parity_u128(uint128_t v) {
  return (int)(__builtin_parityll(lo64(v)) ^ __builtin_parityll(hi64(v)));
}

// Symplectic form omega(u,v) = uX·vZ + uZ·vX mod2
static inline int omega(const Upauli128 &u, const Upauli128 &v) {
  return parity_u128((u.x & v.z) ^ (u.z & v.x));
}

static inline int pauli_letter_at(const Upauli128 &u, int j) {
  bool xb = (bool)((u.x >> j) & 1);
  bool zb = (bool)((u.z >> j) & 1);
  // Caller expects Y-free. If you want a hard check:
  // assert(!(xb && zb));
  if (xb) {
    return 1; // X
  }
  if (zb) {
    return 2; // Z
  }
  return 0; // I
}

// cost index: (a,b) in {I,X,Z}^2 => a*3 + b
static inline double pair_cost(const Upauli128 &u1, const Upauli128 &u2,
                               const std::array<double, 9> &c, int n) {
  double sum = 0.0;
  for (int j = 0; j < n; ++j) {
    int a = pauli_letter_at(u1, j);
    int b = pauli_letter_at(u2, j);
    double w = c[a * 3 + b];
    if (!std::isfinite(w))
      return std::numeric_limits<double>::infinity();
    sum += w;
  }
  return sum;
}

// Lower bound given u1: LB = sum_j min_b c[u1(j), b]
static inline double lb_given_u1(const Upauli128 &u1,
                                 const std::array<double, 9> &c, int n) {
  double sum = 0.0;
  for (int j = 0; j < n; ++j) {
    int a = pauli_letter_at(u1, j);
    double m = std::numeric_limits<double>::infinity();
    for (int b = 0; b < 3; ++b)
      m = std::min(m, c[a * 3 + b]);
    if (!std::isfinite(m))
      return std::numeric_limits<double>::infinity();
    sum += m;
  }
  return sum;
}

// ---------------------------
// Small fixed-word bit-vector (up to 320 bits)
// ---------------------------
template <int MAX_WORDS = 5> struct Bits {
  std::array<uint64_t, MAX_WORDS> w{};

  static Bits single_bit(int idx) {
    Bits b;
    b.w[idx / 64] = (uint64_t{1} << (idx % 64));
    return b;
  }

  inline void xor_assign(const Bits &o, int nwords) {
    for (int i = 0; i < nwords; ++i)
      w[i] ^= o.w[i];
  }

  inline bool test(int idx) const { return (w[idx / 64] >> (idx % 64)) & 1ULL; }

  inline void set(int idx) { w[idx / 64] |= (uint64_t{1} << (idx % 64)); }

  inline bool any(int nwords) const {
    for (int i = 0; i < nwords; ++i)
      if (w[i])
        return true;
    return false;
  }

  inline bool and_any(const Bits &o, int nwords) const {
    for (int i = 0; i < nwords; ++i)
      if (w[i] & o.w[i])
        return true;
    return false;
  }

  // Returns least significant 1-bit index, or -1 if zero.
  inline int first_one(int nwords) const {
    for (int i = 0; i < nwords; ++i) {
      uint64_t v = w[i];
      if (v)
        return i * 64 + __builtin_ctzll(v);
    }
    return -1;
  }
};

// ---------------------------
// GF(2) affine system with RREF maintenance
// Supports up to MAX_WORDS*64 variables.
// ---------------------------
template <int MAX_WORDS = 5> class GF2Affine {
public:
  explicit GF2Affine(int nvars)
      : nvars_(nvars), nwords_((nvars + 63) / 64), pivot_to_row_(nvars, -1) {
    assert(nwords_ <= MAX_WORDS);
  }

  int nvars() const { return nvars_; }
  int rank() const { return (int)rows_.size(); }
  int sol_dim() const { return nvars_ - rank(); }

  // Add equation <lhs, x> = rhs over GF(2). Returns false if inconsistent.
  bool add_equation(Bits<MAX_WORDS> lhs, bool rhs) {
    // Reduce by existing pivot rows (RREF => safe in any order).
    for (int p : pivots_) {
      int r = pivot_to_row_[p];
      if (lhs.test(p)) {
        lhs.xor_assign(rows_[r], nwords_);
        rhs ^= (bool)rhs_[r];
      }
    }

    // Check if becomes 0 = rhs.
    if (!lhs.any(nwords_)) {
      return rhs == false;
    }

    // New pivot column.
    int p = lhs.first_one(nwords_);
    assert(p >= 0 && p < nvars_);
    // Eliminate this pivot from all existing rows to keep RREF.
    for (int q : pivots_) {
      int rq = pivot_to_row_[q];
      if (rows_[rq].test(p)) {
        rows_[rq].xor_assign(lhs, nwords_);
        rhs_[rq] ^= (uint8_t)rhs;
      }
    }

    int new_row = (int)rows_.size();
    rows_.push_back(lhs);
    rhs_.push_back((uint8_t)rhs);
    pivot_to_row_[p] = new_row;
    pivots_.push_back(p);
    return true;
  }

  // Returns {p, b1, ..., bd} such that all solutions are p XOR sum(ci*bi).
  std::vector<Bits<MAX_WORDS>> get_solutions() const {
    std::vector<Bits<MAX_WORDS>> out;
    out.reserve(1 + sol_dim());

    // particular solution: free vars = 0, pivots = rhs
    Bits<MAX_WORDS> p{};
    for (int pc : pivots_) {
      int r = pivot_to_row_[pc];
      if (rhs_[r])
        p.set(pc);
    }
    out.push_back(p);

    // For each free column f, basis vector with x_f = 1, others free = 0.
    for (int f = 0; f < nvars_; ++f) {
      if (pivot_to_row_[f] != -1)
        continue; // pivot => not free
      Bits<MAX_WORDS> b{};
      b.set(f);
      // Each pivot var toggles if its row has bit at free column.
      for (int pc : pivots_) {
        int r = pivot_to_row_[pc];
        if (rows_[r].test(f))
          b.set(pc);
      }
      out.push_back(b);
    }
    return out;
  }

private:
  int nvars_{};
  int nwords_{};
  std::vector<Bits<MAX_WORDS>> rows_;
  std::vector<uint8_t> rhs_;
  std::vector<int> pivot_to_row_;
  std::vector<int> pivots_;
};
} // namespace

// ---------------------------
// Main API
// ---------------------------
struct GenNddOptions {
  // Hard stop. Typical: 200-1000 for k=1, smaller for large k.
  int max_u1_trials = 400;

  // Per u1 candidate, how many randomized u2 systems to try.
  int max_u2_trials_per_u1 = 80;

  // Keep at most this many u1 candidates per u1-trial.
  int keep_u1_per_trial = 6;

  // Enumerate exactly if affine dimension <= enum_dim_limit, else
  // random-sample.
  int enum_dim_limit = 20;

  // Random samples if dimension too large for enumeration.
  int max_random_samples = 6000;

  // Randomly flip preferred per-qubit orientation with this probability.
  double orient_flip_prob = 0.05;

  // Time budget (anytime behavior).
  std::chrono::nanoseconds time_budget = std::chrono::milliseconds(800);

  uint64_t seed = 0xC0FFEE1234ULL;
};

struct GenNddResult {
  // Flattened as [u1_0, u2_0, u1_1, u2_1, ...]
  std::vector<Upauli128> pairs;
  std::vector<double> costs; // aligned with pairs/2
  bool proven_optimal = false;
  int u1_trials_run = 0;
  int u2_trials_run = 0;
};

// Hash keys for (u1,u2).
struct PairKey {
  uint128_t x1, z1, x2, z2;
  bool operator==(const PairKey &o) const {
    return x1 == o.x1 && z1 == o.z1 && x2 == o.x2 && z2 == o.z2;
  }
};
struct PairKeyHash {
  size_t operator()(const PairKey &k) const {
    auto mix = [](uint64_t a, uint64_t b) -> uint64_t {
      uint64_t x = a ^ (b + 0x9e3779b97f4a7c15ULL + (a << 6) + (a >> 2));
      x ^= x >> 33;
      x *= 0xff51afd7ed558ccdULL;
      x ^= x >> 33;
      x *= 0xc4ceb9fe1a85ec53ULL;
      x ^= x >> 33;
      return x;
    };
    uint64_t h = 0;
    h = mix(h, lo64(k.x1));
    h = mix(h, hi64(k.x1));
    h = mix(h, lo64(k.z1));
    h = mix(h, hi64(k.z1));
    h = mix(h, lo64(k.x2));
    h = mix(h, hi64(k.x2));
    h = mix(h, lo64(k.z2));
    h = mix(h, hi64(k.z2));
    return (size_t)h;
  }
};

enum class Orient : uint8_t {
  ForceX0,
  ForceZ0
}; // ForceX0 => x(j)=0 => allow {I,Z}; ForceZ0 => z(j)=0 => allow {I,X}

// Compute generators g_i (m=n+k): v0..v_{n-1}, then w_{n-k}..w_{n-1}.
static inline std::vector<Upauli128>
build_generators(int n, int k, const Upauli128 *vs, const Upauli128 *ws) {
  std::vector<Upauli128> g;
  g.reserve(n + k);
  for (int i = 0; i < n; ++i)
    g.push_back(vs[i]);
  for (int i = 0; i < k; ++i)
    g.push_back(ws[n - k + i]);
  return g;
}

template <int MAX_WORDS = 5>
static inline Upauli128 apply_coeff(const Bits<MAX_WORDS> &t, int nwords, int m,
                                    const std::vector<Upauli128> &gens) {
  Upauli128 u{};
  for (int wi = 0; wi < nwords; ++wi) {
    uint64_t word = t.w[wi];
    while (word) {
      int b = __builtin_ctzll(word);
      int idx = wi * 64 + b;
      if (idx >= m)
        break;
      u.add(gens[idx]);
      word &= (word - 1);
    }
  }
  return u;
}

// Precompute MX[j], MZ[j] masks.
template <int MAX_WORDS = 5>
static inline void build_masks(int n, int m, const std::vector<Upauli128> &gens,
                               std::vector<Bits<MAX_WORDS>> &MX,
                               std::vector<Bits<MAX_WORDS>> &MZ) {
  int nwords = (m + 63) / 64;
  MX.assign(n, Bits<MAX_WORDS>{});
  MZ.assign(n, Bits<MAX_WORDS>{});

  for (int i = 0; i < m; ++i) {
    uint128_t gx = gens[i].x;
    uint128_t gz = gens[i].z;
    for (int j = 0; j < n; ++j) {
      if ((gx >> j) & 1)
        MX[j].set(i);
      if ((gz >> j) & 1)
        MZ[j].set(i);
    }
  }
}

// Build one Y-free system by choosing per-qubit orientation, cost-biased.
// If extra_lhs.any() then also add equation <extra_lhs,t>=extra_rhs before
// qubit constraints.
template <int MAX_WORDS = 5>
static inline bool build_yfree_system(
    GF2Affine<MAX_WORDS> &sys, std::vector<Orient> &orient_out,
    const std::vector<Bits<MAX_WORDS>> &MX,
    const std::vector<Bits<MAX_WORDS>> &MZ,
    const std::vector<double>
        &prefer_forceZ0_score, // per qubit: smaller => prefer ForceZ0 (z=0)
    std::mt19937_64 &rng, double flip_prob,
    const Bits<MAX_WORDS> *extra_lhs = nullptr, bool extra_rhs = false) {

  int n = (int)MX.size();
  orient_out.assign(n, Orient::ForceZ0);

  if (extra_lhs && extra_lhs->any((sys.nvars() + 63) / 64)) {
    if (!sys.add_equation(*extra_lhs, extra_rhs))
      return false;
  }

  // Process qubits in descending "strength" order (|score| large first).
  std::vector<int> order(n);
  for (int i = 0; i < n; ++i)
    order[i] = i;
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    return std::abs(prefer_forceZ0_score[a]) >
           std::abs(prefer_forceZ0_score[b]);
  });

  std::bernoulli_distribution flip(flip_prob);

  for (int jj = 0; jj < n; ++jj) {
    int j = order[jj];

    // We interpret prefer_forceZ0_score[j]:
    //   negative => ForceZ0 (z=0, allow {I,X}) seems better
    //   positive => ForceX0 (x=0, allow {I,Z}) seems better
    bool preferZ0 = (prefer_forceZ0_score[j] <= 0.0);
    if (flip(rng))
      preferZ0 = !preferZ0;

    auto try_orient = [&](Orient o) -> bool {
      if (o == Orient::ForceZ0) {
        // z(j)=0  => <MZ[j], t>=0
        return sys.add_equation(MZ[j], false);
      } else {
        // x(j)=0  => <MX[j], t>=0
        return sys.add_equation(MX[j], false);
      }
    };

    Orient first = preferZ0 ? Orient::ForceZ0 : Orient::ForceX0;
    Orient second = preferZ0 ? Orient::ForceX0 : Orient::ForceZ0;

    if (try_orient(first)) {
      orient_out[j] = first;
      continue;
    }
    if (try_orient(second)) {
      orient_out[j] = second;
      continue;
    }
    return false; // both choices inconsistent => restart outer trial
  }

  return true;
}

// For C2: subset S = {n-k..n-1} U {n..n+k-1}
template <int MAX_WORDS = 5>
static inline Bits<MAX_WORDS> c2_subset_mask(int n, int k) {
  int m = n + k;
  Bits<MAX_WORDS> ms{};
  for (int i = n - k; i < n; ++i)
    ms.set(i);
  for (int i = n; i < m; ++i)
    ms.set(i);
  return ms;
}

template <int MAX_WORDS = 5>
static inline bool affine_space_has_c2_solution(
    const std::vector<Bits<MAX_WORDS>> &sol, // {p,b1,...}
    const Bits<MAX_WORDS> &maskS, int nwords) {
  if (sol.empty())
    return false;
  if (sol[0].and_any(maskS, nwords))
    return true;
  for (size_t i = 1; i < sol.size(); ++i) {
    if (sol[i].and_any(maskS, nwords))
      return true;
  }
  return false;
}

struct U1Cand {
  Upauli128 u;
  Bits<5> t;
  double lb;
};

struct PairCand {
  Upauli128 u1, u2;
  double cost;
};

static inline void keep_best_u1(std::vector<U1Cand> &v, const U1Cand &c,
                                int keep) {
  v.push_back(c);
  std::nth_element(
      v.begin(), v.begin() + std::min<int>(keep, (int)v.size()) - 1, v.end(),
      [](const U1Cand &a, const U1Cand &b) { return a.lb < b.lb; });
  if ((int)v.size() > keep) {
    v.resize(keep);
  }
}

static inline void keep_best_pair(std::vector<PairCand> &v, const PairCand &c,
                                  int keep) {
  v.push_back(c);
  std::nth_element(
      v.begin(), v.begin() + std::min<int>(keep, (int)v.size()) - 1, v.end(),
      [](const PairCand &a, const PairCand &b) { return a.cost < b.cost; });
  if ((int)v.size() > keep)
    v.resize(keep);
}

/**
 * gen_ndd_v2:
 *   Heuristic-anytime generator of min-cost (or near-minimal-cost) Y-free pairs
 *   of logical ops (u1,u2) with optional anticommutation constraint.
 *
 * Inputs:
 *   - n: number of physical qubits, 1 <= n <= 128
 *   - k: constraint parameter, 1 <= k < n, and n+k <= 129
 *   - vs, ws: arrays of length n providing a symplectic basis {v_j,w_j}.
 *     The algorithm uses generators g0..g_{n-1}=v0..v_{n-1}, and
 *     g_n..g_{n+k-1}=w_{n-k}..w_{n-1}. Nontrivial logical operators are linear
 *     combinations of these generators with at least one of the coefficients of
 *     g_{n-k}..g_{n+k-1} nonzero. Linear combinations of $v_0..v_{n-k-1}$
 *     are stabilizers.
 *   - u12_costs: 9 costs for (u1(j),u2(j)) in {I,X,Z}^2 with index (a*3+b),
 *     where a,b: 0=I, 1=X, 2=Z. (Order: II, IX, IZ, XI, XX, XZ, ZI, ZX, ZZ).
 *     Any entry may be +inf to forbid a local pattern.
 *   - must_anticommute: if true, enforce omega(u1,u2)=1.
 *   - max_sols: return up to this many distinct pairs.
 *   - opt: hyperparameters/time budget.
 *
 * Output:
 *   - GenNddResult:
 *       * pairs: flattened [u1_0,u2_0,u1_1,u2_1,...]
 *       * costs: corresponding costs
 *       * proven_optimal: true only if we achieve the trivial global lower
 * bound Σ_j min_{a,b} c_{ab} (a sufficient condition for optimality, not
 * necessary).
 *
 * Behavior/Guarantees:
 *   - Always returns Y-free pairs (by construction).
 *   - Each u_l satisfies C2 unless must_anticommute=true and the system proves
 *     it implicitly; implementation still filters for C2 to be safe.
 *   - Anytime: within the time budget it searches many “Y-free orientations”;
 *     increasing budgets improves solution quality.
 */
GenNddResult gen_ndd_v2(int n, int k, const Upauli128 *vs, const Upauli128 *ws,
                        const std::array<double, 9> &u12_costs,
                        bool must_anticommute, int max_sols,
                        const GenNddOptions &opt = {}) {

  using Clock = std::chrono::steady_clock;
  auto t_start = Clock::now();

  GenNddResult out;
  if (max_sols <= 0)
    return out;

  const int m = n + k;
  assert(1 <= n && n <= 128);
  assert(1 <= k && k < n);
  assert(m <= 129);

  // Trivial global lower bound.
  double global_lb = 0.0;
  for (int j = 0; j < n; ++j) {
  doublea:
    double mn = std::numeric_limits<double>::infinity();
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b)
        mn = std::min(mn, u12_costs[a * 3 + b]);
    if (!std::isfinite(mn)) {
      global_lb = std::numeric_limits<double>::infinity();
      break;
    }
    global_lb += mn;
  }

  std::mt19937_64 rng(opt.seed);

  // Generators and masks.
  auto gens = build_generators(n, k, vs, ws);
  std::vector<Bits<5>> MX, MZ;
  build_masks(n, m, gens, MX, MZ);
  const int nwords_m = (m + 63) / 64;

  // Mask for C2 subset.
  Bits<5> maskS = c2_subset_mask<5>(n, k);

  // Precompute for u1-orientation preference using row minima:
  // compare "ForceZ0(z=0, allow {I,X})" vs "ForceX0(x=0, allow {I,Z})"
  // We store a signed score where negative => ForceZ0 preferred.
  std::array<double, 3> rowMin{};
  for (int a = 0; a < 3; ++a) {
    double mn = std::numeric_limits<double>::infinity();
    for (int b = 0; b < 3; ++b)
      mn = std::min(mn, u12_costs[a * 3 + b]);
    rowMin[a] = mn;
  }
  std::vector<double> u1_pref_score(n, 0.0);
  for (int j = 0; j < n; ++j) {
    // Allow {I,X} => min(rowMin[I], rowMin[X])
    double allowIX = std::min(rowMin[0], rowMin[1]);
    // Allow {I,Z} => min(rowMin[I], rowMin[Z])
    double allowIZ = std::min(rowMin[0], rowMin[2]);
    // Score = allowIX - allowIZ. Negative => allowIX (ForceZ0) better.
    u1_pref_score[j] = allowIX - allowIZ;
  }

  // Keep best pairs here.
  std::vector<PairCand> best_pairs;
  best_pairs.reserve(max_sols * 2);

  std::unordered_set<PairKey, PairKeyHash> seen;
  seen.reserve((size_t)max_sols * 8);

  auto time_up = [&]() { return (Clock::now() - t_start) >= opt.time_budget; };

  // -------- outer loop: build u1 systems --------
  for (int trial1 = 0; trial1 < opt.max_u1_trials && !time_up(); ++trial1) {
    out.u1_trials_run++;

    GF2Affine<5> sys1(m);
    std::vector<Orient> orient1;

    if (!build_yfree_system<5>(sys1, orient1, MX, MZ, u1_pref_score, rng,
                               opt.orient_flip_prob)) {
      continue;
    }

    auto sol1 = sys1.get_solutions();
    if ((int)sol1.size() <= 0)
      continue;
    if (!affine_space_has_c2_solution<5>(sol1, maskS, nwords_m)) {
      // If must_anticommute, such u1 cannot anticommute with any admissible u2
      // anyway.
      continue;
    }

    int d1 = (int)sol1.size() - 1;
    // Precompute u(p) and u(bi) for enumeration/sampling.
    Upauli128 u1_p = apply_coeff(sol1[0], nwords_m, m, gens);
    std::vector<Upauli128> du1(d1);
    for (int i = 0; i < d1; ++i) {
      du1[i] = apply_coeff(sol1[i + 1], nwords_m, m, gens);
    }

    // Enumerate or sample u1 candidates.
    std::vector<U1Cand> u1_cands;
    u1_cands.reserve(opt.keep_u1_per_trial);

    auto consider_u1 = [&](const Bits<5> &t1, const Upauli128 &u1) {
      if (!t1.and_any(maskS, nwords_m))
        return; // enforce C2
      double lb = lb_given_u1(u1, u12_costs, n);
      if (!std::isfinite(lb))
        return;
      keep_best_u1(u1_cands, U1Cand{u1, t1, lb}, opt.keep_u1_per_trial);
    };

    if (d1 <= opt.enum_dim_limit) {
      uint64_t lim = 1ULL << d1;
      Bits<5> tcur = sol1[0];
      Upauli128 ucur = u1_p;

      uint64_t prev_gray = 0;
      for (uint64_t idx = 0; idx < lim; ++idx) {
        uint64_t gray = idx ^ (idx >> 1);
        uint64_t diff = gray ^ prev_gray;
        if (diff) {
          int b = __builtin_ctzll(diff);
          tcur.xor_assign(sol1[b + 1], nwords_m);
          ucur.add(du1[b]);
        }
        prev_gray = gray;
        consider_u1(tcur, ucur);
      }
    } else {
      std::uniform_int_distribution<uint64_t> coin(0, UINT64_MAX);
      for (int s = 0; s < opt.max_random_samples && !time_up(); ++s) {
        Bits<5> tcur = sol1[0];
        Upauli128 ucur = u1_p;
        for (int i = 0; i < d1; ++i) {
          if (coin(rng) & 1ULL) {
            tcur.xor_assign(sol1[i + 1], nwords_m);
            ucur.add(du1[i]);
          }
        }
        consider_u1(tcur, ucur);
      }
    }

    if (u1_cands.empty())
      continue;

    // -------- for each u1 candidate, search u2 --------
    for (const auto &cand1 : u1_cands) {
      if (time_up())
        break;

      // Precompute u1 letters, and quick infeasibility check (row minima inf).
      std::vector<int> u1_letter(n);
      bool u1_ok = true;
      for (int j = 0; j < n; ++j) {
        u1_letter[j] = pauli_letter_at(cand1.u, j);
        double mn = std::numeric_limits<double>::infinity();
        for (int b = 0; b < 3; ++b)
          mn = std::min(mn, u12_costs[u1_letter[j] * 3 + b]);
        if (!std::isfinite(mn)) {
          u1_ok = false;
          break;
        }
      }
      if (!u1_ok)
        continue;

      // Build per-qubit preference for u2 orientations using conditional costs:
      // ForceZ0(z=0 => allow {I,X}) vs ForceX0(x=0 => allow {I,Z})
      std::vector<double> u2_pref_score(n, 0.0);
      for (int j = 0; j < n; ++j) {
        int a = u1_letter[j];
        double allowIX = std::min(u12_costs[a * 3 + 0], u12_costs[a * 3 + 1]);
        double allowIZ = std::min(u12_costs[a * 3 + 0], u12_costs[a * 3 + 2]);
        u2_pref_score[j] = allowIX - allowIZ;
      }

      // For must_anticommute, build the linear lhs for <lhs,t2>=1:
      Bits<5> anti_lhs{};
      if (must_anticommute) {
        for (int j = 0; j < n; ++j) {
          bool x1 = (bool)((cand1.u.x >> j) & 1);
          bool z1 = (bool)((cand1.u.z >> j) & 1);
          if (x1)
            anti_lhs.xor_assign(MZ[j], nwords_m);
          if (z1)
            anti_lhs.xor_assign(MX[j], nwords_m);
        }
        if (!anti_lhs.any(nwords_m)) {
          // omega(u1, u2) cannot be 1 for any u2 in this subspace.
          continue;
        }
      }

      // Try multiple randomized u2 systems, keep best few pairs.
      std::vector<PairCand> local_best;
      local_best.reserve(2);

      for (int trial2 = 0; trial2 < opt.max_u2_trials_per_u1 && !time_up();
           ++trial2) {
        out.u2_trials_run++;

        GF2Affine<5> sys2(m);
        std::vector<Orient> orient2;

        bool ok = build_yfree_system<5>(sys2, orient2, MX, MZ, u2_pref_score,
                                        rng, opt.orient_flip_prob,
                                        must_anticommute ? &anti_lhs : nullptr,
                                        must_anticommute ? true : false);

        if (!ok)
          continue;

        auto sol2 = sys2.get_solutions();
        if (sol2.empty())
          continue;

        // Enforce C2 (still filter even if must_anticommute, for safety).
        if (!affine_space_has_c2_solution<5>(sol2, maskS, nwords_m))
          continue;

        int d2 = (int)sol2.size() - 1;

        Upauli128 u2_p = apply_coeff(sol2[0], nwords_m, m, gens);
        std::vector<Upauli128> du2(d2);
        for (int i = 0; i < d2; ++i)
          du2[i] = apply_coeff(sol2[i + 1], nwords_m, m, gens);

        auto consider_u2 = [&](const Bits<5> &t2, const Upauli128 &u2) {
          if (!t2.and_any(maskS, nwords_m))
            return;
          if (must_anticommute && omega(cand1.u, u2) != 1)
            return;
          double cst = pair_cost(cand1.u, u2, u12_costs, n);
          if (!std::isfinite(cst))
            return;
          keep_best_pair(local_best, PairCand{cand1.u, u2, cst},
                         /*keep=*/max_sols);
        };

        if (d2 <= opt.enum_dim_limit) {
          uint64_t lim = 1ULL << d2;
          Bits<5> tcur = sol2[0];
          Upauli128 ucur = u2_p;

          uint64_t prev_gray = 0;
          for (uint64_t idx = 0; idx < lim; ++idx) {
            uint64_t gray = idx ^ (idx >> 1);
            uint64_t diff = gray ^ prev_gray;
            if (diff) {
              int b = __builtin_ctzll(diff);
              tcur.xor_assign(sol2[b + 1], nwords_m);
              ucur.add(du2[b]);
            }
            prev_gray = gray;
            consider_u2(tcur, ucur);
          }
        } else {
          std::uniform_int_distribution<uint64_t> coin(0, UINT64_MAX);
          for (int s = 0; s < opt.max_random_samples && !time_up(); ++s) {
            Bits<5> tcur = sol2[0];
            Upauli128 ucur = u2_p;
            for (int i = 0; i < d2; ++i) {
              if (coin(rng) & 1ULL) {
                tcur.xor_assign(sol2[i + 1], nwords_m);
                ucur.add(du2[i]);
              }
            }
            consider_u2(tcur, ucur);
          }
        }
      } // u2 trials

      // Commit best local pairs into global set.
      for (const auto &pc : local_best) {
        PairKey key{pc.u1.x, pc.u1.z, pc.u2.x, pc.u2.z};
        if (seen.insert(key).second) {
          keep_best_pair(best_pairs, pc, max_sols);
        }
      }

      // Early optimality stop if we achieved the trivial lower bound.
      if (!best_pairs.empty()) {
        std::sort(best_pairs.begin(), best_pairs.end(),
                  [](const PairCand &a, const PairCand &b) {
                    return a.cost < b.cost;
                  });
        if ((int)best_pairs.size() >= max_sols) {
          double best = best_pairs.front().cost;
          if (std::isfinite(global_lb) && best <= global_lb + 1e-12) {
            out.proven_optimal = true;
            goto done;
          }
        }
      }
    } // u1 candidates
  } // u1 trials

done:
  std::sort(
      best_pairs.begin(), best_pairs.end(),
      [](const PairCand &a, const PairCand &b) { return a.cost < b.cost; });
  if ((int)best_pairs.size() > max_sols)
    best_pairs.resize(max_sols);

  out.pairs.reserve(best_pairs.size() * 2);
  out.costs.reserve(best_pairs.size());
  for (const auto &pc : best_pairs) {
    out.pairs.push_back(pc.u1);
    out.pairs.push_back(pc.u2);
    out.costs.push_back(pc.cost);
  }
  return out;
}
} // namespace nddgen
