#include "gen_ndd_v3.hpp"
#include "gf2_system.hpp"

#include <bit>
#include <cassert>
#include <random>
#include <vector>

namespace nddgen {
namespace {
struct BasisV3 {
  // Stores basis vectors $v_{0},...,v_{n-1},w_{0},...,w_{n-1}$
  // together with additional data for optimizations in `gen_ndd_v3`.
  // vs, ws should never be resized or reallocated after the construction.
  std::vector<Upauli128> vs, ws;

  // Below is the current draft implementation; to be optimized.
  // Perturbation state
  Upauli128 *vlogical, *wlogical, *vlast, *wlast;
  int k;
  int phase = 0;
  uint64_t bit_pool = 0;
  unsigned bits_left = 0;
  unsigned index_bits;
  BasisV3(int n, const Upauli128 *vs_, const Upauli128 *ws_, int k_)
      : vs(vs_, vs_ + n), ws(ws_, ws_ + n), k(k_) {
    assert(1 <= k && k <= n && n <= 128 && n + k <= 129);
    vlogical = vs.data() + n - k;
    wlogical = ws.data() + n - k;
    vlast = &vs.back();
    wlast = &ws.back();
    index_bits = (k <= 2) ? 0u : std::bit_width(static_cast<uint32_t>(k - 1));
  }
  uint32_t _take_bits(std::mt19937_64 &rng, unsigned num_bits) {
    if (num_bits == 0) {
      return 0;
    }
    uint32_t res = 0;
    if (bits_left < num_bits) {
      res = bit_pool << (num_bits - bits_left);
      num_bits -= bits_left;
      bit_pool = rng();
      bits_left = 64;
    }
    bits_left -= num_bits;
    res |= static_cast<uint32_t>((bit_pool >> bits_left) &
                                 ((uint64_t(1) << num_bits) - 1));
    return res;
  }
  uint32_t _random_index(std::mt19937_64 &rng) {
    // Random index in [0, k-2]
    if (index_bits == 0) {
      return 0;
    }
    uint32_t idx;
    do {
      idx = _take_bits(rng, index_bits);
    } while (idx >= static_cast<uint32_t>(k - 1));
    return idx;
  }
  void perturb(std::mt19937_64 &rng) {
    if (k == 1) {
      return _s_move();
    }
    if (phase == 0) {
      phase = 1;
      return _s_move();
    }
    phase = 0;
    if (_take_bits(rng, 1)) {
      // Without random swap here, the `perturb` algorithm
      // produces biased samples of v[n-1], at least for k=2:
      // * after phase==0 moves 5 out of 15 vectors are picked;
      // * after phase==1 moves, 10 out of 15 vectors are picked.
      std::swap(*vlast, *wlast);
    }
    const int i = _random_index(rng);
    if (_take_bits(rng, 1)) {
      *vlast ^= vlogical[i];
      wlogical[i] ^= *wlast;
    } else {
      *vlast ^= wlogical[i];
      vlogical[i] ^= *wlast;
    }
  }
  void _s_move() {
    Upauli128 tmp = *vlast;
    *vlast ^= *wlast;
    *wlast = tmp;
  }
};
} // namespace

GenNddResult gen_ndd_v3(int n, int k, const Upauli128 *vs, const Upauli128 *ws,
                        const std::array<double, 9> &u12_costs,
                        bool must_anticommute, int max_sols,
                        const GenNddV3Options &opt) {
  Basis basis(n, vs, ws, k);
  for (int iter = 0, iter < opt.max_iters; ++iter) {
    basis.perturb(rng);
    // u1 = sum(t_j vs[j]) + sum(t_{j+n} ws[n-k+j])
    // TODO: generate one or more u1 candidates using GF2System
    // TODO: then generate u2.
    // * If must_anticommute, can swap(vs[n-1], ws[n-1]) and repeat
    //   a similar search as for u1 with the additional linear constraint <t,
    //   vs[n-1]> = 1.
    // * Otherwise, can need a separate random basis for u2.
    // It is probably best to split this function into separate implementations
    // depending on `must_anticommute`, since the algorithm is different.
  }
  // TODO: the below is just a placeholder, need to fill the actual candidates.
  return GenNddResult{};
}
} // namespace nddgen
