#include "upauli.hpp"

#include <algorithm>
#include <cassert>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace nddgen {
namespace {
class BasisCompletion {
public:
  BasisCompletion(int n, std::vector<Upauli128> &partial_basis)
      : n(n), k(partial_basis.size()), vs(partial_basis) {
    assert(n > 0 && n <= 128);
    assert(partial_basis.size() <= n);
    vs.resize(2 * n);
    ws = &vs[n];
    order.resize(n);
    std::iota(order.begin(), order.end(), 0);
    n_handled = 0;
    rnd = 0;
  }
  // Check omega(vs[i], vs[j]) == 0 for all i, j < k
  bool check_iso() {
    for (int i = 0; i < k; ++i) {
      for (int j = i + 1; j < k; ++j) {
        if (omega(vs[i], vs[j]) != 0) {
          return false;
        }
      }
    }
    return true;
  }
  void complete_basis() {
    while (n_handled < k) {
      Upauli128 w;
      int j;
      int remaining_trials = 2 * n;
      do {
        next_vector(w);
        gram_schmidt(w);
        j = n_handled;
        for (; j < k; ++j) {
          if (omega(w, vs[order[j]]) == 1) {
            break;
          }
        }
        remaining_trials--;
      } while (j == k && remaining_trials > 0);
      if (j == k) {
        throw std::runtime_error(
            "Input basis is invalid: could not complete symplectic basis.");
      }
      std::swap(order[n_handled], order[j]);
      int idx = order[n_handled];
      ws[idx] = w;
      Upauli128 &v = vs[idx];
      for (int i = 0; i < n_handled; ++i) {
        int ii = order[i];
        if (omega(ws[ii], v)) {
          ws[ii].add(w);
        }
      }
      n_handled++;
    }
    while (n_handled < n) {
      int j = order[n_handled];
      Upauli128 v;
      do {
        next_vector(v);
        gram_schmidt(v);
      } while (v.x == 0 && v.z == 0);
      vs[j] = v;
      Upauli128 w;
      do {
        next_vector(w);
        gram_schmidt(w);
      } while (omega(w, v) == 0);
      ws[j] = w;
      n_handled++;
    }
  }

private:
  int n, k;
  std::vector<Upauli128> &vs; // size 2n
  Upauli128 *ws;              // second half of vs
  std::vector<int> order;
  int n_handled;
  int rnd;

private:
  void next_vector(Upauli128 &w) {
    if (rnd < n) {
      w = Upauli128{uint128_t(1) << rnd, 0};
    } else {
      w = Upauli128{0, uint128_t(1) << (rnd - n)};
    }
    rnd++;
    if (rnd == 2 * n) {
      rnd = 0;
    }
  }
  void gram_schmidt(Upauli128 &w) {
    // Invariant:
    // For i, j in order[:n_handled]:
    // * omega(vs[i], ws[j]) == delta_ij
    // * omega(vs[i], vs[j]) == 0
    // * omega(ws[i], ws[j]) == 0
    for (int i = 0; i < n_handled; ++i) {
      // Invariant:
      // For j in order[:i]:
      // * omega(w, vs[j]) == 0
      // * omega(w, ws[j]) == 0
      int idx = order[i];
      Upauli128 &vo = vs[idx];
      Upauli128 &wo = ws[idx];
      if (omega(w, wo)) {
        w.add(vo);
      }
      if (omega(w, vo)) {
        w.add(wo);
      }
    }
  }
};
} // namespace

void complete_symplectic_basis(int n, std::vector<Upauli128> &partial_basis,
                               bool check) {
  BasisCompletion bc(n, partial_basis);
  if (check && !bc.check_iso()) {
    throw std::runtime_error("Input basis is invalid: not isotropic.");
  }
  bc.complete_basis();
}

namespace {
uint128_t mask_for_n(int n) {
  if (n == 128) {
    return ~uint128_t{0};
  }
  return (uint128_t{1} << n) - 1;
}

Upauli128 random_upauli(int n, std::mt19937_64 &rng) {
  const uint128_t mask = mask_for_n(n);
  return Upauli128{make_uint128(rng(), rng()) & mask,
                   make_uint128(rng(), rng()) & mask};
}

void orthogonalize(Upauli128 &w, const std::vector<Upauli128> &v,
                   const Upauli128 *wvec, int count) {
  for (int i = 0; i < count; ++i) {
    const auto &vi = v[static_cast<std::size_t>(i)];
    const auto &wi = wvec[static_cast<std::size_t>(i)];
    if (omega(w, wi)) {
      w.add(vi);
    }
    if (omega(w, vi)) {
      w.add(wi);
    }
  }
}

void ensure_pairing(const Upauli128 &v, Upauli128 &w) {
  if (omega(v, w) == 1) {
    return;
  }
  if (v.z != 0) {
    w.x ^= v.z & -v.z;
    return;
  }
  if (v.x != 0) {
    w.z ^= v.x & -v.x;
    return;
  }
  throw std::runtime_error("Zero vector encountered when pairing.");
}
} // namespace

std::vector<Upauli128> gen_symplectic_basis(int n, std::mt19937_64 &rng) {
  if (n <= 0 || n > 128) {
    throw std::invalid_argument("n must be in [1, 128]");
  }
  std::vector<Upauli128> basis(static_cast<std::size_t>(2 * n));
  Upauli128 *ws = basis.data() + n;

  for (int j = 0; j < n; ++j) {
    Upauli128 v;
    do {
      v = random_upauli(n, rng);
      orthogonalize(v, basis, ws, j);
    } while (v.x == 0 && v.z == 0);
    basis[j] = v;

    Upauli128 w = random_upauli(n, rng);
    ensure_pairing(v, w);
    orthogonalize(w, basis, ws, j);
    ws[j] = w;
  }

  return basis;
}
} // namespace nddgen
