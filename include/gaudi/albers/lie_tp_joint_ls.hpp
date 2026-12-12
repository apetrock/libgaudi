#pragma once

/// Joint least-squares `(K, k)`: tangent-point energy in Lie sphere form.
///
/// Canal section `Σ_k = k p(K) + π(K,N)`. Residuals:
///   fit  `(κ_N − k_s)`,  geodesic `κ_B`,  optional contact `G_k = −⟨Σ_s,Σ_t⟩`.
/// At best fit `k*`: `TP = Σ W (k*)² + Σ w (κ_N−k*)² + Σ w κ_B²`.
/// Residual stack `E = ‖r‖²` → dense LM / `JᵀJ` on `(x,k)`.
///
/// Sympy: `scripts/sympy/lie_tp_joint_ls.py`. MATH.md §18.9.5.

#include "gaudi/albers/chord_contact_energy.hpp"
#include "gaudi/albers/lie_sphere.hpp"
#include "gaudi/albers/mobius_knot_energy.hpp"
#include "gaudi/arp/arp.h"
#include "gaudi/calder/tree_code.hpp"
#include "gaudi/common.h"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace gaudi {
namespace albers {

struct lie_tp_parts {
  real E = 0;
  real fit = 0;
  real geo = 0;
  real local = 0;
  real tp_pair = 0;
  real contact = 0;
  real scale = 1;
};

struct lie_tp_frame {
  std::vector<real> kappa;
  std::vector<vec3> T;
  std::vector<vec3> N;
  std::vector<vec3> B;
  std::vector<real> ell;
};

inline void lie_tp_frenet_TNB(const std::vector<vec3> &x, int n0,
                             lie_tp_frame &f, real kappa_floor = real(1e-4)) {
  chord_discrete_frenet(x, n0, f.kappa, f.N, kappa_floor);
  chord_tangents(x, n0, f.T);
  const int n = static_cast<int>(x.size());
  f.B.resize(static_cast<size_t>(n));
  f.ell.resize(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    f.ell[static_cast<size_t>(i)] = mobius_edge_weight(x, i, n0);
    vec3 B = f.T[static_cast<size_t>(i)].cross(f.N[static_cast<size_t>(i)]);
    const real bn = B.norm();
    if (bn > real(1e-14)) {
      f.B[static_cast<size_t>(i)] = B / bn;
    } else {
      vec3 helper(0, 0, 1);
      if (std::abs(f.T[static_cast<size_t>(i)].dot(helper)) > real(0.9))
        helper = vec3(0, 1, 0);
      B = f.T[static_cast<size_t>(i)].cross(helper);
      const real bn2 = B.norm();
      f.B[static_cast<size_t>(i)] =
          bn2 > real(1e-15) ? (B / bn2).eval() : vec3(0, 0, 1);
      f.N[static_cast<size_t>(i)] =
          f.B[static_cast<size_t>(i)].cross(f.T[static_cast<size_t>(i)]);
    }
  }
}

/// Floor on chord length². Returning weight 0 at coincidence dropped colliding
/// pairs from E (a false well LM could jump into). Keep a tiny positive d² so
/// the β=4 wall stays infinite as |d|→0 instead of vanishing.
inline real lie_tp_d2_floor() { return real(1e-24); }

inline real lie_tp_pair_weight(real d2, real ws, real wt, real beta) {
  const real d2s = std::max(d2, lie_tp_d2_floor());
  return std::pow(d2s, real(0.5) * (real(4) - beta)) * ws * wt;
}

inline real lie_tp_contact_weight(real d2, real ws, real wt) {
  const real d2s = std::max(d2, lie_tp_d2_floor());
  return ws * wt / d2s;
}

inline real lie_tp_G(real ks, real kt, const vec3 &Ns, const vec3 &Nt,
                     const vec3 &d) {
  const real d2 = d.squaredNorm();
  return real(0.5) * ks * kt * d2 + ks * Nt.dot(d) - kt * Ns.dot(d) + real(1) -
         Ns.dot(Nt);
}

/// Accumulate energy parts; optionally fill `k_star` and `W`.
inline lie_tp_parts lie_tp_accumulate(const std::vector<vec3> &x,
                                      const std::vector<real> &k, int n0 = 0,
                                      real beta = real(4),
                                      int skip_adjacent = 1, real mu = real(1),
                                      real lam = real(0),
                                      std::vector<real> *k_star = nullptr,
                                      std::vector<real> *W_out = nullptr) {
  lie_tp_frame f;
  lie_tp_frenet_TNB(x, n0, f);
  const int n = static_cast<int>(x.size());
  std::vector<real> W(static_cast<size_t>(n), real(0));
  std::vector<real> num(static_cast<size_t>(n), real(0));
  lie_tp_parts out;

  for (int s = 0; s < n; ++s) {
    for (int t = 0; t < n; ++t) {
      if (s == t || mobius_pair_skip(s, t, n, skip_adjacent, n0))
        continue;
      const vec3 d = x[static_cast<size_t>(t)] - x[static_cast<size_t>(s)];
      const real d2 = d.squaredNorm();
      const real d2s = std::max(d2, lie_tp_d2_floor());
      const real w = lie_tp_pair_weight(d2s, f.ell[static_cast<size_t>(s)],
                                        f.ell[static_cast<size_t>(t)], beta);
      if (w <= real(0))
        continue;
      // Exact coincidence: N·d = 0 so κ_N from the chord formula vanishes —
      // inject an isotropic 1/d² wall so the pair cannot drop out of E.
      const real kN =
          d2 < lie_tp_d2_floor()
              ? (real(1) / std::sqrt(lie_tp_d2_floor()))
              : (real(2) * f.N[static_cast<size_t>(s)].dot(d) / d2s);
      const real kB =
          d2 < lie_tp_d2_floor()
              ? real(0)
              : (real(2) * f.B[static_cast<size_t>(s)].dot(d) / d2s);
      W[static_cast<size_t>(s)] += w;
      num[static_cast<size_t>(s)] += w * kN;
      const real dk = kN - k[static_cast<size_t>(s)];
      out.fit += w * dk * dk;
      out.geo += w * kB * kB;
      out.tp_pair += w * (kN * kN + kB * kB);
      if (lam != real(0)) {
        const real G =
            lie_tp_G(k[static_cast<size_t>(s)], k[static_cast<size_t>(t)],
                     f.N[static_cast<size_t>(s)], f.N[static_cast<size_t>(t)],
                     d);
        const real wt = lie_tp_contact_weight(
            d2s, f.ell[static_cast<size_t>(s)], f.ell[static_cast<size_t>(t)]);
        out.contact += wt * G * G;
      }
    }
  }

  for (int s = 0; s < n; ++s)
    out.local += W[static_cast<size_t>(s)] * k[static_cast<size_t>(s)] *
                 k[static_cast<size_t>(s)];

  if (k_star) {
    k_star->assign(static_cast<size_t>(n), real(0));
    for (int s = 0; s < n; ++s)
      if (W[static_cast<size_t>(s)] > real(1e-30))
        (*k_star)[static_cast<size_t>(s)] =
            num[static_cast<size_t>(s)] / W[static_cast<size_t>(s)];
  }
  if (W_out)
    *W_out = std::move(W);

  real L = 0;
  for (real e : f.ell)
    L += e;
  out.scale = L > real(1e-15) ? std::pow(L, beta - real(4)) : real(1);
  out.E = out.scale * (out.fit + mu * out.geo) + lam * out.contact;
  return out;
}

inline lie_tp_parts lie_tp_energy(const std::vector<vec3> &x,
                                  const std::vector<real> &k, int n0 = 0,
                                  real beta = real(4), int skip_adjacent = 1,
                                  real mu = real(1), real lam = real(0)) {
  return lie_tp_accumulate(x, k, n0, beta, skip_adjacent, mu, lam);
}

inline std::vector<real> lie_tp_best_fit_k(const std::vector<vec3> &x,
                                           int n0 = 0, real beta = real(4),
                                           int skip_adjacent = 1) {
  std::vector<real> k(x.size(), real(0)), k_star;
  lie_tp_accumulate(x, k, n0, beta, skip_adjacent, real(1), real(0), &k_star);
  return k_star;
}

inline std::vector<real>
lie_tp_grad_k_fd(const std::vector<vec3> &x, const std::vector<real> &k,
                 int n0 = 0, real beta = real(4), int skip_adjacent = 1,
                 real mu = real(1), real lam = real(0), real h = real(1e-6)) {
  const int n = static_cast<int>(k.size());
  std::vector<real> g(static_cast<size_t>(n), real(0));
  for (int i = 0; i < n; ++i) {
    std::vector<real> kp = k, km = k;
    kp[static_cast<size_t>(i)] += h;
    km[static_cast<size_t>(i)] -= h;
    g[static_cast<size_t>(i)] =
        (lie_tp_energy(x, kp, n0, beta, skip_adjacent, mu, lam).E -
         lie_tp_energy(x, km, n0, beta, skip_adjacent, mu, lam).E) /
        (real(2) * h);
  }
  return g;
}

/// Analytic `∂E/∂k` (fit + contact; geo independent of `k`).
inline std::vector<real>
lie_tp_grad_k(const std::vector<vec3> &x, const std::vector<real> &k,
              int n0 = 0, real beta = real(4), int skip_adjacent = 1,
              real mu = real(1), real lam = real(0)) {
  (void)mu;
  lie_tp_frame f;
  lie_tp_frenet_TNB(x, n0, f);
  const int n = static_cast<int>(x.size());
  real L = 0;
  for (real e : f.ell)
    L += e;
  const real scale = L > real(1e-15) ? std::pow(L, beta - real(4)) : real(1);
  std::vector<real> g(static_cast<size_t>(n), real(0));
  for (int s = 0; s < n; ++s) {
    for (int t = 0; t < n; ++t) {
      if (s == t || mobius_pair_skip(s, t, n, skip_adjacent, n0))
        continue;
      const vec3 d = x[static_cast<size_t>(t)] - x[static_cast<size_t>(s)];
      const real d2 = d.squaredNorm();
      const real w = lie_tp_pair_weight(d2, f.ell[static_cast<size_t>(s)],
                                        f.ell[static_cast<size_t>(t)], beta);
      if (w <= real(0))
        continue;
      const real kN =
          real(2) * f.N[static_cast<size_t>(s)].dot(d) / d2;
      g[static_cast<size_t>(s)] +=
          scale * w * real(-2) *
          (kN - k[static_cast<size_t>(s)]);
      if (lam != real(0)) {
        const real wt = lie_tp_contact_weight(
            d2, f.ell[static_cast<size_t>(s)], f.ell[static_cast<size_t>(t)]);
        const real G =
            lie_tp_G(k[static_cast<size_t>(s)], k[static_cast<size_t>(t)],
                     f.N[static_cast<size_t>(s)], f.N[static_cast<size_t>(t)],
                     d);
        const real dG_dks =
            real(0.5) * k[static_cast<size_t>(t)] * d2 +
            f.N[static_cast<size_t>(t)].dot(d);
        const real dG_dkt =
            real(0.5) * k[static_cast<size_t>(s)] * d2 -
            f.N[static_cast<size_t>(s)].dot(d);
        g[static_cast<size_t>(s)] += real(2) * lam * wt * G * dG_dks;
        g[static_cast<size_t>(t)] += real(2) * lam * wt * G * dG_dkt;
      }
    }
  }
  return g;
}

/// Analytic `∂r/∂k` (`m×n`) in `stack_residuals` order. Returns `(r, Jk)`.
inline std::pair<std::vector<real>, Eigen::MatrixXd>
lie_tp_jacobian_k(const std::vector<vec3> &x, const std::vector<real> &k,
                  int n0 = 0, real beta = real(4), int skip_adjacent = 1,
                  real mu = real(1), real lam = real(0),
                  real scale = real(-1)) {
  lie_tp_frame f;
  lie_tp_frenet_TNB(x, n0, f);
  const int n = static_cast<int>(x.size());
  real L = 0;
  for (real e : f.ell)
    L += e;
  if (!(scale >= real(0)))
    scale = L > real(1e-15) ? std::pow(L, beta - real(4)) : real(1);

  // Count residuals, then fill (avoids vector-of-Eigen rows).
  int m = 0;
  for (int s = 0; s < n; ++s) {
    for (int t = 0; t < n; ++t) {
      if (s == t || mobius_pair_skip(s, t, n, skip_adjacent, n0))
        continue;
      const vec3 d = x[static_cast<size_t>(t)] - x[static_cast<size_t>(s)];
      const real d2 = d.squaredNorm();
      const real w = lie_tp_pair_weight(d2, f.ell[static_cast<size_t>(s)],
                                        f.ell[static_cast<size_t>(t)], beta);
      if (w <= real(0))
        continue;
      m += 2;
      if (lam != real(0))
        ++m;
    }
  }
  std::vector<real> r(static_cast<size_t>(m), real(0));
  Eigen::MatrixXd Jk = Eigen::MatrixXd::Zero(m, n);
  const real sqrt_mu = std::sqrt(std::max(mu, real(0)));
  int row = 0;
  for (int s = 0; s < n; ++s) {
    for (int t = 0; t < n; ++t) {
      if (s == t || mobius_pair_skip(s, t, n, skip_adjacent, n0))
        continue;
      const vec3 d = x[static_cast<size_t>(t)] - x[static_cast<size_t>(s)];
      const real d2 = d.squaredNorm();
      const real w = lie_tp_pair_weight(d2, f.ell[static_cast<size_t>(s)],
                                        f.ell[static_cast<size_t>(t)], beta);
      if (w <= real(0))
        continue;
      const real kN =
          real(2) * f.N[static_cast<size_t>(s)].dot(d) / d2;
      const real kB =
          real(2) * f.B[static_cast<size_t>(s)].dot(d) / d2;
      const real sw = std::sqrt(std::max(scale * w, real(0)));
      Jk(row, s) = -sw;
      r[static_cast<size_t>(row)] = sw * (kN - k[static_cast<size_t>(s)]);
      ++row;
      r[static_cast<size_t>(row)] = sw * sqrt_mu * kB;
      ++row;
      if (lam != real(0)) {
        const real wt = lie_tp_contact_weight(
            d2, f.ell[static_cast<size_t>(s)], f.ell[static_cast<size_t>(t)]);
        const real cg = std::sqrt(std::max(lam * wt, real(0)));
        const real G =
            lie_tp_G(k[static_cast<size_t>(s)], k[static_cast<size_t>(t)],
                     f.N[static_cast<size_t>(s)], f.N[static_cast<size_t>(t)],
                     d);
        Jk(row, s) = cg * (real(0.5) * k[static_cast<size_t>(t)] * d2 +
                           f.N[static_cast<size_t>(t)].dot(d));
        Jk(row, t) = cg * (real(0.5) * k[static_cast<size_t>(s)] * d2 -
                           f.N[static_cast<size_t>(s)].dot(d));
        r[static_cast<size_t>(row)] = cg * G;
        ++row;
      }
    }
  }
  return {std::move(r), std::move(Jk)};
}

inline std::vector<vec3>
lie_tp_grad_x_fd(const std::vector<vec3> &x, const std::vector<real> &k,
                 int n0 = 0, real beta = real(4), int skip_adjacent = 1,
                 real mu = real(1), real lam = real(0), real h = real(1e-6)) {
  const int n = static_cast<int>(x.size());
  std::vector<vec3> g(static_cast<size_t>(n), vec3::Zero());
  for (int i = 0; i < n; ++i) {
    for (int a = 0; a < 3; ++a) {
      std::vector<vec3> xp = x, xm = x;
      xp[static_cast<size_t>(i)][a] += h;
      xm[static_cast<size_t>(i)][a] -= h;
      g[static_cast<size_t>(i)][a] =
          (lie_tp_energy(xp, k, n0, beta, skip_adjacent, mu, lam).E -
           lie_tp_energy(xm, k, n0, beta, skip_adjacent, mu, lam).E) /
          (real(2) * h);
    }
  }
  return g;
}

/// One Armijo step on `(x,k)`; blends `k` toward `k*` then descends. Returns
/// `(E0, E1)`.
inline std::pair<real, real>
lie_tp_flow_step(std::vector<vec3> &x, std::vector<real> &k, int n0 = 0,
                 real beta = real(4), real mu = real(1), real lam = real(0),
                 real dt_x = real(3e-3), real dt_k = real(8e-3),
                 real k_lo = real(0.2), real k_hi = real(5),
                 int skip_adjacent = 1) {
  const real E0 = lie_tp_energy(x, k, n0, beta, skip_adjacent, mu, lam).E;

  {
    const auto k_star = lie_tp_best_fit_k(x, n0, beta, skip_adjacent);
    for (size_t i = 0; i < k.size(); ++i)
      k[i] = real(0.5) * k[i] + real(0.5) * k_star[i];
  }

  {
    const auto gk = lie_tp_grad_k(x, k, n0, beta, skip_adjacent, mu, lam);
    real step = dt_k;
    std::vector<real> best = k;
    real E_best = lie_tp_energy(x, k, n0, beta, skip_adjacent, mu, lam).E;
    for (int bt = 0; bt < 8; ++bt) {
      std::vector<real> trial = k;
      for (size_t i = 0; i < trial.size(); ++i)
        trial[i] = std::clamp(k[i] - step * gk[i], k_lo, k_hi);
      const real E1 =
          lie_tp_energy(x, trial, n0, beta, skip_adjacent, mu, lam).E;
      if (E1 < E_best) {
        best = std::move(trial);
        E_best = E1;
        break;
      }
      step *= real(0.5);
    }
    k = std::move(best);
  }

  {
    const auto gx =
        lie_tp_grad_x_fd(x, k, n0, beta, skip_adjacent, mu, lam);
    real step = dt_x;
    std::vector<vec3> best = x;
    real E_best = lie_tp_energy(x, k, n0, beta, skip_adjacent, mu, lam).E;
    for (int bt = 0; bt < 8; ++bt) {
      std::vector<vec3> trial = x;
      vec3 mean = vec3::Zero();
      for (size_t i = 0; i < trial.size(); ++i) {
        trial[i] -= step * gx[i];
        mean += trial[i];
      }
      mean /= real(trial.size());
      for (auto &p : trial)
        p -= mean;
      const real E1 =
          lie_tp_energy(trial, k, n0, beta, skip_adjacent, mu, lam).E;
      if (E1 < E_best) {
        best = std::move(trial);
        E_best = E1;
        break;
      }
      step *= real(0.5);
    }
    x = std::move(best);
  }

  const real E1 = lie_tp_energy(x, k, n0, beta, skip_adjacent, mu, lam).E;
  return {E0, E1};
}

/// Weighted residual stack with `E = ‖r‖²` (lagged `scale` optional).
inline std::vector<real>
lie_tp_stack_residuals(const std::vector<vec3> &x, const std::vector<real> &k,
                       int n0 = 0, real beta = real(4), int skip_adjacent = 1,
                       real mu = real(1), real lam = real(0),
                       real scale = real(-1)) {
  lie_tp_frame f;
  lie_tp_frenet_TNB(x, n0, f);
  const int n = static_cast<int>(x.size());
  real L = 0;
  for (real e : f.ell)
    L += e;
  if (!(scale >= real(0)))
    scale = L > real(1e-15) ? std::pow(L, beta - real(4)) : real(1);

  std::vector<real> r;
  r.reserve(static_cast<size_t>(2 * n * n));
  const real sqrt_mu = std::sqrt(std::max(mu, real(0)));
  for (int s = 0; s < n; ++s) {
    for (int t = 0; t < n; ++t) {
      if (s == t || mobius_pair_skip(s, t, n, skip_adjacent, n0))
        continue;
      const vec3 d = x[static_cast<size_t>(t)] - x[static_cast<size_t>(s)];
      const real d2 = d.squaredNorm();
      const real d2s = std::max(d2, lie_tp_d2_floor());
      const real w = lie_tp_pair_weight(d2s, f.ell[static_cast<size_t>(s)],
                                        f.ell[static_cast<size_t>(t)], beta);
      if (w <= real(0))
        continue;
      const real kN =
          d2 < lie_tp_d2_floor()
              ? (real(1) / std::sqrt(lie_tp_d2_floor()))
              : (real(2) * f.N[static_cast<size_t>(s)].dot(d) / d2s);
      const real kB =
          d2 < lie_tp_d2_floor()
              ? real(0)
              : (real(2) * f.B[static_cast<size_t>(s)].dot(d) / d2s);
      const real sw = std::sqrt(std::max(scale * w, real(0)));
      r.push_back(sw * (kN - k[static_cast<size_t>(s)]));
      r.push_back(sw * sqrt_mu * kB);
      if (lam != real(0)) {
        const real wt = lie_tp_contact_weight(
            d2s, f.ell[static_cast<size_t>(s)], f.ell[static_cast<size_t>(t)]);
        const real G =
            lie_tp_G(k[static_cast<size_t>(s)], k[static_cast<size_t>(t)],
                     f.N[static_cast<size_t>(s)], f.N[static_cast<size_t>(t)],
                     d);
        r.push_back(std::sqrt(std::max(lam * wt, real(0))) * G);
      }
    }
  }
  return r;
}

inline void lie_tp_pack_state(const std::vector<vec3> &x,
                              const std::vector<real> &k,
                              Eigen::VectorXd &u) {
  const int n = static_cast<int>(x.size());
  u.resize(4 * n);
  for (int i = 0; i < n; ++i) {
    u(3 * i + 0) = x[static_cast<size_t>(i)][0];
    u(3 * i + 1) = x[static_cast<size_t>(i)][1];
    u(3 * i + 2) = x[static_cast<size_t>(i)][2];
  }
  for (int i = 0; i < n; ++i)
    u(3 * n + i) = k[static_cast<size_t>(i)];
}

inline void lie_tp_unpack_state(const Eigen::VectorXd &u, int n,
                                std::vector<vec3> &x, std::vector<real> &k) {
  x.resize(static_cast<size_t>(n));
  k.resize(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    x[static_cast<size_t>(i)] =
        vec3(u(3 * i + 0), u(3 * i + 1), u(3 * i + 2));
  for (int i = 0; i < n; ++i)
    k[static_cast<size_t>(i)] = u(3 * n + i);
}

struct lie_tp_lm_info {
  real E0 = 0;
  real E1 = 0;
  bool accepted = false;
  real alpha = 0;
  int nres = 0;
};

/// One dense LM / `JᵀJ` step on `(x,k)`: FD `∂r/∂x`, analytic `∂r/∂k`.
inline lie_tp_lm_info
lie_tp_lm_step(std::vector<vec3> &x, std::vector<real> &k, int n0 = 0,
               real beta = real(4), real mu = real(1), real lam = real(0),
               real lm_lambda = real(1e-2), real k_lo = real(0.2),
               real k_hi = real(5), int skip_adjacent = 1,
               real h = real(1e-6)) {
  lie_tp_lm_info info;
  const int n = static_cast<int>(x.size());
  info.E0 = lie_tp_energy(x, k, n0, beta, skip_adjacent, mu, lam).E;

  real L = 0;
  {
    lie_tp_frame f;
    lie_tp_frenet_TNB(x, n0, f);
    for (real e : f.ell)
      L += e;
  }
  const real scale = L > real(1e-15) ? std::pow(L, beta - real(4)) : real(1);
  const std::vector<real> r0 = lie_tp_stack_residuals(
      x, k, n0, beta, skip_adjacent, mu, lam, scale);
  info.nres = static_cast<int>(r0.size());
  const int m = info.nres;
  const int nd = 4 * n;
  if (m == 0 || nd == 0) {
    info.E1 = info.E0;
    return info;
  }

  Eigen::MatrixXd J = Eigen::MatrixXd::Zero(m, nd);
  Eigen::VectorXd u0;
  lie_tp_pack_state(x, k, u0);
  // Position columns: FD
  for (int j = 0; j < 3 * n; ++j) {
    Eigen::VectorXd up = u0, um = u0;
    up(j) += h;
    um(j) -= h;
    std::vector<vec3> xp, xm;
    std::vector<real> kp, km;
    lie_tp_unpack_state(up, n, xp, kp);
    lie_tp_unpack_state(um, n, xm, km);
    const auto rp = lie_tp_stack_residuals(xp, kp, n0, beta, skip_adjacent, mu,
                                           lam, scale);
    const auto rm = lie_tp_stack_residuals(xm, km, n0, beta, skip_adjacent, mu,
                                           lam, scale);
    const int m_use = std::min({m, static_cast<int>(rp.size()),
                                static_cast<int>(rm.size())});
    for (int i = 0; i < m_use; ++i)
      J(i, j) = (rp[static_cast<size_t>(i)] - rm[static_cast<size_t>(i)]) /
                (real(2) * h);
  }
  // Curvature columns: analytic ∂r/∂k
  {
    const auto jk =
        lie_tp_jacobian_k(x, k, n0, beta, skip_adjacent, mu, lam, scale);
    const int m_use = std::min(m, static_cast<int>(jk.second.rows()));
    if (m_use > 0)
      J.block(0, 3 * n, m_use, n) = jk.second.topRows(m_use);
  }

  Eigen::VectorXd rvec(m);
  for (int i = 0; i < m; ++i)
    rvec(i) = r0[static_cast<size_t>(i)];

  Eigen::MatrixXd JTJ = J.transpose() * J;
  for (int i = 0; i < nd; ++i) {
    const real d = JTJ(i, i);
    JTJ(i, i) += lm_lambda * std::max(d, real(1e-8));
  }
  const Eigen::VectorXd rhs = -(J.transpose() * rvec);
  Eigen::VectorXd delta = JTJ.ldlt().solve(rhs);
  if (!delta.allFinite()) {
    info.E1 = info.E0;
    return info;
  }

  std::vector<vec3> best_x = x;
  std::vector<real> best_k = k;
  real E_best = info.E0;
  real alpha = real(1);
  for (int bt = 0; bt < 10; ++bt) {
    Eigen::VectorXd u1 = u0 + alpha * delta;
    std::vector<vec3> trial_x;
    std::vector<real> trial_k;
    lie_tp_unpack_state(u1, n, trial_x, trial_k);
    vec3 mean = vec3::Zero();
    for (const auto &p : trial_x)
      mean += p;
    mean /= real(n);
    for (auto &p : trial_x)
      p -= mean;
    for (real &kv : trial_k)
      kv = std::clamp(kv, k_lo, k_hi);
    const real E1 =
        lie_tp_energy(trial_x, trial_k, n0, beta, skip_adjacent, mu, lam).E;
    if (E1 < E_best) {
      best_x = std::move(trial_x);
      best_k = std::move(trial_k);
      E_best = E1;
      info.accepted = true;
      info.alpha = alpha;
      break;
    }
    alpha *= real(0.5);
  }

  x = std::move(best_x);
  k = std::move(best_k);
  info.E1 = E_best;
  return info;
}

/// Barnes–Hut gather of fit+geo (+ contact) on a point AABB tree.
/// Far clusters: monopole at mass-weighted COM with mean `k`/`N`.
/// `bh_eps ≤ 0` → dense `lie_tp_energy`.
inline lie_tp_parts lie_tp_energy_bh(const std::vector<vec3> &x,
                                     const std::vector<real> &k, int n0 = 0,
                                     real beta = real(4), int skip_adjacent = 1,
                                     real mu = real(1), real lam = real(0),
                                     real bh_eps = real(0)) {
  if (bh_eps <= real(0))
    return lie_tp_energy(x, k, n0, beta, skip_adjacent, mu, lam);

  lie_tp_frame f;
  lie_tp_frenet_TNB(x, n0, f);
  const int n = static_cast<int>(x.size());
  if (n < 2)
    return lie_tp_energy(x, k, n0, beta, skip_adjacent, mu, lam);

  real L = 0;
  for (real e : f.ell)
    L += e;
  const real scale = L > real(1e-15) ? std::pow(L, beta - real(4)) : real(1);

  std::vector<index_t> adj(static_cast<size_t>(n)), ids(static_cast<size_t>(n));
  std::vector<real> mass = f.ell;
  std::vector<vec3> mx(static_cast<size_t>(n));
  std::vector<vec3> mN(static_cast<size_t>(n));
  std::vector<real> mk(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    adj[static_cast<size_t>(i)] = static_cast<index_t>(i);
    ids[static_cast<size_t>(i)] = static_cast<index_t>(i);
    mx[static_cast<size_t>(i)] = mass[static_cast<size_t>(i)] * x[static_cast<size_t>(i)];
    mN[static_cast<size_t>(i)] = mass[static_cast<size_t>(i)] * f.N[static_cast<size_t>(i)];
    mk[static_cast<size_t>(i)] = mass[static_cast<size_t>(i)] * k[static_cast<size_t>(i)];
  }

  arp::T1::ptr tree = arp::T1::create(adj, x, 12);
  if (!tree || tree->internal_nodes_.empty())
    return lie_tp_energy(x, k, n0, beta, skip_adjacent, mu, lam);

  calder::fast_summation<arp::T1> sum(*tree);
  sum.bind(calder::scalar_datum::create(ids, mass));
  sum.bind(calder::vec3_datum::create(ids, mx));
  sum.bind(calder::vec3_datum::create(ids, mN));
  sum.bind(calder::scalar_datum::create(ids, mk));
  for (auto &d : sum.__data)
    d->pyramid(*tree);
  const auto &data = sum.__data;

  lie_tp_parts out;
  out.scale = scale;

  auto accum = [&](int s, const vec3 &xt, real wt, real kt, const vec3 &Nt) {
    const vec3 d = xt - x[static_cast<size_t>(s)];
    const real d2 = d.squaredNorm();
    const real w =
        lie_tp_pair_weight(d2, f.ell[static_cast<size_t>(s)], wt, beta);
    if (w <= real(0))
      return;
    const real kN = real(2) * f.N[static_cast<size_t>(s)].dot(d) / d2;
    const real kB = real(2) * f.B[static_cast<size_t>(s)].dot(d) / d2;
    const real dk = kN - k[static_cast<size_t>(s)];
    out.fit += w * dk * dk;
    out.geo += w * kB * kB;
    if (lam != real(0)) {
      const real wtc =
          lie_tp_contact_weight(d2, f.ell[static_cast<size_t>(s)], wt);
      const real G =
          lie_tp_G(k[static_cast<size_t>(s)], kt, f.N[static_cast<size_t>(s)],
                   Nt, d);
      out.contact += wtc * G * G;
    }
  };

  for (int s = 0; s < n; ++s) {
    calder::traverse_bh_opening(
        *tree, static_cast<index_t>(s), x[static_cast<size_t>(s)], bh_eps,
        [&](index_t node_id, index_t, const vec3 &) {
          const real M =
              calder::get_data<real>(calder::BRANCH, node_id, 0, data);
          if (!(M > real(0)))
            return;
          const vec3 COM =
              calder::get_data<vec3>(calder::BRANCH, node_id, 1, data) / M;
          vec3 Nsum =
              calder::get_data<vec3>(calder::BRANCH, node_id, 2, data);
          const real nn = Nsum.norm();
          if (nn > real(1e-15))
            Nsum /= nn;
          const real k_mean =
              calder::get_data<real>(calder::BRANCH, node_id, 3, data) / M;
          accum(s, COM, M, k_mean, Nsum);
        },
        [&](index_t leaf_id, index_t, index_t, const vec3 &) {
          const index_t orig = tree->get_index(leaf_id);
          const int t = static_cast<int>(orig);
          if (t < 0 || t >= n)
            return;
          if (t == s || mobius_pair_skip(s, t, n, skip_adjacent, n0))
            return;
          accum(s, x[static_cast<size_t>(t)], f.ell[static_cast<size_t>(t)],
                k[static_cast<size_t>(t)], f.N[static_cast<size_t>(t)]);
        });
  }

  out.E = scale * (out.fit + mu * out.geo) + lam * out.contact;
  return out;
}

} // namespace albers
} // namespace gaudi
