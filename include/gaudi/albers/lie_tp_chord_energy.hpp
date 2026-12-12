#pragma once

/// Chord-normal TP as Lie-sphere leaves + contact residual.
///
/// Leaf at s through t (not Frenet):
///   n_st = normalize(d − (d·T_s) T_s)
///   κ_st = 2 |d × T_s| / |d|²
///   Σ_st = κ P(x_s) + π(x_s, n_st)
///
/// Per-vertex fit (MATH §18.9.5 identity, TP κ instead of Frenet canal):
///   k*_s = (Σ_t w κ_st) / W_s
///   n*_s = normalize(Σ_t w n_st)
///   Σ_s  = k*_s P + π(n*_s)
///
/// Energy:
///   E = Σ w κ² + λ Σ w̃ G²
///   G = −⟨Σ_s, Σ_t⟩
///
/// Same-comp pairs ON for fit/TP (U→circle). Contact G cross-only on links.
/// Freeze T in ∇. Douglas H^{1/2} step; RMS pin only (no tangential strip).
///
/// Sympy: `scripts/sympy/lie_tp_chord_energy.py`.

#include "gaudi/albers/lie_sphere.hpp"
#include "gaudi/albers/lie_sphere_tree.hpp"
#include "gaudi/albers/lie_tp_joint_ls.hpp"
#include "gaudi/albers/mobius_knot_energy.hpp"
#include "gaudi/common.h"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace gaudi {
namespace albers {

inline real lie_tp_chord_d2_floor() { return real(1e-24); }

/// Fit/TP skip: all non-adjacent (same + cross).
inline bool lie_tp_chord_pair_skip(int i, int j, int n, int skip_adjacent,
                                   int n0) {
  return mobius_pair_skip(i, j, n, skip_adjacent, n0) || (i == j);
}

/// Contact G skip: cross-only when `n0>0`.
inline bool lie_tp_chord_contact_skip(int i, int j, int n, int skip_adjacent,
                                      int n0) {
  if (i == j)
    return true;
  if (n0 > 0 && (i < n0) == (j < n0))
    return true;
  return mobius_pair_skip(i, j, n, skip_adjacent, n0);
}

inline vec3 lie_tp_chord_normal(const vec3 &T, const vec3 &d) {
  vec3 n = d - d.dot(T) * T;
  const real nn = n.norm();
  if (nn < real(1e-15)) {
    vec3 helper(0, 0, 1);
    if (std::abs(T.dot(helper)) > real(0.9))
      helper = vec3(0, 1, 0);
    n = T.cross(helper);
    const real nn2 = n.norm();
    return nn2 > real(1e-15) ? (n / nn2).eval() : vec3(0, 0, 1);
  }
  return n / nn;
}

inline real lie_tp_chord_kappa(const vec3 &T, const vec3 &d) {
  const real d2 = std::max(d.squaredNorm(), lie_tp_chord_d2_floor());
  return real(2) * d.cross(T).norm() / d2;
}

inline vec6 lie_tp_chord_sphere(const vec3 &x_s, const vec3 &T_s,
                                const vec3 &x_t, vec3 *n_out = nullptr,
                                real *kappa_out = nullptr) {
  const vec3 d = x_t - x_s;
  const vec3 n = lie_tp_chord_normal(T_s, d);
  const real kappa = lie_tp_chord_kappa(T_s, d);
  if (n_out)
    *n_out = n;
  if (kappa_out)
    *kappa_out = kappa;
  return lie_curvature_sphere(x_s, n, kappa);
}

struct lie_tp_chord_fit {
  std::vector<real> k_star;
  std::vector<vec3> n_star;
  std::vector<real> W;
  std::vector<real> ell;
};

inline lie_tp_chord_fit
lie_tp_chord_fit_spheres(const std::vector<vec3> &x,
                         const std::vector<vec3> &T, int n0 = 0,
                         int skip_adjacent = 1, real beta = real(4)) {
  const int n = static_cast<int>(x.size());
  lie_tp_chord_fit f;
  f.k_star.assign(static_cast<size_t>(n), real(0));
  f.n_star.assign(static_cast<size_t>(n), vec3::Zero());
  f.W.assign(static_cast<size_t>(n), real(0));
  f.ell.resize(static_cast<size_t>(n));
  std::vector<real> k_num(static_cast<size_t>(n), real(0));
  std::vector<vec3> n_acc(static_cast<size_t>(n), vec3::Zero());
  for (int i = 0; i < n; ++i)
    f.ell[static_cast<size_t>(i)] = mobius_edge_weight(x, i, n0);

  for (int s = 0; s < n; ++s) {
    for (int t = 0; t < n; ++t) {
      if (lie_tp_chord_pair_skip(s, t, n, skip_adjacent, n0))
        continue;
      const vec3 d =
          x[static_cast<size_t>(t)] - x[static_cast<size_t>(s)];
      const real d2 = d.squaredNorm();
      const real d2s = std::max(d2, lie_tp_chord_d2_floor());
      const real ww = lie_tp_pair_weight(d2s, f.ell[static_cast<size_t>(s)],
                                         f.ell[static_cast<size_t>(t)], beta);
      if (ww <= real(0))
        continue;
      const real kap = lie_tp_chord_kappa(T[static_cast<size_t>(s)], d);
      vec3 nn = lie_tp_chord_normal(T[static_cast<size_t>(s)], d);
      f.W[static_cast<size_t>(s)] += ww;
      k_num[static_cast<size_t>(s)] += ww * kap;
      if (n_acc[static_cast<size_t>(s)].dot(nn) < real(0))
        nn = -nn;
      n_acc[static_cast<size_t>(s)] += ww * nn;
    }
  }
  for (int s = 0; s < n; ++s) {
    if (f.W[static_cast<size_t>(s)] > real(1e-30))
      f.k_star[static_cast<size_t>(s)] =
          k_num[static_cast<size_t>(s)] / f.W[static_cast<size_t>(s)];
    const real nn = n_acc[static_cast<size_t>(s)].norm();
    if (nn > real(1e-15)) {
      f.n_star[static_cast<size_t>(s)] =
          n_acc[static_cast<size_t>(s)] / nn;
    } else {
      f.n_star[static_cast<size_t>(s)] =
          lie_tp_chord_normal(T[static_cast<size_t>(s)], vec3(0, 1, 0));
    }
  }
  return f;
}

/// Dense E with explicit tangents (freeze T in ∇).
inline real lie_tp_chord_energy_T(const std::vector<vec3> &x,
                                  const std::vector<vec3> &T, int n0 = 0,
                                  int skip_adjacent = 1, real beta = real(4),
                                  real lam = real(0.25)) {
  const int n = static_cast<int>(x.size());
  if (n < 3)
    return real(0);
  const lie_tp_chord_fit fit =
      lie_tp_chord_fit_spheres(x, T, n0, skip_adjacent, beta);

  real E_tp = 0;
  real E_g = 0;
  for (int s = 0; s < n; ++s) {
    for (int t = 0; t < n; ++t) {
      if (lie_tp_chord_pair_skip(s, t, n, skip_adjacent, n0))
        continue;
      const vec3 d =
          x[static_cast<size_t>(t)] - x[static_cast<size_t>(s)];
      const real d2 = d.squaredNorm();
      const real d2s = std::max(d2, lie_tp_chord_d2_floor());
      const real ww = lie_tp_pair_weight(d2s, fit.ell[static_cast<size_t>(s)],
                                         fit.ell[static_cast<size_t>(t)], beta);
      const real kap = lie_tp_chord_kappa(T[static_cast<size_t>(s)], d);
      E_tp += ww * kap * kap;
      if (lam != real(0) &&
          !lie_tp_chord_contact_skip(s, t, n, skip_adjacent, n0)) {
        const real G = lie_tp_G(
            fit.k_star[static_cast<size_t>(s)],
            fit.k_star[static_cast<size_t>(t)],
            fit.n_star[static_cast<size_t>(s)],
            fit.n_star[static_cast<size_t>(t)], d);
        const real wt = lie_tp_contact_weight(
            d2s, fit.ell[static_cast<size_t>(s)],
            fit.ell[static_cast<size_t>(t)]);
        E_g += wt * G * G;
      }
    }
  }
  return E_tp + lam * E_g;
}

/// Legacy `p` maps to β via pair weight; prefer `beta`+`lam`.
inline real lie_tp_chord_energy(const std::vector<vec3> &x, int n0 = 0,
                                int skip_adjacent = 1, real p = real(4),
                                real lam = real(0.25)) {
  // Historical call sites pass `p` as the TP power. β=4 ⇒ w=ws·wt; the
  // residual is always Σ w κ² (+ λ G). Keep `p` as beta for weights.
  return lie_tp_chord_energy_T(x, mobius_tangents(x, n0), n0, skip_adjacent, p,
                               lam);
}

inline real lie_tp_chord_energy_bh(const std::vector<vec3> &x, int n0 = 0,
                                   int skip_adjacent = 1, real p = real(4),
                                   real bh_eps = real(0),
                                   real lam = real(0.25)) {
  (void)bh_eps;
  // Dense until dual-tree BH for G + fit; links need cross-only contact.
  return lie_tp_chord_energy(x, n0, skip_adjacent, p, lam);
}

inline std::vector<vec3>
lie_tp_chord_grad_fd(const std::vector<vec3> &x, int n0 = 0,
                     int skip_adjacent = 1, real beta = real(4),
                     real lam = real(0.25), real h = real(1e-6)) {
  const int n = static_cast<int>(x.size());
  const auto T0 = mobius_tangents(x, n0);
  std::vector<vec3> g(static_cast<size_t>(n), vec3::Zero());
  for (int i = 0; i < n; ++i) {
    for (int k = 0; k < 3; ++k) {
      std::vector<vec3> xp = x, xm = x;
      xp[static_cast<size_t>(i)][k] += h;
      xm[static_cast<size_t>(i)][k] -= h;
      g[static_cast<size_t>(i)][k] =
          (lie_tp_chord_energy_T(xp, T0, n0, skip_adjacent, beta, lam) -
           lie_tp_chord_energy_T(xm, T0, n0, skip_adjacent, beta, lam)) /
          (real(2) * h);
    }
  }
  return g;
}

struct lie_tp_chord_flow_info {
  real E0 = 0;
  real E1 = 0;
  bool accepted = false;
};

/// Douglas H^{1/2} Armijo on −∇E. RMS pin; no tangential strip.
inline lie_tp_chord_flow_info
lie_tp_chord_flow_step(std::vector<vec3> &x, int n0 = 0, real dt = real(5e-3),
                       int skip_adjacent = 1, real beta = real(4),
                       int max_backtracks = 12, bool pin_scale = true,
                       real lam = real(0.25)) {
  lie_tp_chord_flow_info info;
  if (pin_scale)
    mobius_center_and_scale(x, mobius_rms_radius(x));
  const real rms0 = mobius_rms_radius(x);
  info.E0 = lie_tp_chord_energy(x, n0, skip_adjacent, beta, lam);
  info.E1 = info.E0;
  auto g = lie_tp_chord_grad_fd(x, n0, skip_adjacent, beta, lam);
  const int n = static_cast<int>(x.size());

  // Drop dilation only (keep tangential — U→circle / slide off chords).
  real num = 0, den = 0;
  for (int i = 0; i < n; ++i) {
    num += g[static_cast<size_t>(i)].dot(x[static_cast<size_t>(i)]);
    den += x[static_cast<size_t>(i)].squaredNorm();
  }
  if (den > real(1e-30)) {
    const real a = num / den;
    for (int i = 0; i < n; ++i)
      g[static_cast<size_t>(i)] -= a * x[static_cast<size_t>(i)];
  }

  const auto S = mobius_point_spheres(x);
  auto delta = lie_douglas_search_direction(x, g, S, n0, skip_adjacent);

  real dmax = 0;
  for (const auto &v : delta)
    dmax = std::max(dmax, v.norm());
  if (dmax < real(1e-15))
    return info;
  const real inv = real(1) / dmax;
  for (auto &v : delta)
    v *= inv;

  real step = dt;
  const real gap0 = mobius_min_self_gap(x, n0, skip_adjacent);
  if (gap0 > real(1e-15))
    step = std::min(step, real(0.15) * gap0);

  std::vector<vec3> best = x;
  for (int bt = 0; bt < max_backtracks; ++bt) {
    std::vector<vec3> trial = x;
    for (int i = 0; i < n; ++i)
      trial[static_cast<size_t>(i)] -= step * delta[static_cast<size_t>(i)];
    if (pin_scale)
      mobius_center_and_scale(trial, rms0);
    else {
      vec3 mean = vec3::Zero();
      for (const auto &pt : trial)
        mean += pt;
      mean /= real(n);
      for (auto &pt : trial)
        pt -= mean;
    }
    const real E1 = lie_tp_chord_energy(trial, n0, skip_adjacent, beta, lam);
    if (E1 < info.E1) {
      best = std::move(trial);
      info.E1 = E1;
      info.accepted = true;
      break;
    }
    step *= real(0.5);
  }
  if (info.accepted)
    x = std::move(best);
  return info;
}

} // namespace albers
} // namespace gaudi
