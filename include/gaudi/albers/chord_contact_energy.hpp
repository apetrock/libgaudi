#pragma once

/// Geodesic chord-sphere residual energy (Doyle–Schramm on Frenet N).
///
///   E = Σ_{i<j} (½|N_i − R_d N_j|² [+ λ ½|T_i + R_d T_j|²]) / |d|^β · w_i w_j
///
/// R_d is the Householder reflection through the chord's perpendicular
/// bisector. Circle ⇒ 0. β = 2 is Möbius-strength; β ∈ (2, 3) strengthens
/// the near-collision barrier. Primary contact energy on the knot — the
/// Lie-sphere Barnes–Hut tree accelerates the related soft contact
/// `1/|⟨σ,σ⟩|` (see `lie_sphere_contact_energy.hpp`), not this residual.
///
/// Sympy: `scripts/sympy/lie_gagliardo_ab.py` (`energy_chord_contact`).
/// MATH.md §18.9.

#include "gaudi/albers/mobius_knot_energy.hpp"
#include "gaudi/common.h"

#include <cmath>
#include <vector>

namespace gaudi {
namespace albers {

/// Reflect free vector `v` through the perpendicular bisector of chord `d`.
inline vec3 chord_reflect_swap(const vec3 &v, const vec3 &d) {
  const real d2 = d.squaredNorm();
  if (d2 < real(1e-30))
    return v;
  return (v - (real(2) * v.dot(d) / d2) * d).eval();
}

/// Polygonal Frenet (κ, N) via the circumcircle of three consecutive verts.
/// N points toward the circumcenter; κ ≥ kappa_floor.
inline void chord_discrete_frenet(const std::vector<vec3> &x, int n0,
                                  std::vector<real> &kappa,
                                  std::vector<vec3> &N,
                                  real kappa_floor = real(1e-4)) {
  const int n = static_cast<int>(x.size());
  kappa.assign(static_cast<size_t>(n), real(0));
  N.assign(static_cast<size_t>(n), vec3::Zero());
  auto ranges = [&](std::vector<std::pair<int, int>> &out) {
    out.clear();
    if (n0 > 0) {
      out.push_back({0, n0});
      out.push_back({n0, 2 * n0});
    } else {
      out.push_back({0, n});
    }
  };
  std::vector<std::pair<int, int>> comps;
  ranges(comps);
  for (const auto &ab : comps) {
    const int a = ab.first, b = ab.second, m = b - a;
    for (int i = 0; i < m; ++i) {
      const int im = a + (i - 1 + m) % m;
      const int ii = a + i;
      const int ip = a + (i + 1) % m;
      const vec3 &p0 = x[static_cast<size_t>(im)];
      const vec3 &p1 = x[static_cast<size_t>(ii)];
      const vec3 &p2 = x[static_cast<size_t>(ip)];
      const vec3 e1 = p1 - p0;
      const vec3 e2 = p2 - p1;
      const vec3 cr = e1.cross(e2);
      const real area2 = cr.norm();
      const real l01 = e1.norm();
      const real l12 = e2.norm();
      const real l20 = (p0 - p2).norm();
      const real denom = l01 * l12 * l20;
      if (area2 < real(1e-16) || denom < real(1e-30)) {
        kappa[static_cast<size_t>(ii)] = kappa_floor;
        vec3 t = e1 + e2;
        const real tn = t.norm();
        t = tn > real(1e-14) ? (t / tn).eval() : vec3(1, 0, 0);
        vec3 helper(0, 0, 1);
        if (std::abs(t.dot(helper)) > real(0.9))
          helper = vec3(0, 1, 0);
        vec3 nrm = t.cross(helper);
        const real nn = nrm.norm();
        N[static_cast<size_t>(ii)] =
            nn > real(1e-15) ? (nrm / nn).eval() : vec3(0, 0, 1);
        continue;
      }
      kappa[static_cast<size_t>(ii)] =
          std::max(real(2) * area2 / denom, kappa_floor);
      const real a2 = l12 * l12, b2 = l20 * l20, c2 = l01 * l01;
      const real alpha = a2 * (b2 + c2 - a2);
      const real beta = b2 * (c2 + a2 - b2);
      const real gamma = c2 * (a2 + b2 - c2);
      const real s = alpha + beta + gamma;
      if (std::abs(s) < real(1e-30)) {
        kappa[static_cast<size_t>(ii)] = kappa_floor;
        N[static_cast<size_t>(ii)] = (cr / area2).eval();
        continue;
      }
      const vec3 circ = (alpha * p0 + beta * p1 + gamma * p2) / s;
      const vec3 nvec = circ - p1;
      const real nn = nvec.norm();
      N[static_cast<size_t>(ii)] =
          nn > real(1e-14) ? (nvec / nn).eval() : (cr / area2).eval();
    }
  }
}

inline void chord_tangents(const std::vector<vec3> &x, int n0,
                           std::vector<vec3> &T) {
  const int n = static_cast<int>(x.size());
  T.assign(static_cast<size_t>(n), vec3::Zero());
  auto do_comp = [&](int a, int b) {
    const int m = b - a;
    for (int i = 0; i < m; ++i) {
      const int im = a + (i - 1 + m) % m;
      const int ii = a + i;
      const int ip = a + (i + 1) % m;
      vec3 t = x[static_cast<size_t>(ip)] - x[static_cast<size_t>(im)];
      const real nn = t.norm();
      T[static_cast<size_t>(ii)] =
          nn > real(1e-15) ? (t / nn).eval() : vec3(1, 0, 0);
    }
  };
  if (n0 > 0) {
    do_comp(0, n0);
    do_comp(n0, 2 * n0);
  } else {
    do_comp(0, n);
  }
}

/// Dense chord-contact energy (full i≠j double-count convention).
inline real chord_contact_energy(const std::vector<vec3> &x, int n0 = 0,
                                 int skip_adjacent = 1, real beta = real(2),
                                 real lam_T = real(0)) {
  const int n = static_cast<int>(x.size());
  if (n < 3)
    return real(0);
  std::vector<real> kappa;
  std::vector<vec3> N, T;
  chord_discrete_frenet(x, n0, kappa, N);
  if (lam_T > real(0))
    chord_tangents(x, n0, T);

  std::vector<real> w(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    w[static_cast<size_t>(i)] = mobius_edge_weight(x, i, n0);

  real E = 0;
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      if (mobius_pair_skip(i, j, n, skip_adjacent, n0))
        continue;
      const vec3 d =
          x[static_cast<size_t>(j)] - x[static_cast<size_t>(i)];
      const real d2 = d.squaredNorm();
      if (d2 < real(1e-30))
        continue;
      const vec3 Rn = chord_reflect_swap(N[static_cast<size_t>(j)], d);
      const vec3 dN = N[static_cast<size_t>(i)] - Rn;
      real res = real(0.5) * dN.squaredNorm();
      if (lam_T > real(0)) {
        const vec3 Rt = chord_reflect_swap(T[static_cast<size_t>(j)], d);
        const vec3 dT = T[static_cast<size_t>(i)] + Rt;
        res += lam_T * real(0.5) * dT.squaredNorm();
      }
      E += res / std::pow(d2, real(0.5) * beta) *
           w[static_cast<size_t>(i)] * w[static_cast<size_t>(j)];
    }
  }
  return real(2) * E;
}

/// Central-difference ∇ of `chord_contact_energy` (Frenet depends on x).
inline std::vector<vec3>
chord_contact_grad_fd(const std::vector<vec3> &x, int n0 = 0,
                      int skip_adjacent = 1, real beta = real(2),
                      real lam_T = real(0), real h = real(1e-6)) {
  const int n = static_cast<int>(x.size());
  std::vector<vec3> g(static_cast<size_t>(n), vec3::Zero());
  for (int i = 0; i < n; ++i) {
    for (int k = 0; k < 3; ++k) {
      std::vector<vec3> xp = x, xm = x;
      xp[static_cast<size_t>(i)][k] += h;
      xm[static_cast<size_t>(i)][k] -= h;
      g[static_cast<size_t>(i)][k] =
          (chord_contact_energy(xp, n0, skip_adjacent, beta, lam_T) -
           chord_contact_energy(xm, n0, skip_adjacent, beta, lam_T)) /
          (real(2) * h);
    }
  }
  return g;
}

/// L² descent on chord-contact with Armijo backtracking; returns (E0, E1).
inline std::pair<real, real>
chord_contact_flow_step(std::vector<vec3> &x, int n0 = 0, real dt = real(5e-3),
                        int skip_adjacent = 1, real beta = real(2),
                        real lam_T = real(0)) {
  const real E0 =
      chord_contact_energy(x, n0, skip_adjacent, beta, lam_T);
  const auto g = chord_contact_grad_fd(x, n0, skip_adjacent, beta, lam_T);
  real step = dt;
  std::vector<vec3> best = x;
  real E_best = E0;
  for (int bt = 0; bt < 8; ++bt) {
    std::vector<vec3> trial = x;
    vec3 mean = vec3::Zero();
    for (int i = 0; i < static_cast<int>(trial.size()); ++i) {
      trial[static_cast<size_t>(i)] -= step * g[static_cast<size_t>(i)];
      mean += trial[static_cast<size_t>(i)];
    }
    mean /= real(trial.size());
    for (auto &p : trial)
      p -= mean;
    const real E1 =
        chord_contact_energy(trial, n0, skip_adjacent, beta, lam_T);
    if (E1 < E_best) {
      best = std::move(trial);
      E_best = E1;
      break;
    }
    step *= real(0.5);
  }
  x = std::move(best);
  return {E0, E_best};
}

} // namespace albers
} // namespace gaudi
