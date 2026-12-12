#pragma once

/// Soft contact energy on an explicit Lie-sphere cloud.
///
///   E = Σ_{i<j} w_i w_j / (|⟨S_i, S_j⟩| + ε)^p
///
/// This is the TP-cousin written in Lie coordinates (MATH.md §18.9). Barnes–
/// Hut reuses the existing `lie_sphere_tree` + η-aware contact MAC +
/// `lie_lift_ss_far` quadrupole — same multipole as the old `E_ss` term, now
/// as a stand-alone primary energy on any sphere cloud (adjoint, covering,
/// or soft free-σ), not only `κ P + Π` from a knot.
///
/// Adjoint section helper: `S = θ π(K,N) + κ p(K)`.
/// Sympy: `scripts/sympy/lie_gagliardo_ab.py` (`energy_contact_cr`).

#include "gaudi/albers/chord_contact_energy.hpp"
#include "gaudi/albers/lie_contact_lift_energy.hpp"
#include "gaudi/albers/lie_sphere.hpp"
#include "gaudi/albers/lie_sphere_tree.hpp"
#include "gaudi/albers/mobius_knot_energy.hpp"

#include <cmath>
#include <vector>

namespace gaudi {
namespace albers {

/// Projective adjoint lift `Σ = θ π + κ p` into null sphere coords.
inline std::vector<vec6>
lie_adjoint_spheres(const std::vector<vec3> &x, const std::vector<vec3> &N,
                    const std::vector<real> &kappa, real theta = real(0.1)) {
  const int n = static_cast<int>(x.size());
  std::vector<vec6> S(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const lie_contact_element L = lie_contact(x[i], N[i]);
    S[static_cast<size_t>(i)] =
        theta * L.plane + kappa[static_cast<size_t>(i)] * L.point;
  }
  return S;
}

/// Dense soft contact on a sphere cloud (`Σ_{i<j}`, same as `E_ss`).
inline real lie_sphere_contact_energy_dense(const std::vector<vec6> &S,
                                            const std::vector<real> &mass,
                                            real p = real(1),
                                            real eps = real(1e-4),
                                            int skip_adjacent = 1,
                                            int n0 = 0) {
  const int n = static_cast<int>(S.size());
  real E = 0;
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      if (lie_lift_pair_skip(i, j, n, skip_adjacent, n0))
        continue;
      const real wij =
          mass[static_cast<size_t>(i)] * mass[static_cast<size_t>(j)];
      const real inn = std::abs(lie_dot(S[static_cast<size_t>(i)],
                                        S[static_cast<size_t>(j)]));
      E += wij * std::pow(eps + inn, -p);
    }
  }
  return E;
}

/// Barnes–Hut soft contact via existing `lie_sphere_tree` + `lie_lift_ss_far`.
/// `bh_eps ≤ 0` → dense exact. Same half-weight far gather as `E_ss` BH.
inline real lie_sphere_contact_energy_bh(const std::vector<vec6> &S,
                                         const std::vector<real> &mass,
                                         real p = real(1),
                                         real eps = real(1e-4),
                                         int skip_adjacent = 1, int n0 = 0,
                                         real bh_eps = real(0.35),
                                         bool use_quad = true) {
  if (bh_eps <= real(0))
    return lie_sphere_contact_energy_dense(S, mass, p, eps, skip_adjacent, n0);

  const int n = static_cast<int>(S.size());
  if (n == 0)
    return real(0);

  std::vector<vec6> P(static_cast<size_t>(n), vec6::Zero());
  const lie_sphere_tree tree = *lie_sphere_tree::create(S, P, mass);

  real E = 0;
  for (int i = 0; i < n; ++i) {
    real acc = 0;
    const real w_i = mass[static_cast<size_t>(i)];
    traverse_lie_opening(
        tree, i, S[static_cast<size_t>(i)], bh_eps,
        [&](index_t node_id) {
          const real M = tree.mass(node_id);
          if (M <= real(0))
            return;
          const vec6 S_avg = tree.S_sum(node_id) / M;
          acc += real(0.5) * w_i *
                 lie_lift_ss_far(S[static_cast<size_t>(i)], M, S_avg,
                                 tree.S_quad(node_id), p, eps, use_quad);
        },
        [&](index_t /*leaf_id*/, index_t prim) {
          const int j = static_cast<int>(prim);
          if (j == i || lie_lift_pair_skip(i, j, n, skip_adjacent, n0))
            return;
          if (j > i) {
            const real wij = w_i * mass[static_cast<size_t>(j)];
            const real inn = std::abs(
                lie_dot(S[static_cast<size_t>(i)], S[static_cast<size_t>(j)]));
            acc += wij * std::pow(eps + inn, -p);
          }
        });
    E += acc;
  }
  return E;
}

/// Soft contact energy of the adjoint lift of a polygonal knot.
inline real lie_adjoint_contact_energy(const std::vector<vec3> &x, int n0 = 0,
                                       real theta = real(0.1), real p = real(1),
                                       real eps = real(1e-4),
                                       int skip_adjacent = 1,
                                       real bh_eps = real(0),
                                       bool use_quad = true) {
  std::vector<real> kappa;
  std::vector<vec3> N;
  chord_discrete_frenet(x, n0, kappa, N);
  const auto S = lie_adjoint_spheres(x, N, kappa, theta);
  const int n = static_cast<int>(x.size());
  std::vector<real> mass(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    mass[static_cast<size_t>(i)] = mobius_edge_weight(x, i, n0);
  return lie_sphere_contact_energy_bh(S, mass, p, eps, skip_adjacent, n0,
                                      bh_eps, use_quad);
}

/// FD ∇_x of adjoint soft contact (rebuilds Frenet + Σ each sample).
inline std::vector<vec3>
lie_adjoint_contact_grad_fd(const std::vector<vec3> &x, int n0 = 0,
                            real theta = real(0.1), real p = real(1),
                            real eps = real(1e-4), int skip_adjacent = 1,
                            real h = real(1e-5)) {
  const int n = static_cast<int>(x.size());
  std::vector<vec3> g(static_cast<size_t>(n), vec3::Zero());
  for (int i = 0; i < n; ++i) {
    for (int k = 0; k < 3; ++k) {
      std::vector<vec3> xp = x, xm = x;
      xp[static_cast<size_t>(i)][k] += h;
      xm[static_cast<size_t>(i)][k] -= h;
      g[static_cast<size_t>(i)][k] =
          (lie_adjoint_contact_energy(xp, n0, theta, p, eps, skip_adjacent,
                                      real(0)) -
           lie_adjoint_contact_energy(xm, n0, theta, p, eps, skip_adjacent,
                                      real(0))) /
          (real(2) * h);
    }
  }
  return g;
}

/// L² descent on adjoint soft contact with Armijo backtracking; returns (E0, E1).
inline std::pair<real, real>
lie_adjoint_contact_flow_step(std::vector<vec3> &x, int n0 = 0,
                              real dt = real(5e-3), real theta = real(0.1),
                              real p = real(1), real eps = real(1e-4),
                              int skip_adjacent = 1) {
  const real E0 = lie_adjoint_contact_energy(x, n0, theta, p, eps,
                                             skip_adjacent, real(0));
  const auto g =
      lie_adjoint_contact_grad_fd(x, n0, theta, p, eps, skip_adjacent);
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
    for (auto &pt : trial)
      pt -= mean;
    const real E1 = lie_adjoint_contact_energy(trial, n0, theta, p, eps,
                                               skip_adjacent, real(0));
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

// ---------------------------------------------------------------------------
// Analytic / BH force gather on free (c, r) sphere clouds
// ---------------------------------------------------------------------------

/// ∂ lie_sphere(c,r) / ∂c_k.
inline vec6 lie_dsphere_dc(const vec3 &c, real /*r*/, int k) {
  vec6 d = vec6::Zero();
  d[0] = c[k];
  d[1] = -c[k];
  d[2 + k] = real(1);
  return d;
}

/// ∂ lie_sphere(c,r) / ∂r.
inline vec6 lie_dsphere_dr(const vec3 & /*c*/, real r) {
  vec6 d = vec6::Zero();
  d[0] = -r;
  d[1] = r;
  d[5] = real(1);
  return d;
}

inline std::vector<vec6> lie_spheres_from_cr(const std::vector<vec3> &c,
                                            const std::vector<real> &r) {
  const int n = static_cast<int>(c.size());
  std::vector<vec6> S(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    S[static_cast<size_t>(i)] =
        lie_sphere(c[static_cast<size_t>(i)], r[static_cast<size_t>(i)]);
  return S;
}

struct lie_sphere_contact_grads {
  std::vector<vec3> gc;
  std::vector<real> gr;
};

/// Soft contact on an explicit (c,r) cloud via existing BH / dense energy.
inline real lie_sphere_contact_energy_cr(const std::vector<vec3> &c,
                                         const std::vector<real> &r,
                                         const std::vector<real> &mass,
                                         real p = real(1),
                                         real eps = real(1e-4),
                                         int skip_adjacent = 1, int n0 = 0,
                                         real bh_eps = real(0),
                                         bool use_quad = true) {
  return lie_sphere_contact_energy_bh(lie_spheres_from_cr(c, r), mass, p, eps,
                                      skip_adjacent, n0, bh_eps, use_quad);
}

/// Dense analytic ∇_(c,r) of soft contact (mass frozen).
inline lie_sphere_contact_grads lie_sphere_contact_grads_dense(
    const std::vector<vec3> &c, const std::vector<real> &r,
    const std::vector<real> &mass, real p = real(1), real eps = real(1e-4),
    int skip_adjacent = 1, int n0 = 0) {
  const int n = static_cast<int>(c.size());
  lie_sphere_contact_grads g;
  g.gc.assign(static_cast<size_t>(n), vec3::Zero());
  g.gr.assign(static_cast<size_t>(n), real(0));
  if (n == 0)
    return g;
  const auto S = lie_spheres_from_cr(c, r);
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      if (lie_lift_pair_skip(i, j, n, skip_adjacent, n0))
        continue;
      const real wij =
          mass[static_cast<size_t>(i)] * mass[static_cast<size_t>(j)];
      const real inn =
          lie_dot(S[static_cast<size_t>(i)], S[static_cast<size_t>(j)]);
      const real ac = std::abs(inn);
      const real sgn = inn >= real(0) ? real(1) : real(-1);
      const real factor =
          wij * (-p) * std::pow(eps + ac, -p - real(1)) * sgn;
      for (int k = 0; k < 3; ++k) {
        g.gc[static_cast<size_t>(i)][k] +=
            factor * lie_dot(lie_dsphere_dc(c[static_cast<size_t>(i)],
                                            r[static_cast<size_t>(i)], k),
                             S[static_cast<size_t>(j)]);
        g.gc[static_cast<size_t>(j)][k] +=
            factor * lie_dot(S[static_cast<size_t>(i)],
                             lie_dsphere_dc(c[static_cast<size_t>(j)],
                                            r[static_cast<size_t>(j)], k));
      }
      g.gr[static_cast<size_t>(i)] +=
          factor * lie_dot(lie_dsphere_dr(c[static_cast<size_t>(i)],
                                          r[static_cast<size_t>(i)]),
                           S[static_cast<size_t>(j)]);
      g.gr[static_cast<size_t>(j)] +=
          factor * lie_dot(S[static_cast<size_t>(i)],
                           lie_dsphere_dr(c[static_cast<size_t>(j)],
                                          r[static_cast<size_t>(j)]));
    }
  }
  return g;
}

/// Barnes–Hut analytic ∇_(c,r). Far clusters push the query only; leaf pairs
/// update both endpoints. `bh_eps ≤ 0` → dense analytic.
inline lie_sphere_contact_grads lie_sphere_contact_grads_bh(
    const std::vector<vec3> &c, const std::vector<real> &r,
    const std::vector<real> &mass, real p = real(1), real eps = real(1e-4),
    int skip_adjacent = 1, int n0 = 0, real bh_eps = real(0.35),
    bool use_quad = true) {
  if (bh_eps <= real(0))
    return lie_sphere_contact_grads_dense(c, r, mass, p, eps, skip_adjacent,
                                          n0);

  const int n = static_cast<int>(c.size());
  lie_sphere_contact_grads g;
  g.gc.assign(static_cast<size_t>(n), vec3::Zero());
  g.gr.assign(static_cast<size_t>(n), real(0));
  if (n == 0)
    return g;

  const auto S = lie_spheres_from_cr(c, r);
  std::vector<vec6> P(static_cast<size_t>(n), vec6::Zero());
  const lie_sphere_tree tree = *lie_sphere_tree::create(S, P, mass);

  for (int i = 0; i < n; ++i) {
    const real w_i = mass[static_cast<size_t>(i)];
    traverse_lie_opening(
        tree, i, S[static_cast<size_t>(i)], bh_eps,
        [&](index_t node_id) {
          const real M = tree.mass(node_id);
          if (M <= real(0))
            return;
          const vec6 S_avg = tree.S_sum(node_id) / M;
          const mat6 &Q = tree.S_quad(node_id);
          const real half_w = real(0.5) * w_i;
          for (int k = 0; k < 3; ++k) {
            const vec6 dSi = lie_dsphere_dc(c[static_cast<size_t>(i)],
                                            r[static_cast<size_t>(i)], k);
            g.gc[static_cast<size_t>(i)][k] +=
                half_w * lie_lift_ss_far_dS(S[static_cast<size_t>(i)], dSi, M,
                                            S_avg, Q, p, eps, use_quad);
          }
          const vec6 dSr = lie_dsphere_dr(c[static_cast<size_t>(i)],
                                          r[static_cast<size_t>(i)]);
          g.gr[static_cast<size_t>(i)] +=
              half_w * lie_lift_ss_far_dS(S[static_cast<size_t>(i)], dSr, M,
                                          S_avg, Q, p, eps, use_quad);
        },
        [&](index_t /*leaf_id*/, index_t prim) {
          const int j = static_cast<int>(prim);
          if (j == i || lie_lift_pair_skip(i, j, n, skip_adjacent, n0))
            return;
          if (j <= i)
            return;
          const real wij = w_i * mass[static_cast<size_t>(j)];
          const real inn =
              lie_dot(S[static_cast<size_t>(i)], S[static_cast<size_t>(j)]);
          const real ac = std::abs(inn);
          const real sgn = inn >= real(0) ? real(1) : real(-1);
          const real factor =
              wij * (-p) * std::pow(eps + ac, -p - real(1)) * sgn;
          for (int k = 0; k < 3; ++k) {
            g.gc[static_cast<size_t>(i)][k] +=
                factor * lie_dot(lie_dsphere_dc(c[static_cast<size_t>(i)],
                                                r[static_cast<size_t>(i)], k),
                                 S[static_cast<size_t>(j)]);
            g.gc[static_cast<size_t>(j)][k] +=
                factor * lie_dot(S[static_cast<size_t>(i)],
                                 lie_dsphere_dc(c[static_cast<size_t>(j)],
                                                r[static_cast<size_t>(j)], k));
          }
          g.gr[static_cast<size_t>(i)] +=
              factor * lie_dot(lie_dsphere_dr(c[static_cast<size_t>(i)],
                                              r[static_cast<size_t>(i)]),
                               S[static_cast<size_t>(j)]);
          g.gr[static_cast<size_t>(j)] +=
              factor * lie_dot(S[static_cast<size_t>(i)],
                               lie_dsphere_dr(c[static_cast<size_t>(j)],
                                              r[static_cast<size_t>(j)]));
        });
  }
  return g;
}

/// Central-difference ∇_(c,r) of soft contact (reference for analytic).
inline lie_sphere_contact_grads lie_sphere_contact_grads_fd(
    const std::vector<vec3> &c, const std::vector<real> &r,
    const std::vector<real> &mass, real p = real(1), real eps = real(1e-4),
    int skip_adjacent = 1, int n0 = 0, real h = real(1e-5)) {
  const int n = static_cast<int>(c.size());
  lie_sphere_contact_grads g;
  g.gc.assign(static_cast<size_t>(n), vec3::Zero());
  g.gr.assign(static_cast<size_t>(n), real(0));
  auto E_at = [&](const std::vector<vec3> &cc, const std::vector<real> &rr) {
    return lie_sphere_contact_energy_cr(cc, rr, mass, p, eps, skip_adjacent, n0,
                                        real(0));
  };
  for (int i = 0; i < n; ++i) {
    for (int k = 0; k < 3; ++k) {
      std::vector<vec3> cp = c, cm = c;
      cp[static_cast<size_t>(i)][k] += h;
      cm[static_cast<size_t>(i)][k] -= h;
      g.gc[static_cast<size_t>(i)][k] =
          (E_at(cp, r) - E_at(cm, r)) / (real(2) * h);
    }
    std::vector<real> rp = r, rm = r;
    rp[static_cast<size_t>(i)] += h;
    rm[static_cast<size_t>(i)] -= h;
    g.gr[static_cast<size_t>(i)] = (E_at(c, rp) - E_at(c, rm)) / (real(2) * h);
  }
  return g;
}

} // namespace albers
} // namespace gaudi
