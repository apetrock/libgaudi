#pragma once

/// Soft free-σ covering: joint state `(x, c, r)` with `σ = lie_sphere(c, r)`.
///
///   E = w_m E_Möbius + w_c E_contact + w_t E_target + w_p E_inc + w_f E_fair
///
/// Init `(c,r)` from the adjoint `c = x + (θ/κ) N`, `r = θ/κ`. Incidence is
/// projected exactly (`|r| = |c−x|`) after σ/x steps so covering stays hard
/// while centers are free. Contact uses analytic / BH force gather from
/// `lie_sphere_contact_energy.hpp`.
///
/// Sympy: `scripts/sympy/lie_gagliardo_ab.py` (`--soft`). MATH.md §18.9.

#include "gaudi/albers/chord_contact_energy.hpp"
#include "gaudi/albers/lie_sphere_contact_energy.hpp"
#include "gaudi/albers/mobius_knot_energy.hpp"

#include <cmath>
#include <utility>
#include <vector>

namespace gaudi {
namespace albers {

/// Geometric adjoint: `c = x + (θ/κ) N`, `r = θ/κ` (same sphere as `θπ+κp`).
inline void lie_adjoint_centers_radii(const std::vector<vec3> &x, int n0,
                                      std::vector<vec3> &c,
                                      std::vector<real> &r,
                                      real theta = real(0.1),
                                      real kappa_floor = real(1e-4)) {
  std::vector<real> kappa;
  std::vector<vec3> N;
  chord_discrete_frenet(x, n0, kappa, N, kappa_floor);
  const int n = static_cast<int>(x.size());
  c.resize(static_cast<size_t>(n));
  r.resize(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const real kap =
        std::max(kappa[static_cast<size_t>(i)], kappa_floor);
    const real rho = theta / kap;
    r[static_cast<size_t>(i)] = rho;
    c[static_cast<size_t>(i)] =
        x[static_cast<size_t>(i)] + rho * N[static_cast<size_t>(i)];
  }
}

/// In-place: set `|r_i| = |c_i − x_i|` so each sphere passes through `x_i`.
inline void lie_project_incidence(const std::vector<vec3> &x,
                                  std::vector<vec3> &c,
                                  std::vector<real> &r) {
  const int n = static_cast<int>(x.size());
  for (int i = 0; i < n; ++i) {
    const real dist =
        (c[static_cast<size_t>(i)] - x[static_cast<size_t>(i)]).norm();
    if (dist < real(1e-15))
      continue;
    const real sgn =
        r[static_cast<size_t>(i)] >= real(0) ? real(1) : real(-1);
    r[static_cast<size_t>(i)] = sgn * dist;
  }
}

/// `Σ (½(|c−x|² − r²))²` — knot samples on their spheres.
inline real lie_incidence_energy(const std::vector<vec3> &x,
                                 const std::vector<vec3> &c,
                                 const std::vector<real> &r) {
  real E = 0;
  const int n = static_cast<int>(x.size());
  for (int i = 0; i < n; ++i) {
    const vec3 d = c[static_cast<size_t>(i)] - x[static_cast<size_t>(i)];
    const real ri = r[static_cast<size_t>(i)];
    const real inc = real(0.5) * (d.squaredNorm() - ri * ri);
    E += inc * inc;
  }
  return E;
}

/// Soft pull to a target covering (usually the live adjoint).
inline real lie_target_cr_energy(const std::vector<vec3> &c,
                                 const std::vector<real> &r,
                                 const std::vector<vec3> &c_star,
                                 const std::vector<real> &r_star) {
  real E = 0;
  const int n = static_cast<int>(c.size());
  for (int i = 0; i < n; ++i) {
    E += (c[static_cast<size_t>(i)] - c_star[static_cast<size_t>(i)])
             .squaredNorm();
    const real dr =
        r[static_cast<size_t>(i)] - r_star[static_cast<size_t>(i)];
    E += dr * dr;
  }
  return E;
}

/// Discrete Dirichlet on the `(c,r)` sphere curve.
inline real lie_fair_cr_energy(const std::vector<vec3> &c,
                               const std::vector<real> &r, int n0 = 0) {
  const int n = static_cast<int>(c.size());
  real E = 0;
  auto do_comp = [&](int a, int b) {
    const int m = b - a;
    for (int i = 0; i < m; ++i) {
      const int ii = a + i;
      const int ip = a + (i + 1) % m;
      const vec3 dc =
          c[static_cast<size_t>(ip)] - c[static_cast<size_t>(ii)];
      const real dr =
          r[static_cast<size_t>(ip)] - r[static_cast<size_t>(ii)];
      E += dc.squaredNorm() + dr * dr;
    }
  };
  if (n0 > 0) {
    do_comp(0, n0);
    do_comp(n0, 2 * n0);
  } else {
    do_comp(0, n);
  }
  return E;
}

struct lie_soft_sigma_parts {
  real total = 0;
  real mobius = 0;
  real contact = 0;
  real target = 0;
  real inc = 0;
  real fair = 0;
};

struct lie_soft_sigma_weights {
  real w_m = real(1);
  real w_c = real(0.25);
  real w_t = real(5);
  real w_p = real(1);
  real w_f = real(0.05);
};

inline lie_soft_sigma_parts
lie_soft_sigma_energy(const std::vector<vec3> &x, const std::vector<vec3> &c,
                      const std::vector<real> &r, int n0 = 0,
                      real theta = real(0.1),
                      const lie_soft_sigma_weights &w = {},
                      real p = real(1), real eps = real(1e-4),
                      int skip_adjacent = 1, real bh_eps = real(0),
                      bool use_quad = true) {
  lie_soft_sigma_parts out;
  std::vector<vec3> c_star;
  std::vector<real> r_star;
  lie_adjoint_centers_radii(x, n0, c_star, r_star, theta);

  const int n = static_cast<int>(x.size());
  std::vector<real> mass(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    mass[static_cast<size_t>(i)] = mobius_edge_weight(x, i, n0);

  if (w.w_m != real(0))
    out.mobius = mobius_knot_energy(x, n0, skip_adjacent);
  if (w.w_c != real(0))
    // Double-count convention (matches sympy `energy_contact_cr`).
    out.contact = real(2) * lie_sphere_contact_energy_cr(
                        c, r, mass, p, eps, skip_adjacent, n0, bh_eps,
                        use_quad);
  if (w.w_t != real(0))
    out.target = lie_target_cr_energy(c, r, c_star, r_star);
  if (w.w_p != real(0))
    out.inc = lie_incidence_energy(x, c, r);
  if (w.w_f != real(0))
    out.fair = lie_fair_cr_energy(c, r, n0);
  out.total = w.w_m * out.mobius + w.w_c * out.contact + w.w_t * out.target +
              w.w_p * out.inc + w.w_f * out.fair;
  return out;
}

struct lie_soft_sigma_cr_grads {
  std::vector<vec3> gc;
  std::vector<real> gr;
};

/// ∇_(c,r) of contact + target + incidence + fair (analytic contact via BH).
inline lie_soft_sigma_cr_grads lie_soft_sigma_grad_cr(
    const std::vector<vec3> &x, const std::vector<vec3> &c,
    const std::vector<real> &r, int n0 = 0, real theta = real(0.1),
    const lie_soft_sigma_weights &w = {}, real p = real(1),
    real eps = real(1e-4), int skip_adjacent = 1, real bh_eps = real(0),
    bool use_quad = true) {
  const int n = static_cast<int>(c.size());
  lie_soft_sigma_cr_grads g;
  g.gc.assign(static_cast<size_t>(n), vec3::Zero());
  g.gr.assign(static_cast<size_t>(n), real(0));

  std::vector<vec3> c_star;
  std::vector<real> r_star;
  lie_adjoint_centers_radii(x, n0, c_star, r_star, theta);

  if (w.w_t != real(0)) {
    for (int i = 0; i < n; ++i) {
      g.gc[static_cast<size_t>(i)] +=
          w.w_t * real(2) *
          (c[static_cast<size_t>(i)] - c_star[static_cast<size_t>(i)]);
      g.gr[static_cast<size_t>(i)] +=
          w.w_t * real(2) *
          (r[static_cast<size_t>(i)] - r_star[static_cast<size_t>(i)]);
    }
  }
  if (w.w_p != real(0)) {
    for (int i = 0; i < n; ++i) {
      const vec3 d =
          c[static_cast<size_t>(i)] - x[static_cast<size_t>(i)];
      const real ri = r[static_cast<size_t>(i)];
      const real inc = real(0.5) * (d.squaredNorm() - ri * ri);
      g.gc[static_cast<size_t>(i)] += w.w_p * real(2) * inc * d;
      g.gr[static_cast<size_t>(i)] += w.w_p * real(2) * inc * (-ri);
    }
  }
  if (w.w_c != real(0)) {
    std::vector<real> mass(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i)
      mass[static_cast<size_t>(i)] = mobius_edge_weight(x, i, n0);
    const auto gc =
        lie_sphere_contact_grads_bh(c, r, mass, p, eps, skip_adjacent, n0,
                                    bh_eps, use_quad);
    for (int i = 0; i < n; ++i) {
      g.gc[static_cast<size_t>(i)] +=
          w.w_c * real(2) * gc.gc[static_cast<size_t>(i)];
      g.gr[static_cast<size_t>(i)] +=
          w.w_c * real(2) * gc.gr[static_cast<size_t>(i)];
    }
  }
  if (w.w_f != real(0)) {
    auto add_edge = [&](int a, int b) {
      const vec3 dc =
          c[static_cast<size_t>(b)] - c[static_cast<size_t>(a)];
      const real dr =
          r[static_cast<size_t>(b)] - r[static_cast<size_t>(a)];
      g.gc[static_cast<size_t>(a)] -= w.w_f * real(2) * dc;
      g.gc[static_cast<size_t>(b)] += w.w_f * real(2) * dc;
      g.gr[static_cast<size_t>(a)] -= w.w_f * real(2) * dr;
      g.gr[static_cast<size_t>(b)] += w.w_f * real(2) * dr;
    };
    if (n0 > 0) {
      for (int i = 0; i < n0; ++i)
        add_edge(i, (i + 1) % n0);
      for (int i = 0; i < n0; ++i)
        add_edge(n0 + i, n0 + (i + 1) % n0);
    } else {
      for (int i = 0; i < n; ++i)
        add_edge(i, (i + 1) % n);
    }
  }
  return g;
}

/// ∇_x of Möbius + incidence (contact/target frozen w.r.t. x this cut).
inline std::vector<vec3>
lie_soft_sigma_grad_x(const std::vector<vec3> &x, const std::vector<vec3> &c,
                      const std::vector<real> &r, int n0 = 0,
                      const lie_soft_sigma_weights &w = {},
                      int skip_adjacent = 1) {
  const int n = static_cast<int>(x.size());
  std::vector<vec3> g(static_cast<size_t>(n), vec3::Zero());
  if (w.w_m != real(0)) {
    const auto gm = mobius_knot_grad(x, n0, skip_adjacent);
    for (int i = 0; i < n; ++i)
      g[static_cast<size_t>(i)] += w.w_m * gm[static_cast<size_t>(i)];
  }
  if (w.w_p != real(0)) {
    for (int i = 0; i < n; ++i) {
      const vec3 d =
          c[static_cast<size_t>(i)] - x[static_cast<size_t>(i)];
      const real ri = r[static_cast<size_t>(i)];
      const real inc = real(0.5) * (d.squaredNorm() - ri * ri);
      g[static_cast<size_t>(i)] +=
          w.w_p * real(2) * inc *
          (x[static_cast<size_t>(i)] - c[static_cast<size_t>(i)]);
    }
  }
  return g;
}

/// One alternating soft-σ step: several σ descends, then one x descend.
/// Incidence projected after each substep. Returns (E0, E1).
inline std::pair<real, real> lie_soft_sigma_flow_step(
    std::vector<vec3> &x, std::vector<vec3> &c, std::vector<real> &r,
    int n0 = 0, real theta = real(0.1), real dt_x = real(5e-3),
    real dt_s = real(2e-3), int sigma_iters = 3,
    const lie_soft_sigma_weights &w = {}, real p = real(1),
    real eps = real(1e-4), int skip_adjacent = 1, real bh_eps = real(0)) {
  const real E0 =
      lie_soft_sigma_energy(x, c, r, n0, theta, w, p, eps, skip_adjacent,
                            bh_eps)
          .total;

  for (int s = 0; s < sigma_iters; ++s) {
    const auto gcr =
        lie_soft_sigma_grad_cr(x, c, r, n0, theta, w, p, eps, skip_adjacent,
                               bh_eps);
    real step = dt_s;
    std::vector<vec3> best_c = c;
    std::vector<real> best_r = r;
    real E_best =
        lie_soft_sigma_energy(x, c, r, n0, theta, w, p, eps, skip_adjacent,
                              bh_eps)
            .total;
    for (int bt = 0; bt < 8; ++bt) {
      std::vector<vec3> trial_c = c;
      std::vector<real> trial_r = r;
      for (int i = 0; i < static_cast<int>(c.size()); ++i) {
        trial_c[static_cast<size_t>(i)] -=
            step * gcr.gc[static_cast<size_t>(i)];
        trial_r[static_cast<size_t>(i)] -=
            step * gcr.gr[static_cast<size_t>(i)];
      }
      lie_project_incidence(x, trial_c, trial_r);
      const real E1 =
          lie_soft_sigma_energy(x, trial_c, trial_r, n0, theta, w, p, eps,
                                skip_adjacent, bh_eps)
              .total;
      if (E1 < E_best) {
        best_c = std::move(trial_c);
        best_r = std::move(trial_r);
        E_best = E1;
        break;
      }
      step *= real(0.5);
    }
    c = std::move(best_c);
    r = std::move(best_r);
  }

  {
    // ∇x covers Möbius + incidence only (contact/target frozen this cut), so
    // Armijo on that partial energy — full E can rise via the live adjoint.
    const auto gx =
        lie_soft_sigma_grad_x(x, c, r, n0, w, skip_adjacent);
    const auto S = lie_spheres_from_cr(c, r);
    const auto delta =
        lie_douglas_search_direction(x, gx, S, n0, skip_adjacent);
    auto partial_x = [&](const std::vector<vec3> &xx,
                         const std::vector<vec3> &cc,
                         const std::vector<real> &rr) {
      real E = 0;
      if (w.w_m != real(0))
        E += w.w_m * mobius_knot_energy(xx, n0, skip_adjacent);
      if (w.w_p != real(0))
        E += w.w_p * lie_incidence_energy(xx, cc, rr);
      return E;
    };
    real step = dt_x;
    std::vector<vec3> best_x = x;
    std::vector<vec3> best_c = c;
    std::vector<real> best_r = r;
    real E_best = partial_x(x, c, r);
    for (int bt = 0; bt < 8; ++bt) {
      std::vector<vec3> trial = x;
      vec3 mean = vec3::Zero();
      for (int i = 0; i < static_cast<int>(trial.size()); ++i) {
        trial[static_cast<size_t>(i)] -=
            step * delta[static_cast<size_t>(i)];
        mean += trial[static_cast<size_t>(i)];
      }
      mean /= real(trial.size());
      for (auto &pt : trial)
        pt -= mean;
      std::vector<vec3> trial_c = c;
      std::vector<real> trial_r = r;
      lie_project_incidence(trial, trial_c, trial_r);
      const real E1 = partial_x(trial, trial_c, trial_r);
      if (E1 < E_best) {
        best_x = std::move(trial);
        best_c = std::move(trial_c);
        best_r = std::move(trial_r);
        E_best = E1;
        break;
      }
      step *= real(0.5);
    }
    x = std::move(best_x);
    c = std::move(best_c);
    r = std::move(best_r);
  }

  const real E1 =
      lie_soft_sigma_energy(x, c, r, n0, theta, w, p, eps, skip_adjacent,
                            bh_eps)
          .total;
  return {E0, E1};
}

} // namespace albers
} // namespace gaudi
