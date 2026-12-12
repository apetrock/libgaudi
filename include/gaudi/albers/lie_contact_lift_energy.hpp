#ifndef GAUDI_ALBERS_LIE_CONTACT_LIFT_ENERGY_HPP
#define GAUDI_ALBERS_LIE_CONTACT_LIFT_ENERGY_HPP

/// Dense three-term contact-lift energies on a polygonal knot section.
///
/// State: points `x`, unit normals `N`, section curvatures `kappa` with
/// `S_i = kappa_i P_i + Pi_i` (`lie_curvature_sphere`). Optional `n0 > 0`
/// marks two equal components of size `n0` (cross pairs never skipped).
///
///   E_bar = sum (eps^2 + |<S_i,P_j>/<P_i,P_j>|^2)^{p/2}   (TP at kappa=0)
///   E_ss  = sum (eps + |<S_i,S_j>|)^{-p}                  (oriented contact)
///
/// Fairing: `E_fair = Σ ‖rigid_log g_ij‖_F^p` with `g` the rigid contact
/// transport `(x,N)_i → (x,N)_j` (SE(3) log, not ambient `lie_log`). Sympy:
/// `scripts/sympy/lie_contact_lift_energy.py`. MATH.md 18.9 / TODO #23.
///
/// Barnes–Hut (`lie_lift_energy_bar_ss_bh`): `lie_sphere_tree` over null
/// section spheres `S ∈ R^{4,2}` (6D cov split, analogue of
/// `arp::edge_cov_tree`); far nodes lumped as mass-weighted `(S, P)`.
/// Opening is the η-aware contact MAC (AABB half-width of `⟨Ŝ_q, ·⟩`).
/// `bh_eps <= 0` is exact dense. Force gather: analytic `∇κ` / `∇x` on the
/// walk (`lie_lift_grad_kappa_bh`, `lie_lift_grads_bh`).

#include "gaudi/albers/curve_components.hpp"
#include "gaudi/albers/lie_sphere.hpp"
#include "gaudi/albers/lie_sphere_tree.hpp"

#include <Eigen/Geometry>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace gaudi {
namespace albers {

inline bool lie_lift_pair_skip(int i, int j, int n, int skip_adjacent,
                               int n0 = 0,
                               const curve_components *comps = nullptr) {
  if (skip_adjacent <= 0)
    return false;
  if (comps && !comps->empty())
    return comps->same_comp_skip(i, j, n, skip_adjacent);
  if (n0 > 0 && n0 < n) {
    const bool same = (i < n0) == (j < n0);
    if (!same)
      return false;
    const int ii = i < n0 ? i : i - n0;
    const int jj = j < n0 ? j : j - n0;
    const int m = (i < n0) ? n0 : (n - n0);
    const int d = std::min(std::abs(jj - ii), m - std::abs(jj - ii));
    return d <= skip_adjacent;
  }
  const int ad = std::abs(j - i);
  const int d = std::min(ad, n - ad);
  return d <= skip_adjacent;
}

/// Classical unsigned 1/R_TP = 2 |N·dp| / |dp|^2.
inline real lie_lift_inv_R_tp(const vec3 &dp, const vec3 &N) {
  const real d2 = dp.squaredNorm();
  if (d2 < real(1e-30))
    return real(0);
  return real(2) * std::abs(N.dot(dp)) / d2;
}

/// Pencil ratio <S_i, P_j> / <P_i, P_j> with a soft floor on the denominator.
inline real lie_lift_pencil_ratio(const vec6 &S_i, const vec6 &P_i,
                                  const vec6 &P_j, real eps) {
  real den = lie_dot(P_i, P_j);
  if (std::abs(den) < eps)
    den = den >= real(0) ? eps : -eps;
  return lie_dot(S_i, P_j) / den;
}

/// Rotation taking unit `a` to unit `b` (Rodrigues / 180° fallback).
inline mat3 lie_rotation_taking(vec3 a, vec3 b) {
  a.normalize();
  b.normalize();
  const real c = a.dot(b);
  if (c > real(1) - real(1e-14))
    return mat3::Identity();
  if (c < real(-1) + real(1e-14)) {
    vec3 axis = vec3::UnitX();
    if (std::abs(a[0]) > real(0.9))
      axis = vec3::UnitY();
    axis = (axis - axis.dot(a) * a).normalized();
    return Eigen::AngleAxis<real>(real(M_PI), axis).toRotationMatrix();
  }
  const vec3 v = a.cross(b);
  const real s = v.norm();
  mat3 K;
  K << real(0), -v[2], v[1], v[2], real(0), -v[0], -v[1], v[0], real(0);
  return mat3::Identity() + K + K * K * ((real(1) - c) / (s * s));
}

/// Rigid Lie motion carrying contact `(p_i, n_i)` to `(p_j, n_j)`.
inline mat6 lie_contact_transport(const vec3 &p_i, const vec3 &n_i,
                                  const vec3 &p_j, const vec3 &n_j) {
  const mat3 R = lie_rotation_taking(n_i, n_j);
  const vec3 t = p_j - R * p_i;
  return lie_rigid(R, t);
}

inline mat6 lie_X_rot(const vec3 &w) {
  mat6 X = mat6::Zero();
  mat3 K;
  K << real(0), -w[2], w[1], w[2], real(0), -w[0], -w[1], w[0], real(0);
  X.block<3, 3>(2, 2) = K;
  return X;
}

inline mat6 lie_X_trans(const vec3 &v) {
  mat6 X = mat6::Zero();
  X.block<1, 3>(0, 2) = v.transpose();
  X.block<1, 3>(1, 2) = -v.transpose();
  X.block<3, 1>(2, 0) = v;
  X.block<3, 1>(2, 1) = v;
  return X;
}

/// SE(3) log of a rigid Lie-sphere motion as an so(4,2) algebra element.
/// Near-π rotations use a translation proxy (matches sympy `rigid_log`).
inline mat6 lie_rigid_log(const mat6 &g) {
  const mat3 R = g.block<3, 3>(2, 2);
  const vec6 gp = g * lie_point(vec3::Zero());
  const real wsum = gp[0] + gp[1];
  const vec3 t =
      wsum > real(1e-30) ? vec3(gp.segment<3>(2) / wsum) : vec3::Zero();

  const Eigen::AngleAxis<real> aa(R);
  const vec3 om = aa.axis() * aa.angle();
  const real th = om.norm();
  vec3 u = t;
  if (th < real(1e-12)) {
    // u = t
  } else if (th > real(M_PI) - real(1e-4)) {
    u = real(0.5) * t;
  } else {
    mat3 K;
    K << real(0), -om[2], om[1], om[2], real(0), -om[0], -om[1], om[0],
        real(0);
    const real a = (real(1) - std::cos(th)) / (th * th);
    const real b = (th - std::sin(th)) / (th * th * th);
    const mat3 V = mat3::Identity() + a * K + b * (K * K);
    u = V.fullPivLu().solve(t);
  }
  return lie_X_rot(om) + lie_X_trans(u);
}

inline real lie_frobenius(const mat6 &X) { return X.norm(); }

/// Dense E_fair on unordered pairs (contact-frame fairing; not a barrier).
inline real lie_lift_energy_fair(const std::vector<vec3> &x,
                                 const std::vector<vec3> &N,
                                 const std::vector<real> &ell, real p = 2,
                                 int skip_adjacent = 1, int n0 = 0) {
  const int n = static_cast<int>(x.size());
  real E = 0;
  if (n == 0 || static_cast<int>(N.size()) != n)
    return E;
  auto w = [&](int i) -> real {
    return ell.empty() ? real(1) : ell[static_cast<size_t>(i)];
  };
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      if (lie_lift_pair_skip(i, j, n, skip_adjacent, n0))
        continue;
      const mat6 g = lie_contact_transport(x[i], N[i], x[j], N[j]);
      const mat6 xi = lie_rigid_log(g);
      E += w(i) * w(j) * std::pow(lie_frobenius(xi), p);
    }
  }
  return E;
}

struct lie_lift_energy_parts {
  real fair = 0;
  real bar = 0;
  real ss = 0;
  real total = 0;
};

/// Dense E_bar + E_ss. `ell` may be empty → weight 1. `n0` as in pair skip.
inline lie_lift_energy_parts lie_lift_energy_bar_ss(
    const std::vector<vec3> &x, const std::vector<vec3> &N,
    const std::vector<real> &kappa, const std::vector<real> &ell,
    real w_bar = 1, real w_ss = 1, real p = 2, real eps = 1e-4,
    int skip_adjacent = 1, int n0 = 0,
    const curve_components *comps = nullptr) {
  lie_lift_energy_parts out;
  const int n = static_cast<int>(x.size());
  if (n == 0 || static_cast<int>(N.size()) != n ||
      static_cast<int>(kappa.size()) != n)
    return out;

  std::vector<vec6> S(n), P(n);
  for (int i = 0; i < n; ++i) {
    const lie_contact_element L = lie_contact(x[i], N[i]);
    P[i] = L.point;
    S[i] = kappa[i] * L.point + L.plane;
  }

  auto w = [&](int i) -> real {
    return ell.empty() ? real(1) : ell[static_cast<size_t>(i)];
  };

  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      if (i == j || lie_lift_pair_skip(i, j, n, skip_adjacent, n0, comps))
        continue;
      const real r = lie_lift_pencil_ratio(S[i], P[i], P[j], eps);
      out.bar += w(i) * w(j) * std::pow(eps * eps + r * r, real(0.5) * p);
    }
  }

  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      if (lie_lift_pair_skip(i, j, n, skip_adjacent, n0, comps))
        continue;
      const real inn = std::abs(lie_dot(S[i], S[j]));
      out.ss += w(i) * w(j) * std::pow(eps + inn, -p);
    }
  }

  out.total = w_bar * out.bar + w_ss * out.ss;
  return out;
}

/// Three-term dense energy (fair is local pairs; bar/ss as in `bar_ss`).
inline lie_lift_energy_parts lie_lift_energy_total(
    const std::vector<vec3> &x, const std::vector<vec3> &N,
    const std::vector<real> &kappa, const std::vector<real> &ell,
    real w_fair = 1, real w_bar = 1, real w_ss = 1, real p = 2,
    real eps = 1e-4, int skip_adjacent = 1, int n0 = 0) {
  lie_lift_energy_parts out;
  if (w_fair != real(0))
    out.fair = lie_lift_energy_fair(x, N, ell, p, skip_adjacent, n0);
  if (w_bar != real(0) || w_ss != real(0)) {
    const auto bs = lie_lift_energy_bar_ss(x, N, kappa, ell, w_bar, w_ss, p,
                                           eps, skip_adjacent, n0);
    out.bar = bs.bar;
    out.ss = bs.ss;
  }
  out.total = w_fair * out.fair + w_bar * out.bar + w_ss * out.ss;
  return out;
}

struct lie_lift_grads {
  std::vector<vec3> gx; // ∂E/∂x_i (frozen N)
  std::vector<real> gk; // ∂E/∂κ_i
};

/// ∂ lie_point(x) / ∂x_k (k = 0,1,2).
inline vec6 lie_dpoint_dx(const vec3 &x, int k) {
  vec6 d = vec6::Zero();
  d[0] = x[k];
  d[1] = -x[k];
  d[2 + k] = real(1);
  return d;
}

/// ∂ lie_plane(N, N·x) / ∂x_k with N frozen.
inline vec6 lie_dplane_dx(const vec3 &N, int k) {
  vec6 d = vec6::Zero();
  d[0] = N[k];
  d[1] = -N[k];
  return d;
}

/// ∂ (κ P + Π) / ∂x_k with N, κ frozen.
inline vec6 lie_dsphere_dx(const vec3 &x, const vec3 &N, real kappa, int k) {
  return kappa * lie_dpoint_dx(x, k) + lie_dplane_dx(N, k);
}

/// Floored pencil denominator (matches `lie_lift_pencil_ratio`).
inline real lie_lift_pencil_den(const vec6 &P_i, const vec6 &P_j, real eps,
                                bool &floored) {
  real den = lie_dot(P_i, P_j);
  floored = std::abs(den) < eps;
  if (floored)
    den = den >= real(0) ? eps : -eps;
  return den;
}

/// Analytic ∇_κ of w_bar E_bar + w_ss E_ss (frozen x, N).
inline std::vector<real> lie_lift_grad_kappa(
    const std::vector<vec3> &x, const std::vector<vec3> &N,
    const std::vector<real> &kappa, const std::vector<real> &ell,
    real w_bar = 1, real w_ss = 1, real p = 2, real eps = 1e-4,
    int skip_adjacent = 1, int n0 = 0,
    const curve_components *comps = nullptr) {
  const int n = static_cast<int>(x.size());
  std::vector<real> gk(n, 0);
  if (n == 0)
    return gk;

  std::vector<vec6> S(n), P(n), Pi(n);
  for (int i = 0; i < n; ++i) {
    const lie_contact_element L = lie_contact(x[i], N[i]);
    P[i] = L.point;
    Pi[i] = L.plane;
    S[i] = kappa[i] * L.point + L.plane;
  }
  auto w = [&](int i) -> real {
    return ell.empty() ? real(1) : ell[static_cast<size_t>(i)];
  };

  // E_bar: only terms with this site as the section index i.
  if (w_bar != real(0)) {
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        if (i == j || lie_lift_pair_skip(i, j, n, skip_adjacent, n0, comps))
          continue;
        real den = lie_dot(P[i], P[j]);
        if (std::abs(den) < eps)
          den = den >= real(0) ? eps : -eps;
        const real r = lie_dot(S[i], P[j]) / den;
        const real dr = lie_dot(P[i], P[j]) / den; // ∂r/∂κ_i
        const real base = eps * eps + r * r;
        // ∂/∂κ (base^{p/2}) = (p/2) base^{p/2-1} * 2 r dr = p r base^{p/2-1} dr
        const real dterm =
            p * r * std::pow(base, real(0.5) * p - real(1)) * dr;
        gk[i] += w_bar * w(i) * w(j) * dterm;
      }
    }
  }

  // E_ss: each unordered pair {i,j}.
  if (w_ss != real(0)) {
    for (int i = 0; i < n; ++i) {
      for (int j = i + 1; j < n; ++j) {
        if (lie_lift_pair_skip(i, j, n, skip_adjacent, n0, comps))
          continue;
        const real c = lie_dot(S[i], S[j]);
        const real ac = std::abs(c);
        const real sgn = c >= real(0) ? real(1) : real(-1);
        const real factor =
            w_ss * w(i) * w(j) * (-p) * std::pow(eps + ac, -p - real(1)) * sgn;
        // ∂c/∂κ_i = <P_i, S_j>, ∂c/∂κ_j = <S_i, P_j>
        gk[i] += factor * lie_dot(P[i], S[j]);
        gk[j] += factor * lie_dot(S[i], P[j]);
      }
    }
  }
  return gk;
}

/// Analytic ∇_x of w_bar E_bar + w_ss E_ss (frozen N, frozen ell).
inline std::vector<vec3> lie_lift_grad_x(
    const std::vector<vec3> &x, const std::vector<vec3> &N,
    const std::vector<real> &kappa, const std::vector<real> &ell,
    real w_bar = 1, real w_ss = 1, real p = 2, real eps = 1e-4,
    int skip_adjacent = 1, int n0 = 0,
    const curve_components *comps = nullptr) {
  const int n = static_cast<int>(x.size());
  std::vector<vec3> gx(n, vec3::Zero());
  if (n == 0)
    return gx;

  std::vector<vec6> S(n), P(n);
  for (int i = 0; i < n; ++i) {
    const lie_contact_element L = lie_contact(x[i], N[i]);
    P[i] = L.point;
    S[i] = kappa[i] * L.point + L.plane;
  }
  auto w = [&](int i) -> real {
    return ell.empty() ? real(1) : ell[static_cast<size_t>(i)];
  };

  if (w_bar != real(0)) {
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        if (i == j || lie_lift_pair_skip(i, j, n, skip_adjacent, n0, comps))
          continue;
        bool floored = false;
        const real den = lie_lift_pencil_den(P[i], P[j], eps, floored);
        const real num = lie_dot(S[i], P[j]);
        const real r = num / den;
        const real dpsi_dr =
            w_bar * w(i) * w(j) * p * r *
            std::pow(eps * eps + r * r, real(0.5) * p - real(1));
        const real den2 = den * den;
        for (int k = 0; k < 3; ++k) {
          const vec6 dSi = lie_dsphere_dx(x[i], N[i], kappa[i], k);
          const vec6 dPi = lie_dpoint_dx(x[i], k);
          const real dnum_i = lie_dot(dSi, P[j]);
          const real dden_i = floored ? real(0) : lie_dot(dPi, P[j]);
          const real dr_i = (dnum_i * den - num * dden_i) / den2;
          gx[i][k] += dpsi_dr * dr_i;

          const vec6 dPj = lie_dpoint_dx(x[j], k);
          const real dnum_j = lie_dot(S[i], dPj);
          const real dden_j = floored ? real(0) : lie_dot(P[i], dPj);
          const real dr_j = (dnum_j * den - num * dden_j) / den2;
          gx[j][k] += dpsi_dr * dr_j;
        }
      }
    }
  }

  if (w_ss != real(0)) {
    for (int i = 0; i < n; ++i) {
      for (int j = i + 1; j < n; ++j) {
        if (lie_lift_pair_skip(i, j, n, skip_adjacent, n0, comps))
          continue;
        const real c = lie_dot(S[i], S[j]);
        const real ac = std::abs(c);
        const real sgn = c >= real(0) ? real(1) : real(-1);
        const real dphi_dc = w_ss * w(i) * w(j) * (-p) *
                             std::pow(eps + ac, -p - real(1)) * sgn;
        for (int k = 0; k < 3; ++k) {
          gx[i][k] +=
              dphi_dc * lie_dot(lie_dsphere_dx(x[i], N[i], kappa[i], k), S[j]);
          gx[j][k] +=
              dphi_dc * lie_dot(S[i], lie_dsphere_dx(x[j], N[j], kappa[j], k));
        }
      }
    }
  }
  return gx;
}

/// Analytic ∇_x and ∇_κ (frozen N, frozen ell).
inline lie_lift_grads lie_lift_grads_analytic(
    const std::vector<vec3> &x, const std::vector<vec3> &N,
    const std::vector<real> &kappa, const std::vector<real> &ell,
    real w_bar = 1, real w_ss = 1, real p = 2, real eps = 1e-4,
    int skip_adjacent = 1, int n0 = 0,
    const curve_components *comps = nullptr) {
  lie_lift_grads g;
  g.gx = lie_lift_grad_x(x, N, kappa, ell, w_bar, w_ss, p, eps, skip_adjacent,
                         n0, comps);
  g.gk = lie_lift_grad_kappa(x, N, kappa, ell, w_bar, w_ss, p, eps,
                             skip_adjacent, n0, comps);
  return g;
}

/// Central-difference ∇_x and ∇_κ of w_bar E_bar + w_ss E_ss (frozen N).
/// Reference for analytic forces; ∇_κ should match `lie_lift_grad_kappa`.
inline lie_lift_grads lie_lift_grads_fd(
    const std::vector<vec3> &x, const std::vector<vec3> &N,
    const std::vector<real> &kappa, const std::vector<real> &ell,
    real w_bar = 1, real w_ss = 1, real p = 2, real eps = 1e-4,
    int skip_adjacent = 1, int n0 = 0, real h = 1e-5) {
  const int n = static_cast<int>(x.size());
  lie_lift_grads g;
  g.gx.assign(n, vec3::Zero());
  g.gk.assign(n, 0);
  if (n == 0)
    return g;

  auto E_at = [&](const std::vector<vec3> &xx,
                  const std::vector<real> &kk) -> real {
    return lie_lift_energy_bar_ss(xx, N, kk, ell, w_bar, w_ss, p, eps,
                                  skip_adjacent, n0)
        .total;
  };

  std::vector<vec3> xp = x, xm = x;
  for (int i = 0; i < n; ++i) {
    for (int k = 0; k < 3; ++k) {
      xp = x;
      xm = x;
      xp[i][k] += h;
      xm[i][k] -= h;
      g.gx[i][k] = (E_at(xp, kappa) - E_at(xm, kappa)) / (real(2) * h);
    }
  }

  std::vector<real> kp = kappa, km = kappa;
  for (int i = 0; i < n; ++i) {
    kp = kappa;
    km = kappa;
    kp[i] += h;
    km[i] -= h;
    g.gk[i] = (E_at(x, kp) - E_at(x, km)) / (real(2) * h);
  }
  return g;
}

// ---------------------------------------------------------------------------
// Barnes–Hut gather over lie_sphere_tree (6D cov on section spheres)
// ---------------------------------------------------------------------------

/// Far-field `E_ss` density for query `S_q` against a lumped node: monopole
/// `M φ(|⟨S_q,S̄⟩|)` plus optional quadrupole `(1/2) φ'' Σ m ⟨S_q,δS⟩²`.
/// Quad applies only when the ⟨S_q,δS⟩ RMS is small vs `|⟨S_q,S̄⟩|` (Taylor
/// regime); otherwise fall back to monopole.
inline real lie_lift_ss_far(const vec6 &S_q, real M, const vec6 &S_avg,
                            const mat6 &S_quad, real p, real eps,
                            bool use_quad) {
  const real c0 = lie_dot(S_q, S_avg);
  const real u0 = std::abs(c0);
  const real phi = std::pow(eps + u0, -p);
  real out = M * phi;
  if (!use_quad || M <= real(0))
    return out;
  const real qform = lie_quad_form(S_q, S_quad);
  const real fluc = std::sqrt(std::max(real(0), qform / M));
  if (fluc > real(0.25) * (eps + u0))
    return out; // outside the second-order regime
  const real phi_pp =
      p * (p + real(1)) * std::pow(eps + u0, -p - real(2));
  out += real(0.5) * phi_pp * qform;
  return out;
}

/// Far-field `E_bar` density: monopole `M ψ(r₀)` with
/// `r₀ = ⟨S_i,P̄⟩/⟨P_i,P̄⟩`, plus the Euclidean Hessian quadrupole of
/// `ψ(⟨S_i,P⟩/⟨P_i,P⟩)` on `Q_P`. With `w = S_i − r₀ P_i`, `d₀ = ⟨P_i,P̄⟩`:
/// `½ ψ'' ‖δr_lin‖²_Q − ψ' (P_i♭ᵀ Q w♭) / d₀²` (the second term is the
/// rational-map Hessian of the pencil ratio).
inline real lie_lift_bar_far(const vec6 &S_i, const vec6 &P_i, real M,
                             const vec6 &P_avg, const mat6 &P_quad, real p,
                             real eps, bool use_quad) {
  bool floored = false;
  const real d0 = lie_lift_pencil_den(P_i, P_avg, eps, floored);
  const real n0 = lie_dot(S_i, P_avg);
  const real r0 = n0 / d0;
  const real a = eps * eps;
  const real base = a + r0 * r0;
  const real psi = std::pow(base, real(0.5) * p);
  real out = M * psi;
  if (!use_quad || M <= real(0) || floored)
    return out;
  const vec6 w = S_i - r0 * P_i;
  const real qform = lie_quad_form(w, P_quad);
  const real fluc =
      std::sqrt(std::max(real(0), qform / M)) / std::max(std::abs(d0), eps);
  if (fluc > real(0.25) * (eps + std::abs(r0)))
    return out;
  // ψ = (a+r²)^{p/2}
  const real psi_p = p * r0 * std::pow(base, real(0.5) * p - real(1));
  const real psi_pp =
      p * std::pow(base, real(0.5) * p - real(1)) +
      p * (p - real(2)) * r0 * r0 * std::pow(base, real(0.5) * p - real(2));
  const real cross = lie_flat(P_i).dot(P_quad * lie_flat(w));
  const real inv_d2 = real(1) / (d0 * d0);
  out += real(0.5) * psi_pp * qform * inv_d2;
  out -= psi_p * cross * inv_d2;
  return out;
}

/// ∂/∂α of far `E_bar` along `(dS, dP) = ∂(S_i,P_i)/∂α`.
inline real lie_lift_bar_far_d(const vec6 &S_i, const vec6 &P_i,
                               const vec6 &dS, const vec6 &dP, real M,
                               const vec6 &P_avg, const mat6 &P_quad, real p,
                               real eps, bool use_quad) {
  bool floored = false;
  const real d0 = lie_lift_pencil_den(P_i, P_avg, eps, floored);
  const real n0 = lie_dot(S_i, P_avg);
  const real r0 = n0 / d0;
  const real a = eps * eps;
  const real base = a + r0 * r0;
  const real dn = lie_dot(dS, P_avg);
  const real dd = floored ? real(0) : lie_dot(dP, P_avg);
  const real dr0 = (dn * d0 - n0 * dd) / (d0 * d0);
  const real psi_p = p * r0 * std::pow(base, real(0.5) * p - real(1));
  real out = M * psi_p * dr0;
  if (!use_quad || M <= real(0) || floored)
    return out;
  const vec6 w = S_i - r0 * P_i;
  const real qform = lie_quad_form(w, P_quad);
  const real fluc =
      std::sqrt(std::max(real(0), qform / M)) / std::max(std::abs(d0), eps);
  if (fluc > real(0.25) * (eps + std::abs(r0)))
    return out;
  const real psi_pp =
      p * std::pow(base, real(0.5) * p - real(1)) +
      p * (p - real(2)) * r0 * r0 * std::pow(base, real(0.5) * p - real(2));
  // ∂ψ''/∂r via product rule on the two terms.
  const real dpsi_pp_dr =
      p * (real(0.5) * p - real(1)) * real(2) * r0 *
          std::pow(base, real(0.5) * p - real(2)) +
      p * (p - real(2)) *
          (real(2) * r0 * std::pow(base, real(0.5) * p - real(2)) +
           r0 * r0 * (real(0.5) * p - real(2)) * real(2) * r0 *
               std::pow(base, real(0.5) * p - real(3)));
  const vec6 dw = dS - dr0 * P_i - r0 * dP;
  const vec6 fw = lie_flat(w);
  const vec6 fPi = lie_flat(P_i);
  const vec6 fdw = lie_flat(dw);
  const vec6 fdP = lie_flat(dP);
  const real dqform = real(2) * fw.dot(P_quad * fdw);
  const real cross = fPi.dot(P_quad * fw);
  const real dcross = fdP.dot(P_quad * fw) + fPi.dot(P_quad * fdw);
  const real inv_d2 = real(1) / (d0 * d0);
  const real d_inv_d2 = floored ? real(0) : real(-2) * dd / (d0 * d0 * d0);
  out += real(0.5) *
         (dpsi_pp_dr * dr0 * qform * inv_d2 + psi_pp * dqform * inv_d2 +
          psi_pp * qform * d_inv_d2);
  // −ψ' cross / d₀²
  out -= psi_pp * dr0 * cross * inv_d2 + psi_p * dcross * inv_d2 +
         psi_p * cross * d_inv_d2;
  return out;
}

namespace detail_lc {

inline real pow_half(real base, real p) {
  if (p == real(2))
    return base;
  if (p == real(3))
    return base * std::sqrt(base);
  if (p == real(4))
    return base * base;
  if (p == real(6))
    return base * base * base;
  return std::pow(base, real(0.5) * p);
}

inline real pow_half_m1(real base, real p) {
  if (p == real(2))
    return real(1);
  if (p == real(3))
    return std::sqrt(base);
  if (p == real(4))
    return base;
  if (p == real(6))
    return base * base;
  return std::pow(base, real(0.5) * p - real(1));
}

inline real pow_neg(real u, real p) {
  if (p == real(2))
    return real(1) / (u * u);
  if (p == real(3))
    return real(1) / (u * u * u);
  if (p == real(4)) {
    const real u2 = u * u;
    return real(1) / (u2 * u2);
  }
  return std::pow(u, -p);
}

inline real pow_neg_p1(real u, real p) {
  if (p == real(2))
    return real(1) / (u * u * u);
  if (p == real(3)) {
    const real u2 = u * u;
    return real(1) / (u2 * u2);
  }
  if (p == real(4)) {
    const real u2 = u * u;
    return real(1) / (u2 * u2 * u);
  }
  return std::pow(u, -p - real(1));
}

/// Top-down O(N) distribution of affine cluster gradients
/// Σ_{ancestors C} m_k (b_C + A_C (v_k - v̄_C)) onto per-primitive vec6 grads.
inline void distribute_node_grads(
    const lie_sphere_tree &tree, const std::vector<vec6> &node_b,
    const std::vector<mat6> &node_G, bool with_quad, bool use_S_leaf,
    std::vector<vec6> &prim_grad) {
  const size_t n = tree.indices_.size();
  const size_t ni = tree.internal_nodes_.size();
  prim_grad.assign(n, vec6::Zero());
  if (n == 0 || ni == 0)
    return;

  std::vector<vec6> cur_b(ni, vec6::Zero());
  std::vector<mat6> cur_A;
  if (with_quad)
    cur_A.assign(ni, mat6::Zero());

  for (const index_t id_signed : tree.bfs_order_) {
    const size_t uid = static_cast<size_t>(id_signed);
    const auto &node = tree.internal_nodes_[uid];
    if (node.split == arp::UNULL)
      continue;
    const real M = tree.mass(id_signed);
    vec6 b_cur = cur_b[uid] + node_b[uid];
    mat6 A_cur = mat6::Zero();
    if (with_quad) {
      const mat6 twoG = real(2) * node_G[uid];
      A_cur = cur_A[uid] + twoG;
      if (M > real(0)) {
        const vec6 vbar =
            (use_S_leaf ? tree.S_sum(id_signed) : tree.P_sum(id_signed)) / M;
        b_cur.noalias() -= twoG * vbar;
      }
    }

    auto push_child = [&](bool is_leaf, index_t child_idx) {
      const size_t c = static_cast<size_t>(child_idx);
      if (is_leaf) {
        const size_t prim = static_cast<size_t>(tree.indices_[c]);
        const real ml = tree.leaf_mass_[c];
        if (with_quad) {
          const vec6 &v =
              use_S_leaf ? tree.leaf_S_[c] : tree.leaf_P_[c];
          prim_grad[prim] += ml * (b_cur + A_cur * v);
        } else {
          prim_grad[prim] += ml * b_cur;
        }
      } else {
        cur_b[c] += b_cur;
        if (with_quad)
          cur_A[c] += A_cur;
      }
    };
    push_child(arp::left_leaf(node),
               arp::left_leaf(node) ? node.start : node.split);
    push_child(arp::right_leaf(node),
               arp::right_leaf(node) ? node.end : (node.split + 1));
  }
}

/// Accumulate query + node reactions for far `w_bar` cluster contribution
/// `scale_w * lie_lift_bar_far(S_i, P_i, M, P_avg, QP, ...)`.
inline void accum_bar_far_grad(
    const vec6 &S_i, const vec6 &P_i, real M, const vec6 &P_avg,
    const mat6 &P_quad, real p, real eps, bool use_quad, real scale_w,
    vec6 &g_Si, vec6 &g_Pi, vec6 &node_bP, mat6 *node_GQP) {
  if (M <= real(0) || scale_w == real(0))
    return;
  bool floored = false;
  const real d0 = lie_lift_pencil_den(P_i, P_avg, eps, floored);
  const real n0 = lie_dot(S_i, P_avg);
  const real r0 = n0 / d0;
  const real a = eps * eps;
  const real base = a + r0 * r0;
  const real psi_p = p * r0 * pow_half_m1(base, p);

  real dE_dr0 = M * psi_p;
  real dE_dd0_direct = real(0);
  vec6 g_Si_quad = vec6::Zero();
  vec6 g_Pi_quad = vec6::Zero();

  if (use_quad && !floored && node_GQP != nullptr) {
    const vec6 w = S_i - r0 * P_i;
    const vec6 fw = lie_flat(w);
    const vec6 QP_fw = P_quad * fw;
    const real qform = fw.dot(QP_fw);
    const real fluc =
        std::sqrt(std::max(real(0), qform / M)) / std::max(std::abs(d0), eps);
    if (fluc <= real(0.25) * (eps + std::abs(r0))) {
      const vec6 fPi = lie_flat(P_i);
      const vec6 QP_fPi = P_quad * fPi;
      const real cross = fPi.dot(QP_fw);
      const real fPi_Q_fPi = fPi.dot(QP_fPi);
      const real inv_d2 = real(1) / (d0 * d0);
      const real base_m1 = pow_half_m1(base, p);
      const real base_m2 = base_m1 / base;
      const real base_m3 = base_m2 / base;
      const real psi_pp =
          p * base_m1 + p * (p - real(2)) * r0 * r0 * base_m2;
      const real psi_ppp =
          real(3) * p * (p - real(2)) * r0 * base_m2 +
          p * (p - real(2)) * (p - real(4)) * r0 * r0 * r0 * base_m3;

      dE_dr0 += inv_d2 * (real(0.5) * psi_ppp * qform -
                          real(2) * psi_pp * cross + psi_p * fPi_Q_fPi);
      dE_dd0_direct = -(psi_pp * qform - real(2) * psi_p * cross) / (d0 * d0 * d0);

      const vec6 v_dfw = inv_d2 * (psi_pp * QP_fw - psi_p * QP_fPi);
      const vec6 eta_v_dfw = lie_flat(v_dfw);
      const vec6 eta_QP_fw = lie_flat(QP_fw);
      g_Si_quad = eta_v_dfw;
      g_Pi_quad = -r0 * eta_v_dfw - (psi_p * inv_d2) * eta_QP_fw;

      node_GQP->noalias() +=
          (scale_w * real(0.5) * inv_d2) *
          (psi_pp * (fw * fw.transpose()) -
           psi_p * (fPi * fw.transpose() + fw * fPi.transpose()));
    }
  }

  const real cn = dE_dr0 / d0;
  const real cd =
      floored ? real(0) : (-dE_dr0 * r0 / d0 + dE_dd0_direct);
  const vec6 eta_Pavg = lie_flat(P_avg);
  g_Si.noalias() += scale_w * (cn * eta_Pavg + g_Si_quad);
  g_Pi.noalias() += scale_w * (cd * eta_Pavg + g_Pi_quad);
  node_bP.noalias() +=
      (scale_w / M) * lie_flat(cn * S_i + cd * P_i);
}

/// Accumulate query + node reactions for far `w_ss` cluster contribution
/// `scale_ss * lie_lift_ss_far(S_i, M, S_avg, S_quad, ...)`.
inline void accum_ss_far_grad(
    const vec6 &S_i, real M, const vec6 &S_avg, const mat6 &S_quad, real p,
    real eps, bool use_quad, real scale_ss, vec6 &g_Si, vec6 &node_bS,
    mat6 *node_GQS) {
  if (M <= real(0) || scale_ss == real(0))
    return;
  const real c0 = lie_dot(S_i, S_avg);
  const real u0 = std::abs(c0);
  const real sgn = c0 >= real(0) ? real(1) : real(-1);
  const real phi_p = -p * pow_neg_p1(eps + u0, p);
  real dE_du0 = M * phi_p;
  vec6 g_Si_quad = vec6::Zero();

  if (use_quad && node_GQS != nullptr) {
    const vec6 fq = lie_flat(S_i);
    const vec6 QS_fq = S_quad * fq;
    const real qform = fq.dot(QS_fq);
    const real fluc = std::sqrt(std::max(real(0), qform / M));
    if (fluc <= real(0.25) * (eps + u0)) {
      const real phi_pp = p * (p + real(1)) * pow_neg_p1(eps + u0, p + real(1));
      const real phi_ppp =
          -p * (p + real(1)) * (p + real(2)) * pow_neg_p1(eps + u0, p + real(2));
      dE_du0 += real(0.5) * phi_ppp * qform;
      g_Si_quad = phi_pp * lie_flat(QS_fq);
      node_GQS->noalias() += (scale_ss * real(0.5) * phi_pp) * (fq * fq.transpose());
    }
  }

  const real cc = sgn * dE_du0;
  g_Si.noalias() += scale_ss * (cc * lie_flat(S_avg) + g_Si_quad);
  node_bS.noalias() += (scale_ss * cc / M) * lie_flat(S_i);
}

inline vec3 map_dP_grad(const vec6 &gP, const vec3 &x) {
  return gP.segment<3>(2) + (gP[0] - gP[1]) * x;
}

inline vec3 map_dS_grad_x(const vec6 &gS, const vec3 &x, const vec3 &N,
                          real kappa) {
  return kappa * map_dP_grad(gS, x) + (gS[0] - gS[1]) * N;
}

} // namespace detail_lc

/// Barnes–Hut E_bar + E_ss via `lie_sphere_tree`. `bh_eps <= 0` → dense exact.
/// `use_quad` enables quadrupole corrections (`Q_P` for bar, `Q_S` for ss).
inline lie_lift_energy_parts lie_lift_energy_bar_ss_bh(
    const std::vector<vec3> &x, const std::vector<vec3> &N,
    const std::vector<real> &kappa, const std::vector<real> &ell,
    real w_bar = 1, real w_ss = 1, real p = 2, real eps = 1e-4,
    int skip_adjacent = 1, int n0 = 0, real bh_eps = 0.35,
    bool use_quad = true, const curve_components *comps = nullptr) {
  if (bh_eps <= real(0))
    return lie_lift_energy_bar_ss(x, N, kappa, ell, w_bar, w_ss, p, eps,
                                  skip_adjacent, n0, comps);

  lie_lift_energy_parts out;
  const int n = static_cast<int>(x.size());
  if (n == 0 || static_cast<int>(N.size()) != n ||
      static_cast<int>(kappa.size()) != n)
    return out;

  std::vector<vec6> S(n), P(n);
  std::vector<real> mass(n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (n > 256)
#endif
  for (int i = 0; i < n; ++i) {
    const lie_contact_element L = lie_contact(x[i], N[i]);
    P[i] = L.point;
    S[i] = kappa[i] * L.point + L.plane;
    mass[i] = ell.empty() ? real(1) : ell[static_cast<size_t>(i)];
  }

  const lie_sphere_tree tree = *lie_sphere_tree::create(S, P, mass, use_quad);

  real total_bar = 0, total_ss = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) reduction(+ : total_bar, total_ss) if (n > 128)
#endif
  for (int i = 0; i < n; ++i) {
    real bar_acc = 0, ss_acc = 0;
    const real w_i = mass[i];
    traverse_lie_opening(
        tree, i, S[i], bh_eps,
        [&](index_t node_id) {
          const real M = tree.mass(node_id);
          if (M <= real(0))
            return;
          const vec6 S_avg = tree.S_sum(node_id) / M;
          const vec6 P_avg = tree.P_sum(node_id) / M;
          if (w_bar != real(0)) {
            static const mat6 zero_mat = mat6::Zero();
            const mat6 &QP = use_quad ? tree.P_quad(node_id) : zero_mat;
            bar_acc +=
                w_i * lie_lift_bar_far(S[i], P[i], M, P_avg, QP, p, eps,
                                       use_quad);
          }
          if (w_ss != real(0)) {
            static const mat6 zero_mat = mat6::Zero();
            const mat6 &QS = use_quad ? tree.S_quad(node_id) : zero_mat;
            ss_acc += real(0.5) * w_i *
                      lie_lift_ss_far(S[i], M, S_avg, QS, p, eps, use_quad);
          }
        },
        [&](index_t /*leaf_id*/, index_t prim) {
          const int j = static_cast<int>(prim);
          if (j == i || lie_lift_pair_skip(i, j, n, skip_adjacent, n0, comps))
            return;
          const real wij = w_i * mass[j];
          if (w_bar != real(0)) {
            const real r = lie_lift_pencil_ratio(S[i], P[i], P[j], eps);
            bar_acc += wij * detail_lc::pow_half(eps * eps + r * r, p);
          }
          if (w_ss != real(0)) {
            const real inn = std::abs(lie_dot(S[i], S[j]));
            ss_acc += real(0.5) * wij * detail_lc::pow_neg(eps + inn, p);
          }
        });
    total_bar += bar_acc;
    total_ss += ss_acc;
  }
  out.bar = total_bar;
  out.ss = total_ss;
  out.total = w_bar * out.bar + w_ss * out.ss;
  return out;
}

/// ∂/∂α of far `E_ss` density along `dS = ∂S_q/∂α` (query-side only).
inline real lie_lift_ss_far_dS(const vec6 &S_q, const vec6 &dS, real M,
                               const vec6 &S_avg, const mat6 &S_quad, real p,
                               real eps, bool use_quad) {
  const real c0 = lie_dot(S_q, S_avg);
  const real u0 = std::abs(c0);
  const real sgn = c0 >= real(0) ? real(1) : real(-1);
  const real dc = lie_dot(dS, S_avg);
  const real du = sgn * dc;
  const real phi_p = -p * std::pow(eps + u0, -p - real(1));
  real out = M * phi_p * du;
  if (!use_quad || M <= real(0))
    return out;
  const vec6 fq = lie_flat(S_q);
  const real qform = fq.dot(S_quad * fq);
  const real fluc = std::sqrt(std::max(real(0), qform / M));
  if (fluc > real(0.25) * (eps + u0))
    return out;
  const real phi_pp =
      p * (p + real(1)) * std::pow(eps + u0, -p - real(2));
  const real phi_ppp =
      -p * (p + real(1)) * (p + real(2)) * std::pow(eps + u0, -p - real(3));
  const vec6 fd = lie_flat(dS);
  const real dqform = real(2) * fq.dot(S_quad * fd);
  out += real(0.5) * (phi_ppp * du * qform + phi_pp * dqform);
  return out;
}

/// Analytic ∇_κ via the contact tree walk. Includes exact E_ss cluster reaction
/// via top-down tree push (`bh_eps <= 0` → dense `lie_lift_grad_kappa`).
inline std::vector<real> lie_lift_grad_kappa_bh(
    const std::vector<vec3> &x, const std::vector<vec3> &N,
    const std::vector<real> &kappa, const std::vector<real> &ell,
    real w_bar = 1, real w_ss = 1, real p = 2, real eps = 1e-4,
    int skip_adjacent = 1, int n0 = 0, real bh_eps = 0.35,
    bool use_quad = true, const curve_components *comps = nullptr) {
  if (bh_eps <= real(0))
    return lie_lift_grad_kappa(x, N, kappa, ell, w_bar, w_ss, p, eps,
                               skip_adjacent, n0, comps);

  const int n = static_cast<int>(x.size());
  std::vector<real> gk(n, 0);
  if (n == 0 || static_cast<int>(N.size()) != n ||
      static_cast<int>(kappa.size()) != n)
    return gk;

  std::vector<vec6> S(n), P(n);
  std::vector<real> mass(n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (n > 256)
#endif
  for (int i = 0; i < n; ++i) {
    const lie_contact_element L = lie_contact(x[i], N[i]);
    P[i] = L.point;
    S[i] = kappa[i] * L.point + L.plane;
    mass[i] = ell.empty() ? real(1) : ell[static_cast<size_t>(i)];
  }
  const lie_sphere_tree tree = *lie_sphere_tree::create(S, P, mass, use_quad);
  const size_t ni = tree.internal_nodes_.size();
  static const mat6 zero_mat = mat6::Zero();

  int nthreads = 1;
#ifdef _OPENMP
  if (n > 128)
    nthreads = omp_get_max_threads();
#endif
  std::vector<std::vector<real>> gk_tls(static_cast<size_t>(nthreads),
                                        std::vector<real>(static_cast<size_t>(n), real(0)));
  std::vector<std::vector<vec6>> bS_tls(
      static_cast<size_t>(nthreads), std::vector<vec6>(ni, vec6::Zero()));
  std::vector<std::vector<mat6>> GQS_tls;
  if (w_ss != real(0) && use_quad)
    GQS_tls.assign(static_cast<size_t>(nthreads),
                   std::vector<mat6>(ni, mat6::Zero()));

#ifdef _OPENMP
#pragma omp parallel if (n > 128)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    if (n > 128)
      tid = omp_get_thread_num();
#endif
    auto &gk_loc = gk_tls[static_cast<size_t>(tid)];
    auto &bS_loc = bS_tls[static_cast<size_t>(tid)];
    auto *GQS_loc = (w_ss != real(0) && use_quad)
                        ? &GQS_tls[static_cast<size_t>(tid)]
                        : nullptr;

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
    for (int i = 0; i < n; ++i) {
      const real w_i = mass[i];
      vec6 g_Si_ss = vec6::Zero();
      traverse_lie_opening(
          tree, i, S[i], bh_eps,
          [&](index_t node_id) {
            const real M = tree.mass(node_id);
            if (M <= real(0))
              return;
            const size_t nid = static_cast<size_t>(node_id);
            if (w_bar != real(0)) {
              const vec6 P_avg = tree.P_sum(node_id) / M;
              const mat6 &QP = use_quad ? tree.P_quad(node_id) : zero_mat;
              gk_loc[i] += w_bar * w_i *
                           lie_lift_bar_far_d(S[i], P[i], P[i], vec6::Zero(), M,
                                              P_avg, QP, p, eps, use_quad);
            }
            if (w_ss != real(0)) {
              const vec6 S_avg = tree.S_sum(node_id) / M;
              const mat6 &QS = use_quad ? tree.S_quad(node_id) : zero_mat;
              mat6 *GQS_ptr = GQS_loc ? &(*GQS_loc)[nid] : nullptr;
              detail_lc::accum_ss_far_grad(S[i], M, S_avg, QS, p, eps, use_quad,
                                           real(0.5) * w_ss * w_i, g_Si_ss,
                                           bS_loc[nid], GQS_ptr);
            }
          },
          [&](index_t /*leaf_id*/, index_t prim) {
            const int j = static_cast<int>(prim);
            if (j == i || lie_lift_pair_skip(i, j, n, skip_adjacent, n0, comps))
              return;
            const real wij = w_i * mass[j];
            if (w_bar != real(0)) {
              real den = lie_dot(P[i], P[j]);
              if (std::abs(den) < eps)
                den = den >= real(0) ? eps : -eps;
              const real r = lie_dot(S[i], P[j]) / den;
              const real dr = lie_dot(P[i], P[j]) / den;
              const real base = eps * eps + r * r;
              gk_loc[i] +=
                  w_bar * wij * p * r * detail_lc::pow_half_m1(base, p) * dr;
            }
            if (w_ss != real(0)) {
              const real c = lie_dot(S[i], S[j]);
              const real ac = std::abs(c);
              const real sgn = c >= real(0) ? real(1) : real(-1);
              const real factor = real(0.5) * w_ss * wij * (-p) *
                                  detail_lc::pow_neg_p1(eps + ac, p) * sgn;
              gk_loc[i] += factor * lie_dot(P[i], S[j]);
              gk_loc[j] += factor * lie_dot(S[i], P[j]);
            }
          });
      if (w_ss != real(0))
        gk_loc[i] += g_Si_ss.dot(P[i]);
    }
  }

  for (int t = 0; t < nthreads; ++t) {
    const auto &gkl = gk_tls[static_cast<size_t>(t)];
    for (int i = 0; i < n; ++i)
      gk[i] += gkl[i];
  }

  if (w_ss != real(0) && ni > 0) {
    std::vector<vec6> node_bS(ni, vec6::Zero());
    std::vector<mat6> node_GQS;
    if (use_quad)
      node_GQS.assign(ni, mat6::Zero());
    for (int t = 0; t < nthreads; ++t) {
      const auto &bsl = bS_tls[static_cast<size_t>(t)];
      for (size_t id = 0; id < ni; ++id)
        node_bS[id] += bsl[id];
      if (use_quad) {
        const auto &gql = GQS_tls[static_cast<size_t>(t)];
        for (size_t id = 0; id < ni; ++id)
          node_GQS[id] += gql[id];
      }
    }
    std::vector<vec6> prim_gS;
    detail_lc::distribute_node_grads(tree, node_bS, node_GQS, use_quad,
                                     /*use_S_leaf=*/true, prim_gS);
    for (int i = 0; i < n; ++i)
      gk[i] += prim_gS[static_cast<size_t>(i)].dot(P[static_cast<size_t>(i)]);
  }
  return gk;
}

/// Tree force gather: analytic `∇x` and `∇κ` on the contact walk with exact
/// Newton cluster reactions (`bh_eps <= 0` → dense analytic).
inline lie_lift_grads lie_lift_grads_bh(
    const std::vector<vec3> &x, const std::vector<vec3> &N,
    const std::vector<real> &kappa, const std::vector<real> &ell,
    real w_bar = 1, real w_ss = 1, real p = 2, real eps = 1e-4,
    int skip_adjacent = 1, int n0 = 0, real bh_eps = 0.35,
    bool use_quad = true, const curve_components *comps = nullptr) {
  if (bh_eps <= real(0))
    return lie_lift_grads_analytic(x, N, kappa, ell, w_bar, w_ss, p, eps,
                                   skip_adjacent, n0, comps);

  const int n = static_cast<int>(x.size());
  lie_lift_grads g;
  g.gx.assign(n, vec3::Zero());
  g.gk.assign(n, 0);
  if (n == 0 || static_cast<int>(N.size()) != n ||
      static_cast<int>(kappa.size()) != n)
    return g;

  std::vector<vec6> S(n), P(n);
  std::vector<real> mass(n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (n > 256)
#endif
  for (int i = 0; i < n; ++i) {
    const lie_contact_element L = lie_contact(x[i], N[i]);
    P[i] = L.point;
    S[i] = kappa[i] * L.point + L.plane;
    mass[i] = ell.empty() ? real(1) : ell[static_cast<size_t>(i)];
  }
  const lie_sphere_tree tree = *lie_sphere_tree::create(S, P, mass, use_quad);
  const size_t ni = tree.internal_nodes_.size();
  static const mat6 zero_mat = mat6::Zero();
  const real eps2 = eps * eps;

  int nthreads = 1;
#ifdef _OPENMP
  if (n > 128)
    nthreads = omp_get_max_threads();
#endif
  const size_t nt = static_cast<size_t>(nthreads);
  std::vector<std::vector<vec3>> gx_tls(nt, std::vector<vec3>(n, vec3::Zero()));
  std::vector<std::vector<real>> gk_tls(nt, std::vector<real>(n, real(0)));
  std::vector<std::vector<vec6>> bP_tls, bS_tls;
  std::vector<std::vector<mat6>> GQP_tls, GQS_tls;
  if (w_bar != real(0)) {
    bP_tls.assign(nt, std::vector<vec6>(ni, vec6::Zero()));
    if (use_quad)
      GQP_tls.assign(nt, std::vector<mat6>(ni, mat6::Zero()));
  }
  if (w_ss != real(0)) {
    bS_tls.assign(nt, std::vector<vec6>(ni, vec6::Zero()));
    if (use_quad)
      GQS_tls.assign(nt, std::vector<mat6>(ni, mat6::Zero()));
  }

#ifdef _OPENMP
#pragma omp parallel if (n > 128)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    if (n > 128)
      tid = omp_get_thread_num();
#endif
    const size_t ut = static_cast<size_t>(tid);
    auto &gx_loc = gx_tls[ut];
    auto &gk_loc = gk_tls[ut];
    auto *bP_loc = (w_bar != real(0)) ? &bP_tls[ut] : nullptr;
    auto *bS_loc = (w_ss != real(0)) ? &bS_tls[ut] : nullptr;
    auto *GQP_loc = (w_bar != real(0) && use_quad) ? &GQP_tls[ut] : nullptr;
    auto *GQS_loc = (w_ss != real(0) && use_quad) ? &GQS_tls[ut] : nullptr;

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
    for (int i = 0; i < n; ++i) {
      const real w_i = mass[i];
      const vec3 xi = x[i];
      const vec3 Ni = N[i];
      const real ki = kappa[i];
      vec6 g_Si = vec6::Zero(), g_Pi = vec6::Zero();

      traverse_lie_opening(
          tree, i, S[i], bh_eps,
          [&](index_t node_id) {
            const real M = tree.mass(node_id);
            if (M <= real(0))
              return;
            const size_t nid = static_cast<size_t>(node_id);
            if (w_bar != real(0)) {
              const vec6 P_avg = tree.P_sum(node_id) / M;
              const mat6 &QP = use_quad ? tree.P_quad(node_id) : zero_mat;
              mat6 *GQP_ptr = GQP_loc ? &(*GQP_loc)[nid] : nullptr;
              detail_lc::accum_bar_far_grad(S[i], P[i], M, P_avg, QP, p, eps,
                                            use_quad, w_bar * w_i, g_Si, g_Pi,
                                            (*bP_loc)[nid], GQP_ptr);
            }
            if (w_ss != real(0)) {
              const vec6 S_avg = tree.S_sum(node_id) / M;
              const mat6 &QS = use_quad ? tree.S_quad(node_id) : zero_mat;
              mat6 *GQS_ptr = GQS_loc ? &(*GQS_loc)[nid] : nullptr;
              detail_lc::accum_ss_far_grad(S[i], M, S_avg, QS, p, eps, use_quad,
                                           real(0.5) * w_ss * w_i, g_Si,
                                           (*bS_loc)[nid], GQS_ptr);
            }
          },
          [&](index_t /*leaf_id*/, index_t prim) {
            const int j = static_cast<int>(prim);
            if (j == i || lie_lift_pair_skip(i, j, n, skip_adjacent, n0, comps))
              return;
            const real wij = w_i * mass[j];
            const vec3 dp = x[j] - xi;
            const real d2 = dp.squaredNorm();
            if (w_bar != real(0)) {
              const real dot_P = real(-0.5) * d2;
              const bool floored = std::abs(dot_P) < eps;
              const real den = floored ? (dot_P >= real(0) ? eps : -eps) : dot_P;
              const real num = ki * dot_P + Ni.dot(dp);
              const real r = num / den;
              const real dpsi_dr =
                  w_bar * wij * p * r * detail_lc::pow_half_m1(eps2 + r * r, p);
              const real inv_den2 = real(1) / (den * den);
              gk_loc[i] += dpsi_dr * (dot_P / den);
              const vec3 dnum_i = ki * dp - Ni;
              const vec3 gx_bar =
                  (dpsi_dr * inv_den2) *
                  (floored ? vec3(den * dnum_i) : vec3(den * dnum_i - num * dp));
              gx_loc[i] += gx_bar;
              gx_loc[j] -= gx_bar;
            }
            if (w_ss != real(0)) {
              const vec3 Nj = N[j];
              const real kj = kappa[j];
              const real c = real(-0.5) * ki * kj * d2 - ki * Nj.dot(dp) +
                             kj * Ni.dot(dp) + (Ni.dot(Nj) - real(1));
              const real ac = std::abs(c);
              const real sgn = c >= real(0) ? real(1) : real(-1);
              const real factor = real(0.5) * w_ss * wij * (-p) *
                                  detail_lc::pow_neg_p1(eps + ac, p) * sgn;
              const vec3 dc_xi = (ki * kj) * dp + ki * Nj - kj * Ni;
              const vec3 gx_ss = factor * dc_xi;
              gx_loc[i] += gx_ss;
              gx_loc[j] -= gx_ss;
              gk_loc[i] +=
                  factor * (real(-0.5) * kj * d2 - Nj.dot(dp));
              gk_loc[j] +=
                  factor * (real(-0.5) * ki * d2 + Ni.dot(dp));
            }
          });
      gx_loc[i] += detail_lc::map_dS_grad_x(g_Si, xi, Ni, ki) +
                   detail_lc::map_dP_grad(g_Pi, xi);
      gk_loc[i] += g_Si.dot(P[i]);
    }
  }

  for (size_t t = 0; t < nt; ++t) {
    for (int i = 0; i < n; ++i) {
      g.gx[i] += gx_tls[t][i];
      g.gk[i] += gk_tls[t][i];
    }
  }

  if (w_bar != real(0) && ni > 0) {
    std::vector<vec6> node_bP(ni, vec6::Zero());
    std::vector<mat6> node_GQP;
    if (use_quad)
      node_GQP.assign(ni, mat6::Zero());
    for (size_t t = 0; t < nt; ++t) {
      for (size_t id = 0; id < ni; ++id)
        node_bP[id] += bP_tls[t][id];
      if (use_quad) {
        for (size_t id = 0; id < ni; ++id)
          node_GQP[id] += GQP_tls[t][id];
      }
    }
    std::vector<vec6> prim_gP;
    detail_lc::distribute_node_grads(tree, node_bP, node_GQP, use_quad,
                                     /*use_S_leaf=*/false, prim_gP);
    for (int i = 0; i < n; ++i)
      g.gx[i] += detail_lc::map_dP_grad(prim_gP[i], x[i]);
  }

  if (w_ss != real(0) && ni > 0) {
    std::vector<vec6> node_bS(ni, vec6::Zero());
    std::vector<mat6> node_GQS;
    if (use_quad)
      node_GQS.assign(ni, mat6::Zero());
    for (size_t t = 0; t < nt; ++t) {
      for (size_t id = 0; id < ni; ++id)
        node_bS[id] += bS_tls[t][id];
      if (use_quad) {
        for (size_t id = 0; id < ni; ++id)
          node_GQS[id] += GQS_tls[t][id];
      }
    }
    std::vector<vec6> prim_gS;
    detail_lc::distribute_node_grads(tree, node_bS, node_GQS, use_quad,
                                     /*use_S_leaf=*/true, prim_gS);
    for (int i = 0; i < n; ++i) {
      g.gx[i] += detail_lc::map_dS_grad_x(prim_gS[i], x[i], N[i], kappa[i]);
      g.gk[i] += prim_gS[i].dot(P[i]);
    }
  }
  return g;
}

/// Fused dense Euclidean-3D dual-axis E_bar + E_ss (supports separate eps_bar,
/// eps_ss, optional dual (B, kappa_B) averaged by 0.5). Exact parity with
/// `eval_axis_energy` for bh_eps <= 0.
inline lie_lift_energy_parts lie_lift_energy_dual_bar_ss_dense(
    const std::vector<vec3> &x, const std::vector<vec3> &N,
    const std::vector<real> &kappa_N, const std::vector<vec3> *B,
    const std::vector<real> *kappa_B, const std::vector<real> &ell,
    real w_bar, real w_ss, real p, real eps_bar, real eps_ss,
    int skip_adjacent, int n0, bool isotropic_bar = false,
    const curve_components *comps = nullptr) {
  lie_lift_energy_parts out;
  const int n = static_cast<int>(x.size());
  if (n == 0 || static_cast<int>(N.size()) != n ||
      static_cast<int>(kappa_N.size()) != n)
    return out;
  const bool use_dual = (B != nullptr && kappa_B != nullptr &&
                         static_cast<int>(B->size()) == n &&
                         static_cast<int>(kappa_B->size()) == n);
  const bool iso_bar = isotropic_bar && use_dual;
  const real axis_scale = use_dual ? real(0.5) : real(1);
  const real bar_axis_scale = iso_bar ? real(1) : axis_scale;
  const real eps2 = eps_bar * eps_bar;

  real bar_sum = 0, ss_sum = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) reduction(+ : bar_sum, ss_sum) if (n > 128)
#endif
  for (int i = 0; i < n; ++i) {
    const vec3 xi = x[i];
    const vec3 Ni = N[i];
    const real kNi = kappa_N[i];
    const vec3 Bi = use_dual ? (*B)[i] : vec3::Zero();
    const real kBi = use_dual ? (*kappa_B)[i] : real(0);
    const real wi = ell.empty() ? real(1) : ell[static_cast<size_t>(i)];

    for (int j = i + 1; j < n; ++j) {
      if (lie_lift_pair_skip(i, j, n, skip_adjacent, n0, comps))
        continue;
      const vec3 dp = x[j] - xi;
      const real d2 = dp.squaredNorm();
      const real wj = ell.empty() ? real(1) : ell[static_cast<size_t>(j)];
      const real wij = wi * wj * axis_scale;

      if (w_bar != real(0)) {
        const real dot_P = real(-0.5) * d2;
        const real den =
            (std::abs(dot_P) < eps_bar)
                ? (dot_P >= real(0) ? eps_bar : -eps_bar)
                : dot_P;
        const real inv_den = real(1) / den;

        const real rN_ij = (kNi * dot_P + Ni.dot(dp)) * inv_den;
        const real rN_ji = (kappa_N[j] * dot_P - N[j].dot(dp)) * inv_den;
        real b_pair = real(0);
        if (iso_bar) {
          const real rB_ij = (kBi * dot_P + Bi.dot(dp)) * inv_den;
          const real rB_ji = ((*kappa_B)[j] * dot_P - (*B)[j].dot(dp)) * inv_den;
          b_pair = detail_lc::pow_half(eps2 + rN_ij * rN_ij + rB_ij * rB_ij, p) +
                   detail_lc::pow_half(eps2 + rN_ji * rN_ji + rB_ji * rB_ji, p);
          bar_sum += (wi * wj * bar_axis_scale) * b_pair;
        } else {
          b_pair = detail_lc::pow_half(eps2 + rN_ij * rN_ij, p) +
                   detail_lc::pow_half(eps2 + rN_ji * rN_ji, p);
          if (use_dual) {
            const real rB_ij = (kBi * dot_P + Bi.dot(dp)) * inv_den;
            const real rB_ji = ((*kappa_B)[j] * dot_P - (*B)[j].dot(dp)) * inv_den;
            b_pair += detail_lc::pow_half(eps2 + rB_ij * rB_ij, p) +
                      detail_lc::pow_half(eps2 + rB_ji * rB_ji, p);
          }
          bar_sum += wij * b_pair;
        }
      }

      if (w_ss != real(0)) {
        const vec3 Nj = N[j];
        const real kNj = kappa_N[j];
        const real cN = real(-0.5) * kNi * kNj * d2 - kNi * Nj.dot(dp) +
                        kNj * Ni.dot(dp) + (Ni.dot(Nj) - real(1));
        real s_pair = detail_lc::pow_neg(eps_ss + std::abs(cN), p);
        if (use_dual) {
          const vec3 Bj = (*B)[j];
          const real kBj = (*kappa_B)[j];
          const real cB = real(-0.5) * kBi * kBj * d2 - kBi * Bj.dot(dp) +
                          kBj * Bi.dot(dp) + (Bi.dot(Bj) - real(1));
          s_pair += detail_lc::pow_neg(eps_ss + std::abs(cB), p);
        }
        ss_sum += wij * s_pair;
      }
    }
  }
  out.bar = bar_sum;
  out.ss = ss_sum;
  out.total = w_bar * out.bar + w_ss * out.ss;
  return out;
}

/// Fused dense Euclidean-3D dual-axis ∇_x (frozen N, B, kappa, ell).
inline std::vector<vec3> lie_lift_grad_x_dual_bar_ss_dense(
    const std::vector<vec3> &x, const std::vector<vec3> &N,
    const std::vector<real> &kappa_N, const std::vector<vec3> *B,
    const std::vector<real> *kappa_B, const std::vector<real> &ell,
    real w_bar, real w_ss, real p, real eps_bar, real eps_ss,
    int skip_adjacent, int n0, bool isotropic_bar = false,
    const curve_components *comps = nullptr) {
  const int n = static_cast<int>(x.size());
  std::vector<vec3> gx(static_cast<size_t>(n), vec3::Zero());
  if (n == 0 || static_cast<int>(N.size()) != n ||
      static_cast<int>(kappa_N.size()) != n)
    return gx;
  const bool use_dual = (B != nullptr && kappa_B != nullptr &&
                         static_cast<int>(B->size()) == n &&
                         static_cast<int>(kappa_B->size()) == n);
  const bool iso_bar = isotropic_bar && use_dual;
  const real axis_scale = use_dual ? real(0.5) : real(1);
  const real bar_axis_scale = iso_bar ? real(1) : axis_scale;
  const real eps2 = eps_bar * eps_bar;

  int nthreads = 1;
#ifdef _OPENMP
  if (n > 128)
    nthreads = omp_get_max_threads();
#endif
  std::vector<std::vector<vec3>> gx_tls(
      static_cast<size_t>(nthreads),
      std::vector<vec3>(static_cast<size_t>(n), vec3::Zero()));

#ifdef _OPENMP
#pragma omp parallel if (n > 128)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    if (n > 128)
      tid = omp_get_thread_num();
#endif
    auto &g_loc = gx_tls[static_cast<size_t>(tid)];

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
    for (int i = 0; i < n; ++i) {
      const vec3 xi = x[i];
      const vec3 Ni = N[i];
      const real kNi = kappa_N[i];
      const vec3 Bi = use_dual ? (*B)[i] : vec3::Zero();
      const real kBi = use_dual ? (*kappa_B)[i] : real(0);
      const real wi = ell.empty() ? real(1) : ell[static_cast<size_t>(i)];

      for (int j = i + 1; j < n; ++j) {
        if (lie_lift_pair_skip(i, j, n, skip_adjacent, n0, comps))
          continue;
        const vec3 dp = x[j] - xi;
        const real d2 = dp.squaredNorm();
        const real wj = ell.empty() ? real(1) : ell[static_cast<size_t>(j)];
        const real wij = wi * wj * axis_scale;
        vec3 g_xi_pair = vec3::Zero();

        if (w_bar != real(0)) {
          const real dot_P = real(-0.5) * d2;
          const bool floored = std::abs(dot_P) < eps_bar;
          const real den =
              floored ? (dot_P >= real(0) ? eps_bar : -eps_bar) : dot_P;
          const real inv_den = real(1) / den;
          const real inv_den2 = inv_den * inv_den;
          const real sw = w_bar * wi * wj * bar_axis_scale * p;

          if (iso_bar) {
            auto acc_iso = [&](const vec3 &Ns, real ks, const vec3 &Bs, real ksb,
                               const vec3 &dp_loc) -> vec3 {
              const real numN = ks * dot_P + Ns.dot(dp_loc);
              const real numB = ksb * dot_P + Bs.dot(dp_loc);
              const real rN = numN * inv_den;
              const real rB = numB * inv_den;
              const real dpsi =
                  sw * detail_lc::pow_half_m1(eps2 + rN * rN + rB * rB, p) *
                  inv_den2;
              const vec3 dnumN = ks * dp_loc - Ns;
              const vec3 dnumB = ksb * dp_loc - Bs;
              const vec3 gN =
                  rN * (floored ? vec3(den * dnumN)
                                : vec3(den * dnumN - numN * dp_loc));
              const vec3 gB =
                  rB * (floored ? vec3(den * dnumB)
                                : vec3(den * dnumB - numB * dp_loc));
              return dpsi * (gN + gB);
            };
            g_xi_pair += acc_iso(Ni, kNi, Bi, kBi, dp);
            g_xi_pair -=
                acc_iso(N[j], kappa_N[j], (*B)[j], (*kappa_B)[j], -dp);
          } else {
            auto acc_bar_dir = [&](const vec3 &Ns, real ks,
                                   const vec3 &dp_loc) -> vec3 {
              const real num = ks * dot_P + Ns.dot(dp_loc);
              const real r = num * inv_den;
              const real dpsi =
                  sw * r * detail_lc::pow_half_m1(eps2 + r * r, p);
              const vec3 dnum = ks * dp_loc - Ns;
              return (dpsi * inv_den2) *
                     (floored ? vec3(den * dnum)
                              : vec3(den * dnum - num * dp_loc));
            };

            g_xi_pair += acc_bar_dir(Ni, kNi, dp);
            g_xi_pair -= acc_bar_dir(N[j], kappa_N[j], -dp);
            if (use_dual) {
              g_xi_pair += acc_bar_dir(Bi, kBi, dp);
              g_xi_pair -= acc_bar_dir((*B)[j], (*kappa_B)[j], -dp);
            }
          }
        }

        if (w_ss != real(0)) {
          const real sws = w_ss * wij * (-p);
          const vec3 Nj = N[j];
          const real kNj = kappa_N[j];
          const real cN = real(-0.5) * kNi * kNj * d2 - kNi * Nj.dot(dp) +
                          kNj * Ni.dot(dp) + (Ni.dot(Nj) - real(1));
          const real fN = sws *
                          detail_lc::pow_neg_p1(eps_ss + std::abs(cN), p) *
                          (cN >= real(0) ? real(1) : real(-1));
          g_xi_pair += fN * ((kNi * kNj) * dp + kNi * Nj - kNj * Ni);

          if (use_dual) {
            const vec3 Bj = (*B)[j];
            const real kBj = (*kappa_B)[j];
            const real cB = real(-0.5) * kBi * kBj * d2 - kBi * Bj.dot(dp) +
                            kBj * Bi.dot(dp) + (Bi.dot(Bj) - real(1));
            const real fB = sws *
                            detail_lc::pow_neg_p1(eps_ss + std::abs(cB), p) *
                            (cB >= real(0) ? real(1) : real(-1));
            g_xi_pair += fB * ((kBi * kBj) * dp + kBi * Bj - kBj * Bi);
          }
        }

        g_loc[i] += g_xi_pair;
        g_loc[j] -= g_xi_pair;
      }
    }
  }

  for (int t = 0; t < nthreads; ++t) {
    const auto &gl = gx_tls[static_cast<size_t>(t)];
    for (int i = 0; i < n; ++i)
      gx[i] += gl[i];
  }
  return gx;
}

/// Fused Barnes–Hut dual-axis E_bar + E_ss (`O(N log N)`, OpenMP parallel).
/// Optionally reuses an existing `lie_sphere_tree` built on point spheres `P`.
inline lie_lift_energy_parts lie_lift_energy_dual_bar_ss_bh(
    const std::vector<vec3> &x, const std::vector<vec3> &N,
    const std::vector<real> &kappa_N, const std::vector<vec3> *B,
    const std::vector<real> *kappa_B, const std::vector<real> &ell,
    real w_bar, real w_ss, real p, real eps_bar, real eps_ss,
    int skip_adjacent, int n0, real bh_eps, bool use_quad = true,
    const lie_sphere_tree *p_tree_in = nullptr, bool isotropic_bar = false,
    const curve_components *comps = nullptr) {
  if (bh_eps <= real(0))
    return lie_lift_energy_dual_bar_ss_dense(
        x, N, kappa_N, B, kappa_B, ell, w_bar, w_ss, p, eps_bar, eps_ss,
        skip_adjacent, n0, isotropic_bar, comps);

  lie_lift_energy_parts out;
  const int n = static_cast<int>(x.size());
  if (n == 0 || static_cast<int>(N.size()) != n ||
      static_cast<int>(kappa_N.size()) != n)
    return out;
  const bool use_dual = (B != nullptr && kappa_B != nullptr &&
                         static_cast<int>(B->size()) == n &&
                         static_cast<int>(kappa_B->size()) == n);
  const bool iso_bar = isotropic_bar && use_dual;
  const bool use_quad_bar = use_quad && !iso_bar;
  const real axis_scale = use_dual ? real(0.5) : real(1);
  const real bar_axis_scale = iso_bar ? real(1) : axis_scale;

  std::vector<vec6> P(n), SN(n), SB;
  std::vector<real> mass(n);
  if (use_dual)
    SB.resize(n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (n > 256)
#endif
  for (int i = 0; i < n; ++i) {
    const lie_contact_element LN = lie_contact(x[i], N[i]);
    P[i] = LN.point;
    SN[i] = kappa_N[i] * LN.point + LN.plane;
    if (use_dual)
      SB[i] = (*kappa_B)[i] * LN.point +
              lie_plane((*B)[i], (*B)[i].dot(x[i]));
    mass[i] = ell.empty() ? real(1) : ell[static_cast<size_t>(i)];
  }

  real bar_sum = 0, ss_sum = 0;

  if (w_bar != real(0)) {
    const bool need_local_ptree =
        (p_tree_in == nullptr) ||
        (use_quad_bar && p_tree_in->P_quad_.empty() &&
         !p_tree_in->internal_nodes_.empty());
    lie_sphere_tree local_ptree;
    if (need_local_ptree)
      local_ptree.update(P, P, mass, use_quad_bar);
    const lie_sphere_tree &ptree = need_local_ptree ? local_ptree : *p_tree_in;
    const real eps2 = eps_bar * eps_bar;
    static const mat6 zero_mat = mat6::Zero();

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) reduction(+ : bar_sum) if (n > 128)
#endif
    for (int i = 0; i < n; ++i) {
      const real w_i = mass[i];
      real acc = 0;
      traverse_lie_opening(
          ptree, i, P[i], bh_eps,
          [&](index_t node_id) {
            const real M = ptree.mass(node_id);
            if (M <= real(0))
              return;
            const vec6 P_avg = ptree.P_sum(node_id) / M;
            if (iso_bar) {
              bool floored = false;
              const real d0 =
                  lie_lift_pencil_den(P[i], P_avg, eps_bar, floored);
              const real rN = lie_dot(SN[i], P_avg) / d0;
              const real rB = lie_dot(SB[i], P_avg) / d0;
              acc += w_i * bar_axis_scale * M *
                     detail_lc::pow_half(eps2 + rN * rN + rB * rB, p);
            } else {
              const mat6 &QP = use_quad_bar ? ptree.P_quad(node_id) : zero_mat;
              acc += w_i * axis_scale *
                     lie_lift_bar_far(SN[i], P[i], M, P_avg, QP, p, eps_bar,
                                      use_quad_bar);
              if (use_dual)
                acc += w_i * axis_scale *
                       lie_lift_bar_far(SB[i], P[i], M, P_avg, QP, p, eps_bar,
                                        use_quad_bar);
            }
          },
          [&](index_t /*leaf_id*/, index_t prim) {
            const int j = static_cast<int>(prim);
            if (j == i || lie_lift_pair_skip(i, j, n, skip_adjacent, n0, comps))
              return;
            const real wij = w_i * mass[j] * bar_axis_scale;
            const vec3 dp = x[j] - x[i];
            const real d2 = dp.squaredNorm();
            const real dot_P = real(-0.5) * d2;
            const real den =
                (std::abs(dot_P) < eps_bar)
                    ? (dot_P >= real(0) ? eps_bar : -eps_bar)
                    : dot_P;
            const real rN = (kappa_N[i] * dot_P + N[i].dot(dp)) / den;
            if (iso_bar) {
              const real rB =
                  ((*kappa_B)[i] * dot_P + (*B)[i].dot(dp)) / den;
              acc += wij * detail_lc::pow_half(eps2 + rN * rN + rB * rB, p);
            } else {
              acc += wij * detail_lc::pow_half(eps2 + rN * rN, p);
              if (use_dual) {
                const real rB =
                    ((*kappa_B)[i] * dot_P + (*B)[i].dot(dp)) / den;
                acc += wij * detail_lc::pow_half(eps2 + rB * rB, p);
              }
            }
          });
      bar_sum += acc;
    }
  }

  if (w_ss != real(0)) {
    const bool use_quad_ss =
        use_quad &&
        (std::abs(w_ss) > real(0.2) * std::max(std::abs(w_bar), real(1e-12)));
    auto eval_ss_axis = [&](const std::vector<vec6> &S_vec,
                            const std::vector<vec3> &dir_vec,
                            const std::vector<real> &kap_vec) -> real {
      const lie_sphere_tree stree =
          *lie_sphere_tree::create(S_vec, {}, mass, use_quad_ss);
      static const mat6 zero_mat = mat6::Zero();
      real acc_total = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) reduction(+ : acc_total) if (n > 128)
#endif
      for (int i = 0; i < n; ++i) {
        const real w_i = mass[i];
        real acc = 0;
        traverse_lie_opening(
            stree, i, S_vec[i], bh_eps,
            [&](index_t node_id) {
              const real M = stree.mass(node_id);
              if (M <= real(0))
                return;
              const vec6 S_avg = stree.S_sum(node_id) / M;
              const mat6 &QS = use_quad_ss ? stree.S_quad(node_id) : zero_mat;
              acc += real(0.5) * w_i * axis_scale *
                     lie_lift_ss_far(S_vec[i], M, S_avg, QS, p, eps_ss,
                                     use_quad_ss);
            },
            [&](index_t /*leaf_id*/, index_t prim) {
              const int j = static_cast<int>(prim);
              if (j == i ||
                  lie_lift_pair_skip(i, j, n, skip_adjacent, n0, comps))
                return;
              const vec3 dp = x[j] - x[i];
              const real d2 = dp.squaredNorm();
              const real ki = kap_vec[i], kj = kap_vec[j];
              const vec3 &Ni = dir_vec[i], &Nj = dir_vec[j];
              const real c = real(-0.5) * ki * kj * d2 - ki * Nj.dot(dp) +
                             kj * Ni.dot(dp) + (Ni.dot(Nj) - real(1));
              acc += real(0.5) * w_i * mass[j] * axis_scale *
                     detail_lc::pow_neg(eps_ss + std::abs(c), p);
            });
        acc_total += acc;
      }
      return acc_total;
    };
    ss_sum += eval_ss_axis(SN, N, kappa_N);
    if (use_dual)
      ss_sum += eval_ss_axis(SB, *B, *kappa_B);
  }

  out.bar = bar_sum;
  out.ss = ss_sum;
  out.total = w_bar * out.bar + w_ss * out.ss;
  return out;
}

/// Fused Barnes–Hut dual-axis ∇_x (`O(N log N)`, OpenMP parallel, exact
/// top-down cluster reaction matching `lie_lift_energy_dual_bar_ss_bh`).
inline std::vector<vec3> lie_lift_grad_x_dual_bar_ss_bh(
    const std::vector<vec3> &x, const std::vector<vec3> &N,
    const std::vector<real> &kappa_N, const std::vector<vec3> *B,
    const std::vector<real> *kappa_B, const std::vector<real> &ell,
    real w_bar, real w_ss, real p, real eps_bar, real eps_ss,
    int skip_adjacent, int n0, real bh_eps, bool use_quad = true,
    const lie_sphere_tree *p_tree_in = nullptr, bool isotropic_bar = false,
    const curve_components *comps = nullptr) {
  if (bh_eps <= real(0))
    return lie_lift_grad_x_dual_bar_ss_dense(
        x, N, kappa_N, B, kappa_B, ell, w_bar, w_ss, p, eps_bar, eps_ss,
        skip_adjacent, n0, isotropic_bar, comps);

  const int n = static_cast<int>(x.size());
  std::vector<vec3> gx(static_cast<size_t>(n), vec3::Zero());
  if (n == 0 || static_cast<int>(N.size()) != n ||
      static_cast<int>(kappa_N.size()) != n)
    return gx;
  const bool use_dual = (B != nullptr && kappa_B != nullptr &&
                         static_cast<int>(B->size()) == n &&
                         static_cast<int>(kappa_B->size()) == n);
  const bool iso_bar = isotropic_bar && use_dual;
  const bool use_quad_bar = use_quad && !iso_bar;
  const real axis_scale = use_dual ? real(0.5) : real(1);
  const real bar_axis_scale = iso_bar ? real(1) : axis_scale;

  std::vector<vec6> P(n), SN(n), SB;
  std::vector<real> mass(n);
  if (use_dual)
    SB.resize(n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (n > 256)
#endif
  for (int i = 0; i < n; ++i) {
    const lie_contact_element LN = lie_contact(x[i], N[i]);
    P[i] = LN.point;
    SN[i] = kappa_N[i] * LN.point + LN.plane;
    if (use_dual)
      SB[i] = (*kappa_B)[i] * LN.point +
              lie_plane((*B)[i], (*B)[i].dot(x[i]));
    mass[i] = ell.empty() ? real(1) : ell[static_cast<size_t>(i)];
  }

  int nthreads = 1;
#ifdef _OPENMP
  if (n > 128)
    nthreads = omp_get_max_threads();
#endif
  const size_t nt = static_cast<size_t>(nthreads);
  static const mat6 zero_mat = mat6::Zero();

  if (w_bar != real(0)) {
    const bool need_local_ptree =
        (p_tree_in == nullptr) ||
        (use_quad_bar && p_tree_in->P_quad_.empty() &&
         !p_tree_in->internal_nodes_.empty());
    lie_sphere_tree local_ptree;
    if (need_local_ptree)
      local_ptree.update(P, P, mass, use_quad_bar);
    const lie_sphere_tree &ptree = need_local_ptree ? local_ptree : *p_tree_in;
    const size_t ni = ptree.internal_nodes_.size();
    const real eps2 = eps_bar * eps_bar;

    std::vector<std::vector<vec3>> gx_tls(
        nt, std::vector<vec3>(static_cast<size_t>(n), vec3::Zero()));
    std::vector<std::vector<vec6>> bP_tls(
        nt, std::vector<vec6>(ni, vec6::Zero()));
    std::vector<std::vector<mat6>> GQP_tls;
    if (use_quad_bar)
      GQP_tls.assign(nt, std::vector<mat6>(ni, mat6::Zero()));

#ifdef _OPENMP
#pragma omp parallel if (n > 128)
#endif
    {
      int tid = 0;
#ifdef _OPENMP
      if (n > 128)
        tid = omp_get_thread_num();
#endif
      const size_t ut = static_cast<size_t>(tid);
      auto &g_loc = gx_tls[ut];
      auto &bP_loc = bP_tls[ut];
      auto *GQP_loc = use_quad_bar ? &GQP_tls[ut] : nullptr;

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
      for (int i = 0; i < n; ++i) {
        const real w_i = mass[i];
        const vec3 xi = x[i];
        const vec3 Ni = N[i];
        const real kNi = kappa_N[i];
        const vec3 Bi = use_dual ? (*B)[i] : vec3::Zero();
        const real kBi = use_dual ? (*kappa_B)[i] : real(0);
        vec6 g_SN_i = vec6::Zero(), g_SB_i = vec6::Zero(), g_P_i = vec6::Zero();

        traverse_lie_opening(
            ptree, i, P[i], bh_eps,
            [&](index_t node_id) {
              const real M = ptree.mass(node_id);
              if (M <= real(0))
                return;
              const size_t nid = static_cast<size_t>(node_id);
              const vec6 P_avg = ptree.P_sum(node_id) / M;
              if (iso_bar) {
                bool floored = false;
                const real d0 =
                    lie_lift_pencil_den(P[i], P_avg, eps_bar, floored);
                const real rN = lie_dot(SN[i], P_avg) / d0;
                const real rB = lie_dot(SB[i], P_avg) / d0;
                const real s = eps2 + rN * rN + rB * rB;
                const real dp_base =
                    (w_bar * bar_axis_scale * w_i) * p *
                    detail_lc::pow_half_m1(s, p) / d0;
                const real cN = dp_base * rN;
                const real cB = dp_base * rB;
                const real cP = floored ? real(0) : -(cN * rN + cB * rB);
                const vec6 eta_Pavg = lie_flat(P_avg);
                g_SN_i.noalias() += (M * cN) * eta_Pavg;
                g_SB_i.noalias() += (M * cB) * eta_Pavg;
                g_P_i.noalias() += (M * cP) * eta_Pavg;
                bP_loc[nid].noalias() += lie_flat(cN * SN[i] + cB * SB[i] +
                                                  cP * P[i]);
              } else {
                const mat6 &QP =
                    use_quad_bar ? ptree.P_quad(node_id) : zero_mat;
                mat6 *GQP_ptr = GQP_loc ? &(*GQP_loc)[nid] : nullptr;
                detail_lc::accum_bar_far_grad(
                    SN[i], P[i], M, P_avg, QP, p, eps_bar, use_quad_bar,
                    w_bar * axis_scale * w_i, g_SN_i, g_P_i, bP_loc[nid],
                    GQP_ptr);
                if (use_dual)
                  detail_lc::accum_bar_far_grad(
                      SB[i], P[i], M, P_avg, QP, p, eps_bar, use_quad_bar,
                      w_bar * axis_scale * w_i, g_SB_i, g_P_i, bP_loc[nid],
                      GQP_ptr);
              }
            },
            [&](index_t /*leaf_id*/, index_t prim) {
              const int j = static_cast<int>(prim);
              if (j == i ||
                  lie_lift_pair_skip(i, j, n, skip_adjacent, n0, comps))
                return;
              const vec3 dp = x[j] - xi;
              const real d2 = dp.squaredNorm();
              const real dot_P = real(-0.5) * d2;
              const bool floored = std::abs(dot_P) < eps_bar;
              const real den =
                  floored ? (dot_P >= real(0) ? eps_bar : -eps_bar) : dot_P;
              const real inv_den = real(1) / den;
              const real inv_den2 = inv_den * inv_den;
              const real wij = w_bar * w_i * mass[j] * bar_axis_scale * p;

              if (iso_bar) {
                const real numN = kNi * dot_P + Ni.dot(dp);
                const real numB = kBi * dot_P + Bi.dot(dp);
                const real rN = numN * inv_den;
                const real rB = numB * inv_den;
                const real dpsi =
                    wij * detail_lc::pow_half_m1(eps2 + rN * rN + rB * rB, p) *
                    inv_den2;
                const vec3 dnumN = kNi * dp - Ni;
                const vec3 dnumB = kBi * dp - Bi;
                const vec3 gN =
                    rN * (floored ? vec3(den * dnumN)
                                  : vec3(den * dnumN - numN * dp));
                const vec3 gB =
                    rB * (floored ? vec3(den * dnumB)
                                  : vec3(den * dnumB - numB * dp));
                const vec3 gx_ij = dpsi * (gN + gB);
                g_loc[i] += gx_ij;
                g_loc[j] -= gx_ij;
              } else {
                auto bar_vec = [&](const vec3 &Ni_a, real ki_a) -> vec3 {
                  const real num = ki_a * dot_P + Ni_a.dot(dp);
                  const real r = num * inv_den;
                  const real dpsi =
                      wij * r * detail_lc::pow_half_m1(eps2 + r * r, p);
                  const vec3 dnum = ki_a * dp - Ni_a;
                  return (dpsi * inv_den2) *
                         (floored ? vec3(den * dnum)
                                  : vec3(den * dnum - num * dp));
                };
                vec3 gx_ij = bar_vec(Ni, kNi);
                if (use_dual)
                  gx_ij += bar_vec(Bi, kBi);
                g_loc[i] += gx_ij;
                g_loc[j] -= gx_ij;
              }
            });

        vec3 gx_far = detail_lc::map_dS_grad_x(g_SN_i, xi, Ni, kNi) +
                      detail_lc::map_dP_grad(g_P_i, xi);
        if (use_dual)
          gx_far += detail_lc::map_dS_grad_x(g_SB_i, xi, Bi, kBi);
        g_loc[i] += gx_far;
      }
    }

    for (size_t t = 0; t < nt; ++t)
      for (int i = 0; i < n; ++i)
        gx[i] += gx_tls[t][i];

    if (ni > 0) {
      std::vector<vec6> node_bP(ni, vec6::Zero());
      std::vector<mat6> node_GQP;
      if (use_quad_bar)
        node_GQP.assign(ni, mat6::Zero());
      for (size_t t = 0; t < nt; ++t) {
        for (size_t id = 0; id < ni; ++id)
          node_bP[id] += bP_tls[t][id];
        if (use_quad_bar) {
          for (size_t id = 0; id < ni; ++id)
            node_GQP[id] += GQP_tls[t][id];
        }
      }
      std::vector<vec6> prim_gP;
      detail_lc::distribute_node_grads(ptree, node_bP, node_GQP, use_quad_bar,
                                       /*use_S_leaf=*/false, prim_gP);
      for (int i = 0; i < n; ++i)
        gx[i] += detail_lc::map_dP_grad(prim_gP[i], x[i]);
    }
  }

  if (w_ss != real(0)) {
    const bool use_quad_ss =
        use_quad &&
        (std::abs(w_ss) > real(0.2) * std::max(std::abs(w_bar), real(1e-12)));
    auto grad_ss_axis = [&](const std::vector<vec6> &S_vec,
                            const std::vector<vec3> &dir_vec,
                            const std::vector<real> &kap_vec) {
      const lie_sphere_tree stree =
          *lie_sphere_tree::create(S_vec, {}, mass, use_quad_ss);
      const size_t ni = stree.internal_nodes_.size();
      std::vector<std::vector<vec3>> gx_tls(
          nt, std::vector<vec3>(static_cast<size_t>(n), vec3::Zero()));
      std::vector<std::vector<vec6>> bS_tls(
          nt, std::vector<vec6>(ni, vec6::Zero()));
      std::vector<std::vector<mat6>> GQS_tls;
      if (use_quad_ss)
        GQS_tls.assign(nt, std::vector<mat6>(ni, mat6::Zero()));

#ifdef _OPENMP
#pragma omp parallel if (n > 128)
#endif
      {
        int tid = 0;
#ifdef _OPENMP
        if (n > 128)
          tid = omp_get_thread_num();
#endif
        const size_t ut = static_cast<size_t>(tid);
        auto &g_loc = gx_tls[ut];
        auto &bS_loc = bS_tls[ut];
        auto *GQS_loc = use_quad_ss ? &GQS_tls[ut] : nullptr;

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
        for (int i = 0; i < n; ++i) {
          const real w_i = mass[i];
          const vec3 xi = x[i];
          const vec3 Ni = dir_vec[i];
          const real ki = kap_vec[i];
          vec6 g_Si = vec6::Zero();

          traverse_lie_opening(
              stree, i, S_vec[i], bh_eps,
              [&](index_t node_id) {
                const real M = stree.mass(node_id);
                if (M <= real(0))
                  return;
                const size_t nid = static_cast<size_t>(node_id);
                const vec6 S_avg = stree.S_sum(node_id) / M;
                const mat6 &QS = use_quad_ss ? stree.S_quad(node_id) : zero_mat;
                mat6 *GQS_ptr = GQS_loc ? &(*GQS_loc)[nid] : nullptr;
                detail_lc::accum_ss_far_grad(
                    S_vec[i], M, S_avg, QS, p, eps_ss, use_quad_ss,
                    real(0.5) * w_ss * axis_scale * w_i, g_Si, bS_loc[nid],
                    GQS_ptr);
              },
              [&](index_t /*leaf_id*/, index_t prim) {
                const int j = static_cast<int>(prim);
                if (j == i ||
                    lie_lift_pair_skip(i, j, n, skip_adjacent, n0, comps))
                  return;
                const vec3 dp = x[j] - xi;
                const real d2 = dp.squaredNorm();
                const vec3 Nj = dir_vec[j];
                const real kj = kap_vec[j];
                const real c = real(-0.5) * ki * kj * d2 - ki * Nj.dot(dp) +
                               kj * Ni.dot(dp) + (Ni.dot(Nj) - real(1));
                const real factor =
                    real(0.5) * w_ss * w_i * mass[j] * axis_scale * (-p) *
                    detail_lc::pow_neg_p1(eps_ss + std::abs(c), p) *
                    (c >= real(0) ? real(1) : real(-1));
                const vec3 gx_ss =
                    factor * ((ki * kj) * dp + ki * Nj - kj * Ni);
                g_loc[i] += gx_ss;
                g_loc[j] -= gx_ss;
              });
          g_loc[i] += detail_lc::map_dS_grad_x(g_Si, xi, Ni, ki);
        }
      }

      for (size_t t = 0; t < nt; ++t)
        for (int i = 0; i < n; ++i)
          gx[i] += gx_tls[t][i];

      if (ni > 0) {
        std::vector<vec6> node_bS(ni, vec6::Zero());
        std::vector<mat6> node_GQS;
        if (use_quad_ss)
          node_GQS.assign(ni, mat6::Zero());
        for (size_t t = 0; t < nt; ++t) {
          for (size_t id = 0; id < ni; ++id)
            node_bS[id] += bS_tls[t][id];
          if (use_quad_ss) {
            for (size_t id = 0; id < ni; ++id)
              node_GQS[id] += GQS_tls[t][id];
          }
        }
        std::vector<vec6> prim_gS;
        detail_lc::distribute_node_grads(stree, node_bS, node_GQS, use_quad_ss,
                                         /*use_S_leaf=*/true, prim_gS);
        for (int i = 0; i < n; ++i)
          gx[i] +=
              detail_lc::map_dS_grad_x(prim_gS[i], x[i], dir_vec[i], kap_vec[i]);
      }
    };
    grad_ss_axis(SN, N, kappa_N);
    if (use_dual)
      grad_ss_axis(SB, *B, *kappa_B);
  }
  return gx;
}

/// Three-term energy: dense `E_fair` + BH (or dense) `E_bar`/`E_ss`.
inline lie_lift_energy_parts lie_lift_energy_total_bh(
    const std::vector<vec3> &x, const std::vector<vec3> &N,
    const std::vector<real> &kappa, const std::vector<real> &ell,
    real w_fair = 1, real w_bar = 1, real w_ss = 1, real p = 2,
    real eps = 1e-4, int skip_adjacent = 1, int n0 = 0, real bh_eps = 0.35,
    bool use_quad = true) {
  lie_lift_energy_parts out;
  if (w_fair != real(0))
    out.fair = lie_lift_energy_fair(x, N, ell, p, skip_adjacent, n0);
  if (w_bar != real(0) || w_ss != real(0)) {
    const auto bs =
        lie_lift_energy_bar_ss_bh(x, N, kappa, ell, w_bar, w_ss, p, eps,
                                  skip_adjacent, n0, bh_eps, use_quad);
    out.bar = bs.bar;
    out.ss = bs.ss;
  }
  out.total = w_fair * out.fair + w_bar * out.bar + w_ss * out.ss;
  return out;
}

/// Three-term forces: analytic BH `∇(E_bar+E_ss)` + FD `∇_x E_fair` (fair has
/// no `κ`). `bh_eps <= 0` uses dense analytic barriers.
inline lie_lift_grads lie_lift_grads_total_bh(
    const std::vector<vec3> &x, const std::vector<vec3> &N,
    const std::vector<real> &kappa, const std::vector<real> &ell,
    real w_fair = 1, real w_bar = 1, real w_ss = 1, real p = 2,
    real eps = 1e-4, int skip_adjacent = 1, int n0 = 0, real bh_eps = 0.35,
    real h = 1e-5, bool use_quad = true) {
  lie_lift_grads g =
      lie_lift_grads_bh(x, N, kappa, ell, w_bar, w_ss, p, eps, skip_adjacent,
                        n0, bh_eps, use_quad);
  if (w_fair == real(0))
    return g;
  const int n = static_cast<int>(x.size());
  for (int i = 0; i < n; ++i) {
    for (int k = 0; k < 3; ++k) {
      std::vector<vec3> xp = x, xm = x;
      xp[i][k] += h;
      xm[i][k] -= h;
      const real Ep =
          lie_lift_energy_fair(xp, N, ell, p, skip_adjacent, n0);
      const real Em =
          lie_lift_energy_fair(xm, N, ell, p, skip_adjacent, n0);
      g.gx[i][k] += w_fair * (Ep - Em) / (real(2) * h);
    }
  }
  return g;
}

} // namespace albers
} // namespace gaudi

#endif
