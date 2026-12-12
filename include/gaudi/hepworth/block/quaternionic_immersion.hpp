#ifndef __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_IMMERSION_HPP__
#define __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_IMMERSION_HPP__

/// Reference-metric Rodrigues readings of an edge (MATH.md 19.24).
///   κ = −(N_j−N_i)·t / L0,  τ = −(N_j−N_i)·(n̄×t) / L0
/// L0 is the baked tangential length. Uniform scale of the endpoints leaves
/// (κ, τ) unchanged. Jacobians match quaternionic_common.d_immersion_*.

#include "gaudi/hepworth/block/quat_util.hpp"

#include <algorithm>
#include <cmath>

namespace gaudi {
namespace hepworth {
namespace block {

inline vec3 immersion_frame_N(const vec4 &Y) { return quat_ops::qrot(Y, vec3::UnitZ()); }
inline vec3 immersion_frame_T(const vec4 &Y) { return quat_ops::qrot(Y, vec3::UnitX()); }
inline vec3 immersion_frame_B(const vec4 &Y) { return quat_ops::qrot(Y, vec3::UnitY()); }

struct immersion_edge {
  vec3 n = vec3::Zero(), t = vec3::Zero(), b = vec3::Zero();
  vec3 Ni = vec3::Zero(), Nj = vec3::Zero(), Ti = vec3::Zero(), Bi = vec3::Zero();
  vec3 dx = vec3::Zero(), g = vec3::Zero(), u = vec3::Zero();
  real L = 0, s = 0, L0 = 1, kappa = 0, tau = 0, alpha = 0;
  real c = 0, den = 0;
  real guide = 0;
};

inline bool make_immersion(const vec3 &xi, const vec3 &xj, const vec4 &Yi, const vec4 &Yj, real L0,
                           real guide, immersion_edge &e) {
  e.Ti = immersion_frame_T(Yi);
  e.Bi = immersion_frame_B(Yi);
  e.Ni = immersion_frame_N(Yi);
  e.Nj = immersion_frame_N(Yj);
  e.dx = xj - xi;
  e.L0 = std::max(L0, real(1e-300));
  e.guide = guide;
  const vec3 nb = e.Ni + e.Nj;
  e.s = nb.norm();
  if (!(e.s > real(0)))
    return false;
  e.n = nb / e.s;
  const vec3 proj = e.dx - e.n * e.dx.dot(e.n);
  e.L = proj.norm();
  if (!(e.L > real(0)))
    return false;
  e.t = proj / e.L;
  e.b = e.n.cross(e.t);
  const vec3 dn = e.Nj - e.Ni;
  const real inv = real(1) / e.L0;
  e.kappa = -dn.dot(e.t) * inv;
  e.tau = -dn.dot(e.b) * inv;
  e.g = std::cos(guide) * e.Ti + std::sin(guide) * e.Bi;
  e.u = e.Ni.cross(e.g);
  e.c = e.t.dot(e.u);
  e.den = e.t.dot(e.g);
  e.alpha = std::atan2(e.c, e.den);
  return true;
}

inline real dalpha_of(const immersion_edge &e, const vec3 &dt, const vec3 &dNi, const vec3 &dg) {
  const vec3 du = dNi.cross(e.g) + e.Ni.cross(dg);
  const real dc = dt.dot(e.u) + e.t.dot(du);
  const real dd = dt.dot(e.g) + e.t.dot(dg);
  return (e.den * dc - e.c * dd) / std::max(e.c * e.c + e.den * e.den, real(1e-300));
}

/// ∂(κ,τ,α)/∂dx with dx = xj−xi, normals fixed.
inline void d_state_ddx(const immersion_edge &e, vec3 &gk, vec3 &gt, vec3 &ga) {
  const mat3 Pn = mat3::Identity() - e.n * e.n.transpose();
  const mat3 Pt = mat3::Identity() - e.t * e.t.transpose();
  const mat3 dt = (Pt * Pn) / std::max(e.L, real(1e-300));
  const vec3 dn = e.Nj - e.Ni;
  const real inv = real(1) / e.L0;
  gk = -inv * (dt.transpose() * dn);
  gt = -inv * (dt.transpose() * dn.cross(e.n));
  ga = vec3::Zero();
  for (int a = 0; a < 3; ++a)
    ga[a] = dalpha_of(e, dt.col(a), vec3::Zero(), vec3::Zero());
}

/// ∂(κ,τ,α) for normal / guide increments. ddx is extra endpoint motion (usually 0).
inline void d_state_dN(const immersion_edge &e, const vec3 &dNi, const vec3 &dNj, const vec3 &dTi,
                       const vec3 &dBi, real &dk, real &dtau, real &da) {
  const vec3 dn_vec = dNj - dNi;
  const vec3 dnb = dNi + dNj;
  const mat3 Pn = mat3::Identity() - e.n * e.n.transpose();
  const vec3 dnbar = Pn * dnb / std::max(e.s, real(1e-300));
  const vec3 dproj = -(e.n.dot(e.dx)) * dnbar - e.n * e.dx.dot(dnbar);
  const mat3 Pt = mat3::Identity() - e.t * e.t.transpose();
  const vec3 dt = Pt * dproj / std::max(e.L, real(1e-300));
  const vec3 db = dnbar.cross(e.t) + e.n.cross(dt);
  const vec3 dn = e.Nj - e.Ni;
  const real inv = real(1) / e.L0;
  dk = -(dn_vec.dot(e.t) + dn.dot(dt)) * inv;
  dtau = -(dn_vec.dot(e.b) + dn.dot(db)) * inv;
  const vec3 dg = std::cos(e.guide) * dTi + std::sin(e.guide) * dBi;
  da = dalpha_of(e, dt, dNi, dg);
}

/// ∂(κ,τ,α)/∂ξ for Yi ← Yi exp(−ξ). Each return is a 3-vector over ξ.
inline void d_state_dxi(const immersion_edge &e, vec3 &gk, vec3 &gt, vec3 &ga) {
  const vec3 dN[3] = {e.Bi, -e.Ti, vec3::Zero()};
  const vec3 dT[3] = {vec3::Zero(), e.Ni, -e.Bi};
  const vec3 dB[3] = {-e.Ni, vec3::Zero(), e.Ti};
  for (int a = 0; a < 3; ++a) {
    real k, t, al;
    d_state_dN(e, dN[a], vec3::Zero(), dT[a], dB[a], k, t, al);
    gk[a] = k;
    gt[a] = t;
    ga[a] = al;
  }
}

/// ∂(κ,τ,α)/∂η for Yj ← Yj exp(+η). Guide frame stays on Yi.
inline void d_state_deta(const immersion_edge &e, const vec3 &Tj, const vec3 &Bj, vec3 &gk, vec3 &gt,
                         vec3 &ga) {
  const vec3 dN[3] = {-Bj, Tj, vec3::Zero()};
  for (int a = 0; a < 3; ++a) {
    real k, t, al;
    d_state_dN(e, vec3::Zero(), dN[a], vec3::Zero(), vec3::Zero(), k, t, al);
    gk[a] = k;
    gt[a] = t;
    ga[a] = al;
  }
}

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
