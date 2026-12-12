#ifndef GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_LOXODROME_HPP
#define GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_LOXODROME_HPP

/// Soft loxodrome residuals on E3 edge Darboux omega (MATH.md 19.24,
/// `quaternionic_loxodrome.py` / `e3_loxodrome_nullspace_ab.py`).
/// Variants (switch on `loxodrome_target::residual`):
///   absolute   — B0: |omega^tan - l kappa0 dhat|
///   phase      — N1: sin(atan2(kappa_n, tau_g) - 2(alpha-psi))
///   hopf       — N2: traceless vs baked H0,|z0|
///   trace_free — N3: P0(omega^tan - phase-aligned |omega^tan|), P0 kills ||b
/// Rows padded to 3 per edge so GN row count is fixed. Not spoke targets.

#include "gaudi/hepworth/block/block_constraint.hpp"
#include "gaudi/hepworth/block/quat_util.hpp"
#include "gaudi/hepworth/block/shape_objectives.hpp"
#include "gaudi/kusama/stencil_table.hpp"

#include <Eigen/Cholesky>
#include <array>
#include <cmath>
#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

enum class loxodrome_residual {
  absolute = 0,   // B0
  phase = 1,      // N1
  hopf = 2,       // N2
  trace_free = 3, // N3
};

/// Loxodrome geometry (energy weight on `quaternionic_config::w_loxodrome`).
/// Soft residual on edge omega^tan toward a spin-2 target field.
struct loxodrome_target {
  /// Amplitude of the target Darboux reading (1/length). Absolute residual
  /// is idle at 0. Start ~1–2 on the default torus; raise for stronger
  /// pitch drive, lower toward 0 to fade to a hold.
  real kappa0 = 0;
  /// Loxodrome offset from the guide field (radians). Default pi/4 mixes
  /// normal curvature and geodesic torsion. Shift toward 0 or pi/2 to
  /// favour tau_g or kappa_n in the absolute target.
  real psi = real(0.25 * M_PI);
  /// Guide angle at startup (`stretch_winding`): where alpha=0 is measured
  /// on the torus (ring/tube). Changes the spatial pattern of the pitch.
  stretch_winding winding{};
  /// Which residual: `absolute` needs kappa0; `phase` / `hopf` /
  /// `trace_free` (N1–N3) act with kappa0 unused. Absolute is the full
  /// energy; phase only steers the (kappa_n,tau_g) angle.
  loxodrome_residual residual = loxodrome_residual::absolute;
  /// Elastic form for `absolute`: the reading is measured from its
  /// frame-start value (the row is rebuilt every step), so the residual is
  /// zero at the start and the target is "where you are" plus the drive.
  /// `kappa0` then acts as a rate per frame, not an absolute curvature, and
  /// no size is pinned. Off keeps the absolute target. The other residuals
  /// already carry their own baked reference and ignore it.
  bool relative = false;
};

namespace loxodrome_detail {

inline vec4 qnormalize(const vec4 &q) {
  const real n = q.norm();
  return n > real(0) ? vec4(q / n) : vec4(1, 0, 0, 0);
}

inline vec3 qlog(vec4 q) {
  q = qnormalize(q);
  if (q[0] < real(0))
    q = -q;
  const vec3 v(q[1], q[2], q[3]);
  const real s = v.norm();
  if (!(s > real(1e-16)))
    return real(2) * v;
  const real ang = real(2) * std::atan2(s, q[0]);
  return (ang / s) * v;
}

inline mat3 hat(const vec3 &w) {
  mat3 W;
  W << 0, -w[2], w[1], w[2], 0, -w[0], -w[1], w[0], 0;
  return W;
}

inline mat3 Jl_inv(const vec3 &w) {
  const real th = w.norm();
  const mat3 W = hat(w);
  if (!(th > real(1e-8)))
    return mat3::Identity() + real(0.5) * W + (real(1) / real(12)) * (W * W);
  const real a = real(0.5) * th / std::tan(real(0.5) * th);
  const mat3 uu = (w * w.transpose()) / (th * th);
  return a * mat3::Identity() + (real(1) - a) * uu - real(0.5) * W;
}

inline mat3 Jr_inv(const vec3 &w) { return Jl_inv(-w); }

/// Body-frame relative rotation log(Yi^{-1} Yj); Lie algebra of endpoint perturbs.
inline vec3 omega_body_from_YiYj(const vec4 &Yi, const vec4 &Yj) {
  return qlog(quat_ops::qmul(quat_ops::qconj(qnormalize(Yi)), qnormalize(Yj)));
}

/// World/spatial relative rotation log(Yj Yi^{-1}); pairs with world Darboux (t,b).
inline vec3 omega_from_YiYj(const vec4 &Yi, const vec4 &Yj) {
  return qlog(quat_ops::qmul(qnormalize(Yj), quat_ops::qconj(qnormalize(Yi))));
}

/// World-from-body rotation; columns are images of e1,e2,e3.
inline mat3 quat_to_R(const vec4 &Y) {
  const vec4 u = qnormalize(Y);
  const real w = u[0], x = u[1], y = u[2], z = u[3];
  mat3 R;
  R << 1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w), 2 * (x * y + z * w),
      1 - 2 * (x * x + z * z), 2 * (y * z - x * w), 2 * (x * z - y * w), 2 * (y * z + x * w),
      1 - 2 * (x * x + y * y);
  return R;
}

inline vec3 omega_bar(real l, real kappa0, real alpha, real psi, const vec3 &t, const vec3 &b) {
  const real phase = real(2) * (alpha - psi);
  return l * kappa0 * (std::cos(phase) * t - std::sin(phase) * b);
}

inline void darboux_readings(const vec3 &omega, const vec3 &t, const vec3 &b, real l, real &kappa_n,
                             real &tau_g) {
  const real inv = real(1) / std::max(l, real(1e-300));
  tau_g = omega.dot(t) * inv;
  kappa_n = -omega.dot(b) * inv;
}

inline Eigen::Matrix<real, 4, 3> dY_dxi_left(const vec4 &Yi) {
  const vec4 Yu = qnormalize(Yi);
  Eigen::Matrix<real, 4, 3> B;
  for (int k = 0; k < 3; ++k) {
    vec3 ek = vec3::Zero();
    ek[k] = real(1);
    B.col(k) = quat_ops::qmul(Yu, -real(0.5) * vec4(0, ek[0], ek[1], ek[2]));
  }
  return B;
}

inline Eigen::Matrix<real, 4, 3> dY_deta_right(const vec4 &Yj) {
  const vec4 Yu = qnormalize(Yj);
  Eigen::Matrix<real, 4, 3> B;
  for (int k = 0; k < 3; ++k) {
    vec3 ek = vec3::Zero();
    ek[k] = real(1);
    B.col(k) = quat_ops::qmul(Yu, real(0.5) * vec4(0, ek[0], ek[1], ek[2]));
  }
  return B;
}

inline vec3 frame_N(const vec4 &Y) { return quat_ops::qrot(Y, vec3::UnitZ()); }
inline vec3 frame_T(const vec4 &Y) { return quat_ops::qrot(Y, vec3::UnitX()); }
inline vec3 frame_B(const vec4 &Y) { return quat_ops::qrot(Y, vec3::UnitY()); }

} // namespace loxodrome_detail

} // namespace block
} // namespace hepworth
} // namespace gaudi

#include "gaudi/hepworth/block/quaternionic_immersion.hpp"

namespace gaudi {
namespace hepworth {
namespace block {
namespace loxodrome_detail {

/// Geometric residual padded to R^3 (extra slots zero).
inline vec3 residual_geom(loxodrome_residual kind, const vec3 &omega, const vec3 &t, const vec3 &b, real L,
                          real alpha, real psi, real kappa0, real H0, real zabs0) {
  vec3 out = vec3::Zero();
  const mat3 Pt = t * t.transpose() + b * b.transpose();
  const vec3 w_tan = Pt * omega;
  const real phase = real(2) * (alpha - psi);
  switch (kind) {
  case loxodrome_residual::absolute: {
    out = w_tan - omega_bar(L, kappa0, alpha, psi, t, b);
    break;
  }
  case loxodrome_residual::phase: {
    real kn, tg;
    darboux_readings(omega, t, b, L, kn, tg);
    out[0] = std::sin(std::atan2(kn, tg) - phase);
    break;
  }
  case loxodrome_residual::hopf: {
    real kn, tg;
    darboux_readings(omega, t, b, L, kn, tg);
    out[0] = L * ((kn - H0) - zabs0 * std::sin(phase));
    out[1] = L * (tg - zabs0 * std::cos(phase));
    break;
  }
  case loxodrome_residual::trace_free: {
    const real mag = w_tan.norm();
    vec3 dhat = std::cos(phase) * t - std::sin(phase) * b;
    const real dn = dhat.norm();
    if (dn > real(1e-300))
      dhat /= dn;
    vec3 r = w_tan - mag * dhat;
    r -= b * r.dot(b);
    out = r;
    break;
  }
  }
  return out;
}

/// ∂r/∂ω (3×3) for padded geometric residual; Darboux / H0 / |z0| frozen.
inline mat3 dr_domega(loxodrome_residual kind, const vec3 &omega, const vec3 &t, const vec3 &b, real L,
                      real alpha, real psi) {
  switch (kind) {
  case loxodrome_residual::absolute:
    return t * t.transpose() + b * b.transpose();
  case loxodrome_residual::phase: {
    real kn, tg;
    darboux_readings(omega, t, b, L, kn, tg);
    const real phase = real(2) * (alpha - psi);
    const real gap = std::atan2(kn, tg) - phase;
    const real denom = kn * kn + tg * tg;
    mat3 J = mat3::Zero();
    if (denom > real(1e-30) && L > real(1e-300)) {
      const vec3 d_atan = -(tg * b + kn * t) / (L * denom);
      J.row(0) = std::cos(gap) * d_atan.transpose();
    }
    return J;
  }
  case loxodrome_residual::hopf: {
    mat3 J = mat3::Zero();
    J.row(0) = -b.transpose();
    J.row(1) = t.transpose();
    return J;
  }
  case loxodrome_residual::trace_free: {
    const mat3 Pt = t * t.transpose() + b * b.transpose();
    const mat3 Pb = mat3::Identity() - b * b.transpose();
    const vec3 w_tan = Pt * omega;
    const real mag = w_tan.norm();
    const real phase = real(2) * (alpha - psi);
    vec3 dhat = std::cos(phase) * t - std::sin(phase) * b;
    const real dn = dhat.norm();
    if (dn > real(1e-300))
      dhat /= dn;
    if (!(mag > real(1e-30)))
      return Pb * Pt;
    const vec3 u = w_tan / mag;
    return Pb * (Pt - dhat * u.transpose());
  }
  }
  return mat3::Zero();
}

inline real residual_scale(loxodrome_residual kind, real w, real L) {
  if (!(w > real(0)))
    return real(0);
  if (kind == loxodrome_residual::phase)
    return std::sqrt(w * std::max(L, real(1e-300)));
  return std::sqrt(w / std::max(L, real(1e-300)));
}

} // namespace loxodrome_detail

/// Soft loxodrome on E3 frames: GN residual, variant switch.
/// `blocks[0]` positions, `blocks[1]` quaternions (`vec4_block`).
class loxodrome : public block_constraint {
public:
  DEFINE_CREATE_FUNC(loxodrome)

  loxodrome(const kusama::stencil_table *table, const std::vector<real> &guide_angle,
            loxodrome_target spec, real w, std::vector<sim_block::ptr> blocks)
      : block_constraint({}, w, std::move(blocks)), _table(table), _spec(spec), _guide(guide_angle) {
    const size_t nE = static_cast<size_t>(table->n_edges);
    _ends.assign(nE, {-1, -1});
    for (int f = 0; f < table->n_faces; ++f) {
      const auto &id = table->ids[static_cast<size_t>(f)];
      for (int i = 0; i < 3; ++i) {
        const int e = table->face_edges[static_cast<size_t>(f)][static_cast<size_t>(i)];
        if (e < 0 || e >= static_cast<int>(nE))
          continue;
        _ends[static_cast<size_t>(e)] = {id[static_cast<size_t>(i)], id[static_cast<size_t>((i + 1) % 3)]};
      }
    }
    const int nV = table->n_verts;
    _H0.assign(static_cast<size_t>(std::max(nV, 0)), real(0));
    _zabs0.assign(static_cast<size_t>(std::max(nV, 0)), real(0));
    _rest_initialized = true;
  }

  std::string name() override { return "loxodrome"; }
  bool gauss_newton() const override { return true; }

  void fill_J(const vecX &q, index_t &id0, std::vector<trip> &triplets) override {
    vecX r;
    linearize(q, r, &triplets, id0);
    id0 += static_cast<index_t>(r.size());
  }

  void add_gradient(const vecX &q, vecX &g) override {
    vecX r;
    std::vector<trip> jt;
    linearize(q, r, &jt, 0);
    for (const trip &t : jt)
      g[t.col()] += t.value() * r[t.row()];
  }

  real residual_sq(const vecX &q) override {
    vecX r;
    linearize(q, r, nullptr, 0);
    return r.squaredNorm();
  }

private:
  bool active() const {
    if (!(_w > real(0)) || _blocks.size() < 2)
      return false;
    if (_spec.residual == loxodrome_residual::absolute)
      return std::abs(_spec.kappa0) > real(0);
    return true;
  }

  void bake_hopf(const vecX &q) const {
    if (_hopf_baked || _spec.residual != loxodrome_residual::hopf || !_table)
      return;
    using namespace loxodrome_detail;
    const int nV = _table->n_verts;
    const sim_block &P = *_blocks[0];
    const sim_block &Yb = *_blocks[1];
    std::vector<vec3> x(static_cast<size_t>(nV)), T(static_cast<size_t>(nV)), B(static_cast<size_t>(nV)),
        N(static_cast<size_t>(nV));
    for (int v = 0; v < nV; ++v) {
      x[static_cast<size_t>(v)] = P.get_vec3(v, q);
      const vec4 Y = get_elem<vec4>(v, q, Yb._offset);
      T[static_cast<size_t>(v)] = frame_T(Y);
      B[static_cast<size_t>(v)] = frame_B(Y);
      N[static_cast<size_t>(v)] = frame_N(Y);
    }
    // Least-squares vertex tensors from undirected edges (same reading as Python zH).
    std::vector<mat3> M(static_cast<size_t>(nV), mat3::Identity() * real(1e-12));
    std::vector<vec3> rhs(static_cast<size_t>(nV), vec3::Zero());
    for (size_t e = 0; e < _ends.size(); ++e) {
      const auto [i, j] = _ends[e];
      if (i < 0)
        continue;
      for (int pass = 0; pass < 2; ++pass) {
        const int vi = pass == 0 ? i : j, vj = pass == 0 ? j : i;
        const size_t ii = static_cast<size_t>(vi);
        const vec3 dx = x[static_cast<size_t>(vj)] - x[ii];
        const vec3 nb = (N[ii] + N[static_cast<size_t>(vj)]).normalized();
        const vec3 dxt = dx - nb * dx.dot(nb);
        const real L = dxt.norm();
        if (!(L > real(0)))
          continue;
        const vec3 t = dxt / L, bvec = nb.cross(t);
        const vec3 dn = N[static_cast<size_t>(vj)] - N[ii];
        const real k = -dn.dot(t) / L, tau = -dn.dot(bvec) / L;
        real a = t.dot(T[ii]), bb = t.dot(B[ii]);
        const real s = std::sqrt(a * a + bb * bb);
        if (!(s > real(0)))
          continue;
        a /= s;
        bb /= s;
        const vec3 r1(a * a, real(2) * a * bb, bb * bb);
        const vec3 r2(-a * bb, a * a - bb * bb, a * bb);
        M[ii] += r1 * r1.transpose() + r2 * r2.transpose();
        rhs[ii] += k * r1 + tau * r2;
      }
    }
    for (int v = 0; v < nV; ++v) {
      const size_t vv = static_cast<size_t>(v);
      const vec3 s = M[vv].ldlt().solve(rhs[vv]);
      _H0[vv] = real(0.5) * (s[0] + s[2]);
      const real zr = real(0.5) * (s[0] - s[2]), zi = s[1];
      _zabs0[vv] = std::sqrt(zr * zr + zi * zi);
    }
    _hopf_baked = true;
  }

  void linearize(const vecX &q, vecX &r, std::vector<trip> *jt, index_t id0) const {
    using namespace loxodrome_detail;
    const size_t nE = _ends.size();
    r = vecX::Zero(static_cast<index_t>(3 * nE));
    if (!active())
      return;
    bake_hopf(q);
    const sim_block &P = *_blocks[0];
    const sim_block &Yb = *_blocks[1];
    const loxodrome_residual kind = _spec.residual;
    for (size_t e = 0; e < nE; ++e) {
      const auto [i, j] = _ends[e];
      if (i < 0)
        continue;
      const size_t ii = static_cast<size_t>(i);
      const vec3 xi = P.get_vec3(i, q), xj = P.get_vec3(j, q);
      const vec4 Yi = get_elem<vec4>(i, q, Yb._offset), Yj = get_elem<vec4>(j, q, Yb._offset);
      if (_L0.size() != nE)
        _L0.assign(nE, 0);
      const real ga = ii < _guide.size() ? _guide[ii] : real(0);
      immersion_edge ie;
      if (!make_immersion(xi, xj, Yi, Yj, real(1), ga, ie))
        continue;
      if (!_L0_baked)
        _L0[e] = ie.L;
      if (!make_immersion(xi, xj, Yi, Yj, std::max(_L0[e], real(1e-300)), ga, ie))
        continue;
      if (_k_start.size() != nE) {
        _k_start.assign(nE, 0);
        _t_start.assign(nE, 0);
      }
      if (!_L0_baked) {
        _k_start[e] = ie.kappa;
        _t_start[e] = ie.tau;
      }
      const real H0 = ii < _H0.size() ? _H0[ii] : real(0);
      const real z0 = ii < _zabs0.size() ? _zabs0[ii] : real(0);
      const bool rel = _spec.relative && kind == loxodrome_residual::absolute;
      const real dk = rel ? ie.kappa - _k_start[e] : ie.kappa;
      const real dt = rel ? ie.tau - _t_start[e] : ie.tau;
      const vec3 w = ie.L0 * (dt * ie.t - dk * ie.b);
      const vec3 geom =
          residual_geom(kind, w, ie.t, ie.b, ie.L0, ie.alpha, _spec.psi, _spec.kappa0, H0, z0);
      const real s = residual_scale(kind, _w, ie.L0);
      const index_t row = static_cast<index_t>(3 * e);
      r.segment<3>(row) = s * geom;
      if (!jt || !(s > real(0)))
        continue;
      const mat3 Jr = dr_domega(kind, w, ie.t, ie.b, ie.L0, ie.alpha, _spec.psi);
      const vec3 dr_dk = Jr * (-ie.L0 * ie.b);
      const vec3 dr_dt = Jr * (ie.L0 * ie.t);
      vec3 gk, gt, ga_dx, gkl, gtl, gal, gke, gte, gae;
      d_state_ddx(ie, gk, gt, ga_dx);
      d_state_dxi(ie, gkl, gtl, gal);
      d_state_deta(ie, frame_T(Yj), frame_B(Yj), gke, gte, gae);
      auto lie_J = [&](const vec3 &dk, const vec3 &dtau, const vec3 &dal) {
        Eigen::Matrix<real, 3, 3> J = Eigen::Matrix<real, 3, 3>::Zero();
        for (int a = 0; a < 3; ++a)
          J.col(a) = s * (dr_dk * dk[a] + dr_dt * dtau[a]);
        (void)dal;
        return J;
      };
      const auto Jxj = lie_J(gk, gt, ga_dx);
      auto emit_x = [&](index_t off, const Eigen::Matrix<real, 3, 3> &J) {
        for (int a = 0; a < 3; ++a)
          for (int c = 0; c < 3; ++c)
            if (J(a, c) != real(0))
              jt->emplace_back(id0 + row + a, off + c, J(a, c));
      };
      emit_x(P.get_offset_idx(i), -Jxj);
      emit_x(P.get_offset_idx(j), Jxj);
      auto emit_Y = [&](index_t yoff, const Eigen::Matrix<real, 3, 3> &Jlie,
                        const Eigen::Matrix<real, 4, 3> &BY) {
        const mat3 BtB = BY.transpose() * BY;
        Eigen::LDLT<mat3> ldlt(BtB);
        if (ldlt.info() != Eigen::Success)
          return;
        const Eigen::Matrix<real, 3, 4> JY = Jlie * ldlt.solve(BY.transpose());
        for (int a = 0; a < 3; ++a)
          for (int c = 0; c < 4; ++c)
            if (JY(a, c) != real(0))
              jt->emplace_back(id0 + row + a, yoff + c, JY(a, c));
      };
      emit_Y(Yb.get_offset_idx(i), lie_J(gkl, gtl, gal), dY_dxi_left(Yi));
      emit_Y(Yb.get_offset_idx(j), lie_J(gke, gte, gae), dY_deta_right(Yj));
    }
    _L0_baked = true;
  }

  const kusama::stencil_table *_table = nullptr;
  loxodrome_target _spec{};
  std::vector<real> _guide;
  std::vector<std::array<int, 2>> _ends;
  mutable std::vector<real> _H0, _zabs0;
  mutable std::vector<real> _L0;
  mutable std::vector<real> _k_start, _t_start; ///< frame-start (kappa, tau) per edge
  mutable bool _hopf_baked = false;
  mutable bool _L0_baked = false;
};

/// Soft enclosed-volume hold: one GN row sqrt(w) (V(X) - V0).
class enclosed_volume_hold : public block_constraint {
public:
  DEFINE_CREATE_FUNC(enclosed_volume_hold)

  enclosed_volume_hold(const kusama::stencil_table *table, real V0, real w,
                       std::vector<sim_block::ptr> blocks)
      : block_constraint({}, w, std::move(blocks)), _table(table), _V0(V0) {
    _rest_initialized = true;
  }

  std::string name() override { return "enclosed_volume_hold"; }
  bool gauss_newton() const override { return true; }

  void fill_J(const vecX &q, index_t &id0, std::vector<trip> &triplets) override {
    vecX r;
    linearize(q, r, &triplets, id0);
    id0 += static_cast<index_t>(r.size());
  }

  void add_gradient(const vecX &q, vecX &g) override {
    vecX r;
    std::vector<trip> jt;
    linearize(q, r, &jt, 0);
    for (const trip &t : jt)
      g[t.col()] += t.value() * r[t.row()];
  }

  real residual_sq(const vecX &q) override {
    vecX r;
    linearize(q, r, nullptr, 0);
    return r.squaredNorm();
  }

private:
  real volume(const vecX &q) const {
    real V = 0;
    const sim_block &P = *_blocks[0];
    for (int f = 0; f < _table->n_faces; ++f) {
      const auto &id = _table->ids[static_cast<size_t>(f)];
      const vec3 a = P.get_vec3(id[0], q), b = P.get_vec3(id[1], q), c = P.get_vec3(id[2], q);
      V += a.dot(b.cross(c));
    }
    return V / real(6);
  }

  void linearize(const vecX &q, vecX &r, std::vector<trip> *jt, index_t id0) const {
    r = vecX::Zero(1);
    if (!(_w > real(0)) || _blocks.empty() || !_table)
      return;
    const real s = std::sqrt(_w);
    const real V = volume(q);
    r[0] = s * (V - _V0);
    if (!jt)
      return;
    const sim_block &P = *_blocks[0];
    const real c = s / real(6);
    for (int f = 0; f < _table->n_faces; ++f) {
      const auto &id = _table->ids[static_cast<size_t>(f)];
      const vec3 a = P.get_vec3(id[0], q), b = P.get_vec3(id[1], q), c3 = P.get_vec3(id[2], q);
      const vec3 ga = c * b.cross(c3), gb = c * c3.cross(a), gc = c * a.cross(b);
      const vec3 gs[3] = {ga, gb, gc};
      for (int k = 0; k < 3; ++k) {
        const index_t off = P.get_offset_idx(id[static_cast<size_t>(k)]);
        for (int ax = 0; ax < 3; ++ax)
          if (gs[k][ax] != real(0))
            jt->emplace_back(id0, off + ax, gs[k][ax]);
      }
    }
  }

  const kusama::stencil_table *_table = nullptr;
  real _V0 = 0;
};

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
