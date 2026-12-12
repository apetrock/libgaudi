#ifndef __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_TWIST_BIFURCATION_HPP__
#define __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_TWIST_BIFURCATION_HPP__

/// Soft geometry-aware pitchfork on an edge Darboux reading (MATH.md 19.24).
///   a_e = mu τ_c,e² (1 − drive²),  V(s) = (a/2) s² + (lam/4) s⁴
/// `drive` dimensionless load (|drive|<1 sub, >1 super). Per-edge threshold
/// τ_c,e = michell_gamma · max(ε, ½(|κ_n,i|+|κ_n,j|)) baked from frame-start
/// fits (Goriely/Michell local K). Channel `s` by kind:
///   michell    — s = tau_g = (omega · t) / L
///   perversion — s = tau_g (domain wall via gamma reserved)
///   von_karman — s = kappa_n = (omega · b) / L
///   pearling   — s = kappa_n − H0_e  (H0_e = ½(H_i+H_j) frozen)
/// Residual so (1/2)|r|^2 ~ L (V − Vmin). Weight on
/// `quaternionic_config::w_twist_bifurcation`. Probe: wbifur= bdrive= mgamma=

#include "gaudi/hepworth/block/frame_rows.hpp"
#include "gaudi/hepworth/block/quaternionic_edge_gn.hpp"
#include "gaudi/hepworth/block/shape_objectives.hpp"
#include "gaudi/kusama/contact_net.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

enum class twist_bifurcation_kind {
  michell = 0,
  perversion = 1,
  von_karman = 2,
  pearling = 3,
};

/// Pitchfork geometry (energy weight on `w_twist_bifurcation`).
struct twist_bifurcation_target {
  /// Which scalar enters V(s). Probe: `bifur=michell|perversion|von_karman|pearling`.
  twist_bifurcation_kind kind = twist_bifurcation_kind::michell;
  /// Dimensionless load. |drive|<1 subcritical (prefer s=0); |drive|>1
  /// supercritical wells at ±τ_c √(μ(drive²−1)/λ). Probe `bdrive=`.
  real drive = 1.05;
  /// Michell factor on local |κ| → τ_c (default √3). Probe `mgamma=`.
  real michell_gamma = std::sqrt(real(3));
  /// Floor on |κ| when baking τ_c.
  real kappa_eps = real(1e-3);
  /// Quadratic scale on `a`. Start 1–2.
  real mu = 1;
  /// Quartic saturation; must stay > 0. Start ~1.
  real lambda = 1;
  /// Additive offset on baked pearling H0_e (usually 0). Probe `bH0=`.
  real H0 = 0;
  /// Reserved domain-wall weight for `perversion`. Probe `bgamma=`.
  real gamma = 0;
  /// Legacy scalars: if `tau0` was set via probe, `drive = tau0/tau_c` at push.
  real tau0 = 0;
  real tau_c = 1;
  /// Guide winding (kept for nest consistency).
  stretch_winding winding{};
};

namespace twist_bifurcation_detail {

inline std::pair<real, vec3> channel(twist_bifurcation_kind kind, const vec3 &omega, const vec3 &t,
                                     const vec3 &b, real L, real H0) {
  const real invL = real(1) / std::max(L, real(1e-300));
  switch (kind) {
  case twist_bifurcation_kind::von_karman:
    return {omega.dot(b) * invL, b * invL};
  case twist_bifurcation_kind::pearling:
    return {omega.dot(b) * invL - H0, b * invL};
  case twist_bifurcation_kind::michell:
  case twist_bifurcation_kind::perversion:
  default:
    return {omega.dot(t) * invL, t * invL};
  }
}

inline real pitchfork_a(real mu, real c, real drive) {
  return mu * c * c * (real(1) - drive * drive);
}

inline vec3 residual_geom(real s, real a, real lam) {
  vec3 out = vec3::Zero();
  if (a >= real(0)) {
    out[0] = std::sqrt(a) * s;
    out[1] = std::sqrt(real(0.5) * lam) * s * s;
  } else {
    const real seq2 = -a / lam;
    out[0] = std::sqrt(real(0.5) * lam) * (s * s - seq2);
  }
  return out;
}

inline vec3 dr_ds(real s, real a, real lam) {
  vec3 out = vec3::Zero();
  if (a >= real(0)) {
    out[0] = std::sqrt(a);
    out[1] = std::sqrt(real(0.5) * lam) * real(2) * s;
  } else {
    out[0] = std::sqrt(real(0.5) * lam) * real(2) * s;
  }
  return out;
}

} // namespace twist_bifurcation_detail

class twist_bifurcation : public quaternionic_edge_gn {
public:
  DEFINE_CREATE_FUNC(twist_bifurcation)

  twist_bifurcation(const kusama::stencil_table *table, const std::vector<real> &guide_angle,
                    const std::vector<vec3> &x0, const std::vector<vec4> &Y0, twist_bifurcation_target spec,
                    real w, std::vector<sim_block::ptr> blocks)
      : quaternionic_edge_gn(table, guide_angle, w, std::move(blocks)), _spec(spec) {
    // Legacy probe `tau0=`/`tauc=` → drive = tau0/tau_c (only if tau0 set).
    if (std::abs(_spec.tau0) > real(0)) {
      const real tc = std::max(std::abs(_spec.tau_c), real(1e-12));
      _spec.drive = _spec.tau0 / tc;
    }
    bake_thresholds(x0, Y0);
  }

  std::string name() override {
    switch (_spec.kind) {
    case twist_bifurcation_kind::perversion:
      return "twist_bifurcation_perversion";
    case twist_bifurcation_kind::von_karman:
      return "twist_bifurcation_von_karman";
    case twist_bifurcation_kind::pearling:
      return "twist_bifurcation_pearling";
    case twist_bifurcation_kind::michell:
    default:
      return "twist_bifurcation_michell";
    }
  }

protected:
  bool energy_active() const override {
    return _w > real(0) && _spec.lambda > real(0) && _spec.mu > real(0);
  }

  vec3 residual_geom(const EdgeFrame &ef, const vec3 &omega) const override {
    using namespace twist_bifurcation_detail;
    const real H0 = edge_H0(ef.e);
    const auto [s, u] = channel(_spec.kind, omega, ef.t, ef.b, ef.L, H0);
    (void)u;
    const real a = pitchfork_a(_spec.mu, edge_tc(ef.e), _spec.drive);
    return twist_bifurcation_detail::residual_geom(s, a, _spec.lambda);
  }

  mat3 dr_domega(const EdgeFrame &ef, const vec3 &omega) const override {
    using namespace twist_bifurcation_detail;
    const real H0 = edge_H0(ef.e);
    const auto [s, u] = channel(_spec.kind, omega, ef.t, ef.b, ef.L, H0);
    const real a = pitchfork_a(_spec.mu, edge_tc(ef.e), _spec.drive);
    return dr_ds(s, a, _spec.lambda) * u.transpose();
  }

  real residual_scale(real L) const override {
    return std::sqrt(_w * std::max(L, real(1e-300)));
  }

private:
  real edge_tc(int e) const {
    if (e < 0 || static_cast<size_t>(e) >= _tau_c.size())
      return _spec.michell_gamma * _spec.kappa_eps;
    return _tau_c[static_cast<size_t>(e)];
  }
  real edge_H0(int e) const {
    if (_spec.kind != twist_bifurcation_kind::pearling)
      return real(0);
    real h = _spec.H0;
    if (e >= 0 && static_cast<size_t>(e) < _H0.size())
      h += _H0[static_cast<size_t>(e)];
    return h;
  }

  void bake_thresholds(const std::vector<vec3> &x0, const std::vector<vec4> &Y0) {
    namespace fd = frame_detail;
    const size_t nE = _ends.size();
    _tau_c.assign(nE, _spec.michell_gamma * _spec.kappa_eps);
    _H0.assign(nE, 0);
    if (!_table || x0.empty() || Y0.size() != x0.size())
      return;
    const auto tp = kusama::contact_net::build_topology(*_table);
    const size_t nv = x0.size();
    std::vector<fd::frame3> F(nv);
    for (size_t v = 0; v < nv; ++v)
      F[v] = fd::frame_of(Y0[v]);
    std::vector<vec3> S(nv);
    std::vector<real> H(nv, 0);
    for (int v = 0; v < tp.n; ++v) {
      const size_t vi = static_cast<size_t>(v);
      S[vi] = fd::fit_vertex_tensor(tp, v, x0, F);
      H[vi] = fd::H_of(S[vi]);
    }
    for (size_t e = 0; e < nE; ++e) {
      const auto [i, j] = _ends[e];
      if (i < 0)
        continue;
      const size_t ii = static_cast<size_t>(i), jj = static_cast<size_t>(j);
      const vec3 nb = (F[ii].N + F[jj].N).normalized();
      const vec3 dxt = (x0[jj] - x0[ii]) - nb * (x0[jj] - x0[ii]).dot(nb);
      const real L = dxt.norm();
      if (!(L > real(0)))
        continue;
      const vec3 t = dxt / L;
      real ki, kj, tau;
      fd::along(S[ii], F[ii], t, ki, tau);
      fd::along(S[jj], F[jj], t, kj, tau);
      const real kabs = real(0.5) * (std::abs(ki) + std::abs(kj));
      _tau_c[e] = _spec.michell_gamma * std::max(_spec.kappa_eps, kabs);
      _H0[e] = real(0.5) * (H[ii] + H[jj]);
    }
  }

  twist_bifurcation_target _spec{};
  std::vector<real> _tau_c, _H0;
};

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
