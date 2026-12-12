#ifndef __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_WILLMORE_HPP__
#define __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_WILLMORE_HPP__

/// Soft Willmore proxy on E3 edge Darboux omega (MATH.md 19.24).
/// E_W = (1/2) Σ L φ(s), s = √(κ_n² + τ_g²). Pinch control:
///   huber — φ quadratic below κ_max, linear above (bounded force; no tube pinch)
///   cross — hard CETM/LCR class (Soliman); LCR rows not yet wired → plain φ=s²/2
/// Residual scale √(w L). Weight on quaternionic_config::w_willmore.
/// Pair with position.w_rest / w_volume. Probe: wwill= wpinch=huber|cross rmin= / kmax=

#include "gaudi/hepworth/block/quaternionic_edge_gn.hpp"
#include "gaudi/hepworth/block/quaternionic_loxodrome.hpp"
#include "gaudi/hepworth/block/shape_objectives.hpp"

#include <cmath>
#include <string>
#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

enum class willmore_pinch {
  huber = 0, ///< saturated |A|; Euclidean feature hold
  cross = 1, ///< hard length-cross-ratio (CETM); preferred when wired
};

/// Willmore geometry (energy weight on `w_willmore`).
struct willmore_target {
  /// Guide winding (nest consistency; Willmore reading is isotropic in t/b).
  stretch_winding winding{};
  /// Pinch mechanism. Probe `wpinch=huber|cross`.
  willmore_pinch pinch = willmore_pinch::huber;
  /// Huber threshold κ_max = 1/r_min when r_min > 0; else use kappa_max.
  /// 0 / non-finite → plain quadratic (no saturation).
  real r_min = 0;
  /// Explicit κ_max (1/length). Used when r_min <= 0. 0 → no Huber cutoff.
  real kappa_max = 0;
};

class willmore_quat : public quaternionic_edge_gn {
public:
  DEFINE_CREATE_FUNC(willmore_quat)

  willmore_quat(const kusama::stencil_table *table, const std::vector<real> &guide_angle,
                willmore_target spec, real w, std::vector<sim_block::ptr> blocks)
      : quaternionic_edge_gn(table, guide_angle, w, std::move(blocks)), _spec(spec) {}

  std::string name() override {
    return _spec.pinch == willmore_pinch::cross ? "willmore_cross" : "willmore_huber";
  }

protected:
  bool energy_active() const override { return _w > real(0); }

  real kappa_max_now() const {
    if (_spec.r_min > real(0) && std::isfinite(_spec.r_min))
      return real(1) / _spec.r_min;
    if (_spec.kappa_max > real(0) && std::isfinite(_spec.kappa_max))
      return _spec.kappa_max;
    return real(0);
  }

  vec3 residual_geom(const EdgeFrame &ef, const vec3 &omega) const override {
    using namespace loxodrome_detail;
    real kn, tg;
    darboux_readings(omega, ef.t, ef.b, ef.L, kn, tg);
    vec3 out = vec3::Zero();
    out[0] = kn;
    out[1] = tg;
    // cross: LCR hard rows TBD — plain quadratic until CETM is wired.
    if (_spec.pinch != willmore_pinch::huber)
      return out;
    const real kmax = kappa_max_now();
    if (!(kmax > real(0)))
      return out;
    const real s = std::sqrt(kn * kn + tg * tg);
    if (s <= kmax || !(s > real(0)))
      return out;
    // Linear Huber branch: residual magnitude κ_max along û=(κ_n,τ_g)/s.
    out[0] = kmax * kn / s;
    out[1] = kmax * tg / s;
    return out;
  }

  mat3 dr_domega(const EdgeFrame &ef, const vec3 &omega) const override {
    using namespace loxodrome_detail;
    const real invL = real(1) / std::max(ef.L, real(1e-300));
    mat3 J = mat3::Zero();
    // d(κ_n,τ_g)/dω
    J.row(0) = -ef.b.transpose() * invL;
    J.row(1) = ef.t.transpose() * invL;
    if (_spec.pinch != willmore_pinch::huber)
      return J;
    const real kmax = kappa_max_now();
    if (!(kmax > real(0)))
      return J;
    real kn, tg;
    darboux_readings(omega, ef.t, ef.b, ef.L, kn, tg);
    const real s = std::sqrt(kn * kn + tg * tg);
    if (s <= kmax || !(s > real(0)))
      return J;
    // Freeze û; r = κ_max û ⇒ dr/dω = 0 on the frozen branch (subgradient).
    return mat3::Zero();
  }

  real residual_scale(real L) const override {
    return std::sqrt(_w * std::max(L, real(1e-300)));
  }

private:
  willmore_target _spec{};
};

namespace willmore_proj {

inline vec4 qexp(const vec3 &v) {
  const real ang = v.norm();
  if (!(ang > real(1e-16)))
    return vec4(1, real(0.5) * v[0], real(0.5) * v[1], real(0.5) * v[2]);
  const real half = real(0.5) * ang;
  const real s = std::sin(half) / ang;
  return vec4(std::cos(half), s * v[0], s * v[1], s * v[2]);
}

/// Closest tangential twist. κ_max ≤ 0 kills ω^tan. A positive κ_max scales it
/// onto s = κ_max and leaves a twist already inside the disk.
inline vec3 project_omega(const vec3 &omega, const vec3 &t, const vec3 &b, real l, real kappa_max) {
  using namespace loxodrome_detail;
  const vec3 tn = t.normalized();
  const vec3 bn = b.normalized();
  const vec3 wt = omega.dot(tn) * tn + omega.dot(bn) * bn;
  if (kappa_max > real(0)) {
    real kn, tg;
    darboux_readings(omega, tn, bn, l, kn, tg);
    const real s = std::sqrt(kn * kn + tg * tg);
    if (!(s > kappa_max))
      return omega;
    return omega - wt + (kappa_max / s) * wt;
  }
  return omega - wt;
}

/// Hold Yi. Yj = exp(ω) Yi with ω on the Willmore set.
inline vec4 project_edge(const vec4 &Yi, const vec4 &Yj, const vec3 &t, const vec3 &b, real l, real kappa_max) {
  using namespace loxodrome_detail;
  const vec3 w = project_omega(omega_from_YiYj(Yi, Yj), t, b, l, kappa_max);
  return quat_ops::qmul(qexp(w), qnormalize(Yi));
}

} // namespace willmore_proj

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
