#ifndef __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_HOPF_HPP__
#define __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_HOPF_HPP__

/// Soft Hopf-torus structure on E3 frames (MATH.md 19.24, Pinkall/Clifford):
/// pin (kappa_n, tau_g) to H0 + zabs sin/cos phase. Explicit targets (not baked
/// loxodrome N2). Analytic ∂r/∂ω = rows (-b^T, t^T).

#include "gaudi/hepworth/block/quaternionic_edge_gn.hpp"
#include "gaudi/hepworth/block/quaternionic_loxodrome.hpp"
#include "gaudi/hepworth/block/shape_objectives.hpp"

#include <cmath>
#include <string>
#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

/// Hopf / Clifford structure: pin (kappa_n, tau_g) to
/// (H0 + zabs sin 2(alpha-psi), zabs cos 2(alpha-psi)). Explicit targets
/// (not the baked loxodrome N2 switch).
struct hopf_target {
  /// Target mean curvature. Outer-equator Clifford-style on R=0.75,r=0.25
  /// is ~2.5. Raise to tighten mean bend; 0 asks for minimal surfaces locally.
  real H0 = 0;
  /// Target |z| = |(k1-k2)/2| (anisotropy of the Hopf differential).
  /// Same torus section ~1.5. Raise for stronger umbilic-free contrast;
  /// 0 is CMC-like (phase free of amplitude).
  real zabs = 0;
  /// Phase offset of the Hopf differential (radians). Default pi/4.
  /// Rotate to realign principal pattern relative to the guide.
  real psi = real(0.25 * M_PI);
  /// Guide for alpha (`stretch_winding`): where the phase is measured.
  stretch_winding winding{};
  /// Elastic form: (kappa_n, tau_g) are measured from their frame-start
  /// values, so `H0` and `zabs` are per-frame increments on the current
  /// state, not absolute curvatures. Off keeps the absolute pin.
  bool relative = false;
};

class hopf : public quaternionic_edge_gn {
public:
  DEFINE_CREATE_FUNC(hopf)

  hopf(const kusama::stencil_table *table, const std::vector<real> &guide_angle, hopf_target spec, real w,
       std::vector<sim_block::ptr> blocks)
      : quaternionic_edge_gn(table, guide_angle, w, std::move(blocks)), _spec(spec) {}

  std::string name() override { return "hopf"; }

protected:
  bool energy_active() const override { return _w > real(0); }
  bool relative_reading() const override { return _spec.relative; }

  vec3 residual_geom(const EdgeFrame &ef, const vec3 &omega) const override {
    using namespace loxodrome_detail;
    real kn, tg;
    darboux_readings(omega, ef.t, ef.b, ef.L, kn, tg);
    const real phase = real(2) * (ef.alpha - _spec.psi);
    vec3 out = vec3::Zero();
    out[0] = ef.L * ((kn - _spec.H0) - _spec.zabs * std::sin(phase));
    out[1] = ef.L * (tg - _spec.zabs * std::cos(phase));
    return out;
  }

  vec3 dr_dalpha(const EdgeFrame &ef, const vec3 &omega) const override {
    (void)omega;
    const real phase = real(2) * (ef.alpha - _spec.psi);
    vec3 out = vec3::Zero();
    out[0] = ef.L * (-_spec.zabs * std::cos(phase) * real(2));
    out[1] = ef.L * (_spec.zabs * std::sin(phase) * real(2));
    return out;
  }

  mat3 dr_domega(const EdgeFrame &ef, const vec3 &omega) const override {
    (void)omega;
    mat3 J = mat3::Zero();
    J.row(0) = -ef.b.transpose();
    J.row(1) = ef.t.transpose();
    return J;
  }

  real residual_scale(real L) const override {
    return std::sqrt(_w / std::max(L, real(1e-300)));
  }

private:
  hopf_target _spec{};
};

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
