#ifndef GAUDI_DUCHAMP_TP_LINE_SEARCH_HPP
#define GAUDI_DUCHAMP_TP_LINE_SEARCH_HPP

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <vector>

#include "gaudi/common.h"
#include "gaudi/duchamp/demo_log.hpp"
#include "gaudi/numeric/line_search.hpp"

namespace gaudi {
namespace duchamp {

struct tp_line_search_config {
  /// Cap on the search start: |δ|_∞ ≤ trust_frac_lavg · lavg.
  /// Collision time can only make the start shorter.
  real trust_frac_lavg = 0.25;
  /// Geometric shrink of Boyd & Vandenberghe Algorithm 9.2 (β in (0, 1)).
  real shrink = 0.5;
  /// How many times to multiply the step by shrink, starting at α0.
  int max_backtracks = 32;
  /// Bisections of the bracket around the best shrink sample.
  int max_refine = 4;

  bool verbose = false;
};

struct tp_line_search_result {
  real alpha = 0.0;
  real alpha_quad = 0.0;
  real g_d = 0.0;
  real H_dd = 0.0;
  real E0 = 0.0;
  real E_accepted = 0.0;
  real E_tp0 = 0.0;
  real E_smooth0 = 0.0;
  real peak_delta = 0.0;
  int n_backtracks = 0;
  bool used_fallback = false;
};

inline real tp_field_dot(const std::vector<vec3> &a, const std::vector<vec3> &b) {
  real s = 0.0;
  const size_t n = std::min(a.size(), b.size());
  for (size_t i = 0; i < n; ++i)
    s += a[i].dot(b[i]);
  return s;
}

inline real tp_field_peak(const std::vector<vec3> &v) {
  real m = 0.0;
  for (const vec3 &a : v) {
    const real n = a.norm();
    if (std::isfinite(n))
      m = std::max(m, n);
  }
  return m;
}

inline real tp_field_rms(const std::vector<vec3> &v) {
  if (v.empty())
    return real(0.0);
  return std::sqrt(tp_field_dot(v, v) / real(v.size()));
}

inline void tp_scale_field(std::vector<vec3> &v, real alpha) {
  for (vec3 &a : v)
    a *= alpha;
}

/// Peak-normalize so |d|_∞ = 1 (α then has length units). Returns prior peak.
inline real tp_peak_normalize(std::vector<vec3> &d, real eps = 1.0e-16) {
  const real peak = tp_field_peak(d);
  if (peak > eps) {
    for (vec3 &a : d)
      a /= peak;
  }
  return peak;
}

inline real tp_probe_length(real lavg, const tp_line_search_config &cfg) {
  const real L = std::max(lavg, real(1e-6));
  return std::max(cfg.trust_frac_lavg * L, real(0));
}

/// Shrink from α0, then bisect the bracket around the best sample.
/// Accept only when that energy is below E0 + tol. A step that never
/// beats E0 is held (α = 0).
/// Repulsive Curves §5.4 cites Boyd & Vandenberghe Algorithm 9.2 for the
/// shrink. max_refine fills the gap between those geometric samples.
inline tp_line_search_result tp_best_energy_line_search(
    real E0, real alpha0, const std::function<real(real)> &eval_E,
    const tp_line_search_config &cfg = {}, real E_tol = 0.0) {
  tp_line_search_result out;
  out.E0 = E0;
  out.alpha_quad = alpha0;
  const real amax = std::max(alpha0, real(0));

  numeric::line_search_config lcfg;
  lcfg.method = numeric::line_search_method::bracket_bisect;
  lcfg.shrink = cfg.shrink;
  lcfg.max_backtracks = cfg.max_backtracks;
  lcfg.max_refine = cfg.max_refine;

  if (cfg.verbose) {
    demo_log() << "[tp best-E] begin E0=" << E0 << " α0=" << amax
               << " shrink=" << lcfg.shrink
               << " backtracks=" << std::max(0, lcfg.max_backtracks)
               << " refine=" << std::max(0, lcfg.max_refine) << std::endl;
  }

  std::function<void(int, real, real)> on_probe;
  if (cfg.verbose) {
    on_probe = [&](int k, real alpha, real E1) {
      demo_log() << "[tp best-E] k=" << k << " alpha=" << alpha
                 << " E=" << E1 << " dE=" << (E1 - E0) << std::endl;
    };
  }

  const numeric::line_search_result res = numeric::bracket_bisect_search(
      E0, amax, eval_E, lcfg, E_tol, on_probe);
  out.n_backtracks = res.n_backtracks;
  if (!res.accepted) {
    out.used_fallback = true;
    out.alpha = 0.0;
    out.E_accepted = E0;
    out.peak_delta = 0.0;
    if (cfg.verbose) {
      demo_log() << "[tp best-E] hold α=0 α0=" << amax << " E0=" << E0
                 << " samples=" << res.n_evals
                 << " (no sample beat E0+tol)" << std::endl;
    }
    return out;
  }

  out.alpha = res.alpha;
  out.E_accepted = res.E_accepted;
  out.peak_delta = out.alpha;
  if (cfg.verbose) {
    demo_log() << "[tp best-E] α*=" << out.alpha << " α0=" << amax
               << " E0=" << E0 << " E*=" << res.E_accepted
               << " dE*=" << (res.E_accepted - E0)
               << " samples=" << res.n_evals << std::endl;
  }
  return out;
}

inline std::vector<vec3> tp_scaled_direction(const std::vector<vec3> &d,
                                             real alpha) {
  std::vector<vec3> out = d;
  tp_scale_field(out, alpha);
  return out;
}

} // namespace duchamp
} // namespace gaudi

#endif // GAUDI_DUCHAMP_TP_LINE_SEARCH_HPP
