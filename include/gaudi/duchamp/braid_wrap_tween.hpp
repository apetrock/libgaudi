#ifndef GAUDI_DUCHAMP_BRAID_WRAP_TWEEN_HPP
#define GAUDI_DUCHAMP_BRAID_WRAP_TWEEN_HPP

#include <algorithm>
#include <cmath>
#include <vector>

#include "gaudi/asawa/rod/rod.hpp"
#include "gaudi/common.h"
#include "gaudi/duchamp/braid_planar_rod.hpp"
#include "gaudi/duchamp/braid_sphere_rod.hpp"

namespace gaudi {
namespace duchamp {

enum class braid_wrap_style {
  /// Closed 2D polar/annular stereographic braid in XY lifting conformally
  /// via the exact 1-parameter Mobius sphere family onto the 3D sphere.
  mobius_stereographic,
  /// Flat rectangular 2D braid in XY curling horizontally into the 2D polar
  /// stereographic annulus and conformally Mobius-lifting onto the 3D sphere.
  strip_then_mobius,
  /// Flat 2D braid strip bending isometrically (constant-curvature arc, zero
  /// centroid drift) directly onto the 3D sphere.
  isometric_curl,
};

enum class braid_wrap_ease {
  min_jerk,     // 10 s^3 - 15 s^4 + 6 s^5 (C2, zero vel/accel at ends)
  smoothstep,   // 3 s^2 - 2 s^3
  cubic_in_out, // sharper acceleration and settle
  sine_in_out,  // 0.5 * (1 - cos(pi * s))
  exp_in_out,   // dramatic slow start, swift middle, silky settle
  linear,       // constant speed
};

struct braid_wrap_config {
  /// Total intro wrap frames before physics starts (0 = skip intro).
  int frames = 0;
  /// Frames to hold the starting 2D braid before tweening begins.
  int hold_start_frames = 15;
  /// Frames to hold the closed 3D braid before physics starts.
  int hold_end_frames = 10;
  braid_wrap_style style = braid_wrap_style::strip_then_mobius;
  braid_wrap_ease ease = braid_wrap_ease::min_jerk;
  /// Whether to emit the lightfield surface during the intro wrap.
  bool show_lightfield_during_wrap = false;
  /// Frames after wrap closes to smoothly fade lightfield alpha 0 -> target (0 = instant).
  int lightfield_fade_frames = 24;
};

inline real eval_braid_wrap_ease(real s, braid_wrap_ease mode) {
  s = std::clamp(s, real(0), real(1));
  switch (mode) {
  case braid_wrap_ease::min_jerk: {
    const real s2 = s * s;
    const real s3 = s2 * s;
    return s3 * (real(10) + s * (real(-15) + real(6) * s));
  }
  case braid_wrap_ease::smoothstep:
    return s * s * (real(3) - real(2) * s);
  case braid_wrap_ease::cubic_in_out:
    if (s < real(0.5))
      return real(4) * s * s * s;
    else {
      const real t = real(2) * s - real(2);
      return real(1) + real(0.5) * t * t * t;
    }
  case braid_wrap_ease::sine_in_out:
    return real(0.5) * (real(1) - std::cos(static_cast<real>(M_PI) * s));
  case braid_wrap_ease::exp_in_out: {
    if (s <= real(0))
      return real(0);
    if (s >= real(1))
      return real(1);
    // Exact normalized exponential in-out (0 -> 0, 1 -> 1).
    constexpr real k = real(8.0);
    const real e0 = std::exp(-k);
    const real denom = real(1) - e0;
    if (s < real(0.5)) {
      const real v = (std::exp(k * (real(2) * s - real(1))) - e0) / denom;
      return real(0.5) * v;
    }
    const real v = (std::exp(k * (real(1) - real(2) * s)) - e0) / denom;
    return real(1) - real(0.5) * v;
  }
  case braid_wrap_ease::linear:
  default:
    return s;
  }
}

namespace wrap_detail {

inline real safe_sinc(real x) {
  if (std::abs(x) < real(1e-5)) {
    const real x2 = x * x;
    return real(1) - x2 / real(6) + (x2 * x2) / real(120);
  }
  return std::sin(x) / x;
}

/// Exact limit of (cos(tau * u) - sinc(tau * pi)) / tau as tau -> 0 is 0.
inline real centered_cos_over_tau(real tau, real u) {
  constexpr real pi = static_cast<real>(M_PI);
  if (std::abs(tau) < real(1e-4)) {
    // Taylor: [ (1 - t^2 u^2 / 2 + t^4 u^4 / 24) - (1 - t^2 pi^2 / 6 + t^4 pi^4 / 120) ] / t
    const real u2 = u * u;
    const real pi2 = pi * pi;
    const real c1 = pi2 / real(6) - u2 / real(2);
    const real c3 = (u2 * u2) / real(24) - (pi2 * pi2) / real(120);
    return tau * (c1 + tau * tau * c3);
  }
  return (std::cos(tau * u) - safe_sinc(tau * pi)) / tau;
}

/// Exact 1-parameter conformal Mobius / inverse-stereographic lift from a
/// planar point (x0, y0) in XY (with out-of-plane offset z_off) onto the
/// sphere family passing through the unit circle r = R at z = 0.
/// At tau = 0: (x0, y0, z_off).
/// At tau = 1: exact sphere point + radial normal offset.
inline vec3 mobius_lift_xy(real x0, real y0, real z_off, real R, real tau) {
  const real invR = real(1) / std::max(R, real(1e-12));
  const real s0 = (x0 * x0 + y0 * y0) * invR * invR;
  const real t2 = tau * tau;
  const real denom = real(1) + t2 * s0;
  const real inv_d = real(1) / denom;

  const real X = (real(1) + t2) * inv_d * x0;
  const real Y = (real(1) + t2) * inv_d * y0;
  const real Z = R * tau * (real(1) - s0) * inv_d;

  // Exact unit outward normal of the Mobius sphere family for all tau in [0, 1].
  const real nx = real(2) * tau * (x0 * invR) * inv_d;
  const real ny = real(2) * tau * (y0 * invR) * inv_d;
  const real nz = (real(1) - t2 * s0) * inv_d;

  return vec3(X + z_off * nx, Y + z_off * ny, Z + z_off * nz);
}

} // namespace wrap_detail

/// Evaluate a single braid vertex with chart coordinates:
///   u     in [-pi, pi] (maps to lon = u + pi in [0, 2pi] at tau = 1)
///   lat   in [lat_min, lat_max]
///   z_off = radial_gain * planar_z
/// At tau = 1, ALL styles land identically on project_rod_to_sphere:
///   ( (R + z_off) cos(lat) cos(u + pi),
///     (R + z_off) cos(lat) sin(u + pi),
///     (R + z_off) sin(lat) ).
inline vec3 eval_braid_wrap_point(real u, real lat, real z_off, real R,
                                  real tau, braid_wrap_style style) {
  tau = std::clamp(tau, real(0), real(1));
  constexpr real pi = static_cast<real>(M_PI);

  if (style == braid_wrap_style::mobius_stereographic) {
    // Equatorial stereographic radius: north pole -> 0, south pole -> inf.
    const real lon = u + pi;
    const real r0 = R * std::cos(lat) / std::max(real(1) + std::sin(lat), real(1e-6));
    const real x0 = r0 * std::cos(lon);
    const real y0 = r0 * std::sin(lon);
    return wrap_detail::mobius_lift_xy(x0, y0, z_off, R, tau);
  }

  if (style == braid_wrap_style::strip_then_mobius) {
    // Smoothly overlapping two-stage gesture:
    // Stage 1 (curl flat XY strip into 2D polar stereographic annulus): [0, 0.72]
    // Stage 2 (conformal Mobius lift from XY annulus onto 3D sphere):   [0.28, 1.0]
    const real s1 = std::clamp(tau / real(0.72), real(0), real(1));
    const real s2 = std::clamp((tau - real(0.28)) / real(0.72), real(0), real(1));
    const real t1 = eval_braid_wrap_ease(s1, braid_wrap_ease::smoothstep);
    const real t2 = eval_braid_wrap_ease(s2, braid_wrap_ease::smoothstep);

    const real r0 = R * std::cos(lat) / std::max(real(1) + std::sin(lat), real(1e-6));
    const real dr0 = r0 - R;

    // Right-handed curl in canonical local frame:
    // t1 = 0: px = R*u, py = -(r0 - R) (increasing with lat)
    // t1 = 1: px = r0*sin(u), py = -r0*cos(u)
    const real px =
        R * u * wrap_detail::safe_sinc(t1 * u) + dr0 * std::sin(t1 * u);
    const real py =
        -R * wrap_detail::centered_cos_over_tau(t1, u) - dr0 * std::cos(t1 * u);

    // Rigid -90 deg yaw around Z aligns t1 = 1 identically with lon = u + pi:
    // x0 = py = -r0*cos(u) = r0*cos(u + pi), y0 = -px = -r0*sin(u) = r0*sin(u + pi).
    const real x0 = py;
    const real y0 = -px;
    return wrap_detail::mobius_lift_xy(x0, y0, z_off, R, t2);
  }

  // braid_wrap_style::isometric_curl:
  // Exact constant-curvature bend from flat strip directly onto the 3D sphere.
  const real cl = (real(1) - tau) + tau * std::cos(lat);
  const real dr = z_off * cl;
  const real px =
      R * cl * u * wrap_detail::safe_sinc(tau * u) + dr * std::sin(tau * u);
  const real py =
      -R * cl * wrap_detail::centered_cos_over_tau(tau, u) -
      dr * std::cos(tau * u);
  const real Z =
      R * ((real(1) - tau) * lat + tau * std::sin(lat)) +
      tau * z_off * std::sin(lat);

  // Rigid -90 deg yaw around Z aligns tau = 1 identically with lon = u + pi.
  return vec3(py, -px, Z);
}

/// Holds the subdivided braid rod + chart coordinates (u, lat, z_off) for the
/// intro wrap animation, matching braid_to_sphere_rod's subdivision density.
struct braid_wrap_state {
  asawa::rod::rod::ptr rod;
  std::vector<vec3> chart; // (u in [-pi, pi], lat, z_off)
  real radius = real(1.0);

  bool valid() const { return rod != nullptr && chart.size() == rod->x().size(); }

  void evaluate(real tau, braid_wrap_style style) {
    if (!valid())
      return;
    const size_t n = chart.size();
    for (size_t i = 0; i < n; ++i) {
      const vec3 &c = chart[i];
      rod->x()[i] =
          eval_braid_wrap_point(c[0], c[1], c[2], radius, tau, style);
    }
    rod->_update_frames();
  }
};

/// Build the intro wrap rod from the same braid & sphere parameters as
/// braid_to_sphere_rod. For mobius_stereographic the rod is closed; for the
/// strip-based styles it is open along the seam u = +/-pi so no spurious
/// wrap-around chord crosses the 2D braid.
inline braid_wrap_state
make_braid_wrap_state(const windychien::braid &b, braid_planar_params planar,
                      const braid_sphere_params &sphere,
                      braid_wrap_style style, real rod_radius) {
  braid_wrap_state st;
  st.radius = sphere.radius;

  const int n = b.strands;
  const int L = windychien::braid_n_columns(b);
  if (planar.dx <= real(0))
    planar.dx = real(1);
  if (planar.dy <= real(0))
    planar.dy = planar.dx;

  const bool is_closed = (style == braid_wrap_style::mobius_stereographic);
  planar.close = is_closed;
  planar.center = false;

  st.rod = braid_to_planar_rod(b, planar);
  st.rod->_r = rod_radius;

  const real x_period = planar.dx * real(L);
  const real y_min = real(0);
  const real y_max = planar.dy * real(std::max(n - 1, 0));
  const real dy = std::max(y_max - y_min, real(1e-12));
  const real dlat = sphere.lat_max - sphere.lat_min;
  const real safety = std::max(sphere.subdiv_safety, real(1e-6));
  const real max_len =
      std::max(x_period / real(sphere.n_lat) / safety, real(1e-6));

  subdivide_rod_to_length(*st.rod, max_len, is_closed ? x_period : real(0),
                          sphere.max_subdiv_iters);

  constexpr real pi = static_cast<real>(M_PI);
  st.chart.resize(st.rod->x().size());
  for (size_t i = 0; i < st.rod->x().size(); ++i) {
    const vec3 &q = st.rod->x()[i];
    real x = q[0];
    if (is_closed && x_period > real(0)) {
      x = std::fmod(x, x_period);
      if (x < real(0))
        x += x_period;
    }
    const real u =
        (x_period > real(0)) ? (real(2) * pi * (x / x_period) - pi) : real(0);
    const real lat = sphere.lat_min + dlat * ((q[1] - y_min) / dy);
    const real z_off = sphere.radial_gain * q[2];
    st.chart[i] = vec3(u, lat, z_off);
  }

  st.evaluate(real(0), style);
  return st;
}

} // namespace duchamp
} // namespace gaudi

#endif
