#ifndef GAUDI_WINDYCHIEN_WRAP_HPP
#define GAUDI_WINDYCHIEN_WRAP_HPP

#include <algorithm>
#include <cmath>
#include <vector>

#include "gaudi/asawa/rod/rod.hpp"
#include "gaudi/common.h"
#include "gaudi/windychien/layout.hpp"
#include "gaudi/windychien/planar_rod.hpp"

namespace gaudi {
namespace windychien {

enum class wrap_style {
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

enum class wrap_ease {
  min_jerk,     // 10 s^3 - 15 s^4 + 6 s^5 (C2, zero vel/accel at ends)
  smoothstep,   // 3 s^2 - 2 s^3
  cubic_in_out, // sharper acceleration and settle
  sine_in_out,  // 0.5 * (1 - cos(pi * s))
  exp_in_out,   // dramatic slow start, swift middle, silky settle
  linear,       // constant speed
};

struct wrap_config {
  /// Total intro wrap frames before physics starts (0 = skip intro).
  int frames = 0;
  /// Frames to hold the starting 2D braid before tweening begins.
  int hold_start_frames = 15;
  /// Frames to hold the closed 3D braid before physics starts.
  int hold_end_frames = 10;
  wrap_style style = wrap_style::strip_then_mobius;
  wrap_ease ease = wrap_ease::min_jerk;
  /// Geometric 180-degree half-twists applied during braid-chart wraps before
  /// gluing (0 = ordinary closure, ±1 = Mobius 0<->N-1, ±2 = full 360° twist).
  /// Leaves the braid word untouched; ignored by arc_* layouts.
  int half_twists = 0;
  /// Whether to emit the lightfield surface during the intro wrap.
  bool show_lightfield_during_wrap = false;
  /// Frames after wrap closes to smoothly fade lightfield alpha 0 -> target (0 = instant).
  int lightfield_fade_frames = 24;
};

inline real eval_wrap_ease(real s, wrap_ease mode) {
  s = std::clamp(s, real(0), real(1));
  switch (mode) {
  case wrap_ease::min_jerk: {
    const real s2 = s * s;
    const real s3 = s2 * s;
    return s3 * (real(10) + s * (real(-15) + real(6) * s));
  }
  case wrap_ease::smoothstep:
    return s * s * (real(3) - real(2) * s);
  case wrap_ease::cubic_in_out:
    if (s < real(0.5))
      return real(4) * s * s * s;
    else {
      const real t = real(2) * s - real(2);
      return real(1) + real(0.5) * t * t * t;
    }
  case wrap_ease::sine_in_out:
    return real(0.5) * (real(1) - std::cos(static_cast<real>(M_PI) * s));
  case wrap_ease::exp_in_out: {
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
  case wrap_ease::linear:
  default:
    return s;
  }
}

namespace wrap_detail {

inline real safe_sinc(real x) { return layout_detail::safe_sinc(x); }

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

inline vec3 mobius_lift_xy(real x0, real y0, real z_off, real R, real tau) {
  return layout_detail::mobius_lift_xy(x0, y0, z_off, R, tau);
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
inline vec3 eval_wrap_point(real u, real lat, real z_off, real R,
                            real tau, wrap_style style) {
  tau = std::clamp(tau, real(0), real(1));
  constexpr real pi = static_cast<real>(M_PI);

  if (style == wrap_style::mobius_stereographic) {
    // Equatorial stereographic radius: north pole -> 0, south pole -> inf.
    const real lon = u + pi;
    const real r0 = R * std::cos(lat) / std::max(real(1) + std::sin(lat), real(1e-6));
    const real x0 = r0 * std::cos(lon);
    const real y0 = r0 * std::sin(lon);
    return wrap_detail::mobius_lift_xy(x0, y0, z_off, R, tau);
  }

  if (style == wrap_style::strip_then_mobius) {
    // Smoothly overlapping two-stage gesture:
    // Stage 1 (curl flat XY strip into 2D polar stereographic annulus): [0, 0.72]
    // Stage 2 (conformal Mobius lift from XY annulus onto 3D sphere):   [0.28, 1.0]
    const real s1 = std::clamp(tau / real(0.72), real(0), real(1));
    const real s2 = std::clamp((tau - real(0.28)) / real(0.72), real(0), real(1));
    const real t1 = eval_wrap_ease(s1, wrap_ease::smoothstep);
    const real t2 = eval_wrap_ease(s2, wrap_ease::smoothstep);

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

  // wrap_style::isometric_curl:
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

/// Layout-aware intro wrap evaluator. At tau = 0 starts in 2D (open strip or
/// stereographic annulus); at tau = 1 lands identically on
/// eval_layout_point(u, v, z_off, layout).
inline vec3 eval_wrap_point(real u, real v, real z_off,
                            const layout_params &layout, real tau,
                            wrap_style style, int half_twists = 0) {
  tau = std::clamp(tau, real(0), real(1));
  const real R = layout.radius;
  const real lat =
      layout.lat_min +
      real(0.5) * (v + real(1)) * (layout.lat_max - layout.lat_min);

  if (is_braid_chart_layout(layout.type) && half_twists != 0) {
    // 3-stage visual transformation on any braid-chart layout:
    //   Stage 1 (tau in [0.00, 0.44]): Twist the flat 2D braid strip in place by k * 180 deg.
    //   Stage 2 (tau in [0.32, 1.00]): Curl the twisted ribbon around into the closed ring
    //                                  and glue the ends (0 <-> N-1 for odd k).
    //   Stage 3 (non-annulus layouts): Smoothly morph the twisted ring to the target layout.
    const bool is_annulus = (layout.type == layout_type::planar_annulus);
    const real w0 =
        is_annulus
            ? (std::clamp(layout.annulus_half_width, real(0.05), real(0.80)) * R)
            : (real(0.5) * (layout.lat_max - layout.lat_min) * R);

    const real s_tw = std::clamp(tau / real(0.44), real(0), real(1));
    const real s_curl =
        is_annulus
            ? std::clamp((tau - real(0.32)) / real(0.68), real(0), real(1))
            : std::clamp((tau - real(0.32)) / real(0.56), real(0), real(1));
    const real t_tw = eval_wrap_ease(s_tw, wrap_ease::smoothstep);
    const real t_curl = eval_wrap_ease(s_curl, wrap_ease::smoothstep);

    const real psi_full =
        real(0.5) * static_cast<real>(half_twists) * u;
    const real psi = t_tw * psi_full;
    const real cp = std::cos(psi);
    const real sp = std::sin(psi);

    const real v_tw = (w0 * v) * cp - z_off * sp;
    const real z_tw = (w0 * v) * sp + z_off * cp;

    const real px =
        R * u * wrap_detail::safe_sinc(t_curl * u) + v_tw * std::sin(t_curl * u);
    const real py =
        -R * wrap_detail::centered_cos_over_tau(t_curl, u) -
        v_tw * std::cos(t_curl * u);
    const vec3 p_ring(py, -px, z_tw);

    if (is_annulus) {
      return p_ring;
    }

    const real s_morph = std::clamp((tau - real(0.58)) / real(0.42), real(0), real(1));
    const real t_morph = eval_wrap_ease(s_morph, wrap_ease::smoothstep);
    const real cpf = std::cos(psi_full);
    const real spf = std::sin(psi_full);
    const real v_end = (w0 * v) * cpf - z_off * spf;
    const real z_end = (w0 * v) * spf + z_off * cpf;
    const real lon = u + static_cast<real>(M_PI);
    const vec3 p_ring_end((R + v_end) * std::cos(lon),
                          (R + v_end) * std::sin(lon), z_end);
    const vec3 p_target = eval_layout_point(u, v, z_off, layout, half_twists);
    return p_ring + t_morph * (p_target - p_ring_end);
  }

  if (layout.type == layout_type::sphere_circle) {
    return eval_wrap_point(u, lat, z_off, R, tau, style);
  }

  if (layout.type == layout_type::planar_annulus &&
      style == wrap_style::strip_then_mobius) {
    // Curl flat XY strip directly into the planar annulus without lifting off XY.
    const real t1 = eval_wrap_ease(tau, wrap_ease::smoothstep);
    const real w =
        std::clamp(layout.annulus_half_width, real(0.05), real(0.80)) * R;
    const real dr0 = w * v;
    const real px =
        R * u * wrap_detail::safe_sinc(t1 * u) + dr0 * std::sin(t1 * u);
    const real py =
        -R * wrap_detail::centered_cos_over_tau(t1, u) - dr0 * std::cos(t1 * u);
    return vec3(py, -px, z_off);
  }

  vec3 p_base = vec3::Zero();
  real t3 = real(0);
  if (style == wrap_style::strip_then_mobius) {
    const real s1 = std::clamp(tau / real(0.58), real(0), real(1));
    const real s2 =
        std::clamp((tau - real(0.20)) / real(0.58), real(0), real(1));
    const real s3 =
        std::clamp((tau - real(0.55)) / real(0.45), real(0), real(1));
    const real t1 = eval_wrap_ease(s1, wrap_ease::smoothstep);
    const real t2 = eval_wrap_ease(s2, wrap_ease::smoothstep);
    t3 = eval_wrap_ease(s3, wrap_ease::smoothstep);

    const real r0 =
        R * std::cos(lat) / std::max(real(1) + std::sin(lat), real(1e-6));
    const real dr0 = r0 - R;
    const real px =
        R * u * wrap_detail::safe_sinc(t1 * u) + dr0 * std::sin(t1 * u);
    const real py =
        -R * wrap_detail::centered_cos_over_tau(t1, u) - dr0 * std::cos(t1 * u);
    p_base = wrap_detail::mobius_lift_xy(py, -px, z_off, R, t2);
  } else {
    p_base = eval_wrap_point(u, lat, z_off, R, tau, style);
    const real s3 =
        std::clamp((tau - real(0.35)) / real(0.65), real(0), real(1));
    t3 = eval_wrap_ease(s3, wrap_ease::smoothstep);
  }

  const vec3 p_sphere = eval_layout_homotopy(u, v, z_off, layout, real(0));
  const vec3 p_hom = eval_layout_homotopy(u, v, z_off, layout, t3);
  return p_base + (p_hom - p_sphere);
}

enum class wrap_eval_mode {
  braid_chart,
  endpoints,
  arc_sphere,
  arc_cylinder,
};

/// Holds the subdivided braid rod + chart coordinates (u, v, z_off) for the
/// intro wrap animation, matching to_layout_rod's subdivision density.
struct wrap_state {
  asawa::rod::rod::ptr rod;
  std::vector<vec3> chart; // (u in [-pi, pi], v in [-1, 1], z_off) or 2D arc coords
  wrap_eval_mode eval_mode = wrap_eval_mode::braid_chart;
  bool use_endpoints = false;
  std::vector<vec3> start_pts;
  std::vector<vec3> end_pts;
  real radius = real(1.0);
  real arc_cyl_radius = real(1.0);
  real arc_cyl_theta_max = real(0.65) * static_cast<real>(M_PI);
  int half_twists = 0;
  layout_params layout{};

  bool valid() const {
    if (rod == nullptr) {
      return false;
    }
    if (eval_mode == wrap_eval_mode::endpoints || use_endpoints) {
      return start_pts.size() == rod->x().size() &&
             end_pts.size() == rod->x().size();
    }
    return chart.size() == rod->x().size();
  }

  void evaluate(real tau, wrap_style style) {
    if (!valid())
      return;
    if (eval_mode == wrap_eval_mode::arc_sphere) {
      const real t = std::clamp(tau, real(0), real(1));
      const size_t n = chart.size();
      for (size_t i = 0; i < n; ++i) {
        const vec3 &c = chart[i];
        rod->x()[i] = layout_detail::mobius_lift_xy(c[0], c[1], c[2], radius, t);
      }
      rod->_update_frames();
      return;
    }
    if (eval_mode == wrap_eval_mode::arc_cylinder) {
      const real t = std::clamp(tau, real(0), real(1));
      const size_t n = chart.size();
      for (size_t i = 0; i < n; ++i) {
        const vec3 &c = chart[i];
        rod->x()[i] = layout_detail::cylinder_wrap_xy(
            c[0], c[1], c[2], arc_cyl_radius, arc_cyl_theta_max, t);
      }
      rod->_update_frames();
      return;
    }
    if (eval_mode == wrap_eval_mode::endpoints || use_endpoints) {
      const real t = std::clamp(tau, real(0), real(1));
      const size_t n = end_pts.size();
      for (size_t i = 0; i < n; ++i) {
        rod->x()[i] = (real(1) - t) * start_pts[i] + t * end_pts[i];
      }
      rod->_update_frames();
      return;
    }
    const size_t n = chart.size();
    for (size_t i = 0; i < n; ++i) {
      const vec3 &c = chart[i];
      rod->x()[i] =
          eval_wrap_point(c[0], c[1], c[2], layout, tau, style, half_twists);
    }
    rod->_update_frames();
  }
};

/// Build the intro wrap rod from the same braid & layout parameters as
/// to_layout_rod. For mobius_stereographic the rod is closed; for the
/// strip-based styles it is open along the seam u = +/-pi so no spurious
/// wrap-around chord crosses the 2D braid.
inline wrap_state
make_wrap_state(const braid &b, planar_params planar,
                const layout_params &layout, wrap_style style,
                real rod_radius, int half_twists = 0) {
  wrap_state st;
  st.radius = layout.radius;
  st.half_twists = is_braid_chart_layout(layout.type) ? half_twists : 0;
  st.layout = layout;

  if (layout.type == layout_type::arc_sphere) {
    validate_braid(b);
    st.eval_mode = wrap_eval_mode::arc_sphere;
    st.rod = layout_detail::build_arc_sphere_2d_rod(b, planar, layout);
    st.rod->_r = rod_radius;
    st.chart = st.rod->x();
    st.evaluate(real(0), style);
    return st;
  }

  if (layout.type == layout_type::arc_cylinder) {
    validate_braid(b);
    st.eval_mode = wrap_eval_mode::arc_cylinder;
    st.rod = layout_detail::build_arc_grid_2d_rod(
        b, planar, layout, layout.arc_cylinder_scale * layout.radius, false);
    st.rod->_r = rod_radius;
    st.chart = st.rod->x();
    st.arc_cyl_radius = layout_detail::arc_cylinder_radius(
        st.chart, layout, st.arc_cyl_theta_max);
    st.evaluate(real(0), style);
    return st;
  }

  if (layout.type == layout_type::arc_grid ||
      layout.type == layout_type::arc_book) {
    st.eval_mode = wrap_eval_mode::endpoints;
    st.use_endpoints = true;
    st.rod = to_layout_rod(b, planar, layout);
    st.rod->_r = rod_radius;
    st.end_pts = st.rod->x();
    st.start_pts = st.end_pts;
    if (layout.type == layout_type::arc_grid) {
      for (vec3 &p : st.start_pts) {
        p[2] = real(0);
      }
    } else {
      const real r_in = std::max(layout.book_inner_radius * layout.radius,
                                 real(0.05) * layout.radius);
      for (vec3 &p : st.start_pts) {
        const real rho = std::hypot(p[0], p[1]);
        if (rho > r_in) {
          const real s = (r_in + real(0.05) * (rho - r_in)) / rho;
          p[0] *= s;
          p[1] *= s;
        }
      }
    }
    st.evaluate(real(0), style);
    return st;
  }

  const int n = b.strands;
  const int L = braid_n_columns(b);
  if (planar.dx <= real(0))
    planar.dx = real(1);
  if (planar.dy <= real(0))
    planar.dy = planar.dx;

  const bool is_closed =
      (style == wrap_style::mobius_stereographic) && (st.half_twists == 0);
  planar.close = is_closed;
  planar.mobius_close = false;
  planar.center = false;

  st.rod = to_planar_rod(b, planar);
  st.rod->_r = rod_radius;

  const real x_period = planar.dx * real(L);
  const real y_min = real(0);
  const real y_max = planar.dy * real(std::max(n - 1, 0));
  const real dy = y_max - y_min;
  const real safety = std::max(layout.subdiv_safety, real(1e-6));
  const real max_len =
      std::max(x_period / real(layout.n_lat) / safety, real(1e-6));

  subdivide_rod_to_length(*st.rod, max_len, is_closed ? x_period : real(0),
                          layout.max_subdiv_iters);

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
    const real v =
        (dy > real(1e-12))
            ? (real(2) * ((q[1] - y_min) / dy) - real(1))
            : real(0);
    const real z_off = layout.radial_gain * q[2];
    st.chart[i] = vec3(u, v, z_off);
  }

  st.evaluate(real(0), style);
  return st;
}

inline wrap_state
make_wrap_state(const braid &b, planar_params planar,
                const sphere_params &sphere, wrap_style style,
                real rod_radius) {
  return make_wrap_state(b, planar, layout_params::from_sphere(sphere), style,
                         rod_radius);
}

} // namespace windychien
} // namespace gaudi

#endif
