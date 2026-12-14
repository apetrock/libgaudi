#ifndef GAUDI_WINDYCHIEN_LAYOUT_HPP
#define GAUDI_WINDYCHIEN_LAYOUT_HPP

#include "gaudi/asawa/rod/rod.hpp"
#include "gaudi/common.h"
#include "gaudi/windychien/braid.hpp"
#include "gaudi/windychien/catalog.hpp"
#include "gaudi/windychien/planar_rod.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace gaudi {
namespace windychien {

struct sphere_params {
  real radius = 1.0;
  real lat_min = -0.45; // elevation from equator (radians)
  real lat_max = 0.45;
  /// r = radius + radial_gain * planar_z
  real radial_gain = 1.0;
  /// Circumferential subdivisions: circle-space dx = circumference / n_lat.
  /// Braid-space target edge before project: (N_crossing * dx) / n_lat.
  int n_lat = 36;
  /// Extra densification vs n_lat (braid max_len /= subdiv_safety).
  real subdiv_safety = 1.0;
  int max_subdiv_iters = 32;
};

enum class layout_type {
  /// Classic equatorial band on S^2 (identical to to_sphere_rod).
  sphere_circle,
  /// Analytic D_{2d} 3D tennis-ball / baseball-seam geodesic ribbon on S^2.
  baseball_seam,
  /// 3D k-lobe wavy Pringle/crown cylinder band.
  saddle,
  /// Braid wrapped around a plump torus sleeve (zero self-linking).
  torus_sleeve,
  /// Arc-length-parameterized racetrack (straight runs + semicircular endcaps).
  stadium,
  /// Classic flat concentric Alexander braid closure in XY.
  planar_annulus,
  /// Cromwell planar grid diagram / arc presentation (vertical OVER horizontal).
  arc_grid,
  /// 2D Cromwell arc-grid conformally Mobius-lifted onto S^2.
  arc_sphere,
  /// 2D Cromwell arc-grid isometrically wrapped onto a cylinder.
  arc_cylinder,
  /// Cromwell 3D open-book arc presentation (pages at theta_x, binding along Z).
  arc_book,
};

struct layout_params {
  layout_type type = layout_type::sphere_circle;
  real radius = 1.0;
  real lat_min = -0.45;
  real lat_max = 0.45;
  /// r / offset += radial_gain * planar_z
  real radial_gain = 1.0;
  int n_lat = 256;
  real subdiv_safety = 1.0;
  int max_subdiv_iters = 32;

  /// baseball_seam amplitude b in [0, 0.34]
  real seam_amp = 0.25;
  /// saddle / stadium wave harmonic count k
  int wave_lobes = 2;
  /// saddle z-wave amplitude (multiplies radius)
  real wave_amp = 0.35;
  /// torus_sleeve major radius (multiplies radius)
  real torus_major = 0.72;
  /// torus_sleeve minor radius (multiplies radius)
  real torus_minor = 0.34;
  /// torus_sleeve poloidal half-span (radians)
  real torus_poloidal_half = 1.25;
  /// stadium length/width aspect ratio (>= 1)
  real stadium_aspect = 2.0;
  /// optional z-wave amplitude on stadium (multiplies radius)
  real stadium_wave_amp = 0.0;
  /// planar_annulus radial half-width (multiplies radius)
  real annulus_half_width = 0.38;
  /// arc_grid corner chamfer fraction of cell width in [0.05, 0.35]
  real grid_corner_frac = 0.25;
  /// arc_grid optional vertical saddle warp amplitude z += amp * (x^2 - y^2) / R
  real grid_saddle_amp = 0.0;
  /// arc_sphere 2D grid half-width multiplier on radius before Mobius sphere lift
  real arc_sphere_scale = 1.35;
  /// arc_cylinder 2D grid half-width multiplier on radius before cylindrical wrap
  real arc_cylinder_scale = 1.20;
  /// arc_cylinder half-angle fraction of pi (theta_max = frac * pi)
  real arc_cylinder_wrap_frac = 0.65;
  /// arc_book inner cylinder radius (multiplies radius)
  real book_inner_radius = 0.22;
  /// arc_book outer page bow amplitude (multiplies radius)
  real book_arc_radius = 0.85;
  /// arc_book total Z binding height (multiplies radius)
  real book_height = 1.6;

  static layout_params from_sphere(const sphere_params &sp) {
    layout_params lp;
    lp.type = layout_type::sphere_circle;
    lp.radius = sp.radius;
    lp.lat_min = sp.lat_min;
    lp.lat_max = sp.lat_max;
    lp.radial_gain = sp.radial_gain;
    lp.n_lat = sp.n_lat;
    lp.subdiv_safety = sp.subdiv_safety;
    lp.max_subdiv_iters = sp.max_subdiv_iters;
    return lp;
  }
};

inline bool is_braid_chart_layout(layout_type type) {
  switch (type) {
  case layout_type::sphere_circle:
  case layout_type::baseball_seam:
  case layout_type::saddle:
  case layout_type::torus_sleeve:
  case layout_type::stadium:
  case layout_type::planar_annulus:
    return true;
  case layout_type::arc_grid:
  case layout_type::arc_sphere:
  case layout_type::arc_cylinder:
  case layout_type::arc_book:
    return false;
  }
  return false;
}

inline bool layout_uses_mobius_seam(layout_type type, int half_twists) {
  return is_braid_chart_layout(type) && ((half_twists & 1) != 0);
}

namespace layout_detail {

inline real wrap_x_toward(real x, real toward, real period) {
  while (x - toward > 0.5 * period) {
    x -= period;
  }
  while (toward - x > 0.5 * period) {
    x += period;
  }
  return x;
}

inline real mod_period(real x, real period) {
  real y = std::fmod(x, period);
  if (y < 0.0) {
    y += period;
  }
  return y;
}

inline vec3 unwrap_periodic(const vec3 &a, const vec3 &b, real period,
                            bool mobius_seam = false, real y_mid = real(0)) {
  if (!(period > real(0))) {
    return b;
  }
  vec3 out = b;
  int wraps = 0;
  while (out[0] - a[0] > real(0.5) * period) {
    out[0] -= period;
    ++wraps;
  }
  while (a[0] - out[0] > real(0.5) * period) {
    out[0] += period;
    ++wraps;
  }
  if (mobius_seam && (wraps & 1) != 0) {
    out[1] = real(2) * y_mid - out[1];
    out[2] = -out[2];
  }
  return out;
}

inline vec3 midpoint_periodic(const vec3 &a, const vec3 &b, real period,
                              bool mobius_seam = false, real y_mid = real(0)) {
  const vec3 bu = unwrap_periodic(a, b, period, mobius_seam, y_mid);
  vec3 m = real(0.5) * (a + bu);
  if (period > real(0)) {
    int wraps = 0;
    while (m[0] < real(0)) {
      m[0] += period;
      ++wraps;
    }
    while (m[0] >= period) {
      m[0] -= period;
      ++wraps;
    }
    if (mobius_seam && (wraps & 1) != 0) {
      m[1] = real(2) * y_mid - m[1];
      m[2] = -m[2];
    }
  }
  return m;
}

inline real edge_length(const vec3 &a, const vec3 &b, real period,
                        bool mobius_seam = false, real y_mid = real(0)) {
  if (period > real(0)) {
    return (unwrap_periodic(a, b, period, mobius_seam, y_mid) - a).norm();
  }
  return (b - a).norm();
}

inline asawa::rod::CornerId insert_vert(asawa::rod::rod &R, const vec3 &p) {
  const asawa::rod::CornerId id = R.insert_edge();
  R.x()[id] = p;
  return id;
}

inline real safe_sinc(real x) {
  if (std::abs(x) < real(1e-5)) {
    const real x2 = x * x;
    return real(1) - x2 / real(6) + (x2 * x2) / real(120);
  }
  return std::sin(x) / x;
}

/// Exact 1-parameter conformal Mobius / inverse-stereographic lift from a
/// planar point (x0, y0) in XY (with out-of-plane offset z_off) onto the
/// sphere family passing through the circle r = R at z = 0.
/// At tau = 0: (x0, y0, z_off). At tau = 1: sphere + radial normal offset.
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

/// Isometric constant-curvature cylindrical wrap of planar (x0, y0, z_off)
/// around the Y axis with zero Z-centroid drift across [-theta_max, theta_max].
inline vec3 cylinder_wrap_xy(real x0, real y0, real z_off, real R_cyl,
                             real theta_max, real tau) {
  const real u = x0 / std::max(R_cyl, real(1e-12));
  const real tu = tau * u;
  const real tth = tau * theta_max;
  real z_base = real(0);
  if (std::abs(tau) < real(1e-4)) {
    const real u2 = u * u;
    const real th2 = theta_max * theta_max;
    const real c1 = th2 / real(6) - u2 / real(2);
    const real c3 = (u2 * u2) / real(24) - (th2 * th2) / real(120);
    z_base = R_cyl * tau * (c1 + tau * tau * c3);
  } else {
    z_base = R_cyl * (std::cos(tu) - safe_sinc(tth)) / tau;
  }
  return vec3(R_cyl * u * safe_sinc(tu) + z_off * std::sin(tu), y0,
              z_base + z_off * std::cos(tu));
}

inline real arc_cylinder_radius(const std::vector<vec3> &pts_2d,
                                const layout_params &layout,
                                real &theta_max_out) {
  constexpr real pi = static_cast<real>(M_PI);
  theta_max_out =
      std::clamp(layout.arc_cylinder_wrap_frac, real(0.1), real(0.9)) * pi;
  real max_x = real(0);
  for (const vec3 &q : pts_2d) {
    max_x = std::max(max_x, std::abs(q[0]));
  }
  max_x = std::max(max_x, real(1e-4) * layout.radius);
  return max_x / theta_max_out;
}

} // namespace layout_detail

/// Split edges longer than max_len. period > 0 unwraps x on wrap edges.
/// When mobius_seam is true, crossing the x-seam reflects y across y_mid and flips z.
inline void subdivide_rod_to_length(asawa::rod::rod &R, real max_len,
                                    real period = 0.0, int max_iters = 24,
                                    bool mobius_seam = false,
                                    real y_mid = 0.0) {
  if (max_len <= 0.0) {
    return;
  }
  for (int iter = 0; iter < max_iters; ++iter) {
    std::vector<asawa::rod::CornerId> to_split;
    for (size_t i = 0; i < R.corner_count(); ++i) {
      const auto ci = asawa::rod::corner_id(static_cast<int>(i));
      const auto cj = R.next(ci);
      if (cj < asawa::rod::corner_id(0)) {
        continue;
      }
      const real len = layout_detail::edge_length(
          R.x()[i], R.x()[static_cast<size_t>(cj)], period, mobius_seam, y_mid);
      if (len > max_len) {
        to_split.push_back(ci);
      }
    }
    if (to_split.empty()) {
      break;
    }
    for (asawa::rod::CornerId c0 : to_split) {
      const asawa::rod::CornerId c1 = R.next(c0);
      if (c1 < asawa::rod::corner_id(0)) {
        continue;
      }
      const vec3 &a = R.x()[static_cast<size_t>(c0)];
      const vec3 &b = R.x()[static_cast<size_t>(c1)];
      const vec3 mid = (period > 0.0)
                           ? layout_detail::midpoint_periodic(a, b, period,
                                                              mobius_seam, y_mid)
                           : vec3(0.5 * (a + b));
      const asawa::rod::CornerId cnew = layout_detail::insert_vert(R, mid);
      R.link(c0, cnew);
      R.link(cnew, c1);
    }
  }
  R._init_params();
}

/// Chart: x -> lon [0,2pi), y -> lat [lat_min, lat_max], z -> radial offset.
inline void project_rod_to_sphere(asawa::rod::rod &R,
                                  const sphere_params &sp, real x_period,
                                  real y_min, real y_max) {
  const real dy = std::max(y_max - y_min, real(1e-12));
  const real dlat = sp.lat_max - sp.lat_min;
  for (vec3 &q : R.x()) {
    real x = q[0];
    if (x_period > 0.0) {
      x = std::fmod(x, x_period);
      if (x < 0.0) {
        x += x_period;
      }
    }
    const real lon =
        (x_period > 0.0) ? (real(2) * real(M_PI) * (x / x_period)) : 0.0;
    const real lat = sp.lat_min + dlat * ((q[1] - y_min) / dy);
    const real r = sp.radius + sp.radial_gain * q[2];
    const real cl = std::cos(lat);
    q = vec3(r * cl * std::cos(lon), r * cl * std::sin(lon), r * std::sin(lat));
  }
  R._init_params();
}

/// Closed braid on a sphere: build in braid space -> subdivide -> project.
/// Target chart edge: (N_crossing * dx) / n_lat / subdiv_safety.
inline asawa::rod::rod::ptr
to_sphere_rod(const braid &b,
              planar_params planar = {},
              const sphere_params &sphere = {}) {
  validate_braid(b);
  const int n = b.strands;
  const int L = braid_n_columns(b);
  if (L < 1) {
    throw std::runtime_error("to_sphere_rod: empty word");
  }
  if (sphere.n_lat < 1) {
    throw std::runtime_error("to_sphere_rod: n_lat must be >= 1");
  }

  planar.close = true;
  planar.center = false;
  if (planar.dx <= 0.0) {
    planar.dx = 1.0;
  }
  if (planar.dy <= 0.0) {
    planar.dy = planar.dx;
  }

  asawa::rod::rod::ptr R = to_planar_rod(b, planar);

  const real x_period = planar.dx * real(L);
  const real y_min = 0.0;
  const real y_max = planar.dy * real(std::max(n - 1, 0));
  const real safety = std::max(sphere.subdiv_safety, real(1e-6));
  const real max_len =
      std::max(x_period / real(sphere.n_lat) / safety, real(1e-6));

  subdivide_rod_to_length(*R, max_len, x_period, sphere.max_subdiv_iters);
  project_rod_to_sphere(*R, sphere, x_period, y_min, y_max);
  return R;
}

inline asawa::rod::rod::ptr
load_sphere_rod(const std::string &knot_name,
                const planar_params &planar = {},
                const sphere_params &sphere = {}) {
  return to_sphere_rod(load_braid(knot_name), planar, sphere);
}

/// Evaluate a zero-twist ambient-isotopy homotopy from `sphere_circle` (alpha = 0)
/// to the configured target layout (alpha = 1).
/// Inputs:
///   u     in [-pi, pi] (lon = u + pi in [0, 2*pi])
///   v     in [-1, 1]   (normalized transverse strand coordinate)
///   z_off = radial_gain * planar_z
inline vec3 eval_layout_homotopy(real u, real v, real z_off,
                                 const layout_params &layout,
                                 real alpha,
                                 int half_twists = 0) {
  constexpr real pi = static_cast<real>(M_PI);
  alpha = std::clamp(alpha, real(0), real(1));
  const real R = layout.radius;
  const real lon = u + pi;
  const real lat =
      layout.lat_min +
      real(0.5) * (v + real(1)) * (layout.lat_max - layout.lat_min);

  const real cl = std::cos(lat);
  const vec3 p_sphere((R + z_off) * cl * std::cos(lon),
                      (R + z_off) * cl * std::sin(lon),
                      (R + z_off) * std::sin(lat));

  const int k_tw = is_braid_chart_layout(layout.type) ? half_twists : 0;
  const real psi = alpha * real(0.5) * static_cast<real>(k_tw) * u;
  const real c_psi = std::cos(psi);
  const real s_psi = std::sin(psi);
  const real lat_half = real(0.5) * (layout.lat_max - layout.lat_min);

  if (alpha <= real(0) ||
      (layout.type == layout_type::sphere_circle && k_tw == 0)) {
    return p_sphere;
  }

  switch (layout.type) {
  case layout_type::sphere_circle: {
    // Twisted equatorial ribbon on S^2 (exact match to p_sphere when k_tw == 0).
    const real w = R * lat_half;
    const real r_rad = R + z_off * c_psi - (w * v) * s_psi;
    const real z_val = (w * v) * c_psi + z_off * s_psi;
    return vec3(r_rad * std::cos(lon), r_rad * std::sin(lon), z_val);
  }

  case layout_type::baseball_seam: {
    const real b = alpha * std::clamp(layout.seam_amp, real(0), real(0.34));
    if (b < real(1e-12)) {
      if (k_tw == 0) {
        return p_sphere;
      }
      const real w = R * lat_half;
      const real r_rad = R + z_off * c_psi - (w * v) * s_psi;
      const real z_val = (w * v) * c_psi + z_off * s_psi;
      return vec3(r_rad * std::cos(lon), r_rad * std::sin(lon), z_val);
    }
    const real a = real(1) - b;
    const real dot_min =
        std::clamp(real(-1) + real(8) * b - real(8) * b * b, real(-1), real(1));
    const real sep = std::acos(dot_min);
    const real max_abs_lat =
        std::max(std::abs(layout.lat_min), std::abs(layout.lat_max));
    const real lat_scale =
        (max_abs_lat > real(1e-9))
            ? std::min(real(1), real(0.38) * sep / max_abs_lat)
            : real(1);
    const real s = real(2) * std::sqrt(a * b);

    const vec3 gamma(a * std::cos(lon) + b * std::cos(real(3) * lon),
                     a * std::sin(lon) - b * std::sin(real(3) * lon),
                     s * std::sin(real(2) * lon));
    const vec3 dgamma(-a * std::sin(lon) - real(3) * b * std::sin(real(3) * lon),
                      a * std::cos(lon) - real(3) * b * std::cos(real(3) * lon),
                      real(2) * s * std::cos(real(2) * lon));
    const vec3 t_hat = dgamma.normalized();
    const vec3 b_hat = gamma.cross(t_hat).normalized();
    if (k_tw == 0) {
      const real lat_eff = lat * lat_scale;
      const vec3 p_hat =
          std::cos(lat_eff) * gamma + std::sin(lat_eff) * b_hat;
      return (R + z_off) * p_hat;
    }
    const real w = R * lat_half * lat_scale;
    const real b_off = (w * v) * c_psi + z_off * s_psi;
    const real n_off = z_off * c_psi - (w * v) * s_psi;
    return (R + n_off) * gamma + b_off * b_hat;
  }

  case layout_type::saddle: {
    const int k = std::max(layout.wave_lobes, 1);
    const real A = alpha * layout.wave_amp * R;
    if (k_tw == 0) {
      const real c_lat = (real(1) - alpha) * std::cos(lat) + alpha;
      const real r_xy = (R + z_off) * c_lat;
      const real z =
          (real(1) - alpha) * (R + z_off) * std::sin(lat) +
          alpha * (R * lat + A * std::sin(static_cast<real>(k) * lon));
      return vec3(r_xy * std::cos(lon), r_xy * std::sin(lon), z);
    }
    const real w = R * lat_half;
    const real r_rad = R + z_off * c_psi - (w * v) * s_psi;
    const real z_val =
        (w * v) * c_psi + z_off * s_psi + A * std::sin(static_cast<real>(k) * lon);
    return vec3(r_rad * std::cos(lon), r_rad * std::sin(lon), z_val);
  }

  case layout_type::torus_sleeve: {
    const real R_maj_t = std::max(layout.torus_major * R, real(0.1) * R);
    const real r_min_t =
        std::min(layout.torus_minor * R, real(0.82) * R_maj_t);
    const real phi_half_t =
        std::clamp(layout.torus_poloidal_half, real(0.05), real(0.90) * pi);
    const real lat_mid = real(0.5) * (layout.lat_min + layout.lat_max);

    const real R_maj = alpha * R_maj_t;
    const real r_min = (real(1) - alpha) * R + alpha * r_min_t;
    if (k_tw == 0) {
      const real phi = (real(1) - alpha) * (lat_mid + v * lat_half) +
                       alpha * (v * phi_half_t);
      const real r_tube = r_min + z_off;
      const real rho = R_maj + r_tube * std::cos(phi);
      return vec3(rho * std::cos(lon), rho * std::sin(lon),
                  r_tube * std::sin(phi));
    }
    const real w = r_min * std::min(phi_half_t, real(0.85));
    const real r_rad = (R_maj + r_min) + z_off * c_psi - (w * v) * s_psi;
    const real z_val = (w * v) * c_psi + z_off * s_psi;
    return vec3(r_rad * std::cos(lon), r_rad * std::sin(lon), z_val);
  }

  case layout_type::stadium: {
    const real aspect =
        real(1) + alpha * std::max(layout.stadium_aspect - real(1), real(0));
    const real rc = (pi * R) / (real(2) * (aspect - real(1)) + pi);
    const real Ls = real(2) * (aspect - real(1)) * rc;
    const real h = real(0.5) * Ls;
    const real P = real(2) * Ls + real(2) * pi * rc;

    const real lon_w = layout_detail::mod_period(lon, real(2) * pi);
    const real s = P * (lon_w / (real(2) * pi));

    const real s1 = real(0.5) * pi * rc;
    const real s2 = s1 + Ls;
    const real s3 = s2 + pi * rc;
    const real s4 = s3 + Ls;

    real gx = 0, gy = 0, nx = 1, ny = 0;
    if (s <= s1) {
      const real theta = s / rc;
      nx = std::cos(theta);
      ny = std::sin(theta);
      gx = h + rc * nx;
      gy = rc * ny;
    } else if (s <= s2) {
      gx = h - (s - s1);
      gy = rc;
      nx = real(0);
      ny = real(1);
    } else if (s <= s3) {
      const real theta = real(0.5) * pi + (s - s2) / rc;
      nx = std::cos(theta);
      ny = std::sin(theta);
      gx = -h + rc * nx;
      gy = rc * ny;
    } else if (s <= s4) {
      gx = -h + (s - s3);
      gy = -rc;
      nx = real(0);
      ny = real(-1);
    } else {
      const real theta = real(1.5) * pi + (s - s4) / rc;
      nx = std::cos(theta);
      ny = std::sin(theta);
      gx = h + rc * nx;
      gy = rc * ny;
    }

    const int k = std::max(layout.wave_lobes, 1);
    const real z_wave =
        alpha * layout.stadium_wave_amp * R *
        std::sin(static_cast<real>(k) * lon);
    if (k_tw == 0) {
      const real c_lat = (real(1) - alpha) * std::cos(lat) + alpha;
      const real qx = gx * c_lat + z_off * c_lat * nx;
      const real qy = gy * c_lat + z_off * c_lat * ny;
      const real qz = (real(1) - alpha) * (R + z_off) * std::sin(lat) +
                      alpha * (R * lat + z_wave);
      return vec3(qx, qy, qz);
    }
    const real w = R * lat_half;
    const real n_off = z_off * c_psi - (w * v) * s_psi;
    const real z_val = (w * v) * c_psi + z_off * s_psi + z_wave;
    return vec3(gx + n_off * nx, gy + n_off * ny, z_val);
  }

  case layout_type::planar_annulus: {
    const real w =
        std::clamp(layout.annulus_half_width, real(0.05), real(0.80)) * R;
    // At u = 0 (psi = 0), lies flat in XY (v -> radial outward, z_off -> +Z).
    // For k_tw != 0, twists smoothly by k_tw * 180 deg into a 3D Mobius strip!
    const real v_tw = (w * v) * c_psi - z_off * s_psi;
    const real z_tw = (w * v) * s_psi + z_off * c_psi;
    const real r_ann = R + v_tw;
    const vec3 p_ann(r_ann * std::cos(lon), r_ann * std::sin(lon), z_tw);
    if (k_tw != 0 || alpha >= real(1)) {
      return p_ann;
    }
    return (real(1) - alpha) * p_sphere + alpha * p_ann;
  }

  case layout_type::arc_grid:
  case layout_type::arc_sphere:
  case layout_type::arc_cylinder:
  case layout_type::arc_book:
    return p_sphere;
  }
  return p_sphere;
}

namespace layout_detail {

/// Iteratively split any edge whose mapped 3D chord exceeds max_len,
/// inserting the midpoint in unmapped parameter space so wrap & target match.
template <typename MapFn>
inline void subdivide_rod_by_mapped_length(asawa::rod::rod &R, real max_len,
                                           MapFn &&map_fn,
                                           int max_iters = 24) {
  if (!(max_len > real(0))) {
    return;
  }
  for (int iter = 0; iter < max_iters; ++iter) {
    std::vector<asawa::rod::CornerId> to_split;
    for (size_t i = 0; i < R.corner_count(); ++i) {
      const auto ci = asawa::rod::corner_id(static_cast<int>(i));
      const auto cj = R.next(ci);
      if (cj < asawa::rod::corner_id(0)) {
        continue;
      }
      const vec3 pa = map_fn(R.x()[i]);
      const vec3 pb = map_fn(R.x()[static_cast<size_t>(cj)]);
      if ((pb - pa).norm() > max_len) {
        to_split.push_back(ci);
      }
    }
    if (to_split.empty()) {
      break;
    }
    for (asawa::rod::CornerId c0 : to_split) {
      const asawa::rod::CornerId c1 = R.next(c0);
      if (c1 < asawa::rod::corner_id(0)) {
        continue;
      }
      const vec3 &a = R.x()[static_cast<size_t>(c0)];
      const vec3 &b = R.x()[static_cast<size_t>(c1)];
      const vec3 mid = real(0.5) * (a + b);
      const asawa::rod::CornerId cnew = insert_vert(R, mid);
      R.link(c0, cnew);
      R.link(cnew, c1);
    }
  }
  R._init_params();
}

inline asawa::rod::rod::ptr
build_arc_grid_2d_rod(const braid &b,
                      const planar_params &planar,
                      const layout_params &layout,
                      real half_extent,
                      bool apply_saddle,
                      bool do_subdiv = true) {
  const arc_grid_diagram gd = braid_to_arc_grid_diagram(b);
  const int G = gd.size;
  const real z_sep = layout.radial_gain * std::max(planar.eps_z, real(1e-4));
  const real cell =
      std::max(real(2) * half_extent / real(std::max(G - 1, 1)),
               real(2.2) * std::abs(z_sep));
  const real half = real(0.5) * cell * real(G - 1);
  const real cfrac =
      std::clamp(layout.grid_corner_frac, real(0.05), real(0.35));
  const real R_safe = std::max(layout.radius, real(1e-6));

  auto to_xy = [&](const std::pair<int, int> &pt) {
    return vec2(-half + cell * real(pt.first),
                -half + cell * real(pt.second));
  };

  asawa::rod::rod::ptr R = asawa::rod::rod::create();
  auto emit_pt = [&](const vec2 &p2, real z_base) {
    const real z =
        apply_saddle
            ? (z_base +
               layout.grid_saddle_amp * (p2[0] * p2[0] - p2[1] * p2[1]) / R_safe)
            : z_base;
    return insert_vert(*R, vec3(p2[0], p2[1], z));
  };

  for (const auto &loop : gd.loops) {
    const size_t m = loop.size();
    if (m < 4) {
      continue;
    }
    std::vector<asawa::rod::CornerId> cids;
    cids.reserve(m * 3u);
    for (size_t i = 0; i < m; ++i) {
      const auto &p_prev_g = loop[(i + m - 1u) % m];
      const auto &p_curr_g = loop[i];
      const auto &p_next_g = loop[(i + 1u) % m];

      const bool is_in_vert = (p_prev_g.first == p_curr_g.first);
      const real z_in = is_in_vert ? z_sep : -z_sep;
      const real z_out = -z_in;

      const vec2 c = to_xy(p_curr_g);
      const vec2 v_in = c - to_xy(p_prev_g);
      const vec2 v_out = to_xy(p_next_g) - c;
      const real len_in = v_in.norm();
      const real len_out = v_out.norm();
      const vec2 dir_in =
          (len_in > real(1e-12)) ? (v_in / len_in) : vec2(1, 0);
      const vec2 dir_out =
          (len_out > real(1e-12)) ? (v_out / len_out) : vec2(0, 1);

      const real d_in = std::min(cfrac * cell, real(0.35) * len_in);
      const real d_out = std::min(cfrac * cell, real(0.35) * len_out);

      const vec2 p_before = c - d_in * dir_in;
      const vec2 p_after = c + d_out * dir_out;
      for (int k = 0; k <= 2; ++k) {
        const real t = real(k) / real(2);
        const real omt = real(1) - t;
        const vec2 p2 =
            (omt * omt) * p_before + (real(2) * omt * t) * c + (t * t) * p_after;
        const real s = t * t * (real(3) - real(2) * t);
        const real z = (real(1) - s) * z_in + s * z_out;
        cids.push_back(emit_pt(p2, z));
      }
    }
    for (size_t i = 0; i < cids.size(); ++i) {
      R->link(cids[i], cids[(i + 1u) % cids.size()]);
    }
  }

  if (do_subdiv) {
    const real safety = std::max(layout.subdiv_safety, real(1e-6));
    const real max_len = std::max(
        (real(2) * static_cast<real>(M_PI) * layout.radius) /
            real(std::max(layout.n_lat, 1)) / safety,
        real(1e-6));
    subdivide_rod_to_length(*R, max_len, real(0), layout.max_subdiv_iters);
  }
  R->_init_params();
  return R;
}

inline asawa::rod::rod::ptr
build_arc_grid_rod(const braid &b,
                   const planar_params &planar,
                   const layout_params &layout) {
  return build_arc_grid_2d_rod(b, planar, layout, layout.radius, true);
}

inline asawa::rod::rod::ptr
build_arc_sphere_2d_rod(const braid &b,
                         const planar_params &planar,
                         const layout_params &layout) {
  asawa::rod::rod::ptr R = build_arc_grid_2d_rod(
      b, planar, layout, layout.arc_sphere_scale * layout.radius, false, false);
  const real safety = std::max(layout.subdiv_safety, real(1e-6));
  const real max_len = std::max(
      (real(2) * static_cast<real>(M_PI) * layout.radius) /
          real(std::max(layout.n_lat, 1)) / safety,
      real(1e-6));
  subdivide_rod_by_mapped_length(
      *R, max_len,
      [&](const vec3 &q) {
        return mobius_lift_xy(q[0], q[1], q[2], layout.radius, real(1));
      },
      layout.max_subdiv_iters);
  return R;
}

inline asawa::rod::rod::ptr
build_arc_sphere_rod(const braid &b,
                     const planar_params &planar,
                     const layout_params &layout) {
  asawa::rod::rod::ptr R = build_arc_sphere_2d_rod(b, planar, layout);
  for (vec3 &q : R->x()) {
    q = mobius_lift_xy(q[0], q[1], q[2], layout.radius, real(1));
  }
  R->_init_params();
  return R;
}

inline asawa::rod::rod::ptr
build_arc_cylinder_rod(const braid &b,
                       const planar_params &planar,
                       const layout_params &layout) {
  asawa::rod::rod::ptr R = build_arc_grid_2d_rod(
      b, planar, layout, layout.arc_cylinder_scale * layout.radius, false);
  real theta_max = real(0);
  const real R_cyl = arc_cylinder_radius(R->x(), layout, theta_max);
  for (vec3 &q : R->x()) {
    q = cylinder_wrap_xy(q[0], q[1], q[2], R_cyl, theta_max, real(1));
  }
  R->_init_params();
  return R;
}

inline asawa::rod::rod::ptr
build_arc_book_rod(const braid &b, const layout_params &layout) {
  constexpr real pi = static_cast<real>(M_PI);
  const arc_grid_diagram gd = braid_to_arc_grid_diagram(b);
  const int G = gd.size;
  const real r_in =
      std::max(layout.book_inner_radius * layout.radius, real(0.05) * layout.radius);
  const real r_arc_max =
      std::max(layout.book_arc_radius * layout.radius, real(0.1) * layout.radius);
  const real H_z =
      std::max(layout.book_height * layout.radius, real(0.2) * layout.radius);
  const real safety = std::max(layout.subdiv_safety, real(1e-6));
  const real target_edge = std::max(
      (real(2) * pi * layout.radius) / real(std::max(layout.n_lat, 1)) / safety,
      real(1e-6));

  auto theta = [&](int gx) {
    return real(2) * pi * (real(gx) + real(0.5)) / real(G);
  };
  auto Z_row = [&](int gy) {
    return H_z * (real(gy) / real(std::max(G - 1, 1)) - real(0.5));
  };

  asawa::rod::rod::ptr R = asawa::rod::rod::create();
  for (const auto &loop : gd.loops) {
    const size_t m = loop.size();
    if (m < 4) {
      continue;
    }
    std::vector<asawa::rod::CornerId> cids;
    for (size_t i = 0; i < m; ++i) {
      const auto &p0 = loop[i];
      const auto &p1 = loop[(i + 1u) % m];
      if (p0.second == p1.second) {
        // Horizontal arc along the inner cylinder r = r_in at height Z(gy0).
        const real th0 = theta(p0.first);
        const real th1 = theta(p1.first);
        const real z0 = Z_row(p0.second);
        const int steps = std::max(
            2, static_cast<int>(
                   std::ceil(std::abs(th1 - th0) * r_in / target_edge)));
        for (int s = 0; s < steps; ++s) {
          const real t = real(s) / real(steps);
          const real th = (real(1) - t) * th0 + t * th1;
          cids.push_back(insert_vert(
              *R, vec3(r_in * std::cos(th), r_in * std::sin(th), z0)));
        }
      } else {
        // Vertical arc bowing outward into page plane theta(gx0).
        const real th = theta(p0.first);
        const real cth = std::cos(th);
        const real sth = std::sin(th);
        const real z0 = Z_row(p0.second);
        const real z1 = Z_row(p1.second);
        const real span_frac =
            real(std::abs(p1.second - p0.second)) / real(std::max(G - 1, 1));
        const real r_bow =
            r_arc_max * (real(0.35) + real(0.65) * span_frac);
        const real arc_len = std::hypot(std::abs(z1 - z0), real(2) * r_bow);
        const int steps = std::max(
            4, static_cast<int>(std::ceil(arc_len / target_edge)));
        for (int s = 0; s < steps; ++s) {
          const real t = real(s) / real(steps);
          const real r = r_in + r_bow * std::sin(pi * t);
          const real z = (real(1) - t) * z0 + t * z1;
          cids.push_back(insert_vert(
              *R, vec3(r * cth, r * sth, z)));
        }
      }
    }
    for (size_t i = 0; i < cids.size(); ++i) {
      R->link(cids[i], cids[(i + 1u) % cids.size()]);
    }
  }

  subdivide_rod_to_length(*R, target_edge, real(0), layout.max_subdiv_iters);
  R->_init_params();
  return R;
}

} // namespace layout_detail

inline vec3 eval_layout_point(real u, real v, real z_off,
                              const layout_params &layout,
                              int half_twists = 0) {
  return eval_layout_homotopy(u, v, z_off, layout, real(1), half_twists);
}

inline void project_rod_to_layout(asawa::rod::rod &R,
                                  const layout_params &layout,
                                  real x_period, real y_min, real y_max,
                                  int half_twists = 0) {
  constexpr real pi = static_cast<real>(M_PI);
  const real dy = y_max - y_min;
  for (vec3 &q : R.x()) {
    real x = q[0];
    if (x_period > real(0)) {
      x = layout_detail::mod_period(x, x_period);
    }
    const real u =
        (x_period > real(0)) ? (real(2) * pi * (x / x_period) - pi) : real(0);
    const real v =
        (dy > real(1e-12))
            ? (real(2) * ((q[1] - y_min) / dy) - real(1))
            : real(0);
    const real z_off = layout.radial_gain * q[2];
    q = eval_layout_point(u, v, z_off, layout, half_twists);
  }
  R._init_params();
}

inline asawa::rod::rod::ptr
to_layout_rod(const braid &b,
              planar_params planar = {},
              const layout_params &layout = {},
              int half_twists = 0) {
  validate_braid(b);
  const int n = b.strands;
  const int L = braid_n_columns(b);
  if (L < 1) {
    throw std::runtime_error("to_layout_rod: empty word");
  }
  if (layout.n_lat < 1) {
    throw std::runtime_error("to_layout_rod: n_lat must be >= 1");
  }

  if (layout.type == layout_type::arc_grid) {
    return layout_detail::build_arc_grid_rod(b, planar, layout);
  }
  if (layout.type == layout_type::arc_sphere) {
    return layout_detail::build_arc_sphere_rod(b, planar, layout);
  }
  if (layout.type == layout_type::arc_cylinder) {
    return layout_detail::build_arc_cylinder_rod(b, planar, layout);
  }
  if (layout.type == layout_type::arc_book) {
    return layout_detail::build_arc_book_rod(b, layout);
  }

  const bool mobius_seam = layout_uses_mobius_seam(layout.type, half_twists);
  planar.close = true;
  planar.mobius_close = mobius_seam;
  planar.center = false;
  if (planar.dx <= real(0)) {
    planar.dx = real(1);
  }
  if (planar.dy <= real(0)) {
    planar.dy = planar.dx;
  }

  asawa::rod::rod::ptr R = to_planar_rod(b, planar);

  const real x_period = planar.dx * real(L);
  const real y_min = real(0);
  const real y_max = planar.dy * real(std::max(n - 1, 0));
  const real safety = std::max(layout.subdiv_safety, real(1e-6));
  const real max_len =
      std::max(x_period / real(layout.n_lat) / safety, real(1e-6));

  subdivide_rod_to_length(*R, max_len, x_period, layout.max_subdiv_iters,
                          mobius_seam, real(0.5) * (y_min + y_max));
  project_rod_to_layout(*R, layout, x_period, y_min, y_max, half_twists);
  return R;
}

inline asawa::rod::rod::ptr
load_layout_rod(const std::string &knot_name,
                const planar_params &planar = {},
                const layout_params &layout = {}) {
  return to_layout_rod(load_braid(knot_name), planar, layout);
}

} // namespace windychien
} // namespace gaudi

#endif
