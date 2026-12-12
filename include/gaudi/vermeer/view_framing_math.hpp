#pragma once

// Headless-testable viewpoint selection, exact perspective frustum fitting,
// and running geometry-logger bounding box envelope math (Eigen-only).

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

#include "gaudi/common.h"
#include "gaudi/geometry_logger.hpp"
#include "gaudi/vermeer/scene_obb.hpp"

namespace gaudi {
namespace vermeer {

enum class view_selection_mode {
  perceptual_sphere, // Secord/Blanz-inspired candidate-sphere scorer
  pca_three_quarter, // Constrained 3/4 oblique PCA heuristic
};

enum class logger_bbox_mode {
  decaying,  // Fast expand, slow exponential shrink
  monotonic, // Session-wide high-water mark (cleared on demo reset)
};

struct view_framing_params {
  view_selection_mode view_mode = view_selection_mode::perceptual_sphere;
  logger_bbox_mode logger_mode = logger_bbox_mode::decaying;

  /// Target fraction of the limiting viewport dimension (0.72 => ~14% margin/side).
  float fill_ratio = 0.72f;
  /// Canonical elevation above XY plane (Z-up) and Gaussian spread (degrees).
  float preferred_elevation_deg = 28.0f;
  float elevation_sigma_deg = 20.0f;
  /// Hard elevation window (degrees) — prevents looking straight down or under floor.
  float min_elevation_deg = -10.0f;
  float max_elevation_deg = 58.0f;

  /// Decaying logger bbox envelope time constants (sim seconds).
  float logger_decay_tau_s = 6.0f;
  float logger_empty_hold_s = 2.0f;

  /// Retarget triggers for orientation & framing.
  float anisotropy_min = 1.35f;
  float keep_alignment = 0.82f;
  float min_score_improvement = 0.08f;
  float retarget_max_fill = 0.90f;
  float retarget_min_fill = 0.35f;
  float retarget_center_offset = 0.28f;
  bool snap_initial = true;

  /// Perceptual candidate-sphere score weights.
  float w_area = 0.35f;
  float w_depth = 0.20f;
  float w_elevation = 0.25f;
  float w_aspect = 0.10f;
  float w_continuity = 0.10f;
};

struct camera_basis {
  vec3 right = vec3(1.0, 0.0, 0.0);
  vec3 up = vec3(0.0, 1.0, 0.0);
  vec3 offset = vec3(0.0, 0.0, 1.0); // look_at -> eye
};

inline real deg_to_rad(real deg) {
  return deg * static_cast<real>(M_PI) / real(180.0);
}

inline real rad_to_deg(real rad) {
  return rad * real(180.0) / static_cast<real>(M_PI);
}

inline real elevation_rad(const vec3 &dir) {
  const real len = dir.norm();
  if (len < real(1.0e-12))
    return real(0.0);
  return std::asin(std::clamp(dir.z() / len, real(-1.0), real(1.0)));
}

inline camera_basis camera_basis_from_offset(
    const vec3 &offset_dir, const vec3 &world_up = vec3(0.0, 0.0, 1.0)) {
  camera_basis b;
  const real len = offset_dir.norm();
  b.offset = (len > real(1.0e-12)) ? (offset_dir / len) : vec3(0.0, 0.0, 1.0);
  vec3 r = world_up.cross(b.offset);
  if (r.squaredNorm() < real(1.0e-10))
    r = vec3(0.0, 1.0, 0.0).cross(b.offset);
  b.right = r.normalized();
  b.up = b.offset.cross(b.right).normalized();
  return b;
}

inline vec3 clamp_direction_elevation(const vec3 &dir, const vec3 &fallback_dir,
                                      real min_el_rad, real max_el_rad) {
  vec3 d = dir;
  if (d.squaredNorm() < real(1.0e-12))
    d = fallback_dir;
  if (d.squaredNorm() < real(1.0e-12))
    d = vec3(1.0, 1.0, 0.5);
  d.normalize();

  const real el = std::asin(std::clamp(d.z(), real(-1.0), real(1.0)));
  const real clamped_el = std::clamp(el, min_el_rad, max_el_rad);

  vec2 horiz(d.x(), d.y());
  real hlen = horiz.norm();
  if (hlen < real(1.0e-6)) {
    horiz = vec2(fallback_dir.x(), fallback_dir.y());
    hlen = horiz.norm();
  }
  if (hlen < real(1.0e-6)) {
    horiz = vec2(std::cos(real(0.8)), std::sin(real(0.8)));
    hlen = real(1.0);
  }
  horiz /= hlen;
  const real c = std::cos(clamped_el);
  const real s = std::sin(clamped_el);
  return vec3(c * horiz.x(), c * horiz.y(), s).normalized();
}

/// Running geometry-logger bbox tracker supporting both decaying envelope and
/// monotonic session high-water modes. Always maintains both so toggling mode
/// at runtime is instantaneous and clean.
class logger_bbox_tracker {
public:
  void reset() {
    _envelope.reset();
    _monotonic.reset();
    _last_time_s = 0.0f;
    _last_seen_s = 0.0f;
    _has_time = false;
  }

  geometry_logger::logger_bbox
  update(const geometry_logger::logger_bbox &frame_box,
         const geometry_logger::logger_bbox &running_box, float sim_time_s,
         logger_bbox_mode mode, float decay_tau_s, float empty_hold_s) {
    // Update monotonic high-water mark.
    if (running_box.valid)
      _monotonic.merge(running_box);
    if (frame_box.valid)
      _monotonic.merge(frame_box);

    // Update decaying envelope: instant expand, slow exponential shrink.
    const float dt =
        _has_time ? std::max(0.0f, sim_time_s - _last_time_s) : 0.0f;
    _last_time_s = sim_time_s;
    _has_time = true;

    if (frame_box.valid) {
      _last_seen_s = sim_time_s;
      if (!_envelope.valid) {
        _envelope = frame_box;
      } else {
        const real alpha =
            (decay_tau_s > 1.0e-4f && dt > 0.0f)
                ? static_cast<real>(1.0f - std::exp(-dt / decay_tau_s))
                : real(0.0);
        for (int k = 0; k < 3; ++k) {
          if (frame_box.min[k] <= _envelope.min[k])
            _envelope.min[k] = frame_box.min[k];
          else
            _envelope.min[k] += alpha * (frame_box.min[k] - _envelope.min[k]);

          if (frame_box.max[k] >= _envelope.max[k])
            _envelope.max[k] = frame_box.max[k];
          else
            _envelope.max[k] += alpha * (frame_box.max[k] - _envelope.max[k]);
        }
      }
    } else if (_envelope.valid) {
      const float unseen = sim_time_s - _last_seen_s;
      if (unseen > empty_hold_s + std::max(decay_tau_s, 0.0f)) {
        _envelope.reset();
      }
    }

    if (mode == logger_bbox_mode::monotonic) {
      return _monotonic.valid ? _monotonic : _envelope;
    }
    return _envelope;
  }

  const geometry_logger::logger_bbox &decaying_bbox() const {
    return _envelope;
  }
  const geometry_logger::logger_bbox &monotonic_bbox() const {
    return _monotonic;
  }

private:
  geometry_logger::logger_bbox _envelope;
  geometry_logger::logger_bbox _monotonic;
  float _last_time_s = 0.0f;
  float _last_seen_s = 0.0f;
  bool _has_time = false;
};

/// Perceptual viewpoint quality score in [0, ~1] (penalized outside elevation window).
inline real score_view_direction(const vec3 &dir, const oriented_bbox &obb,
                                 real aspect, const vec3 &cur_dir,
                                 const view_framing_params &params,
                                 bool include_continuity = true) {
  const camera_basis b = camera_basis_from_offset(dir);
  const vec3 &v = b.offset;
  const vec3 &r = b.right;
  const vec3 &u = b.up;

  const vec3 e = obb.extents;
  const vec3 a0 = obb.axes.col(0);
  const vec3 a1 = obb.axes.col(1);
  const vec3 a2 = obb.axes.col(2);

  const real w = e[0] * std::abs(r.dot(a0)) + e[1] * std::abs(r.dot(a1)) +
                 e[2] * std::abs(r.dot(a2));
  const real h = e[0] * std::abs(u.dot(a0)) + e[1] * std::abs(u.dot(a1)) +
                 e[2] * std::abs(u.dot(a2));
  const real depth = e[0] * std::abs(v.dot(a0)) + e[1] * std::abs(v.dot(a1)) +
                     e[2] * std::abs(v.dot(a2));

  // 1. Projected visible area (exact OBB projected area + covariance RMS area).
  const real c0 = std::abs(v.dot(a0));
  const real c1 = std::abs(v.dot(a1));
  const real c2 = std::abs(v.dot(a2));
  const real f0 = e[1] * e[2];
  const real f1 = e[0] * e[2];
  const real f2 = e[0] * e[1];
  const real a_box = f0 * c0 + f1 * c1 + f2 * c2;
  const real a_box_max = std::sqrt(f0 * f0 + f1 * f1 + f2 * f2);
  real s_area_box = real(1.0);
  if (a_box_max > real(1.0e-12) * std::max(e[2] * e[2], real(1.0e-12))) {
    s_area_box = std::clamp(a_box / a_box_max, real(0.0), real(1.0));
  } else if (e[2] > real(1.0e-12)) {
    // 1D rod-like geometry: maximize projected length perpendicular to view.
    s_area_box = std::sqrt(std::max(real(0.0), real(1.0) - c2 * c2));
  }

  real s_area = s_area_box;
  const real tr_c = obb.covariance.trace();
  if (tr_c > real(1.0e-12)) {
    const real s_rr = std::max(real(0.0), r.dot(obb.covariance * r));
    const real s_uu = std::max(real(0.0), u.dot(obb.covariance * u));
    const real s_ru = r.dot(obb.covariance * u);
    const real det2 = std::max(real(0.0), s_rr * s_uu - s_ru * s_ru);
    const real eig1 = std::max(real(0.0), a1.dot(obb.covariance * a1));
    const real eig2 = std::max(real(0.0), a2.dot(obb.covariance * a2));
    const real denom = std::sqrt(eig1 * eig2);
    if (denom > real(1.0e-12) * tr_c) {
      const real s_area_cov =
          std::clamp(std::sqrt(det2) / denom, real(0.0), real(1.0));
      s_area = real(0.5) * s_area_box + real(0.5) * s_area_cov;
    }
  }

  // 2. 3D depth richness (penalizes pure flat top-down and pure end-on views).
  const real d_max = std::max(e.norm(), real(1.0e-8));
  const real rho = std::clamp(depth / d_max, real(0.0), real(1.0));
  constexpr real k_depth_peak = real(0.55);
  constexpr real k_depth_sigma = real(0.28);
  const real d_err = (rho - k_depth_peak) / k_depth_sigma;
  const real s_depth = std::exp(real(-0.5) * d_err * d_err);

  // 3. Canonical elevation prior (Secord 2011 / Blanz 1999).
  const real el = elevation_rad(v);
  const real el_pref = deg_to_rad(static_cast<real>(params.preferred_elevation_deg));
  const real el_sig =
      std::max(deg_to_rad(static_cast<real>(params.elevation_sigma_deg)), real(1.0e-3));
  const real el_err = (el - el_pref) / el_sig;
  const real s_elev = std::exp(real(-0.5) * el_err * el_err);

  // 4. Viewport aspect-ratio match (align wide dimension with horizontal screen).
  const real safe_aspect = std::clamp(aspect, real(0.2), real(5.0));
  const real proj_aspect = std::clamp(w / std::max(h, real(1.0e-6)), real(0.1), real(10.0));
  const real log_ar = std::log(proj_aspect / safe_aspect);
  const real s_aspect = std::exp(real(-0.5) * (log_ar / real(0.65)) * (log_ar / real(0.65)));

  // 5. Smoothness / symmetry tie-breaker toward current camera direction.
  real s_cont = real(0.5);
  if (include_continuity && cur_dir.squaredNorm() > real(1.0e-12)) {
    s_cont = real(0.5) * (real(1.0) + v.dot(cur_dir.normalized()));
  }

  const real w_c = include_continuity ? static_cast<real>(params.w_continuity) : real(0.0);
  const real w_sum = std::max(
      static_cast<real>(params.w_area + params.w_depth + params.w_elevation +
                        params.w_aspect) + w_c,
      real(1.0e-6));

  real score =
      (static_cast<real>(params.w_area) * s_area +
       static_cast<real>(params.w_depth) * s_depth +
       static_cast<real>(params.w_elevation) * s_elev +
       static_cast<real>(params.w_aspect) * s_aspect +
       w_c * s_cont) / w_sum;

  // Hard penalty outside the allowed elevation band so zenith / floor-under
  // views are always rejected.
  const real el_min = deg_to_rad(static_cast<real>(params.min_elevation_deg));
  const real el_max = deg_to_rad(static_cast<real>(params.max_elevation_deg));
  if (el < el_min) {
    score -= real(0.5) + real(2.0) * (el_min - el);
  } else if (el > el_max) {
    score -= real(0.5) + real(2.0) * (el - el_max);
  }
  return score;
}

/// Constrained 3/4 oblique PCA heuristic: tilts off the thin PCA normal into
/// a canonical 3/4 perspective and clamps elevation within [min_el, max_el].
inline vec3 select_view_pca_three_quarter(const oriented_bbox &obb,
                                          const vec3 &cur_dir,
                                          const view_framing_params &params) {
  const real el_min = deg_to_rad(static_cast<real>(params.min_elevation_deg));
  const real el_max = deg_to_rad(static_cast<real>(params.max_elevation_deg));
  const vec3 safe_cur =
      (cur_dir.squaredNorm() > real(1.0e-12)) ? cur_dir.normalized()
                                              : vec3(0.6, 0.6, 0.5).normalized();

  vec3 a0 = obb.axes.col(0).normalized();
  vec3 a1 = obb.axes.col(1).normalized();
  vec3 a2 = obb.axes.col(2).normalized();

  // Prefer looking from above when the thin axis is roughly vertical.
  if (std::abs(a0.z()) > real(0.5)) {
    if (a0.z() < real(0.0))
      a0 = -a0;
  } else if (a0.dot(safe_cur) < real(0.0)) {
    a0 = -a0;
  }
  if (a1.dot(safe_cur) < real(0.0))
    a1 = -a1;
  if (a2.dot(safe_cur) < real(0.0))
    a2 = -a2;

  // Pick the best of the 4 oblique 3/4 quadrant signs around a0 closest to cur_dir
  // while keeping elevation inside bounds (avoids accidentally dipping under floor).
  const std::array<vec3, 4> candidates = {
      (real(0.68) * a0 + real(0.58) * a1 + real(0.45) * a2).normalized(),
      (real(0.68) * a0 + real(0.58) * a1 - real(0.45) * a2).normalized(),
      (real(0.68) * a0 - real(0.58) * a1 + real(0.45) * a2).normalized(),
      (real(0.68) * a0 - real(0.58) * a1 - real(0.45) * a2).normalized(),
  };

  vec3 best = clamp_direction_elevation(candidates[0], safe_cur, el_min, el_max);
  real best_metric = -std::numeric_limits<real>::infinity();
  const real el_pref = deg_to_rad(static_cast<real>(params.preferred_elevation_deg));
  for (const vec3 &raw : candidates) {
    const vec3 c = clamp_direction_elevation(raw, safe_cur, el_min, el_max);
    const real el = elevation_rad(c);
    const real el_penalty = std::abs(el - el_pref);
    const real metric = c.dot(safe_cur) - real(0.4) * el_penalty;
    if (metric > best_metric) {
      best_metric = metric;
      best = c;
    }
  }
  return best;
}

/// Candidate-sphere perceptual viewpoint selector (Fibonacci lattice on the
/// valid elevation band + PCA 3/4 seed + clamped live direction).
inline vec3 select_view_perceptual_sphere(const oriented_bbox &obb, real aspect,
                                          const vec3 &cur_dir,
                                          const view_framing_params &params) {
  const real el_min = deg_to_rad(static_cast<real>(params.min_elevation_deg));
  const real el_max = deg_to_rad(static_cast<real>(params.max_elevation_deg));
  const real z_min = std::sin(el_min);
  const real z_max = std::sin(el_max);
  const vec3 safe_cur =
      (cur_dir.squaredNorm() > real(1.0e-12)) ? cur_dir.normalized()
                                              : vec3(0.6, 0.6, 0.5).normalized();

  constexpr int k_samples = 64;
  constexpr real k_golden_angle = real(2.39996322972865332); // pi * (3 - sqrt(5))

  vec3 best = clamp_direction_elevation(safe_cur, safe_cur, el_min, el_max);
  real best_score =
      score_view_direction(best, obb, aspect, safe_cur, params, true);

  auto try_dir = [&](const vec3 &d) {
    if (d.squaredNorm() < real(1.0e-12))
      return;
    const vec3 dn = d.normalized();
    const real s = score_view_direction(dn, obb, aspect, safe_cur, params, true);
    if (s > best_score) {
      best_score = s;
      best = dn;
    }
  };

  // Seed with constrained PCA 3/4 direction so axis-aligned symmetries are covered.
  try_dir(select_view_pca_three_quarter(obb, safe_cur, params));

  // Fibonacci lattice uniformly covering the allowed elevation band [z_min, z_max].
  for (int i = 0; i < k_samples; ++i) {
    const real t = (static_cast<real>(i) + real(0.5)) / static_cast<real>(k_samples);
    const real z = z_min + t * (z_max - z_min);
    const real r_xy = std::sqrt(std::max(real(0.0), real(1.0) - z * z));
    const real phi = static_cast<real>(i) * k_golden_angle;
    try_dir(vec3(r_xy * std::cos(phi), r_xy * std::sin(phi), z));
  }

  return best;
}

inline vec3 select_view_direction(const oriented_bbox &obb, real aspect,
                                  const vec3 &cur_dir,
                                  const view_framing_params &params) {
  if (params.view_mode == view_selection_mode::pca_three_quarter) {
    return select_view_pca_three_quarter(obb, cur_dir, params);
  }
  return select_view_perceptual_sphere(obb, aspect, cur_dir, params);
}

/// Exact perspective frustum containment distance so every primary vertex and
/// every corner of `extra_bbox` stays within `fill_ratio` of both screen axes.
inline real compute_fit_distance(const vec3 &look_at, const vec3 &offset_dir,
                                 const std::vector<vec3> &primary_pts,
                                 const geometry_logger::logger_bbox &extra_bbox,
                                 real fallback_radius, real aspect, real fov_y,
                                 real fill_ratio) {
  const camera_basis b = camera_basis_from_offset(offset_dir);
  const real fill = std::clamp(fill_ratio, real(0.2), real(0.98));
  const real half_fov_y = real(0.5) * std::clamp(fov_y, real(0.05), real(2.8));
  const real tan_y = std::tan(half_fov_y);
  const real tan_x = tan_y * std::max(aspect, real(0.1));
  const real eff_tan_y = std::max(fill * tan_y, real(1.0e-4));
  const real eff_tan_x = std::max(fill * tan_x, real(1.0e-4));
  const real near_pad = std::max(real(0.05), real(0.05) * fallback_radius);

  real d = real(0.05);
  bool any = false;
  auto consider = [&](const vec3 &p) {
    if (!is_finite_vec3(p))
      return;
    any = true;
    const vec3 q = p - look_at;
    const real x = std::abs(q.dot(b.right));
    const real y = std::abs(q.dot(b.up));
    const real z = q.dot(b.offset); // positive toward eye
    d = std::max(d, z + x / eff_tan_x);
    d = std::max(d, z + y / eff_tan_y);
    d = std::max(d, z + near_pad);
  };

  for (const vec3 &p : primary_pts)
    consider(p);
  if (extra_bbox.valid) {
    for (const vec3 &c : extra_bbox.corners())
      consider(c);
  }

  if (!any) {
    // Exact bounding-sphere fallback: r / (fill * sin(min_half_fov)).
    const real half_fov_x = std::atan(tan_x);
    const real sin_min = std::sin(std::min(half_fov_x, half_fov_y));
    d = std::max(d, fallback_radius / std::max(fill * sin_min, real(1.0e-4)));
  }
  return d;
}

struct live_framing_metrics {
  real max_ndc = real(0.0);       // > 1.0 means clipped outside viewport
  real center_ndc = real(0.0);    // screen-space distance of scene center from 0
  real elevation = real(0.0);     // radians
  bool any_behind_camera = false;
};

inline live_framing_metrics evaluate_live_framing(
    const vec3 &live_look_at, const vec3 &live_offset_dir, real live_distance,
    const vec3 &scene_center, const std::vector<vec3> &primary_pts,
    const geometry_logger::logger_bbox &extra_bbox, real aspect, real fov_y) {
  live_framing_metrics m;
  const camera_basis b = camera_basis_from_offset(live_offset_dir);
  m.elevation = elevation_rad(b.offset);

  const real half_fov_y = real(0.5) * std::clamp(fov_y, real(0.05), real(2.8));
  const real tan_y = std::max(std::tan(half_fov_y), real(1.0e-5));
  const real tan_x = std::max(tan_y * std::max(aspect, real(0.1)), real(1.0e-5));
  const vec3 eye = live_look_at + live_distance * b.offset;

  auto project_ndc = [&](const vec3 &p, real &nx, real &ny) -> bool {
    const vec3 rel = p - eye;
    const real depth = -rel.dot(b.offset);
    if (depth <= real(1.0e-3))
      return false;
    nx = std::abs(rel.dot(b.right)) / (depth * tan_x);
    ny = std::abs(rel.dot(b.up)) / (depth * tan_y);
    return true;
  };

  auto check_pt = [&](const vec3 &p) {
    if (!is_finite_vec3(p))
      return;
    real nx = 0.0, ny = 0.0;
    if (!project_ndc(p, nx, ny)) {
      m.any_behind_camera = true;
      m.max_ndc = std::max(m.max_ndc, real(10.0));
      return;
    }
    m.max_ndc = std::max(m.max_ndc, std::max(nx, ny));
  };

  for (const vec3 &p : primary_pts)
    check_pt(p);
  if (extra_bbox.valid) {
    for (const vec3 &c : extra_bbox.corners())
      check_pt(c);
  }

  real cx = 0.0, cy = 0.0;
  if (!project_ndc(scene_center, cx, cy)) {
    m.any_behind_camera = true;
    m.center_ndc = real(10.0);
  } else {
    m.center_ndc = std::sqrt(cx * cx + cy * cy);
  }
  return m;
}

enum class retarget_action {
  hold,           // Keep live view
  reframe_only,   // Keep live view angle; smoothly adjust distance & look_at
  retarget_full,  // Smoothly transition orientation, distance, and look_at
};

inline retarget_action decide_retarget(
    const vec3 &live_look_at, const vec3 &live_offset_dir, real live_distance,
    const vec3 &target_offset_dir, const oriented_bbox &obb,
    const std::vector<vec3> &primary_pts,
    const geometry_logger::logger_bbox &extra_bbox, real aspect, real fov_y,
    const view_framing_params &params) {
  const live_framing_metrics live_m = evaluate_live_framing(
      live_look_at, live_offset_dir, live_distance, obb.center, primary_pts,
      extra_bbox, aspect, fov_y);

  const real el_min = deg_to_rad(static_cast<real>(params.min_elevation_deg));
  const real el_max = deg_to_rad(static_cast<real>(params.max_elevation_deg));
  const bool elev_bad =
      (live_m.elevation < el_min - real(1.0e-3)) ||
      (live_m.elevation > el_max + real(1.0e-3));

  const real emin = std::max(obb.extents.minCoeff(), real(1.0e-8));
  const real aniso = obb.extents.maxCoeff() / emin;

  const real live_score =
      score_view_direction(live_offset_dir, obb, aspect, live_offset_dir, params, false);
  const real target_score =
      score_view_direction(target_offset_dir, obb, aspect, live_offset_dir, params, false);

  const bool orient_better =
      elev_bad ||
      (aniso >= static_cast<real>(params.anisotropy_min) &&
       target_score >= live_score + static_cast<real>(params.min_score_improvement));

  if (orient_better)
    return retarget_action::retarget_full;

  const bool framing_bad =
      live_m.any_behind_camera ||
      live_m.max_ndc > static_cast<real>(params.retarget_max_fill) ||
      live_m.max_ndc < static_cast<real>(params.retarget_min_fill) ||
      live_m.center_ndc > static_cast<real>(params.retarget_center_offset);

  if (framing_bad)
    return retarget_action::reframe_only;

  return retarget_action::hold;
}

} // namespace vermeer
} // namespace gaudi
