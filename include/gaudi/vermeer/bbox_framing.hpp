#pragma once

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "gaudi/common.h"
#include "gaudi/vermeer/scene_frame.hpp"
#include "gaudi/vermeer/scene_obb.hpp"
#include "gaudi/vermeer/view_framing_math.hpp"
#include "lewitt/camera.hpp"

namespace gaudi {
namespace vermeer {

struct bbox_framing_config {
  bool auto_fit = true;
  /// Capture cadence and min-jerk tween length (sim seconds @ 30fps frames).
  float period_s = 8.0f;
  float fov_y = lewitt::camera::k_fov_y;
  /// Inertia below this is ignored; above treats coast as user control.
  float coast_velocity = 2.0e-4f;
  /// max/min OBB extent. Near 1 => ball-like; skip angle-only retarget.
  float anisotropy_min = 1.35f;
  /// Legacy alignment threshold (kept for config compatibility).
  float keep_alignment = 0.82f;
  /// Require target viewpoint score >= live score + this to orbit-retarget.
  float min_score_improvement = 0.08f;
  /// Live vs expected-tween divergence => treat as user intervene (scroll, etc.).
  float pose_intervene_eps = 0.06f;

  /// Viewpoint selection method and logger bbox accumulation mode.
  view_selection_mode view_mode = view_selection_mode::perceptual_sphere;
  logger_bbox_mode logger_mode = logger_bbox_mode::decaying;

  /// Target fraction of limiting viewport dimension (0.72 => ~14% margin/side).
  float fill_ratio = 0.72f;
  /// Canonical elevation preference and safe bounds (degrees above XY plane).
  float preferred_elevation_deg = 28.0f;
  float elevation_sigma_deg = 20.0f;
  float min_elevation_deg = -10.0f;
  float max_elevation_deg = 58.0f;

  /// Running logger bbox decaying envelope time constants (sim seconds).
  float logger_decay_tau_s = 6.0f;
  float logger_empty_hold_s = 2.0f;

  /// Framing violation thresholds (pull back / recenter without orbiting).
  float retarget_max_fill = 0.90f;
  float retarget_min_fill = 0.35f;
  float retarget_center_offset = 0.28f;
  /// Snap camera on the very first valid frame so frame 0 starts cleanly framed.
  bool snap_initial = true;

  /// Perceptual candidate-sphere score weights.
  float w_area = 0.35f;
  float w_depth = 0.20f;
  float w_elevation = 0.25f;
  float w_aspect = 0.10f;
  float w_continuity = 0.10f;
};

inline view_framing_params to_view_framing_params(const bbox_framing_config &c) {
  return view_framing_params{
      .view_mode = c.view_mode,
      .logger_mode = c.logger_mode,
      .fill_ratio = c.fill_ratio,
      .preferred_elevation_deg = c.preferred_elevation_deg,
      .elevation_sigma_deg = c.elevation_sigma_deg,
      .min_elevation_deg = c.min_elevation_deg,
      .max_elevation_deg = c.max_elevation_deg,
      .logger_decay_tau_s = c.logger_decay_tau_s,
      .logger_empty_hold_s = c.logger_empty_hold_s,
      .anisotropy_min = c.anisotropy_min,
      .keep_alignment = c.keep_alignment,
      .min_score_improvement = c.min_score_improvement,
      .retarget_max_fill = c.retarget_max_fill,
      .retarget_min_fill = c.retarget_min_fill,
      .retarget_center_offset = c.retarget_center_offset,
      .snap_initial = c.snap_initial,
      .w_area = c.w_area,
      .w_depth = c.w_depth,
      .w_elevation = c.w_elevation,
      .w_aspect = c.w_aspect,
      .w_continuity = c.w_continuity,
  };
}

struct framing_pose {
  glm::vec3 look_at{0.0f};
  glm::quat rotation{1, 0, 0, 0}; // R * (0,0,1) = look_at -> eye
  float distance = 1.0f;
};

inline glm::vec3 to_glm(const vec3 &v) {
  return glm::vec3(static_cast<float>(v.x()), static_cast<float>(v.y()),
                   static_cast<float>(v.z()));
}

inline vec3 to_eigen(const glm::vec3 &v) {
  return vec3(static_cast<real>(v.x), static_cast<real>(v.y),
              static_cast<real>(v.z));
}

inline glm::quat rotation_look_offset(const glm::vec3 &offset_dir,
                                      const glm::vec3 &world_up = glm::vec3(0, 0, 1)) {
  glm::vec3 f = glm::normalize(offset_dir);
  glm::vec3 r = glm::cross(world_up, f);
  if (glm::dot(r, r) < 1.0e-10f)
    r = glm::cross(glm::vec3(0, 1, 0), f);
  r = glm::normalize(r);
  glm::vec3 u = glm::normalize(glm::cross(f, r));
  return glm::normalize(glm::quat_cast(glm::mat3(r, u, f)));
}

inline framing_pose pose_from_camera(const lewitt::camera &cam) {
  framing_pose p;
  p.look_at = cam.look_at();
  p.rotation = rotation_look_offset(cam.offset_direction());
  p.distance = cam.distance();
  return p;
}

inline framing_pose target_pose_from_scene(
    const oriented_bbox &obb, const std::vector<vec3> &primary_pts,
    const geometry_logger::logger_bbox &logger_box, float aspect, float fov_y,
    const framing_pose &current, const bbox_framing_config &cfg) {
  const view_framing_params params = to_view_framing_params(cfg);
  const glm::vec3 cur_off_glm =
      glm::normalize(current.rotation * glm::vec3(0, 0, 1));
  const vec3 cur_off = to_eigen(cur_off_glm);

  const vec3 view_dir =
      select_view_direction(obb, static_cast<real>(aspect), cur_off, params);

  framing_pose t;
  t.look_at = to_glm(obb.center);
  t.rotation = rotation_look_offset(to_glm(view_dir));
  t.distance = static_cast<float>(compute_fit_distance(
      obb.center, view_dir, primary_pts, logger_box, obb.sphere_radius,
      static_cast<real>(aspect), static_cast<real>(fov_y),
      static_cast<real>(cfg.fill_ratio)));
  t.distance = std::max(t.distance, 0.05f);
  return t;
}

inline framing_pose target_pose_from_obb(const oriented_bbox &obb, float aspect,
                                         float fov_y,
                                         const framing_pose &current,
                                         const bbox_framing_config &cfg = {}) {
  const auto c = obb.corners();
  std::vector<vec3> pts(c.begin(), c.end());
  return target_pose_from_scene(obb, pts, geometry_logger::logger_bbox{}, aspect,
                                fov_y, current, cfg);
}

inline void apply_pose_to_camera(lewitt::camera &cam, const framing_pose &p) {
  const glm::vec3 off = glm::normalize(p.rotation * glm::vec3(0, 0, 1));
  const lewitt::vec2 angles = lewitt::camera::angles_from_offset_dir(
      lewitt::vec3(off.x, off.y, off.z));
  cam.set_framing(lewitt::vec3(p.look_at.x, p.look_at.y, p.look_at.z), angles,
                  -std::log(std::max(p.distance, 1.0e-4f)));
}

// Keep quaternion sign nearest previous pose (without flipping view across hemisphere).
inline void enforce_pose_continuity(framing_pose &pose, const framing_pose &prev) {
  if (glm::dot(pose.rotation, prev.rotation) < 0.0f)
    pose.rotation = -pose.rotation;
}

// Classic min-jerk ease on [0,1]: zero vel/accel at ends.
inline float min_jerk_ease(float s) {
  s = glm::clamp(s, 0.0f, 1.0f);
  const float s2 = s * s;
  const float s3 = s2 * s;
  const float s4 = s3 * s;
  const float s5 = s4 * s;
  return 10.0f * s3 - 15.0f * s4 + 6.0f * s5;
}

inline framing_pose lerp_pose(const framing_pose &a, const framing_pose &b,
                              float u) {
  u = glm::clamp(u, 0.0f, 1.0f);
  framing_pose p;
  p.look_at = glm::mix(a.look_at, b.look_at, u);
  glm::quat qb = b.rotation;
  if (glm::dot(a.rotation, qb) < 0.0f)
    qb = -qb;
  p.rotation = glm::normalize(glm::slerp(a.rotation, qb, u));
  const float la = std::log(std::max(a.distance, 1.0e-4f));
  const float lb = std::log(std::max(b.distance, 1.0e-4f));
  p.distance = std::exp(glm::mix(la, lb, u));
  return p;
}

inline float obb_anisotropy(const oriented_bbox &obb) {
  const real emin = std::max(obb.extents.minCoeff(), real(1.0e-8));
  return static_cast<float>(obb.extents.maxCoeff() / emin);
}

inline float pose_divergence(const framing_pose &a, const framing_pose &b) {
  const float scale = std::max(a.distance, 1.0e-3f);
  const float d_look = glm::length(a.look_at - b.look_at) / scale;
  const float d_rot = 1.0f - std::abs(glm::dot(a.rotation, b.rotation));
  const float d_dist = std::abs(std::log(std::max(a.distance, 1.0e-4f)) -
                                std::log(std::max(b.distance, 1.0e-4f)));
  return d_look + d_rot + d_dist;
}

// Capture -> capture canonical framing targets with min-jerk eased interpolation.
// Tracks a running geometry_logger bbox (decaying envelope or monotonic high-water),
// evaluates either perceptual candidate-sphere or constrained 3/4 PCA view selection,
// and fits exact perspective distance so neither mesh nor logged overlays clip.
// User orbit/pan/coast/scroll marks interrupt; on release, ease from the live pose
// only when framing is clipped/drifted or a substantially better angle exists.
class bbox_framing_controller {
public:
  explicit bbox_framing_controller(bbox_framing_config cfg = {}) : _cfg(cfg) {
    if (_cfg.period_s < 1.0e-3f)
      _cfg.period_s = 1.0e-3f;
  }

  bool manual() const { return _manual; }
  void toggle_manual() { _manual = !_manual; }

  view_selection_mode view_mode() const { return _cfg.view_mode; }
  logger_bbox_mode logger_mode() const { return _cfg.logger_mode; }

  void cycle_view_mode() {
    _cfg.view_mode =
        (_cfg.view_mode == view_selection_mode::perceptual_sphere)
            ? view_selection_mode::pca_three_quarter
            : view_selection_mode::perceptual_sphere;
    _force_retarget = true;
    std::cout << "[framing] view_mode = "
              << (_cfg.view_mode == view_selection_mode::perceptual_sphere
                      ? "perceptual_sphere"
                      : "pca_three_quarter")
              << std::endl;
  }

  void toggle_logger_bbox_mode() {
    _cfg.logger_mode =
        (_cfg.logger_mode == logger_bbox_mode::decaying)
            ? logger_bbox_mode::monotonic
            : logger_bbox_mode::decaying;
    _force_retarget = true;
    std::cout << "[framing] logger_bbox_mode = "
              << (_cfg.logger_mode == logger_bbox_mode::decaying ? "decaying"
                                                                 : "monotonic")
              << std::endl;
  }

  void reset_logger_tally() { _logger_tracker.reset(); }

  // Call once per new SceneFrame. sim_time_s = captured_frame / 30 (nominal 30fps).
  void on_capture(lewitt::camera &cam, const SceneFrame &frame,
                  float sim_time_s) {
    // Always keep the running logger bbox tally current, even during user drag
    // or manual mode, so re-enabling auto-fit immediately sees accurate bounds.
    const geometry_logger::logger_bbox active_logger_box =
        _logger_tracker.update(frame.logger_bbox, frame.logger_running_bbox,
                               sim_time_s, _cfg.logger_mode,
                               _cfg.logger_decay_tau_s,
                               _cfg.logger_empty_hold_s);

    if (!_cfg.auto_fit || _manual)
      return;

    const float vel = glm::length(cam._drag_state.velocity);
    const bool user_control = cam._drag_state.active || cam._pan_state.active ||
                              vel > _cfg.coast_velocity;
    if (user_control) {
      _interrupted = true;
      return;
    }

    const framing_pose live = pose_from_camera(cam);

    // Scroll / external nudge mid-tween: stop fighting the user.
    if (_initialized && !_holding) {
      const float s_chk =
          glm::clamp((sim_time_s - _segment_t0) / _cfg.period_s, 0.0f, 1.0f);
      const framing_pose expected =
          lerp_pose(_from, _to, min_jerk_ease(s_chk));
      if (pose_divergence(live, expected) > _cfg.pose_intervene_eps)
        _interrupted = true;
    }

    const bool resume = _interrupted;
    _interrupted = false;

    const bool force = _force_retarget;
    _force_retarget = false;

    const bool due =
        !_initialized || (sim_time_s - _segment_t0 >= _cfg.period_s);
    // Periodic quick framing check while holding so sudden scene growth or new
    // logger geometry doesn't wait a full period_s clipped off-screen.
    const bool clip_check_due =
        _initialized && _holding && (sim_time_s - _last_clip_check_t >= 0.5f);

    if (due || resume || force || clip_check_due) {
      std::vector<vec3> primary_pts;
      const oriented_bbox obb = oriented_bbox_from_scene(
          frame.shell, frame.rod, frame.rod_polyline, active_logger_box,
          &primary_pts);
      if (!obb.ok)
        return;

      const float aspect = cam.aspect();
      const view_framing_params params = to_view_framing_params(_cfg);
      const glm::vec3 live_off_glm =
          glm::normalize(live.rotation * glm::vec3(0, 0, 1));
      const vec3 live_off = to_eigen(live_off_glm);

      if (clip_check_due && !due && !resume && !force) {
        _last_clip_check_t = sim_time_s;
        const live_framing_metrics m = evaluate_live_framing(
            to_eigen(live.look_at), live_off, static_cast<real>(live.distance),
            obb.center, primary_pts, active_logger_box,
            static_cast<real>(aspect), static_cast<real>(_cfg.fov_y));
        const bool urgent_clip =
            m.any_behind_camera ||
            m.max_ndc > static_cast<real>(_cfg.retarget_max_fill) + real(0.05);
        if (!urgent_clip)
          return;
      }
      _last_clip_check_t = sim_time_s;

      framing_pose full_target = target_pose_from_scene(
          obb, primary_pts, active_logger_box, aspect, _cfg.fov_y, live, _cfg);
      enforce_pose_continuity(full_target, live);

      if (!_initialized) {
        _from = live;
        _to = full_target;
        _segment_t0 = sim_time_s;
        _initialized = true;
        if (_cfg.snap_initial) {
          apply_pose_to_camera(cam, full_target);
          _from = full_target;
          _holding = true;
          return;
        }
        _holding = false;
      } else if (force) {
        _from = live;
        _to = full_target;
        _holding = false;
        _segment_t0 = sim_time_s;
      } else {
        const vec3 target_off = to_eigen(
            glm::normalize(full_target.rotation * glm::vec3(0, 0, 1)));
        const retarget_action action = decide_retarget(
            to_eigen(live.look_at), live_off, static_cast<real>(live.distance),
            target_off, obb, primary_pts, active_logger_box,
            static_cast<real>(aspect), static_cast<real>(_cfg.fov_y), params);

        _from = live;
        _segment_t0 = sim_time_s;
        if (action == retarget_action::retarget_full) {
          _to = full_target;
          _holding = false;
        } else if (action == retarget_action::reframe_only) {
          framing_pose reframed = live;
          reframed.look_at = to_glm(obb.center);
          reframed.distance = std::max(
              0.05f,
              static_cast<float>(compute_fit_distance(
                  obb.center, live_off, primary_pts, active_logger_box,
                  obb.sphere_radius, static_cast<real>(aspect),
                  static_cast<real>(_cfg.fov_y),
                  static_cast<real>(_cfg.fill_ratio))));
          _to = reframed;
          _holding = false;
        } else {
          _to = live;
          _holding = true;
        }
      }
    }

    if (!_initialized || _holding)
      return;

    const float s =
        glm::clamp((sim_time_s - _segment_t0) / _cfg.period_s, 0.0f, 1.0f);
    apply_pose_to_camera(cam, lerp_pose(_from, _to, min_jerk_ease(s)));
  }

private:
  bbox_framing_config _cfg;
  logger_bbox_tracker _logger_tracker;
  bool _manual = false;
  bool _initialized = false;
  bool _interrupted = false;
  bool _holding = false; // live view accepted; wait until retarget is worth it
  bool _force_retarget = false;
  float _segment_t0 = 0.0f;
  float _last_clip_check_t = -1.0f;
  framing_pose _from;
  framing_pose _to;
};

} // namespace vermeer
} // namespace gaudi
