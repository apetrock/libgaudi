#pragma once

#include <cstdlib>

#include "gaudi/vermeer/view_framing_math.hpp"
#include "lewitt/pipeline_graph.hpp"

namespace gaudi {
namespace vermeer {

using render_graph_type = lewitt::render_graph_type;
using ffmpeg_record_config = lewitt::ffmpeg_record_config;

struct vermeer_config {
  render_graph_type renderer_type = render_graph_type::ssao_deferred;
  ffmpeg_record_config record{};

  // Auto canonical camera framing (opt-out with hotkey C; V cycles view mode;
  // B toggles decaying vs monotonic geometry_logger bbox tally).
  bool fit_bbox_auto = true;
  float fit_period_s = 8.0f; // longer tween (~240 frames @ 30fps sim)
  // Retarget hysteresis (see bbox_framing_config).
  float fit_anisotropy_min = 1.35f;
  float fit_keep_alignment = 0.82f;
  float fit_min_score_improvement = 0.08f;

  // Viewpoint selection & running geometry_logger bbox options.
  view_selection_mode fit_view_mode = view_selection_mode::perceptual_sphere;
  logger_bbox_mode fit_logger_bbox_mode = logger_bbox_mode::decaying;
  float fit_fill_ratio = 0.72f;
  float fit_preferred_elevation_deg = 28.0f;
  float fit_elevation_sigma_deg = 20.0f;
  float fit_min_elevation_deg = -10.0f;
  float fit_max_elevation_deg = 58.0f;
  float fit_logger_decay_tau_s = 6.0f;
  float fit_logger_empty_hold_s = 2.0f;
  float fit_retarget_max_fill = 0.90f;
  float fit_retarget_min_fill = 0.35f;
  float fit_retarget_center_offset = 0.28f;
  bool fit_snap_initial = true;
  float fit_w_area = 0.35f;
  float fit_w_depth = 0.20f;
  float fit_w_elevation = 0.25f;
  float fit_w_aspect = 0.10f;
  float fit_w_continuity = 0.10f;
};

inline void apply_record_env(vermeer_config &config) {
  if (std::getenv("VERMEER_RECORD")) {
    config.record.enabled = true;
  }
  if (const char *path = std::getenv("VERMEER_RECORD_PATH")) {
    config.record.output_path = path;
  }
}

} // namespace vermeer
} // namespace gaudi
