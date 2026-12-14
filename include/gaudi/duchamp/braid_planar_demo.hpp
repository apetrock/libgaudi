#ifndef GAUDI_DUCHAMP_BRAID_PLANAR_DEMO_HPP
#define GAUDI_DUCHAMP_BRAID_PLANAR_DEMO_HPP

#include <algorithm>
#include <iostream>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "gaudi/albers/knot_lightfield_mc.hpp"
#include "gaudi/asawa/rod/dynamic.hpp"
#include "gaudi/asawa/rod/rod.hpp"
#include "gaudi/common.h"
#include "gaudi/duchamp/demo_log.hpp"
#include "gaudi/duchamp/demo_snapshots.hpp"
#include "gaudi/duchamp/demo_trait.hpp"
#include "gaudi/duchamp/modules/ccd_step.hpp"
#include "gaudi/duchamp/modules/rod_edge_ccd.hpp"
#include "gaudi/duchamp/modules/rod_forces.hpp"
#include "gaudi/duchamp/modules/tp_energies.hpp"
#include "gaudi/duchamp/modules/tp_line_search.hpp"
#include "gaudi/hepworth/block/solver_composition.hpp"
#include "gaudi/hepworth/blocks/rod_position_block.hpp"
#include "gaudi/hepworth/blocks/rod_quaternion_block.hpp"
#include "gaudi/hepworth/blocks/rod_velocity_block.hpp"
#include "gaudi/hepworth/constraints/bundles.hpp"
#include "gaudi/hepworth/nodes/solver_builder.hpp"
#include "gaudi/windychien/knot_config.hpp"

namespace gaudi {
namespace duchamp {

struct braid_floor_grid_config {
  bool enable = true;
  real scale = 1.45;       ///< circular grid radius relative to initial 3D braid XY radius
  real spacing = 0.25;     ///< grid spacing in world units
  real line_width = 0.008; ///< ribbon width for floor grid lines
  real alpha = 0.34;       ///< peak alpha at grid center
  vec3 color = vec3(0.65, 0.72, 0.80);
};

struct braid_remesh_config {
  real target_len = 0.0;    ///< >0: explicit remesh target edge length _Cc (decoupled from rod_radius); <=0: target_scale * init lavg
  real target_scale = 2.0;  ///< multiplier on initial rod lavg when target_len <= 0
  real split_ratio = 2.0;   ///< split threshold _Cs = split_ratio * _Cc
  real bridge_ratio = 0.25; ///< bridge threshold _Cm = bridge_ratio * _Cc
};

inline const albers::dupin_local_fit_config k_braid_base_local_fit{
    .shape = albers::dupin_local_fit_shape::torus,        // quadric, torus, lie_dipole
    .coverage = albers::dupin_local_coverage::ellipsoid,  // along_strand, ball, ellipsoid
    .kernel = {.type = numeric::radial_kernel::gaussian,
               .sigma_frac = 0.80,
               .power = 2.0},
    .seg_reach = 32.0,     // >0: reach in l_ref (ref_seg_len or loop-avg); <=0: strand_arc_frac*r_rms
    .ref_seg_len = 0.0,    // auto-populated from remesher _Cc in demo ctor
    .strand_arc_frac = 3.5,
    .min_seg_scale = 8.0,  // lower reach floor in l_ref
    .max_comp_frac = 0.45, // upper reach cap fraction of loop perimeter
    .max_samples = 64,
    .grad_smooth_w = 0.80,
    .shape_smooth_w = 0.80,
    .ball =
        {
            .radius_mode = albers::dupin_ball_radius_mode::global_curv, // fixed_seg, nonlocal_dist, global_curv
            .radius_scale = 2.2,     // multiplier on R_glob (or d_nonlocal) for radial R_perp
            .axial_aspect = 2.5,     // ellipsoid R_parallel / R_perp along smoothed spine axis (1.0 = isotropic ball)
            .spine_smooth_segs = 10.0,
            .linking_w = 0.0,        // >0: soft Gauss-linking weight |(T_i×T_j)·d̂| favoring co-braided strands
        },
    .quadric =
        {
            .fit_spatial = true,
            .fit_darboux_strip = true,
            .strand_half_hops = 0,
            .strip_loc_frac = 0.18,
            .strip_wide_frac = 0.80,
        },
    .torus =
        {
            .max_iters = 8,
            .tangent_w = 0.5,
            .irls_huber_frac = 0.35,
            .min_poloidal_rad = 1.2,    // along_strand guard: min unwrapped poloidal winding (rad)
            .min_poloidal_spread = 0.18, // ball/ellipsoid guard: min circular spread 1 - |mean(e^{iθ})|
            .min_spine_r_ratio = 0.5,
            .max_aspect_kr = 0.85,
            .min_r_seg_scale = 1.0,
            .max_rel_rms = 0.24,
            .multi_scale = true,
            .quadric_fallback = false,
        },
    .lie_dipole =
        {
            .p = 3.5,
            .skip_hops = 4,
            .eps_frac = 0.25,
            .min_coherence = 0.15,
            .bh_eps = 0.25,
        },
};

namespace braid_color_detail {

inline vec3 hsv_to_rgb(real h, real s, real v) {
  h = h - std::floor(h);
  const real h6 = real(6) * h;
  const int sec = static_cast<int>(std::floor(h6)) % 6;
  const real f = h6 - std::floor(h6);
  const real p = v * (real(1) - s);
  const real q = v * (real(1) - s * f);
  const real t = v * (real(1) - s * (real(1) - f));
  switch (sec) {
  case 0:
    return vec3(v, t, p);
  case 1:
    return vec3(q, v, p);
  case 2:
    return vec3(p, v, t);
  case 3:
    return vec3(p, q, v);
  case 4:
    return vec3(t, p, v);
  default:
    return vec3(v, p, q);
  }
}

inline vec3 loop_color(size_t idx, const std::vector<vec3> &palette,
                       const vec3 &fallback) {
  if (idx < palette.size()) {
    return palette[idx];
  }
  if (palette.empty() && idx == 0) {
    return fallback;
  }
  // Golden-angle HSV sequence for additional link components beyond palette.
  const real h = std::fmod(real(0.08) + real(idx) * real(0.6180339887498949),
                           real(1));
  const real s = (idx % 2 == 0) ? real(0.78) : real(0.64);
  const real v = (idx % 3 == 0) ? real(0.94) : real(0.84);
  return hsv_to_rgb(h, s, v);
}

inline std::vector<vec3> assign_loop_colors(const asawa::rod::rod &rod,
                                            const std::vector<vec3> &palette,
                                            const vec3 &fallback) {
  const size_t n = rod.corner_count();
  std::vector<vec3> cols(n, fallback);
  if (n == 0) {
    return cols;
  }
  std::vector<uint8_t> visited(n, 0);
  size_t comp_idx = 0;
  for (size_t start = 0; start < n; ++start) {
    if (visited[start]) {
      continue;
    }
    const auto c_start = asawa::rod::corner_id(static_cast<int>(start));
    if (rod.next(c_start) < asawa::rod::corner_id(0) &&
        rod.prev(c_start) < asawa::rod::corner_id(0)) {
      visited[start] = 1;
      continue;
    }
    // Rewind to open chain head if the component is open.
    int head = static_cast<int>(start);
    for (size_t step = 0; step < n; ++step) {
      const int p = static_cast<int>(rod.prev(asawa::rod::corner_id(head)));
      if (p < 0 || static_cast<size_t>(p) >= n ||
          p == static_cast<int>(start)) {
        break;
      }
      head = p;
    }
    const vec3 col = loop_color(comp_idx++, palette, fallback);
    int cur = head;
    for (size_t step = 0; step < n; ++step) {
      if (cur < 0 || static_cast<size_t>(cur) >= n ||
          visited[static_cast<size_t>(cur)]) {
        break;
      }
      visited[static_cast<size_t>(cur)] = 1;
      cols[static_cast<size_t>(cur)] = col;
      cur = static_cast<int>(rod.next(asawa::rod::corner_id(cur)));
    }
  }
  return cols;
}

inline std::vector<vec3> assign_wrap_colors(const asawa::rod::rod &wrap_rod,
                                            const windychien::braid &b,
                                            const std::vector<vec3> &palette,
                                            const vec3 &fallback,
                                            bool mobius_close = false) {
  const size_t n = wrap_rod.corner_count();
  bool has_open_ends = false;
  for (size_t i = 0; i < n; ++i) {
    const auto ci = asawa::rod::corner_id(static_cast<int>(i));
    if (wrap_rod.next(ci) >= asawa::rod::corner_id(0) &&
        wrap_rod.prev(ci) < asawa::rod::corner_id(0)) {
      has_open_ends = true;
      break;
    }
  }
  if (!has_open_ends) {
    return assign_loop_colors(wrap_rod, palette, fallback);
  }

  const std::vector<int> end_rows = windychien::braid_end_rows(b, mobius_close);
  const int ns = b.strands;
  std::vector<size_t> strand_comp(static_cast<size_t>(ns), 0);
  std::vector<uint8_t> seen_s(static_cast<size_t>(ns), 0);
  size_t comp_idx = 0;
  for (int s = 0; s < ns; ++s) {
    if (seen_s[static_cast<size_t>(s)]) {
      continue;
    }
    int cur = s;
    for (int step = 0; step < ns; ++step) {
      if (cur < 0 || cur >= ns || seen_s[static_cast<size_t>(cur)]) {
        break;
      }
      seen_s[static_cast<size_t>(cur)] = 1;
      strand_comp[static_cast<size_t>(cur)] = comp_idx;
      cur = end_rows[static_cast<size_t>(cur)];
    }
    ++comp_idx;
  }

  std::vector<vec3> cols(n, fallback);
  size_t chain_idx = 0;
  for (size_t i = 0; i < n; ++i) {
    const auto ci = asawa::rod::corner_id(static_cast<int>(i));
    if (wrap_rod.next(ci) < asawa::rod::corner_id(0) ||
        wrap_rod.prev(ci) >= asawa::rod::corner_id(0)) {
      continue;
    }
    const size_t cid =
        (chain_idx < strand_comp.size()) ? strand_comp[chain_idx] : chain_idx;
    const vec3 col = loop_color(cid, palette, fallback);
    int cur = static_cast<int>(i);
    for (size_t step = 0; step < n; ++step) {
      if (cur < 0 || static_cast<size_t>(cur) >= n) {
        break;
      }
      cols[static_cast<size_t>(cur)] = col;
      cur = static_cast<int>(wrap_rod.next(asawa::rod::corner_id(cur)));
    }
    ++chain_idx;
  }
  return cols;
}

} // namespace braid_color_detail

struct braid_planar_demo_config {
  windychien::knot_config knot{
      //.spec = {.name = "K11a359"},
      //.spec = {.name = "T15_14"},
      //.spec = {.name = "10_137"},
      //.spec = {.name = "K15a41275"},
      //.spec = {.name = "K11n19"},
      //.spec = {.name = "K11n42"},
      //.spec = {.name = "K11n101"},
      .spec = {.name = "K11n170"},
      //.spec = {.name = "4_1"},
      //.spec = {.name = "10_1"}, // 8-twist knot (n=8 half-twists)
      //.spec = {.name = "bowline_6_3"}, // closed bowline, OVER bottom rim (= 6_3)
      //.spec = {.name = "bowline"}, // closed bowline, through loop UNDER bottom rim (= 8_20)
      //.spec = {.name = "triangles", .strands = 5, .frames = 16},
      //.spec = {.name = "triangles", .strands = 5, .frames = 6},
      
      //.spec = {.name = "random", .strands = 12, .frames = 120},
      //.spec = {.name = "torus", .strands = 5, .frames = 7},
      //.spec = {.name = "rational", .strands = 17, .frames = 2}, // 17/2 (= 10_1)
      //.spec = {.name = "pretzel", .twists = {3, -3, 2}}, // (= 8_20)
      //.spec = {.name = "pretzel", .twists = {4, -6, 7}},
      //.spec = {.name = "pretzel", .twists = {-2, 7, -5, 11}},
      //.spec = {.name = "pretzel", .twists = {-3, -2, 3, 17, 1, -8, -11, -5, -13}},
      //.spec = {.name = "plain_weave", .strands = 10, .frames = 25},
      .layout =
          {
              //.type = windychien::layout_type::arc_sphere,
              //.type = windychien::layout_type::arc_cylinder,
              //.type = windychien::layout_type::arc_grid,
              //.type = windychien::layout_type::arc_book,
              //.type = windychien::layout_type::baseball_seam,
              .type = windychien::layout_type::sphere_circle,
              //.type = windychien::layout_type::saddle,
              //.type = windychien::layout_type::torus_sleeve,
              //.type = windychien::layout_type::stadium,
              //.type = windychien::layout_type::planar_annulus,
              .n_lat = 256,
          },
      .wrap =
          {
              .frames = 120,
              .hold_start_frames = 15,
              .hold_end_frames = 10,
              .style = windychien::wrap_style::strip_then_mobius,
              .ease = windychien::wrap_ease::min_jerk,
              .half_twists = 1,
              .show_lightfield_during_wrap = false,
              .lightfield_fade_frames = 24,
          },
  };
  vec3 rod_color = vec3(0.95, 0.55, 0.15);
  std::vector<vec3> rod_colors = {
      vec3(0.95, 0.55, 0.15), // warm orange
      vec3(0.22, 0.72, 0.92), // cyan-blue
      vec3(0.90, 0.30, 0.52), // magenta-rose
      vec3(0.45, 0.85, 0.38), // lime-green
      vec3(0.88, 0.78, 0.22), // gold
      vec3(0.66, 0.44, 0.95), // violet
  };
  vec3 planar_color = vec3(0.35, 0.75, 1.0);
  real rod_radius = 0.015;
  braid_remesh_config remesh{
      .target_len = 0.0,
      .target_scale = 2.0,
      .split_ratio = 2.0,
      .bridge_ratio = 0.25,
  };
  bool show_planar_graph = false;
  braid_floor_grid_config floor_grid{
      .enable = true,
      .scale = 1.45,
      .spacing = 0.25,
      .line_width = 0.008,
      .alpha = 0.34,
      .color = vec3(0.65, 0.72, 0.80),
  };

  /// Hepworth stretch. 0 while the Sobolev saddle holds edge length.
  real edge_stretch_w = 0.0;
  /// >0: quaternion block + stretch_shear + four-frame straight. 0: edge_stretch only.
  real straight_w = 0.0;
  real smooth_w = 0.0;
  real min_kink_w = 0.0e-3;
  /// Hepworth collision penalty. 0 while exact swept edge-edge CCD + Sobolev contact nullspace handles contact.
  real collision_w = 0.0;
  real dt = 0.5;
  real damping = 0.05;
  int iterations = 20;

  tangent_point_solver_config tp{
      //.type = {tangent_point_type::sobolev}, // Paper TP baseline (A/B compare)
      //.type = {tangent_point_type::cyclide}, // Dual-polarity Lie cyclide + Ribbon Tensor MG
      .type = {tangent_point_type::conformal}, // Unified single-object conformal Lie/quaternion energy + derived Sobolev MG
      //.type = {tangent_point_type::cauchy, tangent_point_type::sobolev},
      //.type = {tangent_point_type::cauchy, tangent_point_type::harmonic},

      .regularized = {.w = 1.0, .l0 = 1.0, .p = 3.0},
      .soft = {.w = 1.0, .p = 6.0, .R_min_frac = 0.1, .tau_frac = 1.0},
      .cauchy = {.w = 1e-6, .l0 = 0.1, .p = 8.0},
      .sobolev = {.w = 1.0,
                  .l0 = 0.001,
                  .p0 = 6.0,
                  .p1 = 1.7,
                  .alpha_B = 1.0,
                  .alpha_0 = 1.0,
                  #if 1
                  .solver = {.type = sobolev_solver::cg,
                             .iter = 12},
                  #else
                  .solver = {.type = sobolev_solver::chebyshev,
                             .iter = 8,
                             .chebyshev_lower = 0.3},
                  #endif
                  .dense_cg_threshold = 32,
                  .num_v_cycles = 4,
                  .max_levels = 12,
                  .bh_eps = 0.25,
                  .cone_eps = 0.25,
                  .coulomb_w = 0.0,
                  .coulomb_p = 3,
                  .vortex_w = 0.0,
                  .vortex_p = 3,
                  .vortex_q = 1},
      .harmonic = {.w = 1.0, .l0 = 0.1, .l1 = 24.0, .p0 = 6.0, .p1 = 2.0},
      .cyclide =
          {
              .w = 1.0,
              .w_bar = 1.0,
              .w_ss = 0.05,
              .p = 3.0,
              .eps = 1e-6,
              .eps_ss = 0.25,
              .skip_adjacent = 1,
              .bh_eps = 0.25,
              .use_dual_binormal = true,
              .kappa_mode = cyclide_kappa_mode::conformal_proj, // zero, conformal_proj, best_fit
              .kappa_max = 25.0,
              .seifert_core_a = 0.08,
              .use_sobolev_mg = true,
              .use_tensor_mg = true,
              .use_derived_sobolev = true, // true: Gauss-Newton E_bar+E_ss pair kernels + Biot-Savart/rot M_edge
              .mg_normal_stiffness = 1.7,
              .mg_shape_stiffness = 0.2,
              .mg_rot_stiffness = 0.15,
              .mg_biotsavart_stiffness = 0.15,
              .mg_cyclide_kernel_w = 0.35,
              .tensor_field_mode = ribbon_field_mode::darboux_biharmonic, // frame_axis, darboux_sheet, darboux_biharmonic (used when use_tensor_mg/use_derived_sobolev = true)
              .field_shepard_p = 3.0,
              .field_core_eps = 0.05,
              .local_fit = extend_config(
                  k_braid_base_local_fit,
                  [](auto &c) {
                    c.seg_reach = 32.0;
                    c.grad_smooth_w = 2.0;
                    c.shape_smooth_w = 2.0;
                  }),
              .probes =
                  {
                      //.farfield_shape = albers::dupin_farfield_shape::auto_fit,
                      .farfield_shape = albers::dupin_farfield_shape::mobius_inversion,
                      //.farfield_shape = albers::dupin_farfield_shape::rolling,
                      .farfield_v = 0.0,      // >0: engage far-field + groove probe closure in physics solve
                      .farfield_r_scale = 1.5,
                      .farfield_slope = 0.35,
                      .farfield_sites = 48,
                      .groove_max_sites = 64,
                      .groove_clear_frac = 0.46,
                      .groove_curv_scale = 0.85,
                      .groove_min_rms_frac = 0.015,
                      .groove_min_seg_scale = 0.6,
                  },
              .willmore =
                  {
                      .decoupled_slope = true,   // Monopole f(x_i)=0 + pure slope dipole ∂_n f=-1: relaxes {f*=0} to "what should be" without position leakage or gradient collapse
                      .curve_compliance = 1.0,   // Position relaxation λ*r_rms on f(x_i)=0 (0=hug curve, 0.5..4.0=relaxed global Dupin/Willmore sheet)
                      .slope_compliance = 0.0,  // Firm normal-slope dipole compliance λ_s/r_rms (keeps ||∇f*|| ~ 1 and tubes alive)
                      .off_curve_scale = 0.35,   // Used only when decoupled_slope=false
                      .hull_compliance = 0.25,   // Soft outer hull compliance when probes.farfield_v>0 or floor active
                      .surf_energy_w = 4000.0,   // Envelope-Theorem pull E_surf=(w/2r_rms^2)Σ w_i f*(x_i)^2 toward relaxed {f*=0}
                      .ball_normal_w = 0.0,      // Gauss-Newton metric term w*||∇f*||^2 (n_e n_e^T) on M_edge
                      .curvature_flow_w = 0.0,   // Tangential Willmore flow w_i ∇_(T,B)(r_rms^2(H^2-K)) along {f*=0}
                      .normal_inflate_w = 0.0 ,   // Outward normal Willmore tube-inflation pressure 2H(H^2-K) fighting collapse
                  },
          },
      .conformal =
          {
              .mode = albers::conformal_energy_mode::custom, // lie_gram_full, lie_gram_k, lie_gram_0, quat_mobius, quat_darboux, custom
              .w = 1.0,
              .p = 3.0,
              .eps = 1e-4,
              .skip_adjacent = 0,
              .bh_eps = 0.25,
              .cone_eps = 0.25,
              .leaf_quad_pts = 2,
              .w_mobius = 1.0,
              .w_tp = 1.0,
              .w_sphere = 0.5,
              .w_plucker = 0.5,
              .w_scale_inv = 0.5,
              .w_elastic = 1.0,
              .use_osculating_kappa = true,
              .use_sobolev_mg = true,
              .use_derived_sobolev = true,
              .mg_normal_stiffness = 1.25,
              .mg_curv_stiffness = 0.1,
              .mg_kernel_w = 1.0,
          },
      .line_search = {.trust_frac_lavg = 1.0,
                      .shrink = 0.5,
                      .max_backtracks = 32,
                      .max_refine = 8,
                      .verbose = true},
      .ccd = {.max_substeps = 32,
              .neighborhood = {.cfl_frac = 1.0,
                               .agg = cfl_agg_mode::hard_min,
                               .gate_frac = 0.1,
                               .use_envelope = true,
                               .chain_skip_hops = 8}},
      .hard_constraints = {
                           //{.type = sobolev_constraint_type::edge_length},
                           //{.type = sobolev_constraint_type::edge_length_sparse},
                           //{.type = sobolev_constraint_type::total_length}, // 1 global sum(l_e)=L_0 row (free intra/inter-loop length flow)
                           //{.type = sobolev_constraint_type::loop_length},  // 1 sum(l_e)=L_{0,k} row per loop (free intra-loop slack flow)
                           //{.type = sobolev_constraint_type::edge_length_sparse},
                           //{.type = sobolev_constraint_type::barycenter_xy},
                           //{.type = sobolev_constraint_type::floor},
                           {.type = sobolev_constraint_type::barycenter},
                           {.type = sobolev_constraint_type::contact, .w = 1.25},
                          },
      // For gravity + floor contact, replace .barycenter with .barycenter_xy
      // (and optionally add .floor for hard unilateral contact):
      // .hard_constraints = {{.type = sobolev_constraint_type::edge_length},
      //                      {.type = sobolev_constraint_type::barycenter_xy},
      //                      {.type = sobolev_constraint_type::floor}},
      .proj_constraints = { //{.type = sobolev_constraint_type::dupin_c2, .w = 0.1},
                            //{.type = sobolev_constraint_type::dupin_c1, .w = 0.1},
                            //{.type = sobolev_constraint_type::c2, .w = 0.1},
                            //{.type = sobolev_constraint_type::c1, .w = 0.1},
                            //{.type = sobolev_constraint_type::c4, .w = 2.0},
                            /*{.type = sobolev_constraint_type::c1, .w = 0.1},
                            {.type = sobolev_constraint_type::elastic, .w = 0.01}*/
                             },
      .constraint_cg = 12,
      // Isotropic gravity + compliant floor contact (disabled by default):
      // .load = {.gravity = 2.0, .floor_enable = true, .floor_auto = true,
      //          .floor_clearance = 0.02, .floor_stiffness = 40.0},
      .load = {.gravity = 0.0,
               .floor_enable = false,
               .floor_auto = false,
               .floor_clearance = 0.02,
               .floor_stiffness = 40.0},
      .optimizer = {.method = numeric::optimizer_method::steepest,
                    .lbfgs_m = 10}};

  bool use_velocity_block = true;
  bool ccd_enable = true;
  bool ccd_verbose = true;
  bool show_tp_gradients = false;
  int poly_substeps = 4; ///< >1: Catmull-Rom display sub-frames per physics solve (1-frame lag, scalar-field blended)

  albers::knot_lightfield_mc_config lightfield{
      .enable = true,
      //.mode = albers::knot_lightfield_mode::clebsch_knotted_field,
      //.mode = albers::knot_lightfield_mode::kedia_irvine_hopf,
      //.mode = albers::knot_lightfield_mode::hopf_torus_foliation,
      //.mode = albers::knot_lightfield_mode::magnetic_envelope,
      //.mode = albers::knot_lightfield_mode::seifert_surface,
      //.mode = albers::knot_lightfield_mode::biot_savart_intensity,
      //.mode = albers::knot_lightfield_mode::harmonic_channel,
      .mode = albers::knot_lightfield_mode::darboux_cyclide_surface,
      
      .grid_res = 128,
      .bbox_pad = 0.32,
      .max_curve_edges = 0, // <=0: use all curve vertices via BH-GMRES
      .phase_offset = 0.0,
      .dual_phase_sheets = false,
      .iso_value = 0.0,
      .core_a = 0.055,
      .bh_eps = 0.40,
      .wire_clip_radius = 0.0,
      .color_gain = 1.0,
      .alpha = 0.36,
      .nested_shells = 3,
      .shell_fracs = {0.05, 0.15, 0.3},
      .num_field_lines = 8,
      .field_line_steps = 900,
      .field_line_twist = 1.35,
      .field_line_radius = 0.005,
      .smooth_iters = 2,
      .attach_seifert_boundary = true,
      // Option A — exact Kedia-Irvine Fig. 2 presets:
      //   (2,3) trefoil, (2,5) cinquefoil, (2,2) 4-Hopf linked rings
      .kedia_p = 2,
      .kedia_q = 3,
      .kedia_show_dual_cores = false,
      .kedia_time = 0.0,
      .kedia_time_step = 0.0,
      .kedia_scale = 0.45,
      .kedia_core_radius = 0.016,
      .kedia_lines_per_core = 1,
      // Option B — generalized Hopf-torus foliation on the live unknotting rod
      .hopf_wind_p = 2,
      .hopf_wind_q = 9,
      .hopf_lines_per_core = 2,
      .hopf_torus_pol_res = 24,
      // Volumetric Clebsch / Kedia-2016 B = ∇ρ_S3 × (p ∇θ - q ∇φ_lon) on live γ(t)
      .clebsch_p = 5,
      .clebsch_q = 9,
      .clebsch_lines_per_core = 6,
      .clebsch_smooth_sharpness = 5.0,
      .clebsch_lobe_scale = 1.0,
      .clebsch_use_quat_field = true,
      .quat_field_power = 3.0,
      .quat_field_tilt = 0.0,
      .quat_lock_to_iso = true,
      // Darboux / Dupin BH fields (.mode = darboux_cyclide_surface):
      .darboux_field = albers::darboux_surface_field::biharmonic,
      //.darboux_field = albers::darboux_surface_field::biharmonic,
      //.darboux_field = albers::darboux_surface_field::shepard,
      //.darboux_field = albers::darboux_surface_field::closed_cyclide,
      .darboux_tension = 0.0,
      .darboux_clip_radius = 0.0,
      .darboux_shepard_p = 3.0,
      .darboux_gravity = 0.0,
      .darboux_floor_enable = false,
      .darboux_floor_auto = false,
      .darboux_floor_clearance = 0.02,
      .darboux_floor_stiffness = 25.0,
      .darboux_local_fit = extend_config(
          k_braid_base_local_fit,
          [](auto &c) {
            c.shape = albers::dupin_local_fit_shape::lie_dipole; // quadric, torus, lie_dipole
            c.seg_reach = 80.0;
            c.grad_smooth_w = 0.80;
            c.shape_smooth_w = 0.80;
          }),
      .darboux_probes =
          {
              //.farfield_shape = albers::dupin_farfield_shape::auto_fit, // torus when open center, else PCA ellipsoid
              //.farfield_shape = albers::dupin_farfield_shape::mobius_inversion,
              .farfield_shape = albers::dupin_farfield_shape::rolling,
              //.farfield_shape = albers::dupin_farfield_shape::torus,
              //.farfield_shape = albers::dupin_farfield_shape::sphere,
              //.farfield_shape = albers::dupin_farfield_shape::ellipsoid,
              //.farfield_shape = albers::dupin_farfield_shape::none,
              .farfield_v = 0.1,      // >0: closes far-field Willmore sheet onto itself while keeping interior tension=0
              .farfield_r_scale = 1.5,
              .farfield_slope = 0.35, // Hermite outward slope ∂_n f > 0 at closure boundary
              .farfield_sites = 48,
              .groove_max_sites = 64,
              .groove_clear_frac = 0.46,
              .groove_curv_scale = 0.85,
              .groove_min_rms_frac = 0.015,
              .groove_min_seg_scale = 0.6,
          },
      .darboux_willmore =
          {
              .decoupled_slope = false,  // Keep rendered lightfield showing "what is"
              .curve_compliance = 0.05,  // Lightfield interpolation compliance
              .slope_compliance = 0.02,
              .off_curve_scale = 0.35,   // Multiplier on curve_compliance for local normal/bitangent offset pins
              .hull_compliance = 0.0,    // Global far-field/groove probe compliance (0 = rigid outer envelope)
              .surf_energy_w = 0.0,      // Physics-only (unused in lightfield MC extraction)
              .ball_normal_w = 0.0,      // Physics-only (unused in lightfield MC extraction)
              .curvature_flow_w = 0.0,   // Physics-only (unused in lightfield MC extraction)
          },
  };
};

inline const braid_planar_demo_config k_braid_planar_demo_default{};

/// Energy-first TP → with_force / with_velocity → run_solver_step.
/// Frame loop: ccd_step until the accepted displacement is spent.
class braid_planar_demo {
public:
  using ptr = std::shared_ptr<braid_planar_demo>;

  static ptr create(const braid_planar_demo_config &cfg =
                        k_braid_planar_demo_default) {
    return std::make_shared<braid_planar_demo>(cfg);
  }

  explicit braid_planar_demo(
      const braid_planar_demo_config &cfg = k_braid_planar_demo_default)
      : _cfg(cfg) {
    open_demo_log("dump/braid_demo.log");
    const windychien::braid b = windychien::make_knot(_cfg.knot.spec);

    windychien::planar_params planar{};
    planar.close = true;
    planar.center = false;
    planar.eps_z = _cfg.rod_radius + real(0.1) * _cfg.rod_radius;
    if (planar.dx <= 0.0)
      planar.dx = 1.0;
    if (planar.dy <= 0.0)
      planar.dy = planar.dx;

    windychien::planar_params planar_viz = planar;
    planar_viz.close = false;
    __R_planar = windychien::to_planar_rod(b, planar_viz);

    __R = windychien::to_layout_rod(b, planar, _cfg.knot.layout,
                                    _cfg.knot.wrap.half_twists);
    __R->_r = _cfg.rod_radius;
    __R_planar->_r = _cfg.rod_radius;

    if (_cfg.knot.wrap.frames > 0) {
      _wrap = windychien::make_wrap_state(b, planar, _cfg.knot.layout,
                                          _cfg.knot.wrap.style, _cfg.rod_radius,
                                          _cfg.knot.wrap.half_twists);
      _wrap_frame = 0;
      _post_wrap_frame = 0;
      _wrap_done = false;
      if (_wrap.valid()) {
        const bool mobius_close = windychien::layout_uses_mobius_seam(
            _cfg.knot.layout.type, _cfg.knot.wrap.half_twists);
        _wrap_colors = braid_color_detail::assign_wrap_colors(
            *_wrap.rod, b, _cfg.rod_colors, _cfg.rod_color, mobius_close);
      }
    }

    if (_cfg.show_planar_graph) {
      real x_min = __R_planar->x()[0][0], x_max = x_min;
      real y_min = __R_planar->x()[0][1], y_max = y_min;
      for (const vec3 &q : __R_planar->x()) {
        x_min = std::min(x_min, q[0]);
        x_max = std::max(x_max, q[0]);
        y_min = std::min(y_min, q[1]);
        y_max = std::max(y_max, q[1]);
      }
      const vec3 cen(0.5 * (x_min + x_max), 0.5 * (y_min + y_max), 0.0);
      const vec3 shift(0.0, 0.0, -_cfg.knot.layout.radius - 0.75);
      for (vec3 &q : __R_planar->x()) {
        q[0] -= cen[0];
        q[1] -= cen[1];
        q += shift;
      }
      __R_planar->_init_params();
    }

    const real lavg = std::max(__R->lavg(), real(1e-6));
    const real l_remesh =
        (_cfg.remesh.target_len > real(0))
            ? _cfg.remesh.target_len
            : (std::max(_cfg.remesh.target_scale, real(1e-3)) * lavg);
    __Rd = asawa::rod::dynamic::create(
        __R, l_remesh,
        std::max(_cfg.remesh.split_ratio, real(1.05)) * l_remesh,
        std::max(_cfg.remesh.bridge_ratio, real(0.01)) * l_remesh);
    if (!(_cfg.tp.cyclide.local_fit.ref_seg_len > real(0)))
      _cfg.tp.cyclide.local_fit.ref_seg_len = __Rd->_Cc;
    if (!(_cfg.lightfield.darboux_local_fit.ref_seg_len > real(0)))
      _cfg.lightfield.darboux_local_fit.ref_seg_len = __Rd->_Cc;

    __R->ensure_default_datums();
    _loop_color = asawa::rod::vec3_const_datum::create(
        asawa::CORNER,
        braid_color_detail::assign_loop_colors(*__R, _cfg.rod_colors,
                                               _cfg.rod_color));
    _hist_x1 = asawa::rod::vec3_catmull_datum::create(asawa::VERTEX, __R->x());
    _hist_x2 = asawa::rod::vec3_catmull_datum::create(asawa::VERTEX, __R->x());
    _hist_x3 = asawa::rod::vec3_catmull_datum::create(asawa::VERTEX, __R->x());
    _hist_u1 = asawa::rod::quat_slerp_datum::create(asawa::VERTEX, __R->u());
    _hist_u2 = asawa::rod::quat_slerp_datum::create(asawa::VERTEX, __R->u());
    __R->insert_datum(_loop_color);
    __R->insert_datum(_hist_x1);
    __R->insert_datum(_hist_x2);
    __R->insert_datum(_hist_x3);
    __R->insert_datum(_hist_u1);
    __R->insert_datum(_hist_u2);

    if (_cfg.knot.wrap.frames <= 0 && __Rd) {
      __Rd->step();
      __R->_update_frames();
      _hist_x1->__data = __R->x();
      _hist_x2->__data = __R->x();
      _hist_x3->__data = __R->x();
      _hist_u1->__data = __R->u();
      _hist_u2->__data = __R->u();
    }

    _tp_constraints = make_sobolev_constraint_solver(_cfg.tp);
    _tp_constraints.init_rest(*__R);
    _tp_stepper.reset();
    {
      const vec3 fn = (_cfg.tp.load.floor_normal.squaredNorm() > real(1e-20))
                          ? _cfg.tp.load.floor_normal.normalized()
                          : vec3(0, 0, 1);
      _floor_normal = fn;
      _floor_d = _tp_constraints.resolved_floor_d(_cfg.tp.load.floor_d);
      vec3 c_init = vec3::Zero();
      int n_init_v = 0;
      for (const vec3 &q : __R->x()) {
        c_init += q;
        ++n_init_v;
      }
      if (n_init_v > 0)
        c_init /= real(n_init_v);
      real r_tan = real(0);
      for (const vec3 &q : __R->x()) {
        const vec3 dvec = q - c_init;
        const vec3 tvec = dvec - dvec.dot(fn) * fn;
        r_tan = std::max(r_tan, tvec.norm());
      }
      _floor_origin = c_init - (c_init.dot(fn) - (_floor_d - _cfg.rod_radius)) * fn;
      _floor_radius = std::max(r_tan * _cfg.floor_grid.scale, real(0.5));
    }
    if (_cfg.tp.load.floor_enable && _cfg.lightfield.darboux_floor_enable &&
        _cfg.lightfield.darboux_floor_auto) {
      const vec3 fn = (_cfg.tp.load.floor_normal.squaredNorm() > real(1e-20))
                          ? _cfg.tp.load.floor_normal.normalized()
                          : vec3(0, 0, 1);
      _cfg.lightfield.darboux_floor_auto = false;
      _cfg.lightfield.darboux_floor_normal = fn;
      _cfg.lightfield.darboux_floor_d =
          _tp_constraints.resolved_floor_d(_cfg.tp.load.floor_d);
      if (_cfg.lightfield.darboux_floor_stiffness <= real(0))
        _cfg.lightfield.darboux_floor_stiffness =
            _cfg.tp.load.floor_stiffness;
    }

    _rod_pos = std::make_shared<hepworth::block::rod_position_block>(__R, __Rd);
    _rod_vel = std::make_shared<hepworth::block::rod_velocity_block>(__R, __Rd);
    const bool use_frames = _cfg.straight_w > real(0);
    if (use_frames)
      _rod_quat =
          std::make_shared<hepworth::block::rod_quaternion_block>(__R, __Rd);

    _ccd_dx_max_explicit = (_cfg.tp.ccd.dx_max > 0.0);
    ccd_config ccd = _cfg.tp.ccd;
    if (ccd.dt_max <= 0.0)
      ccd.dt_max = _cfg.dt;
    if (!_cfg.use_velocity_block && !_ccd_dx_max_explicit &&
        _cfg.tp.ccd_dx_max_frac > 0.0)
      ccd.dx_max = _cfg.tp.ccd_dx_max_frac * lavg;
    if (ccd.neighborhood.radius <= 0.0)
      ccd.neighborhood.radius = _cfg.rod_radius;
    if (ccd.neighborhood.dt_max <= 0.0)
      ccd.neighborhood.dt_max = ccd.dt_max;
    _ccd = ccd;

    if (_cfg.use_velocity_block) {
      _rod_vel->with_velocity([this]() { return _drive; });
    } else {
      _rod_pos->with_force([this]() { return _drive; });
    }

    if (_cfg.use_velocity_block && use_frames) {
      _solver_config_vel_frame =
          hepworth::block::block_solver_builder<
              hepworth::block::rod_velocity_block,
              hepworth::block::rod_quaternion_block>::create()
              .with_blocks(_rod_vel, _rod_quat)
              .with_recompute(
                  hepworth::block::make_rod_stretch_shear_recompute<0, 1>(
                      __R, _cfg.edge_stretch_w))
              .with_recompute(
                  hepworth::block::make_rod_straight_recompute<1>(
                      __R, _cfg.straight_w))
              .with_recompute(hepworth::block::make_rod_smooth_recompute<0>(
                  __R, _cfg.smooth_w))
              .with_recompute(hepworth::block::make_rod_min_kink_recompute<0>(
                  __R, _cfg.min_kink_w))
              .with_recompute(
                  hepworth::block::make_rod_collisions_recompute<0>(
                      __R, __Rd, _cfg.collision_w))
              .dt(_cfg.dt)
              .damping(_cfg.damping)
              .iterations(_cfg.iterations)
              .build();
    } else if (_cfg.use_velocity_block) {
      _solver_config_vel =
          hepworth::block::block_solver_builder<
              hepworth::block::rod_velocity_block>::create()
              .with_blocks(_rod_vel)
              .with_recompute(
                  hepworth::block::make_rod_edge_stretch_recompute<0>(
                      __R, _cfg.edge_stretch_w))
              .with_recompute(hepworth::block::make_rod_smooth_recompute<0>(
                  __R, _cfg.smooth_w))
              .with_recompute(hepworth::block::make_rod_min_kink_recompute<0>(
                  __R, _cfg.min_kink_w))
              .with_recompute(
                  hepworth::block::make_rod_collisions_recompute<0>(
                      __R, __Rd, _cfg.collision_w))
              .dt(_cfg.dt)
              .damping(_cfg.damping)
              .iterations(_cfg.iterations)
              .build();
    } else if (use_frames) {
      _solver_config_pos_frame =
          hepworth::block::block_solver_builder<
              hepworth::block::rod_position_block,
              hepworth::block::rod_quaternion_block>::create()
              .with_blocks(_rod_pos, _rod_quat)
              .with_recompute(
                  hepworth::block::make_rod_stretch_shear_recompute<0, 1>(
                      __R, _cfg.edge_stretch_w))
              .with_recompute(
                  hepworth::block::make_rod_straight_recompute<1>(
                      __R, _cfg.straight_w))
              .with_recompute(hepworth::block::make_rod_smooth_recompute<0>(
                  __R, _cfg.smooth_w))
              .with_recompute(hepworth::block::make_rod_min_kink_recompute<0>(
                  __R, _cfg.min_kink_w))
              .with_recompute(
                  hepworth::block::make_rod_collisions_recompute<0>(
                      __R, __Rd, _cfg.collision_w))
              .dt(_cfg.dt)
              .damping(_cfg.damping)
              .iterations(_cfg.iterations)
              .build();
    } else {
      _solver_config_pos =
          hepworth::block::block_solver_builder<
              hepworth::block::rod_position_block>::create()
              .with_blocks(_rod_pos)
              .with_recompute(
                  hepworth::block::make_rod_edge_stretch_recompute<0>(
                      __R, _cfg.edge_stretch_w))
              .with_recompute(hepworth::block::make_rod_smooth_recompute<0>(
                  __R, _cfg.smooth_w))
              .with_recompute(hepworth::block::make_rod_min_kink_recompute<0>(
                  __R, _cfg.min_kink_w))
              .with_recompute(
                  hepworth::block::make_rod_collisions_recompute<0>(
                      __R, __Rd, _cfg.collision_w))
              .dt(_cfg.dt)
              .damping(_cfg.damping)
              .iterations(_cfg.iterations)
              .build();
    }
  }

  const braid_planar_demo_config &config() const { return _cfg; }
  const sobolev_constraint_solver &tp_constraints() const {
    return _tp_constraints;
  }
  const asawa::rod::rod &rod() const { return *__R; }
  const asawa::rod::rod &planar_rod() const { return *__R_planar; }
  asawa::rod::rod::ptr rod_ptr() const { return __R; }
  real remesh_target_len() const { return __Rd ? __Rd->_Cc : real(0); }
  const ccd_step_stats &last_ccd_stats() const { return _ccd_stats; }
  const ccd_neighborhood_result &last_neighborhood() const {
    return _ccd_stats.last;
  }

  std::vector<std::vector<vec3>> extract_loops_from_pose(
      const std::vector<vec3> &pose_x) const {
    std::vector<std::vector<vec3>> loops;
    if (!__R)
      return loops;
    const auto pack = rod_loop_detail::extract_closed_loops(*__R);
    loops.reserve(pack.loops.size());
    for (const auto &lp : pack.loops) {
      std::vector<vec3> pts;
      pts.reserve(lp.size());
      for (int cid : lp) {
        const size_t id = static_cast<size_t>(cid);
        pts.push_back(id < pose_x.size() ? pose_x[id] : vec3::Zero());
      }
      loops.push_back(std::move(pts));
    }
    return loops;
  }

  void compute_display_pose(std::vector<vec3> &x_out,
                            std::vector<quat> &u_out) const {
    if (!__R)
      return;
    if (_cfg.poly_substeps <= 1 || _poly_keyframes == 0 || !_hist_x1 ||
        !_hist_x2 || !_hist_x3 || !_hist_u1 || !_hist_u2) {
      x_out = __R->x();
      u_out = __R->u();
      return;
    }
    const real t = std::clamp(_disp_tau, real(0), real(1));
    const auto &p0 = _hist_x3->__data;
    const auto &p1 = _hist_x2->__data;
    const auto &p2 = _hist_x1->__data;
    const auto &p3 = __R->x();
    const size_t n = std::min({p0.size(), p1.size(), p2.size(), p3.size()});
    x_out.resize(n);
    const real t2 = t * t;
    const real t3 = t2 * t;
    for (size_t i = 0; i < n; ++i) {
      x_out[i] =
          real(0.5) *
          ((real(2) * p1[i]) + (-p0[i] + p2[i]) * t +
           (real(2) * p0[i] - real(5) * p1[i] + real(4) * p2[i] - p3[i]) * t2 +
           (-p0[i] + real(3) * p1[i] - real(3) * p2[i] + p3[i]) * t3);
    }
    const auto &q1 = _hist_u2->__data;
    const auto &q2 = _hist_u1->__data;
    const size_t nq = std::min(q1.size(), q2.size());
    u_out.resize(nq);
    for (size_t i = 0; i < nq; ++i)
      u_out[i] = q1[i].slerp(t, q2[i]).normalized();
  }

  bool in_wrap() const {
    return _cfg.knot.wrap.frames > 0 && !_wrap_done && _wrap.valid();
  }

  mesh_snapshot make_display_rod_mesh() const {
    if (in_wrap()) {
      return make_rod_mesh_snapshot(*_wrap.rod, _wrap_colors, _cfg.rod_color);
    }
    static const std::vector<vec3> k_empty_colors;
    const std::vector<vec3> &loop_cols =
        _loop_color ? _loop_color->__data : k_empty_colors;
    if (_cfg.poly_substeps <= 1 || _poly_keyframes == 0) {
      return make_rod_mesh_snapshot(*__R, loop_cols, _cfg.rod_color);
    }
    std::vector<vec3> xd;
    std::vector<quat> ud;
    compute_display_pose(xd, ud);
    return make_rod_mesh_snapshot(*__R, xd, ud, loop_cols, _cfg.rod_color);
  }

  void toggle_lightfield() { _cfg.lightfield.enable = !_cfg.lightfield.enable; }

  real lightfield_fade() const {
    if (_cfg.knot.wrap.frames <= 0 || _cfg.knot.wrap.show_lightfield_during_wrap)
      return real(1);
    if (in_wrap())
      return real(0);
    if (_cfg.knot.wrap.lightfield_fade_frames <= 0)
      return real(1);
    const real s = std::clamp(
        static_cast<real>(_post_wrap_frame) /
            static_cast<real>(_cfg.knot.wrap.lightfield_fade_frames),
        real(0), real(1));
    return windychien::eval_wrap_ease(s, windychien::wrap_ease::smoothstep);
  }

  bool has_floor_constraint() const {
    if (_cfg.tp.load.floor_enable)
      return true;
    for (const auto &c : _cfg.tp.hard_constraints) {
      if (c.type == sobolev_constraint_type::floor)
        return true;
    }
    for (const auto &c : _cfg.tp.proj_constraints) {
      if (c.type == sobolev_constraint_type::floor)
        return true;
    }
    return false;
  }

  void draw_floor_grid() const {
    if (!_cfg.floor_grid.enable || !has_floor_constraint())
      return;
    const real fade = lightfield_fade();
    if (fade <= real(1e-4))
      return;

    const vec3 n = _floor_normal;
    const vec3 ref =
        (std::abs(n.z()) < real(0.9)) ? vec3(0, 0, 1) : vec3(1, 0, 0);
    const vec3 e1 = n.cross(ref).normalized();
    const vec3 e2 = n.cross(e1).normalized();

    const real R = _floor_radius;
    const real spacing = std::max(_cfg.floor_grid.spacing, real(1e-3));
    const int n_lines = std::max(1, static_cast<int>(std::floor(R / spacing)));
    const real base_hw =
        real(0.5) * _cfg.floor_grid.line_width * (real(0.35) + real(0.65) * fade);

    auto radial_alpha = [&](real u, real v) -> real {
      const real r = std::sqrt(u * u + v * v);
      if (r >= R)
        return real(0);
      const real t =
          std::clamp((r - real(0.55) * R) / std::max(real(0.45) * R, real(1e-6)),
                     real(0), real(1));
      const real vignette =
          real(1) - windychien::eval_wrap_ease(t, windychien::wrap_ease::smoothstep);
      return _cfg.floor_grid.alpha * fade * vignette;
    };

    auto emit_grid_line = [&](const vec3 &dir, const vec3 &perp, real offset,
                              bool is_axis) {
      if (std::abs(offset) >= R)
        return;
      const real half_len =
          std::sqrt(std::max(real(0), R * R - offset * offset));
      const int segs = std::max(6, static_cast<int>(std::ceil(real(2) * half_len / spacing)));
      const real hw = is_axis ? (real(1.35) * base_hw) : base_hw;
      const real axis_boost = is_axis ? real(1.2) : real(1.0);

      for (int s = 0; s < segs; ++s) {
        const real t0 = -half_len + real(2) * half_len * real(s) / real(segs);
        const real t1 = -half_len + real(2) * half_len * real(s + 1) / real(segs);
        const real a0 = std::min(real(1), radial_alpha(offset, t0) * axis_boost);
        const real a1 = std::min(real(1), radial_alpha(offset, t1) * axis_boost);
        if (a0 <= real(1.5e-3) && a1 <= real(1.5e-3))
          continue;

        const vec3 c0_pt = _floor_origin + offset * perp + t0 * dir;
        const vec3 c1_pt = _floor_origin + offset * perp + t1 * dir;
        const vec3 p00 = c0_pt - hw * perp;
        const vec3 p01 = c0_pt + hw * perp;
        const vec3 p10 = c1_pt - hw * perp;
        const vec3 p11 = c1_pt + hw * perp;

        const vec4 col0(_cfg.floor_grid.color.x(), _cfg.floor_grid.color.y(),
                        _cfg.floor_grid.color.z(), a0);
        const vec4 col1(_cfg.floor_grid.color.x(), _cfg.floor_grid.color.y(),
                        _cfg.floor_grid.color.z(), a1);
        geometry_logger::tri(p00, p10, p11, col0, col1, col1);
        geometry_logger::tri(p00, p11, p01, col0, col1, col0);
      }
    };

    for (int i = -n_lines; i <= n_lines; ++i) {
      const real off = real(i) * spacing;
      emit_grid_line(e1, e2, off, i == 0);
      emit_grid_line(e2, e1, off, i == 0);
    }
  }

  void draw_lightfield() const {
    if (!_cfg.lightfield.enable)
      return;
    const real fade = lightfield_fade();
    if (fade <= real(1e-4))
      return;
    albers::knot_lightfield_mc_config lf_cfg = _cfg.lightfield;
    lf_cfg.alpha *= fade;
    if (lf_cfg.mode == albers::knot_lightfield_mode::kedia_irvine_hopf) {
      albers::emit_knot_lightfield_mc({}, lf_cfg, _last_frame);
      return;
    }
    if (!__R)
      return;
    std::vector<vec3> xd;
    std::vector<quat> ud;
    compute_display_pose(xd, ud);
    const auto loops = extract_loops_from_pose(xd);
    if (loops.empty())
      return;
    if (_cfg.poly_substeps > 1 && _poly_keyframes > 0 &&
        lf_cfg.mode == albers::knot_lightfield_mode::darboux_cyclide_surface &&
        !_df_prev.pts.empty() && !_df_curr.pts.empty()) {
      albers::emit_knot_lightfield_mc(loops, lf_cfg, _last_frame,
                                      &_df_prev, &_df_curr, _disp_tau);
    } else {
      albers::emit_knot_lightfield_mc(loops, lf_cfg, _last_frame);
    }
  }

  void step(int frame) {
    _last_frame = frame;
    if (in_wrap()) {
      const int total = std::max(_cfg.knot.wrap.frames, 1);
      const int h0 = std::clamp(_cfg.knot.wrap.hold_start_frames, 0, total - 1);
      const int h1 = std::clamp(_cfg.knot.wrap.hold_end_frames, 0, total - 1 - h0);
      const int move_frames = std::max(total - h0 - h1, 1);
      ++_wrap_frame;
      const real s = std::clamp(
          static_cast<real>(_wrap_frame - h0) / static_cast<real>(move_frames),
          real(0), real(1));
      const real tau = windychien::eval_wrap_ease(s, _cfg.knot.wrap.ease);
      _wrap.evaluate(tau, _cfg.knot.wrap.style);
      if (_wrap_frame >= total) {
        _wrap_done = true;
        if (__Rd) {
          __Rd->step();
          __R->_update_frames();
          if (_hist_x1 && _hist_x2 && _hist_x3 && _hist_u1 && _hist_u2) {
            _hist_x1->__data = __R->x();
            _hist_x2->__data = __R->x();
            _hist_x3->__data = __R->x();
            _hist_u1->__data = __R->u();
            _hist_u2->__data = __R->u();
          }
          _tp_constraints.init_rest(*__R);
          _tp_stepper.reset();
        }
      }
      return;
    }
    if (_cfg.knot.wrap.frames > 0 &&
        _post_wrap_frame < _cfg.knot.wrap.lightfield_fade_frames)
      ++_post_wrap_frame;
    const int K = std::max(_cfg.poly_substeps, 1);
    if (K <= 1) {
      step_physics(frame);
      return;
    }
    const int sub = _poly_phase % K;
    ++_poly_phase;
    if (sub == 0) {
      if (_hist_x3 && _hist_x2 && _hist_x1 && _hist_u2 && _hist_u1) {
        _hist_x3->__data = _hist_x2->__data;
        _hist_x2->__data = _hist_x1->__data;
        _hist_x1->__data = __R->x();
        _hist_u2->__data = _hist_u1->__data;
        _hist_u1->__data = __R->u();
      }
      step_physics(frame);

      if (_cfg.lightfield.enable &&
          _cfg.lightfield.mode ==
              albers::knot_lightfield_mode::darboux_cyclide_surface) {
        const auto loops_h1 = extract_loops_from_pose(_hist_x1->__data);
        if (_poly_keyframes == 0) {
          _df_curr = albers::build_darboux_field_for_lightfield(
              loops_h1, _cfg.lightfield);
          _df_prev = _df_curr;
        } else {
          _df_prev = std::move(_df_curr);
          _df_curr = albers::build_darboux_field_for_lightfield(
              loops_h1, _cfg.lightfield);
        }
      }
      ++_poly_keyframes;
    }
    _disp_tau = (_poly_keyframes <= 1) ? real(0) : (real(sub) / real(K));
  }

  void step_physics(int frame) {
    _last_frame = frame;
    auto sync_dx_max = [this]() {
      if (_cfg.use_velocity_block || _ccd_dx_max_explicit ||
          !(_cfg.tp.ccd_dx_max_frac > 0.0))
        return;
      const real lavg = std::max(__R->lavg(), real(1e-6));
      _ccd.dx_max = _cfg.tp.ccd_dx_max_frac * lavg;
    };

    auto refresh_tp = [this](real h) {
      _drive = tp_grad_energy(*__R, *__Rd, _cfg.tp, &_tp_constraints);
      for (vec3 &a : _drive)
        a *= real(-1);
      if (!_cfg.use_velocity_block && h > real(0)) {
        const real h2 = h * h;
        for (vec3 &a : _drive)
          a *= h2;
      }
    };

    auto mutable_drive_field = [this]() -> std::vector<vec3> & {
      return _drive;
    };

    auto draw_drive = [this](const std::vector<vec3> &drive) {
      if (_cfg.show_tp_gradients &&
          !(_cfg.lightfield.enable &&
            _cfg.lightfield.mode == albers::knot_lightfield_mode::kedia_irvine_hopf))
        draw_rod_drive_field(*__R, drive);
    };

    auto peak_scale_drive = [this](std::vector<vec3> &drive) {
      if (!(_cfg.tp.peak_scale > 0.0)) {
        _ccd_breakdown.drive_scale = 1.0;
        return;
      }
      const real peak = ccd_peak_norm(drive);
      if (!(peak > _ccd.eps) || !std::isfinite(peak)) {
        _ccd_breakdown.drive_scale = 1.0;
        return;
      }
      const real alpha = real(1.0) / (_cfg.tp.peak_scale * peak);
      for (vec3 &a : drive)
        a *= alpha;
      _ccd_breakdown.drive_scale = alpha;
    };

    auto prepare_drive = [&draw_drive, &peak_scale_drive](std::vector<vec3> &drive) {
      peak_scale_drive(drive);
      draw_drive(drive);
    };

    auto run_solver = [this](real dti) { solve_rod(dti); };

    auto log_hepworth = [this](int frame, int sub,
                               const std::vector<vec3> &x0) {
      if (!_cfg.ccd_verbose || !__R)
        return;
      const ccd_field_stats xs = ccd_field_stats_vec(__R->x());
      real peak_dx = 0.0;
      const auto &xnow = __R->x();
      const size_t n = std::min(x0.size(), xnow.size());
      for (size_t i = 0; i < n; ++i) {
        const real d = (xnow[i] - x0[i]).norm();
        if (std::isfinite(d))
          peak_dx = std::max(peak_dx, d);
      }
      demo_log() << "[braid step] frame=" << frame << " sub=" << sub
                << " |x|_max=" << xs.peak << " rms=" << xs.rms
                << " peak|dx|=" << peak_dx << std::endl;
    };

    auto log_ccd_diag = [this](const char *tag, int frame, int sub,
                               real dti) {
      if (!_cfg.ccd_verbose)
        return;
      const ccd_field_stats &d = _ccd_breakdown.drive;
      const ccd_field_stats &x = _ccd_breakdown.rod_x;
      demo_log() << "[braid CCD] " << tag << " frame=" << frame << " sub=" << sub
                << " dti=" << dti << " dt_geom=" << _ccd_breakdown.dt_geom
                << " dt_dx=" << _ccd_breakdown.dt_dx << " dx_max=" << _ccd.dx_max
                << " drive_scale=" << _ccd_breakdown.drive_scale
                << " limit=" << cfl_limit_term_name(_ccd_stats.last.limiting)
                << " max|u|/lavg=" << _ccd_stats.last.u_over_lavg << "\n"
                << "  drive n=" << d.n << " peak=" << d.peak
                << " rms=" << d.rms << " i_peak=" << d.i_peak
                << " nonfinite=" << d.n_nonfinite << "\n"
                << "  rod   n=" << x.n << " |x|_max=" << x.peak
                << " rms=" << x.rms << " i_max=" << x.i_peak
                << " nonfinite=" << x.n_nonfinite << std::endl;
    };

    if (!_cfg.ccd_enable) {
      refresh_tp(_cfg.dt);
      prepare_drive(mutable_drive_field());
      std::vector<vec3> x_bite;
      if (_cfg.ccd_verbose)
        x_bite = __R->x();
      flow_then_project(_cfg.dt);
      log_hepworth(frame, 0, x_bite);
      __Rd->step();
      __R->_update_frames();
      return;
    }

    demo_log() << "[braid CCD] begin frame=" << frame
              << " schedule=tau_then_search" << std::endl;

    real alpha_star = 0.0;
    real alpha_left = 0.0;
    real E0_frame = 0.0;
    real E_star = 0.0;
    real tau_max = 0.0;
    real propose_ms = 0.0;
    int n_backtracks = 0;
    bool used_fallback = false;
    std::vector<vec3> frozen_disp;
    bool have_frozen = false;

    {
      tp_curvature_propose prop =
          tp_propose_curvature_step(*__R, *__Rd, _cfg.tp, &_tp_constraints,
                                    &_tp_stepper);
      frozen_disp = std::move(prop.displacement);
      const tp_line_search_result &ls = prop.ls;
      alpha_star = ls.alpha;
      E0_frame = ls.E0;
      E_star = ls.E_accepted;
      tau_max = prop.tau_max;
      propose_ms = prop.propose_ms;
      n_backtracks = ls.n_backtracks;
      used_fallback = ls.used_fallback;
      alpha_left = ccd_peak_norm(frozen_disp);
      have_frozen = true;
      if (_cfg.ccd_verbose) {
        demo_log() << "[braid α*] frame=" << frame << " tau_max=" << prop.tau_max
                  << " alpha0=" << ls.alpha_quad
                  << " alpha=" << alpha_star
                  << " |δ|_peak=" << alpha_left << " E0=" << ls.E0
                  << " E*=" << ls.E_accepted
                  << " dE_ray=" << (ls.E_accepted - ls.E0)
                  << " backtracks=" << ls.n_backtracks
                  << " fallback=" << (ls.used_fallback ? 1 : 0)
                  << " propose_ms=" << prop.propose_ms << std::endl;
      }
    }

    const real target = std::max(alpha_left, _ccd.eps);
    int sub_i = 0;

    _ccd_stats = ccd_step(
        target,
        [this, &sync_dx_max, &mutable_drive_field, &run_solver, &sub_i,
         &log_ccd_diag, &log_hepworth, frame, &alpha_left, &frozen_disp,
         &have_frozen](real /*accum*/) -> real {
          if (alpha_left <= _ccd.eps)
            return 0.0;

          sync_dx_max();
          const real h = std::max(_cfg.dt, real(1e-20));

          if (have_frozen) {
            std::vector<vec3> &drive = mutable_drive_field();
            drive = frozen_disp;
            if (_cfg.use_velocity_block) {
              // v = δ. ccd_velocity returns the safe fraction of δ.
              _ccd_breakdown.drive_scale = 1.0;
            } else {
              const real h2 = std::max(h * h, real(1e-20));
              for (auto &a : drive)
                a /= h2;
              real bite_cap = _ccd.dx_max;
              if (alpha_left > 0.0) {
                if (!(bite_cap > 0.0) || alpha_left < bite_cap)
                  bite_cap = alpha_left;
              }
              if (bite_cap > 0.0) {
                _ccd_breakdown.drive_scale = ccd_scale_force_to_dx_max(
                    drive, h, bite_cap, _ccd.eps);
              }
            }
            if (_cfg.show_tp_gradients)
              draw_rod_drive_field(*__R, drive);
          }

          std::vector<vec3> &drive = mutable_drive_field();
          real dti = 0.0;
          if (_cfg.use_velocity_block) {
            ccd_config probe = _ccd;
            if (have_frozen) {
              // δ is already inside τ_max. Re-query geometry only, so
              // dt_max / dt_min cannot chop or step through that displacement.
              probe.dt_max = 0.0;
              probe.dt_min = 0.0;
              probe.dx_max = 0.0;
              probe.neighborhood.dt_max = 0.0;
              probe.neighborhood.dt_min = 0.0;
            }
            dti = ccd_velocity(*__R, drive, probe, &_ccd_stats.last,
                               &_ccd_breakdown);
            // v is the remaining δ, so h > 1 would step past it.
            if (have_frozen)
              dti = std::min(dti, real(1.0));
            if (dti > real(0)) {
              const rod_edge_ccd_result edge_hit =
                  rod_edge_edge_ray_toi(*__R, drive, dti);
              if (edge_hit.hit && edge_hit.toi >= real(0))
                dti = std::min(dti, real(0.8) * edge_hit.toi);
            }
          } else {
            _ccd_breakdown.drive = ccd_field_stats_vec(drive);
            ccd_diagnose_rod(*__R, &_ccd_breakdown.rod_x);
            dti = ccd_force(*__R, drive, h, _ccd, &_ccd_stats.last);
            _ccd_breakdown.dt_geom = _ccd_stats.last.dt;
            _ccd_breakdown.dt = dti;
          }
          log_ccd_diag("pre", frame, sub_i, dti);

          if (!(dti > 0.0) || !std::isfinite(dti))
            return 0.0;

          real peak_disp = 0.0;
          if (_cfg.use_velocity_block)
            peak_disp = dti * ccd_peak_norm(drive);
          else
            peak_disp = (dti * dti) * ccd_peak_norm(drive);

          const bool null_bite =
              (peak_disp <= _ccd.eps ||
               (_ccd.dt_min > 0.0 && dti <= _ccd.dt_min + _ccd.eps &&
                _ccd_breakdown.dt_geom <= _ccd.eps));
          if (null_bite) {
            alpha_left = 0.0;
            if (_cfg.ccd_verbose) {
              demo_log() << "[braid α*] abort null bite dti=" << dti
                        << " dt_geom=" << _ccd_breakdown.dt_geom
                        << " bite_peak=" << peak_disp << std::endl;
            }
            return 0.0;
          }

          std::vector<vec3> x_bite;
          if (_cfg.ccd_verbose)
            x_bite = __R->x();
          const real dti_used = flow_then_project(dti);
          if (_cfg.use_velocity_block)
            peak_disp = dti_used * ccd_peak_norm(drive);
          else
            peak_disp = (dti_used * dti_used) * ccd_peak_norm(drive);
          log_hepworth(frame, sub_i, x_bite);

          if (have_frozen) {
            const real peak0 = ccd_peak_norm(frozen_disp);
            if (peak0 > _ccd.eps && peak_disp > _ccd.eps) {
              const real frac = std::min(real(1.0), peak_disp / peak0);
              for (auto &a : frozen_disp)
                a *= (real(1.0) - frac);
              alpha_left = ccd_peak_norm(frozen_disp);
            } else {
              alpha_left = 0.0;
            }
            if (_cfg.ccd_verbose) {
              demo_log() << "[braid α*] alpha_left=" << alpha_left
                        << " bite_peak=" << peak_disp << std::endl;
            }
          }

          ccd_diagnose_rod(*__R, &_ccd_breakdown.rod_x);
          log_ccd_diag("post", frame, sub_i, dti_used);
          ++sub_i;

          if (!(peak_disp > _ccd.eps))
            return 0.0;
          return peak_disp;
        },
        _ccd);

    demo_log() << "[braid CCD] frame=" << frame
              << " substeps=" << _ccd_stats.substeps
              << " accum=" << _ccd_stats.dt_accum << "/" << target
              << " dti=" << _ccd_stats.last_dti << " alpha*=" << alpha_star
              << " alpha_left=" << alpha_left << std::endl;

    if (_cfg.ccd_verbose && have_frozen) {
      const real E_tp_post =
          tp_energy(*__R, *__Rd, _cfg.tp, &_tp_constraints);
      const real dE_frame = E_tp_post - E0_frame;
      const real dE_prev =
          _have_E_prev_post ? (E_tp_post - _E_prev_post) : real(0.0);
      demo_log() << "[braid E] frame=" << frame << " E0=" << E0_frame
                << " E*=" << E_star << " Epost=" << E_tp_post
                << " dE_ray=" << (E_star - E0_frame)
                << " dE_frame=" << dE_frame << " dE_prev=" << dE_prev
                << (dE_frame > 0.0 ? " ASCENT" : "") << std::endl;
      _E_prev_post = E_tp_post;
      _have_E_prev_post = true;
    }
    if (have_frozen) {
      const real dE = E_star - E0_frame;
      std::cout << "[braid] frame=" << frame << " n=" << __R->corner_count()
                << " E0=" << E0_frame << " E*=" << E_star << " dE=" << dE
                << " alpha=" << alpha_star << " tau_max=" << tau_max
                << " fallback=" << (used_fallback ? 1 : 0)
                << " backtracks=" << n_backtracks
                << " propose_ms=" << propose_ms
                << (used_fallback ? " STALL" : "") << std::endl;
    }
    __Rd->step();
    __R->_update_frames();
  }

private:
  braid_planar_demo_config _cfg;
  windychien::wrap_state _wrap;
  int _wrap_frame = 0;
  int _post_wrap_frame = 0;
  bool _wrap_done = true;
  vec3 _floor_normal = vec3(0, 0, 1);
  real _floor_d = real(0);
  vec3 _floor_origin = vec3::Zero();
  real _floor_radius = real(1.5);
  asawa::rod::rod::ptr __R_planar;
  asawa::rod::rod::ptr __R;
  asawa::rod::dynamic::ptr __Rd;

  hepworth::block::rod_position_block::ptr _rod_pos;
  hepworth::block::rod_velocity_block::ptr _rod_vel;
  hepworth::block::rod_quaternion_block::ptr _rod_quat;
  hepworth::block::block_solver_config<hepworth::block::rod_position_block>
      _solver_config_pos;
  hepworth::block::block_solver_config<hepworth::block::rod_velocity_block>
      _solver_config_vel;
  hepworth::block::block_solver_config<hepworth::block::rod_position_block,
                                       hepworth::block::rod_quaternion_block>
      _solver_config_pos_frame;
  hepworth::block::block_solver_config<hepworth::block::rod_velocity_block,
                                       hepworth::block::rod_quaternion_block>
      _solver_config_vel_frame;
  hepworth::block::projection_solver _solver;
  std::vector<vec3> _drive;
  sobolev_constraint_solver _tp_constraints;
  numeric::first_order_stepper _tp_stepper;
  ccd_config _ccd{};
  ccd_step_stats _ccd_stats{};
  ccd_dt_breakdown _ccd_breakdown{};
  void solve_rod(real dti) {
    const bool use_frames = _cfg.straight_w > real(0);
    if (_cfg.use_velocity_block && use_frames) {
      _solver_config_vel_frame.dt = dti;
      hepworth::block::run_solver_step(_solver_config_vel_frame, _solver);
    } else if (_cfg.use_velocity_block) {
      _solver_config_vel.dt = dti;
      hepworth::block::run_solver_step(_solver_config_vel, _solver);
    } else if (use_frames) {
      _solver_config_pos_frame.dt = dti;
      hepworth::block::run_solver_step(_solver_config_pos_frame, _solver);
    } else {
      _solver_config_pos.dt = dti;
      hepworth::block::run_solver_step(_solver_config_pos, _solver);
    }
  }

  real project_sobolev_constraints() {
    if (_tp_constraints.empty() || !__R || !__Rd)
      return real(0);
    const auto scfg = effective_sobolev_cfg(_cfg.tp);
    const real l0 = scfg.l0 * __Rd->_Cc;
    return _tp_constraints.project_positions(*__R, scfg, l0,
                                             _cfg.ccd_verbose);
  }

  /// §5.3.2 line search: keep the flow step only when the Newton projection
  /// brings max |Φ| under 10^{-4}. Otherwise halve it and retake from the
  /// saved pose. Ten attempts matches LSBackprojectMultigrid.
  real flow_then_project(real dti) {
    if (!__R)
      return real(0);
    const real tol = sobolev_constraint_solver::backproj_tol;
    const std::vector<vec3> x_pre = __R->x();
    const std::vector<vec3> v_pre = __R->v();
    real dt_try = dti;
    real viol = real(0);
    bool ccd_ok = false;
    int attempt = 0;
    for (; attempt < 10; ++attempt) {
      __R->x() = x_pre;
      __R->v() = v_pre;
      solve_rod(dt_try);
      __R->_update_frames();
      viol = project_sobolev_constraints();
      const rod_edge_ccd_result ccd_check =
          rod_edge_edge_toi(*__R, x_pre, __R->x());
      ccd_ok = !ccd_check.hit;
      if (!ccd_ok && _cfg.ccd_verbose) {
        demo_log() << "[sobolev backproj] ccd_hit attempt=" << (attempt + 1)
                   << " dt=" << dt_try << " toi=" << ccd_check.toi
                   << " edges=(" << ccd_check.a0 << "-" << ccd_check.a1
                   << "," << ccd_check.b0 << "-" << ccd_check.b1 << ")"
                   << std::endl;
      }
      if ((!ccd_ok || !(viol < tol)) && _cfg.use_velocity_block &&
          _drive.size() == x_pre.size()) {
        __R->x() = x_pre;
        __R->v() = v_pre;
        for (size_t i = 0; i < x_pre.size(); ++i)
          __R->x()[i] = x_pre[i] + dt_try * _drive[i];
        __R->_update_frames();
        viol = project_sobolev_constraints();
        const rod_edge_ccd_result ccd_fb =
            rod_edge_edge_toi(*__R, x_pre, __R->x());
        ccd_ok = !ccd_fb.hit;
      }
      if (viol < tol && ccd_ok)
        break;
      const real next = dt_try * real(0.5);
      if (!(next > real(0)) || !(next < dt_try))
        break;
      dt_try = next;
    }
    if (!(viol < tol) || !ccd_ok) {
      __R->x() = x_pre;
      __R->v() = v_pre;
      __R->_update_frames();
      dt_try = real(0);
    }
    if (_cfg.ccd_verbose) {
      demo_log() << "[sobolev backproj] attempts=" << (attempt + 1)
                << " dti=" << dt_try << " |Phi|_max=" << viol << std::endl;
    }
    return dt_try;
  }

  bool _ccd_dx_max_explicit = false;
  real _E_prev_post = 0.0;
  bool _have_E_prev_post = false;
  int _last_frame = 0;

  // Polynomial sub-stepping history & persistent per-loop colors (preserved across __Rd remeshing)
  asawa::rod::vec3_const_datum::ptr _loop_color;
  std::vector<vec3> _wrap_colors;
  asawa::rod::vec3_catmull_datum::ptr _hist_x1;
  asawa::rod::vec3_catmull_datum::ptr _hist_x2;
  asawa::rod::vec3_catmull_datum::ptr _hist_x3;
  asawa::rod::quat_slerp_datum::ptr _hist_u1;
  asawa::rod::quat_slerp_datum::ptr _hist_u2;
  int _poly_phase = 0;
  int _poly_keyframes = 0;
  real _disp_tau = 0.0;
  albers::dupin_field _df_prev;
  albers::dupin_field _df_curr;
};

class braid_planar_demo_adapter : public demo_adapter<braid_planar_demo> {
public:
  static ptr create(const braid_planar_demo_config &cfg =
                        k_braid_planar_demo_default) {
    return std::make_shared<braid_planar_demo_adapter>(cfg);
  }

  explicit braid_planar_demo_adapter(
      const braid_planar_demo_config &cfg = k_braid_planar_demo_default)
      : demo_adapter<braid_planar_demo>(braid_planar_demo::create(cfg),
                                        "braid_sphere") {}

  std::optional<mesh_snapshot> rod_mesh() const override {
    const auto &lf = demo()->config().lightfield;
    if (lf.enable && lf.mode == albers::knot_lightfield_mode::kedia_irvine_hopf)
      return std::nullopt;
    return demo()->make_display_rod_mesh();
  }

  std::optional<rod_snapshot> rod_polyline() const override {
    const auto &lf = demo()->config().lightfield;
    if (lf.enable && lf.mode == albers::knot_lightfield_mode::kedia_irvine_hopf)
      return std::nullopt;
    if (!demo()->config().show_planar_graph || demo()->in_wrap())
      return std::nullopt;
    return make_rod_snapshot(demo()->planar_rod(),
                             demo()->config().planar_color);
  }

  void debug_draw() override {
    demo()->draw_floor_grid();
    demo()->draw_lightfield();
  }

  void toggle_section_spheres() override { demo()->toggle_lightfield(); }
};

} // namespace duchamp
} // namespace gaudi

#endif
