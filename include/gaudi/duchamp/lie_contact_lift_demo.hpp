#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <iostream>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "gaudi/albers/conformal_seifert_energy.hpp"
#include "gaudi/albers/lie_contact_lift_energy.hpp"
#include "gaudi/albers/lie_soft_sigma_energy.hpp"
#include "gaudi/albers/lie_sphere.hpp"
#include "gaudi/albers/lie_tp_joint_ls.hpp"
#include "gaudi/albers/lie_tp_chord_energy.hpp"
#include "gaudi/albers/mobius_knot_energy.hpp"
#include "gaudi/asawa/rod/rod.hpp"
#include "gaudi/common.h"
#include "gaudi/duchamp/braid_planar_rod.hpp"
#include "gaudi/duchamp/demo_log.hpp"
#include "gaudi/duchamp/demo_snapshots.hpp"
#include "gaudi/duchamp/demo_trait.hpp"
#include "gaudi/geometry_logger.hpp"
#include "gaudi/windychien/braid.hpp"
#include "gaudi/windychien/catalog.hpp"

namespace gaudi {
namespace duchamp {

/// Startup section geometry.
enum class lie_lift_scene {
  near_circles, ///< two coplanar circles, gap between centers − 2
  hopf_link,    ///< classical Hopf link (xy + xz circles)
  catalog,      ///< windychien braid catalog (`knot_name`: `"3_1"`, `"4_1"`, …)
  hooked,       ///< unlinked rings in a hooked pose (harder basin)
};

/// Which energy / flow the demo runs each frame.
enum class lie_lift_energy_kind {
  mobius,            ///< O'Hara / KS Möbius + point-sphere Douglas H^{1/2} (oracle)
  tp_chord,          ///< chord-normal TP Lie spheres (κ=2|d×T|/|d|²), not Frenet
  joint_ls,          ///< TP in Lie form: fit + geodesic + optional G² (MATH §18.9.5)
  three_term,        ///< classic `w_fair E_fair + w_bar E_bar + w_ss E_ss` on `(x,κ)`
  soft_sigma,        ///< joint soft free-σ `(x,c,r)` (experiment)
  conformal_seifert, ///< conformal SO(4,2) dipole (K_T+λK_n+K_TP) + O(N) Seifert 2D manifold
};

struct lie_contact_lift_demo_config {
  lie_lift_scene scene = lie_lift_scene::hopf_link;
  lie_lift_energy_kind energy = lie_lift_energy_kind::joint_ls;
  /// Möbius regularizer when `energy == mobius` (ks | cosine | chord+BH).
  albers::mobius_kind mobius_reg = albers::mobius_kind::ks;
  int n_per = 32;  ///< samples per component
  real gap = 0.3;  ///< near_circles / hooked (center separation − 2)
  real z_bump = 0.15; ///< near_circles: first component `z += z_bump sin(2θ)`
  real hook = 0.55; ///< hooked: second ring y-shift
  std::string knot_name = "3_1"; ///< catalog scene: name in `assets/knots/braids.json`
  real knot_scale = 1; ///< catalog: uniform scale after centering
  /// Catalog over/under bead height. `<= 0` ⇒ braid-planar policy
  /// `1.1 * rod_radius` (same as `braid_planar_demo` / circle bundle).
  real braid_eps_z = 0.08;
  real kappa0 = 2; ///< three_term: uniform section curvature at start
  real kappa_lo = 0.2;
  real kappa_hi = 5;
  real theta = 0.1; ///< soft_sigma / adjoint radius scale `θ/κ`

  // joint_ls (TP-Lie)
  real beta = 4;
  real mu_geo = 1;
  real lam_contact = 0.2;
  real lm_lambda = 5e-2; ///< Levenberg relative damp on diag(JᵀJ)
  bool use_lm = true;    ///< dense LM / JᵀJ (else Armijo FD gradient)

  // three_term weights / BH
  real w_fair = 0.05;
  real w_bar = 1;
  real w_ss = 0.1;
  real p = 2; ///< three_term exponent; also Möbius chord wall `1/r^p`
  real eps = 1e-4;
  int skip_adjacent = 1;
  real bh_eps = 0.5;
  bool use_quad = true;

  // soft_sigma weights (sympy `run_soft_flow` defaults)
  albers::lie_soft_sigma_weights soft{
      .w_m = 1,
      .w_c = 0.35,
      .w_t = 8,
      .w_p = 1,
      .w_f = 0.05,
  };

  // conformal_seifert (K_T + λ K_n + w_tp K_TP + E_len + O(N) Seifert 2D manifold)
  albers::conformal_seifert_config conformal_seifert{
      .solver = albers::conformal_seifert_solver_mode::coupled,
      .frame_mode = albers::conformal_seifert_frame_mode::carried,
      .lam_n = 0.25,
      .w_tp = 1.5,
      .p_tp = 3.5,
      .w_len = 25.0,
      .eps = 1e-3,
      .core_a = 0.08,
      .skip_adjacent = 1,
      .bh_eps = 0.35,
      .use_curvature = true,
      .b_floor = 1e-3,
      .kappa_max = 5.0,
      .mu = 1.0,
      .alpha = 20.0,
      .beta = 8.0,
      .alpha_n = 12.0,
      .arc_length_metric = true,
      .normal_scale = 0.35,
      .dipole_dt = 0.15,
      .seifert_align = 0.05,
      .max_move_frac = 0.15,
      .dmin_floor = 0.04,
      .max_step_abs = 0.12,
      .scale_pin = true,
      .max_backtracks = 14,
  };

  // step sizes (joint_ls / three_term share dt_x, dt_k)
  real dt_x = 1e-6;
  real dt_k = 4e-6;
  // soft_sigma step sizes
  real dt_soft_x = 5e-3;
  real dt_soft_s = 3e-3;
  int sigma_iters = 4;
  int substeps = 2;


  real rod_radius = 0.02;
  vec3 color_a = vec3(0.95, 0.45, 0.2);
  vec3 color_b = vec3(0.25, 0.7, 0.95);
  real normal_scale = 0.08;
  bool draw_normals = true;
  bool draw_section_spheres = false; ///< off by default; toggle with 'S'
  real sphere_alpha = 0.06; ///< keep low — canal spheres obscure the curve
  int sphere_stride = 2;    ///< draw every N-th section sphere
  /// Catalog braid charts are polygonal with sharp over/under beads — fair
  /// at high density before the energy sees them. 0 skips.
  int fair_iters = 0;
  /// Catalog fair mode: `<0` ⇒ isotropic Jacobi; `≥0` ⇒ framed fair with
  /// this value as normal-plane mix (tangent mix stays ~0.5). Soft normal
  /// (~0.08) keeps helical braid locks; world-xy soft-z flattened coils.
  real fair_z_mix = -1;
  /// After catalog fair/scale: push non-adjacent samples apart until this
  /// gap. `<= 0` ⇒ `4 * rod_radius` on catalog (tube+tube + air).
  real seed_min_gap = 0;
  /// After each joint-LS step, re-sample each component to equal arc length so
  /// Newton/LM cannot collapse edges onto each other.
  bool reproject_arc = true;
  int log_every = 30;
};

inline const lie_contact_lift_demo_config k_lie_contact_lift_joint_catalog{
    .scene = lie_lift_scene::catalog,
    .energy = lie_lift_energy_kind::joint_ls,
    .mobius_reg = albers::mobius_kind::ks,
    .n_per = 48,
    .gap = 0.3,
    .z_bump = 0,
    .hook = 0.55,
    .knot_name = "5_2",
    .knot_scale = 1,
    .braid_eps_z = 0, ///< auto 1.1 * rod_radius
    .kappa0 = 1,
    .kappa_lo = 0.15,
    .kappa_hi = 6,
    .theta = 0.1,
    .beta = 4, ///< β=4 keeps the discrete |d|⁰ wall; β<4 let LM tunnel to coalesce
    .mu_geo = 1,
    .lam_contact = 0.15,
    .lm_lambda = 8e-2,
    .use_lm = true,
    .w_fair = 0.05,
    .w_bar = 1,
    .w_ss = 0.1,
    .p = 2,
    .eps = 1e-4,
    .skip_adjacent = 2,
    .bh_eps = 0.5,
    .use_quad = true,
    .soft =
        {
            .w_m = 1,
            .w_c = 0.35,
            .w_t = 8,
            .w_p = 1,
            .w_f = 0.05,
        },
    .conformal_seifert =
        {
            .solver = albers::conformal_seifert_solver_mode::coupled,
            .frame_mode = albers::conformal_seifert_frame_mode::carried,
            .lam_n = 0.25,
            .w_tp = 1.5,
            .p_tp = 3.5,
            .w_len = 25.0,
            .eps = 1e-3,
            .core_a = 0.08,
            .skip_adjacent = 1,
            .bh_eps = 0.35,
            .use_curvature = true,
            .b_floor = 1e-3,
            .kappa_max = 5.0,
            .mu = 1.0,
            .alpha = 20.0,
            .beta = 8.0,
            .alpha_n = 12.0,
            .arc_length_metric = true,
            .normal_scale = 0.35,
            .dipole_dt = 0.15,
            .seifert_align = 0.05,
            .max_move_frac = 0.15,
            .dmin_floor = 0.04,
            .max_step_abs = 0.12,
            .scale_pin = true,
            .max_backtracks = 14,
        },
    .dt_x = 1e-4,
    .dt_k = 4e-4,
    .dt_soft_x = 5e-3,
    .dt_soft_s = 3e-3,
    .sigma_iters = 4,
    .substeps = 1,
    .rod_radius = 0.02,
    .color_a = vec3(0.95, 0.45, 0.2),
    .color_b = vec3(0.25, 0.7, 0.95),
    .normal_scale = 0.08,
    .draw_normals = true,
    .draw_section_spheres = false,
    .sphere_alpha = 0.05,
    .sphere_stride = 2,
    .fair_iters = 120,
    .fair_z_mix = -1,
    .seed_min_gap = 0,
    .reproject_arc = true,
    .log_every = 10,
};

inline const lie_contact_lift_demo_config k_lie_contact_lift_joint_hopf{
    .scene = lie_lift_scene::hopf_link,
    .energy = lie_lift_energy_kind::joint_ls,
    .mobius_reg = albers::mobius_kind::ks,
    .n_per = 24,
    .gap = 0.3,
    .z_bump = 0,
    .hook = 0.55,
    .knot_name = "3_1",
    .knot_scale = 1,
    .braid_eps_z = 0.08,
    .kappa0 = 1,
    .kappa_lo = 0.2,
    .kappa_hi = 5,
    .theta = 0.1,
    .beta = 4,
    .mu_geo = 1,
    .lam_contact = 0.2,
    .lm_lambda = 5e-2,
    .use_lm = true,
    .w_fair = 0.05,
    .w_bar = 1,
    .w_ss = 0.1,
    .p = 2,
    .eps = 1e-4,
    .skip_adjacent = 1,
    .bh_eps = 0.5,
    .use_quad = true,
    .soft =
        {
            .w_m = 1,
            .w_c = 0.35,
            .w_t = 8,
            .w_p = 1,
            .w_f = 0.05,
        },
    .conformal_seifert =
        {
            .solver = albers::conformal_seifert_solver_mode::coupled,
            .frame_mode = albers::conformal_seifert_frame_mode::carried,
            .lam_n = 0.25,
            .w_tp = 1.5,
            .p_tp = 3.5,
            .w_len = 25.0,
            .eps = 1e-3,
            .core_a = 0.08,
            .skip_adjacent = 1,
            .bh_eps = 0.35,
            .use_curvature = true,
            .b_floor = 1e-3,
            .kappa_max = 5.0,
            .mu = 1.0,
            .alpha = 20.0,
            .beta = 8.0,
            .alpha_n = 12.0,
            .arc_length_metric = true,
            .normal_scale = 0.35,
            .dipole_dt = 0.15,
            .seifert_align = 0.05,
            .max_move_frac = 0.15,
            .dmin_floor = 0.04,
            .max_step_abs = 0.12,
            .scale_pin = true,
            .max_backtracks = 14,
        },
    .dt_x = 1.5e-3,
    .dt_k = 5e-3,
    .dt_soft_x = 5e-3,
    .dt_soft_s = 3e-3,
    .sigma_iters = 4,
    .substeps = 1,
    .rod_radius = 0.02,
    .color_a = vec3(0.95, 0.45, 0.2),
    .color_b = vec3(0.25, 0.7, 0.95),
    .normal_scale = 0.08,
    .draw_normals = true,
    .draw_section_spheres = false,
    .sphere_alpha = 0.05,
    .sphere_stride = 2,
    .fair_iters = 0,
    .fair_z_mix = -1,
    .seed_min_gap = 0,
    .reproject_arc = true,
    .log_every = 15,
};

inline const lie_contact_lift_demo_config k_lie_contact_lift_joint_hooked{
    .scene = lie_lift_scene::hooked,
    .energy = lie_lift_energy_kind::joint_ls,
    .mobius_reg = albers::mobius_kind::ks,
    .n_per = 20,
    .gap = 0.12,
    .z_bump = 0,
    .hook = 0.55,
    .knot_name = "3_1",
    .knot_scale = 1,
    .braid_eps_z = 0.08,
    .kappa0 = 1,
    .kappa_lo = 0.2,
    .kappa_hi = 5,
    .theta = 0.1,
    .beta = 4,
    .mu_geo = 1,
    .lam_contact = 0.25,
    .lm_lambda = 6e-2,
    .use_lm = true,
    .w_fair = 0.05,
    .w_bar = 1,
    .w_ss = 0.1,
    .p = 2,
    .eps = 1e-4,
    .skip_adjacent = 1,
    .bh_eps = 0.5,
    .use_quad = true,
    .soft =
        {
            .w_m = 1,
            .w_c = 0.35,
            .w_t = 8,
            .w_p = 1,
            .w_f = 0.05,
        },
    .conformal_seifert =
        {
            .solver = albers::conformal_seifert_solver_mode::coupled,
            .frame_mode = albers::conformal_seifert_frame_mode::carried,
            .lam_n = 0.25,
            .w_tp = 1.5,
            .p_tp = 3.5,
            .w_len = 25.0,
            .eps = 1e-3,
            .core_a = 0.08,
            .skip_adjacent = 1,
            .bh_eps = 0.35,
            .use_curvature = true,
            .b_floor = 1e-3,
            .kappa_max = 5.0,
            .mu = 1.0,
            .alpha = 20.0,
            .beta = 8.0,
            .alpha_n = 12.0,
            .arc_length_metric = true,
            .normal_scale = 0.35,
            .dipole_dt = 0.15,
            .seifert_align = 0.05,
            .max_move_frac = 0.15,
            .dmin_floor = 0.04,
            .max_step_abs = 0.12,
            .scale_pin = true,
            .max_backtracks = 14,
        },
    .dt_x = 1.5e-3,
    .dt_k = 5e-3,
    .dt_soft_x = 5e-3,
    .dt_soft_s = 3e-3,
    .sigma_iters = 4,
    .substeps = 1,
    .rod_radius = 0.02,
    .color_a = vec3(0.95, 0.45, 0.2),
    .color_b = vec3(0.25, 0.7, 0.95),
    .normal_scale = 0.08,
    .draw_normals = true,
    .draw_section_spheres = false,
    .sphere_alpha = 0.05,
    .sphere_stride = 2,
    .fair_iters = 0,
    .fair_z_mix = -1,
    .seed_min_gap = 0,
    .reproject_arc = true,
    .log_every = 10,
};

inline const lie_contact_lift_demo_config k_lie_contact_lift_joint_near{
    .scene = lie_lift_scene::near_circles,
    .energy = lie_lift_energy_kind::joint_ls,
    .mobius_reg = albers::mobius_kind::ks,
    .n_per = 16,
    .gap = 0.3,
    .z_bump = 0.12,
    .hook = 0.55,
    .knot_name = "3_1",
    .knot_scale = 1,
    .braid_eps_z = 0.08,
    .kappa0 = 1,
    .kappa_lo = 0.2,
    .kappa_hi = 5,
    .theta = 0.1,
    .beta = 4,
    .mu_geo = 1,
    .lam_contact = 0,
    .lm_lambda = 5e-2,
    .use_lm = true,
    .w_fair = 0.05,
    .w_bar = 1,
    .w_ss = 0.1,
    .p = 2,
    .eps = 1e-4,
    .skip_adjacent = 1,
    .bh_eps = 0.5,
    .use_quad = true,
    .soft =
        {
            .w_m = 1,
            .w_c = 0.35,
            .w_t = 8,
            .w_p = 1,
            .w_f = 0.05,
        },
    .conformal_seifert =
        {
            .solver = albers::conformal_seifert_solver_mode::coupled,
            .frame_mode = albers::conformal_seifert_frame_mode::carried,
            .lam_n = 0.25,
            .w_tp = 1.5,
            .p_tp = 3.5,
            .w_len = 25.0,
            .eps = 1e-3,
            .core_a = 0.08,
            .skip_adjacent = 1,
            .bh_eps = 0.35,
            .use_curvature = true,
            .b_floor = 1e-3,
            .kappa_max = 5.0,
            .mu = 1.0,
            .alpha = 20.0,
            .beta = 8.0,
            .alpha_n = 12.0,
            .arc_length_metric = true,
            .normal_scale = 0.35,
            .dipole_dt = 0.15,
            .seifert_align = 0.05,
            .max_move_frac = 0.15,
            .dmin_floor = 0.04,
            .max_step_abs = 0.12,
            .scale_pin = true,
            .max_backtracks = 14,
        },
    .dt_x = 3e-3,
    .dt_k = 8e-3,
    .dt_soft_x = 5e-3,
    .dt_soft_s = 3e-3,
    .sigma_iters = 4,
    .substeps = 1,
    .rod_radius = 0.02,
    .color_a = vec3(0.95, 0.45, 0.2),
    .color_b = vec3(0.25, 0.7, 0.95),
    .normal_scale = 0.08,
    .draw_normals = true,
    .draw_section_spheres = false,
    .sphere_alpha = 0.05,
    .sphere_stride = 2,
    .fair_iters = 0,
    .fair_z_mix = -1,
    .seed_min_gap = 0,
    .reproject_arc = true,
    .log_every = 15,
};

inline const lie_contact_lift_demo_config k_lie_contact_lift_soft_near{
    .scene = lie_lift_scene::near_circles,
    .energy = lie_lift_energy_kind::soft_sigma,
    .mobius_reg = albers::mobius_kind::ks,
    .n_per = 32,
    .gap = 0.3,
    .z_bump = 0.15,
    .hook = 0.55,
    .knot_name = "3_1",
    .knot_scale = 1,
    .braid_eps_z = 0.08,
    .kappa0 = 2,
    .kappa_lo = 0.5,
    .kappa_hi = 5,
    .theta = 0.1,
    .beta = 4,
    .mu_geo = 1,
    .lam_contact = 0,
    .lm_lambda = 5e-2,
    .use_lm = false,
    .w_fair = 0.05,
    .w_bar = 1,
    .w_ss = 0.1,
    .p = 1,
    .eps = 1e-4,
    .skip_adjacent = 1,
    .bh_eps = 0.5,
    .use_quad = true,
    .soft =
        {
            .w_m = 1,
            .w_c = 0.35,
            .w_t = 8,
            .w_p = 1,
            .w_f = 0.05,
        },
    .conformal_seifert =
        {
            .solver = albers::conformal_seifert_solver_mode::coupled,
            .frame_mode = albers::conformal_seifert_frame_mode::carried,
            .lam_n = 0.25,
            .w_tp = 1.5,
            .p_tp = 3.5,
            .w_len = 25.0,
            .eps = 1e-3,
            .core_a = 0.08,
            .skip_adjacent = 1,
            .bh_eps = 0.35,
            .use_curvature = true,
            .b_floor = 1e-3,
            .kappa_max = 5.0,
            .mu = 1.0,
            .alpha = 20.0,
            .beta = 8.0,
            .alpha_n = 12.0,
            .arc_length_metric = true,
            .normal_scale = 0.35,
            .dipole_dt = 0.15,
            .seifert_align = 0.05,
            .max_move_frac = 0.15,
            .dmin_floor = 0.04,
            .max_step_abs = 0.12,
            .scale_pin = true,
            .max_backtracks = 14,
        },
    .dt_x = 2e-4,
    .dt_k = 5e-3,
    .dt_soft_x = 5e-3,
    .dt_soft_s = 3e-3,
    .sigma_iters = 4,
    .substeps = 2,
    .rod_radius = 0.02,
    .color_a = vec3(0.95, 0.45, 0.2),
    .color_b = vec3(0.25, 0.7, 0.95),
    .normal_scale = 0.08,
    .draw_normals = true,
    .draw_section_spheres = false,
    .sphere_alpha = 0.05,
    .sphere_stride = 3,
    .fair_iters = 0,
    .fair_z_mix = -1,
    .seed_min_gap = 0,
    .reproject_arc = true,
    .log_every = 30,
};

inline const lie_contact_lift_demo_config k_lie_contact_lift_three_term_near{
    .scene = lie_lift_scene::near_circles,
    .energy = lie_lift_energy_kind::three_term,
    .mobius_reg = albers::mobius_kind::ks,
    .n_per = 32,
    .gap = 0.25,
    .z_bump = 0,
    .hook = 0.55,
    .knot_name = "3_1",
    .knot_scale = 1,
    .braid_eps_z = 0.08,
    .kappa0 = 2,
    .kappa_lo = 0.5,
    .kappa_hi = 5,
    .theta = 0.1,
    .beta = 4,
    .mu_geo = 1,
    .lam_contact = 0,
    .lm_lambda = 5e-2,
    .use_lm = false,
    .w_fair = 0.05,
    .w_bar = 1,
    .w_ss = 0.1,
    .p = 2,
    .eps = 1e-4,
    .skip_adjacent = 1,
    .bh_eps = 0.5,
    .use_quad = true,
    .soft =
        {
            .w_m = 1,
            .w_c = 0.35,
            .w_t = 8,
            .w_p = 1,
            .w_f = 0.05,
        },
    .conformal_seifert =
        {
            .solver = albers::conformal_seifert_solver_mode::coupled,
            .frame_mode = albers::conformal_seifert_frame_mode::carried,
            .lam_n = 0.25,
            .w_tp = 1.5,
            .p_tp = 3.5,
            .w_len = 25.0,
            .eps = 1e-3,
            .core_a = 0.08,
            .skip_adjacent = 1,
            .bh_eps = 0.35,
            .use_curvature = true,
            .b_floor = 1e-3,
            .kappa_max = 5.0,
            .mu = 1.0,
            .alpha = 20.0,
            .beta = 8.0,
            .alpha_n = 12.0,
            .arc_length_metric = true,
            .normal_scale = 0.35,
            .dipole_dt = 0.15,
            .seifert_align = 0.05,
            .max_move_frac = 0.15,
            .dmin_floor = 0.04,
            .max_step_abs = 0.12,
            .scale_pin = true,
            .max_backtracks = 14,
        },
    .dt_x = 2e-4,
    .dt_k = 5e-3,
    .dt_soft_x = 5e-3,
    .dt_soft_s = 3e-3,
    .sigma_iters = 4,
    .substeps = 4,
    .rod_radius = 0.02,
    .color_a = vec3(0.95, 0.45, 0.2),
    .color_b = vec3(0.25, 0.7, 0.95),
    .normal_scale = 0.08,
    .draw_normals = true,
    .draw_section_spheres = false,
    .sphere_alpha = 0.05,
    .sphere_stride = 3,
    .fair_iters = 0,
    .fair_z_mix = -1,
    .seed_min_gap = 0,
    .reproject_arc = true,
    .log_every = 30,
};

inline const lie_contact_lift_demo_config k_lie_contact_lift_mobius_catalog{
    .scene = lie_lift_scene::catalog,
    .energy = lie_lift_energy_kind::mobius,
    .mobius_reg = albers::mobius_kind::ks,
    .n_per = 128, ///< sparse seeds lose over/under under fair+downsample
    .gap = 0.3,
    .z_bump = 0,
    .hook = 0.55,
    .knot_name = "5_2",
    .knot_scale = 1,
    .braid_eps_z = 0, ///< auto: 1.1 * rod_radius (braid_planar policy)
    .kappa0 = 1,
    .kappa_lo = 0.15,
    .kappa_hi = 6,
    .theta = 0.1,
    .beta = 4,
    .mu_geo = 1,
    .lam_contact = 0,
    .lm_lambda = 5e-2,
    .use_lm = false,
    .w_fair = 0.05,
    .w_bar = 1,
    .w_ss = 0.1,
    .p = 4, ///< chord wall 1/r^4 — steeper than Möbius 1/r², holds braid locks
    .eps = 1e-4,
    .skip_adjacent = 1, ///< feel next-nearest; skip=2 let helix contacts soft
    .bh_eps = 0.2, ///< tighter θ ⇒ near-field leaf exact on helix contacts
    .use_quad = true,
    .soft =
        {
            .w_m = 1,
            .w_c = 0.35,
            .w_t = 8,
            .w_p = 1,
            .w_f = 0.05,
        },
    .conformal_seifert =
        {
            .solver = albers::conformal_seifert_solver_mode::coupled,
            .frame_mode = albers::conformal_seifert_frame_mode::carried,
            .lam_n = 0.25,
            .w_tp = 1.5,
            .p_tp = 3.5,
            .w_len = 25.0,
            .eps = 1e-3,
            .core_a = 0.08,
            .skip_adjacent = 1,
            .bh_eps = 0.35,
            .use_curvature = true,
            .b_floor = 1e-3,
            .kappa_max = 5.0,
            .mu = 1.0,
            .alpha = 20.0,
            .beta = 8.0,
            .alpha_n = 12.0,
            .arc_length_metric = true,
            .normal_scale = 0.35,
            .dipole_dt = 0.15,
            .seifert_align = 0.05,
            .max_move_frac = 0.15,
            .dmin_floor = 0.04,
            .max_step_abs = 0.12,
            .scale_pin = true,
            .max_backtracks = 14,
        },
    .dt_x = 2e-3, ///< p=4 wall: larger dt Armijo-rejects and freezes
    .dt_k = 0,
    .dt_soft_x = 5e-3,
    .dt_soft_s = 3e-3,
    .sigma_iters = 4,
    .substeps = 1,
    .rod_radius = 0.02,
    .color_a = vec3(0.95, 0.45, 0.2),
    .color_b = vec3(0.25, 0.7, 0.95),
    .normal_scale = 0.08,
    .draw_normals = true,
    .draw_section_spheres = false,
    .sphere_alpha = 0.05,
    .sphere_stride = 2,
    .fair_iters = 80,
    .fair_z_mix = 0.08, ///< framed: normal-plane mix (tangent still ~0.55)
    .seed_min_gap = 0, ///< auto: 4 * rod_radius after scale
    .reproject_arc = true,
    .log_every = 10,
};

inline const lie_contact_lift_demo_config k_lie_contact_lift_mobius_near{
    .scene = lie_lift_scene::near_circles,
    .energy = lie_lift_energy_kind::mobius,
    .mobius_reg = albers::mobius_kind::ks,
    .n_per = 16,
    .gap = 0.3,
    .z_bump = 0.12,
    .hook = 0.55,
    .knot_name = "3_1",
    .knot_scale = 1,
    .braid_eps_z = 0.08,
    .kappa0 = 1,
    .kappa_lo = 0.2,
    .kappa_hi = 5,
    .theta = 0.1,
    .beta = 4,
    .mu_geo = 1,
    .lam_contact = 0,
    .lm_lambda = 5e-2,
    .use_lm = false,
    .w_fair = 0.05,
    .w_bar = 1,
    .w_ss = 0.1,
    .p = 2,
    .eps = 1e-4,
    .skip_adjacent = 1,
    .bh_eps = 0.5,
    .use_quad = true,
    .soft =
        {
            .w_m = 1,
            .w_c = 0.35,
            .w_t = 8,
            .w_p = 1,
            .w_f = 0.05,
        },
    .conformal_seifert =
        {
            .solver = albers::conformal_seifert_solver_mode::coupled,
            .frame_mode = albers::conformal_seifert_frame_mode::carried,
            .lam_n = 0.25,
            .w_tp = 1.5,
            .p_tp = 3.5,
            .w_len = 25.0,
            .eps = 1e-3,
            .core_a = 0.08,
            .skip_adjacent = 1,
            .bh_eps = 0.35,
            .use_curvature = true,
            .b_floor = 1e-3,
            .kappa_max = 5.0,
            .mu = 1.0,
            .alpha = 20.0,
            .beta = 8.0,
            .alpha_n = 12.0,
            .arc_length_metric = true,
            .normal_scale = 0.35,
            .dipole_dt = 0.15,
            .seifert_align = 0.05,
            .max_move_frac = 0.15,
            .dmin_floor = 0.04,
            .max_step_abs = 0.12,
            .scale_pin = true,
            .max_backtracks = 14,
        },
    .dt_x = 1e-2,
    .dt_k = 0,
    .dt_soft_x = 5e-3,
    .dt_soft_s = 3e-3,
    .sigma_iters = 4,
    .substeps = 1,
    .rod_radius = 0.02,
    .color_a = vec3(0.95, 0.45, 0.2),
    .color_b = vec3(0.25, 0.7, 0.95),
    .normal_scale = 0.08,
    .draw_normals = true,
    .draw_section_spheres = false,
    .sphere_alpha = 0.05,
    .sphere_stride = 2,
    .fair_iters = 0,
    .fair_z_mix = -1,
    .seed_min_gap = 0,
    .reproject_arc = true,
    .log_every = 15,
};

/// Doyle–Schramm cosine regularizer (no arc integral) — A/B vs KS.
inline const lie_contact_lift_demo_config k_lie_contact_lift_mobius_cosine_catalog =
    [] {
      auto c = k_lie_contact_lift_mobius_catalog;
      c.mobius_reg = albers::mobius_kind::cosine;
      // BH on 1/r²; cosφ/r² correction stays dense.
      return c;
    }();

/// Chord barrier on `lie_sphere_tree` + equal-arc (KS arc term constant).
inline const lie_contact_lift_demo_config k_lie_contact_lift_mobius_chord_catalog =
    [] {
      auto c = k_lie_contact_lift_mobius_catalog;
      c.mobius_reg = albers::mobius_kind::chord;
      // Keep catalog bh_eps / p (do not reset to 0.5 — that softens the wall).
      c.reproject_arc = true;
      return c;
    }();

/// Chord-normal TP Lie leaves + G contact (Douglas H^{1/2} step).
inline const lie_contact_lift_demo_config k_lie_contact_lift_tp_chord_catalog{
    .scene = lie_lift_scene::catalog,
    .energy = lie_lift_energy_kind::tp_chord,
    .mobius_reg = albers::mobius_kind::ks,
    .n_per = 64, ///< FD ∇ is O(N³); Douglas dense on N
    .gap = 0.3,
    .z_bump = 0,
    .hook = 0.55,
    .knot_name = "5_2",
    .knot_scale = 1,
    .braid_eps_z = 0,
    .kappa0 = 1,
    .kappa_lo = 0.15,
    .kappa_hi = 6,
    .theta = 0.1,
    .beta = 4, ///< pair weight |d|^{4−β}; β=4 ⇒ w=ws·wt
    .mu_geo = 1,
    .lam_contact = 0.25, ///< Lie G=−⟨Σ,Σ⟩ wall
    .lm_lambda = 5e-2,
    .use_lm = false,
    .w_fair = 0.05,
    .w_bar = 1,
    .w_ss = 0.1,
    .p = 4, ///< alias of beta for tp_chord pair weights
    .eps = 1e-4,
    .skip_adjacent = 1,
    .bh_eps = 0.35,
    .use_quad = true,
    .soft =
        {
            .w_m = 1,
            .w_c = 0.35,
            .w_t = 8,
            .w_p = 1,
            .w_f = 0.05,
        },
    .conformal_seifert =
        {
            .solver = albers::conformal_seifert_solver_mode::coupled,
            .frame_mode = albers::conformal_seifert_frame_mode::carried,
            .lam_n = 0.25,
            .w_tp = 1.5,
            .p_tp = 3.5,
            .w_len = 25.0,
            .eps = 1e-3,
            .core_a = 0.08,
            .skip_adjacent = 1,
            .bh_eps = 0.35,
            .use_curvature = true,
            .b_floor = 1e-3,
            .kappa_max = 5.0,
            .mu = 1.0,
            .alpha = 20.0,
            .beta = 8.0,
            .alpha_n = 12.0,
            .arc_length_metric = true,
            .normal_scale = 0.35,
            .dipole_dt = 0.15,
            .seifert_align = 0.05,
            .max_move_frac = 0.15,
            .dmin_floor = 0.04,
            .max_step_abs = 0.12,
            .scale_pin = true,
            .max_backtracks = 14,
        },
    .dt_x = 5e-3,
    .dt_k = 0,
    .dt_soft_x = 5e-3,
    .dt_soft_s = 3e-3,
    .sigma_iters = 4,
    .substeps = 1,
    .rod_radius = 0.02,
    .color_a = vec3(0.95, 0.45, 0.2),
    .color_b = vec3(0.25, 0.7, 0.95),
    .normal_scale = 0.08,
    .draw_normals = true,
    .draw_section_spheres = false,
    .sphere_alpha = 0.05,
    .sphere_stride = 2,
    .fair_iters = 80,
    .fair_z_mix = 0.08,
    .seed_min_gap = 0,
    .reproject_arc = true,
    .log_every = 5,
};

/// Conformal SO(4,2) dipole (K_T + λ K_n + w_tp K_TP + E_len) + O(N) Seifert 2D manifold.
inline const lie_contact_lift_demo_config k_lie_contact_lift_conformal_seifert_catalog{
    .scene = lie_lift_scene::catalog,
    .energy = lie_lift_energy_kind::conformal_seifert,
    .mobius_reg = albers::mobius_kind::ks,
    .n_per = 80,
    .gap = 0.3,
    .z_bump = 0,
    .hook = 0.55,
    .knot_name = "5_2",
    .knot_scale = 1,
    .braid_eps_z = 0.08,
    .kappa0 = 1,
    .kappa_lo = 0.15,
    .kappa_hi = 6,
    .theta = 0.1,
    .beta = 4,
    .mu_geo = 1,
    .lam_contact = 0.25,
    .lm_lambda = 5e-2,
    .use_lm = false,
    .w_fair = 0.05,
    .w_bar = 1,
    .w_ss = 0.1,
    .p = 4,
    .eps = 1e-3,
    .skip_adjacent = 1,
    .bh_eps = 0.35,
    .use_quad = true,
    .soft =
        {
            .w_m = 1,
            .w_c = 0.35,
            .w_t = 8,
            .w_p = 1,
            .w_f = 0.05,
        },
    .conformal_seifert =
        {
            .solver = albers::conformal_seifert_solver_mode::coupled,
            .frame_mode = albers::conformal_seifert_frame_mode::carried,
            .lam_n = 0.25,
            .w_tp = 1.5,
            .p_tp = 3.5,
            .w_len = 25.0,
            .eps = 1e-3,
            .core_a = 0.08,
            .skip_adjacent = 1,
            .bh_eps = 0.35,
            .use_curvature = true,
            .b_floor = 1e-3,
            .kappa_max = 5.0,
            .mu = 1.0,
            .alpha = 20.0,
            .beta = 8.0,
            .alpha_n = 12.0,
            .arc_length_metric = true,
            .normal_scale = 0.35,
            .dipole_dt = 0.15,
            .seifert_align = 0.05,
            .max_move_frac = 0.15,
            .dmin_floor = 0.04,
            .max_step_abs = 0.12,
            .scale_pin = true,
            .max_backtracks = 14,
        },
    .dt_x = 5e-3,
    .dt_k = 0,
    .dt_soft_x = 5e-3,
    .dt_soft_s = 3e-3,
    .sigma_iters = 4,
    .substeps = 2,
    .rod_radius = 0.02,
    .color_a = vec3(0.95, 0.45, 0.2),
    .color_b = vec3(0.25, 0.7, 0.95),
    .normal_scale = 0.08,
    .draw_normals = true,
    .draw_section_spheres = false,
    .sphere_alpha = 0.05,
    .sphere_stride = 2,
    .fair_iters = 80,
    .fair_z_mix = 0.08,
    .seed_min_gap = 0,
    .reproject_arc = false,
    .log_every = 5,
};

inline const lie_contact_lift_demo_config k_lie_contact_lift_near =
    k_lie_contact_lift_mobius_near;

inline const lie_contact_lift_demo_config k_lie_contact_lift_hopf =
    k_lie_contact_lift_joint_hopf;

/// Active Vermeer preset: still `tp_chord` until adjoint `E_G` C++ lands
/// (`scripts/sympy/lie_rolling_willmore.py` — DS on Σ; chord / fit+contact demoted).
inline const lie_contact_lift_demo_config k_lie_contact_lift_active =
    k_lie_contact_lift_tp_chord_catalog;

/// Joint LS / three-term / soft-σ flow on a polygonal knot (1 or 2 components).
class lie_contact_lift_demo {
public:
  using ptr = std::shared_ptr<lie_contact_lift_demo>;

  static ptr create(const lie_contact_lift_demo_config &cfg =
                        k_lie_contact_lift_active) {
    return std::make_shared<lie_contact_lift_demo>(cfg);
  }

  explicit lie_contact_lift_demo(
      const lie_contact_lift_demo_config &cfg = k_lie_contact_lift_active)
      : _cfg(cfg), _draw_section_spheres(cfg.draw_section_spheres) {
    open_demo_log("dump/lie_contact_lift_demo.log");
    reset_scene();
  }

  const lie_contact_lift_demo_config &config() const { return _cfg; }
  void toggle_section_spheres() {
    _draw_section_spheres.store(!_draw_section_spheres.load());
  }
  bool draw_section_spheres() const { return _draw_section_spheres.load(); }
  int n_per() const { return _n0; }
  const std::vector<vec3> &x() const { return _x; }
  const std::vector<vec3> &N() const { return _N; }
  const std::vector<real> &kappa() const { return _kappa; }
  const std::vector<vec3> &centers() const { return _c; }
  const std::vector<real> &radii() const { return _r; }

  void reset_scene() {
    _n0 = std::max(4, _cfg.n_per);
    _single = false;
    switch (_cfg.scene) {
    case lie_lift_scene::hopf_link:
      hopf_link_circles(_n0, _x, _N);
      break;
    case lie_lift_scene::catalog: {
      // Match braid_planar / circle_bundle: eps_z = rod_radius * 1.1.
      const real ez =
          _cfg.braid_eps_z > real(0)
              ? _cfg.braid_eps_z
              : (real(1.1) * _cfg.rod_radius);
      catalog_knot(_cfg.knot_name, _n0, _cfg.knot_scale, ez, _cfg.fair_iters,
                   _x, _N, _single, _cfg.fair_z_mix);
      if (_single)
        _n0 = static_cast<int>(_x.size());
      break;
    }
    case lie_lift_scene::hooked:
      hooked_circles(_n0, _cfg.gap, _cfg.hook, _x, _N);
      break;
    case lie_lift_scene::near_circles:
    default:
      two_near_circles(_n0, _cfg.gap, _cfg.z_bump, _x, _N);
      break;
    }
    {
      const real gap =
          _cfg.seed_min_gap > real(0)
              ? _cfg.seed_min_gap
              : ((_cfg.scene == lie_lift_scene::catalog)
                     ? (real(4) * _cfg.rod_radius) // tube+tube + air; 2.2r was flush
                     : real(0));
      if (gap > real(0))
        inflate_self_gap(_x, energy_n0(), _cfg.skip_adjacent, gap);
    }
    if (_cfg.energy == lie_lift_energy_kind::joint_ls) {
      _kappa = albers::lie_tp_best_fit_k(_x, energy_n0(), _cfg.beta,
                                         _cfg.skip_adjacent);
      for (real &k : _kappa)
        k = std::clamp(k, _cfg.kappa_lo, _cfg.kappa_hi);
      ensure_normals();
    } else if (_cfg.energy == lie_lift_energy_kind::mobius ||
               _cfg.energy == lie_lift_energy_kind::tp_chord) {
      _kappa.assign(_x.size(), real(0));
      ensure_normals();
    } else if (_cfg.energy == lie_lift_energy_kind::conformal_seifert) {
      _kappa.assign(_x.size(), real(0));
      _cs_r0 = albers::detail_cs::rms_radius(_x);
      _cs_n_edge =
          albers::conformal_seifert_init_edge_normals_bishop(_x, energy_n0());
      _cs_prev_seifert_n.clear();
      sync_conformal_seifert_normals();
    } else {
      _kappa.assign(_x.size(), _cfg.kappa0);
      fill_ell();
      if (_cfg.energy == lie_lift_energy_kind::soft_sigma)
        init_soft_covering();
      else
        refresh_normals_centroid();
    }
    sync_rods();
    _frame = 0;
    log_state("reset");
  }

  void step(int frame) {
    _frame = frame;
    if (_cfg.energy == lie_lift_energy_kind::mobius)
      step_mobius();
    else if (_cfg.energy == lie_lift_energy_kind::tp_chord)
      step_tp_chord();
    else if (_cfg.energy == lie_lift_energy_kind::conformal_seifert)
      step_conformal_seifert();
    else if (_cfg.energy == lie_lift_energy_kind::joint_ls)
      step_joint_ls();
    else if (_cfg.energy == lie_lift_energy_kind::soft_sigma)
      step_soft();
    else
      step_three_term();
    sync_rods();
    if (_cfg.log_every > 0 && frame % _cfg.log_every == 0)
      log_state("frame");
  }

  void debug_draw() {
    if (_cfg.draw_normals) {
      if (_cfg.energy != lie_lift_energy_kind::conformal_seifert)
        ensure_normals();
      for (size_t i = 0; i < _x.size(); ++i) {
        const vec4 col = component_color(i, real(1));
        geometry_logger::line(_x[i], _x[i] + _cfg.normal_scale * _N[i], col);
      }
    }
    if (_draw_section_spheres.load()) {
      if (_cfg.energy == lie_lift_energy_kind::soft_sigma) {
        for (size_t i = 0; i < _c.size(); ++i) {
          const real rad = std::abs(_r[i]);
          if (!(rad > real(1e-6)))
            continue;
          geometry_logger::sphere(_c[i], rad,
                                  component_color(i, _cfg.sphere_alpha));
        }
      } else {
        // joint_ls / three_term: faint canal spheres (stride + low alpha).
        ensure_normals();
        const int stride = std::max(1, _cfg.sphere_stride);
        for (size_t i = 0; i < _x.size(); i += static_cast<size_t>(stride)) {
          const real k = _kappa[i];
          if (!(std::abs(k) > real(1e-6)))
            continue;
          const real rad = real(1) / k;
          const vec3 ctr = _x[i] + rad * _N[i];
          geometry_logger::sphere(ctr, std::abs(rad),
                                  component_color(i, _cfg.sphere_alpha));
        }
      }
    }
  }

  mesh_snapshot rod_mesh() const {
    mesh_snapshot out =
        make_rod_mesh_snapshot(*_rod_a, _cfg.color_a, /*section_count=*/16);
    if (_rod_b) {
      mesh_snapshot b =
          make_rod_mesh_snapshot(*_rod_b, _cfg.color_b, /*section_count=*/16);
      const uint32_t base = static_cast<uint32_t>(out.positions.size());
      out.positions.insert(out.positions.end(), b.positions.begin(),
                           b.positions.end());
      out.colors.insert(out.colors.end(), b.colors.begin(), b.colors.end());
      for (uint32_t idx : b.indices)
        out.indices.push_back(base + idx);
    }
    return out;
  }

  rod_snapshot rod_polyline() const {
    rod_snapshot snap;
    auto emit = [&](const asawa::rod::rod &R, const vec3 &col) {
      const auto part = make_rod_snapshot(R, col);
      snap.positions.insert(snap.positions.end(), part.positions.begin(),
                            part.positions.end());
      snap.colors.insert(snap.colors.end(), part.colors.begin(),
                         part.colors.end());
    };
    emit(*_rod_a, _cfg.color_a);
    if (_rod_b)
      emit(*_rod_b, _cfg.color_b);
    return snap;
  }

private:
  /// Energy/API `n0`: 0 = single closed component; else two rings of size `_n0`.
  int energy_n0() const { return _single ? 0 : _n0; }

  const char *scene_name() const {
    switch (_cfg.scene) {
    case lie_lift_scene::hopf_link:
      return "hopf";
    case lie_lift_scene::catalog:
      return _cfg.knot_name.c_str();
    case lie_lift_scene::hooked:
      return "hooked";
    case lie_lift_scene::near_circles:
      return "near_circles";
    }
    return "unknown";
  }

  vec4 component_color(size_t i, real alpha) const {
    const vec3 &rgb = (_single || i < static_cast<size_t>(_n0)) ? _cfg.color_a
                                                               : _cfg.color_b;
    return vec4(rgb[0], rgb[1], rgb[2], alpha);
  }

  std::string energy_name() const {
    switch (_cfg.energy) {
    case lie_lift_energy_kind::mobius:
      return "mobius";
    case lie_lift_energy_kind::tp_chord:
      return "tp_chord";
    case lie_lift_energy_kind::joint_ls:
      return "joint_ls";
    case lie_lift_energy_kind::soft_sigma:
      return "soft_sigma";
    case lie_lift_energy_kind::three_term:
      return "three_term";
    case lie_lift_energy_kind::conformal_seifert:
      return "conformal_seifert";
    }
    return "unknown";
  }

  void log_state(const char *tag) {
    const char *scene = scene_name();
    if (_cfg.energy == lie_lift_energy_kind::conformal_seifert) {
      const auto ev = albers::conformal_seifert_energy_and_grad(
          _x, _cs_n_edge, _cfg.conformal_seifert, energy_n0(), false);
      const real dmin = albers::conformal_seifert_min_seg_distance(
          _x, energy_n0(), std::max(2, _cfg.conformal_seifert.skip_adjacent + 1));
      const real wr = _single ? albers::conformal_seifert_writhe(_x) : real(0);
      demo_log() << "[lie_lift] " << tag << " energy=conformal_seifert scene="
                 << scene << " n=" << _n0 << " E=" << ev.E
                 << " E_T=" << ev.E_T << " E_n=" << ev.E_n
                 << " E_tp=" << ev.E_tp << " E_len=" << ev.E_len
                 << " dmin=" << dmin << " Wr=" << wr << "\n";
      std::cout << "[lie_lift] " << tag << " conformal_seifert E=" << ev.E
                << " E_T=" << ev.E_T << " E_n=" << ev.E_n
                << " dmin=" << dmin << " Wr=" << wr << "\n";
    } else if (_cfg.energy == lie_lift_energy_kind::tp_chord) {
      // Dense merit (Armijo); BH is the fast oracle for large n.
      const real E = albers::lie_tp_chord_energy(
          _x, energy_n0(), _cfg.skip_adjacent, _cfg.beta, _cfg.lam_contact);
      const real gap = component_gap();
      demo_log() << "[lie_lift] " << tag << " energy=tp_chord scene=" << scene
                 << " n=" << _n0 << " E=" << E << " gap=" << gap
                 << " thick=" << (real(2) * _cfg.rod_radius) << "\n";
      std::cout << "[lie_lift] " << tag << " tp_chord E=" << E
                << " gap=" << gap << " (2r=" << (real(2) * _cfg.rod_radius)
                << ")\n";
    } else if (_cfg.energy == lie_lift_energy_kind::mobius) {
      // Log dense merit (same as Armijo) — BH monopole E can look flat.
      const real E = albers::mobius_energy(
          _x, _cfg.mobius_reg, energy_n0(), _cfg.skip_adjacent, real(0),
          _cfg.eps, _cfg.use_quad, _cfg.p);
      const real gap = component_gap();
      const char *reg =
          _cfg.mobius_reg == albers::mobius_kind::cosine ? "cosine"
          : _cfg.mobius_reg == albers::mobius_kind::chord  ? "chord_bh"
                                                          : "ks";
      demo_log() << "[lie_lift] " << tag << " energy=" << energy_name()
                 << " reg=" << reg << " scene=" << scene << " n=" << _n0
                 << " E=" << E << " gap=" << gap
                 << " thick=" << (real(2) * _cfg.rod_radius) << "\n";
      std::cout << "[lie_lift] " << tag << " reg=" << reg << " E=" << E
                << " gap=" << gap << " (2r=" << (real(2) * _cfg.rod_radius)
                << ")\n";
    } else if (_cfg.energy == lie_lift_energy_kind::joint_ls) {
      const auto E = joint_ls_energy();
      const real gap = component_gap();
      const real contact_term = _cfg.lam_contact * E.contact;
      demo_log() << "[lie_lift] " << tag << " energy=" << energy_name()
                 << " scene=" << scene << " n=" << _n0 << " E=" << E.E
                 << " fit=" << E.fit << " geo=" << E.geo
                 << " local=" << E.local << " contact=" << E.contact
                 << " lam*contact=" << contact_term << " lam=" << _cfg.lam_contact
                 << " gap=" << gap
                 << " thick=" << (real(2) * _cfg.rod_radius)
                 << " kavg=" << kappa_avg() << "\n";
      std::cout << "[lie_lift] " << tag << " E=" << E.E << " fit=" << E.fit
                << " geo=" << E.geo << " contact=" << E.contact
                << " λC=" << contact_term << " gap=" << gap
                << " (2r=" << (real(2) * _cfg.rod_radius) << ")"
                << " kavg=" << kappa_avg() << "\n";
    } else if (_cfg.energy == lie_lift_energy_kind::soft_sigma) {
      const auto E = soft_energy();
      demo_log() << "[lie_lift] " << tag << " energy=" << energy_name()
                 << " scene=" << scene << " n=" << _n0 << " E=" << E.total
                 << " mobius=" << E.mobius << " contact=" << E.contact
                 << " target=" << E.target << " gap=" << component_gap()
                 << "\n";
      std::cout << "[lie_lift] " << tag << " E=" << E.total
                << " M=" << E.mobius << " gap=" << component_gap() << "\n";
    } else {
      const auto E = three_term_energy();
      demo_log() << "[lie_lift] " << tag << " energy=" << energy_name()
                 << " scene=" << scene << " n=" << _n0 << " E=" << E.total
                 << " fair=" << E.fair << " bar=" << E.bar << " ss=" << E.ss
                 << " gap=" << component_gap() << " kavg=" << kappa_avg()
                 << "\n";
      std::cout << "[lie_lift] " << tag << " E=" << E.total
                << " gap=" << component_gap() << "\n";
    }
  }

  albers::lie_tp_parts joint_ls_energy() const {
    return albers::lie_tp_energy(_x, _kappa, energy_n0(), _cfg.beta,
                                 _cfg.skip_adjacent, _cfg.mu_geo,
                                 _cfg.lam_contact);
  }

  albers::lie_lift_energy_parts three_term_energy() const {
    return albers::lie_lift_energy_total_bh(
        _x, _N, _kappa, _ell, _cfg.w_fair, _cfg.w_bar, _cfg.w_ss, _cfg.p,
        _cfg.eps, _cfg.skip_adjacent, energy_n0(), _cfg.bh_eps, _cfg.use_quad);
  }

  albers::lie_soft_sigma_parts soft_energy() const {
    return albers::lie_soft_sigma_energy(
        _x, _c, _r, energy_n0(), _cfg.theta, _cfg.soft, _cfg.p, _cfg.eps,
        _cfg.skip_adjacent, _cfg.bh_eps, _cfg.use_quad);
  }

  void sync_conformal_seifert_normals() {
    if (_cs_prev_seifert_n.size() == _x.size() &&
        _cfg.conformal_seifert.frame_mode ==
            albers::conformal_seifert_frame_mode::seifert) {
      _N = _cs_prev_seifert_n;
    } else if (_cs_n_edge.size() == _x.size()) {
      _N = _cs_n_edge;
    } else {
      ensure_normals();
    }
  }

  void step_conformal_seifert() {
    for (int s = 0; s < _cfg.substeps; ++s) {
      albers::conformal_seifert_step(_x, _cs_n_edge, _cs_prev_seifert_n, _cs_r0,
                                     _cfg.conformal_seifert, energy_n0());
    }
    sync_conformal_seifert_normals();
  }

  void step_mobius() {
    const real tube = real(2) * _cfg.rod_radius;
    for (int s = 0; s < _cfg.substeps; ++s) {
      // Tube floor only. Steep p=4 needs a small move cap or Armijo freezes.
      albers::mobius_flow_step(_x, energy_n0(), _cfg.dt_x, _cfg.skip_adjacent,
                               20, _cfg.mobius_reg, _cfg.bh_eps, _cfg.eps,
                               _cfg.use_quad, real(0), real(0.08), tube,
                               _cfg.p);
      // Chord has no bending: hairpin loops/kinks are invisible unless they
      // contact. Framed fair filters them; tangent-heavy so braid locks keep
      // radius (same split as catalog seed fair).
      fair_mobius_kinks(tube);
      // Equal-arc every step slides samples around the knot (looks like
      // precession). Fair already equalizes edges — reproject sparsely.
      if (_cfg.reproject_arc && (_frame % 10 == 0) && s == 0) {
        const std::vector<vec3> stash = _x;
        const real rms_pre = albers::mobius_rms_radius(_x);
        const real g_pre =
            albers::mobius_min_self_gap(_x, energy_n0(), _cfg.skip_adjacent);
        const real E_pre = albers::mobius_energy(
            _x, _cfg.mobius_reg, energy_n0(), _cfg.skip_adjacent, real(0),
            _cfg.eps, _cfg.use_quad, _cfg.p);
        reproject_arc_length();
        // Hold the flow's size gauge (p>2 chord otherwise drifts up).
        albers::mobius_center_and_scale(_x, rms_pre);
        const real g_post =
            albers::mobius_min_self_gap(_x, energy_n0(), _cfg.skip_adjacent);
        // Revert on tube tunnel, gap collapse, or dense-merit ascent
        // (resample spikes were undoing Armijo past the ~11k plateau).
        if (g_post < tube || g_post < real(0.5) * g_pre)
          _x = stash;
        else {
          const real E_post = albers::mobius_energy(
              _x, _cfg.mobius_reg, energy_n0(), _cfg.skip_adjacent, real(0),
              _cfg.eps, _cfg.use_quad, _cfg.p);
          if (E_post > E_pre * real(1.02))
            _x = stash;
        }
      }
    }
    ensure_normals();
  }

  void step_tp_chord() {
    const real tube = real(2) * _cfg.rod_radius;
    const real lam = _cfg.lam_contact;
    const real beta = _cfg.beta;
    for (int s = 0; s < _cfg.substeps; ++s) {
      albers::lie_tp_chord_flow_step(_x, energy_n0(), _cfg.dt_x,
                                     _cfg.skip_adjacent, beta, 12, true, lam);
      // Soft framed fair — allow larger E bump so U/kinks can dissolve.
      fair_kinks_guarded(tube, /*tp_chord=*/true);
      if (_cfg.reproject_arc && (_frame % 10 == 0) && s == 0) {
        const std::vector<vec3> stash = _x;
        const real rms_pre = albers::mobius_rms_radius(_x);
        const real g_pre =
            albers::mobius_min_self_gap(_x, energy_n0(), _cfg.skip_adjacent);
        const real E_pre = albers::lie_tp_chord_energy(
            _x, energy_n0(), _cfg.skip_adjacent, beta, lam);
        reproject_arc_length();
        albers::mobius_center_and_scale(_x, rms_pre);
        const real g_post =
            albers::mobius_min_self_gap(_x, energy_n0(), _cfg.skip_adjacent);
        if (g_post < tube || g_post < real(0.5) * g_pre)
          _x = stash;
        else {
          const real E_post = albers::lie_tp_chord_energy(
              _x, energy_n0(), _cfg.skip_adjacent, beta, lam);
          if (E_post > E_pre * real(1.05))
            _x = stash;
        }
      }
    }
    ensure_normals();
  }

  /// Per-step framed fair on each component. Strong along tangent, weak in
  /// the normal plane — dissolves polygonal hairpins without unlocking coil.
  void fair_mobius_kinks(real tube) { fair_kinks_guarded(tube, false); }

  void fair_kinks_guarded(real tube, bool tp_chord) {
    const std::vector<vec3> stash = _x;
    const real rms_pre = albers::mobius_rms_radius(_x);
    const real g_pre =
        albers::mobius_min_self_gap(_x, energy_n0(), _cfg.skip_adjacent);
    const real E_pre =
        tp_chord ? albers::lie_tp_chord_energy(
                       _x, energy_n0(), _cfg.skip_adjacent, _cfg.beta,
                       _cfg.lam_contact)
                 : albers::mobius_energy(_x, _cfg.mobius_reg, energy_n0(),
                                         _cfg.skip_adjacent, real(0), _cfg.eps,
                                         _cfg.use_quad, _cfg.p);
    // Slightly stronger normal mix than seed fair — stuck hairpins need it.
    const real mix_n = std::max(
        _cfg.fair_z_mix >= real(0) ? _cfg.fair_z_mix : real(0.08), real(0.15));
    constexpr int k_iters = 8;
    constexpr real k_mix_t = real(0.65);
    if (_single) {
      fair_closed_framed(_x, k_iters, k_mix_t, mix_n);
    } else {
      std::vector<vec3> a(_x.begin(), _x.begin() + _n0);
      std::vector<vec3> b(_x.begin() + _n0, _x.end());
      fair_closed_framed(a, k_iters, k_mix_t, mix_n);
      fair_closed_framed(b, k_iters, k_mix_t, mix_n);
      _x = std::move(a);
      _x.insert(_x.end(), b.begin(), b.end());
    }
    albers::mobius_center_and_scale(_x, rms_pre);
    const real g_post =
        albers::mobius_min_self_gap(_x, energy_n0(), _cfg.skip_adjacent);
    if (g_post < tube || g_post < real(0.5) * g_pre) {
      _x = stash;
      return;
    }
    const real E_post =
        tp_chord ? albers::lie_tp_chord_energy(
                       _x, energy_n0(), _cfg.skip_adjacent, _cfg.beta,
                       _cfg.lam_contact)
                 : albers::mobius_energy(_x, _cfg.mobius_reg, energy_n0(),
                                         _cfg.skip_adjacent, real(0), _cfg.eps,
                                         _cfg.use_quad, _cfg.p);
    // Fair may raise energy while killing a kink / U; allow a wider bump.
    if (E_post > E_pre * (tp_chord ? real(1.25) : real(1.08)))
      _x = stash;
  }

  void step_joint_ls() {
    for (int s = 0; s < _cfg.substeps; ++s) {
      if (_cfg.use_lm) {
        albers::lie_tp_lm_step(_x, _kappa, energy_n0(), _cfg.beta, _cfg.mu_geo,
                               _cfg.lam_contact, _cfg.lm_lambda, _cfg.kappa_lo,
                               _cfg.kappa_hi, _cfg.skip_adjacent);
      } else {
        albers::lie_tp_flow_step(_x, _kappa, energy_n0(), _cfg.beta,
                                 _cfg.mu_geo, _cfg.lam_contact, _cfg.dt_x,
                                 _cfg.dt_k, _cfg.kappa_lo, _cfg.kappa_hi,
                                 _cfg.skip_adjacent);
      }
      if (_cfg.reproject_arc)
        reproject_arc_length();
    }
    ensure_normals();
  }


  /// Equal-arc-length re-sample per component (keeps topology, kills collapse).
  /// Keeps the live `κ` (clamped) — resetting to `κ*` every step zeroed the
  /// TP fit residual that carries the near-collision wall.
  void reproject_arc_length() {
    if (_single) {
      std::vector<vec3> y;
      resample_closed(_x, static_cast<int>(_x.size()), y);
      if (!y.empty())
        _x = std::move(y);
    } else {
      std::vector<vec3> a(_x.begin(), _x.begin() + _n0);
      std::vector<vec3> b(_x.begin() + _n0, _x.end());
      std::vector<vec3> aa, bb;
      resample_closed(a, _n0, aa);
      resample_closed(b, _n0, bb);
      if (!aa.empty() && !bb.empty()) {
        _x = std::move(aa);
        _x.insert(_x.end(), bb.begin(), bb.end());
      }
    }
    if (_kappa.size() != _x.size()) {
      _kappa = albers::lie_tp_best_fit_k(_x, energy_n0(), _cfg.beta,
                                         _cfg.skip_adjacent);
    }
    for (real &k : _kappa)
      k = std::clamp(k, _cfg.kappa_lo, _cfg.kappa_hi);
  }

  void step_three_term() {
    using albers::lie_lift_grads_total_bh;
    for (int s = 0; s < _cfg.substeps; ++s) {
      const auto g = lie_lift_grads_total_bh(
          _x, _N, _kappa, _ell, _cfg.w_fair, _cfg.w_bar, _cfg.w_ss, _cfg.p,
          _cfg.eps, _cfg.skip_adjacent, energy_n0(), _cfg.bh_eps, 1e-5,
          _cfg.use_quad);
      const int n = static_cast<int>(_x.size());
      for (int i = 0; i < n; ++i) {
        _x[static_cast<size_t>(i)] -= _cfg.dt_x * g.gx[static_cast<size_t>(i)];
        _kappa[static_cast<size_t>(i)] = std::clamp(
            _kappa[static_cast<size_t>(i)] -
                _cfg.dt_k * g.gk[static_cast<size_t>(i)],
            _cfg.kappa_lo, _cfg.kappa_hi);
      }
      refresh_normals_centroid();
      fill_ell();
    }
  }

  void step_soft() {
    for (int s = 0; s < _cfg.substeps; ++s) {
      albers::lie_soft_sigma_flow_step(
          _x, _c, _r, energy_n0(), _cfg.theta, _cfg.dt_soft_x, _cfg.dt_soft_s,
          _cfg.sigma_iters, _cfg.soft, _cfg.p, _cfg.eps, _cfg.skip_adjacent,
          _cfg.bh_eps);
    }
    ensure_normals();
  }

  void init_soft_covering() {
    albers::lie_adjoint_centers_radii(_x, energy_n0(), _c, _r, _cfg.theta);
    albers::lie_project_incidence(_x, _c, _r);
  }

  void ensure_normals() {
    std::vector<real> kappa;
    albers::chord_discrete_frenet(_x, energy_n0(), kappa, _N);
  }

  real component_gap() const {
    if (_single) {
      // Self-distance skipping adjacent samples on the ring.
      const int n = static_cast<int>(_x.size());
      real dmin = 1e9;
      for (int i = 0; i < n; ++i)
        for (int j = i + _cfg.skip_adjacent + 1; j < n; ++j) {
          if (std::min(j - i, n - (j - i)) <= _cfg.skip_adjacent)
            continue;
          dmin = std::min(dmin, (_x[static_cast<size_t>(i)] -
                                 _x[static_cast<size_t>(j)])
                                    .norm());
        }
      return dmin;
    }
    real dmin = 1e9;
    for (int i = 0; i < _n0; ++i)
      for (int j = _n0; j < 2 * _n0; ++j)
        dmin = std::min(dmin, (_x[static_cast<size_t>(i)] -
                               _x[static_cast<size_t>(j)])
                                  .norm());
    return dmin;
  }

  real kappa_avg() const {
    real s = 0;
    for (real k : _kappa)
      s += k;
    return _kappa.empty() ? real(0) : s / real(_kappa.size());
  }

  void fill_ell() {
    _ell.resize(_x.size());
    if (_single) {
      const int n = static_cast<int>(_x.size());
      for (int i = 0; i < n; ++i)
        _ell[static_cast<size_t>(i)] =
            (_x[static_cast<size_t>((i + 1) % n)] - _x[static_cast<size_t>(i)])
                .norm();
      return;
    }
    for (int c = 0; c < 2; ++c)
      for (int i = 0; i < _n0; ++i) {
        const int k = c * _n0 + i;
        _ell[static_cast<size_t>(k)] =
            (_x[static_cast<size_t>(c * _n0 + (i + 1) % _n0)] -
             _x[static_cast<size_t>(k)])
                .norm();
      }
  }

  void refresh_normals_centroid() {
    const int n_comp = _single ? 1 : 2;
    const int n_samp = _single ? static_cast<int>(_x.size()) : _n0;
    for (int c = 0; c < n_comp; ++c) {
      vec3 ctr = vec3::Zero();
      for (int i = 0; i < n_samp; ++i)
        ctr += _x[static_cast<size_t>(c * n_samp + i)];
      ctr /= real(n_samp);
      for (int i = 0; i < n_samp; ++i) {
        const size_t k = static_cast<size_t>(c * n_samp + i);
        const vec3 d = _x[k] - ctr;
        const real n = d.norm();
        if (n > real(1e-12))
          _N[k] = d / n;
      }
    }
  }

  static void two_near_circles(int n, real gap, real z_bump,
                               std::vector<vec3> &x, std::vector<vec3> &N) {
    const real twopi = real(2) * real(M_PI);
    x.resize(static_cast<size_t>(2 * n));
    N.resize(static_cast<size_t>(2 * n));
    for (int c = 0; c < 2; ++c) {
      const real cx = c == 0 ? real(0) : real(2) + gap;
      for (int i = 0; i < n; ++i) {
        const real th = twopi * real(i) / real(n);
        const size_t k = static_cast<size_t>(c * n + i);
        const real z =
            (c == 0 && z_bump != real(0)) ? z_bump * std::sin(real(2) * th)
                                         : real(0);
        x[k] = vec3(cx + std::cos(th), std::sin(th), z);
        N[k] = vec3(std::cos(th), std::sin(th), 0);
      }
    }
  }

  static void hopf_link_circles(int n, std::vector<vec3> &x,
                                std::vector<vec3> &N) {
    const real twopi = real(2) * real(M_PI);
    const real radius = 1;
    x.resize(static_cast<size_t>(2 * n));
    N.resize(static_cast<size_t>(2 * n));
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      x[static_cast<size_t>(i)] =
          vec3(radius * std::cos(th), radius * std::sin(th), 0);
      N[static_cast<size_t>(i)] = vec3(std::cos(th), std::sin(th), 0);
      x[static_cast<size_t>(n + i)] =
          vec3(radius + radius * std::cos(th), 0, radius * std::sin(th));
      N[static_cast<size_t>(n + i)] =
          (x[static_cast<size_t>(n + i)] - vec3(radius, 0, 0)).normalized();
    }
  }

  static void hooked_circles(int n, real gap, real hook, std::vector<vec3> &x,
                             std::vector<vec3> &N) {
    two_near_circles(n, gap, real(0), x, N);
    for (int i = 0; i < n; ++i)
      x[static_cast<size_t>(n + i)][1] += hook;
    // Outward-ish normals from each ring centroid.
    for (int c = 0; c < 2; ++c) {
      vec3 ctr = vec3::Zero();
      for (int i = 0; i < n; ++i)
        ctr += x[static_cast<size_t>(c * n + i)];
      ctr /= real(n);
      for (int i = 0; i < n; ++i) {
        const size_t k = static_cast<size_t>(c * n + i);
        const vec3 d = x[k] - ctr;
        const real nn = d.norm();
        N[k] = nn > real(1e-12) ? (d / nn).eval() : vec3(1, 0, 0);
      }
    }
  }

  /// Arc-length resample a closed polyline to `n_out` verts.
  static void resample_closed(const std::vector<vec3> &src, int n_out,
                              std::vector<vec3> &dst) {
    const int n = static_cast<int>(src.size());
    dst.clear();
    if (n < 3 || n_out < 3)
      return;
    std::vector<real> s(static_cast<size_t>(n + 1), real(0));
    for (int i = 0; i < n; ++i)
      s[static_cast<size_t>(i + 1)] =
          s[static_cast<size_t>(i)] +
          (src[static_cast<size_t>((i + 1) % n)] - src[static_cast<size_t>(i)])
              .norm();
    const real L = s[static_cast<size_t>(n)];
    if (!(L > real(1e-12)))
      return;
    dst.resize(static_cast<size_t>(n_out));
    for (int j = 0; j < n_out; ++j) {
      const real t = L * real(j) / real(n_out);
      int i = 0;
      while (i + 1 < n && s[static_cast<size_t>(i + 1)] < t)
        ++i;
      const real s0 = s[static_cast<size_t>(i)];
      const real s1 = s[static_cast<size_t>(i + 1)];
      const real a =
          (s1 > s0 + real(1e-15)) ? (t - s0) / (s1 - s0) : real(0);
      dst[static_cast<size_t>(j)] =
          (real(1) - a) * src[static_cast<size_t>(i)] +
          a * src[static_cast<size_t>((i + 1) % n)];
    }
  }

  /// Jacobi Laplacian fairing on a closed polyline (mix toward edge midpoints).
  /// World-axis anisotropy (`mix_z`) is only for flat braid charts; helices
  /// must use `fair_closed_framed` or the coil flattens on one side and unlocks.
  static void fair_closed(std::vector<vec3> &x, int iters,
                          real mix_xy = real(0.5), real mix_z = real(-1)) {
    const int n = static_cast<int>(x.size());
    if (n < 4 || iters <= 0)
      return;
    mix_xy = std::clamp(mix_xy, real(0), real(1));
    if (mix_z < real(0))
      mix_z = mix_xy; // isotropic default
    mix_z = std::clamp(mix_z, real(0), real(1));
    for (int it = 0; it < iters; ++it) {
      std::vector<vec3> y = x;
      for (int i = 0; i < n; ++i) {
        const vec3 avg = real(0.5) * (x[static_cast<size_t>((i + n - 1) % n)] +
                                      x[static_cast<size_t>((i + 1) % n)]);
        const vec3 &xi = x[static_cast<size_t>(i)];
        y[static_cast<size_t>(i)] =
            vec3((real(1) - mix_xy) * xi[0] + mix_xy * avg[0],
                 (real(1) - mix_xy) * xi[1] + mix_xy * avg[1],
                 (real(1) - mix_z) * xi[2] + mix_z * avg[2]);
      }
      x.swap(y);
    }
  }

  /// Frame-aware fair: strong along tangent (edge equalization), weak in the
  /// normal plane so helical coils / braid locks keep their radius.
  static void fair_closed_framed(std::vector<vec3> &x, int iters,
                                 real mix_tan = real(0.5),
                                 real mix_n = real(0.08)) {
    const int n = static_cast<int>(x.size());
    if (n < 4 || iters <= 0)
      return;
    mix_tan = std::clamp(mix_tan, real(0), real(1));
    mix_n = std::clamp(mix_n, real(0), real(1));
    for (int it = 0; it < iters; ++it) {
      std::vector<vec3> y = x;
      for (int i = 0; i < n; ++i) {
        const vec3 &xim = x[static_cast<size_t>((i + n - 1) % n)];
        const vec3 &xip = x[static_cast<size_t>((i + 1) % n)];
        const vec3 &xi = x[static_cast<size_t>(i)];
        const vec3 avg = real(0.5) * (xim + xip);
        const vec3 L = avg - xi; // umbrella
        vec3 T = xip - xim;
        const real tn = T.norm();
        if (tn > real(1e-15))
          T /= tn;
        else
          T = vec3(1, 0, 0);
        const vec3 L_tan = L.dot(T) * T;
        const vec3 L_n = L - L_tan;
        y[static_cast<size_t>(i)] = xi + mix_tan * L_tan + mix_n * L_n;
      }
      x.swap(y);
    }
  }

  /// Push non-adjacent samples apart until min Euclidean gap ≥ `min_gap`.
  /// Soft iterative separation — keeps topology, kills braid-chart near hits
  /// that make Möbius/chord `1/r²` explode on the first step.
  static void inflate_self_gap(std::vector<vec3> &x, int n0, int skip_adjacent,
                               real min_gap, int iters = 24) {
    if (!(min_gap > real(0)) || x.size() < 4)
      return;
    const int n = static_cast<int>(x.size());
    for (int it = 0; it < iters; ++it) {
      real worst = min_gap;
      std::vector<vec3> push(static_cast<size_t>(n), vec3::Zero());
      for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
          if (albers::mobius_pair_skip(i, j, n, skip_adjacent, n0))
            continue;
          vec3 d = x[static_cast<size_t>(j)] - x[static_cast<size_t>(i)];
          const real r = d.norm();
          worst = std::min(worst, r);
          if (!(r < min_gap) || !(r > real(1e-14)))
            continue;
          d /= r;
          const real push_amt = real(0.5) * (min_gap - r);
          push[static_cast<size_t>(i)] -= push_amt * d;
          push[static_cast<size_t>(j)] += push_amt * d;
        }
      }
      for (int i = 0; i < n; ++i)
        x[static_cast<size_t>(i)] += push[static_cast<size_t>(i)];
      if (worst >= min_gap * real(0.999))
        break;
    }
  }

  /// Densify → fair → arc-length resample. Braid charts are not smooth knots.
  /// `fair_z_mix ≥ 0` (Möbius catalog): framed fair — hard tangent / soft
  /// normal so helical locks are not xy-flattened. `< 0`: isotropic (joint-LS).
  static void fair_and_resample(const std::vector<vec3> &src, int n_out,
                                int fair_iters, std::vector<vec3> &dst,
                                real fair_z_mix = real(-1)) {
    const bool framed = fair_z_mix >= real(0);
    const int dense_n =
        framed ? std::max({n_out * 12, static_cast<int>(src.size()) * 4, 256})
               : std::max({n_out * 6, static_cast<int>(src.size()) * 2, 96});
    std::vector<vec3> dense;
    resample_closed(src, dense_n, dense);
    const int pass_a = std::max(1, (2 * fair_iters) / 3);
    const int pass_b = std::max(0, fair_iters - pass_a);
    // fair_z_mix doubles as normal-plane mix when framed (0.12 default).
    const real mix_n = framed ? fair_z_mix : real(0);
    if (framed) {
      fair_closed_framed(dense, pass_a, real(0.55), mix_n);
    } else {
      fair_closed(dense, pass_a, real(0.55));
    }
    std::vector<vec3> mid;
    const int mid_n =
        framed ? std::max(n_out * 4, 128) : std::max(n_out * 2, 48);
    resample_closed(dense, mid_n, mid);
    if (framed) {
      fair_closed_framed(mid, pass_b, real(0.5), mix_n);
    } else {
      fair_closed(mid, pass_b, real(0.5));
    }
    resample_closed(mid, n_out, dst);
  }

  /// Load a closed braid from `assets/knots/braids.json`, take component(s),
  /// fair + resample to `n_per` (or 2× for a 2-component link).
  static void catalog_knot(const std::string &name, int n_per, real scale,
                           real eps_z, int fair_iters, std::vector<vec3> &x,
                           std::vector<vec3> &N, bool &single,
                           real fair_z_mix = real(-1)) {
    braid_planar_params p;
    p.close = true;
    p.center = false;
    p.eps_z = eps_z;
    const asawa::rod::rod::ptr R =
        braid_to_planar_rod(windychien::make_knot({.name = name}), p);
    const auto paths = detail::collect_strand_paths(*R, /*closed=*/true);
    if (paths.empty())
      throw std::runtime_error("lie_contact_lift: empty braid paths for '" +
                               name + "'");

    auto path_xyz = [&](const std::vector<asawa::rod::CornerId> &path) {
      std::vector<vec3> pts;
      pts.reserve(path.size());
      for (auto c : path)
        pts.push_back(R->x()[static_cast<size_t>(c)]);
      return pts;
    };

    // Prefer one closed component; if exactly two, keep as a link.
    std::vector<std::vector<vec3>> comps;
    for (const auto &path : paths) {
      if (path.size() < 4)
        continue;
      comps.push_back(path_xyz(path));
    }
    if (comps.empty())
      throw std::runtime_error("lie_contact_lift: no usable components in '" +
                               name + "'");

    single = comps.size() == 1;
    if (comps.size() >= 2) {
      // Two longest components as a link.
      std::sort(comps.begin(), comps.end(),
                [](const auto &a, const auto &b) { return a.size() > b.size(); });
      std::vector<vec3> a, b;
      fair_and_resample(comps[0], n_per, fair_iters, a, fair_z_mix);
      fair_and_resample(comps[1], n_per, fair_iters, b, fair_z_mix);
      x = std::move(a);
      x.insert(x.end(), b.begin(), b.end());
      single = false;
    } else {
      fair_and_resample(comps[0], n_per, fair_iters, x, fair_z_mix);
      single = true;
    }

    vec3 ctr = vec3::Zero();
    for (const auto &p3 : x)
      ctr += p3;
    ctr /= real(x.size());
    real rmax = 0;
    for (auto &p3 : x) {
      p3 -= ctr;
      rmax = std::max(rmax, p3.norm());
    }
    const real s =
        (rmax > real(1e-12)) ? (scale / rmax) : scale;
    for (auto &p3 : x)
      p3 *= s;

    N.resize(x.size());
    // Seed normals toward local centroid; Frenet refresh in ensure_normals.
    if (single) {
      for (size_t i = 0; i < x.size(); ++i) {
        const real nn = x[i].norm();
        N[i] = nn > real(1e-12) ? (x[i] / nn).eval() : vec3(0, 0, 1);
      }
    } else {
      for (int c = 0; c < 2; ++c) {
        vec3 cctr = vec3::Zero();
        for (int i = 0; i < n_per; ++i)
          cctr += x[static_cast<size_t>(c * n_per + i)];
        cctr /= real(n_per);
        for (int i = 0; i < n_per; ++i) {
          const size_t k = static_cast<size_t>(c * n_per + i);
          const vec3 d = x[k] - cctr;
          const real nn = d.norm();
          N[k] = nn > real(1e-12) ? (d / nn).eval() : vec3(1, 0, 0);
        }
      }
    }
  }

  void sync_rods() {
    if (_single) {
      _rod_a = asawa::rod::rod::create(_x, true);
      _rod_a->_r = _cfg.rod_radius;
      _rod_b.reset();
      return;
    }
    std::vector<vec3> a(_x.begin(), _x.begin() + _n0);
    std::vector<vec3> b(_x.begin() + _n0, _x.end());
    _rod_a = asawa::rod::rod::create(a, true);
    _rod_b = asawa::rod::rod::create(b, true);
    _rod_a->_r = _cfg.rod_radius;
    _rod_b->_r = _cfg.rod_radius;
  }

  lie_contact_lift_demo_config _cfg;
  std::atomic<bool> _draw_section_spheres{true};
  int _n0 = 0;
  bool _single = false;
  int _frame = 0;
  std::vector<vec3> _x;
  std::vector<vec3> _N;
  std::vector<real> _kappa;
  std::vector<real> _ell;
  std::vector<vec3> _c;
  std::vector<real> _r;
  std::vector<vec3> _cs_n_edge;
  std::vector<vec3> _cs_prev_seifert_n;
  real _cs_r0 = real(1);
  asawa::rod::rod::ptr _rod_a;
  asawa::rod::rod::ptr _rod_b;
};

class lie_contact_lift_demo_adapter : public demo_adapter<lie_contact_lift_demo> {
public:
  static ptr create(const lie_contact_lift_demo_config &cfg =
                        k_lie_contact_lift_active) {
    return std::make_shared<lie_contact_lift_demo_adapter>(cfg);
  }

  explicit lie_contact_lift_demo_adapter(
      const lie_contact_lift_demo_config &cfg = k_lie_contact_lift_active)
      : demo_adapter<lie_contact_lift_demo>(lie_contact_lift_demo::create(cfg),
                                            "lie_contact_lift") {}

  void debug_draw() override { demo()->debug_draw(); }

  void toggle_section_spheres() override { demo()->toggle_section_spheres(); }

  std::optional<mesh_snapshot> rod_mesh() const override {
    return demo()->rod_mesh();
  }

  std::optional<rod_snapshot> rod_polyline() const override {
    return demo()->rod_polyline();
  }
};

} // namespace duchamp
} // namespace gaudi
