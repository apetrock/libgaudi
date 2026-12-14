#ifndef GAUDI_DUCHAMP_TP_CONFIG_HPP
#define GAUDI_DUCHAMP_TP_CONFIG_HPP

#include <vector>

#include "gaudi/albers/conformal_seifert_energy.hpp"
#include "gaudi/albers/conformal_unified_energy.hpp"
#include "gaudi/albers/dupin_field.hpp"
#include "gaudi/common.h"
#include "gaudi/duchamp/modules/ccd_step.hpp"
#include "gaudi/duchamp/modules/tp_line_search.hpp"
#include "gaudi/numeric/optimizer.hpp"

namespace gaudi {
namespace duchamp {

/// CSS-like config inheritance helper: copies `base`, applies `patch(cfg)`
/// overrides, and returns the derived config so related configs stay in sync.
template <typename T, typename Fn>
inline T extend_config(T base, Fn &&patch) {
  patch(base);
  return base;
}

struct tangent_point_force_config {
  real w = 0.0;
  real l0 = 1.0;
  real p = 6.0;
};

/// Softmax-floor TP force (no Cauchy ℓ₀). Classic density k=(1/R̃)^p.
struct soft_tangent_point_force_config {
  real w = 1.0e-6;
  real p = 6.0;
  real R_min_frac = 1.0;
  real tau_frac = 0.1;
  real R_min = 0.0;
  real tau = 0.0;
};

inline void resolve_soft_tangent_scales(soft_tangent_point_force_config &cfg,
                                        real rod_radius) {
  const real r = std::max(rod_radius, real(1e-6));
  if (!(cfg.R_min > 0.0))
    cfg.R_min = std::max(cfg.R_min_frac, real(1e-6)) * r;
  if (!(cfg.tau > 0.0))
    cfg.tau = std::max(cfg.tau_frac, real(1e-6)) * cfg.R_min;
}

/// Cauchy leaf: K = |N·dp|^p / (|dp|²+ε²)^p with ε = l0 · Cc (already regularized).
struct cauchy_tangent_point_force_config {
  real w = 1.0;
  real l0 = 1.0; ///< ε / Cc
  real p = 6.0;
};

enum class sobolev_solver { jacobi, cg, chebyshev };

/// Smoother on rods above the coarse saddle. The leaf factors the KKT
/// system and does not use this choice.
struct sobolev_solver_config {
  sobolev_solver type = sobolev_solver::jacobi;
  int iter = 8;
  /// Chebyshev damps [chebyshev_lower · λ_max, 1.1 λ_max]. 0.3 is the
  /// usual multigrid window: the coarse rod keeps the modes below it.
  real chebyshev_lower = 0.3;
};

/// Sobolev: f = Cauchy ∇K, then multigrid Ag=f with A=α_B B+α_0 B_0.
struct sobolev_tangent_point_force_config {
  real w = 1.0;    ///< energy weight
  real l0 = 0.01;  ///< ε / Cc (energy and metric length regularizer)
  real p0 = 6.0;   ///< unused by the vertex energy; metric order is p1
  real p1 = 6.0;   ///< metric: B is k_0^{p1}, B0 is k_2^{p1+4}
  real tpe_alpha = 3; ///< energy |T×r|^α / |r|^β, reference tpeAlpha
  real tpe_beta = 6;  ///< reference tpeBeta
  real alpha_B = 1.0;
  real alpha_0 = 1.0;
  real alpha_M = 0.0; ///< L² arc-length mass metric weight (0 unless unconstrained translation/gravity needs SPD M)
  sobolev_solver_config solver{};
  /// Coarse rod with fewer corners than this is a dense all-pairs matvec
  /// plus Eigen CG to coarse_cg_tol. Larger rods use `solver`.
  /// ≤0 keeps the tree matvec on every rod.
  int dense_cg_threshold = 100;
  real coarse_cg_tol = 1e-8; ///< relative residual for that dense CG solve
  int num_v_cycles = 2;
  int max_levels = 4; ///< incl. L0; ≤0 ⇒ full forest depth
  real bh_eps = 0.25;  ///< box ratio r_x < dist * bh_eps; ≤0 ⇒ leaves-only
  real cone_eps = 1.0; ///< tangent chord r_T < cone_eps; ≤0 ⇒ leaves-only
  /// Coulomb load added to ∇Ê before Ag = f. 0 leaves the load alone.
  /// The vector is projected onto the binormal T × (x_prev − 2x + x_next)
  /// so the in-plane part does not fight the tangent-point gradient.
  /// Positive pulls toward other samples (the sign of `coulomb_force`).
  real coulomb_w = 0;
  real coulomb_p = 3;
  /// Vortex load, same binormal projection as Coulomb. 0 leaves it off.
  /// The kernel is −κ (dp × T), then only the curve binormal survives.
  real vortex_w = 0;
  real vortex_p = 4;
  real vortex_q = 1;
};

/// Harmonic: Cauchy leaf (l0, p0), then ∇(κ ⟨T_i, T_j⟩ Tp)
/// with Gaussian mollifier κ (l1, p1). Lengths are multiples of Cc.
/// p1 = 2 is exp(−|dp|²/l1²).
struct harmonic_tangent_point_force_config {
  real w = 1.0;
  real l0 = 0.1; ///< Cauchy ε / Cc
  real l1 = 4.0; ///< Gaussian length / Cc
  real p0 = 6.0; ///< Cauchy power
  real p1 = 2.0; ///< Gaussian power
};

enum class ribbon_field_mode {
  frame_axis = 0,         ///< direct Seifert curve normal n_e
  darboux_sheet = 1,      ///< minimal-saddle Darboux foot quadric + Shepard
  darboux_biharmonic = 2, ///< 3D biharmonic Δ²f = 0 seeded from foot quadrics
};

enum class cyclide_kappa_mode {
  zero = 0,           ///< kappa = 0 (pure Lie-plane ratio = 1/R_TP)
  conformal_proj = 1, ///< closed-form osculating circle vector in T_i^perp (zero NR)
  best_fit = 2        ///< argmin_kappa E_bar via fused/BH Newton (Envelope Theorem)
};

/// Dual-polarity Lie-sphere cyclide energy + Ribbon Tensor Sobolev MG:
///   E = w * (w_bar E_bar + w_ss E_ss)
/// over orthogonal (N, B) curvature spheres S_i = kappa_i P_i + Pi_i,
/// preconditioned by Sobolev MG with Darboux/Seifert sheet tensor M_e.
struct cyclide_force_config {
  real w = 1.0;
  real w_bar = 1.0;
  real w_ss = 0.05;
  real p = 3.0;
  real eps = 1e-6;
  real eps_ss = 0.25;
  int skip_adjacent = 1;
  real bh_eps = 0.0;
  bool use_dual_binormal = true;
  bool isotropic_bar = false; ///< true: rotation-invariant (r_N^2 + r_B^2)^{p/2} Lie-plane barrier
  cyclide_kappa_mode kappa_mode = cyclide_kappa_mode::conformal_proj;
  real kappa_max = 5.0;
  real seifert_core_a = 0.08;
  bool use_sobolev_mg = true;
  bool use_tensor_mg = true;
  bool use_derived_sobolev = false; ///< derive M_edge + B/B0 pair kernels from E_bar, E_ss, Biot-Savart
  real mg_normal_stiffness = 0.3;
  real mg_shape_stiffness = 0.2;
  real mg_rot_stiffness = 0.25;       ///< cyclide ρ_ij frame-rotation stiffness in M_edge
  real mg_biotsavart_stiffness = 0.25; ///< 1/(|B_⊥|² + b_floor²) Seifert normal coupling in M_edge
  real mg_cyclide_kernel_w = 1.0;     ///< Gauss-Newton pair kernel weight in B/B0 when use_derived_sobolev
  ribbon_field_mode tensor_field_mode = ribbon_field_mode::darboux_sheet;
  real field_shepard_p = 3.0;
  real field_core_eps = 0.05;
  albers::dupin_local_fit_config local_fit{};
  albers::dupin_probe_config probes{};
  albers::dupin_willmore_config willmore{};
};

/// Unified single-object conformal Lie/quaternion energy + derived Sobolev MG:
///   E = w * sum_{i != j} w_i w_j (||E_ij||^2)^{p/2}
/// Unifies Mobius quaternion cocycle ||Q_ij||^2, curve TP ||T_ij||^2,
/// osculating curvature-sphere incidence, and Plucker Lie-sphere Gram traces.
struct conformal_force_config {
  albers::conformal_energy_mode mode =
      albers::conformal_energy_mode::lie_gram_full;
  real w = 1.0;
  real p = 3.0;
  real eps = 1e-4;
  int skip_adjacent = 1;
  real bh_eps = 0.25;
  real cone_eps = 0.35;
  int leaf_quad_pts = 2;
  real w_mobius = 1.0;
  real w_tp = 0.0;
  real w_sphere = 1.0;
  real w_plucker = 0.0;
  real w_scale_inv = 0.0; ///< Option A: L^{w_scale_inv*(p-2)} length factor (1.0 = scale-invariant free perimeter)
  real w_elastic = 0.0;   ///< Option B: per-component DER bending sum_c L_c * int kappa^2 ds
  bool use_osculating_kappa = true;
  bool use_sobolev_mg = true;
  bool use_derived_sobolev = true;
  real mg_normal_stiffness = 1.0;
  real mg_curv_stiffness = 0.0;
  real mg_kernel_w = 1.0;
};

enum class sobolev_constraint_type {
  edge_length,
  edge_length_sparse, ///< hard edge length using sparse SimplicialLDLT (fallback SparseLU) in Newton backprojection
  total_length,       ///< single global arc-length constraint: sum(l_e) = L_0 (frees local & inter-loop slack flow)
  loop_length,        ///< per-closed-loop arc-length constraint: sum_{e in loop k}(l_e) = L_{0,k}
  barycenter,
  barycenter_xy, ///< locks centroid perpendicular to load.floor_normal, freeing height
  floor,         ///< unilateral floor contact φ(x) = n̂·x - floor_d >= 0
  contact,       ///< unilateral edge-edge contact nullspace: blocks normal closing, frees tangent/binormal sliding
  c1,
  c2,
  c4,
  dupin_c1, ///< Geodesic curvature b_i·(x_{i-1}-2x_i+x_{i+1}) in local Dupin surface nullspace (b_i = T_i × n_in)
  dupin_c2, ///< Geodesic C² / min-jerk b_i·(-x_{i-2}+2x_{i-1}-2x_{i+1}+x_{i+2}) in local Dupin surface nullspace
  elastic
};

struct tp_gravity_floor_config {
  real gravity = 0.0;             ///< >0: downward isotropic arc-length load; <0: Isler upward arch
  bool floor_enable = false;      ///< activate unilateral compliant floor at n̂·x = floor_d
  bool floor_auto = true;         ///< auto-seat plane beneath starting knot in init_rest
  real floor_d = 0.0;             ///< explicit plane offset along floor_normal if !floor_auto
  real floor_clearance = 0.0;     ///< auto-floor gap beneath min_i(x_i · floor_normal)
  real floor_stiffness = 25.0;    ///< quasi-rigid foundation stiffness k on min(0, φ)^2
  real mass_reg = 1.0;            ///< automatic L² mass regularization when gravity/floor is active and alpha_M == 0
  vec3 floor_normal = vec3(0, 0, 1);
};

/// `w` scales a projective row (the Gram uses w²). `slack` is only read on
/// hard rows: 0 stays in the nullspace projector, nonzero stays out of it.
struct sobolev_constraint_spec {
  sobolev_constraint_type type = sobolev_constraint_type::edge_length;
  real w = 1.0;
  real slack = 0.0;
};

enum class tangent_point_type {
  /// Differentiate E0=|Pdp|^p/|dp|^{2p}, then Reg denoms (l0²).
  regularized,
  /// Softmin-floor composition; exact chain-rule ∇/H.
  soft,
  /// Cauchy K with ε in E; exact ∇K/HK.
  cauchy,
  /// Sobolev: f = Cauchy ∇K, then MG Ag=f (A=M+α_B B+α_0 B_0).
  sobolev,
  /// Mollified ∇(w Tp) = w′ Tp + w ∇Tp, w = κ ⟨T_i, T_j⟩.
  harmonic,
  /// Dual-polarity Lie-sphere cyclide energy + Ribbon Tensor Sobolev MG.
  cyclide,
  /// Unified single-object conformal Lie/quaternion energy + derived Sobolev MG.
  conformal
};

struct tangent_point_solver_config {
  /// One or more kernels. The propose field is the sum of their gradients.
  std::vector<tangent_point_type> type{tangent_point_type::soft};
  tangent_point_force_config regularized{};
  soft_tangent_point_force_config soft{};
  cauchy_tangent_point_force_config cauchy{};
  sobolev_tangent_point_force_config sobolev{};
  harmonic_tangent_point_force_config harmonic{};
  cyclide_force_config cyclide{};
  conformal_force_config conformal{};
  /// Shared alpha-window settings (all TP types).
  tp_line_search_config line_search{};

  /// Drive conditioning: Ĝ = G / (peak_scale · max|G|). ≤0 disables.
  /// Unused when the step is the collision-capped line search.
  real peak_scale = 1.0;
  /// Peak |Δx| / lavg per substep when ccd.dx_max ≤ 0 and the
  /// position block is integrating force. Unused on the velocity path.
  real ccd_dx_max_frac = 0.25;
  /// Step clamps plus the geometric contact query (ccd.neighborhood).
  ccd_config ccd{
      .dx_max = 0.0, ///< 0 ⇒ ccd_dx_max_frac · lavg (force path only)
      .dt_max = 0.05,
      .dt_min = 1.0e-8,
      .max_substeps = 16,
  };
  /// Exact rows. Edge length and barycenter with slack 0 enter the
  /// nullspace projector and the coarse multiplier block.
  std::vector<sobolev_constraint_spec> hard_constraints{};
  /// Least-squares rows. Added as Cᵀ W C on A, with W = w². C1, C2, C4, and
  /// elastic live here. They never enter BBᵀ.
  std::vector<sobolev_constraint_spec> proj_constraints{};
  int constraint_cg = 8;
  /// Isotropic vertical gravity load + compliant floor plane contact.
  tp_gravity_floor_config load{};
  /// Outer first-order / quasi-Newton step optimizer (steepest / Sobolev L-BFGS / NLCG).
  numeric::optimizer_config optimizer{};
};

inline tangent_point_type
tp_primary_type(const tangent_point_solver_config &cfg) {
  if (cfg.type.empty())
    return tangent_point_type::soft;
  return cfg.type.front();
}

} // namespace duchamp
} // namespace gaudi

#endif // GAUDI_DUCHAMP_TP_CONFIG_HPP
