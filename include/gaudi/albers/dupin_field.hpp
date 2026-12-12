#ifndef GAUDI_ALBERS_DUPIN_FIELD_HPP
#define GAUDI_ALBERS_DUPIN_FIELD_HPP

/// Darboux/Cyclide spatial fields extracted directly from Lie-sphere foot
/// quadrics along a knot/link:
///   - `darboux_sheet`:      normalized 1/r^p Shepard blend of minimal-saddle
///                           Darboux foot quadrics H_i ∈ Sym(R^{4,2})
///   - `darboux_biharmonic`: 3D biharmonic RBF Δ²f = 0 seeded by sampling each
///                           foot quadric f_i(p) = P(p)ᵀ H_i P(p)
///
/// Sign convention: f(x) < 0 inside (along Seifert inward normal +n_in),
/// f(x) >= 0 outside, f(x_i) = 0 and ∇f(x_i) = -n_in at every foot.

#include "gaudi/albers/conformal_seifert_energy.hpp"
#include "gaudi/albers/lie_dupin.hpp"
#include "gaudi/albers/lie_sphere.hpp"
#include "gaudi/albers/lie_sphere_tree.hpp"
#include "gaudi/albers/position_bvh.hpp"
#include "gaudi/common.h"
#include "gaudi/numeric/kernels.hpp"
#include "gaudi/numeric/krylov.hpp"

#include <Eigen/Dense>
#include <Eigen/LU>

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace gaudi {
namespace albers {

enum class dupin_field_mode {
  darboux_sheet = 0,      ///< Minimal-saddle Darboux foot quadric H_i + Shepard
  darboux_biharmonic = 1, ///< 3D biharmonic Δ²f = 0 seeded from foot quadrics H_i
};

enum class dupin_farfield_shape {
  auto_fit = 0,         ///< Magnetic-dipole + PCA unknot torus when hole opens, else PCA ellipsoid
  sphere = 1,           ///< Isotropic outer sphere
  torus = 2,            ///< Fitted ring/spindle unknot torus around dipole/PCA ring
  ellipsoid = 3,        ///< Tight PCA-fitted 3-axis ellipsoid around knot
  mobius_inversion = 4, ///< Möbius-inverted Dupin cyclide conformed to knot dipole/skewness
  rolling = 5,          ///< Exterior rolling-sphere empty-ball probe coverage from far field
  none = 6,             ///< Disable far-field closure even when farfield_v > 0
};

enum class dupin_local_fit_shape {
  quadric = 0,    ///< 9-DOF Hermite quadric + Stage B 3x3 normal-Hessian Schur complement
  torus = 1,      ///< Singularity-free 7-DOF helical torus (κ_M = 1/R >= 0) with Huber IRLS & anti-osculating guards
  lie_dipole = 2, ///< Conformal bipolar Lie contact-sphere dipole (c_ij = 2 P_{T_i^⊥}(r_ij) / s_ij)
};

enum class dupin_local_coverage {
  along_strand = 0, ///< Walk strictly along the vertex's own strand by arc length
  ball = 1,         ///< Collect 3D spatial vertices inside an isotropic sphere around pts[i]
  ellipsoid = 2,    ///< Collect 3D spatial vertices inside an oriented ellipsoid stretched along smoothed spine axis
};

enum class dupin_ball_radius_mode {
  fixed_seg = 0,     ///< Radial reach R_perp = seg_reach * l_ref (or strand_arc_frac * knot_r_rms if seg_reach <= 0)
  nonlocal_dist = 1, ///< Radial reach R_perp = radius_scale * d_nonlocal[i], clamped to [min_seg_scale*l_ref, max_reach]
  global_curv = 2,   ///< Radial reach R_perp = radius_scale * min(R_glob[i], d_nonlocal[i]), unifying curvature & cross-strand radius
};

/// 3D ball / oriented ellipsoid sample collection settings (orthogonal to shape model).
struct dupin_ball_config {
  dupin_ball_radius_mode radius_mode = dupin_ball_radius_mode::global_curv;
  real radius_scale = real(2.2);       ///< multiplier on R_glob (or d_nonlocal) for radial R_perp
  real axial_aspect = real(2.5);       ///< ellipsoid R_parallel / R_perp along smoothed spine axis (ignored for ball)
  real spine_smooth_segs = real(10.0); ///< short strand half-window (in l_ref) for smoothed spine axis T_bar
  real linking_w = real(0.0);          ///< >0: soft Gauss linking boost |(T_i×T_j)·d̂| favoring co-braided strands
};

/// 9-DOF Hermite quadric & 1D Lie-Dupin strip parameters.
struct dupin_quadric_params {
  bool fit_spatial = true;           ///< refine frame & shape from local 3D fit
  bool fit_darboux_strip = true;     ///< fit 1D Lie-Dupin cyclide along Darboux strip
  int strand_half_hops = 0;          ///< <=0: automatic reach; >0: explicit vertex half-window (along_strand only)
  real strip_loc_frac = real(0.18);  ///< 1D Lie-Dupin local arc window / r_rms
  real strip_wide_frac = real(0.80); ///< 1D Lie-Dupin wide fallback window / r_rms
};

/// 7-DOF singularity-free helical-torus parameters (κ_M = 1/R >= 0, reducing to cylinder at κ_M = 0).
struct dupin_torus_params {
  int max_iters = 8;                     ///< damped Gauss-Newton / LM iterations
  real tangent_w = real(0.5);            ///< weight on tangent-orthogonality residual r*(T · n_in)
  real irls_huber_frac = real(0.35);     ///< Huber IRLS cutoff fraction of minor radius r
  real min_poloidal_rad = real(1.2);     ///< along_strand guard: min unwrapped poloidal winding Δθ (rad)
  real min_poloidal_spread = real(0.18); ///< ball/ellipsoid guard: min circular spread 1 - |mean(e^{iθ})|
  real min_spine_r_ratio = real(0.5);    ///< anti-osculating guard: min spine travel/span / r (blocks meridian circles)
  real max_aspect_kr = real(0.85);       ///< ring-torus guard: cap κ_M * r <= max_aspect_kr < 1
  real min_r_seg_scale = real(1.0);      ///< anti-osculating guard: min minor tube radius r / l_ref
  real max_rel_rms = real(0.24);         ///< max weighted radial RMS / r to accept fit
  bool multi_scale = true;               ///< try deterministic tighter sub-scales to catch tight braid arms + wide coils
  bool quadric_fallback = false;         ///< true: fall back to quadric on uncoiled vertices where torus rejects
};

/// Conformal bipolar Lie contact-sphere dipole parameters.
struct dupin_dipole_params {
  real p = real(3.5);              ///< Tangent-point curvature exponent (weight w_j * |c_ij|^{p-1})
  int skip_hops = 4;               ///< Immediate same-strand hops skipped so local inflections don't flip normal
  real eps_frac = real(0.25);      ///< Core regularization ε = eps_frac * l_ref in s_ij = |r_ij|^2 + ε^2
  real min_coherence = real(0.15); ///< Min Rayleigh coherence ||Σ W c|| / Σ W ||c|| to anchor Stage A normal
  real bh_eps = real(0.25);        ///< Barnes-Hut opening angle (<=0: exact dense O(N^2))
};

/// Unified local shape + neighborhood collection settings.
/// Sample collection (`coverage`, `kernel`, `ball`) is orthogonal to the local
/// surface model (`shape`: `quadric` vs `torus`). Length bounds use `l_ref`
/// (`ref_seg_len > 0 ? ref_seg_len : c_len / mc`).
struct dupin_local_fit_config {
  dupin_local_fit_shape shape = dupin_local_fit_shape::quadric;
  dupin_local_coverage coverage = dupin_local_coverage::along_strand;
  numeric::radial_kernel_config kernel{numeric::radial_kernel::gaussian,
                                       real(0.80), real(2.0)};
  real seg_reach = real(0.0);        ///< >0: reach in units of l_ref (ref_seg_len or loop-avg); <=0: strand_arc_frac * r_rms
  real ref_seg_len = real(0.0);      ///< >0: fixed reference segment length (e.g. remesher _Cc); <=0: loop-avg c_len/mc
  real strand_arc_frac = real(3.5);  ///< fallback reach (x knot_r_rms) when seg_reach <= 0
  real min_seg_scale = real(5.0);    ///< lower reach floor in units of l_ref
  real max_comp_frac = real(0.45);   ///< upper reach cap fraction of loop perimeter c_len
  int max_samples = 64;              ///< max collected neighbor samples per local fit
  real grad_smooth_w = real(0.80);   ///< Stage A adjacent gradient smoothness weight λ_grad
  real shape_smooth_w = real(0.80);  ///< Stage B adjacent shape smoothness weight λ_shape
  dupin_ball_config ball{};
  dupin_quadric_params quadric{};
  dupin_torus_params torus{};
  dupin_dipole_params lie_dipole{};
};

/// Rolling-sphere hull & interior groove/handle curvature probe settings.
struct dupin_probe_config {
  dupin_farfield_shape farfield_shape =
      dupin_farfield_shape::auto_fit;       ///< auto_fit / sphere / torus / ellipsoid / mobius_inversion / rolling / none
  real farfield_v = real(0.0);              ///< >0: pure-Willmore far-field closure value on bounding manifold
  real farfield_r_scale = real(1.22);       ///< outer closure manifold scale / fitted knot extent
  real farfield_slope = real(0.35);         ///< Hermite outward slope ∂_n f > 0 at closure boundary
  int farfield_sites = 48;                  ///< rolling-sphere hull sites for far-field Willmore closure
  int groove_max_sites = 64;                ///< max interior/crossing groove probes
  real groove_clear_frac = real(0.46);      ///< max groove radius fraction of non-local clearance d_nl
  real groove_curv_scale = real(0.85);      ///< max groove radius factor times 1 / k_neg
  real groove_min_rms_frac = real(0.015);   ///< min groove radius fraction of knot_r_rms
  real groove_min_seg_scale = real(0.6);    ///< min groove radius multiplier on reference/average segment length l_ref
};

/// Variational Willmore pin-compliance & surface-ball relaxation settings:
///   J(x, f) = E_knot(x) + (γ/2)∫|∇²f|² + Σ (w_k/2)(f(p_k) - v_k)²
/// Positive curve_compliance relaxes local Dirichlet pins so {f*=0} bridges
/// globally across tight kinks; Envelope Theorem yields the restoring gradient
/// + normal-constrained Gauss-Newton ball metric α_N ||∇f*||² (n nᵀ).
struct dupin_willmore_config {
  bool decoupled_slope = false;       ///< true: monopole f(x_i)=0 + pure slope dipole ∂_n f(x_i)=-1 (no position leakage; relaxes {f*=0} to "what should be")
  real curve_compliance = real(0.0);  ///< spline pin compliance λ on f(x_i)=0 (multiplied by r_rms)
  real slope_compliance = real(0.02); ///< dipole normal-slope compliance λ_s on ∂_n f(x_i)=-1 when decoupled_slope=true (divided by r_rms)
  real off_curve_scale = real(0.35);  ///< compliance scale on ±δ·n_in and ±u·b quadric offsets (when decoupled_slope=false)
  real hull_compliance = real(0.0);   ///< compliance on global farfield/groove probes (0 = stiff global anchors)
  real surf_energy_w = real(0.0);     ///< Envelope-Theorem surface pull E_surf = (w/2) Σ w_i (f*(x_i)/r_rms)²
  real ball_normal_w = real(0.0);     ///< Gauss-Newton normal-ball metric weight α_N ||∇f*||² on (n nᵀ) in M_edge
  real curvature_flow_w = real(0.0);  ///< tangential surface Willmore gradient w · ∇_(T,B)(r_rms² (H² - K))
  real normal_inflate_w = real(0.0);  ///< outward normal Willmore tube-inflation weight 2H(H² - K)
};

struct dupin_willmore_grad {
  real surf_energy = real(0);
  real inflate_energy = real(0);
  std::vector<vec3> grad_surf;
  std::vector<vec3> grad_flow;
  std::vector<vec3> grad_inflate;
};

struct dupin_sample {
  real f = 0;                        ///< scalar field (<0 inside, >=0 outside)
  vec3 grad_f = vec3::Zero();        ///< ∇f(x) (outward)
  mat3 hess_f = mat3::Zero();        ///< ∇²f(x)
  vec3 normal = vec3::UnitZ();       ///< inward unit normal -∇f / ‖∇f‖
  vec3 tangent = vec3::UnitX();      ///< projected tangent (when hint supplied)
  vec3 bitangent = vec3::UnitY();    ///< T × normal
  mat2 S = mat2::Zero();             ///< Weingarten shape operator in (T, b)
};

namespace detail_df {

/// Exact O(m) SPD cyclic block-tridiagonal solver for closed loops using
/// open-chain Thomas elimination plus a rank-3 Woodbury wrap-edge update:
///   min sum_k 1/2 y_k^T D_k y_k - b_k^T y_k + 1/2 sum_k w_k ||R_k y_{k+1} - y_k||^2
inline void solve_cyclic_tridiag3(const std::vector<mat3> &D_base,
                                  const std::vector<real> &w_edge,
                                  const std::vector<mat3> &R_edge,
                                  const std::vector<vec3> &rhs,
                                  std::vector<vec3> &out) {
  const size_t m = D_base.size();
  out.assign(m, vec3::Zero());
  if (m == 0)
    return;
  if (m == 1) {
    mat3 D0 = real(0.5) * (D_base[0] + D_base[0].transpose()) +
              real(1e-8) * mat3::Identity();
    out[0] = D0.ldlt().solve(rhs[0]);
    return;
  }
  if (m == 2) {
    Eigen::Matrix<real, 6, 6> M = Eigen::Matrix<real, 6, 6>::Zero();
    Eigen::Matrix<real, 6, 1> B;
    M.topLeftCorner<3, 3>() = D_base[0] + real(1e-8) * mat3::Identity();
    M.bottomRightCorner<3, 3>() = D_base[1] + real(1e-8) * mat3::Identity();
    B.head<3>() = rhs[0];
    B.tail<3>() = rhs[1];
    for (int e = 0; e < 2; ++e) {
      const real w = std::max(w_edge[static_cast<size_t>(e)], real(0));
      if (!(w > real(0)))
        continue;
      const mat3 &R = R_edge[static_cast<size_t>(e)];
      if (e == 0) {
        M.topLeftCorner<3, 3>() += w * mat3::Identity();
        M.bottomRightCorner<3, 3>() += w * (R.transpose() * R);
        M.topRightCorner<3, 3>() -= w * R;
        M.bottomLeftCorner<3, 3>() -= w * R.transpose();
      } else {
        M.bottomRightCorner<3, 3>() += w * mat3::Identity();
        M.topLeftCorner<3, 3>() += w * (R.transpose() * R);
        M.bottomLeftCorner<3, 3>() -= w * R;
        M.topRightCorner<3, 3>() -= w * R.transpose();
      }
    }
    const Eigen::Matrix<real, 6, 1> sol = M.ldlt().solve(B);
    out[0] = sol.head<3>();
    out[1] = sol.tail<3>();
    return;
  }

  std::vector<mat3> D(m), U(m - 1, mat3::Zero());
  for (size_t k = 0; k < m; ++k) {
    D[k] = real(0.5) * (D_base[k] + D_base[k].transpose()) +
           real(1e-8) * mat3::Identity();
  }
  for (size_t k = 0; k + 1 < m; ++k) {
    const real w = std::max(w_edge[k], real(0));
    if (w > real(0)) {
      const mat3 &R = R_edge[k];
      D[k] += w * mat3::Identity();
      D[k + 1] += w * (R.transpose() * R);
      U[k] = -w * R;
    }
  }

  using Mat34 = Eigen::Matrix<real, 3, 4>;
  const real w_last = std::max(w_edge[m - 1], real(0));
  const real sw = std::sqrt(w_last);
  const mat3 &R_last = R_edge[m - 1];
  std::vector<Mat34> F(m, Mat34::Zero());
  for (size_t k = 0; k < m; ++k)
    F[k].col(0) = rhs[k];
  if (w_last > real(0)) {
    F[0].rightCols<3>() = sw * R_last.transpose();
    F[m - 1].rightCols<3>() = -sw * mat3::Identity();
  }

  std::vector<mat3> invD(m);
  for (size_t k = 0; k < m; ++k) {
    mat3 Dk = D[k];
    if (k > 0) {
      const mat3 K = U[k - 1].transpose() * invD[k - 1];
      Dk -= K * U[k - 1];
      F[k] -= K * F[k - 1];
    }
    Dk = real(0.5) * (Dk + Dk.transpose());
    // Safeguard diagonal conditioning against extreme weights
    const real tr = std::max(Dk.trace(), real(1e-8));
    if (Dk.determinant() <= real(1e-18) * tr * tr * tr)
      Dk += real(1e-8) * tr * mat3::Identity();
    invD[k] = Dk.inverse();
  }

  std::vector<Mat34> X(m, Mat34::Zero());
  X[m - 1] = invD[m - 1] * F[m - 1];
  for (size_t k = m - 1; k-- > 0;) {
    X[k] = invD[k] * (F[k] - U[k] * X[k + 1]);
  }

  if (w_last > real(0)) {
    const vec3 vt_z0 = sw * (R_last * X[0].col(0) - X[m - 1].col(0));
    const mat3 vt_Z =
        sw * (R_last * X[0].rightCols<3>() - X[m - 1].rightCols<3>());
    const mat3 cap = mat3::Identity() + vt_Z;
    const vec3 gamma = cap.ldlt().solve(vt_z0);
    for (size_t k = 0; k < m; ++k)
      out[k] = X[k].col(0) - X[k].rightCols<3>() * gamma;
  } else {
    for (size_t k = 0; k < m; ++k)
      out[k] = X[k].col(0);
  }
}

inline vec6 dP_da(const vec3 &x, int a) {
  vec6 v = vec6::Zero();
  v[0] = x[a];
  v[1] = -x[a];
  v[2 + a] = real(1);
  return v;
}

inline vec6 ddP_dab(int a, int b) {
  if (a != b)
    return vec6::Zero();
  return lie_infinity();
}

/// Special conformal Möbius boost M_b(d) = (d + |d|² b) / (1 + 2 b·d + |b|² |d|²)
/// and exact 3x3 Jacobian ∂M_b/∂d (inverse is M_{-b}).
inline vec3 mobius_boost(const vec3 &d, const vec3 &b,
                         mat3 *jac_out = nullptr) {
  const real d2 = d.squaredNorm();
  const real b2 = b.squaredNorm();
  const real bd = b.dot(d);
  const real den = std::max(real(1) + real(2) * bd + b2 * d2, real(1e-6));
  const vec3 out = (d + d2 * b) / den;
  if (jac_out) {
    const mat3 dnum = mat3::Identity() + real(2) * (b * d.transpose());
    const vec3 dden = real(2) * b + real(2) * b2 * d;
    *jac_out = (dnum - out * dden.transpose()) / den;
  }
  return out;
}

inline real box_dist2(const vec3 &p, const vec3 &bmin, const vec3 &bmax) {
  vec3 cl = p.cwiseMax(bmin).cwiseMin(bmax);
  return (p - cl).squaredNorm();
}

inline real aabb_dist2(const vec3 &amin, const vec3 &amax, const vec3 &bmin,
                       const vec3 &bmax) {
  const vec3 gap =
      (bmin - amax).cwiseMax(amin - bmax).cwiseMax(vec3::Zero());
  return gap.squaredNorm();
}

/// Screened biharmonic Willmore+tension radial kernel g(ρ) = φ_τ(ρ),
/// where Δ²f - τ²Δf = 0: approaches -ρ cleanly as τ → 0, and
/// approaches harmonic membrane tension 2/(τ² ρ) - 2/τ at large τ.
inline void eval_screened_bih_kernel(real rho, real tau, real &g0, real &g1,
                                     real &g2) {
  if (tau <= real(1e-5)) {
    g0 = -rho;
    g1 = real(-1);
    g2 = real(0);
    return;
  }
  const real u = tau * rho;
  const real t2 = tau * tau;
  if (u < real(1e-2)) {
    // Stable Taylor series around u = 0:
    //   g0 = -ρ + τρ²/3 - τ²ρ³/12 + τ³ρ⁴/60 - τ⁴ρ⁵/360
    const real u2 = u * u;
    const real u3 = u2 * u;
    const real u4 = u2 * u2;
    g0 = -rho * (real(1) - u / real(3) + u2 / real(12) - u3 / real(60) +
                 u4 / real(360));
    g1 = -real(1) + (real(2) / real(3)) * u - real(0.25) * u2 +
         u3 / real(15) - u4 / real(72);
    g2 = tau * (real(2) / real(3) - real(0.5) * u + u2 / real(5) -
                u3 / real(18));
    return;
  }
  const real e = std::exp(-u);
  const real inv_rho = real(1) / rho;
  const real inv_rho2 = inv_rho * inv_rho;
  const real inv_rho3 = inv_rho2 * inv_rho;
  g0 = real(2) * (real(1) - e) * inv_rho / t2 - real(2) / tau;
  g1 = real(2) * ((real(1) + u) * e - real(1)) * inv_rho2 / t2;
  g2 = -real(2) * ((real(2) + real(2) * u + u * u) * e - real(2)) * inv_rho3 /
       t2;
}

struct sheet_bh_tree {
  struct node_mp_t {
    vec3 c = vec3::Zero();
    real Mc = 0;
    real e2 = 0;
    real half_diag = 0;
    mat6 H = mat6::Zero();
  };

  position_bvh tree;
  std::vector<vec3> xyz_min, xyz_max, m_sum;
  std::vector<int> prim_min, prim_max;
  std::vector<real> eps2_sum;
  std::vector<mat6> H_sum;
  std::vector<node_mp_t> node_mp;

  void build_geometry(const std::vector<vec3> &pts,
                      const std::vector<real> &w_seg) {
    const size_t n = pts.size();
    tree.build(pts, w_seg);
    xyz_min = tree.xyz_min_;
    xyz_max = tree.xyz_max_;
    m_sum = tree.m_sum_;
    prim_min.clear();
    prim_max.clear();
    eps2_sum.clear();
    H_sum.clear();
    if (n <= 1 || tree.internal_nodes_.empty())
      return;

    std::vector<int> lprim(n);
    for (size_t k = 0; k < n; ++k)
      lprim[k] = static_cast<int>(tree.get_index(k));
    prim_min = arp::build_pyramid(
        lprim, tree.internal_nodes_, tree.leaf_nodes_,
        [](int a, int b) { return std::min(a, b); },
        std::numeric_limits<int>::max());
    prim_max = arp::build_pyramid(
        lprim, tree.internal_nodes_, tree.leaf_nodes_,
        [](int a, int b) { return std::max(a, b); },
        std::numeric_limits<int>::lowest());
  }

  void build_quadrics(const std::vector<real> &w_seg,
                      const std::vector<real> &shep_eps2,
                      const std::vector<mat6> &H_sigma) {
    const size_t n = H_sigma.size();
    eps2_sum.clear();
    H_sum.clear();
    if (n <= 1 || tree.internal_nodes_.empty())
      return;
    std::vector<real> leps(n);
    std::vector<mat6> lH(n);
    for (size_t k = 0; k < n; ++k) {
      const size_t prim = static_cast<size_t>(tree.get_index(k));
      const real w = w_seg[prim];
      leps[k] = w * shep_eps2[prim];
      lH[k] = w * H_sigma[prim];
    }
    eps2_sum = arp::build_pyramid(
        leps, tree.internal_nodes_, tree.leaf_nodes_,
        [](real a, real b) { return a + b; }, real(0));
    H_sum = arp::build_pyramid(
        lH, tree.internal_nodes_, tree.leaf_nodes_,
        [](const mat6 &a, const mat6 &b) { return mat6(a + b); },
        mat6::Zero());
    const size_t ni = tree.internal_nodes_.size();
    node_mp.resize(ni);
    for (size_t nid = 0; nid < ni; ++nid) {
      auto &mp = node_mp[nid];
      mp.Mc = tree.mass(static_cast<index_t>(nid));
      mp.half_diag = real(0.5) * (xyz_max[nid] - xyz_min[nid]).norm();
      if (mp.Mc > real(1e-30)) {
        mp.c = m_sum[nid] / mp.Mc;
        mp.e2 = eps2_sum[nid] / mp.Mc;
        mp.H = H_sum[nid];
      }
    }
  }

  real nearest_nonlocal_dist(size_t i, const vec3 &xi,
                             const std::vector<vec3> &pts,
                             const std::vector<int> &comp_id,
                             const std::vector<real> &arc_s,
                             const std::vector<real> &comp_len, size_t ip,
                             size_t in, size_t ipp, size_t inn,
                             real fallback) const {
    const size_t n = pts.size();
    auto is_adj = [&](size_t j) -> bool {
      if (comp_id[j] != comp_id[i])
        return false;
      if (j == i || j == ip || j == in || j == ipp || j == inn)
        return true;
      const real d2 = (pts[j] - xi).squaredNorm();
      const real ds_raw = std::abs(arc_s[j] - arc_s[i]);
      const real c_len = comp_len[static_cast<size_t>(comp_id[i])];
      const real ds = std::min(ds_raw, std::max(real(0), c_len - ds_raw));
      return ds * ds <= real(2.10) * d2;
    };
    if (n <= 1 || tree.internal_nodes_.empty()) {
      real d2 = std::numeric_limits<real>::infinity();
      for (size_t j = 0; j < n; ++j)
        if (!is_adj(j))
          d2 = std::min(d2, (pts[j] - xi).squaredNorm());
      return std::isfinite(d2) ? std::sqrt(d2) : fallback;
    }

    real best_d2 = std::numeric_limits<real>::infinity();
    arp::small_stack<index_t, 128> stack;
    stack.push_back(0);
    while (!stack.empty()) {
      const index_t nid = stack.back();
      stack.pop_back();
      const auto &node = tree.internal_nodes_[static_cast<size_t>(nid)];
      if (node.split == arp::UNULL)
        continue;
      if (box_dist2(xi, xyz_min[static_cast<size_t>(nid)],
                    xyz_max[static_cast<size_t>(nid)]) >= best_d2)
        continue;

      auto visit_child = [&](bool is_leaf, index_t idx_val) {
        if (is_leaf) {
          const size_t j = static_cast<size_t>(tree.get_index(static_cast<size_t>(idx_val)));
          if (!is_adj(j))
            best_d2 = std::min(best_d2, (pts[j] - xi).squaredNorm());
        } else {
          if (box_dist2(xi, xyz_min[static_cast<size_t>(idx_val)],
                        xyz_max[static_cast<size_t>(idx_val)]) < best_d2)
            stack.push_back(idx_val);
        }
      };
      // Visit closer child first for tighter branch-and-bound pruning
      const bool ll = arp::left_leaf(node);
      const bool rl = arp::right_leaf(node);
      const index_t li = ll ? node.start : node.split;
      const index_t ri = rl ? node.end : (node.split + 1);
      const real dl = ll ? (pts[static_cast<size_t>(tree.get_index(static_cast<size_t>(li)))] - xi).squaredNorm()
                         : box_dist2(xi, xyz_min[static_cast<size_t>(li)], xyz_max[static_cast<size_t>(li)]);
      const real dr = rl ? (pts[static_cast<size_t>(tree.get_index(static_cast<size_t>(ri)))] - xi).squaredNorm()
                         : box_dist2(xi, xyz_min[static_cast<size_t>(ri)], xyz_max[static_cast<size_t>(ri)]);
      if (dl <= dr) {
        visit_child(rl, ri);
        visit_child(ll, li);
      } else {
        visit_child(ll, li);
        visit_child(rl, ri);
      }
    }
    return std::isfinite(best_d2) ? std::sqrt(best_d2) : fallback;
  }

  std::pair<real, size_t> nearest_dist2(const vec3 &xi,
                                        const std::vector<vec3> &pts) const {
    const size_t n = pts.size();
    if (n == 0)
      return {real(0), 0};
    if (n == 1 || tree.internal_nodes_.empty()) {
      real best_d2 = std::numeric_limits<real>::infinity();
      size_t best_j = 0;
      for (size_t j = 0; j < n; ++j) {
        const real d2 = (pts[j] - xi).squaredNorm();
        if (d2 < best_d2) {
          best_d2 = d2;
          best_j = j;
        }
      }
      return {best_d2, best_j};
    }

    real best_d2 = std::numeric_limits<real>::infinity();
    size_t best_j = 0;
    arp::small_stack<index_t, 128> stack;
    stack.push_back(0);
    while (!stack.empty()) {
      const index_t nid = stack.back();
      stack.pop_back();
      const auto &node = tree.internal_nodes_[static_cast<size_t>(nid)];
      if (node.split == arp::UNULL)
        continue;
      if (box_dist2(xi, xyz_min[static_cast<size_t>(nid)],
                    xyz_max[static_cast<size_t>(nid)]) >= best_d2)
        continue;

      auto visit_child = [&](bool is_leaf, index_t idx_val) {
        if (is_leaf) {
          const size_t j =
              static_cast<size_t>(tree.get_index(static_cast<size_t>(idx_val)));
          const real d2 = (pts[j] - xi).squaredNorm();
          if (d2 < best_d2) {
            best_d2 = d2;
            best_j = j;
          }
        } else {
          if (box_dist2(xi, xyz_min[static_cast<size_t>(idx_val)],
                        xyz_max[static_cast<size_t>(idx_val)]) < best_d2)
            stack.push_back(idx_val);
        }
      };
      const bool ll = arp::left_leaf(node);
      const bool rl = arp::right_leaf(node);
      const index_t li = ll ? node.start : node.split;
      const index_t ri = rl ? node.end : (node.split + 1);
      const real dl =
          ll ? (pts[static_cast<size_t>(tree.get_index(static_cast<size_t>(li)))] - xi)
                   .squaredNorm()
             : box_dist2(xi, xyz_min[static_cast<size_t>(li)],
                         xyz_max[static_cast<size_t>(li)]);
      const real dr =
          rl ? (pts[static_cast<size_t>(tree.get_index(static_cast<size_t>(ri)))] - xi)
                   .squaredNorm()
             : box_dist2(xi, xyz_min[static_cast<size_t>(ri)],
                         xyz_max[static_cast<size_t>(ri)]);
      if (dl <= dr) {
        visit_child(rl, ri);
        visit_child(ll, li);
      } else {
        visit_child(ll, li);
        visit_child(rl, ri);
      }
    }
    return {best_d2, best_j};
  }

  void collect_ball(const vec3 &xi, real radius, const std::vector<vec3> &pts,
                    std::vector<size_t> &out) const {
    out.clear();
    const size_t n = pts.size();
    if (n == 0 || !(radius > real(0)))
      return;
    const real r2 = radius * radius;
    if (n == 1 || tree.internal_nodes_.empty()) {
      for (size_t j = 0; j < n; ++j)
        if ((pts[j] - xi).squaredNorm() <= r2)
          out.push_back(j);
      return;
    }
    arp::small_stack<index_t, 128> stack;
    stack.push_back(0);
    while (!stack.empty()) {
      const index_t nid = stack.back();
      stack.pop_back();
      const auto &node = tree.internal_nodes_[static_cast<size_t>(nid)];
      if (node.split == arp::UNULL)
        continue;
      if (box_dist2(xi, xyz_min[static_cast<size_t>(nid)],
                    xyz_max[static_cast<size_t>(nid)]) > r2)
        continue;
      auto visit_child = [&](bool is_leaf, index_t idx_val) {
        if (is_leaf) {
          const size_t j = static_cast<size_t>(
              tree.get_index(static_cast<size_t>(idx_val)));
          if ((pts[j] - xi).squaredNorm() <= r2)
            out.push_back(j);
        } else {
          if (box_dist2(xi, xyz_min[static_cast<size_t>(idx_val)],
                        xyz_max[static_cast<size_t>(idx_val)]) <= r2)
            stack.push_back(idx_val);
        }
      };
      const bool ll = arp::left_leaf(node);
      const bool rl = arp::right_leaf(node);
      visit_child(ll, ll ? node.start : node.split);
      visit_child(rl, rl ? node.end : (node.split + 1));
    }
  }

  /// Exact Gonzalez-Maddocks Global Radius of Curvature:
  ///   R_glob(x_i) = min_{j != i, ip, in} ||x_j - x_i||^2 / (2 ||(x_j - x_i) × T_i||)
  /// Since ||d × T_i|| <= ||d||, R_glob >= ||d|| / 2, giving the exact BVH
  /// pruning bound box_dist2 >= (2 * best_R)^2.
  real global_radius_of_curvature(size_t i, const vec3 &xi, const vec3 &Ti,
                                  const std::vector<vec3> &pts, size_t ip,
                                  size_t in, real fallback) const {
    const size_t n = pts.size();
    if (n <= 3)
      return fallback;
    real best_R = std::numeric_limits<real>::infinity();
    auto test_leaf = [&](size_t j) {
      if (j == i || j == ip || j == in)
        return;
      const vec3 d = pts[j] - xi;
      const real d2 = d.squaredNorm();
      const real dn = std::sqrt(d2);
      const real cn = d.cross(Ti).norm();
      if (cn > real(1e-10) * dn) {
        const real R = d2 / (real(2) * cn);
        if (R < best_R)
          best_R = R;
      }
    };
    if (tree.internal_nodes_.empty()) {
      for (size_t j = 0; j < n; ++j)
        test_leaf(j);
      return std::isfinite(best_R) ? best_R : fallback;
    }
    auto node_prune = [&](real b2) -> bool {
      if (!std::isfinite(best_R))
        return false;
      const real lim = real(2) * best_R;
      return b2 >= lim * lim;
    };
    arp::small_stack<index_t, 128> stack;
    stack.push_back(0);
    while (!stack.empty()) {
      const index_t nid = stack.back();
      stack.pop_back();
      const auto &node = tree.internal_nodes_[static_cast<size_t>(nid)];
      if (node.split == arp::UNULL)
        continue;
      if (node_prune(box_dist2(xi, xyz_min[static_cast<size_t>(nid)],
                               xyz_max[static_cast<size_t>(nid)])))
        continue;
      auto visit_child = [&](bool is_leaf, index_t idx_val) {
        if (is_leaf) {
          test_leaf(static_cast<size_t>(
              tree.get_index(static_cast<size_t>(idx_val))));
        } else {
          if (!node_prune(box_dist2(xi, xyz_min[static_cast<size_t>(idx_val)],
                                    xyz_max[static_cast<size_t>(idx_val)])))
            stack.push_back(idx_val);
        }
      };
      const bool ll = arp::left_leaf(node);
      const bool rl = arp::right_leaf(node);
      const index_t li = ll ? node.start : node.split;
      const index_t ri = rl ? node.end : (node.split + 1);
      const real dl =
          ll ? (pts[static_cast<size_t>(tree.get_index(static_cast<size_t>(li)))] - xi)
                   .squaredNorm()
             : box_dist2(xi, xyz_min[static_cast<size_t>(li)],
                         xyz_max[static_cast<size_t>(li)]);
      const real dr =
          rl ? (pts[static_cast<size_t>(tree.get_index(static_cast<size_t>(ri)))] - xi)
                   .squaredNorm()
             : box_dist2(xi, xyz_min[static_cast<size_t>(ri)],
                         xyz_max[static_cast<size_t>(ri)]);
      if (dl <= dr) {
        visit_child(rl, ri);
        visit_child(ll, li);
      } else {
        visit_child(ll, li);
        visit_child(rl, ri);
      }
    }
    return std::isfinite(best_R) ? best_R : fallback;
  }
};

struct bih_bh_tree {
  struct node_mp_t {
    vec3 p0 = vec3::Zero();
    vec3 S1 = vec3::Zero();
    real S0 = 0;
    real tr_d = 0;
    real half_diag = 0;
    bool valid = false;
    mat3 Q_d = mat3::Zero();
  };

  position_bvh tree;
  std::vector<vec3> xyz_min, xyz_max, p_sum, cp_sum;
  std::vector<real> c_sum, c_abs_sum, cp2_sum, half_diag_geom;
  std::vector<mat3> cpp_sum;
  std::vector<node_mp_t> node_mp;
  std::vector<size_t> far_offsets, near_offsets;
  std::vector<index_t> far_nodes, near_leaves;

  void build_geometry(const std::vector<vec3> &pts) {
    const size_t m = pts.size();
    xyz_min.clear();
    xyz_max.clear();
    p_sum.clear();
    c_sum.clear();
    c_abs_sum.clear();
    cp_sum.clear();
    cp2_sum.clear();
    cpp_sum.clear();
    half_diag_geom.clear();
    node_mp.clear();
    far_offsets.clear();
    near_offsets.clear();
    far_nodes.clear();
    near_leaves.clear();
    if (m == 0) {
      tree.clear();
      return;
    }
    tree.build(pts);
    xyz_min = tree.xyz_min_;
    xyz_max = tree.xyz_max_;
    p_sum = tree.m_sum_;
    const size_t ni = tree.internal_nodes_.size();
    half_diag_geom.resize(ni, real(0));
    for (size_t nid = 0; nid < ni; ++nid) {
      half_diag_geom[nid] = real(0.5) * (xyz_max[nid] - xyz_min[nid]).norm();
    }
  }

  /// Precompute fixed geometric near/far interaction lists per point so GMRES
  /// matvecs are strictly linear O(m log m) without per-step tree walks.
  void build_matvec_lists(const std::vector<vec3> &pts, real bh_eps) {
    far_offsets.clear();
    near_offsets.clear();
    far_nodes.clear();
    near_leaves.clear();
    const size_t m = pts.size();
    if (m == 0 || bh_eps <= real(0) || tree.internal_nodes_.empty())
      return;

    const real mac_bih = std::clamp(bh_eps, real(0.10), real(0.20));
    const real mac2 = mac_bih * mac_bih;
    std::vector<std::vector<index_t>> row_far(m), row_near(m);

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 32) if (m > 64)
#endif
    for (size_t a = 0; a < m; ++a) {
      const vec3 &x = pts[a];
      auto &rf = row_far[a];
      auto &rn = row_near[a];
      auto can_lump = [&](index_t nid_i) -> bool {
        const size_t nid = static_cast<size_t>(nid_i);
        const real hd = half_diag_geom[nid];
        const real d2 = box_dist2(x, xyz_min[nid], xyz_max[nid]);
        return (d2 > real(4) * hd * hd) && (hd * hd < mac2 * d2);
      };
      tree.traverse_pred(
          can_lump, [&](index_t nid) { rf.push_back(nid); },
          [&](index_t /*leaf_id*/, index_t j_idx) { rn.push_back(j_idx); });
    }

    far_offsets.resize(m + 1, 0);
    near_offsets.resize(m + 1, 0);
    size_t tot_far = 0, tot_near = 0;
    for (size_t a = 0; a < m; ++a) {
      far_offsets[a] = tot_far;
      near_offsets[a] = tot_near;
      tot_far += row_far[a].size();
      tot_near += row_near[a].size();
    }
    far_offsets[m] = tot_far;
    near_offsets[m] = tot_near;
    far_nodes.reserve(tot_far);
    near_leaves.reserve(tot_near);
    for (size_t a = 0; a < m; ++a) {
      far_nodes.insert(far_nodes.end(), row_far[a].begin(), row_far[a].end());
      near_leaves.insert(near_leaves.end(), row_near[a].begin(),
                         row_near[a].end());
    }
  }

  void update_moments(const std::vector<vec3> &pts,
                      const Eigen::Matrix<real, Eigen::Dynamic, 1> &coeffs) {
    const size_t m = pts.size();
    if (m <= 1 || tree.internal_nodes_.empty()) {
      c_sum.clear();
      c_abs_sum.clear();
      cp_sum.clear();
      cp2_sum.clear();
      cpp_sum.clear();
      node_mp.clear();
      return;
    }

    std::vector<vec3> lcp(m);
    std::vector<real> lc(m), lca(m), lcp2(m);
    std::vector<mat3> lcpp(m);
    for (size_t k = 0; k < m; ++k) {
      const size_t prim = static_cast<size_t>(tree.get_index(k));
      const vec3 &p = pts[prim];
      const real c = coeffs[static_cast<Eigen::Index>(prim)];
      lc[k] = c;
      lca[k] = std::abs(c);
      lcp[k] = c * p;
      lcp2[k] = c * p.squaredNorm();
      lcpp[k] = c * (p * p.transpose());
    }
    c_sum = arp::build_pyramid(
        lc, tree.internal_nodes_, tree.leaf_nodes_,
        [](real a, real b) { return a + b; }, real(0));
    c_abs_sum = arp::build_pyramid(
        lca, tree.internal_nodes_, tree.leaf_nodes_,
        [](real a, real b) { return a + b; }, real(0));
    cp_sum = arp::build_pyramid(
        lcp, tree.internal_nodes_, tree.leaf_nodes_,
        [](const vec3 &a, const vec3 &b) { return vec3(a + b); }, vec3::Zero());
    cp2_sum = arp::build_pyramid(
        lcp2, tree.internal_nodes_, tree.leaf_nodes_,
        [](real a, real b) { return a + b; }, real(0));
    cpp_sum = arp::build_pyramid(
        lcpp, tree.internal_nodes_, tree.leaf_nodes_,
        [](const mat3 &a, const mat3 &b) { return mat3(a + b); },
        mat3::Zero());
    const size_t ni = tree.internal_nodes_.size();
    node_mp.resize(ni);
    for (size_t nid = 0; nid < ni; ++nid) {
      auto &mp = node_mp[nid];
      const real Mc = tree.mass(static_cast<index_t>(nid));
      mp.half_diag = real(0.5) * (xyz_max[nid] - xyz_min[nid]).norm();
      if (Mc <= real(1e-30))
        continue;
      mp.valid = true;
      mp.p0 = p_sum[nid] / Mc;
      mp.S0 = c_sum[nid];
      mp.S1 = cp_sum[nid] - mp.S0 * mp.p0;
      mp.tr_d = cp2_sum[nid] - real(2) * mp.p0.dot(cp_sum[nid]) +
                mp.S0 * mp.p0.squaredNorm();
      mp.Q_d = cpp_sum[nid] - mp.p0 * cp_sum[nid].transpose() -
               cp_sum[nid] * mp.p0.transpose() +
               mp.S0 * (mp.p0 * mp.p0.transpose());
    }
  }

  void build(const std::vector<vec3> &pts,
             const Eigen::Matrix<real, Eigen::Dynamic, 1> &coeffs) {
    build_geometry(pts);
    update_moments(pts, coeffs);
  }

  /// Evaluate y = K * coeffs using precomputed geometric BH interaction lists
  /// (strictly linear in coeffs for Krylov orthogonality; falls back to dense).
  void eval_matvec_cached(const std::vector<vec3> &pts,
                          const Eigen::Matrix<real, Eigen::Dynamic, 1> &coeffs,
                          Eigen::Matrix<real, Eigen::Dynamic, 1> &out,
                          real tau_eff, real bih_eps2, real reg_diag,
                          const std::vector<real> *reg_vec = nullptr) {
    const int m = static_cast<int>(pts.size());
    out.resize(m);
    if (m == 0)
      return;
    const bool use_cached =
        (far_offsets.size() == pts.size() + 1 && !node_mp.empty() ||
         far_offsets.size() == pts.size() + 1 && !tree.internal_nodes_.empty());
    if (use_cached)
      update_moments(pts, coeffs);
    const bool pure_willmore = (tau_eff <= real(1e-5));
    const bool use_reg_vec =
        (reg_vec != nullptr && static_cast<int>(reg_vec->size()) == m);

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 32) if (m > 64)
#endif
    for (int a = 0; a < m; ++a) {
      const vec3 &x = pts[static_cast<size_t>(a)];
      const real reg_a =
          use_reg_vec ? (*reg_vec)[static_cast<size_t>(a)] : reg_diag;
      real val = reg_a * coeffs[a];
      if (use_cached && !node_mp.empty()) {
        const size_t f0 = far_offsets[static_cast<size_t>(a)];
        const size_t f1 = far_offsets[static_cast<size_t>(a) + 1];
        for (size_t fi = f0; fi < f1; ++fi) {
          const auto &mp = node_mp[static_cast<size_t>(far_nodes[fi])];
          if (!mp.valid)
            continue;
          const vec3 r = x - mp.p0;
          const real rho = std::sqrt(r.squaredNorm() + bih_eps2);
          const real inv_rho = real(1) / rho;
          const real qr = r.dot(mp.Q_d * r);
          if (pure_willmore) {
            const real a1 = -inv_rho;
            const real a2 = inv_rho * inv_rho * inv_rho;
            val += -mp.S0 * rho - a1 * r.dot(mp.S1) +
                   real(0.5) * (a1 * mp.tr_d + a2 * qr);
          } else {
            real g0 = 0, g1 = 0, g2 = 0;
            eval_screened_bih_kernel(rho, tau_eff, g0, g1, g2);
            const real a1 = g1 * inv_rho;
            const real a2 = (g2 - a1) * inv_rho * inv_rho;
            val += mp.S0 * g0 - a1 * r.dot(mp.S1) +
                   real(0.5) * (a1 * mp.tr_d + a2 * qr);
          }
        }
        const size_t n0 = near_offsets[static_cast<size_t>(a)];
        const size_t n1 = near_offsets[static_cast<size_t>(a) + 1];
        for (size_t ni = n0; ni < n1; ++ni) {
          const size_t j = static_cast<size_t>(near_leaves[ni]);
          const vec3 d = x - pts[j];
          const real rho = std::sqrt(d.squaredNorm() + bih_eps2);
          if (pure_willmore) {
            val -= coeffs[static_cast<Eigen::Index>(j)] * rho;
          } else {
            real g0 = 0, g1 = 0, g2 = 0;
            eval_screened_bih_kernel(rho, tau_eff, g0, g1, g2);
            val += coeffs[static_cast<Eigen::Index>(j)] * g0;
          }
        }
      } else {
        for (int j = 0; j < m; ++j) {
          const vec3 d = x - pts[static_cast<size_t>(j)];
          const real rho = std::sqrt(d.squaredNorm() + bih_eps2);
          if (pure_willmore) {
            val -= coeffs[j] * rho;
          } else {
            real g0 = 0, g1 = 0, g2 = 0;
            eval_screened_bih_kernel(rho, tau_eff, g0, g1, g2);
            val += coeffs[j] * g0;
          }
        }
      }
      out[a] = val;
    }
  }
};

/// Singularity-free 7-DOF local torus parameterization (κ_M = 1/R >= 0):
/// at κ_M = 0 the torus reduces cleanly and analytically to a cylinder
/// centered at s0 with tangent e_phi and minor radius r.
struct local_torus_state {
  vec3 s0 = vec3::Zero();
  vec3 e_phi = vec3::UnitZ();
  vec3 e_rho = vec3::UnitX();
  vec3 a = vec3::UnitY();
  real kM = real(0);
  real r = real(0.2);
};

struct local_torus_eval {
  real d_tube = real(0);
  real r_dist = real(0);
  real r_tang = real(0);
  real theta = real(0);
  real D = real(1);
  real k_phi = real(0);
  real k_theta = real(0);
  vec3 n_in = vec3::UnitX();
  vec3 t_phi = vec3::UnitZ();
  vec3 t_theta = vec3::UnitY();
};

struct local_torus_fit_result {
  vec3 n_in = vec3::UnitX();
  vec3 t_phi = vec3::UnitZ();
  vec3 t_theta = vec3::UnitY();
  real k_phi = real(0);
  real k_theta = real(0);
  real r = real(0);
  real kM = real(0);
  real rel_rms = real(0);
  real pol_span = real(0);
  real net_spine = real(0);
  real conf = real(0);
};

inline void eval_torus_local(real v_phi, real v_rho, real v_a, real T_phi,
                             real T_rho, real T_a, real km, real r,
                             real &r_dist, real &r_tang) {
  const real D = std::sqrt(
      std::max(real(1e-16), (km * v_phi) * (km * v_phi) +
                                (real(1) - km * v_rho) * (real(1) - km * v_rho)));
  const real delta_rho =
      (km * (v_phi * v_phi + v_rho * v_rho) - real(2) * v_rho) / (D + real(1));
  const real rho = std::sqrt(delta_rho * delta_rho + v_a * v_a);
  r_dist = rho - r;
  if (rho > real(1e-10)) {
    const real inv_rho = real(1) / rho;
    const real t_dot_nin =
        -inv_rho *
        ((delta_rho / D) * (km * v_phi * T_phi - (real(1) - km * v_rho) * T_rho) +
         v_a * T_a);
    r_tang = r * t_dot_nin;
  } else {
    r_tang = real(0);
  }
}

inline local_torus_eval eval_torus_pt(const local_torus_state &st, const vec3 &p,
                                      const vec3 &T_pt) {
  local_torus_eval out;
  const vec3 v = p - st.s0;
  const real v_phi = v.dot(st.e_phi);
  const real v_rho = v.dot(st.e_rho);
  const real v_a = v.dot(st.a);
  const real km = st.kM;
  const real D = std::sqrt(
      std::max(real(1e-16), (km * v_phi) * (km * v_phi) +
                                (real(1) - km * v_rho) * (real(1) - km * v_rho)));
  const real delta_rho =
      (km * (v_phi * v_phi + v_rho * v_rho) - real(2) * v_rho) / (D + real(1));
  const real rho = std::sqrt(delta_rho * delta_rho + v_a * v_a);
  out.d_tube = rho;
  out.r_dist = rho - st.r;
  out.D = D;
  out.theta = std::atan2(v_a, delta_rho);
  const vec3 u_perp =
      (km * v_phi * st.e_phi - (real(1) - km * v_rho) * st.e_rho) / D;
  const vec3 n_out =
      (rho > real(1e-10)) ? vec3((delta_rho * u_perp + v_a * st.a) / rho) : u_perp;
  out.n_in = -n_out;
  out.r_tang = st.r * T_pt.dot(out.n_in);
  const vec3 tp_raw = st.a.cross(u_perp);
  const real tpn = tp_raw.norm();
  out.t_phi = (tpn > real(1e-10)) ? vec3(tp_raw / tpn) : st.e_phi;
  const vec3 tt_raw = out.n_in.cross(out.t_phi);
  const real ttn = tt_raw.norm();
  out.t_theta = (ttn > real(1e-10)) ? vec3(tt_raw / ttn) : st.a;
  out.k_theta = real(1) / std::max(st.r, real(1e-6));
  out.k_phi = (rho > real(1e-10)) ? (km * delta_rho / (D * rho)) : real(0);
  return out;
}

inline local_torus_state
apply_torus_step(const local_torus_state &st,
                 const Eigen::Matrix<real, 7, 1> &dx, real max_kr) {
  local_torus_state ns = st;
  ns.s0 += dx[0] * st.e_rho + dx[1] * st.a;
  const vec3 w_world = dx[2] * st.e_phi + dx[3] * st.e_rho + dx[4] * st.a;
  const real ang = w_world.norm();
  if (ang > real(1e-12)) {
    const mat3 R = Eigen::AngleAxis<real>(std::min(ang, real(0.5)), w_world / ang)
                       .toRotationMatrix();
    ns.e_phi = (R * st.e_phi).normalized();
    ns.e_rho = (R * st.e_rho).normalized();
    ns.e_rho = (ns.e_rho - ns.e_rho.dot(ns.e_phi) * ns.e_phi).normalized();
    ns.a = ns.e_phi.cross(ns.e_rho).normalized();
  }
  ns.r = std::clamp(st.r + dx[6], real(1e-4), real(1e3));
  ns.kM = std::clamp(st.kM + dx[5], real(0), max_kr / std::max(ns.r, real(1e-4)));
  return ns;
}

inline bool fit_local_torus(const std::vector<vec3> &wp,
                            const std::vector<vec3> &wT,
                            const std::vector<real> &ws,
                            const std::vector<real> &ww, real smax,
                            const dupin_torus_params &cfg, real l_ref,
                            bool ordered_strand, const vec3 &p_center,
                            const vec3 &T_center, local_torus_fit_result &out) {
  const size_t m = wp.size();
  if (m < 9 || !(smax > real(1e-6)))
    return false;
  const real max_kr = std::clamp(cfg.max_aspect_kr, real(0.05), real(0.96));
  const real tang_w = std::max(cfg.tangent_w, real(0));
  const real min_r = std::max(cfg.min_r_seg_scale * l_ref, real(1e-4));

  auto mean_around = [&](real sc, real sig) -> vec3 {
    vec3 sum = vec3::Zero();
    real wsum = 0;
    for (size_t k = 0; k < m; ++k) {
      const real z = (ws[k] - sc) / sig;
      const real w = std::exp(-real(0.5) * z * z);
      sum += w * wp[k];
      wsum += w;
    }
    return sum / std::max(wsum, real(1e-12));
  };

  const real sig = real(0.35) * smax;
  const vec3 c0 = mean_around(-real(0.55) * smax, sig);
  const vec3 c1 = mean_around(real(0.0), sig);
  const vec3 c2 = mean_around(real(0.55) * smax, sig);
  const vec3 d1 = c1 - c0;
  const vec3 d2 = c2 - c1;
  const vec3 chord = c2 - c0;
  const real l1 = d1.norm();
  const real l2 = d2.norm();
  const real l3 = chord.norm();
  if (!(l3 > real(1e-6)))
    return false;

  local_torus_state st;
  st.s0 = c1;
  st.e_phi = chord / l3;
  const vec3 cr = d1.cross(d2);
  const real crn = cr.norm();
  const real k_est =
      (l1 * l2 * l3 > real(1e-10)) ? (real(2) * crn / (l1 * l2 * l3)) : real(0);
  bool frame_set = false;
  if (crn > real(1e-10) && k_est > real(1e-5)) {
    const vec3 bend =
        (d2 / std::max(l2, real(1e-8))) - (d1 / std::max(l1, real(1e-8)));
    const vec3 er = bend - bend.dot(st.e_phi) * st.e_phi;
    const real ern = er.norm();
    if (ern > real(1e-8)) {
      st.e_rho = er / ern;
      st.a = st.e_phi.cross(st.e_rho).normalized();
      st.kM = k_est;
      frame_set = true;
    }
  }
  if (!frame_set) {
    const vec3 ref =
        (std::abs(st.e_phi[2]) < real(0.9)) ? vec3::UnitZ() : vec3::UnitX();
    st.e_rho = (ref - ref.dot(st.e_phi) * st.e_phi).normalized();
    st.a = st.e_phi.cross(st.e_rho).normalized();
    st.kM = real(0);
  }

  std::vector<real> dists(m);
  for (size_t k = 0; k < m; ++k)
    dists[k] = eval_torus_pt(st, wp[k], wT[k]).d_tube;
  std::nth_element(dists.begin(), dists.begin() + dists.size() / 2,
                   dists.end());
  st.r = std::max(dists[dists.size() / 2], real(1e-4));
  st.kM = std::min(st.kM, max_kr / st.r);

  using Vec7 = Eigen::Matrix<real, 7, 1>;
  using Mat7 = Eigen::Matrix<real, 7, 7>;
  const int n_iters = std::max(cfg.max_iters, 1);
  std::vector<real> vp(m), vr(m), va(m), tp(m), tr(m), ta(m);

  auto eval_cost = [&](const local_torus_state &s, real hc) -> real {
    real c = 0;
    real wsum = 0;
    for (size_t k = 0; k < m; ++k) {
      const vec3 v = wp[k] - s.s0;
      const real v_phi = v.dot(s.e_phi);
      const real v_rho = v.dot(s.e_rho);
      const real v_a = v.dot(s.a);
      const real T_phi = wT[k].dot(s.e_phi);
      const real T_rho = wT[k].dot(s.e_rho);
      const real T_a = wT[k].dot(s.a);
      real rd = 0, rt = 0;
      eval_torus_local(v_phi, v_rho, v_a, T_phi, T_rho, T_a, s.kM, s.r, rd, rt);
      const real wd = ww[k] * numeric::huber_weight(rd, hc);
      const real wt = ww[k] * tang_w * numeric::huber_weight(rt, hc);
      c += wd * rd * rd + wt * rt * rt;
      wsum += ww[k];
    }
    return c / std::max(wsum, real(1e-12));
  };

  auto refine_torus = [&](local_torus_state &s_ref) -> real {
    real lam = real(1e-2);
    for (int it = 0; it < n_iters; ++it) {
      const real r_safe = std::max(s_ref.r, real(1e-3));
      const real hc = std::max(cfg.irls_huber_frac, real(0.05)) * r_safe;
      const real el = real(1e-5) * r_safe;
      const real ea = real(1e-5);
      const real ek = real(1e-5) / r_safe;

      for (size_t k = 0; k < m; ++k) {
        const vec3 v = wp[k] - s_ref.s0;
        vp[k] = v.dot(s_ref.e_phi);
        vr[k] = v.dot(s_ref.e_rho);
        va[k] = v.dot(s_ref.a);
        tp[k] = wT[k].dot(s_ref.e_phi);
        tr[k] = wT[k].dot(s_ref.e_rho);
        ta[k] = wT[k].dot(s_ref.a);
      }

      Mat7 H = Mat7::Zero();
      Vec7 g = Vec7::Zero();
      real wsum = 0;
      real c0 = 0;
      for (size_t k = 0; k < m; ++k) {
        real rd0 = 0, rt0 = 0;
        eval_torus_local(vp[k], vr[k], va[k], tp[k], tr[k], ta[k], s_ref.kM,
                         s_ref.r, rd0, rt0);
        const real wd = ww[k] * numeric::huber_weight(rd0, hc);
        const real wt = ww[k] * tang_w * numeric::huber_weight(rt0, hc);
        wsum += ww[k];
        c0 += wd * rd0 * rd0 + wt * rt0 * rt0;

        Vec7 Jd, Jt;
        real rdp = 0, rtp = 0;
        eval_torus_local(vp[k], vr[k] - el, va[k], tp[k], tr[k], ta[k],
                         s_ref.kM, s_ref.r, rdp, rtp);
        Jd[0] = (rdp - rd0) / el;
        Jt[0] = (rtp - rt0) / el;

        eval_torus_local(vp[k], vr[k], va[k] - el, tp[k], tr[k], ta[k],
                         s_ref.kM, s_ref.r, rdp, rtp);
        Jd[1] = (rdp - rd0) / el;
        Jt[1] = (rtp - rt0) / el;

        eval_torus_local(vp[k], vr[k] + ea * va[k], va[k] - ea * vr[k], tp[k],
                         tr[k] + ea * ta[k], ta[k] - ea * tr[k], s_ref.kM,
                         s_ref.r, rdp, rtp);
        Jd[2] = (rdp - rd0) / ea;
        Jt[2] = (rtp - rt0) / ea;

        eval_torus_local(vp[k] - ea * va[k], vr[k], va[k] + ea * vp[k],
                         tp[k] - ea * ta[k], tr[k], ta[k] + ea * tp[k],
                         s_ref.kM, s_ref.r, rdp, rtp);
        Jd[3] = (rdp - rd0) / ea;
        Jt[3] = (rtp - rt0) / ea;

        eval_torus_local(vp[k] + ea * vr[k], vr[k] - ea * vp[k], va[k],
                         tp[k] + ea * tr[k], tr[k] - ea * tp[k], ta[k],
                         s_ref.kM, s_ref.r, rdp, rtp);
        Jd[4] = (rdp - rd0) / ea;
        Jt[4] = (rtp - rt0) / ea;

        eval_torus_local(vp[k], vr[k], va[k], tp[k], tr[k], ta[k],
                         s_ref.kM + ek, s_ref.r, rdp, rtp);
        Jd[5] = (rdp - rd0) / ek;
        Jt[5] = (rtp - rt0) / ek;

        Jd[6] = real(-1);
        Jt[6] = rt0 / std::max(s_ref.r, real(1e-6));

        H.noalias() += wd * (Jd * Jd.transpose()) + wt * (Jt * Jt.transpose());
        g.noalias() += wd * rd0 * Jd + wt * rt0 * Jt;
      }
      const real inv_ws = real(1) / std::max(wsum, real(1e-12));
      H *= inv_ws;
      g *= inv_ws;
      c0 *= inv_ws;

      Mat7 Hd = H;
      for (int d = 0; d < 7; ++d)
        Hd(d, d) += lam * std::max(H(d, d), real(1e-4)) + real(1e-8);
      const Vec7 dx = -Hd.ldlt().solve(g);
      if (!dx.allFinite())
        break;
      const local_torus_state cand = apply_torus_step(s_ref, dx, max_kr);
      const real c1 = eval_cost(cand, hc);
      if (std::isfinite(c1) && c1 < c0) {
        s_ref = cand;
        lam = std::max(lam * real(0.3), real(1e-5));
        if (std::abs(c0 - c1) < real(1e-9) * std::max(c0, real(1e-8)))
          break;
      } else {
        lam = std::min(lam * real(5.0), real(1e3));
      }
    }
    if (!std::isfinite(s_ref.r) || !(s_ref.r > real(1e-8)))
      return std::numeric_limits<real>::infinity();
    real rms2 = 0, wsum = 0;
    for (size_t k = 0; k < m; ++k) {
      const vec3 v = wp[k] - s_ref.s0;
      real rd = 0, rt = 0;
      eval_torus_local(v.dot(s_ref.e_phi), v.dot(s_ref.e_rho),
                       v.dot(s_ref.a), wT[k].dot(s_ref.e_phi),
                       wT[k].dot(s_ref.e_rho), wT[k].dot(s_ref.a), s_ref.kM,
                       s_ref.r, rd, rt);
      rms2 += ww[k] * rd * rd;
      wsum += ww[k];
    }
    const real rel = std::sqrt(rms2 / std::max(wsum, real(1e-12))) / s_ref.r;
    return std::isfinite(rel) ? rel : std::numeric_limits<real>::infinity();
  };

  const real rms_a = refine_torus(st);
  if (!(rms_a <= real(0.03)) &&
      (st.kM > real(1e-3) || !std::isfinite(rms_a))) {
    vec3 p_mean = vec3::Zero();
    vec3 t_mean = vec3::Zero();
    real w_tot = 0;
    for (size_t k = 0; k < m; ++k) {
      p_mean += ww[k] * wp[k];
      t_mean += ww[k] * wT[k];
      w_tot += ww[k];
    }
    local_torus_state st_cyl;
    st_cyl.s0 = p_mean / std::max(w_tot, real(1e-12));
    const real tn = t_mean.norm();
    st_cyl.e_phi = (ordered_strand && tn > real(0.25) * w_tot)
                       ? vec3(t_mean / tn)
                       : vec3(chord / l3);
    const vec3 ref =
        (std::abs(st_cyl.e_phi[2]) < real(0.9)) ? vec3::UnitZ() : vec3::UnitX();
    st_cyl.e_rho = (ref - ref.dot(st_cyl.e_phi) * st_cyl.e_phi).normalized();
    st_cyl.a = st_cyl.e_phi.cross(st_cyl.e_rho).normalized();
    st_cyl.kM = real(0);
    for (size_t k = 0; k < m; ++k)
      dists[k] = eval_torus_pt(st_cyl, wp[k], wT[k]).d_tube;
    std::nth_element(dists.begin(), dists.begin() + dists.size() / 2,
                     dists.end());
    st_cyl.r = std::max(dists[dists.size() / 2], real(1e-4));

    const real rms_b = refine_torus(st_cyl);
    if (std::isfinite(rms_b) && (!std::isfinite(rms_a) || rms_b < rms_a) &&
        (st_cyl.r >= min_r || !(st.r >= min_r))) {
      st = st_cyl;
    }
  }

  if (!std::isfinite(st.r) || !(st.r >= min_r) || !std::isfinite(st.kM) ||
      !(st.kM >= real(0)) || !(st.kM * st.r <= max_kr + real(1e-5))) {
    return false;
  }

  std::vector<local_torus_eval> evs(m);
  real rms2 = 0;
  real wsum = 0;
  for (size_t k = 0; k < m; ++k) {
    evs[k] = eval_torus_pt(st, wp[k], wT[k]);
    rms2 += ww[k] * evs[k].r_dist * evs[k].r_dist;
    wsum += ww[k];
  }
  const real rel_rms = std::sqrt(rms2 / std::max(wsum, real(1e-12))) / st.r;

  real pol_span = 0;
  real net_spine = 0;
  real pol_spread = 0;
  if (ordered_strand) {
    real uw = evs[0].theta;
    real tmin = uw;
    real tmax = uw;
    real spine_acc = 0;
    for (size_t k = 1; k < m; ++k) {
      real dt = evs[k].theta - evs[k - 1].theta;
      while (dt > real(M_PI))
        dt -= real(2) * real(M_PI);
      while (dt < -real(M_PI))
        dt += real(2) * real(M_PI);
      uw += dt;
      tmin = std::min(tmin, uw);
      tmax = std::max(tmax, uw);

      const vec3 t_sum = evs[k - 1].t_phi + evs[k].t_phi;
      const real tn = t_sum.norm();
      const vec3 t_mid = (tn > real(1e-8)) ? vec3(t_sum / tn) : evs[k].t_phi;
      const real D_mid = real(0.5) * (evs[k - 1].D + evs[k].D);
      spine_acc += (wp[k] - wp[k - 1]).dot(t_mid) / std::max(D_mid, real(1e-4));
    }
    pol_span = tmax - tmin;
    net_spine = std::abs(spine_acc);
    if (!std::isfinite(pol_span) || !(pol_span >= cfg.min_poloidal_rad) ||
        !std::isfinite(net_spine) ||
        !(net_spine >= cfg.min_spine_r_ratio * st.r) ||
        !std::isfinite(rel_rms) || !(rel_rms <= cfg.max_rel_rms)) {
      return false;
    }
  } else {
    real c_th = 0;
    real s_th = 0;
    real s_phi_min = std::numeric_limits<real>::infinity();
    real s_phi_max = -std::numeric_limits<real>::infinity();
    vec3 p_bar = vec3::Zero();
    real flow2_sum = 0;
    for (size_t k = 0; k < m; ++k) {
      c_th += ww[k] * std::cos(evs[k].theta);
      s_th += ww[k] * std::sin(evs[k].theta);
      p_bar += ww[k] * wp[k];
      const real tf = wT[k].dot(evs[k].t_phi);
      flow2_sum += ww[k] * tf * tf;
      const vec3 v = wp[k] - st.s0;
      const real vp_k = v.dot(st.e_phi);
      const real vr_k = v.dot(st.e_rho);
      const real s_phi =
          (st.kM * std::max(std::abs(vp_k), std::abs(vr_k)) > real(1e-4))
              ? (std::atan2(st.kM * vp_k, real(1) - st.kM * vr_k) / st.kM)
              : vp_k;
      s_phi_min = std::min(s_phi_min, s_phi);
      s_phi_max = std::max(s_phi_max, s_phi);
    }
    const real inv_w = real(1) / std::max(wsum, real(1e-12));
    p_bar *= inv_w;
    mat3 C_wp = mat3::Zero();
    for (size_t k = 0; k < m; ++k) {
      const vec3 dv = wp[k] - p_bar;
      C_wp.noalias() += ww[k] * (dv * dv.transpose());
    }
    C_wp *= inv_w;
    Eigen::SelfAdjointEigenSolver<mat3> es_cov(C_wp);
    const real l0_cov = (es_cov.info() == Eigen::Success)
                            ? std::max(es_cov.eigenvalues()[0], real(0))
                            : real(0);
    const real spine_flow = std::sqrt(flow2_sum * inv_w);
    const real c_bar = c_th * inv_w;
    const real s_bar = s_th * inv_w;
    pol_spread = real(1) - std::sqrt(c_bar * c_bar + s_bar * s_bar);
    net_spine = s_phi_max - s_phi_min;
    pol_span = pol_spread * real(2) * real(M_PI);
    if (!std::isfinite(l0_cov) ||
        !(std::sqrt(std::max(l0_cov, real(0))) >= real(0.08) * st.r) ||
        !std::isfinite(spine_flow) || !(spine_flow >= real(0.10)) ||
        !std::isfinite(pol_spread) || !(pol_spread >= cfg.min_poloidal_spread) ||
        !std::isfinite(net_spine) ||
        !(net_spine >= cfg.min_spine_r_ratio * st.r) ||
        !std::isfinite(rel_rms) || !(rel_rms <= cfg.max_rel_rms)) {
      return false;
    }
  }

  const local_torus_eval evc = eval_torus_pt(st, p_center, T_center);
  vec3 n_cand = evc.n_in - evc.n_in.dot(T_center) * T_center;
  const real ncn = n_cand.norm();
  if (!std::isfinite(ncn) || !(ncn > real(1e-8)) ||
      !std::isfinite(evc.k_phi) || !std::isfinite(evc.k_theta)) {
    return false;
  }
  n_cand /= ncn;

  auto smoothstep01 = [](real t) -> real {
    const real c = std::clamp(t, real(0), real(1));
    return c * c * (real(3) - real(2) * c);
  };
  const real c_rms = smoothstep01(
      (cfg.max_rel_rms - rel_rms) /
      std::max(real(0.70) * cfg.max_rel_rms, real(1e-4)));
  const real c_pol =
      ordered_strand
          ? (real(0.25) +
             real(0.75) *
                 smoothstep01((pol_span - cfg.min_poloidal_rad) / real(1.5)))
          : (real(0.25) +
             real(0.75) *
                 smoothstep01((pol_spread - cfg.min_poloidal_spread) /
                              real(0.45)));

  out.n_in = n_cand;
  out.t_phi = evc.t_phi;
  out.t_theta = evc.t_theta;
  out.k_phi = evc.k_phi;
  out.k_theta = evc.k_theta;
  out.r = st.r;
  out.kM = st.kM;
  out.rel_rms = rel_rms;
  out.pol_span = pol_span;
  out.net_spine = net_spine;
  out.conf = std::clamp(c_rms * c_pol, real(0.05), real(1.0));
  return true;
}

} // namespace detail_df

struct dupin_field {
  dupin_field_mode mode = dupin_field_mode::darboux_sheet;
  real shepard_p = real(3.0);
  real core_eps = real(0.05);
  real bh_eps = real(0.35);
  real bh_tol = real(1e-4);
  real tension = real(0.0);    ///< >0: membrane tension τ in Δ²f - τ²Δf = 0
  real farfield_v = real(0.0); ///< >0: pure-Willmore far-field closure value on bounding manifold
  real farfield_r_scale = real(1.22); ///< outer closure manifold scale / fitted knot extent
  real farfield_slope = real(0.35); ///< Hermite outward slope ∂_n f > 0 at closure boundary
  int farfield_sites = 48;     ///< surface sites for far-field Willmore closure (legacy alias)
  dupin_farfield_shape farfield_shape =
      dupin_farfield_shape::auto_fit; ///< auto_fit / sphere / torus / ellipsoid / mobius_inversion / rolling / none
  dupin_local_fit_config local_fit{};
  dupin_probe_config probes{};
  dupin_willmore_config willmore{};
  real gravity = real(0.0);           ///< >0: downward isotropic load curvature/envelope bias
  bool floor_enable = false;          ///< compliant floor contact plane n_floor·x >= floor_d
  bool floor_auto = true;             ///< auto-seat floor beneath knot min(x·n_floor) in build()
  real floor_d = real(0.0);           ///< explicit plane offset along floor_normal when !floor_auto
  real floor_clearance = real(0.0);   ///< auto-floor gap beneath min_i(x_i·n_floor)
  real floor_stiffness = real(25.0);  ///< C¹ foundation stiffness below floor_d
  vec3 floor_normal = vec3(0, 0, 1);  ///< upward unit normal of floor plane
  int max_bih_sites = 0;         ///< <=0: use all curve vertices (BH-GMRES)
  int bh_gmres_threshold = 180;  ///< >threshold: equilibrated BH-GMRES instead of dense LU
  int bh_gmres_max_iters = 480;
  real bh_gmres_tol = real(1e-6);
  /// Krylov backend for matrix-free BH polyharmonic saddle solves (slightly
  /// nonsymmetric with zero saddle diagonal, so use GMRES-family backends:
  /// `restarted_gmres` or `eigen_gmres`).
  numeric::krylov_method bh_krylov_method =
      numeric::krylov_method::restarted_gmres;
  int bh_gmres_restart = 80;
  int last_gmres_iters = 0;
  real last_gmres_rel_res = real(0);
  int last_torus_accepted = 0;
  int last_dipole_accepted = 0;

  bool fit_darboux_dupin = true;  ///< fit local Lie-Dupin cyclide along Darboux strip for S = [[kn, tg], [tg, kp]]
  bool fit_spatial_quadric_frame = true; ///< refine frame & shape from N-point spatial tangent-constrained quadric
  // Per-vertex foot frame & minimal-saddle Darboux quadrics + Lie spheres
  std::vector<vec3> pts;
  std::vector<vec3> T;
  std::vector<vec3> n_in;     ///< unit inward normal at foot
  std::vector<vec3> b;        ///< T × n_in
  std::vector<real> w_seg;    ///< arc-length weights
  std::vector<real> kappa_n;    ///< signed normal curvature along T in n_in
  std::vector<real> tau_g;      ///< signed geodesic torsion -N'·b = S(0,1)
  std::vector<real> kappa_perp; ///< signed normal curvature along b = S(1,1)
  std::vector<real> dupin_fit_weight; ///< per-vertex confidence weight of local Lie-Dupin fit
  std::vector<mat2> S_darboux;  ///< full 2x2 Darboux shape operator in (T, b)
  std::vector<real> willmore_p; ///< frozen conservative normal Willmore inflation pressure per vertex
  std::vector<real> d_nonlocal; ///< minimum non-adjacent chord distance
  std::vector<real> shep_eps2;  ///< per-vertex adaptive Shepard core softening²
  std::vector<mat6> H_sigma;  ///< full 2x2 Darboux foot quadric (symmetric 6x6)
  std::vector<vec6> curve_lie_S;
  std::vector<vec6> curve_lie_P;
  lie_sphere_tree::ptr curve_lie_tree;
  detail_df::sheet_bh_tree sheet_bh;

  // Biharmonic RBF state (Δ²f = 0 seeded from foot quadrics H_i)
  std::vector<vec3> bih_pts;
  Eigen::Matrix<real, Eigen::Dynamic, 1> bih_coeffs; ///< [c_0..c_{M-1}; a_0..a_3]
  detail_df::bih_bh_tree bih_bh;
  real bih_eps = real(0.05);
  real bih_eps2 = real(1e-6);
  real knot_r_rms = real(1.0);
  real knot_r_max = real(1.0);
  vec3 knot_mean = vec3::Zero();

  // Fitted far-field frame (magnetic-dipole axis + PCA) for unknot torus / ellipsoid
  vec3 far_e1 = vec3::UnitX();
  vec3 far_e2 = vec3::UnitY();
  vec3 far_e3 = vec3::UnitZ();
  real far_R_maj = real(1.0);
  real far_r_tube = real(0.5);
  vec3 far_r_ell = vec3::Ones();
  dupin_farfield_shape resolved_farfield_shape = dupin_farfield_shape::sphere;

  // Möbius-inverted Dupin cyclide state
  vec3 mob_beta = vec3::Zero();
  real mob_scale = real(1.0);
  real mob_R_maj = real(1.0);
  real mob_r_tube = real(0.5);
  vec3 mob_r_ell = vec3::Ones();
  bool mob_use_torus = false;

  // Exterior rolling-sphere & groove probe centers + outward normals + radii + Lie spheres
  struct far_probe {
    vec3 pos = vec3::Zero();
    vec3 n_out = vec3::UnitZ();
    real radius = real(0);
    vec6 S = vec6::Zero();
    bool is_groove = false;
  };
  std::vector<far_probe> far_probes;
  lie_sphere_tree::ptr probe_lie_tree;
  std::vector<vec3> floor_probes;
  real far_r_roll = real(0.5);
  real far_rolling_rmax = real(1.0);
  vec3 resolved_floor_normal = vec3(0, 0, 1);
  real resolved_floor_d = real(0);

  real eval_floor_barrier(const vec3 &x, vec3 *grad_out = nullptr,
                          mat3 *hess_out = nullptr) const {
    if (!floor_enable || floor_stiffness <= real(0))
      return real(0);
    const real exc = resolved_floor_d - x.dot(resolved_floor_normal);
    if (exc <= real(0))
      return real(0);
    const real scale_f = std::max(knot_r_rms, real(1e-3));
    const real coeff = floor_stiffness * (real(0.1) / scale_f);
    if (grad_out)
      *grad_out += (-real(2) * coeff * exc) * resolved_floor_normal;
    if (hess_out)
      *hess_out +=
          (real(2) * coeff) *
          (resolved_floor_normal * resolved_floor_normal.transpose());
    return coeff * exc * exc;
  }

  int effective_farfield_sites() const {
    return (farfield_sites != 48) ? farfield_sites : probes.farfield_sites;
  }

  dupin_farfield_shape effective_farfield_shape() const {
    return (farfield_shape != dupin_farfield_shape::auto_fit)
               ? farfield_shape
               : probes.farfield_shape;
  }

  real effective_farfield_v() const {
    return (farfield_v != real(0.0)) ? farfield_v : probes.farfield_v;
  }

  real effective_farfield_r_scale() const {
    return (farfield_r_scale != real(1.22)) ? farfield_r_scale
                                            : probes.farfield_r_scale;
  }

  real effective_farfield_slope() const {
    return (farfield_slope != real(0.35)) ? farfield_slope
                                          : probes.farfield_slope;
  }

  real effective_ref_seg_len() const {
    if (local_fit.ref_seg_len > real(1e-8))
      return local_fit.ref_seg_len;
    if (w_seg.empty())
      return real(0);
    real sum = 0;
    for (real wv : w_seg)
      sum += wv;
    return sum / static_cast<real>(w_seg.size());
  }

  bool farfield_active() const {
    return effective_farfield_v() > real(0) &&
           resolved_farfield_shape != dupin_farfield_shape::none &&
           effective_farfield_shape() != dupin_farfield_shape::none;
  }

  real farfield_shell_r() const {
    const real ff_r_scale = effective_farfield_r_scale();
    if (!farfield_active())
      return real(1.22) * std::max(knot_r_max, knot_r_rms);
    if (resolved_farfield_shape == dupin_farfield_shape::rolling) {
      return std::max(far_rolling_rmax + real(0.35) * far_r_roll,
                      ff_r_scale * std::max(knot_r_max, knot_r_rms));
    }
    if (resolved_farfield_shape == dupin_farfield_shape::mobius_inversion) {
      const real r_can = mob_use_torus
                             ? (mob_R_maj + ff_r_scale * std::max(mob_r_tube, real(1e-3)))
                             : (ff_r_scale * mob_r_ell.maxCoeff());
      const real bn = mob_beta.norm();
      const real amp = real(1) / std::max(real(1) - bn * (r_can / std::max(mob_scale, real(1e-4))), real(0.35));
      return std::max(r_can * amp, ff_r_scale * std::max(knot_r_max, knot_r_rms));
    }
    if (resolved_farfield_shape == dupin_farfield_shape::torus) {
      return far_R_maj + ff_r_scale * std::max(far_r_tube, real(1e-3));
    }
    if (resolved_farfield_shape == dupin_farfield_shape::ellipsoid) {
      return ff_r_scale * far_r_ell.maxCoeff();
    }
    return ff_r_scale * std::max(knot_r_max, knot_r_rms);
  }

  /// Canonical excess for torus or 3-axis ellipsoid relative to offset vector `d`.
  real canonical_basin_excess(const vec3 &d, bool use_torus, real Rm, real rt,
                              const vec3 &rell, vec3 *grad_out = nullptr) const {
    if (use_torus) {
      const real c1 = d.dot(far_e1);
      const real c2 = d.dot(far_e2);
      const real z = d.dot(far_e3);
      const real rho = std::sqrt(c1 * c1 + c2 * c2);
      const real dr = rho - Rm;
      const real r_tor = std::sqrt(dr * dr + z * z);
      const real exc = r_tor - rt;
      if (grad_out) {
        if (r_tor > real(1e-12) && rho > real(1e-12)) {
          const vec3 er = (c1 * far_e1 + c2 * far_e2) / rho;
          *grad_out = (dr * er + z * far_e3) / r_tor;
        } else {
          *grad_out = far_e3;
        }
      }
      return exc;
    }
    const vec3 q(d.dot(far_e1) / rell[0], d.dot(far_e2) / rell[1],
                 d.dot(far_e3) / rell[2]);
    const real qn = q.norm();
    const real r_min = std::max(rell.minCoeff(), real(1e-4));
    const real exc = (qn - real(1)) * r_min;
    if (grad_out) {
      if (qn > real(1e-12)) {
        const vec3 g = (q[0] / rell[0]) * far_e1 +
                       (q[1] / rell[1]) * far_e2 +
                       (q[2] / rell[2]) * far_e3;
        *grad_out = g * (r_min / qn);
      } else {
        *grad_out = far_e3;
      }
    }
    return exc;
  }

  /// Signed normalized excess outside the active far-field basin (<=0 inside basin).
  real farfield_excess(const vec3 &x, vec3 *grad_out = nullptr,
                       real *ref_scale_out = nullptr) const {
    if (!farfield_active()) {
      if (ref_scale_out)
        *ref_scale_out = knot_r_max;
      return real(0);
    }
    const vec3 d = x - knot_mean;
    if (resolved_farfield_shape == dupin_farfield_shape::torus) {
      if (ref_scale_out)
        *ref_scale_out = far_r_tube;
      return canonical_basin_excess(d, true, far_R_maj, far_r_tube, far_r_ell,
                                    grad_out);
    }
    if (resolved_farfield_shape == dupin_farfield_shape::ellipsoid) {
      if (ref_scale_out)
        *ref_scale_out = far_r_ell.minCoeff();
      return canonical_basin_excess(d, false, far_R_maj, far_r_tube, far_r_ell,
                                    grad_out);
    }
    if (resolved_farfield_shape == dupin_farfield_shape::mobius_inversion) {
      if (ref_scale_out)
        *ref_scale_out = mob_use_torus ? mob_r_tube : mob_r_ell.minCoeff();
      const real inv_L = real(1) / std::max(mob_scale, real(1e-4));
      mat3 J;
      const vec3 u =
          detail_df::mobius_boost(d * inv_L, -mob_beta, grad_out ? &J : nullptr);
      vec3 gu = far_e3;
      const real exc = canonical_basin_excess(
          u * mob_scale, mob_use_torus, mob_R_maj, mob_r_tube, mob_r_ell,
          grad_out ? &gu : nullptr);
      if (grad_out)
        *grad_out = J.transpose() * gu;
      return exc;
    }
    if (resolved_farfield_shape == dupin_farfield_shape::rolling &&
        !far_probes.empty()) {
      if (ref_scale_out)
        *ref_scale_out = far_r_roll;
      const auto [d2_k, j_k] = sheet_bh.nearest_dist2(x, pts);
      const real d_k = std::sqrt(d2_k);
      const real r_gate = real(0.78) * far_r_roll;
      const real exc = d_k - r_gate;
      if (grad_out) {
        *grad_out = (d_k > real(1e-12)) ? vec3((x - pts[j_k]) / d_k) : far_e3;
      }
      return exc;
    }
    if (ref_scale_out)
      *ref_scale_out = knot_r_max;
    const real r = d.norm();
    if (grad_out)
      *grad_out = (r > real(1e-12)) ? vec3(d / r) : far_e3;
    return r - knot_r_max;
  }

  void build(const std::vector<vec3> &x,
             const conformal_seifert_config &cs_cfg, int n0 = 0,
             const std::vector<vec3> *carried_n_edge = nullptr,
             const conformal_seifert_manifolds *precomputed_mf = nullptr,
             const curve_components *comps_in = nullptr) {
    const size_t n = x.size();
    pts = x;
    H_sigma.clear();
    kappa_n.clear();
    tau_g.clear();
    kappa_perp.clear();
    dupin_fit_weight.clear();
    S_darboux.clear();
    d_nonlocal.clear();
    shep_eps2.clear();
    curve_lie_S.clear();
    curve_lie_P.clear();
    curve_lie_tree.reset();
    probe_lie_tree.reset();
    floor_probes.clear();
    bih_pts.clear();
    bih_coeffs.resize(0, 1);
    last_gmres_iters = 0;
    last_gmres_rel_res = real(0);
    last_torus_accepted = 0;
    last_dipole_accepted = 0;
    if (n < 4)
      return;

    resolved_floor_normal = (floor_normal.norm() > real(1e-12))
                                ? vec3(floor_normal.normalized())
                                : vec3::UnitZ();
    if (floor_enable && floor_auto) {
      real min_proj = std::numeric_limits<real>::infinity();
      for (const vec3 &p : x)
        min_proj = std::min(min_proj, p.dot(resolved_floor_normal));
      resolved_floor_d =
          std::isfinite(min_proj) ? (min_proj - floor_clearance) : floor_d;
    } else {
      resolved_floor_d = floor_d;
    }

    const curve_components resolved_comps =
        curve_components::resolve(static_cast<int>(n), n0, comps_in);
    const auto eg = detail_cs::compute_edge_geom(x, n0, &resolved_comps);
    conformal_seifert_manifolds local_mf;
    const conformal_seifert_manifolds &mf =
        (precomputed_mf && precomputed_mf->T.size() == n &&
         precomputed_mf->n_seifert.size() == n)
            ? *precomputed_mf
            : (local_mf = build_conformal_seifert_manifolds(
                   x, cs_cfg, n0, nullptr, nullptr, carried_n_edge, true,
                   &resolved_comps));
    T = mf.T;
    n_in = mf.n_seifert;
    b.resize(n);
    w_seg.resize(n);
    kappa_n.resize(n);
    tau_g.resize(n);
    kappa_perp.resize(n);
    dupin_fit_weight.assign(n, real(0));
    S_darboux.assign(n, mat2::Zero());
    willmore_p.clear();
    d_nonlocal.resize(n);
    shep_eps2.resize(n);
    H_sigma.resize(n);

    std::vector<int> nxt, prv;
    detail_cs::build_next_prev(static_cast<int>(n), n0, nxt, prv,
                               &resolved_comps);
    std::vector<int> comp_id(n, 0);
    for (size_t i = 0; i < n; ++i) {
      comp_id[i] =
          resolved_comps.find_component(static_cast<int>(i), static_cast<int>(n));
      const size_t ip = static_cast<size_t>(prv[i]);
      w_seg[i] = real(0.5) * (eg.w[ip] + eg.w[i]);
      b[i] = T[i].cross(n_in[i]).normalized();
    }
    std::vector<real> arc_s(n, real(0));
    const auto comps_list = detail_cs::components(static_cast<int>(n), n0,
                                                  &resolved_comps);
    std::vector<real> comp_len(comps_list.size(), real(0));
    for (size_t c = 0; c < comps_list.size(); ++c) {
      const auto &comp = comps_list[c];
      real acc = 0;
      for (int k = comp.c0; k < comp.c1; ++k) {
        arc_s[static_cast<size_t>(k)] = acc;
        const int kn = nxt[static_cast<size_t>(k)];
        acc += (x[static_cast<size_t>(kn)] - x[static_cast<size_t>(k)]).norm();
      }
      comp_len[c] = acc;
    }

    vec3 mean = vec3::Zero();
    for (const vec3 &p : x)
      mean += p;
    mean /= real(n);
    knot_mean = mean;
    real r2_sum = 0;
    real r2_max = 0;
    for (const vec3 &p : x) {
      const real d2 = (p - mean).squaredNorm();
      r2_sum += d2;
      r2_max = std::max(r2_max, d2);
    }
    knot_r_rms = std::max(std::sqrt(r2_sum / real(n)), real(1e-4));
    knot_r_max = std::max(std::sqrt(r2_max), knot_r_rms);

    // Fit dipole / PCA unknot torus & ellipsoid far-field geometry
    vec3 area_vec = vec3::Zero();
    for (size_t i = 0; i < n; ++i) {
      const vec3 p0 = x[i] - mean;
      const vec3 p1 = x[static_cast<size_t>(nxt[i])] - mean;
      area_vec += real(0.5) * p0.cross(p1);
    }
    mat3 cov = mat3::Zero();
    for (const vec3 &p : x) {
      const vec3 d = p - mean;
      cov += d * d.transpose();
    }
    cov /= real(n);
    Eigen::SelfAdjointEigenSolver<mat3> es(cov);
    vec3 e3 = vec3::UnitZ();
    if (area_vec.norm() > real(1e-4) * knot_r_rms * knot_r_rms) {
      e3 = area_vec.normalized();
    } else if (es.info() == Eigen::Success) {
      e3 = es.eigenvectors().col(0).normalized();
    }
    // Orthonormal (e1, e2) in the major plane ⊥ e3 via 2D PCA
    vec3 u_ref = std::abs(e3[2]) < real(0.9) ? vec3(0, 0, 1) : vec3(1, 0, 0);
    vec3 t1 = (u_ref - u_ref.dot(e3) * e3).normalized();
    vec3 t2 = e3.cross(t1).normalized();
    Eigen::Matrix2d cov2 = Eigen::Matrix2d::Zero();
    for (const vec3 &p : x) {
      const vec3 d = p - mean;
      const double u1 = static_cast<double>(d.dot(t1));
      const double u2 = static_cast<double>(d.dot(t2));
      cov2(0, 0) += u1 * u1;
      cov2(0, 1) += u1 * u2;
      cov2(1, 0) += u1 * u2;
      cov2(1, 1) += u2 * u2;
    }
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> es2(cov2);
    if (es2.info() == Eigen::Success) {
      const auto v1 = es2.eigenvectors().col(1);
      far_e1 = (real(v1[0]) * t1 + real(v1[1]) * t2).normalized();
      far_e2 = e3.cross(far_e1).normalized();
    } else {
      far_e1 = t1;
      far_e2 = t2;
    }
    far_e3 = e3;

    real rho_sum = 0;
    for (const vec3 &p : x) {
      const vec3 d = p - mean;
      const real c1 = d.dot(far_e1);
      const real c2 = d.dot(far_e2);
      rho_sum += std::sqrt(c1 * c1 + c2 * c2);
    }
    far_R_maj = rho_sum / real(n);
    real tube_max = 0;
    vec3 ell_max = vec3::Zero();
    for (const vec3 &p : x) {
      const vec3 d = p - mean;
      const real c1 = d.dot(far_e1);
      const real c2 = d.dot(far_e2);
      const real c3 = d.dot(far_e3);
      const real rho = std::sqrt(c1 * c1 + c2 * c2);
      tube_max = std::max(tube_max,
                          std::sqrt((rho - far_R_maj) * (rho - far_R_maj) + c3 * c3));
      ell_max[0] = std::max(ell_max[0], std::abs(c1));
      ell_max[1] = std::max(ell_max[1], std::abs(c2));
      ell_max[2] = std::max(ell_max[2], std::abs(c3));
    }
    far_r_tube = std::max(tube_max, real(0.15) * knot_r_rms);
    far_r_ell = ell_max.cwiseMax(vec3::Constant(real(0.15) * knot_r_rms));

    const dupin_farfield_shape ff_shape = effective_farfield_shape();
    const real ff_r_scale = effective_farfield_r_scale();
    if (ff_shape == dupin_farfield_shape::auto_fit) {
      const real r_out_est = ff_r_scale * far_r_tube;
      resolved_farfield_shape =
          (far_R_maj > real(1.12) * r_out_est)
              ? dupin_farfield_shape::torus
              : dupin_farfield_shape::ellipsoid;
    } else {
      resolved_farfield_shape = ff_shape;
    }

    mob_beta = vec3::Zero();
    mob_scale = knot_r_max;
    mob_R_maj = far_R_maj;
    mob_r_tube = far_r_tube;
    mob_r_ell = far_r_ell;
    mob_use_torus = (far_R_maj > real(1.12) * ff_r_scale * far_r_tube);
    if (resolved_farfield_shape == dupin_farfield_shape::mobius_inversion) {
      const real inv_L = real(1) / std::max(mob_scale, real(1e-4));
      std::vector<vec3> dn(n);
      vec3 d_bmin = vec3::Constant(std::numeric_limits<real>::infinity());
      vec3 d_bmax = vec3::Constant(-std::numeric_limits<real>::infinity());
      real r2_bar = 0;
      real w_tot = 0;
      for (size_t i = 0; i < n; ++i) {
        dn[i] = (x[i] - mean) * inv_L;
        d_bmin = d_bmin.cwiseMin(dn[i]);
        d_bmax = d_bmax.cwiseMax(dn[i]);
        r2_bar += w_seg[i] * dn[i].squaredNorm();
        w_tot += w_seg[i];
      }
      r2_bar /= std::max(w_tot, real(1e-12));
      vec3 asym = vec3::Zero();
      for (size_t i = 0; i < n; ++i)
        asym += w_seg[i] * (dn[i].squaredNorm() - r2_bar) * dn[i];
      asym /= std::max(w_tot, real(1e-12));
      const vec3 box_mid = real(0.5) * (d_bmin + d_bmax);
      vec3 beta_raw = -real(1.25) * asym - real(0.45) * box_mid;
      const real beta_cap = real(0.32) / std::max(ff_r_scale, real(1.0));
      const real bn = beta_raw.norm();
      if (bn > beta_cap)
        beta_raw *= (beta_cap / bn);
      mob_beta = beta_raw;

      real m_rho = 0;
      std::vector<vec3> u_pts(n);
      for (size_t i = 0; i < n; ++i) {
        u_pts[i] = detail_df::mobius_boost(dn[i], -mob_beta) * mob_scale;
        const real c1 = u_pts[i].dot(far_e1);
        const real c2 = u_pts[i].dot(far_e2);
        m_rho += std::sqrt(c1 * c1 + c2 * c2);
      }
      mob_R_maj = m_rho / real(n);
      real m_tube = 0;
      vec3 m_ell = vec3::Zero();
      for (size_t i = 0; i < n; ++i) {
        const real c1 = u_pts[i].dot(far_e1);
        const real c2 = u_pts[i].dot(far_e2);
        const real c3 = u_pts[i].dot(far_e3);
        const real rho = std::sqrt(c1 * c1 + c2 * c2);
        m_tube = std::max(
            m_tube, std::sqrt((rho - mob_R_maj) * (rho - mob_R_maj) + c3 * c3));
        m_ell[0] = std::max(m_ell[0], std::abs(c1));
        m_ell[1] = std::max(m_ell[1], std::abs(c2));
        m_ell[2] = std::max(m_ell[2], std::abs(c3));
      }
      mob_r_tube = std::max(m_tube, real(0.15) * knot_r_rms);
      mob_r_ell = m_ell.cwiseMax(vec3::Constant(real(0.15) * knot_r_rms));
      mob_use_torus =
          (mob_R_maj > real(1.12) * ff_r_scale * mob_r_tube);
    }
    far_probes.clear();

    // O(N log N) Lie-sphere BVH build + nonlocal clearance lookup
    sheet_bh.build_geometry(pts, w_seg);

    const mat6 &eta = lie_metric();
    const vec6 Pinf = lie_infinity();
    const real k_cap =
        std::max(real(5.0), real(4.0) / std::max(knot_r_rms, real(0.1)));

    std::vector<real> R_glob;
    const bool need_r_glob =
        (local_fit.coverage != dupin_local_coverage::along_strand &&
         local_fit.ball.radius_mode == dupin_ball_radius_mode::global_curv);
    if (need_r_glob)
      R_glob.resize(n, knot_r_rms);

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (n > 128)
#endif
    for (size_t i = 0; i < n; ++i) {
      const size_t ip = static_cast<size_t>(prv[i]);
      const size_t in = static_cast<size_t>(nxt[i]);
      const size_t ipp = static_cast<size_t>(prv[ip]);
      const size_t inn = static_cast<size_t>(nxt[in]);
      d_nonlocal[i] = sheet_bh.nearest_nonlocal_dist(
          i, x[i], pts, comp_id, arc_s, comp_len, ip, in, ipp, inn, knot_r_rms);
      if (need_r_glob) {
        R_glob[i] = sheet_bh.global_radius_of_curvature(
            i, x[i], T[i], pts, ip, in, d_nonlocal[i]);
      }
      const real seps = std::clamp(real(0.35) * d_nonlocal[i],
                                   real(1e-4) * knot_r_rms,
                                   std::max(core_eps, real(1e-4)));
      shep_eps2[i] = seps * seps;
    }

    // Global coupled smooth N-point local solve (orthogonal coverage × shape model):
    //   Stage A: collect local neighborhood (along_strand / ball / ellipsoid) and
    //            fit either Hermite quadric or 7-DOF helical torus, then solve globally
    //            across each loop with adjacent gradient smoothness λ_grad ||g_{k+1}-g_k||^2.
    //   Stage B: restrict shape data to the smooth tangent plane (T_i, b_i) and solve
    //            globally for smooth 2x2 shapes S_i with parallel-transported smoothness.
    std::vector<uint8_t> used_geo(n, 0);
    std::vector<uint8_t> has_quad(n, 0);
    std::vector<uint8_t> has_torus(n, 0);
    std::vector<uint8_t> has_dipole(n, 0);
    std::vector<real> conf_geo(n, real(0));
    std::vector<real> quad_r_scale(n, real(0));
    std::vector<vec3> n_geo(n, vec3::Zero());
    std::vector<mat3> H_geo(n, mat3::Zero());
    std::vector<mat3> C_grad(n, mat3::Zero());
    using Mat6 = Eigen::Matrix<real, 6, 6>;
    using Mat63 = Eigen::Matrix<real, 6, 3>;
    std::vector<Mat6> M_aa_store(n, Mat6::Zero());
    std::vector<Mat63> M_ag_store(n, Mat63::Zero());
    const bool use_torus_fit = (local_fit.shape == dupin_local_fit_shape::torus);
    const bool use_dipole_fit =
        (local_fit.shape == dupin_local_fit_shape::lie_dipole);
    const bool do_spatial_quadric =
        fit_spatial_quadric_frame &&
        (use_torus_fit || use_dipole_fit || local_fit.quadric.fit_spatial);
    const real lf_arc_frac = std::max(local_fit.strand_arc_frac, real(0.05));
    const real lf_min_seg = std::max(local_fit.min_seg_scale, real(1.0));
    const real lf_max_comp = std::clamp(local_fit.max_comp_frac, real(0.05), real(0.49));
    const size_t lf_max_samples =
        static_cast<size_t>(std::max(local_fit.max_samples, 8));
    std::vector<int> comp_size(comps_list.size(), 0);
    for (size_t ci = 0; ci < comps_list.size(); ++ci)
      comp_size[ci] = comps_list[ci].c1 - comps_list[ci].c0;
    if (do_spatial_quadric && n >= 16) {
      using Mat9 = Eigen::Matrix<real, 9, 9>;
      using Vec9 = Eigen::Matrix<real, 9, 1>;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (n > 128)
#endif
      for (size_t i = 0; i < n; ++i) {
        auto accumulate_and_solve =
            [&](const std::vector<std::pair<size_t, real>> &samples,
                real r_scale) -> bool {
          if (!(r_scale > real(1e-6)))
            return false;
          Mat9 M_geo = Mat9::Zero();
          real w_sum = 0;
          for (const auto &sw : samples) {
            const size_t j = sw.first;
            const real wj = sw.second;
            if (!(wj > real(1e-12)))
              continue;
            w_sum += wj;
            const vec3 u = (pts[j] - pts[i]) / r_scale;
            Vec9 rq;
            rq << real(0.5) * u[0] * u[0], real(0.5) * u[1] * u[1],
                real(0.5) * u[2] * u[2], u[0] * u[1], u[0] * u[2], u[1] * u[2],
                u[0], u[1], u[2];
            M_geo.noalias() += wj * rq * rq.transpose();

            const vec3 &Tj = T[j];
            Vec9 rt;
            rt << u[0] * Tj[0], u[1] * Tj[1], u[2] * Tj[2],
                u[1] * Tj[0] + u[0] * Tj[1], u[2] * Tj[0] + u[0] * Tj[2],
                u[2] * Tj[1] + u[1] * Tj[2], Tj[0], Tj[1], Tj[2];
            M_geo.noalias() += (real(0.5) * wj) * rt * rt.transpose();
          }
          if (!(w_sum > real(1e-8)))
            return false;

          Vec9 r_self = Vec9::Zero();
          r_self(6) = T[i][0];
          r_self(7) = T[i][1];
          r_self(8) = T[i][2];
          M_geo.noalias() += (real(2.0) * w_sum) * r_self * r_self.transpose();

          const Mat9 M_norm = M_geo / w_sum;
          const Mat6 M_aa = M_norm.topLeftCorner<6, 6>();
          const Mat63 M_ag = M_norm.topRightCorner<6, 3>();
          const mat3 M_gg = M_norm.bottomRightCorner<3, 3>();
          const real ridge =
              real(1e-5) * std::max(M_aa.trace() / real(6), real(1e-6));
          const Mat6 M_aa_reg = M_aa + ridge * Mat6::Identity();
          mat3 C_i = M_gg - M_ag.transpose() * M_aa_reg.ldlt().solve(M_ag);
          C_i = real(0.5) * (C_i + C_i.transpose());
          Eigen::SelfAdjointEigenSolver<mat3> es_c(C_i);
          if (es_c.info() == Eigen::Success) {
            const vec3 evc = es_c.eigenvalues().cwiseMax(real(0));
            C_i = es_c.eigenvectors() * evc.asDiagonal() *
                  es_c.eigenvectors().transpose();
          }
          has_quad[i] = 1;
          quad_r_scale[i] = r_scale;
          M_aa_store[i] = M_aa;
          M_ag_store[i] = M_ag;
          C_grad[i] = C_i;

          Mat9 M_eig = M_norm;
          M_eig.topLeftCorner<6, 6>() += real(5e-5) * Mat6::Identity();
          Eigen::SelfAdjointEigenSolver<Mat9> es_geo(M_eig);
          if (es_geo.info() != Eigen::Success)
            return false;
          const real l0 = std::max(es_geo.eigenvalues()[0], real(0));
          const real l1 = std::max(es_geo.eigenvalues()[1], real(1e-12));
          const real gap = l0 / l1;
          const Vec9 th0 = es_geo.eigenvectors().col(0);
          const vec3 g_raw(th0(6), th0(7), th0(8));
          const real g0_norm = g_raw.norm();
          if (gap >= real(0.28) || l0 >= real(0.025) || l1 < real(1e-4) ||
              g0_norm <= real(0.05))
            return false;

          const real inv_g = real(1) / g0_norm;
          const vec3 g_n = g_raw * inv_g;
          mat3 A_loc;
          A_loc << th0(0), th0(3), th0(4), th0(3), th0(1), th0(5), th0(4),
              th0(5), th0(2);
          A_loc *= (inv_g / r_scale);
          vec3 n_cand = -g_n;
          n_cand -= n_cand.dot(T[i]) * T[i];
          const real ncn = n_cand.norm();
          if (!(ncn > real(1e-8)))
            return false;
          n_cand /= ncn;
          auto smoothstep01 = [](real t) -> real {
            const real c = std::clamp(t, real(0), real(1));
            return c * c * (real(3) - real(2) * c);
          };
          const real c_gap = smoothstep01((real(0.28) - gap) / real(0.20));
          const real c_l0 = smoothstep01((real(0.025) - l0) / real(0.015));
          const real c_val = c_gap * c_l0;
          if (!(c_val > real(1e-4)))
            return false;
          has_quad[i] = 1;
          quad_r_scale[i] = r_scale;
          M_aa_store[i] = M_aa;
          M_ag_store[i] = M_ag;
          C_grad[i] = C_i;
          used_geo[i] = 1;
          conf_geo[i] = c_val;
          n_geo[i] = n_cand;
          H_geo[i] = A_loc;
          return true;
        };

        const int mc = comp_size[static_cast<size_t>(comp_id[i])];
        const real c_len = comp_len[static_cast<size_t>(comp_id[i])];
        const real l_avg = c_len / static_cast<real>(std::max(mc, 1));
        const real l_ref =
            (local_fit.ref_seg_len > real(1e-8)) ? local_fit.ref_seg_len : l_avg;

        if (use_dipole_fit) {
          const int cid_i = comp_id[i];
          const int skip_eff = std::min(
              std::max(local_fit.lie_dipole.skip_hops, 0),
              std::max(0, (mc - 3) / 2));
          const real eps_d = std::max(
              std::max(local_fit.lie_dipole.eps_frac, real(1e-3)) * l_ref,
              real(1e-5) * knot_r_rms);
          const real eps2 = eps_d * eps_d;
          const real q_pow =
              std::max(local_fit.lie_dipole.p - real(1), real(0));

          auto is_skipped = [&](size_t j) -> bool {
            if (comp_id[j] != cid_i)
              return false;
            const int diff = std::abs(static_cast<int>(j) - static_cast<int>(i));
            return std::min(diff, mc - diff) <= skip_eff;
          };

          vec3 d_sum = vec3::Zero();
          mat3 M_c = mat3::Zero();
          real w_sum = real(0);
          real k_abs_sum = real(0);
          auto accum_sample = [&](const vec3 &pj, real wj) {
            if (!(wj > real(1e-12)))
              return;
            const vec3 r = pj - pts[i];
            const real s = r.squaredNorm() + eps2;
            const vec3 r_perp = r - r.dot(T[i]) * T[i];
            const vec3 c = (real(2) / s) * r_perp;
            const real k = c.norm();
            const real W =
                wj * ((q_pow > real(0)) ? std::pow(k + real(1e-12), q_pow)
                                        : real(1));
            d_sum += W * c;
            M_c.noalias() += W * (c * c.transpose());
            w_sum += W;
            k_abs_sum += W * k;
          };

          if (local_fit.lie_dipole.bh_eps > real(0) &&
              !sheet_bh.tree.internal_nodes_.empty() && n > 128) {
            vec3 skip_min = pts[i];
            vec3 skip_max = pts[i];
            int cur_b = static_cast<int>(i);
            int cur_f = static_cast<int>(i);
            for (int h = 0; h < skip_eff; ++h) {
              cur_b = prv[static_cast<size_t>(cur_b)];
              if (cur_b >= 0) {
                skip_min = skip_min.cwiseMin(pts[static_cast<size_t>(cur_b)]);
                skip_max = skip_max.cwiseMax(pts[static_cast<size_t>(cur_b)]);
              }
              cur_f = nxt[static_cast<size_t>(cur_f)];
              if (cur_f >= 0) {
                skip_min = skip_min.cwiseMin(pts[static_cast<size_t>(cur_f)]);
                skip_max = skip_max.cwiseMax(pts[static_cast<size_t>(cur_f)]);
              }
            }
            sheet_bh.tree.traverse_safe(
                pts[i], local_fit.lie_dipole.bh_eps,
                [&](index_t nid) {
                  return position_bvh::aabb_dist2(
                             skip_min, skip_max, sheet_bh.tree.xyz_min(nid),
                             sheet_bh.tree.xyz_max(nid)) > real(0);
                },
                [&](index_t nid) {
                  accum_sample(sheet_bh.tree.center(nid),
                               sheet_bh.tree.mass(nid));
                },
                [&](index_t /*lid*/, index_t prim) {
                  const size_t sj = static_cast<size_t>(prim);
                  if (!is_skipped(sj))
                    accum_sample(pts[sj], w_seg[sj]);
                });
          } else {
            for (size_t j = 0; j < n; ++j) {
              if (!is_skipped(j))
                accum_sample(pts[j], w_seg[j]);
            }
          }

          if (w_sum > real(1e-24) && k_abs_sum > real(1e-24)) {
            const vec3 d_vec = d_sum / w_sum;
            const real k_perp_dip = d_vec.norm();
            const real coh =
                std::clamp(d_sum.norm() / k_abs_sum, real(0), real(1));
            if (coh >= local_fit.lie_dipole.min_coherence &&
                k_perp_dip > real(1e-12)) {
              vec3 n_dip = d_vec - d_vec.dot(T[i]) * T[i];
              const real nrm = n_dip.norm();
              if (nrm > real(1e-12)) {
                n_dip /= nrm;
                const vec3 b_dip = T[i].cross(n_dip).normalized();
                const size_t ip = static_cast<size_t>(prv[i]);
                const size_t in = static_cast<size_t>(nxt[i]);
                const vec3 a = pts[i] - pts[ip];
                const vec3 be = pts[in] - pts[i];
                const vec3 ce = pts[in] - pts[ip];
                const real den = a.norm() * be.norm() * ce.squaredNorm();
                const vec3 k_curve = (den > real(1e-24))
                                         ? vec3(real(2) *
                                                a.cross(be).cross(ce) / den)
                                         : vec3::Zero();
                const real k_cap_dip = std::max(
                    k_cap,
                    real(1) / std::max(real(0.75) * l_ref, real(1e-3)));
                const real k_T =
                    std::clamp(k_curve.dot(n_dip), -k_cap_dip, k_cap_dip);
                const real dn_sum = d_sum.dot(n_dip);
                const real k_sph =
                    (dn_sum > real(1e-24))
                        ? (n_dip.dot(M_c * n_dip) / dn_sum)
                        : k_perp_dip;
                const real k_b = std::clamp(k_sph, real(0), k_cap_dip);
                has_dipole[i] = 1;
                used_geo[i] = 1;
                conf_geo[i] = coh;
                n_geo[i] = n_dip;
                H_geo[i] = k_T * (T[i] * T[i].transpose()) +
                           k_b * (b_dip * b_dip.transpose());
                C_grad[i] = mat3::Identity() - n_geo[i] * n_geo[i].transpose();
              }
            }
          }
          continue;
        }

        const int max_half = std::max(0, (mc - 1) / 2);
        const real r_lo = lf_min_seg * l_ref;
        const real s_hi = std::max(r_lo, lf_max_comp * c_len);
        const real s_target = (local_fit.seg_reach > real(0))
                                  ? (local_fit.seg_reach * l_ref)
                                  : (lf_arc_frac * knot_r_rms);

        // Compute base radial reach & zero-tilt multi-strand spine axis T_bar for ball / ellipsoid.
        real R_perp_base = std::clamp(s_target, r_lo, s_hi);
        if (local_fit.coverage != dupin_local_coverage::along_strand &&
            local_fit.ball.radius_mode != dupin_ball_radius_mode::fixed_seg) {
          const real r_ball_lo = std::min(
              r_lo,
              std::max(real(2.0), local_fit.torus.min_r_seg_scale) * l_ref);
          const real max_cap =
              std::max((local_fit.seg_reach > real(0))
                           ? (local_fit.seg_reach * l_ref)
                           : (lf_max_comp * c_len),
                       r_ball_lo);
          const real r_est =
              (local_fit.ball.radius_mode == dupin_ball_radius_mode::global_curv)
                  ? std::min(R_glob[i], d_nonlocal[i])
                  : d_nonlocal[i];
          R_perp_base = std::clamp(
              std::max(local_fit.ball.radius_scale, real(0.25)) * r_est,
              r_ball_lo, max_cap);
        }

        vec3 e_axis = T[i];
        std::vector<size_t> raw_ball_idx;
        if (local_fit.coverage != dupin_local_coverage::along_strand) {
          vec3 t_sum = vec3::Zero();
          sheet_bh.collect_ball(pts[i], R_perp_base, pts, raw_ball_idx);
          if (raw_ball_idx.size() >= 4u) {
            const real inv_r2 = real(1) / std::max(R_perp_base * R_perp_base, real(1e-8));
            for (size_t j : raw_ball_idx) {
              const real d2 = (pts[j] - pts[i]).squaredNorm();
              const vec3 Tj_al = (T[j].dot(T[i]) >= real(0)) ? T[j] : vec3(-T[j]);
              const real w = std::max(w_seg[j], real(1e-6)) *
                             std::exp(-real(2.0) * d2 * inv_r2);
              t_sum += w * Tj_al;
            }
          }
          if (!(t_sum.norm() > real(1e-6))) {
            const real s_spine = std::clamp(
                std::max(local_fit.ball.spine_smooth_segs, real(2.0)) * l_ref,
                real(2.0) * l_ref, real(0.25) * c_len);
            t_sum = std::max(w_seg[i], real(1e-6)) * T[i];
            auto acc_axis = [&](bool forward) {
              int cur = static_cast<int>(i);
              real s_acc = 0;
              for (int h = 0; h < max_half; ++h) {
                const int nb = forward ? nxt[static_cast<size_t>(cur)]
                                       : prv[static_cast<size_t>(cur)];
                if (nb < 0 || nb == static_cast<int>(i))
                  break;
                s_acc += std::max((pts[static_cast<size_t>(nb)] -
                                   pts[static_cast<size_t>(cur)])
                                      .norm(),
                                  real(1e-8));
                const real u = std::min(s_acc / std::max(s_spine, real(1e-6)), real(1.0));
                const real w = std::max(w_seg[static_cast<size_t>(nb)], real(1e-6)) *
                               std::exp(-real(2.0) * u * u);
                t_sum += w * T[static_cast<size_t>(nb)];
                cur = nb;
                if (h >= 3 && s_acc > s_spine)
                  break;
              }
            };
            acc_axis(false);
            acc_axis(true);
          }
          if (t_sum.norm() > real(1e-6))
            e_axis = t_sum.normalized();
        }

        // Precompute full-scale strand walk when along_strand coverage is selected
        std::vector<std::pair<real, size_t>> neg_strand, pos_strand;
        if (local_fit.coverage == dupin_local_coverage::along_strand) {
          const int hop_cap =
              (local_fit.quadric.strand_half_hops > 0 && !use_torus_fit)
                  ? std::min(local_fit.quadric.strand_half_hops, max_half)
                  : max_half;
          const real s_max_walk = std::clamp(s_target, r_lo, s_hi);
          neg_strand.reserve(static_cast<size_t>(std::min(hop_cap, 256)));
          pos_strand.reserve(static_cast<size_t>(std::min(hop_cap, 256)));
          auto walk_signed = [&](bool forward,
                                 std::vector<std::pair<real, size_t>> &out) {
            int cur = static_cast<int>(i);
            real s_acc = 0;
            const real sign_s = forward ? real(1) : real(-1);
            for (int h = 0; h < hop_cap; ++h) {
              const int nb = forward ? nxt[static_cast<size_t>(cur)]
                                     : prv[static_cast<size_t>(cur)];
              if (nb < 0 || nb == static_cast<int>(i))
                break;
              s_acc += std::max((pts[static_cast<size_t>(nb)] -
                                 pts[static_cast<size_t>(cur)])
                                    .norm(),
                                real(1e-8));
              out.emplace_back(sign_s * s_acc, static_cast<size_t>(nb));
              cur = nb;
              if ((local_fit.quadric.strand_half_hops <= 0 || use_torus_fit) &&
                  h >= 7 && s_acc > s_max_walk) {
                break;
              }
            }
          };
          walk_signed(false, neg_strand);
          walk_signed(true, pos_strand);
        }

        // Orthogonal collector: yields weighted neighbor cloud (wp/wT/ws/ww + q_samples)
        auto collect_window =
            [&](real scale_mul, bool include_self, std::vector<vec3> &wp,
                std::vector<vec3> &wT, std::vector<real> &ws,
                std::vector<real> &ww,
                std::vector<std::pair<size_t, real>> &q_samples,
                real &smax_out, real &r_scale_out, bool &ordered_out) -> bool {
          if (local_fit.coverage == dupin_local_coverage::along_strand) {
            if (neg_strand.empty() && pos_strand.empty())
              return false;
            const real s_try =
                std::clamp(scale_mul * std::clamp(s_target, r_lo, s_hi), r_lo, s_hi);
            const bool explicit_hops =
                (local_fit.quadric.strand_half_hops > 0 && !use_torus_fit);
            size_t n_neg = 0;
            for (size_t k = 0; k < neg_strand.size(); ++k) {
              n_neg = k + 1;
              if (!explicit_hops && k >= 7 && -neg_strand[k].first > s_try)
                break;
            }
            size_t n_pos = 0;
            for (size_t k = 0; k < pos_strand.size(); ++k) {
              n_pos = k + 1;
              if (!explicit_hops && k >= 7 && pos_strand[k].first > s_try)
                break;
            }
            std::vector<std::pair<real, size_t>> ord;
            ord.reserve(n_neg + (include_self ? 1u : 0u) + n_pos);
            for (size_t k = n_neg; k-- > 0;)
              ord.push_back(neg_strand[k]);
            if (include_self)
              ord.emplace_back(real(0), i);
            for (size_t k = 0; k < n_pos; ++k)
              ord.push_back(pos_strand[k]);
            if (ord.size() < (include_self ? 9u : 8u))
              return false;
            if (ord.size() > lf_max_samples) {
              std::vector<std::pair<real, size_t>> sub;
              sub.reserve(lf_max_samples);
              for (size_t s = 0; s < lf_max_samples; ++s) {
                const size_t idx =
                    (s * (ord.size() - 1)) /
                    std::max<size_t>(1, lf_max_samples - 1);
                sub.push_back(ord[idx]);
              }
              ord.swap(sub);
            }
            smax_out =
                std::max(std::abs(ord.front().first), std::abs(ord.back().first));
            r_scale_out = 0;
            wp.resize(ord.size());
            wT.resize(ord.size());
            ws.resize(ord.size());
            ww.resize(ord.size());
            q_samples.resize(ord.size());
            for (size_t k = 0; k < ord.size(); ++k) {
              const size_t vi = ord[k].second;
              const real sk = ord[k].first;
              r_scale_out = std::max(r_scale_out, (pts[vi] - pts[i]).norm());
              wp[k] = pts[vi];
              wT[k] = T[vi];
              ws[k] = sk;
              const real q = std::clamp(std::abs(sk) / smax_out, real(0), real(1));
              const real ds = std::max(w_seg[vi], real(1e-6));
              const real wval =
                  ds * numeric::eval_radial_kernel(q, local_fit.kernel);
              ww[k] = wval;
              q_samples[k] = {vi, wval};
            }
            ordered_out = true;
            return (smax_out > real(1e-6)) && (r_scale_out > real(1e-6));
          }

          // 3D ball or oriented ellipsoid spatial collection
          const real R_perp = std::max(scale_mul * R_perp_base, real(1e-4));
          const real R_par =
              (local_fit.coverage == dupin_local_coverage::ellipsoid)
                  ? (std::max(local_fit.ball.axial_aspect, real(1.0)) * R_perp)
                  : R_perp;
          sheet_bh.collect_ball(pts[i], std::max(R_perp, R_par), pts, raw_ball_idx);
          if (raw_ball_idx.size() < (include_self ? 9u : 8u))
            return false;

          std::vector<std::pair<real, size_t>> cands;
          cands.reserve(raw_ball_idx.size());
          const real inv_rp2 = real(1) / (R_perp * R_perp);
          const real inv_ra2 = real(1) / (R_par * R_par);
          for (size_t j : raw_ball_idx) {
            if (!include_self && j == i)
              continue;
            const vec3 d = pts[j] - pts[i];
            const real d2 = d.squaredNorm();
            real q = real(0);
            if (local_fit.coverage == dupin_local_coverage::ellipsoid) {
              const real u_par = d.dot(e_axis);
              const real u_perp2 = std::max(real(0), d2 - u_par * u_par);
              q = std::sqrt(u_par * u_par * inv_ra2 + u_perp2 * inv_rp2);
            } else {
              q = std::sqrt(d2) / R_perp;
            }
            if (q <= real(1.0))
              cands.emplace_back(q, j);
          }
          if (cands.size() < (include_self ? 9u : 8u))
            return false;
          std::sort(cands.begin(), cands.end(),
                    [](const auto &a, const auto &b) {
                      return a.first < b.first;
                    });
          if (cands.size() > lf_max_samples) {
            std::vector<std::pair<real, size_t>> sub;
            sub.reserve(lf_max_samples);
            for (size_t s = 0; s < lf_max_samples; ++s) {
              const size_t idx =
                  (s * (cands.size() - 1)) /
                  std::max<size_t>(1, lf_max_samples - 1);
              sub.push_back(cands[idx]);
            }
            cands.swap(sub);
          }

          const real lw = std::max(local_fit.ball.linking_w, real(0));
          smax_out = 0;
          r_scale_out = 0;
          wp.resize(cands.size());
          wT.resize(cands.size());
          ws.resize(cands.size());
          ww.resize(cands.size());
          q_samples.resize(cands.size());
          for (size_t k = 0; k < cands.size(); ++k) {
            const real q = cands[k].first;
            const size_t j = cands[k].second;
            const vec3 d = pts[j] - pts[i];
            const real dist = d.norm();
            const real s_proj = d.dot(e_axis);
            smax_out = std::max(smax_out, std::abs(s_proj));
            r_scale_out = std::max(r_scale_out, dist);
            wp[k] = pts[j];
            wT[k] = T[j];
            ws[k] = s_proj;

            real link_mult = real(1.0);
            if (lw > real(0) && j != i && dist > real(1e-8)) {
              bool non_local = (comp_id[j] != comp_id[i]);
              if (!non_local) {
                const real ds_raw = std::abs(arc_s[j] - arc_s[i]);
                const real ds = std::min(ds_raw, std::max(real(0), c_len - ds_raw));
                non_local = (ds > real(2.0) * R_perp);
              }
              if (non_local) {
                const real link_val =
                    std::abs(T[i].cross(T[j]).dot(d / dist));
                link_mult = (real(1) + lw * link_val) / (real(1) + lw);
              }
            }
            const real ds_w = std::max(w_seg[j], real(1e-6));
            const real wval =
                ds_w * numeric::eval_radial_kernel(q, local_fit.kernel) * link_mult;
            ww[k] = wval;
            q_samples[k] = {j, wval};
          }
          ordered_out = false;
          return (smax_out > real(1e-6)) && (r_scale_out > real(1e-6));
        };

        std::vector<vec3> wp, wT;
        std::vector<real> ws, ww;
        std::vector<std::pair<size_t, real>> q_samples;

        auto run_quadric_fit = [&]() {
          real smax_q = 0, r_scale_q = 0;
          bool ord_q = true;
          if (!collect_window(real(1.0), false, wp, wT, ws, ww, q_samples,
                              smax_q, r_scale_q, ord_q)) {
            return;
          }
          accumulate_and_solve(q_samples, r_scale_q);
        };

        if (use_torus_fit) {
          const std::array<real, 3> strand_scales = {real(1.0), real(0.45),
                                                     real(0.22)};
          const std::array<real, 2> spatial_scales = {real(1.0), real(0.60)};
          const bool is_strand =
              (local_fit.coverage == dupin_local_coverage::along_strand);
          const size_t n_scales =
              local_fit.torus.multi_scale ? (is_strand ? 3u : 2u) : 1u;
          bool found_torus = false;
          real best_score = std::numeric_limits<real>::infinity();
          detail_df::local_torus_fit_result best_res;
          real prev_r_scale = real(-1);

          for (size_t si = 0; si < n_scales; ++si) {
            const real sc = is_strand ? strand_scales[si] : spatial_scales[si];
            real smax_t = 0, r_scale_t = 0;
            bool ordered_t = true;
            if (!collect_window(sc, true, wp, wT, ws, ww, q_samples, smax_t,
                                r_scale_t, ordered_t)) {
              continue;
            }
            if (prev_r_scale > real(0) &&
                std::abs(r_scale_t - prev_r_scale) < real(0.08) * prev_r_scale) {
              continue;
            }
            prev_r_scale = r_scale_t;

            detail_df::local_torus_fit_result res;
            if (detail_df::fit_local_torus(wp, wT, ws, ww, smax_t,
                                           local_fit.torus, l_ref, ordered_t,
                                           pts[i], T[i], res)) {
              const real pol_factor =
                  real(0.5) +
                  real(0.5) * std::min(res.pol_span / (real(2) * real(M_PI)),
                                       real(1.0));
              const real score = res.rel_rms / pol_factor;
              if (!found_torus || score < best_score) {
                found_torus = true;
                best_score = score;
                best_res = res;
              }
            }
          }
          if (found_torus) {
            has_torus[i] = 1;
            used_geo[i] = 1;
            conf_geo[i] = best_res.conf;
            n_geo[i] = best_res.n_in;
            H_geo[i] = best_res.k_phi *
                           (best_res.t_phi * best_res.t_phi.transpose()) +
                       best_res.k_theta *
                           (best_res.t_theta * best_res.t_theta.transpose());
            C_grad[i] = mat3::Identity() - n_geo[i] * n_geo[i].transpose();
            continue;
          }
          if (local_fit.torus.quadric_fallback && local_fit.quadric.fit_spatial)
            run_quadric_fit();
        } else {
          run_quadric_fit();
        }
      }
      for (size_t i = 0; i < n; ++i) {
        last_torus_accepted += static_cast<int>(has_torus[i]);
        last_dipole_accepted += static_cast<int>(has_dipole[i]);
      }
      auto is_canon = [&](size_t idx) -> bool {
        return has_torus[idx] != 0 || has_dipole[idx] != 0;
      };

      // Synchronize ±1 sign per component across nearby vertices; across wide gaps,
      // anchor to local Seifert normal if aligned, then pick component sign via
      // component-wide signed Seifert coherence or inward tr(S) > 0.
      const real grad_sw = std::max(local_fit.grad_smooth_w, real(0));
      for (const auto &comp : comps_list) {
        const int mc = comp.c1 - comp.c0;
        if (mc <= 0)
          continue;
        int seed = -1;
        real best_conf = real(-1);
        for (int k = 0; k < mc; ++k) {
          const size_t ic = static_cast<size_t>(comp.c0 + k);
          if (!used_geo[ic])
            continue;
          if (is_canon(ic) && conf_geo[ic] > best_conf) {
            best_conf = conf_geo[ic];
            seed = k;
          }
        }
        if (seed < 0) {
          for (int k = 0; k < mc; ++k) {
            const size_t ic = static_cast<size_t>(comp.c0 + k);
            if (!used_geo[ic])
              continue;
            if (conf_geo[ic] > best_conf) {
              best_conf = conf_geo[ic];
              seed = k;
            }
          }
        }
        if (seed < 0)
          continue;

        // Seed orientation at highest-confidence curved vertex; orient toward inward tr(H_geo) > 0 if locally curved.
        auto local_tr_kabs = [&](size_t ic, real &tr_out, real &kabs_out) {
          const vec3 bi = T[ic].cross(n_geo[ic]).normalized();
          const real kT = T[ic].dot(H_geo[ic] * T[ic]);
          const real kb = bi.dot(H_geo[ic] * bi);
          tr_out = kT + kb;
          kabs_out = std::abs(kT) + std::abs(kb);
        };
        {
          const size_t iseed = static_cast<size_t>(comp.c0 + seed);
          if (!is_canon(iseed)) {
            real tr_s = 0, ka_s = 0;
            local_tr_kabs(iseed, tr_s, ka_s);
            if (std::abs(tr_s) > real(0.20) * std::max(ka_s, real(1e-8))) {
              if (tr_s < real(0)) {
                n_geo[iseed] = -n_geo[iseed];
                H_geo[iseed] = -H_geo[iseed];
              }
            } else if (n_geo[iseed].dot(n_in[iseed]) < real(0)) {
              n_geo[iseed] = -n_geo[iseed];
              H_geo[iseed] = -H_geo[iseed];
            }
          }
        }

        int last_k = seed;
        size_t last_geo = static_cast<size_t>(comp.c0 + seed);
        std::vector<size_t> oriented_idx = {last_geo};
        oriented_idx.reserve(static_cast<size_t>(mc));
        for (int off = 1; off < mc; ++off) {
          const int k_curr = (seed + off) % mc;
          const size_t icurr = static_cast<size_t>(comp.c0 + k_curr);
          if (!used_geo[icurr])
            continue;
          if (is_canon(icurr)) {
            // Torus inward normal is canonically oriented toward the tube spine;
            // never flip it using tr(S) (inner equators with κ_M r > 0.5 have tr < 0).
            oriented_idx.push_back(icurr);
            last_k = k_curr;
            last_geo = icurr;
            continue;
          }
          const int hop_gap = ((k_curr - last_k) % mc + mc) % mc;
          const real dot_prev = n_geo[icurr].dot(n_geo[last_geo]);
          real tr_loc = 0, ka_loc = 0;
          local_tr_kabs(icurr, tr_loc, ka_loc);
          const bool local_curved =
              std::abs(tr_loc) > real(0.30) * std::max(ka_loc, real(1e-8));
          bool flip_i = false;
          if (hop_gap <= 4 && std::abs(dot_prev) > real(0.25)) {
            flip_i = (dot_prev < real(0));
          } else if (local_curved) {
            flip_i = (tr_loc < real(0));
          } else {
            // Find nearest already-oriented quadric fit in 3D rather than snapping to 1-sided n_seifert.
            size_t near_idx = last_geo;
            real best_d2 = std::numeric_limits<real>::infinity();
            for (size_t prev_id : oriented_idx) {
              const real d2 = (pts[icurr] - pts[prev_id]).squaredNorm();
              if (d2 < best_d2) {
                best_d2 = d2;
                near_idx = prev_id;
              }
            }
            const real dot_near = n_geo[icurr].dot(n_geo[near_idx]);
            const real dot_seif = n_geo[icurr].dot(n_in[icurr]);
            if (std::abs(dot_near) > real(0.20)) {
              flip_i = (dot_near < real(0));
            } else if (std::abs(dot_seif) > real(0.25)) {
              flip_i = (dot_seif < real(0));
            } else {
              flip_i = (dot_prev < real(0));
            }
          }
          if (flip_i) {
            n_geo[icurr] = -n_geo[icurr];
            H_geo[icurr] = -H_geo[icurr];
          }
          oriented_idx.push_back(icurr);
          last_k = k_curr;
          last_geo = icurr;
        }
        real tr_sum = 0;
        real kabs_sum = 0;
        int count_used = 0;
        int count_torus = 0;
        for (int k = 0; k < mc; ++k) {
          const size_t ic = static_cast<size_t>(comp.c0 + k);
          if (!used_geo[ic])
            continue;
          ++count_used;
          if (is_canon(ic))
            ++count_torus;
          real tr_loc = 0, ka_loc = 0;
          local_tr_kabs(ic, tr_loc, ka_loc);
          tr_sum += tr_loc;
          kabs_sum += ka_loc;
        }
        // Any fitted component with net principal curvature tr(S) != 0 (or torus fits)
        // defines an enclosing tube/cyclide: keep continuous geometric normals
        // oriented inward rather than letting a 1-sided Seifert sheet flip half of it.
        const bool tube_component =
            (count_torus >= 3) ||
            (count_used >= 3 &&
             std::abs(tr_sum) > real(0.15) * std::max(kabs_sum, real(1e-8)));
        if (tube_component) {
          if (tr_sum < real(0) && count_torus == 0) {
            for (int k = 0; k < mc; ++k) {
              const size_t ic = static_cast<size_t>(comp.c0 + k);
              if (used_geo[ic]) {
                n_geo[ic] = -n_geo[ic];
                H_geo[ic] = -H_geo[ic];
              }
            }
          }
        } else {
          // Flat / pure saddle / unfitted sheet: fall back to smooth mf.n_seifert alignment.
          std::vector<uint8_t> seif_locked(static_cast<size_t>(mc), 0);
          for (int k = 0; k < mc; ++k) {
            const size_t ic = static_cast<size_t>(comp.c0 + k);
            if (!used_geo[ic])
              continue;
            const real ds = n_geo[ic].dot(n_in[ic]);
            if (std::abs(ds) > real(0.25)) {
              if (ds < real(0)) {
                n_geo[ic] = -n_geo[ic];
                H_geo[ic] = -H_geo[ic];
              }
              seif_locked[static_cast<size_t>(k)] = 1;
            }
          }
          for (int k = 0; k < mc; ++k) {
            const size_t ic = static_cast<size_t>(comp.c0 + k);
            if (!used_geo[ic] || seif_locked[static_cast<size_t>(k)])
              continue;
            vec3 ref_sum = vec3::Zero();
            for (int d = 1; d <= 8; ++d) {
              const int kp = ((k - d) % mc + mc) % mc;
              const int kn = (k + d) % mc;
              if (seif_locked[static_cast<size_t>(kp)])
                ref_sum += n_geo[static_cast<size_t>(comp.c0 + kp)];
              if (seif_locked[static_cast<size_t>(kn)])
                ref_sum += n_geo[static_cast<size_t>(comp.c0 + kn)];
              if (ref_sum.squaredNorm() > real(1e-6))
                break;
            }
            if (ref_sum.squaredNorm() > real(1e-6) &&
                n_geo[ic].dot(ref_sum) < real(0)) {
              n_geo[ic] = -n_geo[ic];
              H_geo[ic] = -H_geo[ic];
            }
          }
        }

        // Assemble & solve Stage A global coupled gradient field g_k = -n_k
        real w_bar = 0;
        for (int k = 0; k < mc; ++k)
          w_bar += std::max(w_seg[static_cast<size_t>(comp.c0 + k)], real(1e-6));
        w_bar /= static_cast<real>(mc);

        std::vector<mat3> D_base(static_cast<size_t>(mc), mat3::Zero());
        std::vector<mat3> R_id(static_cast<size_t>(mc), mat3::Identity());
        std::vector<real> w_edge_g(static_cast<size_t>(mc), real(0));
        std::vector<vec3> rhs_g(static_cast<size_t>(mc), vec3::Zero());
        for (int k = 0; k < mc; ++k) {
          const size_t sk = static_cast<size_t>(k);
          const size_t ic = static_cast<size_t>(comp.c0 + k);
          const size_t ic1 = static_cast<size_t>(comp.c0 + (k + 1) % mc);
          const real edge_len = real(0.5) * (w_seg[ic] + w_seg[ic1]);
          w_edge_g[sk] =
              grad_sw * (w_bar / std::max(edge_len, real(1e-3) * w_bar));

          // Enforce g . T_k = 0 strongly
          mat3 Dk = real(8.0) * (T[ic] * T[ic].transpose());
          vec3 bk = vec3::Zero();
          if (used_geo[ic]) {
            const real cw = real(0.25) + real(1.75) * conf_geo[ic];
            Dk += cw * C_grad[ic];
            const real pw = is_canon(ic)
                                ? (real(0.25) * (real(0.4) + real(0.6) * conf_geo[ic]))
                                : real(0.10);
            Dk += pw * mat3::Identity();
            bk += pw * (-n_geo[ic]);
          } else if (tube_component) {
            // Across unfitted gaps on a tube component, let the coupled gradient
            // smoother bridge from fitted neighbors instead of pulling toward
            // the 1-sided Seifert sheet normal.
            if (has_quad[ic])
              Dk += real(0.35) * C_grad[ic];
            Dk += real(1e-3) * mat3::Identity();
          } else if (has_quad[ic]) {
            Dk += real(0.35) * C_grad[ic];
            const real pw = real(0.12);
            Dk += pw * mat3::Identity();
            bk += pw * (-n_in[ic]);
          } else {
            const real pw = real(0.18);
            Dk += pw * mat3::Identity();
            bk += pw * (-n_in[ic]);
          }
          D_base[sk] = Dk;
          rhs_g[sk] = bk;
        }
        std::vector<vec3> g_sol;
        detail_df::solve_cyclic_tridiag3(D_base, w_edge_g, R_id, rhs_g, g_sol);
        for (int k = 0; k < mc; ++k) {
          const size_t ic = static_cast<size_t>(comp.c0 + k);
          vec3 nc = -g_sol[static_cast<size_t>(k)];
          nc -= nc.dot(T[ic]) * T[ic];
          const real ncn = nc.norm();
          if (ncn > real(1e-8)) {
            n_in[ic] = nc / ncn;
            b[ic] = T[ic].cross(n_in[ic]).normalized();
          }
        }
      }
    }

    const bool do_strip_dupin = fit_darboux_dupin && local_fit.quadric.fit_darboux_strip;
    lie_dupin_fit_darboux_strip(pts, T, n_in, b, eg.w, n0, knot_r_rms, k_cap,
                                tension, do_strip_dupin, S_darboux,
                                &dupin_fit_weight,
                                local_fit.quadric.strip_loc_frac,
                                local_fit.quadric.strip_wide_frac,
                                &resolved_comps);

    // Stage B: Global coupled smooth quadric shape solve for S_darboux in (T_i, b_i)
    if (do_spatial_quadric && n >= 16) {
      auto pack6_sym = [](const mat3 &M) {
        Eigen::Matrix<real, 6, 1> v;
        v << M(0, 0), M(1, 1), M(2, 2), M(0, 1), M(0, 2), M(1, 2);
        return v;
      };
      auto transport_sym2_op = [](const mat2 &P) -> mat3 {
        // Vector representation s = [S_00, S_01, S_11]^T -> P S P^T
        const real p00 = P(0, 0), p01 = P(0, 1);
        const real p10 = P(1, 0), p11 = P(1, 1);
        mat3 R;
        R << p00 * p00, real(2) * p00 * p01, p01 * p01,
             p00 * p10, p00 * p11 + p01 * p10, p01 * p11,
             p10 * p10, real(2) * p10 * p11, p11 * p11;
        return R;
      };

      const real shape_sw = std::max(local_fit.shape_smooth_w, real(0));

      for (const auto &comp : comps_list) {
        const int mc = comp.c1 - comp.c0;
        if (mc <= 0)
          continue;
        real w_bar = 0;
        for (int k = 0; k < mc; ++k)
          w_bar += std::max(w_seg[static_cast<size_t>(comp.c0 + k)], real(1e-6));
        w_bar /= static_cast<real>(mc);

        std::vector<mat3> D_s(static_cast<size_t>(mc), mat3::Zero());
        std::vector<mat3> R_s(static_cast<size_t>(mc), mat3::Identity());
        std::vector<real> w_edge_s(static_cast<size_t>(mc), real(0));
        std::vector<vec3> rhs_s(static_cast<size_t>(mc), vec3::Zero());

        for (int k = 0; k < mc; ++k) {
          const size_t sk = static_cast<size_t>(k);
          const size_t ic = static_cast<size_t>(comp.c0 + k);
          const size_t ic1 = static_cast<size_t>(comp.c0 + (k + 1) % mc);
          const real edge_len = real(0.5) * (w_seg[ic] + w_seg[ic1]);
          w_edge_s[sk] =
              real(0.45) * shape_sw * (w_bar / std::max(edge_len, real(1e-3) * w_bar));

          Eigen::Matrix<real, 3, 2> Ei, E1;
          Ei.col(0) = T[ic];
          Ei.col(1) = b[ic];
          E1.col(0) = T[ic1];
          E1.col(1) = b[ic1];
          R_s[sk] = transport_sym2_op(Ei.transpose() * E1);

          mat3 Dk = real(1e-4) * mat3::Identity();
          vec3 bk = vec3::Zero();
          const vec3 s_strip(S_darboux[ic](0, 0), S_darboux[ic](0, 1),
                             S_darboux[ic](1, 1));
          const real grav_bias =
              (std::abs(gravity) > real(1e-12))
                  ? (gravity * n_in[ic].dot(resolved_floor_normal) /
                     std::max(knot_r_rms, real(1e-3)))
                  : real(0);

          if (has_torus[ic] || has_dipole[ic]) {
            const real sgn =
                (n_in[ic].dot(n_geo[ic]) >= real(0)) ? real(1) : real(-1);
            const vec3 s_torus =
                sgn * vec3(T[ic].dot(H_geo[ic] * T[ic]),
                           T[ic].dot(H_geo[ic] * b[ic]),
                           b[ic].dot(H_geo[ic] * b[ic]));
            const real q_wt = real(0.5) * (real(0.35) + real(0.65) * conf_geo[ic]);
            Dk += q_wt * mat3::Identity();
            bk += q_wt * s_torus;
            const real w_st =
                real(0.02) * (real(1) - real(0.75) * conf_geo[ic]);
            Dk += w_st * mat3::Identity();
            bk += w_st * s_strip;
            dupin_fit_weight[ic] = std::max(dupin_fit_weight[ic], conf_geo[ic]);
          } else if (has_quad[ic]) {
            Mat63 B0;
            B0.col(0) = pack6_sym(T[ic] * T[ic].transpose());
            B0.col(1) = pack6_sym(T[ic] * b[ic].transpose() +
                                  b[ic] * T[ic].transpose());
            B0.col(2) = pack6_sym(b[ic] * b[ic].transpose());
            // Eliminate normal Hessian components (A_nn, A_nT, A_nb) by exact
            // 3x3 Schur complement rather than clamping them to 0, avoiding
            // paraboloid radius underestimation across wide quadric windows.
            Mat63 Bn;
            Bn.col(0) = pack6_sym(n_in[ic] * n_in[ic].transpose());
            Bn.col(1) = pack6_sym(T[ic] * n_in[ic].transpose() +
                                  n_in[ic] * T[ic].transpose());
            Bn.col(2) = pack6_sym(b[ic] * n_in[ic].transpose() +
                                  n_in[ic] * b[ic].transpose());
            const mat3 M_pp = B0.transpose() * M_aa_store[ic] * B0;
            const mat3 M_pn = B0.transpose() * M_aa_store[ic] * Bn;
            mat3 M_nn = Bn.transpose() * M_aa_store[ic] * Bn;
            M_nn = real(0.5) * (M_nn + M_nn.transpose());
            const real reg_nn =
                real(1e-5) * std::max(M_nn.trace() / real(3), real(1e-6));
            const Eigen::LDLT<mat3> ldlt_nn(M_nn + reg_nn * mat3::Identity());
            mat3 Q_data = M_pp - M_pn * ldlt_nn.solve(M_pn.transpose());
            Q_data = real(0.5) * (Q_data + Q_data.transpose());
            Eigen::SelfAdjointEigenSolver<mat3> es_q(Q_data);
            if (es_q.info() == Eigen::Success) {
              const vec3 evq = es_q.eigenvalues().cwiseMax(real(0));
              Q_data = es_q.eigenvectors() * evq.asDiagonal() *
                       es_q.eigenvectors().transpose();
            }
            const vec3 r_p = B0.transpose() * M_ag_store[ic] * n_in[ic];
            const vec3 r_n = Bn.transpose() * M_ag_store[ic] * n_in[ic];
            const vec3 r_data =
                (r_p - M_pn * ldlt_nn.solve(r_n)) / quad_r_scale[ic];
            const real q_wt = used_geo[ic]
                                  ? (real(0.35) + real(0.65) * conf_geo[ic])
                                  : real(0.25);
            Dk += q_wt * Q_data;
            bk += q_wt * r_data;
            const real w_st = used_geo[ic]
                                  ? (real(0.03) * (real(1) - real(0.75) * conf_geo[ic]))
                                  : real(0.05);
            Dk += w_st * mat3::Identity();
            bk += w_st * s_strip;
            if (used_geo[ic])
              dupin_fit_weight[ic] = std::max(dupin_fit_weight[ic], conf_geo[ic]);
          } else {
            const real w_st = real(0.12);
            Dk += w_st * mat3::Identity();
            bk += w_st * s_strip;
          }
          if (std::abs(grav_bias) > real(1e-12))
            bk[2] += real(0.05) * grav_bias;
          D_s[sk] = Dk;
          rhs_s[sk] = bk;
        }
        std::vector<vec3> s_sol;
        detail_df::solve_cyclic_tridiag3(D_s, w_edge_s, R_s, rhs_s, s_sol);
        for (int k = 0; k < mc; ++k) {
          const size_t ic = static_cast<size_t>(comp.c0 + k);
          const vec3 &sv = s_sol[static_cast<size_t>(k)];
          mat2 S_mat;
          S_mat << sv[0], sv[1], sv[1], sv[2];
          S_darboux[ic] = real(0.5) * (S_mat + S_mat.transpose());
        }
      }
    }

    const real l_ref_eff = std::max(effective_ref_seg_len(), real(1e-3));
    for (size_t i = 0; i < n; ++i) {
      const real k_cap_i =
          (has_torus[i] || has_dipole[i] || has_quad[i])
              ? std::max(k_cap,
                         real(1.0) / std::max(real(0.75) * l_ref_eff, real(1e-3)))
              : k_cap;
      Eigen::SelfAdjointEigenSolver<mat2> es_s(S_darboux[i]);
      if (es_s.info() == Eigen::Success && S_darboux[i].array().isFinite().all()) {
        const vec2 ev = es_s.eigenvalues().cwiseMax(-k_cap_i).cwiseMin(k_cap_i);
        S_darboux[i] = es_s.eigenvectors() * ev.asDiagonal() *
                       es_s.eigenvectors().transpose();
      }
      const mat2 &S_loc = S_darboux[i];
      kappa_n[i] = S_loc(0, 0);
      tau_g[i] = S_loc(0, 1);
      kappa_perp[i] = S_loc(1, 1);

      const vec6 S1 = lie_curvature_sphere(x[i], n_in[i], S_loc(0, 0));
      const vec6 Pi_T = lie_plane(T[i], T[i].dot(x[i]));
      const vec6 Pi_b = lie_plane(b[i], b[i].dot(x[i]));
      mat6 H = real(0.5) * eta *
                   (S1 * Pinf.transpose() + Pinf * S1.transpose()) * eta +
               real(0.5) * (S_loc(1, 1) - S_loc(0, 0)) * eta *
                   (Pi_b * Pi_b.transpose()) * eta +
               real(0.5) * S_loc(0, 1) * eta *
                   (Pi_T * Pi_b.transpose() + Pi_b * Pi_T.transpose()) * eta;
      H_sigma[i] = real(0.5) * (H + H.transpose());
    }
    curve_lie_S.resize(n);
    curve_lie_P.resize(n);
    for (size_t i = 0; i < n; ++i) {
      curve_lie_S[i] = lie_curvature_sphere(x[i], n_in[i], kappa_n[i]);
      curve_lie_P[i] = lie_point(x[i]);
    }
    curve_lie_tree =
        lie_sphere_tree::create(curve_lie_S, curve_lie_P, w_seg, true);
    sheet_bh.build_quadrics(w_seg, shep_eps2, H_sigma);

    if (floor_enable)
      build_floor_probes();

    if (farfield_active() &&
        resolved_farfield_shape == dupin_farfield_shape::rolling) {
      build_rolling_probes();
    }

    if (mode == dupin_field_mode::darboux_biharmonic)
      build_darboux_biharmonic(knot_r_rms);

    willmore_p.assign(n, real(0));
    if (n > 0) {
      const real r_min = std::max(real(0.5) * l_ref_eff,
                                  real(0.01) * std::max(knot_r_rms, real(1e-4)));
      const real p_max = real(0.25) / (r_min * r_min * r_min);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (n > 128)
#endif
      for (int ii = 0; ii < static_cast<int>(n); ++ii) {
        const size_t i = static_cast<size_t>(ii);
        if (i >= S_darboux.size() || i >= n_in.size() || i >= pts.size())
          continue;
        const vec3 *Th = (i < T.size()) ? &T[i] : nullptr;
        const dupin_sample s0 = eval(pts[i], Th);
        const real gn0 = s0.grad_f.norm();
        if (!(gn0 > real(1e-4)) ||
            !(-s0.grad_f.dot(n_in[i]) > real(0.25) * gn0))
          continue;
        const mat2 &S = S_darboux[i];
        const real H = real(0.5) * (S(0, 0) + S(1, 1));
        const real K = S(0, 0) * S(1, 1) - S(0, 1) * S(0, 1);
        const real dev = std::max(real(0), H * H - K);
        const real p_raw = std::clamp(real(2) * H * dev, -p_max, p_max);
        willmore_p[i] = p_raw / std::max(gn0, real(0.5));
      }
    }
  }

  /// Detect floor contact footprint where the unconstrained sheet presses onto/through the floor.
  void build_floor_probes() {
    floor_probes.clear();
    if (!floor_enable || pts.empty())
      return;
    const vec3 &fn = resolved_floor_normal;
    vec3 u_ref = std::abs(fn[2]) < real(0.9) ? vec3(0, 0, 1) : vec3(1, 0, 0);
    vec3 t1 = (u_ref - u_ref.dot(fn) * fn).normalized();
    vec3 t2 = fn.cross(t1).normalized();
    const vec3 floor_cen =
        knot_mean + (resolved_floor_d - knot_mean.dot(fn)) * fn;
    const real span_r = real(1.35) * std::max(knot_r_max, knot_r_rms);
    const real min_clear =
        std::max(real(0.16) * knot_r_rms, real(2.0) * core_eps);
    const real min_clear2 = min_clear * min_clear;
    const real hit_thresh =
        real(0.25) * std::max(effective_farfield_v(), real(0.05)) * knot_r_rms;

    constexpr int kGrid = 7;
    for (int iy = 0; iy < kGrid; ++iy) {
      const real v = real(2) * (real(iy) / real(kGrid - 1)) - real(1);
      for (int ix = 0; ix < kGrid; ++ix) {
        const real u = real(2) * (real(ix) / real(kGrid - 1)) - real(1);
        if (u * u + v * v > real(1.05))
          continue;
        const vec3 p = floor_cen + (u * span_r) * t1 + (v * span_r) * t2;
        if (sheet_bh.nearest_dist2(p, pts).first < min_clear2)
          continue;
        if (eval_base_shepard_f(p) <= hit_thresh)
          floor_probes.push_back(p);
      }
    }
  }

  /// Evaluate pure base Shepard quadric field (without far-field barrier) for gap detection.
  real eval_base_shepard_f(const vec3 &x) const {
    if (pts.empty())
      return real(0);
    const vec6 Pq = lie_point(x);
    const real p_half = real(0.5) * shepard_p;
    real W0 = 0;
    mat6 H0 = mat6::Zero();
    if (bh_eps > real(0) && !sheet_bh.tree.internal_nodes_.empty()) {
      sheet_bh.tree.traverse(
          x, bh_eps,
          [&](index_t node_id) {
            const size_t nid = static_cast<size_t>(node_id);
            const real Mc = sheet_bh.tree.mass(node_id);
            if (Mc <= real(1e-30))
              return;
            const vec3 c = sheet_bh.m_sum[nid] / Mc;
            const real e2 = sheet_bh.eps2_sum[nid] / Mc;
            const real s = (x - c).squaredNorm() + e2;
            const real k0 = std::pow(s, -p_half);
            W0 += Mc * k0;
            H0 += k0 * sheet_bh.H_sum[nid];
          },
          [&](index_t /*leaf_id*/, index_t j_idx) {
            const size_t j = static_cast<size_t>(j_idx);
            const vec3 d = x - pts[j];
            const real w =
                w_seg[j] * std::pow(d.squaredNorm() + shep_eps2[j], -p_half);
            W0 += w;
            H0 += w * H_sigma[j];
          });
    } else {
      for (size_t j = 0; j < pts.size(); ++j) {
        const vec3 d = x - pts[j];
        const real w =
            w_seg[j] * std::pow(d.squaredNorm() + shep_eps2[j], -p_half);
        W0 += w;
        H0 += w * H_sigma[j];
      }
    }
    H0 /= std::max(W0, real(1e-30));
    return Pq.dot(H0 * Pq);
  }

  /// Roll multi-scale empty oriented spheres from far field & along helical
  /// grooves (radius adapted to local clearance via `sheet_bh`).
  void build_rolling_probes() {
    far_probes.clear();
    probe_lie_tree.reset();
    if (pts.empty())
      return;
    const real ff_v = effective_farfield_v();
    const real ff_r_scale = effective_farfield_r_scale();
    far_r_roll = std::clamp(
        real(0.45) * ff_r_scale *
            std::max(far_r_tube, real(0.25) * knot_r_rms),
        real(0.22) * knot_r_rms, real(1.35) * knot_r_max);
    const real R_far = knot_r_max + real(2.5) * far_r_roll;
    const real r_cap = std::max(
        ff_r_scale * std::max(far_r_tube, real(0.55) * knot_r_rms),
        real(0.85) * far_r_roll);
    const real r_cap_z = std::max(ff_r_scale * far_r_ell.minCoeff(),
                                  real(0.85) * far_r_roll);

    auto cast_probe = [&](const vec3 &dir) -> far_probe {
      const vec3 d = dir.normalized();
      const real t_max = std::max(
          real(0.1) * far_r_roll,
          R_far - std::max(r_cap_z, real(0.45) * knot_r_rms));
      real t = 0;
      real t_prev = 0;
      bool hit = false;
      size_t hit_j = 0;
      for (int it = 0; it < 28; ++it) {
        const vec3 p = knot_mean + (R_far - t) * d;
        const auto [d2, j] = sheet_bh.nearest_dist2(p, pts);
        if (d2 <= far_r_roll * far_r_roll * real(1.01)) {
          hit = true;
          hit_j = j;
          break;
        }
        t_prev = t;
        const real dist = std::sqrt(d2);
        const real step =
            std::max(real(0.85) * (dist - far_r_roll), real(0.05) * far_r_roll);
        t += step;
        if (t >= t_max)
          break;
      }
      if (hit) {
        real lo = t_prev;
        real hi = t;
        for (int b_it = 0; b_it < 8; ++b_it) {
          const real mid = real(0.5) * (lo + hi);
          const vec3 pm = knot_mean + (R_far - mid) * d;
          const auto [d2, j] = sheet_bh.nearest_dist2(pm, pts);
          if (std::sqrt(d2) <= far_r_roll) {
            hi = mid;
            hit_j = j;
          } else {
            lo = mid;
          }
        }
        const vec3 p_hit = knot_mean + (R_far - hi) * d;
        vec3 n_out = p_hit - pts[hit_j];
        const real nn = n_out.norm();
        n_out = (nn > real(1e-12)) ? vec3(n_out / nn) : d;
        return far_probe{p_hit, n_out, far_r_roll, lie_sphere(p_hit, far_r_roll)};
      }
      const vec3 p_cap = knot_mean + r_cap * d;
      return far_probe{p_cap, d, far_r_roll, lie_sphere(p_cap, far_r_roll)};
    };

    const int n_init = std::clamp(effective_farfield_sites(), 16, 48);
    const int n_quads = std::max(4, (n_init + 3) / 4);
    std::vector<vec3> dirs;
    dirs.reserve(static_cast<size_t>(n_quads * 4));
    const real ga = real(M_PI) * (real(3) - std::sqrt(real(5)));
    for (int k = 0; k < n_quads; ++k) {
      // PCA-frame 4-way symmetric directions (z <-> -z mirror + antipodal pair)
      const real cz = (real(k) + real(0.5)) / static_cast<real>(n_quads);
      const real rad = std::sqrt(std::max(real(0), real(1) - cz * cz));
      const real theta = real(0.5) * ga * static_cast<real>(k);
      const vec3 d_xy = std::cos(theta) * rad * far_e1 + std::sin(theta) * rad * far_e2;
      const vec3 d_z = cz * far_e3;
      dirs.push_back((d_xy + d_z).normalized());
      dirs.push_back((d_xy - d_z).normalized());
      dirs.push_back((-d_xy + d_z).normalized());
      dirs.push_back((-d_xy - d_z).normalized());
    }
    for (const vec3 &d : dirs)
      far_probes.push_back(cast_probe(d));

    // Densify rolling probes symmetrically across PCA quads where the base sheet stays open.
    const real open_thresh = real(0.15) * ff_v * knot_r_rms;
    int extra_budget = 16;
    for (int q_idx = 0; q_idx < n_quads && extra_budget > 0; ++q_idx) {
      const size_t k0 = static_cast<size_t>(4 * q_idx);
      bool any_open = false;
      for (size_t s = 0; s < 4; ++s) {
        if (eval_base_shepard_f(far_probes[k0 + s].pos) <= open_thresh) {
          any_open = true;
          break;
        }
      }
      if (!any_open)
        continue;
      const vec3 &d0 = dirs[k0];
      const real c1 = d0.dot(far_e1), c2 = d0.dot(far_e2), c3 = d0.dot(far_e3);
      vec3 u_ref = std::abs(c3) < real(0.9) ? far_e3 : far_e1;
      vec3 t1 = (u_ref - u_ref.dot(d0) * d0).normalized();
      vec3 t2 = d0.cross(t1).normalized();
      const vec3 off = real(0.22) * t1;
      const real o1 = off.dot(far_e1), o2 = off.dot(far_e2), o3 = off.dot(far_e3);
      const std::array<vec3, 4> d_subs = {
          ((c1 + o1) * far_e1 + (c2 + o2) * far_e2 + (c3 + o3) * far_e3).normalized(),
          ((c1 + o1) * far_e1 + (c2 + o2) * far_e2 - (c3 + o3) * far_e3).normalized(),
          (-(c1 + o1) * far_e1 - (c2 + o2) * far_e2 + (c3 + o3) * far_e3).normalized(),
          (-(c1 + o1) * far_e1 - (c2 + o2) * far_e2 - (c3 + o3) * far_e3).normalized(),
      };
      (void)t2;
      for (const vec3 &d_sub : d_subs) {
        if (extra_budget <= 0)
          break;
        const far_probe pr = cast_probe(d_sub);
        const real min_sep2 = real(0.32) * pr.radius * real(0.32) * pr.radius;
        bool too_close = false;
        for (const auto &ex : far_probes) {
          if ((ex.pos - pr.pos).squaredNorm() < min_sep2) {
            too_close = true;
            break;
          }
        }
        if (!too_close) {
          far_probes.push_back(pr);
          --extra_budget;
        }
      }
    }

    // Add local oriented empty groove spheres using local Darboux frame curvature radius
    // (1 / |k_neg|) bounded by non-local strand clearance and signed sheet exterior.
    const size_t n_pts = pts.size();
    const size_t groove_target =
        (probes.groove_max_sites > 0)
            ? std::min<size_t>(n_pts, static_cast<size_t>(probes.groove_max_sites))
            : 0u;
    const size_t g_step =
        std::max<size_t>(1u, n_pts / std::max<size_t>(1u, groove_target));
    const real g_clear_frac = std::clamp(probes.groove_clear_frac, real(0.05), real(0.95));
    const real g_curv_scale = std::max(probes.groove_curv_scale, real(0.05));
    const real g_min_rms = std::max(probes.groove_min_rms_frac, real(1e-4));
    const real g_min_seg = std::max(probes.groove_min_seg_scale, real(0.05));
    const real l_ref_g = effective_ref_seg_len();
    for (size_t i = 0; i < n_pts && groove_target > 0u; i += g_step) {
      const real d_nl =
          (i < d_nonlocal.size()) ? d_nonlocal[i] : (real(0.25) * knot_r_rms);
      const real r_clear_cap = g_clear_frac * d_nl;
      real r_frame_cap = far_r_roll;
      if (i < S_darboux.size()) {
        Eigen::SelfAdjointEigenSolver<mat2> es_g(S_darboux[i]);
        if (es_g.info() == Eigen::Success) {
          const real k1 = es_g.eigenvalues()[0];
          const real k2 = es_g.eigenvalues()[1];
          // k < 0 bends toward -n_in (exterior groove); bound probe radius to
          // stay within the local osculating circle on the exterior side.
          const real k_neg = std::max(real(0), -std::min(k1, k2));
          if (k_neg > real(1e-4))
            r_frame_cap = std::min(r_frame_cap, g_curv_scale / k_neg);
        }
      }
      const real r_floor =
          std::min(far_r_roll,
                   std::max(g_min_seg * l_ref_g, g_min_rms * knot_r_rms));
      const real r_g = std::clamp(std::min(r_clear_cap, r_frame_cap),
                                  r_floor, far_r_roll);
      if (r_g >= real(0.95) * far_r_roll)
        continue;
      const real r_clear2 = (real(0.95) * r_g) * (real(0.95) * r_g);
      const real sep2 = (real(0.75) * r_g) * (real(0.75) * r_g);
      const std::array<vec3, 3> out_dirs = {
          vec3(-n_in[i]).normalized(),
          vec3(real(0.85) * b[i] - real(0.52) * n_in[i]).normalized(),
          vec3(-real(0.85) * b[i] - real(0.52) * n_in[i]).normalized(),
      };
      for (const vec3 &od : out_dirs) {
        const vec3 c_g = pts[i] + r_g * od;
        const auto [d2, j_near] = sheet_bh.nearest_dist2(c_g, pts);
        if (d2 < r_clear2)
          continue;
        if ((c_g - pts[j_near]).dot(n_in[j_near]) > real(0))
          continue;
        if (eval_base_shepard_f(c_g) <= real(0))
          continue;
        bool too_close = false;
        for (const auto &ex : far_probes) {
          if ((ex.pos - c_g).squaredNorm() < sep2) {
            too_close = true;
            break;
          }
        }
        if (!too_close) {
          vec3 n_out = c_g - pts[j_near];
          const real nn = n_out.norm();
          n_out = (nn > real(1e-12)) ? vec3(n_out / nn) : od;
          far_probes.push_back(
              far_probe{c_g, n_out, r_g, lie_sphere(c_g, r_g), true});
          break;
        }
      }
    }

    far_rolling_rmax = knot_r_max;
    std::vector<vec6> probe_S;
    probe_S.reserve(far_probes.size());
    for (const auto &pr : far_probes) {
      far_rolling_rmax = std::max(far_rolling_rmax, (pr.pos - knot_mean).norm());
      probe_S.push_back(pr.S);
    }
    if (!probe_S.empty()) {
      probe_lie_tree = lie_sphere_tree::create(probe_S, {}, {}, false);
    }
  }

  void build_darboux_biharmonic(real r_rms) {
    const size_t n = pts.size();
    if (n == 0)
      return;
    std::vector<size_t> idx;
    if (max_bih_sites > 0 && static_cast<int>(n) > max_bih_sites) {
      const size_t step = (n + static_cast<size_t>(max_bih_sites) - 1) /
                          static_cast<size_t>(max_bih_sites);
      for (size_t i = 0; i < n; i += step)
        idx.push_back(i);
    } else {
      idx.resize(n);
      for (size_t i = 0; i < n; ++i)
        idx[i] = i;
    }

    const real l_ref = std::max(effective_ref_seg_len(), real(1e-4));

    // Keep on-curve + normal pairs on all idx sites so normals never flip;
    // stride bitangent curvature pairs cleanly on very large curves.
    const size_t max_curv_sites =
        (max_bih_sites > 0)
            ? std::min(idx.size(),
                       static_cast<size_t>(std::max<int>(
                           16, (720 - 3 * static_cast<int>(idx.size())) / 2)))
            : std::min(idx.size(), static_cast<size_t>(480u));
    const size_t curv_step =
        (idx.size() > max_curv_sites)
            ? (idx.size() + max_curv_sites - 1) / max_curv_sites
            : 1;

    // Sample directly from foot quadric H_sigma[i] with crossing-safe offsets:
    //   1) x_i -> f_i(x_i) = 0
    //   2) x_i ± δ_i n_in -> f_i(x_i ± δ_i n_in)        (locks inward normal)
    //   3) x_i ± u_i b_i + ½ k_perp u_i² n_in -> f_i    (locks minimal-saddle bend)
    const real reg_base = std::max(real(1e-9) * r_rms, real(1e-11));
    const real comp_curve = std::max(willmore.curve_compliance, real(0)) * r_rms;
    const real comp_off =
        std::max(willmore.off_curve_scale, real(0)) * comp_curve;
    const real comp_hull = std::max(willmore.hull_compliance, real(0)) * r_rms;

    auto append_hull_probes = [&](std::vector<vec3> &out_pts,
                                  std::vector<real> &out_vals,
                                  std::vector<real> &out_reg) {
      // Pure-Willmore (tension=0 inside knot) far-field closure on the modeled
      // boundary manifold with outward Hermite slope ∂_n f > 0.
      const int n_ff_sites = effective_farfield_sites();
      const real ff_v = effective_farfield_v();
      const real ff_r_scale = effective_farfield_r_scale();
      const real ff_slope = effective_farfield_slope();
      if (farfield_active() && n_ff_sites >= 12) {
        const real v_outer = ff_v * r_rms;
        std::vector<far_probe> ff_sites;
        ff_sites.reserve(static_cast<size_t>(n_ff_sites) + 16u);

        auto collect_torus = [&](int nu, int nv, real Rm, real rt) {
          const real hole_margin = Rm - rt;
          for (int iu = 0; iu < nu; ++iu) {
            const real u = real(2) * real(M_PI) * real(iu) / real(nu);
            const vec3 er = std::cos(u) * far_e1 + std::sin(u) * far_e2;
            const vec3 c_ring = knot_mean + Rm * er;
            for (int iv = 0; iv < nv; ++iv) {
              const real v = real(2) * real(M_PI) *
                             (real(iv) + real(0.5) * (iu & 1)) / real(nv);
              const real cv = std::cos(v);
              const real sv = std::sin(v);
              const real rho = Rm + rt * cv;
              if (hole_margin <= real(0.08) * rt && rho <= real(0.06) * rt)
                continue; // exterior horn/spindle sheet when no central hole
              if (rho <= real(0.06) * rt)
                continue;
              const vec3 n_tor = (cv * er + sv * far_e3).normalized();
              ff_sites.push_back(far_probe{c_ring + rt * n_tor, n_tor});
            }
          }
        };

        auto collect_ellipsoid = [&](int count, const vec3 &rad3) {
          const real ga = real(M_PI) * (real(3) - std::sqrt(real(5)));
          for (int k = 0; k < count; ++k) {
            const real y =
                real(1) - (real(2) * real(k) + real(1)) / static_cast<real>(count);
            const real rad = std::sqrt(std::max(real(0), real(1) - y * y));
            const real theta = ga * static_cast<real>(k);
            const vec3 u(std::cos(theta) * rad, y, std::sin(theta) * rad);
            const vec3 p_loc(rad3[0] * u[0], rad3[1] * u[1], rad3[2] * u[2]);
            const vec3 n_loc(u[0] / std::max(rad3[0], real(1e-4)),
                             u[1] / std::max(rad3[1], real(1e-4)),
                             u[2] / std::max(rad3[2], real(1e-4)));
            const vec3 q = knot_mean + p_loc[0] * far_e1 + p_loc[1] * far_e2 +
                           p_loc[2] * far_e3;
            const vec3 n_out = (n_loc[0] * far_e1 + n_loc[1] * far_e2 +
                                n_loc[2] * far_e3)
                                   .normalized();
            ff_sites.push_back(far_probe{q, n_out});
          }
        };

        if (resolved_farfield_shape == dupin_farfield_shape::rolling &&
            !far_probes.empty()) {
          ff_sites = far_probes;
        } else if (resolved_farfield_shape ==
                   dupin_farfield_shape::mobius_inversion) {
          const int nv = 6;
          const int nu = std::max(8, (n_ff_sites + nv - 1) / nv);
          if (mob_use_torus) {
            collect_torus(nu, nv, mob_R_maj,
                          ff_r_scale * std::max(mob_r_tube, real(1e-3)));
          } else {
            collect_ellipsoid(n_ff_sites, ff_r_scale * mob_r_ell);
          }
          const real inv_L = real(1) / std::max(mob_scale, real(1e-4));
          for (auto &pr : ff_sites) {
            const vec3 du = (pr.pos - knot_mean) * inv_L;
            mat3 J_fwd = mat3::Identity();
            const vec3 dx = detail_df::mobius_boost(du, mob_beta, &J_fwd);
            pr.pos = knot_mean + mob_scale * dx;
            const vec3 nw = J_fwd * pr.n_out;
            const real nn = nw.norm();
            pr.n_out = (nn > real(1e-12)) ? vec3(nw / nn) : pr.n_out;
          }
        } else if (resolved_farfield_shape == dupin_farfield_shape::torus) {
          const int nv = 6;
          const int nu = std::max(8, (n_ff_sites + nv - 1) / nv);
          collect_torus(nu, nv, far_R_maj,
                        ff_r_scale * std::max(far_r_tube, real(1e-3)));
        } else {
          const real R_shell = farfield_shell_r();
          const vec3 radii =
              (resolved_farfield_shape == dupin_farfield_shape::ellipsoid)
                  ? vec3(ff_r_scale * far_r_ell)
                  : vec3::Constant(R_shell);
          collect_ellipsoid(n_ff_sites, radii);
        }

        const size_t n_ff = ff_sites.size();
        if (std::abs(gravity) > real(1e-12) || floor_enable) {
          const real z_shift = -std::clamp(real(0.15) * gravity, -real(0.35),
                                           real(0.35)) *
                               r_rms;
          const real min_h = resolved_floor_d + real(0.08) * r_rms;
          for (size_t k = 0; k < n_ff; ++k) {
            ff_sites[k].pos += z_shift * resolved_floor_normal;
            if (floor_enable) {
              const real h = ff_sites[k].pos.dot(resolved_floor_normal);
              if (h < min_h)
                ff_sites[k].pos += (min_h - h) * resolved_floor_normal;
            }
          }
        }
        size_t n_hull = 0;
        for (const auto &pr : ff_sites)
          if (!pr.is_groove)
            ++n_hull;
        const size_t hermite_step =
            (n_hull > 24) ? std::max<size_t>(1, n_hull / 24) : 1;
        const real dn = (ff_slope > real(0))
                            ? std::max(real(0.14) * r_rms, real(1e-3))
                            : std::max(real(0.22) * r_rms, real(1e-3));
        const real v_guard =
            (ff_slope > real(0))
                ? (v_outer +
                   ff_slope * std::max(real(1.0), ff_v) * dn)
                : (real(1.5) * v_outer);
        size_t hull_idx = 0;
        for (size_t k = 0; k < n_ff; ++k) {
          const auto &pr = ff_sites[k];
          if (!pr.is_groove) {
            out_pts.push_back(pr.pos);
            out_vals.push_back(v_outer);
            out_reg.push_back(reg_base + comp_hull);
            if ((hull_idx % hermite_step) == 0) {
              out_pts.push_back(pr.pos + dn * pr.n_out);
              out_vals.push_back(v_guard);
              out_reg.push_back(reg_base + comp_hull);
            }
            ++hull_idx;
          } else {
            const real r_frac = std::clamp(
                pr.radius / std::max(far_r_roll, real(1e-4)),
                real(0.25), real(1.0));
            out_pts.push_back(pr.pos);
            out_vals.push_back(std::min(v_outer * r_frac, real(0.95) * pr.radius));
            out_reg.push_back(reg_base + comp_hull);
          }
        }
      }

      // Compliant surface-on-floor reaction sites where the sheet meets the plane.
      if (floor_enable && !floor_probes.empty()) {
        const real v_floor = std::max(effective_farfield_v(), real(0.08)) * r_rms;
        const real dn_f = std::max(real(0.14) * r_rms, real(1e-3));
        const real slope_f = std::max(effective_farfield_slope(), real(0.35));
        const size_t f_step =
            (floor_probes.size() > 24)
                ? std::max<size_t>(1, floor_probes.size() / 24)
                : 1;
        for (size_t k = 0; k < floor_probes.size(); ++k) {
          out_pts.push_back(floor_probes[k]);
          out_vals.push_back(v_floor);
          out_reg.push_back(reg_base + comp_hull);
          if ((k % f_step) == 0) {
            out_pts.push_back(floor_probes[k] - dn_f * resolved_floor_normal);
            out_vals.push_back(v_floor + slope_f * dn_f);
            out_reg.push_back(reg_base + comp_hull);
          }
        }
      }
    };

    bih_eps = std::clamp(real(0.25) * l_ref, real(1e-4) * r_rms,
                         std::max(core_eps * r_rms, real(1e-4)));
    bih_eps2 = std::max(bih_eps * bih_eps, real(1e-8));
    const real tau_eff = std::max(tension, real(0)) / std::max(r_rms, real(1e-4));

    using VecX = Eigen::Matrix<real, Eigen::Dynamic, 1>;
    using MatX = Eigen::Matrix<real, Eigen::Dynamic, Eigen::Dynamic>;

    if (willmore.decoupled_slope) {
      // Decoupled monopole f(x_i)=0 + pure slope dipole (f(x_i+δn)-f(x_i-δn))/(2δ)=-1:
      // keeps ||∇f*|| ~ 1 and tubes alive at arbitrary curve_compliance without
      // leaking position stiffness through off-curve value pins.
      const size_t n_c = idx.size();
      std::vector<vec3> hull_pts;
      std::vector<real> hull_vals, hull_reg;
      hull_pts.reserve(128);
      hull_vals.reserve(128);
      hull_reg.reserve(128);
      append_hull_probes(hull_pts, hull_vals, hull_reg);
      const size_t n_h = hull_pts.size();

      const size_t M_pts = 3 * n_c + n_h;
      bih_pts.resize(M_pts);
      std::vector<real> delta_vec(n_c);
      std::vector<real> eta(n_c);
      std::vector<vec3> n_site(n_c);
      for (size_t s = 0; s < n_c; ++s) {
        const size_t i = idx[s];
        const real d = std::clamp(real(0.25) * d_nonlocal[i],
                                  real(0.25) * l_ref,
                                  std::max(real(0.04) * r_rms, real(1e-3)));
        delta_vec[s] = d;
        eta[s] = real(0.5) / d;
        n_site[s] = n_in[i];
        bih_pts[s] = pts[i];
        bih_pts[n_c + s] = pts[i] + d * n_in[i];
        bih_pts[2 * n_c + s] = pts[i] - d * n_in[i];
      }
      for (size_t r = 0; r < n_h; ++r)
        bih_pts[3 * n_c + r] = hull_pts[r];

      const size_t m_red_sz = 2 * n_c + n_h;
      const int m_red = static_cast<int>(m_red_sz);
      const int n_sys = m_red + 4;
      const real inv_r_rms = real(1) / std::max(r_rms, real(1e-4));
      const real reg_slope_base = std::max(real(1e-9) * inv_r_rms, real(1e-11));
      const real comp_slope =
          std::max(willmore.slope_compliance, real(0)) * inv_r_rms;

      std::vector<real> reg_red(m_red_sz);
      VecX rhs_red = VecX::Zero(n_sys);
      for (size_t s = 0; s < n_c; ++s) {
        reg_red[s] = reg_base + comp_curve;
        reg_red[n_c + s] = reg_slope_base + comp_slope;
        rhs_red[static_cast<Eigen::Index>(s)] = real(0);
        rhs_red[static_cast<Eigen::Index>(n_c + s)] = real(-1);
      }
      for (size_t r = 0; r < n_h; ++r) {
        reg_red[2 * n_c + r] = hull_reg[r];
        rhs_red[static_cast<Eigen::Index>(2 * n_c + r)] = hull_vals[r];
      }

      auto eval_k = [&](const vec3 &a, const vec3 &b) -> real {
        const real rho = std::sqrt((a - b).squaredNorm() + bih_eps2);
        real val = 0, g1 = 0, g2 = 0;
        detail_df::eval_screened_bih_kernel(rho, tau_eff, val, g1, g2);
        return val;
      };

      auto unpack_coeffs = [&](const VecX &u_red, VecX &c_pts) {
        c_pts.resize(static_cast<Eigen::Index>(M_pts));
        for (size_t s = 0; s < n_c; ++s) {
          c_pts[static_cast<Eigen::Index>(s)] = u_red[static_cast<Eigen::Index>(s)];
          const real bs = eta[s] * u_red[static_cast<Eigen::Index>(n_c + s)];
          c_pts[static_cast<Eigen::Index>(n_c + s)] = bs;
          c_pts[static_cast<Eigen::Index>(2 * n_c + s)] = -bs;
        }
        for (size_t r = 0; r < n_h; ++r) {
          c_pts[static_cast<Eigen::Index>(3 * n_c + r)] =
              u_red[static_cast<Eigen::Index>(2 * n_c + r)];
        }
      };

      if (m_red <= bh_gmres_threshold) {
        MatX A = MatX::Zero(n_sys, n_sys);
        const int ni_c = static_cast<int>(n_c);
        const int ni_h = static_cast<int>(n_h);
        for (int i = 0; i < ni_c; ++i) {
          const size_t si = static_cast<size_t>(i);
          const vec3 &p0i = bih_pts[si];
          const vec3 &ppi = bih_pts[n_c + si];
          const vec3 &pmi = bih_pts[2 * n_c + si];
          for (int j = i; j < ni_c; ++j) {
            const size_t sj = static_cast<size_t>(j);
            const vec3 &p0j = bih_pts[sj];
            const vec3 &ppj = bih_pts[n_c + sj];
            const vec3 &pmj = bih_pts[2 * n_c + sj];

            const real k00 = eval_k(p0i, p0j);
            A(i, j) = k00;
            A(j, i) = k00;

            const real k0d = eta[sj] * (eval_k(p0i, ppj) - eval_k(p0i, pmj));
            A(i, ni_c + j) = k0d;
            A(ni_c + j, i) = k0d;
            if (i != j) {
              const real kd0 = eta[si] * (eval_k(ppi, p0j) - eval_k(pmi, p0j));
              A(ni_c + i, j) = kd0;
              A(j, ni_c + i) = kd0;
            }

            const real kdd =
                eta[si] * eta[sj] *
                (eval_k(ppi, ppj) - eval_k(ppi, pmj) -
                 eval_k(pmi, ppj) + eval_k(pmi, pmj));
            A(ni_c + i, ni_c + j) = kdd;
            A(ni_c + j, ni_c + i) = kdd;
          }
          for (int r = 0; r < ni_h; ++r) {
            const vec3 &hr = hull_pts[static_cast<size_t>(r)];
            const int hc = 2 * ni_c + r;
            const real k0h = eval_k(p0i, hr);
            A(i, hc) = k0h;
            A(hc, i) = k0h;
            const real kdh = eta[si] * (eval_k(ppi, hr) - eval_k(pmi, hr));
            A(ni_c + i, hc) = kdh;
            A(hc, ni_c + i) = kdh;
          }
          A(i, m_red) = real(1);
          A(m_red, i) = real(1);
          for (int d = 0; d < 3; ++d) {
            A(i, m_red + 1 + d) = p0i[d];
            A(m_red + 1 + d, i) = p0i[d];
            A(ni_c + i, m_red + 1 + d) = n_site[si][d];
            A(m_red + 1 + d, ni_c + i) = n_site[si][d];
          }
        }
        for (int r = 0; r < ni_h; ++r) {
          const vec3 &hr = hull_pts[static_cast<size_t>(r)];
          const int hc = 2 * ni_c + r;
          for (int q = r; q < ni_h; ++q) {
            const real khh = eval_k(hr, hull_pts[static_cast<size_t>(q)]);
            A(hc, 2 * ni_c + q) = khh;
            A(2 * ni_c + q, hc) = khh;
          }
          A(hc, m_red) = real(1);
          A(m_red, hc) = real(1);
          for (int d = 0; d < 3; ++d) {
            A(hc, m_red + 1 + d) = hr[d];
            A(m_red + 1 + d, hc) = hr[d];
          }
        }
        for (int k = 0; k < m_red; ++k)
          A(k, k) += reg_red[static_cast<size_t>(k)];

        const VecX u_sol = A.partialPivLu().solve(rhs_red);
        VecX c_pts;
        unpack_coeffs(u_sol.head(m_red), c_pts);
        bih_coeffs.resize(static_cast<Eigen::Index>(M_pts + 4));
        bih_coeffs.head(static_cast<Eigen::Index>(M_pts)) = c_pts;
        bih_coeffs.tail<4>() = u_sol.tail<4>();
        bih_bh.build(bih_pts, bih_coeffs);
        last_gmres_iters = 0;
        last_gmres_rel_res = real(0);
        return;
      }

      // Equilibrated matrix-free O(m log m) BH-GMRES(80) for reduced [alpha, beta, gamma, c0..c3].
      bih_bh.build_geometry(bih_pts);
      const real mac_gmres = (bh_eps > real(0)) ? bh_eps : real(0.20);
      bih_bh.build_matvec_lists(bih_pts, mac_gmres);

      const int n_mono_hull = static_cast<int>(n_c + n_h);
      real k_sum = 0;
      int k_cnt = 0;
      const int n_samp = std::min(std::max(n_mono_hull, 1), 32);
      const int samp_step = std::max(1, n_mono_hull / std::max(1, n_samp));
      real p2_sum = 0;
      auto mh_pt = [&](int idx_mh) -> const vec3 & {
        const size_t k = static_cast<size_t>(idx_mh);
        return (k < n_c) ? bih_pts[k] : hull_pts[k - n_c];
      };
      for (int ia = 0; ia < n_mono_hull; ia += samp_step) {
        const vec3 &pa = mh_pt(ia);
        p2_sum += pa.squaredNorm();
        for (int ib = 0; ib < n_mono_hull; ib += samp_step) {
          k_sum += std::abs(eval_k(pa, mh_pt(ib)));
          ++k_cnt;
        }
      }
      const real mean_k00 =
          std::max((k_cnt > 0) ? (k_sum / static_cast<real>(k_cnt)) : r_rms,
                   real(1e-6));
      const real rms_pos = std::sqrt(
          std::max(p2_sum / std::max(1, (n_mono_hull + samp_step - 1) / samp_step),
                   real(1e-8)));
      real kdd_diag_sum = 0;
      for (size_t s = 0; s < n_c; ++s) {
        const real k0 = eval_k(bih_pts[n_c + s], bih_pts[n_c + s]);
        const real k2 = eval_k(bih_pts[n_c + s], bih_pts[2 * n_c + s]);
        const real diag_dd =
            eta[s] * eta[s] * real(2) * (k0 - k2) + reg_red[n_c + s];
        kdd_diag_sum += std::abs(diag_dd);
      }
      const real mean_kdd = std::max(
          (n_c > 0) ? (kdd_diag_sum / static_cast<real>(n_c)) : mean_k00,
          real(1e-6));
      const real s_d = std::sqrt(mean_k00 / mean_kdd);
      const real s_0 = mean_k00;
      const real s_xyz = mean_k00 / std::max(rms_pos, real(1e-4));

      auto eval_A_red = [&](const VecX &u_coeff, VecX &Au) {
        Au.resize(n_sys);
        VecX c_pts, kvc;
        unpack_coeffs(u_coeff.head(m_red), c_pts);
        bih_bh.eval_matvec_cached(bih_pts, c_pts, kvc, tau_eff, bih_eps2,
                                  real(0), nullptr);
        const real a0 = u_coeff[m_red];
        const vec3 a_lin(u_coeff[m_red + 1], u_coeff[m_red + 2],
                         u_coeff[m_red + 3]);
        real u0 = 0;
        vec3 u123 = vec3::Zero();
        for (size_t s = 0; s < n_c; ++s) {
          const Eigen::Index is = static_cast<Eigen::Index>(s);
          const Eigen::Index id = static_cast<Eigen::Index>(n_c + s);
          const Eigen::Index im = static_cast<Eigen::Index>(2 * n_c + s);
          const real al = u_coeff[is];
          const real be = u_coeff[id];
          Au[is] = kvc[is] + reg_red[s] * al + a0 + a_lin.dot(bih_pts[s]);
          Au[id] = eta[s] * (kvc[id] - kvc[im]) + reg_red[n_c + s] * be +
                   a_lin.dot(n_site[s]);
          u0 += al;
          u123 += al * bih_pts[s] + be * n_site[s];
        }
        for (size_t r = 0; r < n_h; ++r) {
          const Eigen::Index ir = static_cast<Eigen::Index>(2 * n_c + r);
          const Eigen::Index ip = static_cast<Eigen::Index>(3 * n_c + r);
          const real ga = u_coeff[ir];
          Au[ir] = kvc[ip] + reg_red[2 * n_c + r] * ga + a0 +
                   a_lin.dot(hull_pts[r]);
          u0 += ga;
          u123 += ga * hull_pts[r];
        }
        Au[m_red] = u0;
        Au[m_red + 1] = u123[0];
        Au[m_red + 2] = u123[1];
        Au[m_red + 3] = u123[2];
      };

      VecX rhs_eq = rhs_red;
      rhs_eq.segment(static_cast<Eigen::Index>(n_c),
                     static_cast<Eigen::Index>(n_c)) *= s_d;

      auto apply_A_eq = [&](const VecX &v, VecX &Av) {
        VecX u_tmp = v;
        u_tmp.segment(static_cast<Eigen::Index>(n_c),
                      static_cast<Eigen::Index>(n_c)) *= s_d;
        u_tmp[m_red] *= s_0;
        u_tmp[m_red + 1] *= s_xyz;
        u_tmp[m_red + 2] *= s_xyz;
        u_tmp[m_red + 3] *= s_xyz;
        eval_A_red(u_tmp, Av);
        Av.segment(static_cast<Eigen::Index>(n_c),
                   static_cast<Eigen::Index>(n_c)) *= s_d;
        Av[m_red] *= s_0;
        Av[m_red + 1] *= s_xyz;
        Av[m_red + 2] *= s_xyz;
        Av[m_red + 3] *= s_xyz;
      };

      VecX u_sol = VecX::Zero(n_sys);
      numeric::krylov_config kcfg;
      kcfg.method = bh_krylov_method;
      kcfg.max_iters = std::max(bh_gmres_max_iters, 80);
      kcfg.restart = std::max(bh_gmres_restart, 1);
      kcfg.tol = bh_gmres_tol;
      const numeric::krylov_result k_res =
          numeric::krylov_solve(n_sys, apply_A_eq, rhs_eq, u_sol, kcfg);

      u_sol.segment(static_cast<Eigen::Index>(n_c),
                    static_cast<Eigen::Index>(n_c)) *= s_d;
      u_sol[m_red] *= s_0;
      u_sol[m_red + 1] *= s_xyz;
      u_sol[m_red + 2] *= s_xyz;
      u_sol[m_red + 3] *= s_xyz;

      VecX Au_raw;
      eval_A_red(u_sol, Au_raw);
      const real b_norm = std::max(rhs_red.norm(), real(1e-30));
      last_gmres_iters = k_res.iters;
      last_gmres_rel_res = (rhs_red - Au_raw).norm() / b_norm;

      VecX c_pts;
      unpack_coeffs(u_sol.head(m_red), c_pts);
      bih_coeffs.resize(static_cast<Eigen::Index>(M_pts + 4));
      bih_coeffs.head(static_cast<Eigen::Index>(M_pts)) = c_pts;
      bih_coeffs.tail<4>() = u_sol.tail<4>();
      bih_bh.update_moments(bih_pts, bih_coeffs);
      return;
    }

    std::vector<real> vals;
    std::vector<real> reg_vec;
    bih_pts.reserve(idx.size() * 3 + 2 * max_curv_sites + 128);
    vals.reserve(idx.size() * 3 + 2 * max_curv_sites + 128);
    reg_vec.reserve(idx.size() * 3 + 2 * max_curv_sites + 128);
    for (size_t s = 0; s < idx.size(); ++s) {
      const size_t i = idx[s];
      const mat6 &Hi = H_sigma[i];
      const real delta = std::clamp(real(0.25) * d_nonlocal[i],
                                    real(0.25) * l_ref,
                                    std::max(real(0.04) * r_rms, real(1e-3)));
      const real u = std::clamp(real(0.35) * d_nonlocal[i],
                                real(0.35) * l_ref,
                                std::max(real(0.06) * r_rms, real(1.5e-3)));
      const real k_perp =
          (i < kappa_perp.size()) ? kappa_perp[i] : (-kappa_n[i]);
      const vec3 sag = (real(0.5) * k_perp * u * u) * n_in[i];

      auto push_pt = [&](const vec3 &q, real reg_s) {
        const vec6 P = lie_point(q);
        bih_pts.push_back(q);
        vals.push_back(P.dot(Hi * P));
        reg_vec.push_back(reg_s);
      };
      push_pt(pts[i], reg_base + comp_curve);
      push_pt(pts[i] + delta * n_in[i], reg_base + comp_off);
      push_pt(pts[i] - delta * n_in[i], reg_base + comp_off);
      if ((s % curv_step) == 0) {
        push_pt(pts[i] + u * b[i] + sag, reg_base + comp_off);
        push_pt(pts[i] - u * b[i] + sag, reg_base + comp_off);
      }
    }

    append_hull_probes(bih_pts, vals, reg_vec);

    const int m = static_cast<int>(bih_pts.size());
    const real reg_diag = reg_base;

    VecX rhs = VecX::Zero(m + 4);
    for (int a = 0; a < m; ++a)
      rhs[a] = vals[static_cast<size_t>(a)];

    if (m <= bh_gmres_threshold) {
      MatX A = MatX::Zero(m + 4, m + 4);
      for (int a = 0; a < m; ++a) {
        const vec3 &pa = bih_pts[static_cast<size_t>(a)];
        for (int b_i = a; b_i < m; ++b_i) {
          const vec3 &pb = bih_pts[static_cast<size_t>(b_i)];
          const real rho = std::sqrt((pa - pb).squaredNorm() + bih_eps2);
          real val = 0, g1 = 0, g2 = 0;
          detail_df::eval_screened_bih_kernel(rho, tau_eff, val, g1, g2);
          A(a, b_i) = val;
          A(b_i, a) = val;
        }
        A(a, a) += reg_vec[static_cast<size_t>(a)];
        A(a, m) = real(1);
        A(m, a) = real(1);
        for (int d = 0; d < 3; ++d) {
          A(a, m + 1 + d) = pa[d];
          A(m + 1 + d, a) = pa[d];
        }
      }
      bih_coeffs = A.partialPivLu().solve(rhs);
      bih_bh.build(bih_pts, bih_coeffs);
      last_gmres_iters = 0;
      last_gmres_rel_res = real(0);
      return;
    }

    // Matrix-free O(m log m) equilibrated BH-GMRES(80) over precomputed
    // strictly-linear BH interaction lists.
    bih_bh.build_geometry(bih_pts);
    const real mac_gmres = (bh_eps > real(0)) ? bh_eps : real(0.20);
    bih_bh.build_matvec_lists(bih_pts, mac_gmres);

    // Equilibrate [1, x, y, z] saddle block to match sampled |K_ij| scale.
    real k_sum = 0;
    int k_cnt = 0;
    const int n_samp = std::min(m, 32);
    const int samp_step = std::max(1, m / std::max(1, n_samp));
    real p2_sum = 0;
    for (int ia = 0; ia < m; ia += samp_step) {
      const vec3 &pa = bih_pts[static_cast<size_t>(ia)];
      p2_sum += pa.squaredNorm();
      for (int ib = 0; ib < m; ib += samp_step) {
        const vec3 &pb = bih_pts[static_cast<size_t>(ib)];
        const real rho = std::sqrt((pa - pb).squaredNorm() + bih_eps2);
        real kval = 0, g1 = 0, g2 = 0;
        detail_df::eval_screened_bih_kernel(rho, tau_eff, kval, g1, g2);
        k_sum += std::abs(kval);
        ++k_cnt;
      }
    }
    const real mean_k =
        std::max((k_cnt > 0) ? (k_sum / static_cast<real>(k_cnt)) : r_rms,
                 real(1e-6));
    const real rms_pos =
        std::sqrt(std::max(p2_sum / std::max(1, (m + samp_step - 1) / samp_step),
                           real(1e-8)));
    const real s_0 = mean_k;
    const real s_xyz = mean_k / std::max(rms_pos, real(1e-4));

    auto apply_A_eq = [&](const VecX &v, VecX &Av) {
      Av.resize(m + 4);
      VecX vc = v.head(m);
      VecX kvc;
      bih_bh.eval_matvec_cached(bih_pts, vc, kvc, tau_eff, bih_eps2, reg_diag,
                                &reg_vec);
      real u0 = 0, u1 = 0, u2 = 0, u3 = 0;
      const real a0 = s_0 * v[m];
      const real a1 = s_xyz * v[m + 1];
      const real a2 = s_xyz * v[m + 2];
      const real a3 = s_xyz * v[m + 3];
      for (int i = 0; i < m; ++i) {
        const vec3 &p = bih_pts[static_cast<size_t>(i)];
        Av[i] = kvc[i] + a0 + a1 * p[0] + a2 * p[1] + a3 * p[2];
        const real ci = vc[i];
        u0 += ci;
        u1 += p[0] * ci;
        u2 += p[1] * ci;
        u3 += p[2] * ci;
      }
      Av[m] = s_0 * u0;
      Av[m + 1] = s_xyz * u1;
      Av[m + 2] = s_xyz * u2;
      Av[m + 3] = s_xyz * u3;
    };

    // Equilibrated matrix-free Krylov solve (default: restarted GMRES(80)).
    VecX x = VecX::Zero(m + 4);
    const real b_norm = std::max(rhs.norm(), real(1e-30));
    const int n_sys = m + 4;
    numeric::krylov_config kcfg;
    kcfg.method = bh_krylov_method;
    kcfg.max_iters = std::max(bh_gmres_max_iters, 80);
    kcfg.restart = std::max(bh_gmres_restart, 1);
    kcfg.tol = bh_gmres_tol;
    const numeric::krylov_result k_res =
        numeric::krylov_solve(n_sys, apply_A_eq, rhs, x, kcfg);
    const int total_it = k_res.iters;
    real rel_res = k_res.rel_res;

    // Undo equilibration and verify true unscaled residual.
    x[m] *= s_0;
    x[m + 1] *= s_xyz;
    x[m + 2] *= s_xyz;
    x[m + 3] *= s_xyz;
    {
      VecX kvc;
      bih_bh.eval_matvec_cached(bih_pts, x.head(m), kvc, tau_eff, bih_eps2,
                                reg_diag, &reg_vec);
      VecX Ax_raw(n_sys);
      real u0 = 0, u1 = 0, u2 = 0, u3 = 0;
      for (int i = 0; i < m; ++i) {
        const vec3 &p = bih_pts[static_cast<size_t>(i)];
        Ax_raw[i] = kvc[i] + x[m] + x[m + 1] * p[0] + x[m + 2] * p[1] +
                    x[m + 3] * p[2];
        const real ci = x[i];
        u0 += ci;
        u1 += p[0] * ci;
        u2 += p[1] * ci;
        u3 += p[2] * ci;
      }
      Ax_raw[m] = u0;
      Ax_raw[m + 1] = u1;
      Ax_raw[m + 2] = u2;
      Ax_raw[m + 3] = u3;
      rel_res = (rhs - Ax_raw).norm() / b_norm;
    }

    last_gmres_iters = total_it;
    last_gmres_rel_res = rel_res;
    bih_coeffs = std::move(x);
    bih_bh.update_moments(bih_pts, bih_coeffs);
  }

  /// Fast scalar level-set evaluation f(x) via Lie-sphere BH (exact when bh_eps <= 0).
  real eval_f(const vec3 &x) const {
    if (pts.empty())
      return real(0);
    const vec6 Pq = lie_point(x);
    if (mode == dupin_field_mode::darboux_biharmonic && !bih_pts.empty()) {
      const int m = static_cast<int>(bih_pts.size());
      const real tau_eff =
          std::max(tension, real(0)) / std::max(knot_r_rms, real(1e-4));
      real val = bih_coeffs[m] + bih_coeffs[m + 1] * x[0] +
                 bih_coeffs[m + 2] * x[1] + bih_coeffs[m + 3] * x[2];
      auto bih_can_lump = [&](index_t nid_i) -> bool {
        if (bh_eps <= real(0))
          return false;
        const size_t nid = static_cast<size_t>(nid_i);
        const real half_diag =
            real(0.5) * (bih_bh.xyz_max[nid] - bih_bh.xyz_min[nid]).norm();
        const real d2 =
            detail_df::box_dist2(x, bih_bh.xyz_min[nid], bih_bh.xyz_max[nid]);
        if (d2 <= real(4) * half_diag * half_diag)
          return false;
        const real mac_bih = std::min(bh_eps, real(0.25));
        if (half_diag * half_diag >= mac_bih * mac_bih * d2)
          return false;
        const real rho_min = std::sqrt(d2 + bih_eps2);
        const real rem_est = real(0.25) * bih_bh.c_abs_sum[nid] *
                             (half_diag * half_diag * half_diag) /
                             (rho_min * rho_min);
        const real tol =
            std::max(bh_tol, real(1e-8)) * std::max(knot_r_rms, real(1));
        return rem_est < tol;
      };
      if (bh_eps > real(0) && !bih_bh.tree.internal_nodes_.empty()) {
        bih_bh.tree.traverse_pred(
            bih_can_lump,
            [&](index_t node_id) {
              const auto &mp = bih_bh.node_mp[static_cast<size_t>(node_id)];
              if (!mp.valid)
                return;
              const vec3 r = x - mp.p0;
              const real rho = std::sqrt(r.squaredNorm() + bih_eps2);
              real g0 = 0, g1 = 0, g2 = 0;
              detail_df::eval_screened_bih_kernel(rho, tau_eff, g0, g1, g2);
              const real inv_rho = real(1) / rho;
              const real inv_rho2 = inv_rho * inv_rho;
              const real a1 = g1 * inv_rho;
              const real a2 = (g2 - a1) * inv_rho2;
              const real qr = r.dot(mp.Q_d * r);
              val += mp.S0 * g0 - a1 * r.dot(mp.S1) +
                     real(0.5) * (a1 * mp.tr_d + a2 * qr);
            },
            [&](index_t /*leaf_id*/, index_t j_idx) {
              const size_t j = static_cast<size_t>(j_idx);
              const vec3 d = x - bih_pts[j];
              const real rho = std::sqrt(d.squaredNorm() + bih_eps2);
              real g0 = 0, g1 = 0, g2 = 0;
              detail_df::eval_screened_bih_kernel(rho, tau_eff, g0, g1, g2);
              val += bih_coeffs[static_cast<Eigen::Index>(j)] * g0;
            });
      } else {
        for (int j = 0; j < m; ++j) {
          const vec3 d = x - bih_pts[static_cast<size_t>(j)];
          const real rho = std::sqrt(d.squaredNorm() + bih_eps2);
          real g0 = 0, g1 = 0, g2 = 0;
          detail_df::eval_screened_bih_kernel(rho, tau_eff, g0, g1, g2);
          val += bih_coeffs[j] * g0;
        }
      }
      return val + eval_floor_barrier(x);
    }

    real val = eval_base_shepard_f(x);
    if (farfield_active()) {
      real ref_scale = knot_r_max;
      const real exc = farfield_excess(x, nullptr, &ref_scale);
      if (exc > real(0)) {
        const real width = std::max(
            (effective_farfield_r_scale() - real(1)) * ref_scale, real(1e-3));
        const real t = exc / width;
        const real slope_boost =
            real(1) + real(0.5) * std::max(effective_farfield_slope(), real(0));
        val += effective_farfield_v() * knot_r_rms * slope_boost * t * t;
      }
    }
    return val + eval_floor_barrier(x);
  }

  /// Evaluate scalar field f(x) over an N^3 regular grid using 4x4x4 brick
  /// traversal caching: each BH tree walk runs once per 64-voxel brick instead
  /// of per voxel, with thread-local zero-alloc traversal lists.
  void eval_f_grid(const vec3 &bmin, const vec3 &step, int N,
                   std::vector<real> &out, bool accumulate = false,
                   real weight = real(1)) const {
    const size_t npts =
        static_cast<size_t>(N) * static_cast<size_t>(N) * static_cast<size_t>(N);
    if (!accumulate)
      out.assign(npts, real(0));
    else if (out.size() != npts)
      out.resize(npts, real(0));
    if (pts.empty() || N <= 0)
      return;

    constexpr int kBrick = 4;
    const int nbx = (N + kBrick - 1) / kBrick;
    const int nby = nbx;
    const int nbz = nbx;
    const int n_bricks = nbx * nby * nbz;

    const bool use_bih =
        (mode == dupin_field_mode::darboux_biharmonic && !bih_pts.empty());
    const int m_bih = static_cast<int>(bih_pts.size());
    const real tau_eff =
        std::max(tension, real(0)) / std::max(knot_r_rms, real(1e-4));
    const bool pure_willmore = (tau_eff <= real(1e-5));
    const real bih_tol_abs =
        std::max(bh_tol, real(1e-8)) * std::max(knot_r_rms, real(1));
    const real mac_bih = std::min(bh_eps, real(0.25));
    const real p_half = real(0.5) * shepard_p;
    const bool ff_on = (!use_bih && farfield_active());
    const real ff_v_grid = effective_farfield_v();
    const real ff_r_scale_grid = effective_farfield_r_scale();
    const real slope_boost =
        real(1) + real(0.5) * std::max(effective_farfield_slope(), real(0));

#pragma omp parallel
    {
      std::vector<index_t> brick_far;
      std::vector<index_t> brick_near;
      brick_far.reserve(256);
      brick_near.reserve(256);

#pragma omp for schedule(dynamic, 4)
      for (int b_id = 0; b_id < n_bricks; ++b_id) {
        const int bx = b_id % nbx;
        const int by = (b_id / nbx) % nby;
        const int bz = b_id / (nbx * nby);
        const int ix0 = bx * kBrick;
        const int iy0 = by * kBrick;
        const int iz0 = bz * kBrick;
        const int ix1 = std::min(ix0 + kBrick, N);
        const int iy1 = std::min(iy0 + kBrick, N);
        const int iz1 = std::min(iz0 + kBrick, N);

        const vec3 brk_min(bmin[0] + real(ix0) * step[0],
                           bmin[1] + real(iy0) * step[1],
                           bmin[2] + real(iz0) * step[2]);
        const vec3 brk_max(bmin[0] + real(ix1 - 1) * step[0],
                           bmin[1] + real(iy1 - 1) * step[1],
                           bmin[2] + real(iz1 - 1) * step[2]);

        brick_far.clear();
        brick_near.clear();

        if (use_bih) {
          const auto &inodes = bih_bh.tree.internal_nodes_;
          if (bh_eps > real(0) && !inodes.empty()) {
            arp::small_stack<index_t, 128> stack;
            stack.push_back(0);
            while (!stack.empty()) {
              const index_t nid_i = stack.back();
              stack.pop_back();
              const auto &node = inodes[static_cast<size_t>(nid_i)];
              if (node.split == arp::UNULL)
                continue;
              const size_t nid = static_cast<size_t>(nid_i);
              const auto &mp = bih_bh.node_mp[nid];
              const real d2 = detail_df::aabb_dist2(
                  brk_min, brk_max, bih_bh.xyz_min[nid], bih_bh.xyz_max[nid]);
              bool can_lump = false;
              if (d2 > real(4) * mp.half_diag * mp.half_diag) {
                const real rho_min = std::sqrt(d2 + bih_eps2);
                const real rem_est = real(0.25) * bih_bh.c_abs_sum[nid] *
                                     (mp.half_diag * mp.half_diag * mp.half_diag) /
                                     (rho_min * rho_min);
                if (rem_est < bih_tol_abs &&
                    (mp.half_diag < mac_bih * rho_min)) {
                  can_lump = true;
                }
              }
              if (can_lump) {
                if (mp.valid)
                  brick_far.push_back(nid_i);
                continue;
              }
              if (arp::left_leaf(node)) {
                brick_near.push_back(
                    bih_bh.tree.get_index(static_cast<size_t>(node.start)));
              } else {
                stack.push_back(node.split);
              }
              if (arp::right_leaf(node)) {
                brick_near.push_back(
                    bih_bh.tree.get_index(static_cast<size_t>(node.end)));
              } else {
                stack.push_back(node.split + 1);
              }
            }
          } else {
            brick_near.resize(static_cast<size_t>(m_bih));
            for (int j = 0; j < m_bih; ++j)
              brick_near[static_cast<size_t>(j)] = static_cast<index_t>(j);
          }

          const real a0 = bih_coeffs[m_bih];
          const real a1_x = bih_coeffs[m_bih + 1];
          const real a1_y = bih_coeffs[m_bih + 2];
          const real a1_z = bih_coeffs[m_bih + 3];

          for (int iz = iz0; iz < iz1; ++iz) {
            const real qz = bmin[2] + real(iz) * step[2];
            for (int iy = iy0; iy < iy1; ++iy) {
              const real qy = bmin[1] + real(iy) * step[1];
              for (int ix = ix0; ix < ix1; ++ix) {
                const real qx = bmin[0] + real(ix) * step[0];
                const vec3 q(qx, qy, qz);
                real val = a0 + a1_x * qx + a1_y * qy + a1_z * qz;

                for (index_t nid_i : brick_far) {
                  const auto &mp = bih_bh.node_mp[static_cast<size_t>(nid_i)];
                  const vec3 r = q - mp.p0;
                  const real r2 = r.squaredNorm();
                  const real rho = std::sqrt(r2 + bih_eps2);
                  if (pure_willmore) {
                    const real inv_rho = real(1) / rho;
                    const real a1 = -inv_rho;
                    const real a2 = inv_rho * inv_rho * inv_rho;
                    val += -mp.S0 * rho - a1 * r.dot(mp.S1) +
                           real(0.5) * (a1 * mp.tr_d + a2 * r.dot(mp.Q_d * r));
                  } else {
                    real g0 = 0, g1 = 0, g2 = 0;
                    detail_df::eval_screened_bih_kernel(rho, tau_eff, g0, g1, g2);
                    const real inv_rho = real(1) / rho;
                    const real a1 = g1 * inv_rho;
                    const real a2 = (g2 - a1) * inv_rho * inv_rho;
                    val += mp.S0 * g0 - a1 * r.dot(mp.S1) +
                           real(0.5) * (a1 * mp.tr_d + a2 * r.dot(mp.Q_d * r));
                  }
                }
                for (index_t j_idx : brick_near) {
                  const size_t j = static_cast<size_t>(j_idx);
                  const vec3 &bp = bih_pts[j];
                  const real dx = qx - bp[0];
                  const real dy = qy - bp[1];
                  const real dz = qz - bp[2];
                  const real rho = std::sqrt(dx * dx + dy * dy + dz * dz + bih_eps2);
                  if (pure_willmore) {
                    val -= bih_coeffs[static_cast<Eigen::Index>(j)] * rho;
                  } else {
                    real g0 = 0, g1 = 0, g2 = 0;
                    detail_df::eval_screened_bih_kernel(rho, tau_eff, g0, g1, g2);
                    val += bih_coeffs[static_cast<Eigen::Index>(j)] * g0;
                  }
                }
                val += eval_floor_barrier(q);
                const size_t id =
                    static_cast<size_t>((iz * N + iy) * N + ix);
                if (accumulate)
                  out[id] += weight * val;
                else
                  out[id] = weight * val;
              }
            }
          }
        } else {
          // darbou_sheet Shepard with 4x4x4 brick opening cache
          const auto &inodes = sheet_bh.tree.internal_nodes_;
          if (bh_eps > real(0) && !inodes.empty()) {
            arp::small_stack<index_t, 128> stack;
            stack.push_back(0);
            while (!stack.empty()) {
              const index_t nid_i = stack.back();
              stack.pop_back();
              const auto &node = inodes[static_cast<size_t>(nid_i)];
              if (node.split == arp::UNULL)
                continue;
              const size_t nid = static_cast<size_t>(nid_i);
              const auto &mp = sheet_bh.node_mp[nid];
              const real d2 = detail_df::aabb_dist2(
                  brk_min, brk_max, sheet_bh.xyz_min[nid], sheet_bh.xyz_max[nid]);
              const bool can_lump =
                  (d2 > real(4) * mp.half_diag * mp.half_diag) &&
                  (mp.half_diag * mp.half_diag < bh_eps * bh_eps * d2);
              if (can_lump) {
                if (mp.Mc > real(1e-30))
                  brick_far.push_back(nid_i);
                continue;
              }
              if (arp::left_leaf(node)) {
                brick_near.push_back(
                    sheet_bh.tree.get_index(static_cast<size_t>(node.start)));
              } else {
                stack.push_back(node.split);
              }
              if (arp::right_leaf(node)) {
                brick_near.push_back(
                    sheet_bh.tree.get_index(static_cast<size_t>(node.end)));
              } else {
                stack.push_back(node.split + 1);
              }
            }
          } else {
            brick_near.resize(pts.size());
            for (size_t j = 0; j < pts.size(); ++j)
              brick_near[j] = static_cast<index_t>(j);
          }

          for (int iz = iz0; iz < iz1; ++iz) {
            const real qz = bmin[2] + real(iz) * step[2];
            for (int iy = iy0; iy < iy1; ++iy) {
              const real qy = bmin[1] + real(iy) * step[1];
              for (int ix = ix0; ix < ix1; ++ix) {
                const real qx = bmin[0] + real(ix) * step[0];
                const vec3 q(qx, qy, qz);
                real W0 = 0;
                mat6 H0 = mat6::Zero();
                for (index_t nid_i : brick_far) {
                  const auto &mp = sheet_bh.node_mp[static_cast<size_t>(nid_i)];
                  const real s = (q - mp.c).squaredNorm() + mp.e2;
                  const real k0 = std::pow(s, -p_half);
                  W0 += mp.Mc * k0;
                  H0 += k0 * mp.H;
                }
                for (index_t j_idx : brick_near) {
                  const size_t j = static_cast<size_t>(j_idx);
                  const real w =
                      w_seg[j] *
                      std::pow((q - pts[j]).squaredNorm() + shep_eps2[j], -p_half);
                  W0 += w;
                  H0 += w * H_sigma[j];
                }
                H0 /= std::max(W0, real(1e-30));
                const vec6 Pq = lie_point(q);
                real val = Pq.dot(H0 * Pq);
                if (ff_on) {
                  real ref_scale = knot_r_max;
                  const real exc = farfield_excess(q, nullptr, &ref_scale);
                  if (exc > real(0)) {
                    const real width = std::max(
                        (ff_r_scale_grid - real(1)) * ref_scale, real(1e-3));
                    const real t = exc / width;
                    val += ff_v_grid * knot_r_rms * slope_boost * t * t;
                  }
                }
                val += eval_floor_barrier(q);
                const size_t id =
                    static_cast<size_t>((iz * N + iy) * N + ix);
                if (accumulate)
                  out[id] += weight * val;
                else
                  out[id] = weight * val;
              }
            }
          }
        }
      }
    }
  }

  /// Evaluate analytic gradient ∇f(x) without computing Hessian terms or
  /// tangent/principal curvature frames. Matches `eval(x).grad_f`.
  vec3 eval_grad_f(const vec3 &x) const {
    if (pts.empty())
      return vec3::Zero();

    if (mode == dupin_field_mode::darboux_biharmonic && !bih_pts.empty()) {
      const int m = static_cast<int>(bih_pts.size());
      const real tau_eff =
          std::max(tension, real(0)) / std::max(knot_r_rms, real(1e-4));
      vec3 gval(bih_coeffs[m + 1], bih_coeffs[m + 2], bih_coeffs[m + 3]);

      auto accum_leaf = [&](size_t j) {
        const real cj = bih_coeffs[static_cast<Eigen::Index>(j)];
        const vec3 d = x - bih_pts[j];
        const real rho = std::sqrt(d.squaredNorm() + bih_eps2);
        real g0 = 0, g1 = 0, g2 = 0;
        detail_df::eval_screened_bih_kernel(rho, tau_eff, g0, g1, g2);
        const real a1 = g1 / rho;
        gval += (cj * a1) * d;
      };
      auto bih_can_lump = [&](index_t nid_i) -> bool {
        if (bh_eps <= real(0))
          return false;
        const size_t nid = static_cast<size_t>(nid_i);
        const real half_diag =
            real(0.5) * (bih_bh.xyz_max[nid] - bih_bh.xyz_min[nid]).norm();
        const real d2 =
            detail_df::box_dist2(x, bih_bh.xyz_min[nid], bih_bh.xyz_max[nid]);
        if (d2 <= real(4) * half_diag * half_diag)
          return false;
        const real mac_bih = std::min(bh_eps, real(0.25));
        if (half_diag * half_diag >= mac_bih * mac_bih * d2)
          return false;
        const real rho_min = std::sqrt(d2 + bih_eps2);
        const real rem_est = real(0.25) * bih_bh.c_abs_sum[nid] *
                             (half_diag * half_diag * half_diag) /
                             (rho_min * rho_min);
        const real tol =
            std::max(bh_tol, real(1e-8)) * std::max(knot_r_rms, real(1));
        return rem_est < tol;
      };
      if (bh_eps > real(0) && !bih_bh.tree.internal_nodes_.empty()) {
        bih_bh.tree.traverse_pred(
            bih_can_lump,
            [&](index_t node_id) {
              const size_t nid = static_cast<size_t>(node_id);
              const real Mc = bih_bh.tree.mass(node_id);
              if (Mc <= real(1e-30))
                return;
              const vec3 p0 = bih_bh.p_sum[nid] / Mc;
              const real S0 = bih_bh.c_sum[nid];
              const vec3 S1 = bih_bh.cp_sum[nid] - S0 * p0;
              const real tr_d = bih_bh.cp2_sum[nid] -
                                real(2) * p0.dot(bih_bh.cp_sum[nid]) +
                                S0 * p0.squaredNorm();
              const mat3 Q_d = bih_bh.cpp_sum[nid] -
                               p0 * bih_bh.cp_sum[nid].transpose() -
                               bih_bh.cp_sum[nid] * p0.transpose() +
                               S0 * (p0 * p0.transpose());
              const vec3 r = x - p0;
              const real rho = std::sqrt(r.squaredNorm() + bih_eps2);
              if (tau_eff <= real(1e-5)) {
                const real a1 = real(1) / rho;
                const real a3 = a1 * a1 * a1;
                const real a5 = a3 * a1 * a1;
                const real rs1 = r.dot(S1);
                const vec3 Qr = Q_d * r;
                const real qr = r.dot(Qr);
                gval += -S0 * a1 * r + (a1 * S1 - a3 * rs1 * r) +
                        real(0.5) * tr_d * a3 * r +
                        (a3 * Qr - real(1.5) * a5 * qr * r);
              } else {
                real g0 = 0, g1 = 0, g2 = 0;
                detail_df::eval_screened_bih_kernel(rho, tau_eff, g0, g1, g2);
                const real a1 = g1 / rho;
                const real a2 = (g2 - a1) / (rho * rho);
                const vec3 grad_k = a1 * r;
                const mat3 hess_k =
                    a1 * mat3::Identity() + a2 * (r * r.transpose());
                gval += S0 * grad_k - hess_k * S1;
              }
            },
            [&](index_t /*leaf_id*/, index_t j_idx) {
              accum_leaf(static_cast<size_t>(j_idx));
            });
      } else {
        for (int j = 0; j < m; ++j)
          accum_leaf(static_cast<size_t>(j));
      }
      eval_floor_barrier(x, &gval, nullptr);
      return gval;
    }

    const real p_half = real(0.5) * shepard_p;
    real W0 = 0;
    vec3 W1 = vec3::Zero();
    mat6 A0 = mat6::Zero();
    std::array<mat6, 3> A1{mat6::Zero(), mat6::Zero(), mat6::Zero()};

    auto accum_sheet = [&](const vec3 &c, real mass_c, real eps2_c,
                           const mat6 &H_mass) {
      const vec3 d = x - c;
      const real s = d.squaredNorm() + eps2_c;
      const real inv_s = real(1) / s;
      const real k0 = std::pow(s, -p_half);
      const real w = mass_c * k0;
      const vec3 gk0 = (-shepard_p * k0 * inv_s) * d;
      const vec3 gw = mass_c * gk0;
      W0 += w;
      W1 += gw;
      A0 += k0 * H_mass;
      for (int a = 0; a < 3; ++a)
        A1[a] += gk0[a] * H_mass;
    };

    if (bh_eps > real(0) && !sheet_bh.tree.internal_nodes_.empty()) {
      sheet_bh.tree.traverse(
          x, bh_eps,
          [&](index_t node_id) {
            const size_t nid = static_cast<size_t>(node_id);
            const real Mc = sheet_bh.tree.mass(node_id);
            if (Mc <= real(1e-30))
              return;
            accum_sheet(sheet_bh.m_sum[nid] / Mc, Mc,
                        sheet_bh.eps2_sum[nid] / Mc, sheet_bh.H_sum[nid]);
          },
          [&](index_t /*leaf_id*/, index_t j_idx) {
            const size_t j = static_cast<size_t>(j_idx);
            accum_sheet(pts[j], w_seg[j], shep_eps2[j], w_seg[j] * H_sigma[j]);
          });
    } else {
      for (size_t j = 0; j < pts.size(); ++j)
        accum_sheet(pts[j], w_seg[j], shep_eps2[j], w_seg[j] * H_sigma[j]);
    }
    const real inv_W = real(1) / std::max(W0, real(1e-30));
    const mat6 H0 = A0 * inv_W;
    std::array<mat6, 3> H1;
    for (int a = 0; a < 3; ++a)
      H1[a] = (A1[a] - H0 * W1[a]) * inv_W;

    const vec6 P = lie_point(x);
    vec3 gval = vec3::Zero();
    for (int a = 0; a < 3; ++a) {
      gval[a] =
          real(2) * detail_df::dP_da(x, a).dot(H0 * P) + P.dot(H1[a] * P);
    }
    if (farfield_active()) {
      vec3 ur = far_e3;
      real ref_scale = knot_r_max;
      const real exc = farfield_excess(x, &ur, &ref_scale);
      if (exc > real(0)) {
        const real width = std::max(
            (effective_farfield_r_scale() - real(1)) * ref_scale, real(1e-3));
        const real slope_boost =
            real(1) + real(0.5) * std::max(effective_farfield_slope(), real(0));
        const real coeff =
            effective_farfield_v() * knot_r_rms * slope_boost / (width * width);
        gval += (real(2) * coeff * exc) * ur;
      }
    }
    eval_floor_barrier(x, &gval, nullptr);
    return gval;
  }

  /// Evaluate analytic gradient ∇f at an arbitrary list of query points in
  /// parallel (e.g., extracted Marching Cubes surface vertices).
  void eval_grad_points(const std::vector<vec3> &query_pts,
                        std::vector<vec3> &out_grads,
                        bool accumulate = false,
                        real weight = real(1)) const {
    const size_t n = query_pts.size();
    if (!accumulate)
      out_grads.assign(n, vec3::Zero());
    else if (out_grads.size() != n)
      out_grads.resize(n, vec3::Zero());
    if (pts.empty() || n == 0)
      return;

#pragma omp parallel for schedule(static)
    for (int i = 0; i < static_cast<int>(n); ++i) {
      const size_t idx = static_cast<size_t>(i);
      const vec3 g = weight * eval_grad_f(query_pts[idx]);
      if (accumulate)
        out_grads[idx] += g;
      else
        out_grads[idx] = g;
    }
  }

  dupin_sample eval(const vec3 &x, const vec3 *T_hint = nullptr) const {
    dupin_sample out;
    if (pts.empty())
      return out;

    if (mode == dupin_field_mode::darboux_biharmonic && !bih_pts.empty()) {
      const int m = static_cast<int>(bih_pts.size());
      const real tau_eff =
          std::max(tension, real(0)) / std::max(knot_r_rms, real(1e-4));
      real val = bih_coeffs[m];
      vec3 gval(bih_coeffs[m + 1], bih_coeffs[m + 2], bih_coeffs[m + 3]);
      mat3 hval = mat3::Zero();
      val += gval.dot(x);
      auto accum_leaf = [&](size_t j) {
        const real cj = bih_coeffs[static_cast<Eigen::Index>(j)];
        const vec3 d = x - bih_pts[j];
        const real rho = std::sqrt(d.squaredNorm() + bih_eps2);
        real g0 = 0, g1 = 0, g2 = 0;
        detail_df::eval_screened_bih_kernel(rho, tau_eff, g0, g1, g2);
        const real inv_rho = real(1) / rho;
        const real a1 = g1 * inv_rho;
        const real a2 = (g2 - a1) * inv_rho * inv_rho;
        val += cj * g0;
        gval += (cj * a1) * d;
        for (int a = 0; a < 3; ++a) {
          for (int b_i = a; b_i < 3; ++b_i) {
            const real d2 =
                cj * ((a == b_i ? a1 : real(0)) + a2 * d[a] * d[b_i]);
            hval(a, b_i) += d2;
            if (b_i != a)
              hval(b_i, a) += d2;
          }
        }
      };
      auto bih_can_lump = [&](index_t nid_i) -> bool {
        if (bh_eps <= real(0))
          return false;
        const size_t nid = static_cast<size_t>(nid_i);
        const real half_diag =
            real(0.5) * (bih_bh.xyz_max[nid] - bih_bh.xyz_min[nid]).norm();
        const real d2 =
            detail_df::box_dist2(x, bih_bh.xyz_min[nid], bih_bh.xyz_max[nid]);
        if (d2 <= real(4) * half_diag * half_diag)
          return false;
        const real mac_bih = std::min(bh_eps, real(0.25));
        if (half_diag * half_diag >= mac_bih * mac_bih * d2)
          return false;
        const real rho_min = std::sqrt(d2 + bih_eps2);
        const real rem_est = real(0.25) * bih_bh.c_abs_sum[nid] *
                             (half_diag * half_diag * half_diag) /
                             (rho_min * rho_min);
        const real tol =
            std::max(bh_tol, real(1e-8)) * std::max(knot_r_rms, real(1));
        return rem_est < tol;
      };
      if (bh_eps > real(0) && !bih_bh.tree.internal_nodes_.empty()) {
        bih_bh.tree.traverse_pred(
            bih_can_lump,
            [&](index_t node_id) {
              const size_t nid = static_cast<size_t>(node_id);
              const real Mc = bih_bh.tree.mass(node_id);
              if (Mc <= real(1e-30))
                return;
              const vec3 p0 = bih_bh.p_sum[nid] / Mc;
              const real S0 = bih_bh.c_sum[nid];
              const vec3 S1 = bih_bh.cp_sum[nid] - S0 * p0;
              const real tr_d = bih_bh.cp2_sum[nid] -
                                real(2) * p0.dot(bih_bh.cp_sum[nid]) +
                                S0 * p0.squaredNorm();
              const mat3 Q_d = bih_bh.cpp_sum[nid] -
                               p0 * bih_bh.cp_sum[nid].transpose() -
                               bih_bh.cp_sum[nid] * p0.transpose() +
                               S0 * (p0 * p0.transpose());
              const vec3 r = x - p0;
              const real rho = std::sqrt(r.squaredNorm() + bih_eps2);
              if (tau_eff <= real(1e-5)) {
                const real a1 = real(1) / rho;
                const real a3 = a1 * a1 * a1;
                const real a5 = a3 * a1 * a1;
                const real a7 = a5 * a1 * a1;
                const real rs1 = r.dot(S1);
                const vec3 Qr = Q_d * r;
                const real qr = r.dot(Qr);
                const mat3 rr = r * r.transpose();
                const mat3 I3 = mat3::Identity();

                val += -S0 * rho + a1 * rs1 - real(0.5) * a1 * tr_d +
                       real(0.5) * a3 * qr;
                gval += -S0 * a1 * r + (a1 * S1 - a3 * rs1 * r) +
                        real(0.5) * tr_d * a3 * r +
                        (a3 * Qr - real(1.5) * a5 * qr * r);
                hval += -S0 * (a1 * I3 - a3 * rr) -
                        a3 * (S1 * r.transpose() + r * S1.transpose() +
                              rs1 * I3) +
                        real(3) * a5 * rs1 * rr +
                        real(0.5) * tr_d * (a3 * I3 - real(3) * a5 * rr) +
                        a3 * Q_d -
                        real(3) * a5 * (Qr * r.transpose() + r * Qr.transpose() +
                                        real(0.5) * qr * I3) +
                        real(7.5) * a7 * qr * rr;
              } else {
                // Screened Willmore+tension cluster monopole+dipole grad/hess
                real g0 = 0, g1 = 0, g2 = 0;
                detail_df::eval_screened_bih_kernel(rho, tau_eff, g0, g1, g2);
                const real a1 = g1 / rho;
                const real a2 = (g2 - a1) / (rho * rho);
                const vec3 grad_k = a1 * r;
                const mat3 hess_k = a1 * mat3::Identity() + a2 * (r * r.transpose());
                const real h = real(1e-4) * rho;
                val += S0 * g0 - grad_k.dot(S1) +
                       real(0.5) * (a1 * tr_d + a2 * r.dot(Q_d * r));
                gval += S0 * grad_k - hess_k * S1;
                hval += S0 * hess_k;
                (void)h;
              }
            },
            [&](index_t /*leaf_id*/, index_t j_idx) {
              accum_leaf(static_cast<size_t>(j_idx));
            });
      } else {
        for (int j = 0; j < m; ++j)
          accum_leaf(static_cast<size_t>(j));
      }
      out.f = val + eval_floor_barrier(x, &gval, &hval);
      out.grad_f = gval;
      out.hess_f = hval;
      finalize_frame(out, T_hint);
      return out;
    }

    const real p_half = real(0.5) * shepard_p;
    real W0 = 0;
    vec3 W1 = vec3::Zero();
    mat3 W2 = mat3::Zero();
    mat6 A0 = mat6::Zero();
    std::array<mat6, 3> A1{mat6::Zero(), mat6::Zero(), mat6::Zero()};
    std::array<std::array<mat6, 3>, 3> A2;
    for (int a = 0; a < 3; ++a)
      for (int b_i = 0; b_i < 3; ++b_i)
        A2[a][b_i] = mat6::Zero();

    auto accum_sheet = [&](const vec3 &c, real mass_c, real eps2_c,
                           const mat6 &H_mass) {
      const vec3 d = x - c;
      const real s = d.squaredNorm() + eps2_c;
      const real inv_s = real(1) / s;
      const real k0 = std::pow(s, -p_half);
      const real w = mass_c * k0;
      const vec3 gk0 = (-shepard_p * k0 * inv_s) * d;
      const vec3 gw = mass_c * gk0;
      W0 += w;
      W1 += gw;
      A0 += k0 * H_mass;
      for (int a = 0; a < 3; ++a) {
        A1[a] += gk0[a] * H_mass;
        for (int b_i = a; b_i < 3; ++b_i) {
          const real hk0 =
              shepard_p * k0 * inv_s *
              ((shepard_p + real(2)) * d[a] * d[b_i] * inv_s -
               (a == b_i ? real(1) : real(0)));
          W2(a, b_i) += mass_c * hk0;
          A2[a][b_i] += hk0 * H_mass;
          if (b_i != a) {
            W2(b_i, a) += mass_c * hk0;
            A2[b_i][a] += hk0 * H_mass;
          }
        }
      }
    };

    if (bh_eps > real(0) && !sheet_bh.tree.internal_nodes_.empty()) {
      sheet_bh.tree.traverse(
          x, bh_eps,
          [&](index_t node_id) {
            const size_t nid = static_cast<size_t>(node_id);
            const real Mc = sheet_bh.tree.mass(node_id);
            if (Mc <= real(1e-30))
              return;
            accum_sheet(sheet_bh.m_sum[nid] / Mc, Mc,
                        sheet_bh.eps2_sum[nid] / Mc, sheet_bh.H_sum[nid]);
          },
          [&](index_t /*leaf_id*/, index_t j_idx) {
            const size_t j = static_cast<size_t>(j_idx);
            accum_sheet(pts[j], w_seg[j], shep_eps2[j], w_seg[j] * H_sigma[j]);
          });
    } else {
      for (size_t j = 0; j < pts.size(); ++j)
        accum_sheet(pts[j], w_seg[j], shep_eps2[j], w_seg[j] * H_sigma[j]);
    }
    const real inv_W = real(1) / std::max(W0, real(1e-30));
    const mat6 H0 = A0 * inv_W;
    std::array<mat6, 3> H1;
    for (int a = 0; a < 3; ++a)
      H1[a] = (A1[a] - H0 * W1[a]) * inv_W;
    std::array<std::array<mat6, 3>, 3> H2;
    for (int a = 0; a < 3; ++a) {
      for (int b_i = a; b_i < 3; ++b_i) {
        const mat6 d2 =
            (A2[a][b_i] - H1[a] * W1[b_i] - H1[b_i] * W1[a] - H0 * W2(a, b_i)) *
            inv_W;
        H2[a][b_i] = d2;
        H2[b_i][a] = d2;
      }
    }

    const vec6 P = lie_point(x);
    std::array<vec6, 3> P1{detail_df::dP_da(x, 0), detail_df::dP_da(x, 1),
                           detail_df::dP_da(x, 2)};
    out.f = P.dot(H0 * P);
    for (int a = 0; a < 3; ++a) {
      out.grad_f[a] = real(2) * P1[a].dot(H0 * P) + P.dot(H1[a] * P);
      for (int b_i = a; b_i < 3; ++b_i) {
        const real h = real(2) * detail_df::ddP_dab(a, b_i).dot(H0 * P) +
                       real(2) * P1[a].dot(H0 * P1[b_i]) +
                       real(2) * P1[a].dot(H1[b_i] * P) +
                       real(2) * P1[b_i].dot(H1[a] * P) +
                       P.dot(H2[a][b_i] * P);
        out.hess_f(a, b_i) = h;
        out.hess_f(b_i, a) = h;
      }
    }
    if (farfield_active()) {
      vec3 ur = far_e3;
      real ref_scale = knot_r_max;
      const real exc = farfield_excess(x, &ur, &ref_scale);
      if (exc > real(0)) {
        const real width = std::max(
            (effective_farfield_r_scale() - real(1)) * ref_scale, real(1e-3));
        const real slope_boost =
            real(1) + real(0.5) * std::max(effective_farfield_slope(), real(0));
        const real coeff =
            effective_farfield_v() * knot_r_rms * slope_boost / (width * width);
        out.f += coeff * exc * exc;
        out.grad_f += (real(2) * coeff * exc) * ur;
        out.hess_f += (real(2) * coeff) * (ur * ur.transpose());
      }
    }
    out.f += eval_floor_barrier(x, &out.grad_f, &out.hess_f);
    finalize_frame(out, T_hint);
    return out;
  }

  static void finalize_frame(dupin_sample &out, const vec3 *T_hint,
                             real gn_floor = real(1e-3),
                             real kappa_max = real(5.0)) {
    const real gn = out.grad_f.norm();
    out.normal = (gn > real(1e-12)) ? vec3(-out.grad_f / gn) : vec3::UnitZ();
    vec3 Ti = T_hint ? vec3(*T_hint - T_hint->dot(out.normal) * out.normal)
                     : vec3(vec3::UnitX());
    if (Ti.norm() < real(1e-8)) {
      vec3 ref = std::abs(out.normal[2]) < real(0.9) ? vec3(0, 0, 1)
                                                     : vec3(1, 0, 0);
      Ti = ref - ref.dot(out.normal) * out.normal;
    }
    out.tangent = Ti.normalized();
    out.bitangent = out.tangent.cross(out.normal).normalized();

    if (gn > real(1e-12)) {
      Eigen::Matrix<real, 3, 2> E;
      E.col(0) = out.tangent;
      E.col(1) = out.bitangent;
      const real denom = std::max(gn, gn_floor);
      const real fade = std::min(gn / std::max(gn_floor, real(1e-12)), real(1));
      mat2 S = (fade / denom) * (E.transpose() * out.hess_f * E);
      S = real(0.5) * (S + S.transpose());
      if (kappa_max > real(0)) {
        Eigen::SelfAdjointEigenSolver<mat2> es(S);
        if (es.info() == Eigen::Success) {
          vec2 ev = es.eigenvalues().cwiseMax(-kappa_max).cwiseMin(kappa_max);
          S = es.eigenvectors() * ev.asDiagonal() * es.eigenvectors().transpose();
        }
      }
      out.S = S;
    }
  }

  /// Evaluate Envelope-Theorem surface restoring energy/gradient
  ///   E_surf = (surf_w / 2) Σ (w_i / r_rms²) f*(x_i)²,  ∇E_surf = (surf_w w_i / r_rms²) f*(x_i) ∇f*(x_i)
  /// plus tangential Willmore curvature gradient curv_w w_i ∇_(T,B)(r_rms² (H² - K)) on {f* = 0}
  /// and conservative normal Willmore inflation E_inf = -inflate_w Σ w_i p_i f*(x_i).
  dupin_willmore_grad eval_willmore_gradient(
      const std::vector<vec3> &x, real surf_w, real curv_w,
      const std::vector<vec3> *T_hints = nullptr,
      real inflate_w = real(0)) const {
    dupin_willmore_grad res;
    const size_t n = x.size();
    if (n == 0 || pts.empty() ||
        (!(surf_w > real(0)) && !(curv_w > real(0)) &&
         !(inflate_w > real(0))))
      return res;

    res.grad_surf.assign(n, vec3::Zero());
    res.grad_flow.assign(n, vec3::Zero());
    res.grad_inflate.assign(n, vec3::Zero());
    const real r_rms = std::max(knot_r_rms, real(1e-4));
    const real inv_r2 = real(1) / (r_rms * r_rms);

    real avg_w = 0;
    for (real wv : w_seg)
      avg_w += wv;
    avg_w = (w_seg.empty()) ? (real(0.02) * r_rms)
                            : (avg_w / static_cast<real>(w_seg.size()));
    const real h_fd = std::clamp(real(0.015) * r_rms, real(0.25) * avg_w,
                                 real(0.05) * r_rms);
    const real inv_2h = real(1) / (real(2) * std::max(h_fd, real(1e-6)));

    real e_surf = 0;
    real e_inflate = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) reduction(+ : e_surf, e_inflate) if (n > 64)
#endif
    for (int ii = 0; ii < static_cast<int>(n); ++ii) {
      const size_t i = static_cast<size_t>(ii);
      const vec3 *Th =
          (T_hints && i < T_hints->size()) ? &(*T_hints)[i]
                                           : (i < T.size() ? &T[i] : nullptr);
      const real wi = (i < w_seg.size()) ? w_seg[i] : avg_w;
      const dupin_sample s0 = eval(x[i], Th);
      if (surf_w > real(0)) {
        const real c = surf_w * wi * inv_r2;
        e_surf += real(0.5) * c * s0.f * s0.f;
        res.grad_surf[i] = (c * s0.f) * s0.grad_f;
      }
      if (inflate_w > real(0) && i < willmore_p.size() &&
          willmore_p[i] != real(0)) {
        const real ci = inflate_w * wi * willmore_p[i];
        e_inflate -= ci * s0.f;
        res.grad_inflate[i] = (-ci) * s0.grad_f;
      }
      if (curv_w > real(0) && s0.grad_f.norm() > real(1e-4)) {
        const real gn0 = s0.grad_f.norm();
        auto w_at_off = [&](const vec3 &dir, real sgn, bool &ok_out) -> real {
          const dupin_sample sq = eval(x[i] + (sgn * h_fd) * dir, Th);
          const real gnq = sq.grad_f.norm();
          if (gnq <= real(0.25) * gn0 ||
              sq.grad_f.dot(s0.grad_f) <= real(0.35) * gn0 * gnq) {
            ok_out = false;
            return real(0);
          }
          ok_out = true;
          const real H = real(0.5) * (sq.S(0, 0) + sq.S(1, 1));
          const real K = sq.S(0, 0) * sq.S(1, 1) - sq.S(0, 1) * sq.S(0, 1);
          const real w_raw = r_rms * r_rms * std::max(real(0), H * H - K);
          return w_raw / (real(1) + real(0.05) * w_raw);
        };
        const real w0 = [&]() {
          const real H = real(0.5) * (s0.S(0, 0) + s0.S(1, 1));
          const real K = s0.S(0, 0) * s0.S(1, 1) - s0.S(0, 1) * s0.S(0, 1);
          const real w_raw = r_rms * r_rms * std::max(real(0), H * H - K);
          return w_raw / (real(1) + real(0.05) * w_raw);
        }();
        auto diff_axis = [&](const vec3 &dir) -> real {
          bool ok_p = false, ok_m = false;
          const real wp = w_at_off(dir, real(1), ok_p);
          const real wm = w_at_off(dir, real(-1), ok_m);
          if (ok_p && ok_m)
            return (wp - wm) * inv_2h;
          if (ok_p)
            return (wp - w0) / std::max(h_fd, real(1e-6));
          if (ok_m)
            return (w0 - wm) / std::max(h_fd, real(1e-6));
          return real(0);
        };
        const real dT = diff_axis(s0.tangent);
        const real dB = diff_axis(s0.bitangent);
        res.grad_flow[i] = (curv_w * wi) * (dT * s0.tangent + dB * s0.bitangent);
      }
    }
    res.surf_energy = e_surf;
    res.inflate_energy = e_inflate;
    return res;
  }
};

} // namespace albers
} // namespace gaudi

#endif // GAUDI_ALBERS_DUPIN_FIELD_HPP
