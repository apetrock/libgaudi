#ifndef GAUDI_ALBERS_CONFORMAL_SEIFERT_ENERGY_HPP
#define GAUDI_ALBERS_CONFORMAL_SEIFERT_ENERGY_HPP

/// Conformal SO(4,2) dipole energy (K_T + λ K_n + w_tp K_TP + E_len) paired
/// with a two-step Biot-Savart Seifert local 2D level-set manifold solver.
///
/// Prototype & verification: `scripts/sympy/conformal_seifert_knot.py`
/// (TODO #30). All operations are O(N log N) via `lie_sphere_tree` Barnes-Hut
/// (Step 1) and O(N) via a cyclic 2x2-block pentadiagonal solver on the
/// immersed 2D Seifert level-set manifolds M_i (Step 2) — zero dense N×N
/// matrices, zero multigrid, zero FFT.

#include "gaudi/albers/curve_components.hpp"
#include "gaudi/albers/lie_dupin.hpp"
#include "gaudi/albers/lie_sphere.hpp"
#include "gaudi/albers/lie_sphere_tree.hpp"
#include "gaudi/albers/position_bvh.hpp"
#include "gaudi/common.h"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace gaudi {
namespace albers {

enum class conformal_seifert_solver_mode {
  coupled = 0, ///< O(N) cyclic 2x2-block pentadiagonal on immersed 2D manifolds
  local = 1,   ///< per-vertex 2x2 projection on M_i (zero global solve)
};

enum class conformal_seifert_frame_mode {
  carried = 0, ///< independent Bishop-carried dipole n_i ∈ T_i⊥ relaxed by -∇_n E_n
  seifert = 1, ///< slaved to external Biot-Savart Seifert normal n̂_i = normalize(B_ext⊥)
};

enum class conformal_seifert_manifold_basis {
  seifert = 0,           ///< tangent (T, b_Seifert), normal n_Seifert
  dual_rectifying = 1,   ///< 90° dual: tangent (T, n_Seifert), normal -b_Seifert
  geodesic_smoothed = 2, ///< smoothed curvature-normal n_geo, tangent (T, T × n_geo)
  carried_kn = 3,        ///< carried K_n-relaxed dipole as normal, tangent (T, T × n)
};

struct conformal_seifert_config {
  conformal_seifert_solver_mode solver = conformal_seifert_solver_mode::coupled;
  conformal_seifert_frame_mode frame_mode = conformal_seifert_frame_mode::carried;
  real lam_n = real(0.25);         ///< conformal dipole / twist-Willmore weight
  real w_tp = real(1.5);           ///< Curve-TP weight (shared T×r with Biot-Savart)
  real p_tp = real(3.5);           ///< Curve-TP exponent (>2 for true algebraic barrier)
  real w_len = real(25.0);         ///< scale-invariant equal-arc-length regularizer
  real eps = real(1e-3);           ///< core softening in K_T, K_n, K_TP
  real core_a = real(0.08);        ///< Biot-Savart core radius
  int skip_adjacent = 1;           ///< adjacent edge skip in pair sums
  real bh_eps = real(0.35);        ///< lie_sphere_tree MAC (<=0 => exact dense O(N^2))
  bool use_curvature = true;       ///< 2nd-order Weingarten manifold retraction ½ ξᵀ S ξ n̂
  real b_floor = real(1e-3);       ///< Biot-Savart null-field fallback floor
  real kappa_max = real(5.0);      ///< clamp on local Seifert manifold curvature
  real mu = real(1.0);             ///< Step-2 proximal mass on (u_i, v_i)
  real alpha = real(20.0);         ///< Step-2 immersed-manifold H1 weight (at N_ref=64)
  real beta = real(8.0);           ///< Step-2 immersed-manifold H2 weight (at N_ref=64)
  real alpha_n = real(12.0);       ///< 1D cyclic smoothing on off-manifold normal update (at N_ref=64)
  bool arc_length_metric = true;   ///< assemble Step-2 metric with true arc lengths (subdivision-invariant)
  real normal_scale = real(0.35);  ///< relative step weight for off-manifold normal move
  real dipole_dt = real(0.15);     ///< carried dipole twist relaxation step
  real seifert_align = real(0.05); ///< soft alignment of carried dipole toward Seifert normal
  real max_move_frac = real(0.15); ///< clearance cap fraction of min segment distance
  real dmin_floor = real(0.04);    ///< fallback floor only if seed starts touching (dmin <= 1e-3)
  real max_step_abs = real(0.12);  ///< absolute per-step vertex displacement cap
  bool scale_pin = true;           ///< hold RMS radius constant
  int max_backtracks = 14;         ///< Armijo backtracking limit
  conformal_seifert_manifold_basis manifold_basis =
      conformal_seifert_manifold_basis::seifert; ///< Step-2 2x2 tangent-plane basis
  real geodesic_smooth_alpha = real(16.0); ///< cyclic curvature-vector smooth weight
  real shape_stiffness_w = real(0.03);     ///< adds w_s h̃ SᵀS to Step-2 2x2 diagonal blocks
  bool fit_darboux_dupin = true;           ///< replace Biot-Savart mf.S with Darboux + lie_dupin_fit 2x2 S
};

struct conformal_seifert_parts {
  real E = 0;
  real E_T = 0;
  real E_n = 0;
  real E_tp = 0;
  real E_len = 0;
  std::vector<vec3> grad_x;
  std::vector<vec3> grad_n;
};

struct conformal_seifert_manifolds {
  std::vector<vec3> T;          ///< vertex tangents (in M_i)
  std::vector<vec3> b;          ///< Seifert conormals T × n̂ (in M_i)
  std::vector<vec3> n;          ///< Seifert level-set normals n̂ = normalize(B_ext⊥)
  std::vector<mat2> S;          ///< 2nd-order Weingarten shape operators of M_i
  std::vector<vec3> B;          ///< raw external Biot-Savart field
  std::vector<real> B_perp_norm;
  std::vector<real> helicity;   ///< B_ext · T_i
  std::vector<real> edge_w;     ///< edge lengths ‖x_{i+1} - x_i‖ for arc-length Step 2
  std::vector<vec3> n_seifert;  ///< raw Biot-Savart Seifert normal (invariant to manifold_basis)
};

struct conformal_seifert_step_result {
  conformal_seifert_parts parts;
  conformal_seifert_manifolds manifolds;
  real dmin = 0;
  real tau = 0;
  bool accepted = false;
};

namespace detail_cs {

struct comp_range {
  int c0;
  int c1;
};

inline std::vector<comp_range>
components(int n, int n0, const curve_components *comps = nullptr) {
  const curve_components cc = curve_components::resolve(n, n0, comps);
  std::vector<comp_range> out;
  out.reserve(static_cast<size_t>(cc.count()));
  for (int c = 0; c < cc.count(); ++c) {
    const auto r = cc.range(c, n);
    out.push_back({r.first, r.second});
  }
  return out;
}

inline void build_next_prev(int n, int n0, std::vector<int> &nxt,
                            std::vector<int> &prv,
                            const curve_components *comps = nullptr) {
  nxt.resize(static_cast<size_t>(n));
  prv.resize(static_cast<size_t>(n));
  for (const auto &c : components(n, n0, comps)) {
    const int m = c.c1 - c.c0;
    for (int k = 0; k < m; ++k) {
      nxt[static_cast<size_t>(c.c0 + k)] = c.c0 + ((k + 1) % m);
      prv[static_cast<size_t>(c.c0 + k)] = c.c0 + ((k + m - 1) % m);
    }
  }
}

inline bool same_comp_skip(int i, int j, int n, int n0, int skip,
                           const curve_components *comps = nullptr) {
  if (i == j)
    return true;
  if (skip <= 0)
    return false;
  return curve_components::resolve(n, n0, comps).same_comp_skip(i, j, n, skip);
}

inline bool is_incident_edge(int vi, int ej, int n, int n0,
                             int skip_extra = 0,
                             const curve_components *comps = nullptr) {
  return curve_components::resolve(n, n0, comps)
      .is_incident_edge(vi, ej, n, skip_extra);
}

struct edge_geom {
  std::vector<int> nxt;
  std::vector<int> prv;
  std::vector<vec3> m;
  std::vector<real> w;
  std::vector<vec3> T;
};

inline edge_geom compute_edge_geom(const std::vector<vec3> &x, int n0,
                                   const curve_components *comps = nullptr) {
  edge_geom g;
  const int n = static_cast<int>(x.size());
  build_next_prev(n, n0, g.nxt, g.prv, comps);
  g.m.resize(static_cast<size_t>(n));
  g.w.resize(static_cast<size_t>(n));
  g.T.resize(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const size_t si = static_cast<size_t>(i);
    const size_t sn = static_cast<size_t>(g.nxt[si]);
    const vec3 e = x[sn] - x[si];
    const real len = e.norm();
    g.w[si] = len;
    g.T[si] = len > real(1e-15) ? (e / len).eval() : vec3(1, 0, 0);
    g.m[si] = real(0.5) * (x[si] + x[sn]);
  }
  return g;
}

inline std::vector<vec3> compute_vertex_tangents(const std::vector<vec3> &x,
                                                 const edge_geom &eg) {
  const size_t n = x.size();
  std::vector<vec3> vT(n);
  for (size_t i = 0; i < n; ++i) {
    const size_t p = static_cast<size_t>(eg.prv[i]);
    const vec3 v = eg.w[i] * eg.T[i] + eg.w[p] * eg.T[p];
    const real vn = v.norm();
    vT[i] = vn > real(1e-15) ? (v / vn).eval() : eg.T[i];
  }
  return vT;
}

inline vec3 minimal_rot_transport(const vec3 &t_old, const vec3 &t_new,
                                  const vec3 &v) {
  const real c = t_old.dot(t_new);
  const vec3 axis = t_old.cross(t_new);
  vec3 out;
  if (real(1) + c > real(1e-10)) {
    const vec3 ax_v = axis.cross(v);
    out = v + ax_v + axis.cross(ax_v) / (real(1) + c);
  } else {
    out = -v;
  }
  out -= out.dot(t_new) * t_new;
  const real nrm = out.norm();
  if (nrm > real(1e-15))
    return out / nrm;
  vec3 ref = std::abs(t_new[2]) < real(0.9) ? vec3(0, 0, 1) : vec3(1, 0, 0);
  ref -= ref.dot(t_new) * t_new;
  return ref.normalized();
}

inline mat3 skew_mat(const vec3 &v) {
  mat3 M;
  M << real(0), -v[2], v[1], v[2], real(0), -v[0], -v[1], v[0], real(0);
  return M;
}

inline real segment_distance(const vec3 &a0, const vec3 &a1, const vec3 &b0,
                             const vec3 &b1) {
  const vec3 u = a1 - a0;
  const vec3 v = b1 - b0;
  const vec3 w = a0 - b0;
  const real a = u.dot(u);
  const real b = u.dot(v);
  const real c = v.dot(v);
  const real d = u.dot(w);
  const real e = v.dot(w);
  const real D = a * c - b * b;
  real sN, sD = D;
  real tN, tD = D;
  constexpr real eps = real(1e-12);
  if (D < eps) {
    sN = real(0);
    sD = real(1);
    tN = e;
    tD = c;
  } else {
    sN = b * e - c * d;
    tN = a * e - b * d;
    if (sN < real(0)) {
      sN = real(0);
      tN = e;
      tD = c;
    } else if (sN > sD) {
      sN = sD;
      tN = e + b;
      tD = c;
    }
  }
  if (tN < real(0)) {
    tN = real(0);
    if (-d < real(0))
      sN = real(0);
    else if (-d > a)
      sN = sD;
    else {
      sN = -d;
      sD = a;
    }
  } else if (tN > tD) {
    tN = tD;
    if ((-d + b) < real(0))
      sN = real(0);
    else if ((-d + b) > a)
      sN = sD;
    else {
      sN = -d + b;
      sD = a;
    }
  }
  const real sc = (std::abs(sN) < eps) ? real(0) : (sN / std::max(sD, eps));
  const real tc = (std::abs(tN) < eps) ? real(0) : (tN / std::max(tD, eps));
  return (w + sc * u - tc * v).norm();
}

inline real rms_radius(const std::vector<vec3> &x) {
  if (x.empty())
    return real(1);
  vec3 c = vec3::Zero();
  for (const auto &p : x)
    c += p;
  c /= real(x.size());
  real s2 = 0;
  for (const auto &p : x)
    s2 += (p - c).squaredNorm();
  return std::sqrt(s2 / real(x.size()));
}

inline std::vector<vec3> recenter_scale(const std::vector<vec3> &x, real r0,
                                        bool pin) {
  std::vector<vec3> y = x;
  if (y.empty())
    return y;
  vec3 c = vec3::Zero();
  for (const auto &p : y)
    c += p;
  c /= real(y.size());
  real s2 = 0;
  for (auto &p : y) {
    p -= c;
    s2 += p.squaredNorm();
  }
  if (pin) {
    const real r = std::sqrt(s2 / real(y.size()));
    if (r > real(1e-12)) {
      const real sc = r0 / r;
      for (auto &p : y)
        p *= sc;
    }
  }
  return y;
}

} // namespace detail_cs

// ---------------------------------------------------------------------------
// Tree wrapper: lie_sphere_tree + pyramid moments (m_sum, T_sum, n_sum, TT_sum)
// ---------------------------------------------------------------------------

struct conformal_seifert_tree {
  position_bvh tree;
  std::vector<vec3> m_sum;
  std::vector<vec3> T_sum;
  std::vector<vec3> n_sum;
  std::vector<mat3> TT_sum;
  std::vector<int> prim_min; // min original primitive index in subtree
  std::vector<int> prim_max; // max original primitive index in subtree

  void build(const std::vector<vec3> &m, const std::vector<real> &w,
             const std::vector<vec3> &T, const std::vector<vec3> &n_edge) {
    const size_t n = m.size();
    tree.build(m, w);
    m_sum = tree.m_sum_;
    if (n <= 1) {
      T_sum.clear();
      n_sum.clear();
      TT_sum.clear();
      prim_min.clear();
      prim_max.clear();
      return;
    }
    const bool has_n = n_edge.size() == n;
    std::vector<vec3> lT(n), ln(n, vec3::Zero());
    std::vector<mat3> lTT(n);
    std::vector<int> lprim(n);
    for (size_t k = 0; k < n; ++k) {
      const size_t prim = static_cast<size_t>(tree.get_index(k));
      const real wk = w[prim];
      lT[k] = wk * T[prim];
      if (has_n)
        ln[k] = wk * n_edge[prim];
      lTT[k] = wk * (T[prim] * T[prim].transpose());
      lprim[k] = static_cast<int>(prim);
    }
    T_sum = build_radix_pyramid(
        lT, tree.internal_nodes_, tree.leaf_nodes_,
        [](const vec3 &a, const vec3 &b) -> vec3 { return a + b; },
        vec3::Zero());
    n_sum = build_radix_pyramid(
        ln, tree.internal_nodes_, tree.leaf_nodes_,
        [](const vec3 &a, const vec3 &b) -> vec3 { return a + b; },
        vec3::Zero());
    TT_sum = build_radix_pyramid(
        lTT, tree.internal_nodes_, tree.leaf_nodes_,
        [](const mat3 &a, const mat3 &b) -> mat3 { return a + b; },
        mat3::Zero());
    prim_min = build_radix_pyramid(
        lprim, tree.internal_nodes_, tree.leaf_nodes_,
        [](int a, int b) -> int { return std::min(a, b); },
        std::numeric_limits<int>::max());
    prim_max = build_radix_pyramid(
        lprim, tree.internal_nodes_, tree.leaf_nodes_,
        [](int a, int b) -> int { return std::max(a, b); },
        std::numeric_limits<int>::min());
  }

  /// Subdivision-safe position-space BH traversal: refuses to lump any internal
  /// node whose `[prim_min, prim_max]` overlaps a forbidden/adjacent primitive
  /// (critical when adaptive splits place short edges next to long edges).
  template <class CanLump, class OnFar, class OnLeaf>
  void traverse_safe(const vec3 &query_x, real bh_eps, CanLump &&can_lump,
                     OnFar &&on_far, OnLeaf &&on_leaf) const {
    tree.traverse_safe(query_x, bh_eps, std::forward<CanLump>(can_lump),
                       std::forward<OnFar>(on_far),
                       std::forward<OnLeaf>(on_leaf));
  }
};

// ---------------------------------------------------------------------------
// Public Helpers: Bishop framing, min segment distance, Gauss writhe/linking
// ---------------------------------------------------------------------------

inline std::vector<vec3>
conformal_seifert_init_edge_normals_bishop(
    const std::vector<vec3> &x, int n0 = 0,
    const curve_components *comps = nullptr) {
  const int n = static_cast<int>(x.size());
  const auto eg = detail_cs::compute_edge_geom(x, n0, comps);
  std::vector<vec3> out(static_cast<size_t>(n), vec3(0, 0, 1));
  for (const auto &c : detail_cs::components(n, n0, comps)) {
    const int m = c.c1 - c.c0;
    if (m <= 0)
      continue;
    const vec3 &T0 = eg.T[static_cast<size_t>(c.c0)];
    vec3 ref = std::abs(T0[2]) < real(0.9) ? vec3(0, 0, 1) : vec3(1, 0, 0);
    vec3 u = ref - ref.dot(T0) * T0;
    u.normalize();
    std::vector<vec3> U(static_cast<size_t>(m));
    U[0] = u;
    for (int k = 0; k < m - 1; ++k) {
      U[static_cast<size_t>(k + 1)] = detail_cs::minimal_rot_transport(
          eg.T[static_cast<size_t>(c.c0 + k)],
          eg.T[static_cast<size_t>(c.c0 + k + 1)], U[static_cast<size_t>(k)]);
    }
    const vec3 u_end = detail_cs::minimal_rot_transport(
        eg.T[static_cast<size_t>(c.c0 + m - 1)], T0,
        U[static_cast<size_t>(m - 1)]);
    const vec3 b0 = T0.cross(U[0]);
    const real hol = std::atan2(u_end.dot(b0), u_end.dot(U[0]));
    for (int k = 0; k < m; ++k) {
      const real ang = -hol * (real(k) / real(m));
      const vec3 &Tk = eg.T[static_cast<size_t>(c.c0 + k)];
      const vec3 &Uk = U[static_cast<size_t>(k)];
      const vec3 bk = Tk.cross(Uk);
      vec3 nu = std::cos(ang) * Uk + std::sin(ang) * bk;
      nu -= nu.dot(Tk) * Tk;
      out[static_cast<size_t>(c.c0 + k)] = nu.normalized();
    }
  }
  return out;
}

inline std::vector<vec3>
conformal_seifert_vertex_to_edge_normals(
    const std::vector<vec3> &n_vert, const std::vector<vec3> &x, int n0 = 0,
    const curve_components *comps = nullptr) {
  const auto eg = detail_cs::compute_edge_geom(x, n0, comps);
  const size_t n = x.size();
  std::vector<vec3> out(n);
  for (size_t i = 0; i < n; ++i) {
    const size_t ni = static_cast<size_t>(eg.nxt[i]);
    vec3 avg = n_vert[i] + n_vert[ni];
    avg -= avg.dot(eg.T[i]) * eg.T[i];
    real nrm = avg.norm();
    if (nrm < real(1e-8)) {
      avg = n_vert[i] - n_vert[i].dot(eg.T[i]) * eg.T[i];
      nrm = avg.norm();
    }
    if (nrm < real(1e-12)) {
      vec3 ref = std::abs(eg.T[i][2]) < real(0.9) ? vec3(0, 0, 1) : vec3(1, 0, 0);
      avg = ref - ref.dot(eg.T[i]) * eg.T[i];
      nrm = avg.norm();
    }
    out[i] = avg / std::max(nrm, real(1e-15));
  }
  return out;
}

inline real conformal_seifert_min_seg_distance(
    const std::vector<vec3> &x, int n0 = 0, int skip = 2,
    const curve_components *comps = nullptr) {
  const int n = static_cast<int>(x.size());
  std::vector<int> nxt, prv;
  detail_cs::build_next_prev(n, n0, nxt, prv, comps);
  real best = std::numeric_limits<real>::infinity();
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      if (detail_cs::same_comp_skip(i, j, n, n0, skip - 1, comps))
        continue;
      const real d = detail_cs::segment_distance(
          x[static_cast<size_t>(i)], x[static_cast<size_t>(nxt[static_cast<size_t>(i)])],
          x[static_cast<size_t>(j)], x[static_cast<size_t>(nxt[static_cast<size_t>(j)])]);
      if (d < best)
        best = d;
    }
  }
  return std::isfinite(best) ? best : real(0);
}

inline real conformal_seifert_writhe(const std::vector<vec3> &x) {
  const int n = static_cast<int>(x.size());
  if (n < 4)
    return real(0);
  const auto eg = detail_cs::compute_edge_geom(x, 0);
  real sum = 0;
  for (int i = 0; i < n; ++i) {
    const size_t si = static_cast<size_t>(i);
    const vec3 ei = eg.w[si] * eg.T[si];
    for (int j = i + 1; j < n; ++j) {
      if (detail_cs::same_comp_skip(i, j, n, 0, 1))
        continue;
      const size_t sj = static_cast<size_t>(j);
      const vec3 ej = eg.w[sj] * eg.T[sj];
      const vec3 r = eg.m[si] - eg.m[sj];
      const real rn = r.norm();
      if (rn < real(1e-12))
        continue;
      sum += real(2) * ei.cross(ej).dot(r) / (rn * rn * rn);
    }
  }
  return sum / (real(4) * real(M_PI));
}

// ---------------------------------------------------------------------------
// Conformal Energy & Analytic Gradients (Dense + lie_sphere_tree BH)
// ---------------------------------------------------------------------------

inline conformal_seifert_parts conformal_seifert_energy_and_grad(
    const std::vector<vec3> &x, const std::vector<vec3> &n_edge,
    const conformal_seifert_config &cfg, int n0 = 0, bool compute_grad = true,
    const conformal_seifert_tree *cached_tree = nullptr,
    const curve_components *comps = nullptr) {
  conformal_seifert_parts out;
  const int n = static_cast<int>(x.size());
  if (n < 3)
    return out;

  const auto eg = detail_cs::compute_edge_geom(x, n0, comps);
  const bool has_n =
      (cfg.lam_n != real(0)) && (static_cast<int>(n_edge.size()) == n);
  const real eps2 = cfg.eps * cfg.eps;

  std::vector<vec3> g_m, g_T, g_n;
  std::vector<real> g_w;
  if (compute_grad) {
    g_m.assign(static_cast<size_t>(n), vec3::Zero());
    g_T.assign(static_cast<size_t>(n), vec3::Zero());
    g_n.assign(static_cast<size_t>(n), vec3::Zero());
    g_w.assign(static_cast<size_t>(n), real(0));
  }

  // Scale-invariant equal-arc-length regularizer E_len = w_len Σ (ℓ_i/ℓ̄ - 1)²
  if (cfg.w_len != real(0)) {
    for (const auto &c : detail_cs::components(n, n0, comps)) {
      const int mc = c.c1 - c.c0;
      if (mc <= 0)
        continue;
      real wsum = 0;
      for (int k = c.c0; k < c.c1; ++k)
        wsum += eg.w[static_cast<size_t>(k)];
      const real wbar = std::max(wsum / real(mc), real(1e-15));
      real mean_r_ratio = 0;
      for (int k = c.c0; k < c.c1; ++k) {
        const real ratio = eg.w[static_cast<size_t>(k)] / wbar;
        const real rc = ratio - real(1);
        out.E_len += cfg.w_len * rc * rc;
        mean_r_ratio += rc * ratio;
      }
      mean_r_ratio /= real(mc);
      if (compute_grad) {
        const real scale = (real(2) * cfg.w_len) / wbar;
        for (int k = c.c0; k < c.c1; ++k) {
          const real rc = eg.w[static_cast<size_t>(k)] / wbar - real(1);
          g_w[static_cast<size_t>(k)] += scale * (rc - mean_r_ratio);
        }
      }
    }
  }

  const bool use_bh = cfg.bh_eps > real(0) && n > 16;
  conformal_seifert_tree local_tree;
  const conformal_seifert_tree *tree_ptr = cached_tree;
  if (use_bh && tree_ptr == nullptr) {
    local_tree.build(eg.m, eg.w, eg.T, n_edge);
    tree_ptr = &local_tree;
  }

  if (!use_bh) {
    // Exact dense O(N^2) oracle
    for (int i = 0; i < n; ++i) {
      const size_t si = static_cast<size_t>(i);
      const vec3 &mi = eg.m[si];
      const vec3 &Ti = eg.T[si];
      const real wi = eg.w[si];
      for (int j = 0; j < n; ++j) {
        if (detail_cs::same_comp_skip(i, j, n, n0, cfg.skip_adjacent, comps))
          continue;
        const size_t sj = static_cast<size_t>(j);
        const vec3 &mj = eg.m[sj];
        const vec3 &Tj = eg.T[sj];
        const real wj = eg.w[sj];
        const real W = wi * wj;

        const vec3 r = mi - mj;
        const real r2 = r.squaredNorm();
        const real s = r2 + eps2;
        const real inv_s = real(1) / s;
        const real inv_s2 = inv_s * inv_s;

        // K_T = (1 + T_i·T_j)/s - 2 (T_i·r)(T_j·r)/s²
        const real a = Ti.dot(r);
        const real b = Tj.dot(r);
        const real c = Ti.dot(Tj);
        const real KT = (real(1) + c) * inv_s - real(2) * a * b * inv_s2;
        out.E_T += W * KT;

        real Kn = 0;
        if (has_n) {
          const vec3 &ni = n_edge[si];
          const vec3 &nj = n_edge[sj];
          const real an = ni.dot(r);
          const real bn = nj.dot(r);
          const real cn = ni.dot(nj);
          Kn = (real(1) - cn) * inv_s + real(2) * an * bn * inv_s2;
          out.E_n += W * Kn;
        }

        real Ktp = 0;
        real u2 = 0;
        if (cfg.w_tp != real(0)) {
          u2 = std::max(r2 - b * b, real(0));
          if (cfg.p_tp == real(2)) {
            Ktp = u2 * inv_s2;
          } else {
            Ktp = std::pow(u2 + real(1e-30), real(0.5) * cfg.p_tp) *
                  std::pow(inv_s, cfg.p_tp);
          }
          out.E_tp += W * Ktp;
        }

        if (compute_grad) {
          const real Ktot = KT + cfg.lam_n * Kn + cfg.w_tp * Ktp;
          g_w[si] += wj * Ktot;
          g_w[sj] += wi * Ktot;

          // ∂E_T/∂r_ij
          vec3 dE_dr =
              (real(2) * W * inv_s2 * (real(4) * a * b * inv_s - (real(1) + c))) *
                  r -
              (real(2) * W * inv_s2 * b) * Ti -
              (real(2) * W * inv_s2 * a) * Tj;
          g_T[si] += real(2) * W * (inv_s * Tj - real(2) * b * inv_s2 * r);

          if (has_n) {
            const vec3 &ni = n_edge[si];
            const vec3 &nj = n_edge[sj];
            const real an = ni.dot(r);
            const real bn = nj.dot(r);
            const real cn = ni.dot(nj);
            const real Wn = cfg.lam_n * W;
            dE_dr += (real(2) * Wn * inv_s2 *
                      (-(real(1) - cn) - real(4) * an * bn * inv_s)) *
                         r +
                     (real(2) * Wn * inv_s2 * bn) * ni +
                     (real(2) * Wn * inv_s2 * an) * nj;
            g_n[si] += real(2) * Wn * (-inv_s * nj + real(2) * bn * inv_s2 * r);
          }

          if (cfg.w_tp != real(0)) {
            const real Wtp = cfg.w_tp * W;
            if (cfg.p_tp == real(2)) {
              dE_dr += (real(2) * Wtp * inv_s2 -
                        real(4) * Wtp * u2 * inv_s2 * inv_s) *
                           r -
                       (real(2) * Wtp * inv_s2 * b) * Tj;
              g_T[sj] += (-real(2) * Wtp * inv_s2 * b) * r;
            } else {
              const real up_m2 =
                  std::pow(u2 + real(1e-30), real(0.5) * cfg.p_tp - real(1));
              const real up = up_m2 * (u2 + real(1e-30));
              const real sp = std::pow(inv_s, cfg.p_tp);
              const real c1 = cfg.p_tp * Wtp * up_m2 * sp;
              const real c2 = -real(2) * cfg.p_tp * Wtp * up * sp * inv_s;
              dE_dr += (c1 + c2) * r - (c1 * b) * Tj;
              g_T[sj] += (-c1 * b) * r;
            }
          }

          g_m[si] += dE_dr;
          g_m[sj] -= dE_dr;
        }
      }
    }
  } else {
    // O(N log N) Barnes-Hut walk via lie_sphere_tree (symmetrized per-query force)
    // For symmetric K_T, K_n, and K_TP_sym = ½(K_TP(T_i, r) + K_TP(T_j, r)),
    // ∂E/∂m_i = 2 Σ_j w_i w_j ∂K_sym/∂r_ij, evaluated strictly on query i's walk!
    const auto &tr = *tree_ptr;
    for (int i = 0; i < n; ++i) {
      const size_t si = static_cast<size_t>(i);
      const vec3 &mi = eg.m[si];
      const vec3 &Ti = eg.T[si];
      const real wi = eg.w[si];
      const vec3 ni = has_n ? n_edge[si] : vec3::Zero();

      auto eval_cluster = [&](const vec3 &mc, real Mc, const vec3 &Tc_sum,
                              const vec3 &nc_sum, const mat3 &TTc_sum) {
        if (Mc <= real(1e-30))
          return;
        const vec3 r = mi - mc;
        const real r2 = r.squaredNorm();
        const real s = r2 + eps2;
        const real inv_s = real(1) / s;
        const real inv_s2 = inv_s * inv_s;

        // K_T: exact linear in (Mc, Tc_sum)
        const real a = Ti.dot(r);
        const real b_sum = Tc_sum.dot(r);
        const real c_sum = Ti.dot(Tc_sum);
        const real KT_m = (Mc + c_sum) * inv_s - real(2) * a * b_sum * inv_s2;
        out.E_T += wi * KT_m;

        real Kn_m = 0;
        if (has_n) {
          const real an = ni.dot(r);
          const real bn_sum = nc_sum.dot(r);
          const real cn_sum = ni.dot(nc_sum);
          Kn_m = (Mc - cn_sum) * inv_s + real(2) * an * bn_sum * inv_s2;
          out.E_n += wi * Kn_m;
        }

        // Symmetrized Curve-TP: ½( |T_i × r|^p + |T_c × r|^p ) / s^p
        // Uses TTc_sum so antiparallel strands in a far cluster do NOT cancel!
        real Ktp_m = 0;
        real ui2 = 0, uj2 = 0;
        vec3 TT_r = vec3::Zero();
        if (cfg.w_tp != real(0)) {
          ui2 = std::max(r2 - a * a, real(0));
          TT_r = TTc_sum * r;
          uj2 = std::max(r2 - r.dot(TT_r) / Mc, real(0));
          if (cfg.p_tp == real(2)) {
            Ktp_m = real(0.5) * Mc * (ui2 + uj2) * inv_s2;
          } else {
            const real sp = std::pow(inv_s, cfg.p_tp);
            const real fi = std::pow(ui2 + real(1e-30), real(0.5) * cfg.p_tp);
            const real fj = std::pow(uj2 + real(1e-30), real(0.5) * cfg.p_tp);
            Ktp_m = real(0.5) * Mc * (fi + fj) * sp;
          }
          out.E_tp += wi * Ktp_m;
        }

        if (compute_grad) {
          // By symmetry of K_T, K_n, K_TP_sym: row + col = 2× row contribution!
          g_w[si] += real(2) * (KT_m + cfg.lam_n * Kn_m + cfg.w_tp * Ktp_m);

          // ∂(2 wi KT_m)/∂m_i
          vec3 dm =
              (real(4) * wi * inv_s2 *
               (real(4) * a * b_sum * inv_s - (Mc + c_sum))) *
                  r -
              (real(4) * wi * inv_s2 * b_sum) * Ti -
              (real(4) * wi * inv_s2 * a) * Tc_sum;
          g_T[si] +=
              real(2) * wi * (inv_s * Tc_sum - real(2) * b_sum * inv_s2 * r);

          if (has_n) {
            const real an = ni.dot(r);
            const real bn_sum = nc_sum.dot(r);
            const real cn_sum = ni.dot(nc_sum);
            const real wn = cfg.lam_n * wi;
            dm += (real(4) * wn * inv_s2 *
                   (-(Mc - cn_sum) - real(4) * an * bn_sum * inv_s)) *
                      r +
                  (real(4) * wn * inv_s2 * bn_sum) * ni +
                  (real(4) * wn * inv_s2 * an) * nc_sum;
            g_n[si] +=
                real(2) * wn * (-inv_s * nc_sum + real(2) * bn_sum * inv_s2 * r);
          }

          if (cfg.w_tp != real(0)) {
            const real wtp = cfg.w_tp * wi;
            const real sp =
                (cfg.p_tp == real(2)) ? inv_s2 : std::pow(inv_s, cfg.p_tp);
            const real pi_m2 = (cfg.p_tp == real(2))
                                   ? real(1)
                                   : std::pow(ui2 + real(1e-30),
                                              real(0.5) * cfg.p_tp - real(1));
            const real pj_m2 = (cfg.p_tp == real(2))
                                   ? real(1)
                                   : std::pow(uj2 + real(1e-30),
                                              real(0.5) * cfg.p_tp - real(1));
            const real fi = pi_m2 * (ui2 + real(1e-30));
            const real fj = pj_m2 * (uj2 + real(1e-30));
            // 2 * ½ = 1 factor on symmetrized K_TP:
            const real ci = cfg.p_tp * wtp * Mc * pi_m2 * sp;
            const real cj = cfg.p_tp * wtp * Mc * pj_m2 * sp;
            const real cs = -real(2) * cfg.p_tp * wtp * Mc * (fi + fj) * sp * inv_s;
            dm += ci * (r - a * Ti) + cj * (r - TT_r / Mc) + cs * r;
            // ∂/∂T_i from the i-half (factor 2 * ½ = 1):
            g_T[si] += (-ci * a) * r;
          }

          g_m[si] += dm;
        }
      };

      // Build forbidden/adjacent primitive list for edge i so BH never lumps
      // an adjacent edge into a far cluster under non-uniform subdivisions.
      std::vector<int> skipped;
      skipped.reserve(static_cast<size_t>(2 * std::max(cfg.skip_adjacent, 0) + 1));
      skipped.push_back(i);
      int cur_p = i, cur_n = i;
      for (int s_hop = 0; s_hop < cfg.skip_adjacent; ++s_hop) {
        cur_p = eg.prv[static_cast<size_t>(cur_p)];
        cur_n = eg.nxt[static_cast<size_t>(cur_n)];
        skipped.push_back(cur_p);
        skipped.push_back(cur_n);
      }

      tr.traverse_safe(
          mi, cfg.bh_eps,
          [&](index_t node_id) -> bool {
            const size_t nid = static_cast<size_t>(node_id);
            const int pmin = tr.prim_min[nid];
            const int pmax = tr.prim_max[nid];
            for (int sk : skipped) {
              if (sk >= pmin && sk <= pmax)
                return false;
            }
            return true;
          },
          [&](index_t node_id) {
            const size_t nid = static_cast<size_t>(node_id);
            const real Mc = tr.tree.mass(node_id);
            if (Mc <= real(1e-30))
              return;
            eval_cluster(tr.m_sum[nid] / Mc, Mc, tr.T_sum[nid], tr.n_sum[nid],
                         tr.TT_sum[nid]);
          },
          [&](index_t /*leaf_id*/, index_t j_idx) {
            const int j = static_cast<int>(j_idx);
            if (detail_cs::same_comp_skip(i, j, n, n0, cfg.skip_adjacent,
                                          comps))
              return;
            const size_t sj = static_cast<size_t>(j);
            const real wj = eg.w[sj];
            const vec3 nj = has_n ? n_edge[sj] : vec3::Zero();
            eval_cluster(eg.m[sj], wj, wj * eg.T[sj], wj * nj,
                         wj * (eg.T[sj] * eg.T[sj].transpose()));
          });
    }
  }

  out.E = out.E_T + cfg.lam_n * out.E_n + cfg.w_tp * out.E_tp + out.E_len;

  if (compute_grad) {
    out.grad_x.assign(static_cast<size_t>(n), vec3::Zero());
    for (int i = 0; i < n; ++i) {
      const size_t si = static_cast<size_t>(i);
      const size_t sn = static_cast<size_t>(eg.nxt[si]);
      const vec3 gT_perp = g_T[si] - g_T[si].dot(eg.T[si]) * eg.T[si];
      const vec3 g_e =
          g_w[si] * eg.T[si] + gT_perp / std::max(eg.w[si], real(1e-15));
      out.grad_x[si] += real(0.5) * g_m[si] - g_e;
      out.grad_x[sn] += real(0.5) * g_m[si] + g_e;
    }
    out.grad_n = std::move(g_n);
  }
  return out;
}

// ---------------------------------------------------------------------------
// Step 1: Regularized Biot-Savart B_ext, Analytic ∇B_ext, Local 2D Manifolds
// ---------------------------------------------------------------------------

inline void conformal_seifert_biot_savart_and_jacobian(
    const std::vector<vec3> &x_query, const std::vector<vec3> &x_curve,
    real core_a, int n0, bool exclude_incident, real bh_eps,
    std::vector<vec3> &B_out, std::vector<mat3> &J_out,
    const conformal_seifert_tree *cached_tree = nullptr,
    bool need_jacobian = true, const curve_components *comps = nullptr) {
  const int nq = static_cast<int>(x_query.size());
  const int nc = static_cast<int>(x_curve.size());
  B_out.assign(static_cast<size_t>(nq), vec3::Zero());
  if (need_jacobian)
    J_out.assign(static_cast<size_t>(nq), mat3::Zero());
  else
    J_out.clear();
  if (nq == 0 || nc < 2)
    return;

  const auto eg = detail_cs::compute_edge_geom(x_curve, n0, comps);
  const real a2 = core_a * core_a;
  const real inv_4pi = real(1) / (real(4) * real(M_PI));

  const bool use_bh = bh_eps > real(0) && nc > 16;
  conformal_seifert_tree local_tree;
  const conformal_seifert_tree *tree_ptr = cached_tree;
  if (use_bh && tree_ptr == nullptr) {
    local_tree.build(eg.m, eg.w, eg.T, {});
    tree_ptr = &local_tree;
  }

  auto accum = [&](int qi, const vec3 &mc, const vec3 &Tc_sum) {
    const vec3 r = x_query[static_cast<size_t>(qi)] - mc;
    const real s = r.squaredNorm() + a2;
    const real inv_s32 = inv_4pi / (s * std::sqrt(s));
    const vec3 Txr = Tc_sum.cross(r);
    B_out[static_cast<size_t>(qi)] += inv_s32 * Txr;
    if (need_jacobian) {
      const real inv_s52 = inv_s32 / s;
      J_out[static_cast<size_t>(qi)] +=
          detail_cs::skew_mat(inv_s32 * Tc_sum) -
          (real(3) * inv_s52) * (Txr * r.transpose());
    }
  };

  if (!use_bh) {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (nq > 128)
#endif
    for (int qi = 0; qi < nq; ++qi) {
      for (int ej = 0; ej < nc; ++ej) {
        if (exclude_incident && nq == nc &&
            detail_cs::is_incident_edge(qi, ej, nc, n0, 0, comps))
          continue;
        const size_t sj = static_cast<size_t>(ej);
        accum(qi, eg.m[sj], eg.w[sj] * eg.T[sj]);
      }
    }
  } else {
    const auto &tr = *tree_ptr;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (nq > 128)
#endif
    for (int qi = 0; qi < nq; ++qi) {
      const vec3 &xq = x_query[static_cast<size_t>(qi)];
      const int prv_qi = (exclude_incident && nq == nc)
                             ? eg.prv[static_cast<size_t>(qi)]
                             : -1;
      tr.traverse_safe(
          xq, bh_eps,
          [&](index_t node_id) -> bool {
            if (!(exclude_incident && nq == nc))
              return true;
            const size_t nid = static_cast<size_t>(node_id);
            const int pmin = tr.prim_min[nid];
            const int pmax = tr.prim_max[nid];
            if (qi >= pmin && qi <= pmax)
              return false;
            if (prv_qi >= pmin && prv_qi <= pmax)
              return false;
            return true;
          },
          [&](index_t node_id) {
            const size_t nid = static_cast<size_t>(node_id);
            const real Mc = tr.tree.mass(node_id);
            if (Mc <= real(1e-30))
              return;
            accum(qi, tr.m_sum[nid] / Mc, tr.T_sum[nid]);
          },
          [&](index_t /*leaf_id*/, index_t ej_idx) {
            const int ej = static_cast<int>(ej_idx);
            if (exclude_incident && nq == nc &&
                detail_cs::is_incident_edge(qi, ej, nc, n0, 0, comps))
              return;
            const size_t sj = static_cast<size_t>(ej);
            accum(qi, eg.m[sj], eg.w[sj] * eg.T[sj]);
          });
    }
  }
}

inline std::vector<real> solve_cyclic_scalar_tridiagonal(
    real mu, real alpha, const std::vector<real> &rhs, int n0 = 0,
    const std::vector<real> *edge_w = nullptr,
    bool arc_length_metric = true,
    const std::vector<vec3> *frame_n = nullptr,
    const curve_components *comps = nullptr);

inline conformal_seifert_manifolds build_conformal_seifert_manifolds(
    const std::vector<vec3> &x, const conformal_seifert_config &cfg,
    int n0 = 0, const std::vector<vec3> *prev_n = nullptr,
    const conformal_seifert_tree *cached_tree = nullptr,
    const std::vector<vec3> *carried_n_edge = nullptr,
    bool need_jacobian = true, const curve_components *comps = nullptr) {
  conformal_seifert_manifolds mf;
  const size_t n = x.size();
  const auto eg = detail_cs::compute_edge_geom(x, n0, comps);
  mf.edge_w = eg.w;
  mf.T = detail_cs::compute_vertex_tangents(x, eg);

  std::vector<mat3> J;
  conformal_seifert_biot_savart_and_jacobian(
      x, x, cfg.core_a, n0, /*exclude_incident=*/true, cfg.bh_eps, mf.B, J,
      cached_tree, need_jacobian, comps);

  mf.n.resize(n);
  mf.b.resize(n);
  mf.S.assign(n, mat2::Zero());
  mf.B_perp_norm.resize(n);
  mf.helicity.resize(n);

  std::vector<vec3> bishop_fb;
  if (!prev_n || prev_n->size() != n)
    bishop_fb = conformal_seifert_init_edge_normals_bishop(x, n0, comps);

  for (size_t i = 0; i < n; ++i) {
    const vec3 &Ti = mf.T[i];
    const real hel = mf.B[i].dot(Ti);
    mf.helicity[i] = hel;
    const vec3 Bp = mf.B[i] - hel * Ti;
    const real bpn = Bp.norm();
    mf.B_perp_norm[i] = bpn;

    vec3 nh;
    if (bpn > cfg.b_floor) {
      nh = Bp / bpn;
    } else {
      vec3 fb = (prev_n && prev_n->size() == n) ? (*prev_n)[i] : bishop_fb[i];
      fb -= fb.dot(Ti) * Ti;
      const real fn = fb.norm();
      if (fn > real(1e-8)) {
        nh = fb / fn;
      } else {
        vec3 ref = std::abs(Ti[2]) < real(0.9) ? vec3(0, 0, 1) : vec3(1, 0, 0);
        nh = (ref - ref.dot(Ti) * Ti).normalized();
      }
    }
    nh -= nh.dot(Ti) * Ti;
    nh.normalize();
    mf.n[i] = nh;
    mf.b[i] = Ti.cross(nh).normalized();

    if (need_jacobian) {
      // 2nd-order Weingarten shape operator S_i = -E_iᵀ sym(∇B) E_i / |B_perp|
      const mat3 H = real(0.5) * (J[i] + J[i].transpose());
      Eigen::Matrix<real, 3, 2> Ei;
      Ei.col(0) = Ti;
      Ei.col(1) = mf.b[i];
      const real denom = std::max(bpn, cfg.b_floor);
      const real fade =
          std::min(bpn / std::max(cfg.b_floor, real(1e-12)), real(1));
      mat2 Si = -(fade / denom) * (Ei.transpose() * H * Ei);
      Si = real(0.5) * (Si + Si.transpose());
      if (cfg.kappa_max > real(0)) {
        Eigen::SelfAdjointEigenSolver<mat2> es(Si);
        if (es.info() == Eigen::Success) {
          vec2 ev =
              es.eigenvalues().cwiseMax(-cfg.kappa_max).cwiseMin(cfg.kappa_max);
          Si = es.eigenvectors() * ev.asDiagonal() *
               es.eigenvectors().transpose();
        }
      }
      mf.S[i] = Si;
    }
  }
  mf.n_seifert = mf.n;

  if (cfg.manifold_basis == conformal_seifert_manifold_basis::dual_rectifying) {
    for (size_t i = 0; i < n; ++i) {
      const vec3 b_old = mf.b[i];
      mf.b[i] = mf.n[i];
      mf.n[i] = -b_old;
      mf.S[i].setZero();
    }
  } else if (cfg.manifold_basis ==
             conformal_seifert_manifold_basis::geodesic_smoothed) {
    std::vector<int> nxt, prv;
    detail_cs::build_next_prev(static_cast<int>(n), n0, nxt, prv, comps);
    std::vector<real> kx(n, real(0)), ky(n, real(0)), kz(n, real(0));
    for (size_t i = 0; i < n; ++i) {
      const size_t ip = static_cast<size_t>(prv[i]);
      const real w_avg = std::max(real(0.5) * (eg.w[ip] + eg.w[i]), real(1e-12));
      vec3 k_vec = (eg.T[i] - eg.T[ip]) / w_avg;
      k_vec -= k_vec.dot(mf.T[i]) * mf.T[i];
      kx[i] = k_vec[0];
      ky[i] = k_vec[1];
      kz[i] = k_vec[2];
    }
    const auto sx = solve_cyclic_scalar_tridiagonal(
        real(1), cfg.geodesic_smooth_alpha, kx, n0, &mf.edge_w,
        cfg.arc_length_metric, nullptr, comps);
    const auto sy = solve_cyclic_scalar_tridiagonal(
        real(1), cfg.geodesic_smooth_alpha, ky, n0, &mf.edge_w,
        cfg.arc_length_metric, nullptr, comps);
    const auto sz = solve_cyclic_scalar_tridiagonal(
        real(1), cfg.geodesic_smooth_alpha, kz, n0, &mf.edge_w,
        cfg.arc_length_metric, nullptr, comps);
    for (size_t i = 0; i < n; ++i) {
      const vec3 &Ti = mf.T[i];
      vec3 ng(sx[i], sy[i], sz[i]);
      ng -= ng.dot(Ti) * Ti;
      const real ng_n = ng.norm();
      if (ng_n > real(1e-8)) {
        ng /= ng_n;
      } else {
        ng = mf.n_seifert[i];
      }
      mf.n[i] = ng;
      mf.b[i] = Ti.cross(ng).normalized();
      mf.S[i].setZero();
    }
  } else if (cfg.manifold_basis ==
                 conformal_seifert_manifold_basis::carried_kn &&
             carried_n_edge != nullptr && carried_n_edge->size() == n) {
    std::vector<int> nxt, prv;
    detail_cs::build_next_prev(static_cast<int>(n), n0, nxt, prv, comps);
    for (size_t i = 0; i < n; ++i) {
      const size_t ip = static_cast<size_t>(prv[i]);
      const vec3 &Ti = mf.T[i];
      vec3 nc = (*carried_n_edge)[ip] + (*carried_n_edge)[i];
      nc -= nc.dot(Ti) * Ti;
      const real nn = nc.norm();
      mf.n[i] = (nn > real(1e-8)) ? vec3(nc / nn) : mf.n_seifert[i];
      mf.b[i] = Ti.cross(mf.n[i]).normalized();
      mf.S[i].setZero();
    }
  }

  // Populate full rotated 2x2 Darboux shape operator (including geodesic
  // torsion tau_g) for geodesic/carried bases or whenever fit_darboux_dupin
  // is requested, driving both the 2x2 strip metric S^T S and Weingarten lift.
  if (need_jacobian &&
      cfg.manifold_basis != conformal_seifert_manifold_basis::dual_rectifying &&
      (cfg.fit_darboux_dupin ||
       cfg.manifold_basis ==
           conformal_seifert_manifold_basis::geodesic_smoothed ||
       cfg.manifold_basis == conformal_seifert_manifold_basis::carried_kn)) {
    vec3 mean_x = vec3::Zero();
    for (const vec3 &p : x)
      mean_x += p;
    mean_x /= real(std::max<size_t>(1, n));
    real r2_sum = 0;
    for (const vec3 &p : x)
      r2_sum += (p - mean_x).squaredNorm();
    const real r_rms = std::max(std::sqrt(r2_sum / real(n)), real(1e-4));
    const real k_cap = (cfg.kappa_max > real(0)) ? cfg.kappa_max : real(5.0);
    lie_dupin_fit_darboux_strip(x, mf.T, mf.n, mf.b, eg.w, n0, r_rms, k_cap,
                                real(0), true, mf.S, nullptr, real(0.18),
                                real(0.42), comps);
  }
  return mf;
}

// ---------------------------------------------------------------------------
// Step 2: O(N) Cyclic 2×2-Block Pentadiagonal Solver & 1D Cyclic Tridiagonal
// ---------------------------------------------------------------------------

/// Exact O(N) SPD cyclic 2x2-block pentadiagonal solver (banded LU + 4x4 Schur).
inline std::vector<vec2> solve_cyclic_block_pentadiagonal(
    const std::vector<mat2> &D, const std::vector<mat2> &U1,
    const std::vector<mat2> &U2, const std::vector<vec2> &rhs) {
  const int n = static_cast<int>(D.size());
  if (n == 0)
    return {};
  if (n <= 6) {
    matX A = matX::Zero(2 * n, 2 * n);
    vecX b(2 * n);
    for (int i = 0; i < n; ++i) {
      const int i1 = (i + 1) % n;
      const int i2 = (i + 2) % n;
      const size_t si = static_cast<size_t>(i);
      A.block<2, 2>(2 * i, 2 * i) += D[si];
      A.block<2, 2>(2 * i, 2 * i1) += U1[si];
      A.block<2, 2>(2 * i1, 2 * i) += U1[si].transpose();
      A.block<2, 2>(2 * i, 2 * i2) += U2[si];
      A.block<2, 2>(2 * i2, 2 * i) += U2[si].transpose();
      b.segment<2>(2 * i) = rhs[si];
    }
    const vecX sol = A.ldlt().solve(b);
    std::vector<vec2> out(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i)
      out[static_cast<size_t>(i)] = sol.segment<2>(2 * i);
    return out;
  }

  // Split last 2 nodes (m = n-2, m+1 = n-1) as 4×4 Schur complement on top of
  // open-chain banded system on nodes 0 .. m-1.
  const int m = n - 2;
  std::vector<mat2> d(static_cast<size_t>(m));
  std::vector<mat2> u1(static_cast<size_t>(m));
  std::vector<mat2> u2(static_cast<size_t>(m));
  std::vector<mat2> l1(static_cast<size_t>(m), mat2::Zero());
  std::vector<mat2> l2(static_cast<size_t>(m), mat2::Zero());
  for (int i = 0; i < m; ++i) {
    const size_t si = static_cast<size_t>(i);
    d[si] = D[si];
    u1[si] = U1[si];
    u2[si] = U2[si];
    if (i >= 1)
      l1[si] = U1[static_cast<size_t>(i - 1)].transpose();
    if (i >= 2)
      l2[si] = U2[static_cast<size_t>(i - 2)].transpose();
  }
  u1[static_cast<size_t>(m - 1)] = mat2::Zero();
  u2[static_cast<size_t>(m - 2)] = mat2::Zero();
  u2[static_cast<size_t>(m - 1)] = mat2::Zero();

  using mat25 = Eigen::Matrix<real, 2, 5>;
  using mat24 = Eigen::Matrix<real, 2, 4>;
  std::vector<mat25> B(static_cast<size_t>(m), mat25::Zero());
  for (int i = 0; i < m; ++i)
    B[static_cast<size_t>(i)].col(0) = rhs[static_cast<size_t>(i)];
  // Boundary block 0 (node m = n-2) -> cols 1..2
  B[static_cast<size_t>(m - 2)].block<2, 2>(0, 1) += U2[static_cast<size_t>(m - 2)];
  B[static_cast<size_t>(m - 1)].block<2, 2>(0, 1) += U1[static_cast<size_t>(m - 1)];
  B[0].block<2, 2>(0, 1) += U2[static_cast<size_t>(n - 2)].transpose();
  // Boundary block 1 (node m+1 = n-1) -> cols 3..4
  B[static_cast<size_t>(m - 1)].block<2, 2>(0, 3) += U2[static_cast<size_t>(m - 1)];
  B[0].block<2, 2>(0, 3) += U1[static_cast<size_t>(n - 1)].transpose();
  B[1].block<2, 2>(0, 3) += U2[static_cast<size_t>(n - 1)].transpose();

  std::vector<mat24> C_saved(static_cast<size_t>(m));
  for (int i = 0; i < m; ++i)
    C_saved[static_cast<size_t>(i)] = B[static_cast<size_t>(i)].block<2, 4>(0, 1);

  // Forward banded elimination O(m)
  std::vector<mat2> d_inv(static_cast<size_t>(m));
  for (int i = 0; i < m; ++i) {
    const size_t si = static_cast<size_t>(i);
    const mat2 inv_i = d[si].inverse();
    d_inv[si] = inv_i;
    if (i + 1 < m) {
      const size_t s1 = static_cast<size_t>(i + 1);
      const mat2 m1 = l1[s1] * inv_i;
      d[s1] -= m1 * u1[si];
      if (i + 2 < m)
        u1[s1] -= m1 * u2[si];
      B[s1] -= m1 * B[si];
    }
    if (i + 2 < m) {
      const size_t s2 = static_cast<size_t>(i + 2);
      const mat2 m2 = l2[s2] * inv_i;
      l1[s2] -= m2 * u1[si];
      d[s2] -= m2 * u2[si];
      B[s2] -= m2 * B[si];
    }
  }

  // Back substitution O(m)
  std::vector<mat25> Y(static_cast<size_t>(m));
  for (int i = m - 1; i >= 0; --i) {
    const size_t si = static_cast<size_t>(i);
    mat25 val = B[si];
    if (i + 1 < m)
      val -= u1[si] * Y[static_cast<size_t>(i + 1)];
    if (i + 2 < m)
      val -= u2[si] * Y[static_cast<size_t>(i + 2)];
    Y[si] = d_inv[si] * val;
  }

  // 4×4 Schur complement S_bb = A_bb - Cᵀ Z
  mat4 A_bb = mat4::Zero();
  A_bb.block<2, 2>(0, 0) = D[static_cast<size_t>(m)];
  A_bb.block<2, 2>(2, 2) = D[static_cast<size_t>(m + 1)];
  A_bb.block<2, 2>(0, 2) = U1[static_cast<size_t>(m)];
  A_bb.block<2, 2>(2, 0) = U1[static_cast<size_t>(m)].transpose();

  mat4 S_bb = A_bb;
  vec4 rhs_b;
  rhs_b.segment<2>(0) = rhs[static_cast<size_t>(m)];
  rhs_b.segment<2>(2) = rhs[static_cast<size_t>(m + 1)];
  for (int i = 0; i < m; ++i) {
    const size_t si = static_cast<size_t>(i);
    S_bb -= C_saved[si].transpose() * Y[si].block<2, 4>(0, 1);
    rhs_b -= C_saved[si].transpose() * Y[si].col(0);
  }
  const vec4 x_b = S_bb.ldlt().solve(rhs_b);

  std::vector<vec2> out(static_cast<size_t>(n));
  for (int i = 0; i < m; ++i) {
    const size_t si = static_cast<size_t>(i);
    out[si] = Y[si].col(0) - Y[si].block<2, 4>(0, 1) * x_b;
  }
  out[static_cast<size_t>(m)] = x_b.segment<2>(0);
  out[static_cast<size_t>(m + 1)] = x_b.segment<2>(2);
  return out;
}

/// Exact O(N) cyclic 1D tridiagonal solver for the off-manifold normal channel.
/// When `edge_w != nullptr` and `arc_length_metric == true`, assembles the
/// subdivision-invariant arc-length variational operator:
///   Q_n(w) = ½ Σ μ h̃_i w_i² + ½ Σ (α / 64²) / w̃_k ‖w_{k+1} n_{k+1} - w_k n_k‖²
/// where `frame_n` supplies the unit normal field n_i (if null, scalar n_k·n_{k+1}=1).
/// Including n_k·n_{k+1} prevents rapidly rotating Seifert normals from injecting
/// high-frequency velocity kinks across tight crossings while remaining SPD.
inline std::vector<real> solve_cyclic_scalar_tridiagonal(
    real mu, real alpha, const std::vector<real> &rhs, int n0,
    const std::vector<real> *edge_w, bool arc_length_metric,
    const std::vector<vec3> *frame_n, const curve_components *comps) {
  const int n = static_cast<int>(rhs.size());
  std::vector<real> out(static_cast<size_t>(n), real(0));
  const bool use_arc = arc_length_metric && edge_w != nullptr &&
                       static_cast<int>(edge_w->size()) == n;
  const bool use_fn =
      frame_n != nullptr && static_cast<int>(frame_n->size()) == n;
  const real mu_safe = std::max(mu, real(1e-12));

  for (const auto &c : detail_cs::components(n, n0, comps)) {
    const int m = c.c1 - c.c0;
    if (m <= 0)
      continue;

    std::vector<real> wt(static_cast<size_t>(m), real(1));
    std::vector<real> ht(static_cast<size_t>(m), real(1));
    real alpha_eff = alpha;
    if (use_arc) {
      real L = 0;
      for (int k = 0; k < m; ++k)
        L += std::max((*edge_w)[static_cast<size_t>(c.c0 + k)], real(0));
      L = std::max(L, real(1e-12));
      const real w_floor = std::max(real(1e-4) / real(m), real(1e-8));
      for (int k = 0; k < m; ++k)
        wt[static_cast<size_t>(k)] =
            std::max((*edge_w)[static_cast<size_t>(c.c0 + k)] / L, w_floor);
      for (int k = 0; k < m; ++k) {
        const size_t kp = static_cast<size_t>((k + m - 1) % m);
        ht[static_cast<size_t>(k)] =
            real(0.5) * (wt[kp] + wt[static_cast<size_t>(k)]);
      }
      alpha_eff = alpha / (real(64) * real(64));
    }

    if (alpha_eff <= real(0) || m <= 2) {
      for (int k = 0; k < m; ++k) {
        const real denom = mu_safe * ht[static_cast<size_t>(k)];
        out[static_cast<size_t>(c.c0 + k)] =
            rhs[static_cast<size_t>(c.c0 + k)] / denom;
      }
      continue;
    }

    // SPD cyclic tridiagonal G:
    //   diag[k] = mu * ht[k] + alpha_eff/wt[k-1] + alpha_eff/wt[k]
    //   off[k]  = -(alpha_eff / wt[k]) * (n_k · n_{k+1})  (k = 0..m-2)
    //   b_wrap  = -(alpha_eff / wt[m-1]) * (n_{m-1} · n_0)
    // Rank-1 split G = T + |b_wrap| w w^T with w = e_0 + sgn(b_wrap) e_{m-1}
    // keeps open-chain T unconditionally strictly SPD for arbitrary non-uniform
    // edges and arbitrary normal rotations (|n_k · n_{k+1}| <= 1).
    auto ndot = [&](int ka, int kb) -> real {
      if (!use_fn)
        return real(1);
      const real d = (*frame_n)[static_cast<size_t>(c.c0 + ka)].dot(
          (*frame_n)[static_cast<size_t>(c.c0 + kb)]);
      return std::clamp(d, real(-1), real(1));
    };

    std::vector<real> a_d(static_cast<size_t>(m));
    std::vector<real> off(static_cast<size_t>(m - 1));
    for (int k = 0; k < m; ++k) {
      const size_t sk = static_cast<size_t>(k);
      const size_t kp = static_cast<size_t>((k + m - 1) % m);
      a_d[sk] = mu_safe * ht[sk] + alpha_eff / wt[kp] + alpha_eff / wt[sk];
      if (k + 1 < m)
        off[sk] = -(alpha_eff / wt[sk]) * ndot(k, k + 1);
    }
    const real b_wrap =
        -(alpha_eff / wt[static_cast<size_t>(m - 1)]) * ndot(m - 1, 0);
    const real abs_b = std::abs(b_wrap);
    const real sgn_b = (b_wrap >= real(0)) ? real(1) : real(-1);
    a_d[0] -= abs_b;
    a_d[static_cast<size_t>(m - 1)] -= abs_b;

    std::vector<real> y(static_cast<size_t>(m));
    std::vector<real> z(static_cast<size_t>(m), real(0));
    for (int k = 0; k < m; ++k)
      y[static_cast<size_t>(k)] = rhs[static_cast<size_t>(c.c0 + k)];
    z[0] = real(1);
    z[static_cast<size_t>(m - 1)] = sgn_b;

    // Variable-coefficient symmetric Thomas sweep for y and z simultaneously
    std::vector<real> cprime(static_cast<size_t>(m), real(0));
    cprime[0] = off[0] / a_d[0];
    y[0] /= a_d[0];
    z[0] /= a_d[0];
    for (int k = 1; k < m; ++k) {
      const size_t sk = static_cast<size_t>(k);
      const real sub = off[sk - 1];
      const real denom = std::max(a_d[sk] - sub * cprime[sk - 1], real(1e-18));
      cprime[sk] = (k + 1 < m) ? (off[sk] / denom) : real(0);
      y[sk] = (y[sk] - sub * y[sk - 1]) / denom;
      z[sk] = (z[sk] - sub * z[sk - 1]) / denom;
    }
    for (int k = m - 2; k >= 0; --k) {
      const size_t sk = static_cast<size_t>(k);
      y[sk] -= cprime[sk] * y[sk + 1];
      z[sk] -= cprime[sk] * z[sk + 1];
    }
    if (abs_b > real(1e-18)) {
      const real wy = y[0] + sgn_b * y[static_cast<size_t>(m - 1)];
      const real wz = z[0] + sgn_b * z[static_cast<size_t>(m - 1)];
      const real fact = (abs_b * wy) / (real(1) + abs_b * wz);
      for (int k = 0; k < m; ++k) {
        const size_t sk = static_cast<size_t>(k);
        out[static_cast<size_t>(c.c0 + k)] = y[sk] - fact * z[sk];
      }
    } else {
      for (int k = 0; k < m; ++k)
        out[static_cast<size_t>(c.c0 + k)] = y[static_cast<size_t>(k)];
    }
  }
  return out;
}

inline std::vector<vec2> solve_immersed_manifold_step(
    const conformal_seifert_manifolds &mf, const std::vector<vec3> &F,
    const conformal_seifert_config &cfg, int n0 = 0,
    const curve_components *comps = nullptr) {
  const int n = static_cast<int>(F.size());
  std::vector<vec2> rhs(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const size_t si = static_cast<size_t>(i);
    rhs[si] = vec2(mf.T[si].dot(F[si]), mf.b[si].dot(F[si]));
  }
  const bool use_arc =
      cfg.arc_length_metric && static_cast<int>(mf.edge_w.size()) == n;
  const real mu_safe = std::max(cfg.mu, real(1e-12));

  if (cfg.solver == conformal_seifert_solver_mode::local) {
    std::vector<vec2> out(static_cast<size_t>(n), vec2::Zero());
    for (const auto &c : detail_cs::components(n, n0, comps)) {
      const int m = c.c1 - c.c0;
      if (m <= 0)
        continue;
      if (!use_arc) {
        for (int k = 0; k < m; ++k)
          out[static_cast<size_t>(c.c0 + k)] =
              rhs[static_cast<size_t>(c.c0 + k)] / mu_safe;
      } else {
        real L = 0;
        for (int k = 0; k < m; ++k)
          L += std::max(mf.edge_w[static_cast<size_t>(c.c0 + k)], real(0));
        L = std::max(L, real(1e-12));
        const real w_floor = std::max(real(1e-4) / real(m), real(1e-8));
        for (int k = 0; k < m; ++k) {
          const real wk =
              std::max(mf.edge_w[static_cast<size_t>(c.c0 + k)] / L, w_floor);
          const real wp = std::max(
              mf.edge_w[static_cast<size_t>(c.c0 + (k + m - 1) % m)] / L,
              w_floor);
          const real hk = real(0.5) * (wp + wk);
          out[static_cast<size_t>(c.c0 + k)] =
              rhs[static_cast<size_t>(c.c0 + k)] / (mu_safe * hk);
        }
      }
    }
    return out;
  }

  std::vector<vec2> out(static_cast<size_t>(n), vec2::Zero());
  const real inv64_2 = real(1) / (real(64) * real(64));
  const real inv64_4 = inv64_2 * inv64_2;

  for (const auto &c : detail_cs::components(n, n0, comps)) {
    const int m = c.c1 - c.c0;
    if (m <= 0)
      continue;
    std::vector<Eigen::Matrix<real, 3, 2>> E(static_cast<size_t>(m));
    std::vector<vec2> rhs_c(static_cast<size_t>(m));
    for (int k = 0; k < m; ++k) {
      const size_t si = static_cast<size_t>(c.c0 + k);
      E[static_cast<size_t>(k)].col(0) = mf.T[si];
      E[static_cast<size_t>(k)].col(1) = mf.b[si];
      rhs_c[static_cast<size_t>(k)] = rhs[si];
    }

    std::vector<mat2> D(static_cast<size_t>(m), mat2::Zero());
    std::vector<mat2> U1(static_cast<size_t>(m), mat2::Zero());
    std::vector<mat2> U2(static_cast<size_t>(m), mat2::Zero());

    if (!use_arc) {
      const real d_val = cfg.mu + real(2) * cfg.alpha + real(6) * cfg.beta;
      const real u1_val = -(cfg.alpha + real(4) * cfg.beta);
      const real u2_val = cfg.beta;
      for (int k = 0; k < m; ++k) {
        const size_t sk = static_cast<size_t>(k);
        const size_t s1 = static_cast<size_t>((k + 1) % m);
        const size_t s2 = static_cast<size_t>((k + 2) % m);
        D[sk] = d_val * mat2::Identity();
        if (cfg.shape_stiffness_w > real(0) && mf.S.size() == n) {
          const size_t si = static_cast<size_t>(c.c0 + k);
          D[sk] += cfg.shape_stiffness_w * (mf.S[si].transpose() * mf.S[si]);
        }
        U1[sk] = u1_val * (E[sk].transpose() * E[s1]);
        U2[sk] = u2_val * (E[sk].transpose() * E[s2]);
      }
    } else {
      // Exact arc-length variational assembly on the immersed 2D Seifert
      // manifolds (subdivision-invariant & SPD for arbitrary non-uniform edges):
      //   Q(ξ) = ½ Σ μ h̃_i ‖v_i‖²
      //        + ½ Σ (α̃/w̃_k) ‖v_{k+1} - v_k‖²
      //        + ½ Σ (β̃/h̃_j) ‖(v_{j+1}-v_j)/w̃_j - (v_j-v_{j-1})/w̃_{j-1}‖²
      real L = 0;
      for (int k = 0; k < m; ++k)
        L += std::max(mf.edge_w[static_cast<size_t>(c.c0 + k)], real(0));
      L = std::max(L, real(1e-12));
      const real w_floor = std::max(real(1e-4) / real(m), real(1e-8));
      std::vector<real> wt(static_cast<size_t>(m));
      std::vector<real> ht(static_cast<size_t>(m));
      for (int k = 0; k < m; ++k)
        wt[static_cast<size_t>(k)] =
            std::max(mf.edge_w[static_cast<size_t>(c.c0 + k)] / L, w_floor);
      for (int k = 0; k < m; ++k) {
        const size_t kp = static_cast<size_t>((k + m - 1) % m);
        ht[static_cast<size_t>(k)] =
            real(0.5) * (wt[kp] + wt[static_cast<size_t>(k)]);
      }

      const real alpha_s = cfg.alpha * inv64_2;
      const real beta_s = cfg.beta * inv64_4;

      // Precompute adjacent frame inner products E_k^T E_{k+1} and E_k^T E_{k+2}
      std::vector<mat2> G1(static_cast<size_t>(m));
      std::vector<mat2> G2(static_cast<size_t>(m));
      for (int k = 0; k < m; ++k) {
        const size_t sk = static_cast<size_t>(k);
        const size_t s1 = static_cast<size_t>((k + 1) % m);
        const size_t s2 = static_cast<size_t>((k + 2) % m);
        G1[sk] = E[sk].transpose() * E[s1];
        G2[sk] = E[sk].transpose() * E[s2];
      }

      // Mass + H1 terms
      for (int k = 0; k < m; ++k) {
        const size_t sk = static_cast<size_t>(k);
        const size_t s1 = static_cast<size_t>((k + 1) % m);
        D[sk] += (mu_safe * ht[sk]) * mat2::Identity();
        if (cfg.shape_stiffness_w > real(0) && mf.S.size() == n) {
          const size_t si = static_cast<size_t>(c.c0 + k);
          D[sk] += (cfg.shape_stiffness_w * ht[sk]) *
                   (mf.S[si].transpose() * mf.S[si]);
        }
        if (alpha_s > real(0)) {
          const real c1 = alpha_s / wt[sk];
          D[sk] += c1 * mat2::Identity();
          D[s1] += c1 * mat2::Identity();
          U1[sk] -= c1 * G1[sk];
        }
      }

      // H2 bending term at each vertex j: a v_{j-1} + b v_j + c v_{j+1}
      if (beta_s > real(0)) {
        for (int j = 0; j < m; ++j) {
          const size_t sj = static_cast<size_t>(j);
          const size_t jm = static_cast<size_t>((j + m - 1) % m);
          const size_t jp = static_cast<size_t>((j + 1) % m);
          const real a = real(1) / wt[jm];
          const real cc = real(1) / wt[sj];
          const real b = -(a + cc);
          const real s = beta_s / ht[sj];
          D[jm] += (s * a * a) * mat2::Identity();
          D[sj] += (s * b * b) * mat2::Identity();
          D[jp] += (s * cc * cc) * mat2::Identity();
          U1[jm] += (s * a * b) * G1[jm];
          U1[sj] += (s * b * cc) * G1[sj];
          U2[jm] += (s * a * cc) * G2[jm];
        }
      }
    }

    const auto sol = solve_cyclic_block_pentadiagonal(D, U1, U2, rhs_c);
    for (int k = 0; k < m; ++k)
      out[static_cast<size_t>(c.c0 + k)] = sol[static_cast<size_t>(k)];
  }
  return out;
}

// ---------------------------------------------------------------------------
// One Full Step (Step 1: Field + Manifold, Step 2: 2D Manifold + Retraction)
// ---------------------------------------------------------------------------

inline conformal_seifert_step_result conformal_seifert_step(
    std::vector<vec3> &x, std::vector<vec3> &n_edge,
    std::vector<vec3> &prev_seifert_n, real r0,
    const conformal_seifert_config &cfg, int n0 = 0,
    const curve_components *comps = nullptr) {
  conformal_seifert_step_result res;
  const size_t n = x.size();
  if (n < 4)
    return res;

  const auto eg = detail_cs::compute_edge_geom(x, n0, comps);
  if (n_edge.size() != n)
    n_edge = conformal_seifert_init_edge_normals_bishop(x, n0, comps);

  // Build one shared lie_sphere_tree for both Step-1 Biot-Savart and Energy/Grad
  conformal_seifert_tree shared_tree;
  const conformal_seifert_tree *tree_ptr = nullptr;
  if (cfg.bh_eps > real(0) && n > 16) {
    shared_tree.build(eg.m, eg.w, eg.T, n_edge);
    tree_ptr = &shared_tree;
  }

  // Step 1: Local 2D Seifert manifolds
  res.manifolds = build_conformal_seifert_manifolds(
      x, cfg, n0, prev_seifert_n.size() == n ? &prev_seifert_n : nullptr,
      tree_ptr, &n_edge, true, comps);
  prev_seifert_n = res.manifolds.n_seifert;

  const std::vector<vec3> n_seifert_edge =
      conformal_seifert_vertex_to_edge_normals(res.manifolds.n_seifert, x, n0,
                                               comps);
  if (cfg.frame_mode == conformal_seifert_frame_mode::seifert) {
    n_edge = n_seifert_edge;
    if (tree_ptr != nullptr) {
      shared_tree.build(eg.m, eg.w, eg.T, n_edge);
    }
  }

  // Energy and analytic gradients
  res.parts = conformal_seifert_energy_and_grad(x, n_edge, cfg, n0, true,
                                                tree_ptr, comps);
  const real E0 = res.parts.E;

  // Prepare force F = -∇_x E (strip translation + pure radial dilation if scale_pin)
  std::vector<vec3> F(n);
  vec3 fmean = vec3::Zero();
  for (size_t i = 0; i < n; ++i) {
    F[i] = -res.parts.grad_x[i];
    fmean += F[i];
  }
  fmean /= real(n);
  for (auto &f : F)
    f -= fmean;
  if (cfg.scale_pin) {
    real fx = 0, xx = 0;
    for (size_t i = 0; i < n; ++i) {
      fx += F[i].dot(x[i]);
      xx += x[i].squaredNorm();
    }
    if (xx > real(1e-12)) {
      const real s = fx / xx;
      for (size_t i = 0; i < n; ++i)
        F[i] -= s * x[i];
    }
  }

  // Step 2: Minimize curve in local 2D level-set frame coordinates (u_i, v_i)
  const std::vector<vec2> xi =
      solve_immersed_manifold_step(res.manifolds, F, cfg, n0, comps);
  std::vector<real> f_n(n);
  for (size_t i = 0; i < n; ++i)
    f_n[i] = res.manifolds.n[i].dot(F[i]);
  const std::vector<real> w_n = solve_cyclic_scalar_tridiagonal(
      cfg.mu, cfg.alpha_n, f_n, n0, &res.manifolds.edge_w,
      cfg.arc_length_metric, &res.manifolds.n, comps);

  std::vector<vec3> dx_lin(n), quad_lift(n, vec3::Zero());
  real max_lin = 0;
  for (size_t i = 0; i < n; ++i) {
    const vec3 dtan = xi[i][0] * res.manifolds.T[i] + xi[i][1] * res.manifolds.b[i];
    dx_lin[i] = dtan + (cfg.normal_scale * w_n[i]) * res.manifolds.n[i];
    max_lin = std::max(max_lin, dx_lin[i].norm());
    if (cfg.use_curvature) {
      const real lift = real(0.5) * xi[i].dot(res.manifolds.S[i] * xi[i]);
      quad_lift[i] = lift * res.manifolds.n[i];
    }
  }

  const int dmin_skip = std::max(2, cfg.skip_adjacent + 1);
  res.dmin = conformal_seifert_min_seg_distance(x, n0, dmin_skip, comps);
  if (max_lin < real(1e-14))
    return res;

  const real inv_ml = real(1) / max_lin;
  const real inv_ml2 = inv_ml * inv_ml;
  const real eff_d = res.dmin > real(1e-3) ? res.dmin : cfg.dmin_floor;
  real tau = std::min(cfg.max_step_abs, cfg.max_move_frac * eff_d);

  // Backtracking line search with segment-clearance topology guard
  // Use dense merit for small N (<=128) and BH merit for larger N
  conformal_seifert_config merit_cfg = cfg;
  if (n <= 128)
    merit_cfg.bh_eps = real(0);

  real E0_merit = E0;
  if (n <= 128 && cfg.bh_eps > real(0)) {
    E0_merit =
        conformal_seifert_energy_and_grad(x, n_edge, merit_cfg, n0, false,
                                          nullptr, comps)
            .E;
  }

  for (int bt = 0; bt < cfg.max_backtracks; ++bt) {
    std::vector<vec3> x_try(n);
    for (size_t i = 0; i < n; ++i) {
      const vec3 lin = (tau * inv_ml) * dx_lin[i];
      vec3 ql = (tau * tau * inv_ml2) * quad_lift[i];
      const real qn = ql.norm();
      const real ln = lin.norm();
      if (qn > real(0.35) * ln && qn > real(1e-15))
        ql *= (real(0.35) * ln) / qn;
      x_try[i] = x[i] + lin + ql;
    }
    x_try = detail_cs::recenter_scale(x_try, r0, cfg.scale_pin);

    if (res.dmin > real(0.02)) {
      const real d_try =
          conformal_seifert_min_seg_distance(x_try, n0, dmin_skip, comps);
      if (d_try < real(0.5) * res.dmin && d_try < real(0.08)) {
        tau *= real(0.5);
        continue;
      }
    }

    const auto ev_try = conformal_seifert_energy_and_grad(
        x_try, n_edge, merit_cfg, n0, false, nullptr, comps);
    if (ev_try.E < E0_merit - real(1e-12) * std::abs(E0_merit)) {
      // Update carried edge normals if in carried dipole mode
      if (cfg.frame_mode == conformal_seifert_frame_mode::carried) {
        const auto eg_new = detail_cs::compute_edge_geom(x_try, n0, comps);
        std::vector<real> torque(n, real(0));
        std::vector<vec3> n_tr(n), b_new(n);
        real max_t = 0;
        for (size_t i = 0; i < n; ++i) {
          n_tr[i] = detail_cs::minimal_rot_transport(eg.T[i], eg_new.T[i], n_edge[i]);
          b_new[i] = eg_new.T[i].cross(n_tr[i]);
          const vec3 g_tr = detail_cs::minimal_rot_transport(
              eg.T[i], eg_new.T[i], res.parts.grad_n[i]);
          real tq = -g_tr.dot(b_new[i]);
          if (cfg.seifert_align > real(0)) {
            const real sgn = n_tr[i].dot(n_seifert_edge[i]) >= real(0) ? real(1) : real(-1);
            tq += cfg.seifert_align * (sgn * n_seifert_edge[i]).dot(b_new[i]);
          }
          torque[i] = tq;
          max_t = std::max(max_t, std::abs(tq));
        }
        const real denom = std::max(max_t, real(1));
        for (size_t i = 0; i < n; ++i) {
          const real dth = (max_t > real(1e-12))
                               ? std::clamp(cfg.dipole_dt * torque[i] / denom,
                                            real(-0.25), real(0.25))
                               : real(0);
          vec3 nu = std::cos(dth) * n_tr[i] + std::sin(dth) * b_new[i];
          nu -= nu.dot(eg_new.T[i]) * eg_new.T[i];
          n_edge[i] = nu.normalized();
        }
      }
      x = std::move(x_try);
      res.parts.E = ev_try.E;
      res.parts.E_T = ev_try.E_T;
      res.parts.E_n = ev_try.E_n;
      res.parts.E_tp = ev_try.E_tp;
      res.parts.E_len = ev_try.E_len;
      res.tau = tau;
      res.accepted = true;
      break;
    }
    tau *= real(0.5);
  }

  return res;
}

} // namespace albers
} // namespace gaudi

#endif
