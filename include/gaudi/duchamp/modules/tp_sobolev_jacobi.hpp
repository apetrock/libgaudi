#ifndef GAUDI_DUCHAMP_TP_SOBOLEV_JACOBI_HPP
#define GAUDI_DUCHAMP_TP_SOBOLEV_JACOBI_HPP

/// Sobolev metric A = α_B B + α_0 B_0. Smoothing is Eigen CG (Appendix B.3.1).
/// The coarsest system is a dense saddle factorization.
/// B / B_0 follow Crane edge–edge assembly (§5.2, Eq. 21 and the low-order
/// term): vertex fields lift to edges, then the adjoint scatters back.
/// B lifts each coordinate by the unit tangent, (Δu/ℓ) T, and scatters T·r.
/// Leaf K is the two edge midpoints, the sample in AfFullProduct and
/// AfFullProductLow. The paper trapezoid {0, 1} stays on the energy Ê.
/// A far node stays one tangent-point lump. B0: K_IJ = (k+k_swap)·ℓ_I·ℓ_J
/// with k_2^{p+4}.
/// B and B0 both use r_I = Σ w (φ_I − φ_J) (Appendix B.3.4 Eq. 31).
/// A far node substitutes Σ (ℓ_J φ_J) / L for φ_J (Appendix B.1). The pyramid
/// stores sums, and w already contains L, so the partner is (w/L) Σ (ℓ φ).
/// B0 lifts with the edge average. Kernel lengths are
/// geometric ℓ. Coarse levels rediscretize A on that level's rod.
/// Writeup: docs/sobolev_B_tangent_filter.md.
/// The Sobolev right-hand side is dE for the vertex tangent-point energy.
/// Each visit is dual_i * m_j * |n_i|^α / |r|^β. bh_eps ≤ 0 walks every
/// vertex; bh_eps > 0 lumps a far cluster as one mass at its center of mass.

#include "gaudi/asawa/rod/dynamic.hpp"
#include "gaudi/asawa/rod/residual_forest.hpp"
#include "gaudi/asawa/rod/rod.hpp"
#include "gaudi/calder/rod_integrators.hpp"
#include "gaudi/calder/tree_code.hpp"
#include "gaudi/common.h"
#include "gaudi/duchamp/arnoldi.hpp"
#include "gaudi/duchamp/demo_log.hpp"
#include "gaudi/duchamp/modules/tp_config.hpp"

#include <iostream>

#include <Eigen/IterativeLinearSolvers>
#include <Eigen/LU>
#include <Eigen/Sparse>
#include <Eigen/SparseLU>

#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>
#include <vector>

namespace gaudi {
namespace duchamp {

/// Per-edge Lie-sphere / conformal state for building cyclide- or conformal-derived
/// fractional Sobolev kernels K_B and K_{B0} consistently on tree and dense levels.
enum class sobolev_kernel_kind { cyclide, conformal };

struct sobolev_edge_kernel_data {
  bool active = false;
  sobolev_kernel_kind kind = sobolev_kernel_kind::cyclide;
  bool use_dual_binormal = true;
  real w_bar = 1.0;
  real w_ss = 0.05;
  real p = 3.0;
  real eps_bar = 1e-4;
  real eps_ss = 0.25;
  real scale = 1.0;
  real w_mob = 0.0;
  real w_tp = 0.0;
  real w_plucker = 0.0;
  real w_sph = 0.0;
  bool use_kappa = false;
  real eps_conf = 1e-4;
  real norm2_floor = 0.05;
  std::vector<vec3> N;      ///< per-edge Seifert/Dupin normal (unit, perp to T_e)
  std::vector<vec3> B;      ///< per-edge dual binormal T_e x N_e
  std::vector<real> kappaN; ///< per-edge section curvature along N_e
  std::vector<real> kappaB; ///< per-edge section curvature along B_e
};

namespace sobolev_detail {

inline std::vector<real> sample_masses(const asawa::rod::rod &rod) {
  const size_t n = rod.corner_count();
  const auto &L = rod.l0();
  std::vector<real> m(n, real(0));
  for (size_t i = 0; i < n; ++i) {
    const auto ci = asawa::rod::corner_id(static_cast<int>(i));
    const auto cn = rod.next(ci);
    const auto cp = rod.prev(ci);
    if (cn >= asawa::rod::corner_id(0) &&
        static_cast<size_t>(static_cast<int>(ci)) < L.size())
      m[i] += real(0.5) * std::max(L[static_cast<size_t>(static_cast<int>(ci))],
                                   real(0));
    if (cp >= asawa::rod::corner_id(0)) {
      const size_t ip = static_cast<size_t>(static_cast<int>(cp));
      if (ip < L.size())
        m[i] += real(0.5) * std::max(L[ip], real(0));
    }
    if (!(m[i] > real(0)))
      m[i] = real(1);
  }
  return m;
}

/// Parameters along an edge, t=0 at the start vertex and t=1 at the end.
/// Paper trapezoid: the two endpoints, each with weight 1/2.
struct edge_quad {
  std::vector<real> t{real(0), real(1)};
  std::vector<real> w{real(0.5), real(0.5)};
};

inline const edge_quad &trapezoid_edge_quad() {
  static const edge_quad q;
  return q;
}

/// Packed edges in get_edge_vert_ids() order, the tree's primitive order.
struct edge_table {
  size_t n = 0;      ///< edge count
  size_t n_vert = 0; ///< corner count
  std::vector<int> ep0;
  std::vector<int> ep1;
  std::vector<real> ell; ///< geometric length ℓ_I
  std::vector<vec3> T;   ///< unit chord
  std::vector<vec3> mid; ///< opening-test query, the edge midpoint
};

inline std::vector<index_t> edge_ordinals(size_t n) {
  std::vector<index_t> ids(n);
  for (size_t i = 0; i < n; ++i)
    ids[i] = static_cast<index_t>(i);
  return ids;
}

inline edge_table build_edges(asawa::rod::rod &rod) {
  edge_table t;
  t.n_vert = rod.corner_count();
  const std::vector<index_t> ev = rod.get_edge_vert_ids();
  t.n = ev.size() / 2;
  t.ep0.resize(t.n);
  t.ep1.resize(t.n);
  t.ell.resize(t.n);
  t.T.resize(t.n);
  t.mid.resize(t.n);
  const auto &x = rod.x();
  for (size_t e = 0; e < t.n; ++e) {
    const int i0 = static_cast<int>(ev[2 * e]);
    const int i1 = static_cast<int>(ev[2 * e + 1]);
    t.ep0[e] = i0;
    t.ep1[e] = i1;
    const vec3 d = x[static_cast<size_t>(i1)] - x[static_cast<size_t>(i0)];
    const real len = d.norm();
    t.ell[e] = std::max(len, real(1e-12));
    t.T[e] = (len > real(1e-12)) ? vec3(d / len) : vec3::Zero();
    t.mid[e] = real(0.5) * (x[static_cast<size_t>(i0)] + x[static_cast<size_t>(i1)]);
  }
  return t;
}

inline std::vector<vec3> edge_avg_E(const edge_table &E,
                                    const std::vector<vec3> &u) {
  std::vector<vec3> Eu(E.n, vec3::Zero());
  for (size_t i = 0; i < E.n; ++i)
    Eu[i] = real(0.5) * (u[static_cast<size_t>(E.ep0[i])] +
                         u[static_cast<size_t>(E.ep1[i])]);
  return Eu;
}

/// Per-coordinate slope (u1 − u0) / ℓ. §5.2.1 multiplies this by T before the
/// residual and dots with T on the scatter.
inline std::vector<vec3> edge_diff_D(const edge_table &E,
                                     const std::vector<vec3> &u) {
  std::vector<vec3> Du(E.n, vec3::Zero());
  for (size_t i = 0; i < E.n; ++i)
    Du[i] = (u[static_cast<size_t>(E.ep1[i])] -
             u[static_cast<size_t>(E.ep0[i])]) /
            E.ell[i];
  return Du;
}

inline void scatter_ET(const edge_table &E, const std::vector<vec3> &r_edge,
                       std::vector<vec3> &out) {
  out.assign(E.n_vert, vec3::Zero());
  for (size_t i = 0; i < E.n; ++i) {
    const vec3 h = real(0.5) * r_edge[i];
    out[static_cast<size_t>(E.ep0[i])] += h;
    out[static_cast<size_t>(E.ep1[i])] += h;
  }
}

/// Paper tangent-point kernel k_α^β = |T×dp|^α / (|dp|^β + ε^β).
/// B0 uses k_2^{2σ+5} (Eq. 32): with B's distance power p=2σ+1 ⇒ α=2, β=p+4.
inline real paper_tp_k(const vec3 &dp, const vec3 &T, real eps, real p) {
  if (T.squaredNorm() < real(1e-24) || dp.squaredNorm() < real(1e-24))
    return real(0);
  vec3 Ti = T.normalized();
  const real cross_n = Ti.cross(dp).norm();
  const real r = dp.norm();
  const real alpha = real(2);
  const real beta = p + real(4);
  const real denom =
      std::pow(r, beta) + std::pow(std::max(eps, real(1e-12)), beta);
  if (!(denom > real(0)))
    return real(0);
  return std::pow(cross_n, alpha) / denom;
}

/// One direction. B0 is k_2^{p+4}. B is k_0^p = 1 / (|r|^p + ε^p).
inline real kernel_k(const vec3 &dp, const vec3 &T, real eps, real p,
                     bool use_tp_k) {
  if (dp.squaredNorm() < real(1e-24))
    return real(0);
  if (use_tp_k)
    return paper_tp_k(dp, T, eps, p);
  const real r = dp.norm();
  const real denom =
      std::pow(r, p) + std::pow(std::max(eps, real(1e-12)), p);
  if (!(denom > real(0)))
    return real(0);
  return real(1) / denom;
}

inline vec3 quad_point(const vec3 &a, const vec3 &b, real t) {
  return (real(1) - t) * a + t * b;
}

/// Far lump: one tangent-point, both directions, times ℓ_I L.
inline real directed_pair_weight(const vec3 &pi, const vec3 &pj, const vec3 &Ti,
                                 const vec3 &Tj, real li, real lj, real eps,
                                 real p, bool use_tp_k) {
  if (!(li > real(0)) || !(lj > real(0)))
    return real(0);
  const real k = kernel_k(pj - pi, Ti, eps, p, use_tp_k) +
                 kernel_k(pi - pj, Tj, eps, p, use_tp_k);
  return li * lj * k;
}

/// Leaf pair. k̂ = Σ_a Σ_b w_a w_b k, then K = (k̂(I→J) + k̂(J→I)) ℓ_I ℓ_J.
inline real quad_pair_weight(const vec3 &a0, const vec3 &a1, const vec3 &Ta,
                             const vec3 &b0, const vec3 &b1, const vec3 &Tb,
                             real li, real lj, real eps, real p, bool use_tp_k,
                             const edge_quad &q) {
  if (!(li > real(0)) || !(lj > real(0)) || q.t.empty())
    return real(0);
  real khat = real(0);
  const size_t nq = q.t.size();
  for (size_t ia = 0; ia < nq; ++ia) {
    const real wa = ia < q.w.size() ? q.w[ia] : real(0);
    const vec3 pa = quad_point(a0, a1, q.t[ia]);
    for (size_t ib = 0; ib < nq; ++ib) {
      const real wb = ib < q.w.size() ? q.w[ib] : real(0);
      const vec3 pb = quad_point(b0, b1, q.t[ib]);
      const real w = wa * wb;
      khat += w * kernel_k(pb - pa, Ta, eps, p, use_tp_k);
      khat += w * kernel_k(pa - pb, Tb, eps, p, use_tp_k);
    }
  }
  return li * lj * khat;
}

inline bool leaf_edges_adjacent_or_self(const edge_table &E, size_t ii, int j0,
                                         int j1) {
  if (j0 < 0 || j1 < 0)
    return false;
  const int a0 = E.ep0[ii];
  const int a1 = E.ep1[ii];
  return a0 == j0 || a0 == j1 || a1 == j0 || a1 == j1;
}

inline bool leaf_edges_same(const edge_table &E, size_t ii, int j0, int j1) {
  if (j0 < 0 || j1 < 0)
    return false;
  const int a0 = E.ep0[ii];
  const int a1 = E.ep1[ii];
  return (a0 == j0 && a1 == j1) || (a0 == j1 && a1 == j0);
}

/// Leaf K is the two edge midpoints. Far uses the lumped point. `quad` is the
/// energy trapezoid and is not read here.
inline real sample_pair_weight(const edge_table &E, size_t ii, const vec3 &pi,
                               const vec3 &pj, const vec3 &Tj, real lj, int j0,
                               int j1, const std::vector<vec3> &x,
                               calder::Node_Type node_type, real eps, real p,
                               bool use_tp_k, const edge_quad &quad,
                               bool drop_adjacent = true) {
  (void)quad;
  const real li = E.ell[ii];
  if (node_type == calder::LEAF) {
    if (leaf_edges_same(E, ii, j0, j1))
      return real(0);
    if (drop_adjacent && leaf_edges_adjacent_or_self(E, ii, j0, j1))
      return real(0);
    if (j0 < 0 || j1 < 0)
      return real(0);
    const size_t b0 = static_cast<size_t>(j0);
    const size_t b1 = static_cast<size_t>(j1);
    if (b0 >= x.size() || b1 >= x.size())
      return real(0);
    const vec3 mid_j = real(0.5) * (x[b0] + x[b1]);
    return directed_pair_weight(E.mid[ii], mid_j, E.T[ii], Tj, li, lj, eps, p,
                                use_tp_k);
  }
  return directed_pair_weight(pi, pj, E.T[ii], Tj, li, lj, eps, p, use_tp_k);
}

/// Energy kernel k_2^{p+2}. paper_tp_k stays k_2^{p+4} for B0.
struct energy_dk {
  real k = 0;
  vec3 dk_dp = vec3::Zero();
  vec3 dk_dT = vec3::Zero();
};

inline energy_dk energy_kernel_deriv(const vec3 &dp, const vec3 &T, real eps,
                                     real p) {
  energy_dk out;
  if (T.squaredNorm() < real(1e-24) || dp.squaredNorm() < real(1e-24))
    return out;
  const vec3 Ti = T.normalized();
  const real r = dp.norm();
  const vec3 v = Ti.cross(dp);
  const real c2 = v.squaredNorm();
  const real beta = p + real(2);
  const real denom =
      std::pow(r, beta) + std::pow(std::max(eps, real(1e-12)), beta);
  if (!(denom > real(0)) || !std::isfinite(denom))
    return out;
  out.k = c2 / denom;
  const vec3 dN_dp = real(2) * v.cross(Ti);
  const vec3 dN_dT = real(2) * dp.cross(v);
  const vec3 dD_dp = beta * std::pow(r, beta - real(2)) * dp;
  const real invD2 = real(1) / (denom * denom);
  out.dk_dp = (dN_dp * denom - c2 * dD_dp) * invD2;
  out.dk_dT = dN_dT / denom;
  if (!std::isfinite(out.k) || !out.dk_dp.allFinite() || !out.dk_dT.allFinite())
    return energy_dk{};
  return out;
}

/// Full symmetric leaf term (k̂(I→J)+k̂(J→I)) ℓ_I ℓ_J and its endpoint gradient.
struct quad_term {
  real e = 0;
  vec3 ga0 = vec3::Zero();
  vec3 ga1 = vec3::Zero();
  vec3 gb0 = vec3::Zero();
  vec3 gb1 = vec3::Zero();
};

inline quad_term energy_quad_term(const vec3 &a0, const vec3 &a1, const vec3 &Ta,
                                  real ella, const vec3 &b0, const vec3 &b1,
                                  const vec3 &Tb, real ellb, real eps, real p,
                                  const edge_quad &q) {
  quad_term t;
  if (!(ella > real(0)) || !(ellb > real(0)) || q.t.empty())
    return t;
  real S = real(0);
  vec3 s0 = vec3::Zero();
  vec3 s1 = vec3::Zero();
  vec3 s2 = vec3::Zero();
  vec3 s3 = vec3::Zero();
  const size_t nq = q.t.size();
  for (size_t ia = 0; ia < nq; ++ia) {
    const real wa = ia < q.w.size() ? q.w[ia] : real(0);
    const real ta = q.t[ia];
    const vec3 pa = quad_point(a0, a1, ta);
    for (size_t ib = 0; ib < nq; ++ib) {
      const real wb = ib < q.w.size() ? q.w[ib] : real(0);
      const real w = wa * wb;
      if (!(w > real(0)))
        continue;
      const real tb = q.t[ib];
      const vec3 pb = quad_point(b0, b1, tb);
      const vec3 dp = pb - pa;
      const energy_dk d1 = energy_kernel_deriv(dp, Ta, eps, p);
      const energy_dk d2 = energy_kernel_deriv(-dp, Tb, eps, p);
      S += w * (d1.k + d2.k);

      const vec3 dp1 = w * d1.dk_dp;
      const vec3 dp2 = w * d2.dk_dp;
      s0 -= (real(1) - ta) * dp1;
      s1 -= ta * dp1;
      s2 += (real(1) - tb) * dp1;
      s3 += tb * dp1;
      s0 += (real(1) - ta) * dp2;
      s1 += ta * dp2;
      s2 -= (real(1) - tb) * dp2;
      s3 -= tb * dp2;

      const vec3 c1 = (d1.dk_dT - Ta * Ta.dot(d1.dk_dT)) / ella;
      const vec3 c2 = (d2.dk_dT - Tb * Tb.dot(d2.dk_dT)) / ellb;
      const vec3 wc1 = w * c1;
      const vec3 wc2 = w * c2;
      s0 -= wc1;
      s1 += wc1;
      s2 -= wc2;
      s3 += wc2;
    }
  }
  t.e = ella * ellb * S;
  const vec3 gla = Ta * (ellb * S);
  const vec3 glb = Tb * (ella * S);
  const real lab = ella * ellb;
  t.ga0 = lab * s0 - gla;
  t.ga1 = lab * s1 + gla;
  t.gb0 = lab * s2 - glb;
  t.gb1 = lab * s3 + glb;
  return t;
}

inline real energy_quad_weight(const vec3 &a0, const vec3 &a1, const vec3 &Ta,
                               real ella, const vec3 &b0, const vec3 &b1,
                               const vec3 &Tb, real ellb, real eps, real p,
                               const edge_quad &q) {
  return energy_quad_term(a0, a1, Ta, ella, b0, b1, Tb, ellb, eps, p, q).e;
}

/// Far lump at the query midpoint. Cluster center, tangent, and length are fixed.
struct far_term {
  real e = 0;
  vec3 ga0 = vec3::Zero();
  vec3 ga1 = vec3::Zero();
};

inline far_term energy_far_term(const vec3 &Ta, real ella, const vec3 &pi,
                                const vec3 &pj, const vec3 &Tj, real ellc,
                                real eps, real p) {
  far_term t;
  if (!(ella > real(0)) || !(ellc > real(0)))
    return t;
  const energy_dk d1 = energy_kernel_deriv(pj - pi, Ta, eps, p);
  const energy_dk d2 = energy_kernel_deriv(pi - pj, Tj, eps, p);
  const real S = d1.k + d2.k;
  t.e = ella * ellc * S;
  const vec3 gla = Ta * (ellc * S);
  const vec3 dpi = ella * ellc * real(0.5) * (d2.dk_dp - d1.dk_dp);
  const vec3 chord = (d1.dk_dT - Ta * Ta.dot(d1.dk_dT)) / ella;
  const vec3 gt = ella * ellc * chord;
  t.ga0 = dpi - gla - gt;
  t.ga1 = dpi + gla + gt;
  return t;
}

/// One accepted Barnes–Hut sample. `j` is the leaf id or the internal node id
/// the walker passed to the kernel. `w` does not depend on φ.
/// `align` is 1 for both B and B0 (Eq. 31). Kept so a stored row can still
/// record a coefficient on φ_J.
struct cov_weight_hit {
  index_t j = 0;
  real w = 0;
  bool far = false;
  real align = 1;
};

/// Per-query-edge samples for one frozen pose. `sum` is Σ w, the Jacobi row.
/// Optional flat CSR representation caches `(target_idx, w/L)` with branchless
/// indexing into `[leaf_data | node_data]`.
struct cov_weight_rows {
  std::vector<std::vector<cov_weight_hit>> row;
  std::vector<real> sum;
  bool csr_ready = false;
  std::vector<size_t> row_off;
  std::vector<uint32_t> flat_target;
  std::vector<real> flat_wdL;
};

inline void bind_edge_lengths(const edge_table &E, std::vector<real> &ell_b,
                              std::vector<real> &ep0_b,
                              std::vector<real> &ep1_b) {
  const size_t n = E.n;
  ell_b.resize(n);
  ep0_b.resize(n);
  ep1_b.resize(n);
  for (size_t i = 0; i < n; ++i) {
    ell_b[i] = E.ell[i];
    ep0_b[i] = real(E.ep0[i]);
    ep1_b[i] = real(E.ep1[i]);
  }
}

inline real cyclide_pair_weight(
    const edge_table &E, size_t ii, const vec3 &pi, const vec3 &pj,
    const vec3 &Tj, real lj, int j0, int j1, const std::vector<vec3> &x,
    calder::Node_Type node_type, real eps_soft, real p_sobolev, bool use_b0,
    const edge_quad &quad, bool drop_adjacent,
    const sobolev_edge_kernel_data &kd, const vec3 &Nj_in, const vec3 &Bj_in,
    real kNj, real kBj) {
  const real w_base = sample_pair_weight(E, ii, pi, pj, Tj, lj, j0, j1, x,
                                         node_type, eps_soft, p_sobolev, use_b0,
                                         quad, drop_adjacent);
  if (!(w_base > real(0)) || !std::isfinite(w_base))
    return real(0);
  if (ii >= kd.N.size() || ii >= kd.B.size() || ii >= kd.kappaN.size() ||
      ii >= kd.kappaB.size())
    return w_base;

  vec3 p_j = pj;
  if (node_type == calder::LEAF)
    p_j = real(0.5) * (x[static_cast<size_t>(j0)] + x[static_cast<size_t>(j1)]);
  const vec3 dp = p_j - pi;
  const real r2_raw = dp.squaredNorm();
  const real r2 = r2_raw + eps_soft * eps_soft;
  if (!(r2 > real(0)) || !std::isfinite(r2))
    return w_base;
  const real inv_r2 = real(1) / r2;
  const real eps_b = std::max(kd.eps_bar, real(1e-2));
  const real eps_b2 = eps_b * eps_b;
  const real p_c = std::max(kd.p, real(2));
  const real pm1 = std::max(p_c - real(1), real(0.25));
  const real pow_exp = real(0.5) * p_c - real(2);

  auto phi2_bar = [&](real rho) -> real {
    const real r_2 = eps_b2 + rho * rho;
    return p_c * std::pow(r_2, pow_exp) * (pm1 * rho * rho + eps_b2);
  };
  const real phi0 = phi2_bar(real(0));

  const vec3 &Ni = kd.N[ii];
  const vec3 &Bi = kd.B[ii];
  const real kNi = kd.kappaN[ii];
  const real kBi = kd.kappaB[ii];
  vec3 Nj = Nj_in;
  vec3 Bj = Bj_in;
  if (node_type == calder::LEAF) {
    if (Nj.squaredNorm() > real(1e-24))
      Nj.normalize();
    if (Bj.squaredNorm() > real(1e-24))
      Bj.normalize();
  }

  const real two_inv_r2 = real(2) * inv_r2;
  const real rhoTP_N_ij = -two_inv_r2 * Ni.dot(dp);
  const real rhoTP_N_ji = two_inv_r2 * Nj.dot(dp);
  real num_bar = phi2_bar(kNi + rhoTP_N_ij) + phi2_bar(kNj + rhoTP_N_ji);
  real den_bar = phi2_bar(rhoTP_N_ij) + phi2_bar(rhoTP_N_ji);
  real k_ref = phi2_bar(kNi) + phi2_bar(kNj);
  if (kd.use_dual_binormal) {
    const real rhoTP_B_ij = -two_inv_r2 * Bi.dot(dp);
    const real rhoTP_B_ji = two_inv_r2 * Bj.dot(dp);
    num_bar += phi2_bar(kBi + rhoTP_B_ij) + phi2_bar(kBj + rhoTP_B_ji);
    den_bar += phi2_bar(rhoTP_B_ij) + phi2_bar(rhoTP_B_ji);
    k_ref += phi2_bar(kBi) + phi2_bar(kBj);
  }
  const real q_bar = (num_bar + phi0) / (den_bar + k_ref + phi0);

  real q_ss = real(0);
  if (kd.w_ss > real(0)) {
    const real eps_ss = std::max(kd.eps_ss, real(1e-3));
    const real ss_ref = std::pow(eps_ss, -(p_c + real(2)));
    auto ss_ratio = [&](const vec3 &na, const vec3 &nb, real ka, real kb) -> real {
      const real sig = real(-0.5) * ka * kb * r2_raw - ka * nb.dot(dp) +
                       kb * na.dot(dp) + (na.dot(nb) - real(1));
      const vec3 g_sig = ka * kb * dp + ka * nb - kb * na;
      const real phi_rel =
          std::pow(eps_ss + std::abs(sig), -(p_c + real(2))) / ss_ref;
      const real g_fac = use_b0 ? real(0.5) * (real(1) + g_sig.squaredNorm())
                                : real(1);
      return phi_rel * g_fac;
    };
    real s_acc = ss_ratio(Ni, Nj, kNi, kNj);
    if (kd.use_dual_binormal)
      s_acc = real(0.5) * (s_acc + ss_ratio(Bi, Bj, kBi, kBj));
    q_ss = (kd.w_ss / std::max(kd.w_bar, real(1e-4))) * s_acc;
  }

  const real cw = std::max(kd.scale, real(0));
  const real mod_raw = (real(1) + cw * (q_bar + q_ss)) / (real(1) + cw);
  const real mod = std::clamp(mod_raw, real(0.5), real(2.5));
  const real k_out = w_base * mod;
  return (k_out > real(0) && std::isfinite(k_out)) ? k_out : w_base;
}

inline real conformal_pair_weight(
    const edge_table &E, size_t ii, const vec3 &pi, const vec3 &pj,
    const vec3 &Tj, real lj, int j0, int j1, const std::vector<vec3> &x,
    calder::Node_Type node_type, real eps_soft, real p_sobolev, bool use_b0,
    const edge_quad &quad, bool drop_adjacent,
    const sobolev_edge_kernel_data &kd, const vec3 &Nj_in, const vec3 &Bj_in,
    real kNj, real kBj) {
  const real w_base = sample_pair_weight(E, ii, pi, pj, Tj, lj, j0, j1, x,
                                         node_type, eps_soft, p_sobolev, use_b0,
                                         quad, drop_adjacent);
  if (!(w_base > real(0)) || !std::isfinite(w_base))
    return real(0);
  if (ii >= kd.N.size() || ii >= kd.B.size() || ii >= kd.kappaN.size() ||
      ii >= kd.kappaB.size()) {
    return w_base;
  }

  vec3 p_i = pi;
  vec3 p_j = pj;
  if (node_type == calder::LEAF) {
    if (j0 < 0 || j1 < 0)
      return w_base;
    const size_t b0 = static_cast<size_t>(j0);
    const size_t b1 = static_cast<size_t>(j1);
    if (b0 >= x.size() || b1 >= x.size())
      return w_base;
    p_i = E.mid[ii];
    p_j = real(0.5) * (x[b0] + x[b1]);
  }

  const vec3 r = p_i - p_j;
  const real r2 = r.squaredNorm();
  const real eps_c = std::max(kd.eps_conf, std::max(eps_soft, real(1e-6)));
  const real s = r2 + eps_c * eps_c;
  if (!(s > real(0)) || !std::isfinite(s))
    return real(0);
  const real inv_s = real(1) / s;
  const real inv_s2 = inv_s * inv_s;

  const vec3 &Ti = E.T[ii];
  const vec3 &Ni = kd.N[ii];
  const vec3 &Bi = kd.B[ii];
  const bool tj_ok = Tj.squaredNorm() > real(1e-24);
  const vec3 Tj_u = tj_ok ? Tj.normalized() : vec3::Zero();
  const vec3 Nj_u =
      (Nj_in.squaredNorm() > real(1e-24)) ? Nj_in.normalized() : vec3::Zero();
  const vec3 Bj_u =
      (Bj_in.squaredNorm() > real(1e-24)) ? Bj_in.normalized() : vec3::Zero();

  const real a_T = Ti.dot(r);
  const real b_T = Tj_u.dot(r);
  const real c_T = Ti.dot(Tj_u);

  const real a_n = Ni.dot(r);
  const real b_n = Nj_u.dot(r);
  const real c_n = Ni.dot(Nj_u);

  const real a_b = Bi.dot(r);
  const real b_b = Bj_u.dot(r);
  const real c_b = Bi.dot(Bj_u);

  const real N_Q = std::max(
      real(0),
      real(0.25) * ((real(3) + c_T - c_n - c_b) * r2 - real(2) * a_T * b_T +
                    real(2) * a_n * b_n + real(2) * a_b * b_b));
  const real N_T_i = std::max(real(0), r2 - a_T * a_T);
  const real N_T_j = tj_ok ? std::max(real(0), r2 - b_T * b_T) : N_T_i;
  const real N_T = real(0.5) * (N_T_i + N_T_j);
  const real Kn = std::max(
      real(0), (real(1) - c_n) * inv_s + real(2) * a_n * b_n * inv_s2);
  const real Kb = std::max(
      real(0), (real(1) - c_b) * inv_s + real(2) * a_b * b_b * inv_s2);

  real sph_term = real(0);
  if (kd.w_sph > real(0)) {
    const real kn_i = kd.use_kappa ? kd.kappaN[ii] : real(0);
    const real kb_i = kd.use_kappa ? kd.kappaB[ii] : real(0);
    const real kn_j = kd.use_kappa ? kNj : real(0);
    const real kb_j = kd.use_kappa ? kBj : real(0);
    const real cn_i = -kn_i - real(2) * a_n * inv_s;
    const real cb_i = -kb_i - real(2) * a_b * inv_s;
    const real cn_j = -kn_j + real(2) * b_n * inv_s;
    const real cb_j = -kb_j + real(2) * b_b * inv_s;
    sph_term =
        real(0.25) * (cn_i * cn_i + cb_i * cb_i + cn_j * cn_j + cb_j * cb_j);
  }

  const real norm2 = kd.w_mob * (N_Q * inv_s2) + kd.w_tp * (N_T * inv_s2) +
                     kd.w_plucker * (Kn + Kb) + kd.w_sph * sph_term;
  const real c_B = std::max(
      real(0.25) * kd.w_mob + real(0.5) * kd.w_tp + kd.w_plucker +
          real(0.5) * kd.w_sph,
      real(1e-6));
  const real n_ref = c_B * inv_s + std::max(kd.norm2_floor, real(1e-8));
  const real rho = norm2 / std::max(n_ref, real(1e-12));
  const real p_c = std::max(kd.p, real(2));
  const real q_conf =
      std::pow(std::max(rho, real(0.25)), real(0.5) * p_c - real(1));
  const real cw = std::max(kd.scale, real(0));
  const real mod_raw = (real(1) + cw * q_conf) / (real(1) + cw);
  const real mod_max = use_b0 ? real(1.5) : real(2.0);
  const real mod = std::clamp(mod_raw, real(0.5), mod_max);
  const real w_out = w_base * mod;
  return (w_out > real(0) && std::isfinite(w_out)) ? w_out : w_base;
}

inline real edge_kernel_pair_weight(
    const edge_table &E, size_t ii, const vec3 &pi, const vec3 &pj,
    const vec3 &Tj, real lj, int j0, int j1, const std::vector<vec3> &x,
    calder::Node_Type node_type, real eps_soft, real p_sobolev, bool use_b0,
    const edge_quad &quad, bool drop_adjacent,
    const sobolev_edge_kernel_data &kd, const vec3 &Nj_in, const vec3 &Bj_in,
    real kNj, real kBj) {
  if (kd.kind == sobolev_kernel_kind::conformal) {
    return conformal_pair_weight(E, ii, pi, pj, Tj, lj, j0, j1, x, node_type,
                                 eps_soft, p_sobolev, use_b0, quad,
                                 drop_adjacent, kd, Nj_in, Bj_in, kNj, kBj);
  }
  return cyclide_pair_weight(E, ii, pi, pj, Tj, lj, j0, j1, x, node_type,
                             eps_soft, p_sobolev, use_b0, quad, drop_adjacent,
                             kd, Nj_in, Bj_in, kNj, kBj);
}

/// Walk once and store w. Later matvecs pyramid φ and multiply.
inline cov_weight_rows
build_cov_weights(asawa::rod::rod &rod, const edge_table &E, real p,
                  real l0_abs, real bh_eps, real cone_eps,
                  bool use_tp_k, const calder::edge_cov_tree &cov,
                  const edge_quad &quad = trapezoid_edge_quad(),
                  const sobolev_edge_kernel_data *kdata = nullptr) {
  const size_t n = E.n;
  cov_weight_rows rows;
  rows.row.resize(n);
  rows.sum.assign(n, real(0));
  if (n == 0)
    return rows;

  std::vector<real> ell_b, ep0_b, ep1_b;
  bind_edge_lengths(E, ell_b, ep0_b, ep1_b);
  const std::vector<vec3> T_b = E.T;
  const std::vector<vec3> &x = rod.x();
  const real eps = std::max(l0_abs, real(1e-12));
  const std::vector<index_t> ids = edge_ordinals(n);

  const bool use_cyc =
      kdata && kdata->active && kdata->N.size() == n && kdata->B.size() == n &&
      kdata->kappaN.size() == n && kdata->kappaB.size() == n;
  std::vector<vec3> ell_N_b, ell_B_b;
  std::vector<real> ell_kN_b, ell_kB_b;
  if (use_cyc) {
    ell_N_b.resize(n);
    ell_B_b.resize(n);
    ell_kN_b.resize(n);
    ell_kB_b.resize(n);
    for (size_t k = 0; k < n; ++k) {
      ell_N_b[k] = E.ell[k] * kdata->N[k];
      ell_B_b[k] = E.ell[k] * kdata->B[k];
      ell_kN_b[k] = E.ell[k] * kdata->kappaN[k];
      ell_kB_b[k] = E.ell[k] * kdata->kappaB[k];
    }
  }

  auto bind = [&ell_b, &T_b, &ep0_b, &ep1_b, use_cyc, &ell_N_b, &ell_B_b,
               &ell_kN_b, &ell_kB_b](const std::vector<index_t> &edge_ids,
                                     calder::cov_rod_sum &sum) {
    sum.bind(calder::scalar_datum::create(edge_ids, ell_b));
    sum.bind(calder::vec3_datum::create(edge_ids, T_b));
    sum.bind(calder::scalar_datum::create(edge_ids, ep0_b));
    sum.bind(calder::scalar_datum::create(edge_ids, ep1_b));
    if (use_cyc) {
      sum.bind(calder::vec3_datum::create(edge_ids, ell_N_b));
      sum.bind(calder::vec3_datum::create(edge_ids, ell_B_b));
      sum.bind(calder::scalar_datum::create(edge_ids, ell_kN_b));
      sum.bind(calder::scalar_datum::create(edge_ids, ell_kB_b));
    }
  };
  auto kernel = [&E, &rows, &x, &quad, p, eps, use_tp_k, use_cyc, kdata](
                    const index_t i, const index_t j, const vec3 &pi,
                    const vec3 &pj, const std::vector<calder::datum::ptr> &data,
                    calder::Node_Type node_type,
                    const calder::edge_cov_tree &) -> vec3 {
    const size_t ii = static_cast<size_t>(i);
    if (ii >= E.n)
      return vec3::Zero();
    const real lj = calder::get_data<real>(node_type, j, 0, data);
    vec3 Tj = calder::get_data<vec3>(node_type, j, 1, data);
    const int j0 = static_cast<int>(calder::get_data<real>(node_type, j, 2, data));
    const int j1 = static_cast<int>(calder::get_data<real>(node_type, j, 3, data));
    if (!(lj > real(0)))
      return vec3::Zero();
    real w = real(0);
    if (use_cyc) {
      const vec3 Nj =
          calder::get_data<vec3>(node_type, j, 4, data) / lj;
      const vec3 Bj =
          calder::get_data<vec3>(node_type, j, 5, data) / lj;
      const real kNj =
          calder::get_data<real>(node_type, j, 6, data) / lj;
      const real kBj =
          calder::get_data<real>(node_type, j, 7, data) / lj;
      w = edge_kernel_pair_weight(E, ii, pi, pj, Tj, lj, j0, j1, x, node_type,
                                  eps, p, use_tp_k, quad, true, *kdata, Nj, Bj,
                                  kNj, kBj);
    } else {
      w = sample_pair_weight(E, ii, pi, pj, Tj, lj, j0, j1, x, node_type, eps,
                             p, use_tp_k, quad);
    }
    if (!(w > real(0)) || !std::isfinite(w))
      return vec3::Zero();
    // Scalar kernel. ⟨T_I, T_J⟩ enters because B's edge unknown is (Δu/ℓ) T
    // (§5.2.1), not because the weight is scaled by the tangent dot.
    const real align = real(1);
    rows.row[ii].push_back(
        cov_weight_hit{j, w, node_type == calder::BRANCH, align});
    rows.sum[ii] += w;
    return vec3::Zero();
  };
  calder::integrate_over_cov_tree<vec3>(cov, ids, E.mid, bind, kernel, kernel,
                                        bh_eps, 1, cone_eps);
  return rows;
}

/// Sums of a frozen field on one level's covariance tree. Built once.
struct pyr_real {
  std::vector<real> leaf;
  std::vector<real> node;
};

struct pyr_vec3 {
  std::vector<vec3> leaf;
  std::vector<vec3> node;
};

struct pyr_mat3 {
  std::vector<mat3> leaf;
  std::vector<mat3> node;
};

struct flat_merge_op {
  uint32_t out_idx = 0;
  uint32_t left_idx = 0;
  uint32_t right_idx = 0;
};

/// Edge table plus the length pyramid and O(N) bottom-up merge schedule.
struct level_frozen {
  edge_table E;
  pyr_real ell;
  std::vector<flat_merge_op> post_ops;
  size_t n_leaf = 0;
  size_t n_internal = 0;
  bool on = false;
};

inline void add_mass_term(asawa::rod::rod &rod, real alpha_M,
                          const std::vector<vec3> &u, std::vector<vec3> &out,
                          const level_frozen *frozen = nullptr) {
  if (!(alpha_M > real(0)))
    return;
  const size_t n = std::min(u.size(), out.size());
  std::vector<real> m(n, real(0));
  const edge_table E_local = frozen ? edge_table{} : build_edges(rod);
  const edge_table &E = frozen ? frozen->E : E_local;
  for (size_t e = 0; e < E.n; ++e) {
    const real h = real(0.5) * E.ell[e];
    if (E.ep0[e] >= 0 && static_cast<size_t>(E.ep0[e]) < n)
      m[static_cast<size_t>(E.ep0[e])] += h;
    if (E.ep1[e] >= 0 && static_cast<size_t>(E.ep1[e]) < n)
      m[static_cast<size_t>(E.ep1[e])] += h;
  }
  for (size_t i = 0; i < n; ++i) {
    const real mi = (m[i] > real(0)) ? m[i] : real(1);
    out[i] += (alpha_M * mi) * u[i];
  }
}

inline void add_mass_diag(asawa::rod::rod &rod, real alpha_M,
                          std::vector<real> &d,
                          const edge_table *E_opt = nullptr) {
  if (!(alpha_M > real(0)))
    return;
  const size_t n = d.size();
  std::vector<real> m(n, real(0));
  const edge_table E_local = E_opt ? edge_table{} : build_edges(rod);
  const edge_table &E = E_opt ? *E_opt : E_local;
  for (size_t e = 0; e < E.n; ++e) {
    const real h = real(0.5) * E.ell[e];
    if (E.ep0[e] >= 0 && static_cast<size_t>(E.ep0[e]) < n)
      m[static_cast<size_t>(E.ep0[e])] += h;
    if (E.ep1[e] >= 0 && static_cast<size_t>(E.ep1[e]) < n)
      m[static_cast<size_t>(E.ep1[e])] += h;
  }
  for (size_t i = 0; i < n; ++i)
    d[i] += alpha_M * ((m[i] > real(0)) ? m[i] : real(1));
}

template <typename Datum, typename T>
inline void pyramid_field(const calder::edge_cov_tree &cov,
                          const std::vector<index_t> &ids,
                          const std::vector<T> &values, std::vector<T> &leaf,
                          std::vector<T> &node) {
  auto datum = Datum::create(ids, values);
  datum->pyramid(cov);
  leaf = datum->sorted_leaf_data();
  node = datum->node_data();
}

inline pyr_real pyramid_real(const calder::edge_cov_tree &cov,
                             const std::vector<real> &values) {
  pyr_real out;
  pyramid_field<calder::scalar_datum>(cov, edge_ordinals(values.size()), values,
                                      out.leaf, out.node);
  return out;
}

inline pyr_vec3 pyramid_vec3(const calder::edge_cov_tree &cov,
                             const std::vector<vec3> &values) {
  pyr_vec3 out;
  pyramid_field<calder::vec3_datum>(cov, edge_ordinals(values.size()), values,
                                    out.leaf, out.node);
  return out;
}

inline pyr_mat3 pyramid_mat3(const calder::edge_cov_tree &cov,
                             const std::vector<mat3> &values) {
  pyr_mat3 out;
  pyramid_field<calder::mat3_datum>(cov, edge_ordinals(values.size()), values,
                                    out.leaf, out.node);
  return out;
}

inline const edge_table &level_edges(asawa::rod::rod &rod, const level_frozen *frozen,
                                   edge_table &local) {
  if (frozen && frozen->on)
    return frozen->E;
  local = build_edges(rod);
  return local;
}

inline const pyr_real &level_lengths(const calder::edge_cov_tree &cov,
                                     const edge_table &E,
                                     const level_frozen *frozen,
                                     pyr_real &local) {
  if (frozen && frozen->on)
    return frozen->ell;
  local = pyramid_real(cov, E.ell);
  return local;
}

inline level_frozen freeze_level(asawa::rod::rod &rod,
                                 const calder::edge_cov_tree &cov) {
  level_frozen f;
  f.E = build_edges(rod);
  f.ell = pyramid_real(cov, f.E.ell);
  const auto &v = cov.view();
  f.n_leaf = v.leaf_count;
  f.n_internal = v.internal_count;
  if (f.n_leaf > 1 && v.internal_count > 0) {
    std::vector<index_t> bfs;
    bfs.reserve(v.internal_count);
    bfs.push_back(0);
    for (size_t head = 0; head < bfs.size(); ++head) {
      const index_t nid = bfs[head];
      const auto &node = v.internal_nodes[static_cast<size_t>(nid)];
      if (node.split == calder::k_null_node)
        continue;
      if (!calder::left_leaf(node))
        bfs.push_back(node.split);
      if (!calder::right_leaf(node))
        bfs.push_back(node.split + 1);
    }
    f.post_ops.reserve(bfs.size());
    for (size_t bi = bfs.size(); bi-- > 0;) {
      const index_t nid = bfs[bi];
      const auto &node = v.internal_nodes[static_cast<size_t>(nid)];
      if (node.split == calder::k_null_node)
        continue;
      const uint32_t l_idx = static_cast<uint32_t>(
          calder::left_leaf(node) ? node.start
                                  : (static_cast<index_t>(f.n_leaf) + node.split));
      const uint32_t r_idx = static_cast<uint32_t>(
          calder::right_leaf(node)
              ? node.end
              : (static_cast<index_t>(f.n_leaf) + node.split + 1));
      f.post_ops.push_back(
          flat_merge_op{static_cast<uint32_t>(f.n_leaf + static_cast<size_t>(nid)),
                        l_idx, r_idx});
    }
  }
  f.on = true;
  return f;
}

inline void compile_cov_csr(cov_weight_rows &rows, const pyr_real &ell,
                            size_t n_edges) {
  rows.row_off.assign(n_edges + 1, 0);
  size_t total = 0;
  const size_t n_leaf = ell.leaf.size();
  for (size_t i = 0; i < n_edges && i < rows.row.size(); ++i) {
    rows.row_off[i] = total;
    for (const cov_weight_hit &hit : rows.row[i]) {
      const size_t j = static_cast<size_t>(hit.j);
      const real L = hit.far
                         ? (j < ell.node.size() ? ell.node[j] : real(0))
                         : (j < ell.leaf.size() ? ell.leaf[j] : real(0));
      if (L > real(0))
        ++total;
    }
  }
  rows.row_off[n_edges] = total;
  rows.flat_target.resize(total);
  rows.flat_wdL.resize(total);
  size_t write = 0;
  for (size_t i = 0; i < n_edges && i < rows.row.size(); ++i) {
    for (const cov_weight_hit &hit : rows.row[i]) {
      const size_t j = static_cast<size_t>(hit.j);
      const real L = hit.far
                         ? (j < ell.node.size() ? ell.node[j] : real(0))
                         : (j < ell.leaf.size() ? ell.leaf[j] : real(0));
      if (!(L > real(0)))
        continue;
      rows.flat_target[write] =
          static_cast<uint32_t>(hit.far ? (n_leaf + j) : j);
      rows.flat_wdL[write] = hit.align * hit.w / L;
      ++write;
    }
  }
  rows.csr_ready = true;
}

template <typename T>
inline void build_flat_pyramid(const calder::edge_cov_tree &cov,
                               const level_frozen &frozen,
                               const std::vector<T> &leaf_unsorted,
                               std::vector<T> &flat_out) {
  const size_t n_leaf = frozen.n_leaf;
  const size_t total = n_leaf + frozen.n_internal;
  flat_out.resize(total);
  for (size_t k = 0; k < n_leaf; ++k) {
    const size_t orig = static_cast<size_t>(cov.get_index(k));
    flat_out[k] = leaf_unsorted[orig];
  }
  for (const flat_merge_op &op : frozen.post_ops)
    flat_out[op.out_idx] = flat_out[op.left_idx] + flat_out[op.right_idx];
}

/// r_I = Σ w (φ_I − align φ_J). align is 1.
/// A leaf uses φ_J. A far node uses Σ (ℓ φ) / L. `ell` is the cached length
/// pyramid. `mom` is Σ (ℓ φ) for this multiply.
inline std::vector<vec3>
apply_cov_weights(const edge_table &E, const std::vector<vec3> &phi,
                  const cov_weight_rows &rows, const pyr_real &ell,
                  const pyr_vec3 &mom) {
  const size_t n = E.n;
  std::vector<vec3> r(n, vec3::Zero());
  if (n == 0)
    return r;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (n > 128)
#endif
  for (size_t i = 0; i < n; ++i) {
    if (i >= rows.row.size())
      continue;
    const vec3 phi_i = i < phi.size() ? phi[i] : vec3::Zero();
    vec3 acc = vec3::Zero();
    for (const cov_weight_hit &hit : rows.row[i]) {
      const size_t j = static_cast<size_t>(hit.j);
      real L = real(0);
      vec3 M = vec3::Zero();
      if (hit.far) {
        if (j < ell.node.size())
          L = ell.node[j];
        if (j < mom.node.size())
          M = mom.node[j];
      } else {
        if (j < ell.leaf.size())
          L = ell.leaf[j];
        if (j < mom.leaf.size())
          M = mom.leaf[j];
      }
      if (!(L > real(0)))
        continue;
      acc += hit.w * phi_i - hit.align * (hit.w / L) * M;
    }
    r[i] = acc;
  }
  return r;
}

/// Edge residual r_I = Σ_J w_IJ (φ_I − φ_J). Opening query is the midpoint.
inline std::vector<vec3>
edge_K_diff(asawa::rod::rod &rod, const edge_table &E,
            const std::vector<vec3> &phi, real p, real l0_abs, real bh_eps,
            bool use_tp_k,
            const calder::edge_cov_tree *cov = nullptr, real cone_eps = -1,
            const cov_weight_rows *weights = nullptr,
            const edge_quad &quad = trapezoid_edge_quad(),
            bool drop_adjacent = true) {
  const size_t n = E.n;
  std::vector<vec3> r(n, vec3::Zero());
  if (n == 0)
    return r;
  if (weights && cov) {
    std::vector<vec3> phi_b = phi;
    if (phi_b.size() < n)
      phi_b.resize(n, vec3::Zero());
    std::vector<vec3> moment(n, vec3::Zero());
    for (size_t i = 0; i < n; ++i)
      moment[i] = E.ell[i] * phi_b[i];
    const pyr_vec3 mom = pyramid_vec3(*cov, moment);
    const pyr_real ell = pyramid_real(*cov, E.ell);
    return apply_cov_weights(E, phi_b, *weights, ell, mom);
  }

  std::vector<real> ell_b, ep0_b, ep1_b;
  bind_edge_lengths(E, ell_b, ep0_b, ep1_b);
  const std::vector<vec3> T_b = E.T;
  std::vector<vec3> phi_b = phi;
  if (phi_b.size() < n)
    phi_b.resize(n, vec3::Zero());
  // Pyramid sums. Slot 2 is ℓφ so a far node is Σ(ℓ φ), and lj is L.
  std::vector<vec3> moment_b(n, vec3::Zero());
  for (size_t i = 0; i < n; ++i)
    moment_b[i] = ell_b[i] * phi_b[i];
  const std::vector<vec3> &x = rod.x();
  const real eps = std::max(l0_abs, real(1e-12));
  const std::vector<index_t> ids = edge_ordinals(n);

  auto bind = [&ell_b, &T_b, &moment_b, &ep0_b, &ep1_b](
                  const std::vector<index_t> &edge_ids, calder::cov_rod_sum &sum) {
    sum.bind(calder::scalar_datum::create(edge_ids, ell_b));
    sum.bind(calder::vec3_datum::create(edge_ids, T_b));
    sum.bind(calder::vec3_datum::create(edge_ids, moment_b));
    sum.bind(calder::scalar_datum::create(edge_ids, ep0_b));
    sum.bind(calder::scalar_datum::create(edge_ids, ep1_b));
  };
  auto kernel = [&E, &phi_b, &x, &quad, p, eps, use_tp_k, drop_adjacent](
                    const index_t i, const index_t j, const vec3 &pi,
                    const vec3 &pj, const std::vector<calder::datum::ptr> &data,
                    calder::Node_Type node_type,
                    const calder::edge_cov_tree &) -> vec3 {
        const size_t ii = static_cast<size_t>(i);
        if (ii >= E.n)
          return vec3::Zero();

        const real lj = calder::get_data<real>(node_type, j, 0, data);
        vec3 Tj = calder::get_data<vec3>(node_type, j, 1, data);
        const vec3 moment_j = calder::get_data<vec3>(node_type, j, 2, data);
        const int j0 =
            static_cast<int>(calder::get_data<real>(node_type, j, 3, data));
        const int j1 =
            static_cast<int>(calder::get_data<real>(node_type, j, 4, data));
        if (!(lj > real(0)))
          return vec3::Zero();
        const real w = sample_pair_weight(E, ii, pi, pj, Tj, lj, j0, j1, x,
                                           node_type, eps, p,
                                           use_tp_k, quad, drop_adjacent);
        if (!(w > real(0)) || !std::isfinite(w))
          return vec3::Zero();
        const real align = real(1);
        // Leaf: moment/ℓ = φ. Far: moment/L = Σ(ℓ φ)/L.
        return w * phi_b[ii] - align * (w / lj) * moment_j;
      };
  calder::edge_cov_tree::ptr owned;
  const calder::edge_cov_tree *tree = cov;
  if (!tree) {
    owned = calder::build_rod_cov_tree(rod);
    tree = owned.get();
  }
  const real cone = calder::cov_cone_eps(bh_eps, cone_eps);
  return calder::integrate_over_cov_tree<vec3>(*tree, ids, E.mid, bind, kernel,
                                               kernel, bh_eps, 1, cone);
}

inline std::vector<real>
edge_K_row_sum(asawa::rod::rod &rod, const edge_table &E, real p, real l0_abs,
               real bh_eps, bool use_tp_k,
               const calder::edge_cov_tree *cov = nullptr, real cone_eps = -1,
               const cov_weight_rows *weights = nullptr,
               const edge_quad &quad = trapezoid_edge_quad()) {
  const size_t n = E.n;
  std::vector<real> S(n, real(0));
  if (n == 0)
    return S;
  if (weights) {
    for (size_t i = 0; i < n && i < weights->sum.size(); ++i)
      S[i] = weights->sum[i];
    return S;
  }

  std::vector<real> ell_b, ep0_b, ep1_b;
  bind_edge_lengths(E, ell_b, ep0_b, ep1_b);
  const std::vector<vec3> T_b = E.T;
  const std::vector<vec3> &x = rod.x();
  const real eps = std::max(l0_abs, real(1e-12));
  const std::vector<index_t> ids = edge_ordinals(n);

  auto bind = [&ell_b, &T_b, &ep0_b, &ep1_b](const std::vector<index_t> &edge_ids,
                                             calder::cov_rod_sum &sum) {
    sum.bind(calder::scalar_datum::create(edge_ids, ell_b));
    sum.bind(calder::vec3_datum::create(edge_ids, T_b));
    sum.bind(calder::scalar_datum::create(edge_ids, ep0_b));
    sum.bind(calder::scalar_datum::create(edge_ids, ep1_b));
  };
  auto kernel = [&E, &x, &quad, p, eps, use_tp_k](
                    const index_t i, const index_t j, const vec3 &pi,
                    const vec3 &pj, const std::vector<calder::datum::ptr> &data,
                    calder::Node_Type node_type,
                    const calder::edge_cov_tree &) -> vec3 {
        const size_t ii = static_cast<size_t>(i);
        if (ii >= E.n)
          return vec3::Zero();
        const real lj = calder::get_data<real>(node_type, j, 0, data);
        vec3 Tj = calder::get_data<vec3>(node_type, j, 1, data);
        const int j0 =
            static_cast<int>(calder::get_data<real>(node_type, j, 2, data));
        const int j1 =
            static_cast<int>(calder::get_data<real>(node_type, j, 3, data));
        if (!(lj > real(0)))
          return vec3::Zero();
        const real w = sample_pair_weight(E, ii, pi, pj, Tj, lj, j0, j1, x,
                                           node_type, eps, p,
                                           use_tp_k, quad);
        if (!(w > real(0)) || !std::isfinite(w))
          return vec3::Zero();
        return vec3(w, 0, 0);
      };
  calder::edge_cov_tree::ptr owned;
  const calder::edge_cov_tree *tree = cov;
  if (!tree) {
    owned = calder::build_rod_cov_tree(rod);
    tree = owned.get();
  }
  const real cone = calder::cov_cone_eps(bh_eps, cone_eps);
  const std::vector<vec3> packed = calder::integrate_over_cov_tree<vec3>(
      *tree, ids, E.mid, bind, kernel, kernel, bh_eps, 1, cone);
  for (size_t i = 0; i < n; ++i)
    S[i] = packed[i][0];
  return S;
}

/// Precompute Σ_j w_ij M_j for tensor Sobolev operators B_tensor and B0_tensor.
inline std::vector<mat3>
build_M_sum(const edge_table &E, const calder::edge_cov_tree &cov,
            const cov_weight_rows &rows, const pyr_real &ell,
            const std::vector<mat3> &M_edge) {
  const size_t n = E.n;
  std::vector<mat3> out(n, mat3::Zero());
  if (n == 0 || M_edge.size() != n)
    return out;
  std::vector<mat3> M_mom(n, mat3::Zero());
  for (size_t i = 0; i < n; ++i)
    M_mom[i] = E.ell[i] * M_edge[i];
  const pyr_mat3 M_pyr = pyramid_mat3(cov, M_mom);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (n > 128)
#endif
  for (size_t i = 0; i < n; ++i) {
    if (i >= rows.row.size())
      continue;
    mat3 acc = mat3::Zero();
    for (const cov_weight_hit &hit : rows.row[i]) {
      const size_t j = static_cast<size_t>(hit.j);
      real L = real(0);
      mat3 M = mat3::Zero();
      if (hit.far) {
        if (j < ell.node.size())
          L = ell.node[j];
        if (j < M_pyr.node.size())
          M = M_pyr.node[j];
      } else {
        if (j < ell.leaf.size())
          L = ell.leaf[j];
        if (j < M_pyr.leaf.size())
          M = M_pyr.leaf[j];
      }
      if (!(L > real(0)))
        continue;
      acc += (hit.w / L) * M;
    }
    out[i] = acc;
  }
  return out;
}

inline void matvec_B0(asawa::rod::rod &rod, const std::vector<vec3> &u, real p,
                      real l0_abs, real bh_eps, std::vector<vec3> &out,
                      const calder::edge_cov_tree *cov = nullptr,
                      real cone_eps = -1,
                      const cov_weight_rows *weights = nullptr,
                      bool drop_adjacent = true,
                      const level_frozen *frozen = nullptr,
                      const std::vector<mat3> *M_edge = nullptr,
                      const std::vector<mat3> *M_sum = nullptr) {
  edge_table local_E;
  const edge_table &E = level_edges(rod, frozen, local_E);
  const std::vector<vec3> Eu = edge_avg_E(E, u);
  const bool use_tensor = M_edge && M_edge->size() == E.n &&
                          M_sum && M_sum->size() == E.n;
  if (weights && cov && use_tensor) {
    if (frozen && frozen->on && weights->csr_ready) {
      std::vector<vec6> mom12_in(E.n, vec6::Zero());
      for (size_t i = 0; i < E.n; ++i) {
        mom12_in[i].template head<3>() = E.ell[i] * Eu[i];
        mom12_in[i].template tail<3>() = E.ell[i] * ((*M_edge)[i] * Eu[i]);
      }
      std::vector<vec6> flat12;
      build_flat_pyramid(*cov, *frozen, mom12_in, flat12);
      std::vector<vec3> r(E.n, vec3::Zero());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (E.n > 128)
#endif
      for (size_t i = 0; i < E.n; ++i) {
        const size_t beg = weights->row_off[i];
        const size_t end = weights->row_off[i + 1];
        const vec3 phi_i = Eu[i];
        vec6 acc12 = vec6::Zero();
        for (size_t h = beg; h < end; ++h)
          acc12.noalias() +=
              weights->flat_wdL[h] * flat12[weights->flat_target[h]];
        const vec3 acc1 = weights->sum[i] * phi_i - acc12.template head<3>();
        r[i] = real(0.5) *
               ((*M_edge)[i] * acc1 + (*M_sum)[i] * phi_i -
                acc12.template tail<3>());
      }
      scatter_ET(E, r, out);
      return;
    }
    std::vector<vec3> mom_in(E.n, vec3::Zero()), Mmom_in(E.n, vec3::Zero());
    for (size_t i = 0; i < E.n; ++i) {
      mom_in[i] = E.ell[i] * Eu[i];
      Mmom_in[i] = E.ell[i] * ((*M_edge)[i] * Eu[i]);
    }
    const pyr_vec3 mom = pyramid_vec3(*cov, mom_in);
    const pyr_vec3 Mmom = pyramid_vec3(*cov, Mmom_in);
    pyr_real local_ell;
    const pyr_real &ell = level_lengths(*cov, E, frozen, local_ell);
    std::vector<vec3> r(E.n, vec3::Zero());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (E.n > 128)
#endif
    for (size_t i = 0; i < E.n; ++i) {
      if (i >= weights->row.size())
        continue;
      const vec3 phi_i = Eu[i];
      vec3 acc1 = vec3::Zero();
      vec3 acc2 = vec3::Zero();
      for (const cov_weight_hit &hit : weights->row[i]) {
        const size_t j = static_cast<size_t>(hit.j);
        real L = real(0);
        vec3 M1 = vec3::Zero(), M2 = vec3::Zero();
        if (hit.far) {
          if (j < ell.node.size())
            L = ell.node[j];
          if (j < mom.node.size())
            M1 = mom.node[j];
          if (j < Mmom.node.size())
            M2 = Mmom.node[j];
        } else {
          if (j < ell.leaf.size())
            L = ell.leaf[j];
          if (j < mom.leaf.size())
            M1 = mom.leaf[j];
          if (j < Mmom.leaf.size())
            M2 = Mmom.leaf[j];
        }
        if (!(L > real(0)))
          continue;
        acc1 += hit.w * phi_i - hit.align * (hit.w / L) * M1;
        acc2 += hit.align * (hit.w / L) * M2;
      }
      r[i] = real(0.5) * ((*M_edge)[i] * acc1 + (*M_sum)[i] * phi_i - acc2);
    }
    scatter_ET(E, r, out);
    return;
  }
  if (weights && cov) {
    std::vector<vec3> moment(E.n, vec3::Zero());
    for (size_t i = 0; i < E.n; ++i)
      moment[i] = E.ell[i] * Eu[i];
    if (frozen && frozen->on && weights->csr_ready) {
      std::vector<vec3> flat_mom;
      build_flat_pyramid(*cov, *frozen, moment, flat_mom);
      std::vector<vec3> r(E.n, vec3::Zero());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (E.n > 128)
#endif
      for (size_t i = 0; i < E.n; ++i) {
        const size_t beg = weights->row_off[i];
        const size_t end = weights->row_off[i + 1];
        vec3 acc_m = vec3::Zero();
        for (size_t h = beg; h < end; ++h)
          acc_m += weights->flat_wdL[h] * flat_mom[weights->flat_target[h]];
        r[i] = weights->sum[i] * Eu[i] - acc_m;
      }
      scatter_ET(E, r, out);
      return;
    }
    const pyr_vec3 mom = pyramid_vec3(*cov, moment);
    pyr_real local_ell;
    const pyr_real &ell = level_lengths(*cov, E, frozen, local_ell);
    const std::vector<vec3> r =
        apply_cov_weights(E, Eu, *weights, ell, mom);
    scatter_ET(E, r, out);
    return;
  }
  const std::vector<vec3> r =
      edge_K_diff(rod, E, Eu, p, l0_abs, bh_eps, /*use_tp_k=*/true,
                  cov, cone_eps, weights, trapezoid_edge_quad(), drop_adjacent);
  scatter_ET(E, r, out);
}

inline void matvec_B(asawa::rod::rod &rod, const std::vector<vec3> &u, real p,
                     real l0_abs, real bh_eps, std::vector<vec3> &out,
                     const calder::edge_cov_tree *cov = nullptr,
                     real cone_eps = -1,
                     const cov_weight_rows *weights = nullptr,
                     bool drop_adjacent = true,
                     const level_frozen *frozen = nullptr,
                     const std::vector<mat3> *M_edge = nullptr,
                     const std::vector<mat3> *M_sum = nullptr) {
  edge_table local_E;
  const edge_table &E = level_edges(rod, frozen, local_E);
  const std::vector<vec3> slope = edge_diff_D(E, u);
  out.assign(E.n_vert, vec3::Zero());
  const bool use_tensor = M_edge && M_edge->size() == E.n &&
                          M_sum && M_sum->size() == E.n;
  if (weights && cov && use_tensor) {
    if (frozen && frozen->on && weights->csr_ready) {
      using mat36 = Eigen::Matrix<real, 3, 6>;
      std::vector<mat36> mom12_in(E.n, mat36::Zero());
      for (size_t i = 0; i < E.n; ++i) {
        const vec3 Ms = (*M_edge)[i] * slope[i];
        const vec3 wT = E.ell[i] * E.T[i];
        for (int c = 0; c < 3; ++c) {
          mom12_in[i].col(c) = slope[i][c] * wT;
          mom12_in[i].col(3 + c) = Ms[c] * wT;
        }
      }
      std::vector<mat36> flat12;
      build_flat_pyramid(*cov, *frozen, mom12_in, flat12);
      std::vector<vec3> g_edge(E.n, vec3::Zero());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (E.n > 128)
#endif
      for (size_t i = 0; i < E.n; ++i) {
        const size_t beg = weights->row_off[i];
        const size_t end = weights->row_off[i + 1];
        mat36 M12_acc = mat36::Zero();
        for (size_t h = beg; h < end; ++h)
          M12_acc.noalias() +=
              weights->flat_wdL[h] * flat12[weights->flat_target[h]];
        const vec3 Ti = E.T[i];
        const vec6 t12 = M12_acc.transpose() * Ti;
        const vec3 acc1 = weights->sum[i] * slope[i] - t12.template head<3>();
        const vec3 acc2 = t12.template tail<3>();
        g_edge[i] =
            real(0.5) *
            ((*M_edge)[i] * acc1 + (*M_sum)[i] * slope[i] - acc2) / E.ell[i];
      }
      for (size_t i = 0; i < E.n; ++i) {
        out[static_cast<size_t>(E.ep0[i])] -= g_edge[i];
        out[static_cast<size_t>(E.ep1[i])] += g_edge[i];
      }
      return;
    }
    std::vector<mat3> mom1_in(E.n, mat3::Zero()), mom2_in(E.n, mat3::Zero());
    for (size_t i = 0; i < E.n; ++i) {
      const vec3 Ms = (*M_edge)[i] * slope[i];
      for (int c = 0; c < 3; ++c) {
        mom1_in[i].col(c) = slope[i][c] * E.ell[i] * E.T[i];
        mom2_in[i].col(c) = Ms[c] * E.ell[i] * E.T[i];
      }
    }
    const pyr_mat3 mom1 = pyramid_mat3(*cov, mom1_in);
    const pyr_mat3 mom2 = pyramid_mat3(*cov, mom2_in);
    pyr_real local_ell;
    const pyr_real &ell = level_lengths(*cov, E, frozen, local_ell);
    std::vector<vec3> g_edge(E.n, vec3::Zero());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (E.n > 128)
#endif
    for (size_t i = 0; i < E.n; ++i) {
      if (i >= weights->row.size())
        continue;
      vec3 acc1 = vec3::Zero(), acc2 = vec3::Zero();
      for (const cov_weight_hit &hit : weights->row[i]) {
        const size_t j = static_cast<size_t>(hit.j);
        real L = real(0);
        mat3 M1 = mat3::Zero(), M2 = mat3::Zero();
        if (hit.far) {
          if (j < ell.node.size())
            L = ell.node[j];
          if (j < mom1.node.size())
            M1 = mom1.node[j];
          if (j < mom2.node.size())
            M2 = mom2.node[j];
        } else {
          if (j < ell.leaf.size())
            L = ell.leaf[j];
          if (j < mom1.leaf.size())
            M1 = mom1.leaf[j];
          if (j < mom2.leaf.size())
            M2 = mom2.leaf[j];
        }
        if (!(L > real(0)))
          continue;
        acc1 += hit.w * slope[i] -
                hit.align * (hit.w / L) * (M1.transpose() * E.T[i]);
        acc2 += hit.align * (hit.w / L) * (M2.transpose() * E.T[i]);
      }
      g_edge[i] =
          real(0.5) *
          ((*M_edge)[i] * acc1 + (*M_sum)[i] * slope[i] - acc2) / E.ell[i];
    }
    for (size_t i = 0; i < E.n; ++i) {
      out[static_cast<size_t>(E.ep0[i])] -= g_edge[i];
      out[static_cast<size_t>(E.ep1[i])] += g_edge[i];
    }
    return;
  }
  // §5.2.1–5.2.2: each coordinate is its own scalar, lifted by T. Eq. 19
  // copies that scalar operator onto x, y, and z. One mat3 pyramid carries
  // all three moments; the length pyramid is the cached one.
  if (weights && cov) {
    std::vector<mat3> moment(E.n, mat3::Zero());
    for (size_t i = 0; i < E.n; ++i) {
      for (int c = 0; c < 3; ++c)
        moment[i].col(c) = slope[i][c] * E.ell[i] * E.T[i];
    }
    if (frozen && frozen->on && weights->csr_ready) {
      std::vector<mat3> flat_mom;
      build_flat_pyramid(*cov, *frozen, moment, flat_mom);
      std::vector<vec3> g_edge(E.n, vec3::Zero());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (E.n > 128)
#endif
      for (size_t i = 0; i < E.n; ++i) {
        const size_t beg = weights->row_off[i];
        const size_t end = weights->row_off[i + 1];
        mat3 M_acc = mat3::Zero();
        for (size_t h = beg; h < end; ++h)
          M_acc.noalias() += weights->flat_wdL[h] * flat_mom[weights->flat_target[h]];
        const vec3 Ti = E.T[i];
        const real t2 = Ti.squaredNorm();
        g_edge[i] = (weights->sum[i] * t2 * slope[i] - M_acc.transpose() * Ti) /
                    E.ell[i];
      }
      for (size_t i = 0; i < E.n; ++i) {
        out[static_cast<size_t>(E.ep0[i])] -= g_edge[i];
        out[static_cast<size_t>(E.ep1[i])] += g_edge[i];
      }
      return;
    }
    const pyr_mat3 mom = pyramid_mat3(*cov, moment);
    pyr_real local_ell;
    const pyr_real &ell = level_lengths(*cov, E, frozen, local_ell);
    std::vector<vec3> g_edge(E.n, vec3::Zero());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (E.n > 128)
#endif
    for (size_t i = 0; i < E.n; ++i) {
      if (i >= weights->row.size())
        continue;
      const vec3 Ti = E.T[i];
      const real t2 = Ti.squaredNorm();
      const vec3 base_slope = t2 * slope[i];
      vec3 acc = vec3::Zero();
      for (const cov_weight_hit &hit : weights->row[i]) {
        const size_t j = static_cast<size_t>(hit.j);
        real L = real(0);
        mat3 M = mat3::Zero();
        if (hit.far) {
          if (j < ell.node.size())
            L = ell.node[j];
          if (j < mom.node.size())
            M = mom.node[j];
        } else {
          if (j < ell.leaf.size())
            L = ell.leaf[j];
          if (j < mom.leaf.size())
            M = mom.leaf[j];
        }
        if (!(L > real(0)))
          continue;
        acc += hit.w * base_slope - hit.align * (hit.w / L) * (M.transpose() * Ti);
      }
      g_edge[i] = acc / E.ell[i];
    }
    for (size_t i = 0; i < E.n; ++i) {
      out[static_cast<size_t>(E.ep0[i])] -= g_edge[i];
      out[static_cast<size_t>(E.ep1[i])] += g_edge[i];
    }
    return;
  }
  for (int c = 0; c < 3; ++c) {
    std::vector<vec3> phi(E.n, vec3::Zero());
    for (size_t i = 0; i < E.n; ++i)
      phi[i] = slope[i][c] * E.T[i];
    const std::vector<vec3> r =
        edge_K_diff(rod, E, phi, p, l0_abs, bh_eps, /*use_tp_k=*/false, cov,
                    cone_eps, weights, trapezoid_edge_quad(), drop_adjacent);
    for (size_t i = 0; i < E.n; ++i) {
      const real s = E.T[i].dot(r[i]) / E.ell[i];
      out[static_cast<size_t>(E.ep0[i])][c] -= s;
      out[static_cast<size_t>(E.ep1[i])][c] += s;
    }
  }
}

inline void matvec_A(asawa::rod::rod &rod, real alpha_B, real alpha_0, real p,
                     real l0_abs, real bh_eps, const std::vector<vec3> &u,
                     std::vector<vec3> &out,
                     const calder::edge_cov_tree *cov = nullptr,
                     real cone_eps = -1, const cov_weight_rows *wB = nullptr,
                     const cov_weight_rows *wB0 = nullptr,
                     bool drop_adjacent = true,
                     const level_frozen *frozen = nullptr,
                     const std::vector<mat3> *M_edge = nullptr,
                     const std::vector<mat3> *M_sumB = nullptr,
                     const std::vector<mat3> *M_sum0 = nullptr,
                     real alpha_M = 0) {
  const size_t n = u.size();
  out.assign(n, vec3::Zero());

  if (alpha_0 != real(0)) {
    std::vector<vec3> B0u;
    matvec_B0(rod, u, p, l0_abs, bh_eps, B0u, cov, cone_eps, wB0,
              drop_adjacent, frozen, M_edge, M_sum0);
    for (size_t i = 0; i < n; ++i)
      out[i] += alpha_0 * B0u[i];
  }
  if (alpha_B != real(0)) {
    std::vector<vec3> Bu;
    matvec_B(rod, u, p, l0_abs, bh_eps, Bu, cov, cone_eps, wB, drop_adjacent,
             frozen, M_edge, M_sumB);
    for (size_t i = 0; i < n; ++i)
      out[i] += alpha_B * Bu[i];
  }
  if (alpha_M > real(0))
    add_mass_term(rod, alpha_M, u, out, frozen);
}

/// All-pairs leaf kernel. Same midpoint weight as a leaves-only tree walk,
/// without building or walking a covariance tree.
inline std::vector<vec3>
edge_K_diff_dense(const edge_table &E, const std::vector<vec3> &phi,
                  const std::vector<vec3> &x, real p, real l0_abs,
                  bool use_tp_k, bool drop_adjacent = true,
                  const sobolev_edge_kernel_data *kdata = nullptr) {
  const size_t n = E.n;
  std::vector<vec3> r(n, vec3::Zero());
  if (n == 0)
    return r;
  const real eps = std::max(l0_abs, real(1e-12));
  const edge_quad quad = trapezoid_edge_quad();
  const bool use_cyc =
      kdata && kdata->active && kdata->N.size() == n && kdata->B.size() == n &&
      kdata->kappaN.size() == n && kdata->kappaB.size() == n;
  for (size_t i = 0; i < n; ++i) {
    const vec3 phi_i = i < phi.size() ? phi[i] : vec3::Zero();
    vec3 acc = vec3::Zero();
    for (size_t j = 0; j < n; ++j) {
      const real w = use_cyc
                         ? edge_kernel_pair_weight(
                               E, i, E.mid[i], E.mid[j], E.T[j], E.ell[j],
                               E.ep0[j], E.ep1[j], x, calder::LEAF, eps, p,
                               use_tp_k, quad, drop_adjacent, *kdata,
                               kdata->N[j], kdata->B[j], kdata->kappaN[j],
                               kdata->kappaB[j])
                         : sample_pair_weight(
                               E, i, E.mid[i], E.mid[j], E.T[j], E.ell[j],
                               E.ep0[j], E.ep1[j], x, calder::LEAF, eps, p,
                               use_tp_k, quad, drop_adjacent);
      if (!(w > real(0)) || !std::isfinite(w))
        continue;
      const vec3 phi_j = j < phi.size() ? phi[j] : vec3::Zero();
      acc += w * (phi_i - phi_j);
    }
    r[i] = acc;
  }
  return r;
}

inline void matvec_B0_dense(asawa::rod::rod &rod, const std::vector<vec3> &u,
                            real p, real l0_abs, std::vector<vec3> &out,
                            bool drop_adjacent = true,
                            const std::vector<mat3> *M_edge = nullptr,
                            const sobolev_edge_kernel_data *kdata = nullptr) {
  const edge_table E = build_edges(rod);
  const std::vector<vec3> Eu = edge_avg_E(E, u);
  const bool use_cyc =
      kdata && kdata->active && kdata->N.size() == E.n &&
      kdata->B.size() == E.n && kdata->kappaN.size() == E.n &&
      kdata->kappaB.size() == E.n;
  if (M_edge && M_edge->size() == E.n) {
    std::vector<vec3> r(E.n, vec3::Zero());
    const real eps = std::max(l0_abs, real(1e-12));
    const edge_quad quad = trapezoid_edge_quad();
    const auto &x = rod.x();
    for (size_t i = 0; i < E.n; ++i) {
      vec3 acc = vec3::Zero();
      for (size_t j = 0; j < E.n; ++j) {
        const real w =
            use_cyc
                ? edge_kernel_pair_weight(
                      E, i, E.mid[i], E.mid[j], E.T[j], E.ell[j], E.ep0[j],
                      E.ep1[j], x, calder::LEAF, eps, p, /*use_b0=*/true,
                      quad, drop_adjacent, *kdata, kdata->N[j], kdata->B[j],
                      kdata->kappaN[j], kdata->kappaB[j])
                : sample_pair_weight(
                      E, i, E.mid[i], E.mid[j], E.T[j], E.ell[j], E.ep0[j],
                      E.ep1[j], x, calder::LEAF, eps, p, /*use_tp_k=*/true,
                      quad, drop_adjacent);
        if (!(w > real(0)) || !std::isfinite(w))
          continue;
        acc += w * (real(0.5) * ((*M_edge)[i] + (*M_edge)[j])) * (Eu[i] - Eu[j]);
      }
      r[i] = acc;
    }
    scatter_ET(E, r, out);
    return;
  }
  const std::vector<vec3> r =
      edge_K_diff_dense(E, Eu, rod.x(), p, l0_abs, /*use_tp_k=*/true,
                        drop_adjacent, kdata);
  scatter_ET(E, r, out);
}

inline void matvec_B_dense(asawa::rod::rod &rod, const std::vector<vec3> &u,
                           real p, real l0_abs, std::vector<vec3> &out,
                           bool drop_adjacent = true,
                           const std::vector<mat3> *M_edge = nullptr,
                           const sobolev_edge_kernel_data *kdata = nullptr) {
  const edge_table E = build_edges(rod);
  const std::vector<vec3> slope = edge_diff_D(E, u);
  out.assign(E.n_vert, vec3::Zero());
  const bool use_cyc =
      kdata && kdata->active && kdata->N.size() == E.n &&
      kdata->B.size() == E.n && kdata->kappaN.size() == E.n &&
      kdata->kappaB.size() == E.n;
  if (M_edge && M_edge->size() == E.n) {
    const real eps = std::max(l0_abs, real(1e-12));
    const edge_quad quad = trapezoid_edge_quad();
    const auto &x = rod.x();
    for (size_t i = 0; i < E.n; ++i) {
      vec3 acc = vec3::Zero();
      for (size_t j = 0; j < E.n; ++j) {
        const real w =
            use_cyc
                ? edge_kernel_pair_weight(
                      E, i, E.mid[i], E.mid[j], E.T[j], E.ell[j], E.ep0[j],
                      E.ep1[j], x, calder::LEAF, eps, p, /*use_b0=*/false,
                      quad, drop_adjacent, *kdata, kdata->N[j], kdata->B[j],
                      kdata->kappaN[j], kdata->kappaB[j])
                : sample_pair_weight(
                      E, i, E.mid[i], E.mid[j], E.T[j], E.ell[j], E.ep0[j],
                      E.ep1[j], x, calder::LEAF, eps, p, /*use_tp_k=*/false,
                      quad, drop_adjacent);
        if (!(w > real(0)) || !std::isfinite(w))
          continue;
        const real tdot = E.T[i].dot(E.T[j]);
        acc += w * (real(0.5) * ((*M_edge)[i] + (*M_edge)[j])) *
               (slope[i] - tdot * slope[j]);
      }
      const vec3 gs = acc / E.ell[i];
      out[static_cast<size_t>(E.ep0[i])] -= gs;
      out[static_cast<size_t>(E.ep1[i])] += gs;
    }
    return;
  }
  for (int c = 0; c < 3; ++c) {
    std::vector<vec3> phi(E.n, vec3::Zero());
    for (size_t i = 0; i < E.n; ++i)
      phi[i] = slope[i][c] * E.T[i];
    const std::vector<vec3> r =
        edge_K_diff_dense(E, phi, rod.x(), p, l0_abs, /*use_tp_k=*/false,
                          drop_adjacent, kdata);
    for (size_t i = 0; i < E.n; ++i) {
      const real s = E.T[i].dot(r[i]) / E.ell[i];
      out[static_cast<size_t>(E.ep0[i])][c] -= s;
      out[static_cast<size_t>(E.ep1[i])][c] += s;
    }
  }
}

inline void matvec_A_dense(asawa::rod::rod &rod, real alpha_B, real alpha_0,
                           real p, real l0_abs, const std::vector<vec3> &u,
                           std::vector<vec3> &out, bool drop_adjacent = true,
                           const std::vector<mat3> *M_edge = nullptr,
                           real alpha_M = 0,
                           const sobolev_edge_kernel_data *kdata = nullptr) {
  const size_t n = u.size();
  out.assign(n, vec3::Zero());
  if (alpha_0 != real(0)) {
    std::vector<vec3> B0u;
    matvec_B0_dense(rod, u, p, l0_abs, B0u, drop_adjacent, M_edge, kdata);
    for (size_t i = 0; i < n; ++i)
      out[i] += alpha_0 * B0u[i];
  }
  if (alpha_B != real(0)) {
    std::vector<vec3> Bu;
    matvec_B_dense(rod, u, p, l0_abs, Bu, drop_adjacent, M_edge, kdata);
    for (size_t i = 0; i < n; ++i)
      out[i] += alpha_B * Bu[i];
  }
  if (alpha_M > real(0))
    add_mass_term(rod, alpha_M, u, out);
}

inline std::vector<real> jacobi_diag(
    asawa::rod::rod &rod, real alpha_B, real alpha_0, real p, real l0_abs,
    real bh_eps, const calder::edge_cov_tree *cov = nullptr,
    real cone_eps = -1, const cov_weight_rows *wB = nullptr,
    const cov_weight_rows *wB0 = nullptr,
    const std::vector<mat3> *M_edge = nullptr,
    const std::vector<mat3> *M_sumB = nullptr,
    const std::vector<mat3> *M_sum0 = nullptr,
    real alpha_M = 0) {
  const size_t n = rod.corner_count();
  std::vector<real> d(n, real(0));

  const edge_table E = build_edges(rod);
  const bool use_m0 = M_edge && M_edge->size() == E.n && M_sum0 && M_sum0->size() == E.n;
  const bool use_mB = M_edge && M_edge->size() == E.n && M_sumB && M_sumB->size() == E.n;

  if (alpha_0 != real(0)) {
    const auto S0 =
        edge_K_row_sum(rod, E, p, l0_abs, bh_eps, /*use_tp_k=*/true,
                       cov, cone_eps, wB0);
    for (size_t i = 0; i < E.n; ++i) {
      // E and Eᵀ each contribute 1/2, so the vertex diagonal is a quarter of the
      // edge row sum (Eq. 31).
      const real s_eff = use_m0
          ? real(0.5) * (S0[i] * (*M_edge)[i] + (*M_sum0)[i]).diagonal().maxCoeff()
          : S0[i];
      const real lump = real(0.25) * alpha_0 * std::max(s_eff, real(0));
      d[static_cast<size_t>(E.ep0[i])] += lump;
      d[static_cast<size_t>(E.ep1[i])] += lump;
    }
  }
  if (alpha_B != real(0)) {
    const auto SB = edge_K_row_sum(rod, E, p, l0_abs, bh_eps,
                                   /*use_tp_k=*/false, cov, cone_eps, wB);
    for (size_t i = 0; i < E.n; ++i) {
      const real inv_l2 = real(1) / (E.ell[i] * E.ell[i]);
      const real s_eff = use_mB
          ? real(0.5) * (SB[i] * (*M_edge)[i] + (*M_sumB)[i]).diagonal().maxCoeff()
          : SB[i];
      const real lump = alpha_B * std::max(s_eff, real(0)) * inv_l2;
      d[static_cast<size_t>(E.ep0[i])] += lump;
      d[static_cast<size_t>(E.ep1[i])] += lump;
    }
  }
  if (alpha_M > real(0))
    add_mass_diag(rod, alpha_M, d, &E);
  for (real &x : d)
    x = std::max(x, real(1e-12));
  return d;
}

struct paper_tp_eval {
  real energy = 0;
  std::vector<vec3> grad;
};

/// One vertex of the reference tangent-point energy. `T` is the unit sum of
/// the oriented incident edge tangents. `dual` is the average incident length.
struct tpe_vertex {
  vec3 T = vec3::Zero();
  real dual = 0;
  int prev = -1;
  int next = -1;
  int deg = 0;
};

inline std::vector<tpe_vertex> tpe_vertices(const asawa::rod::rod &rod) {
  const auto &x = rod.x();
  const size_t n = x.size();
  std::vector<tpe_vertex> V(n);
  for (size_t i = 0; i < n; ++i) {
    const int ip = static_cast<int>(rod.prev(asawa::rod::corner_id(static_cast<int>(i))));
    const int in = static_cast<int>(rod.next(asawa::rod::corner_id(static_cast<int>(i))));
    tpe_vertex v;
    v.prev = ip;
    v.next = in;
    vec3 sum = vec3::Zero();
    real len = 0;
    if (ip >= 0 && static_cast<size_t>(ip) < n) {
      const vec3 e = x[i] - x[static_cast<size_t>(ip)];
      const real L = e.norm();
      if (L > real(1e-12)) {
        sum += e / L;
        len += L;
        ++v.deg;
      }
    }
    if (in >= 0 && static_cast<size_t>(in) < n && in != ip) {
      const vec3 e = x[static_cast<size_t>(in)] - x[i];
      const real L = e.norm();
      if (L > real(1e-12)) {
        sum += e / L;
        len += L;
        ++v.deg;
      }
    }
    if (v.deg > 0) {
      v.dual = len / real(v.deg);
      if (sum.squaredNorm() > real(1e-24))
        v.T = sum.normalized();
    }
    V[i] = v;
  }
  return V;
}

/// tpe_Kf_pts. `d` is x_i − x_j. Tangent is unit. No ε.
inline real tpe_kf(const vec3 &d, const vec3 &T, real alpha, real beta) {
  if (d.squaredNorm() < real(1e-24) || T.squaredNorm() < real(1e-24))
    return real(0);
  const vec3 n = d - T * T.dot(d);
  const real rn = n.norm();
  const real r = d.norm();
  if (!(rn > real(0)) || !(r > real(0)))
    return real(0);
  return std::pow(rn, alpha) / std::pow(r, beta);
}

struct energy_scatter {
  real e = 0;
  int n = 0;
  int v[4] = {-1, -1, -1, -1};
  vec3 g0 = vec3::Zero();
  vec3 g1 = vec3::Zero();
  vec3 g2 = vec3::Zero();
  vec3 g3 = vec3::Zero();
};

using tpe_mat3 = Eigen::Matrix<real, 3, 3>;

/// Unit edge tangent (head − tail) / ℓ, differentiated wrt the tail (0) or head (1).
inline tpe_mat3 tpe_dT_edge(const vec3 &tail, const vec3 &head, int wrt_head) {
  const vec3 e = head - tail;
  const real L = e.norm();
  tpe_mat3 Z = tpe_mat3::Zero();
  if (!(L > real(1e-12)))
    return Z;
  const vec3 t = e / L;
  tpe_mat3 dT = (tpe_mat3::Identity() - t * t.transpose()) / L;
  if (!wrt_head)
    dT = -dT;
  return dT;
}

/// Derivative of the vertex tangent at `i` with respect to corner `wrt`.
inline tpe_mat3 tpe_dT(const std::vector<vec3> &x, const tpe_vertex &v, int i,
                       int wrt) {
  tpe_mat3 dsum = tpe_mat3::Zero();
  vec3 sum = vec3::Zero();
  if (v.prev >= 0) {
    const vec3 e = x[static_cast<size_t>(i)] - x[static_cast<size_t>(v.prev)];
    if (e.norm() > real(1e-12)) {
      sum += e.normalized();
      if (wrt == i)
        dsum += tpe_dT_edge(x[static_cast<size_t>(v.prev)],
                            x[static_cast<size_t>(i)], 1);
      if (wrt == v.prev)
        dsum += tpe_dT_edge(x[static_cast<size_t>(v.prev)],
                            x[static_cast<size_t>(i)], 0);
    }
  }
  if (v.next >= 0 && v.next != v.prev) {
    const vec3 e = x[static_cast<size_t>(v.next)] - x[static_cast<size_t>(i)];
    if (e.norm() > real(1e-12)) {
      sum += e.normalized();
      if (wrt == v.next)
        dsum += tpe_dT_edge(x[static_cast<size_t>(i)],
                            x[static_cast<size_t>(v.next)], 1);
      if (wrt == i)
        dsum += tpe_dT_edge(x[static_cast<size_t>(i)],
                            x[static_cast<size_t>(v.next)], 0);
    }
  }
  const real ns = sum.norm();
  if (!(ns > real(1e-12)))
    return tpe_mat3::Zero();
  const vec3 u = sum / ns;
  const tpe_mat3 P = (tpe_mat3::Identity() - u * u.transpose()) / ns;
  return P * dsum;
}

/// Derivative of dual length at `i` with respect to corner `wrt`.
inline vec3 tpe_d_dual(const std::vector<vec3> &x, const tpe_vertex &v, int i,
                       int wrt) {
  if (v.deg <= 0)
    return vec3::Zero();
  vec3 g = vec3::Zero();
  if (v.prev >= 0) {
    const vec3 e = x[static_cast<size_t>(i)] - x[static_cast<size_t>(v.prev)];
    const real L = e.norm();
    if (L > real(1e-12)) {
      const vec3 t = e / L;
      if (wrt == i)
        g += t;
      if (wrt == v.prev)
        g -= t;
    }
  }
  if (v.next >= 0 && v.next != v.prev) {
    const vec3 e = x[static_cast<size_t>(v.next)] - x[static_cast<size_t>(i)];
    const real L = e.norm();
    if (L > real(1e-12)) {
      const vec3 t = e / L;
      if (wrt == i)
        g -= t;
      if (wrt == v.next)
        g += t;
    }
  }
  return g / real(v.deg);
}

/// One ordered pair E(i, j) = dual_i * m_j * k(T_i, x_i − p_j).
/// `jcorner < 0` freezes the partner (a Barnes–Hut cluster) and optionally
/// records the cluster adjoints `(adj_x_out, adj_m_out)` for top-down
/// COM/mass reaction distribution onto leaf vertices.
inline void tpe_accum_pair(const std::vector<vec3> &x,
                           const std::vector<tpe_vertex> &V, int i,
                           int jcorner, const vec3 &pj, real mj, real alpha,
                           real beta, real &energy, std::vector<vec3> &grad,
                           vec3 *adj_x_out = nullptr,
                           real *adj_m_out = nullptr) {
  if (i < 0 || static_cast<size_t>(i) >= V.size())
    return;
  const tpe_vertex &vi = V[static_cast<size_t>(i)];
  if (vi.deg <= 0 || vi.deg > 2 || vi.T.squaredNorm() < real(1e-24))
    return;
  if (!(vi.dual > real(0)) || !(mj > real(0)))
    return;
  const vec3 d = x[static_cast<size_t>(i)] - pj;
  const real r = d.norm();
  const vec3 n = d - vi.T * vi.T.dot(d);
  const real rn = n.norm();
  if (!(r > real(1e-12)) || !(rn > real(1e-14)))
    return;
  const real A = std::pow(rn, alpha);
  const real B = std::pow(r, beta);
  const real k = A / B;
  const real li = vi.dual;
  energy += li * mj * k;

  const real rn_am2 = std::pow(rn, alpha - real(2));
  const real r_bm2 = std::pow(r, beta - real(2));
  const vec3 dA_dd = alpha * rn_am2 * n;
  const vec3 dB_dd = beta * r_bm2 * d;
  const vec3 dk_dd = (dA_dd * B - A * dB_dd) / (B * B);
  const vec3 gT = (-alpha * rn_am2 * d.dot(vi.T) * n) / B;

  int touch[6] = {i, vi.prev, vi.next, -1, -1, -1};
  int ntouch = 3;
  if (jcorner >= 0) {
    const tpe_vertex &vj = V[static_cast<size_t>(jcorner)];
    touch[3] = jcorner;
    touch[4] = vj.prev;
    touch[5] = vj.next;
    ntouch = 6;
  } else if (adj_x_out || adj_m_out) {
    // E_far = li * M * k(T_i, x_i - COM), COM = (Σ m_c x_c)/M, M = Σ m_c.
    // ∂E/∂x_c = m_c * (-li * dk_dd); ∂E/∂m_c = (li*k - a·COM) + a·x_c.
    const vec3 a = -li * dk_dd;
    if (a.allFinite()) {
      if (adj_x_out)
        *adj_x_out += a;
      if (adj_m_out) {
        const real b = li * k - a.dot(pj);
        if (std::isfinite(b))
          *adj_m_out += b;
      }
    }
  }
  for (int t = 0; t < ntouch; ++t) {
    const int w = touch[t];
    if (w < 0 || static_cast<size_t>(w) >= grad.size())
      continue;
    bool seen = false;
    for (int s = 0; s < t; ++s)
      if (touch[s] == w)
        seen = true;
    if (seen)
      continue;
    vec3 dk = tpe_dT(x, vi, i, w).transpose() * gT;
    if (w == i)
      dk += dk_dd;
    if (jcorner >= 0 && w == jcorner)
      dk -= dk_dd;
    const vec3 dli = tpe_d_dual(x, vi, i, w);
    vec3 dlj = vec3::Zero();
    if (jcorner >= 0)
      dlj = tpe_d_dual(x, V[static_cast<size_t>(jcorner)], jcorner, w);
    const vec3 ge = dli * (mj * k) + dlj * (li * k) + (li * mj) * dk;
    if (ge.allFinite())
      grad[static_cast<size_t>(w)] += ge;
  }
}

/// Vertex tangent-point energy. The visitor is Calder's Barnes–Hut walk on
/// vertex positions. bh_eps ≤ 0 never opens, so every partner is a vertex.
/// A far node is one partner at the dual-length center of mass, with mass
/// equal to the sum of dual lengths, plus exact top-down COM/mass reaction
/// onto cluster vertices.
inline paper_tp_eval eval_paper_tp(asawa::rod::rod &rod, real alpha, real beta,
                                   real bh_eps) {
  paper_tp_eval out;
  const std::vector<vec3> &x = rod.x();
  const size_t n = x.size();
  out.grad.assign(n, vec3::Zero());
  if (n < 2)
    return out;
  const std::vector<tpe_vertex> V = tpe_vertices(rod);

  std::vector<int> live;
  live.reserve(n);
  for (size_t i = 0; i < n; ++i)
    if (V[i].deg > 0)
      live.push_back(static_cast<int>(i));
  const size_t m = live.size();
  if (m < 2)
    return out;

  std::vector<vec3> pos(m);
  std::vector<real> mass(m);
  std::vector<vec3> mx(m), mT(m);
  std::vector<index_t> ids(m), adj(m);
  for (size_t k = 0; k < m; ++k) {
    const int c = live[k];
    pos[k] = x[static_cast<size_t>(c)];
    mass[k] = V[static_cast<size_t>(c)].dual;
    mx[k] = mass[k] * pos[k];
    mT[k] = mass[k] * V[static_cast<size_t>(c)].T;
    ids[k] = static_cast<index_t>(k);
    adj[k] = static_cast<index_t>(k);
  }

  calder::T1::ptr tree = calder::T1::create(adj, pos, 12);
  if (!tree || tree->internal_count() == 0)
    return out;

  calder::fast_summation<calder::T1> sum(*tree);
  sum.bind(calder::scalar_datum::create(ids, mass));
  sum.bind(calder::vec3_datum::create(ids, mx));
  sum.bind(calder::vec3_datum::create(ids, mT));
  for (auto &d : sum.__data)
    d->pyramid(*tree);

  const auto &data = sum.__data;
  const size_t ni = tree->internal_count();
  std::vector<vec3> node_adj_x(ni, vec3::Zero());
  std::vector<real> node_adj_m(ni, real(0));
  real energy = 0;
#pragma omp parallel
  {
    std::vector<vec3> lg(n, vec3::Zero());
    std::vector<vec3> lnode_adj_x(ni, vec3::Zero());
    std::vector<real> lnode_adj_m(ni, real(0));
    real le = 0;
#pragma omp for
    for (int k = 0; k < static_cast<int>(m); ++k) {
      const int ic = live[static_cast<size_t>(k)];
      calder::traverse_bh_opening(
          *tree, static_cast<index_t>(k), pos[static_cast<size_t>(k)], bh_eps,
          [&](index_t node_id, index_t, const vec3 &) {
            const real M =
                calder::get_data<real>(calder::BRANCH, node_id, 0, data);
            if (!(M > real(0)))
              return;
            const vec3 COM =
                calder::get_data<vec3>(calder::BRANCH, node_id, 1, data) / M;
            const size_t nid = static_cast<size_t>(node_id);
            tpe_accum_pair(x, V, ic, -1, COM, M, alpha, beta, le, lg,
                           &lnode_adj_x[nid], &lnode_adj_m[nid]);
          },
          [&](index_t leaf_id, index_t, index_t, const vec3 &) {
            const index_t orig = tree->get_index(leaf_id);
            if (orig < 0 || static_cast<size_t>(orig) >= m)
              return;
            const int jc = live[static_cast<size_t>(orig)];
            if (jc == ic)
              return;
            tpe_accum_pair(x, V, ic, jc, x[static_cast<size_t>(jc)],
                           V[static_cast<size_t>(jc)].dual, alpha, beta, le,
                           lg);
          });
    }
#pragma omp critical
    {
      energy += le;
      for (size_t i = 0; i < n; ++i)
        out.grad[i] += lg[i];
      for (size_t nid = 0; nid < ni; ++nid) {
        node_adj_x[nid] += lnode_adj_x[nid];
        node_adj_m[nid] += lnode_adj_m[nid];
      }
    }
  }

  if (bh_eps > real(0) && ni > 0) {
    struct push_item {
      index_t nid;
      vec3 ax;
      real am;
    };
    const calder::bvh_view &view = tree->view();
    const calder::radix_node *inodes = view.internal_nodes;
    std::vector<push_item> stack;
    stack.reserve(128);
    stack.push_back({0, vec3::Zero(), real(0)});

    auto apply_leaf = [&](index_t leaf_id, const vec3 &ax, real am) {
      const index_t orig = view.get_index(leaf_id);
      if (orig < 0 || static_cast<size_t>(orig) >= m)
        return;
      const int jc = live[static_cast<size_t>(orig)];
      const tpe_vertex &vj = V[static_cast<size_t>(jc)];
      const vec3 gx = vj.dual * ax;
      if (gx.allFinite())
        out.grad[static_cast<size_t>(jc)] += gx;
      const real dm = am + ax.dot(x[static_cast<size_t>(jc)]);
      if (!std::isfinite(dm) || dm == real(0))
        return;
      const int touch[3] = {jc, vj.prev, vj.next};
      for (int t = 0; t < 3; ++t) {
        const int w = touch[t];
        if (w < 0 || static_cast<size_t>(w) >= n)
          continue;
        bool seen = false;
        for (int s = 0; s < t; ++s)
          if (touch[s] == w)
            seen = true;
        if (seen)
          continue;
        const vec3 gm = dm * tpe_d_dual(x, vj, jc, w);
        if (gm.allFinite())
          out.grad[static_cast<size_t>(w)] += gm;
      }
    };

    while (!stack.empty()) {
      const push_item it = stack.back();
      stack.pop_back();
      const calder::radix_node &node = inodes[static_cast<size_t>(it.nid)];
      if (node.split == calder::k_null_node)
        continue;
      const vec3 cur_x = it.ax + node_adj_x[static_cast<size_t>(it.nid)];
      const real cur_m = it.am + node_adj_m[static_cast<size_t>(it.nid)];
      if (calder::left_leaf(node)) {
        apply_leaf(node.start, cur_x, cur_m);
      } else {
        stack.push_back({node.split, cur_x, cur_m});
      }
      if (calder::right_leaf(node)) {
        apply_leaf(node.end, cur_x, cur_m);
      } else {
        stack.push_back({node.split + 1, cur_x, cur_m});
      }
    }
  }

  out.energy = energy;
  return out;
}

} // namespace sobolev_detail

/// P = I - Bᵀ (BBᵀ)⁻¹ B. BBᵀ is factored once with Eigen::SparseLU.
/// Reference: NullSpaceProjector in repulsive-curves.
struct sobolev_projector {
  struct term {
    int i = -1;
    vec3 c = vec3::Zero();
  };
  std::vector<std::vector<term>> rows;
  /// Ridge on each row of BBᵀ. 0 is an exact nullspace row.
  std::vector<real> ridge;
  /// Ridge for the rows that survived factor(), aligned with B.
  std::vector<real> ridge_kept;
  Eigen::SparseMatrix<double> B;
  Eigen::SparseLU<Eigen::SparseMatrix<double>, Eigen::COLAMDOrdering<int>>
      bbt_lu;
  bool on = false;

  void clear() {
    rows.clear();
    ridge.clear();
    ridge_kept.clear();
    B.resize(0, 0);
    on = false;
  }

  void factor() {
    on = false;
    B.resize(0, 0);
    ridge_kept.clear();
    const int m = static_cast<int>(rows.size());
    if (m == 0)
      return;
    int n = 0;
    for (const auto &row : rows)
      for (const term &t : row)
        n = std::max(n, t.i + 1);
    if (n <= 0)
      return;
    std::vector<Eigen::Triplet<double>> trips;
    trips.reserve(static_cast<size_t>(m) * 6);
    std::vector<int> kept;
    kept.reserve(static_cast<size_t>(m));
    for (int a = 0; a < m; ++a) {
      const size_t before = trips.size();
      for (const term &t : rows[static_cast<size_t>(a)]) {
        if (t.i < 0 || t.i >= n)
          continue;
        for (int c = 0; c < 3; ++c) {
          if (t.c[c] == real(0))
            continue;
          trips.emplace_back(static_cast<int>(kept.size()), 3 * t.i + c,
                             static_cast<double>(t.c[c]));
        }
      }
      if (trips.size() > before) {
        kept.push_back(a);
        const real rk =
            (static_cast<size_t>(a) < ridge.size()) ? ridge[static_cast<size_t>(a)] : real(0);
        ridge_kept.push_back(std::max(rk, real(0)));
      } else
        trips.resize(before);
    }
    if (trips.empty())
      return;
    const int m_kept = static_cast<int>(kept.size());
    B.resize(m_kept, 3 * n);
    B.setFromTriplets(trips.begin(), trips.end());
    Eigen::SparseMatrix<double> BBT = B * B.transpose();
    std::vector<Eigen::Triplet<double>> r_trips;
    r_trips.reserve(static_cast<size_t>(m_kept));
    for (int k = 0; k < m_kept; ++k) {
      const double rv = static_cast<double>(ridge_kept[static_cast<size_t>(k)]);
      if (rv > 0.0)
        r_trips.emplace_back(k, k, rv);
    }
    if (!r_trips.empty()) {
      Eigen::SparseMatrix<double> D_ridge(m_kept, m_kept);
      D_ridge.setFromTriplets(r_trips.begin(), r_trips.end());
      BBT = (BBT + D_ridge).pruned();
    }
    BBT.makeCompressed();
    bbt_lu.compute(BBT);
    if (bbt_lu.info() != Eigen::Success) {
      std::vector<Eigen::Triplet<double>> fb_trips;
      fb_trips.reserve(static_cast<size_t>(m_kept));
      for (int k = 0; k < m_kept; ++k)
        fb_trips.emplace_back(k, k, 1e-10);
      Eigen::SparseMatrix<double> D_fallback(m_kept, m_kept);
      D_fallback.setFromTriplets(fb_trips.begin(), fb_trips.end());
      Eigen::SparseMatrix<double> BBT_reg = (BBT + D_fallback).pruned();
      BBT_reg.makeCompressed();
      bbt_lu.compute(BBT_reg);
    }
    on = bbt_lu.info() == Eigen::Success;
  }

  void apply(std::vector<vec3> &u) const {
    if (!on || u.empty() || B.rows() == 0)
      return;
    const int nB = static_cast<int>(B.cols() / 3);
    const int n = static_cast<int>(
        std::min(u.size(), static_cast<size_t>(std::max(nB, 0))));
    if (n <= 0)
      return;
    Eigen::VectorXd v(3 * n);
    for (int i = 0; i < n; ++i) {
      v(3 * i) = u[static_cast<size_t>(i)][0];
      v(3 * i + 1) = u[static_cast<size_t>(i)][1];
      v(3 * i + 2) = u[static_cast<size_t>(i)][2];
    }
    const Eigen::VectorXd Bv = Eigen::VectorXd(B * v);
    const Eigen::VectorXd z = bbt_lu.solve(Bv);
    if (!z.allFinite())
      return;
    const Eigen::VectorXd corr = B.transpose() * z;
    for (int i = 0; i < n; ++i) {
      u[static_cast<size_t>(i)][0] -= corr(3 * i);
      u[static_cast<size_t>(i)][1] -= corr(3 * i + 1);
      u[static_cast<size_t>(i)][2] -= corr(3 * i + 2);
    }
  }
};

/// Least-squares block Cᵀ W C. Each stored coefficient already includes w,
/// and `phi` already includes w, so the products are w².
struct sobolev_gram {
  struct term {
    int i = -1;
    vec3 c = vec3::Zero();
  };
  struct row {
    real phi = 0;
    std::vector<term> terms;
  };
  std::vector<row> rows;

  void clear() { rows.clear(); }
  bool empty() const { return rows.empty(); }

  void apply(const std::vector<vec3> &u, std::vector<vec3> &out) const {
    if (rows.empty() || u.empty())
      return;
    if (out.size() < u.size())
      out.resize(u.size(), vec3::Zero());
    for (const row &r : rows) {
      real s = 0;
      for (const term &t : r.terms) {
        if (t.i < 0 || static_cast<size_t>(t.i) >= u.size())
          continue;
        s += t.c.dot(u[static_cast<size_t>(t.i)]);
      }
      for (const term &t : r.terms) {
        if (t.i < 0 || static_cast<size_t>(t.i) >= out.size())
          continue;
        out[static_cast<size_t>(t.i)] += s * t.c;
      }
    }
  }

  /// Cᵀ W Φ, the gradient of ½ ‖W¹ᐟ² Φ‖².
  void add_force(std::vector<vec3> &out) const {
    for (const row &r : rows) {
      if (r.phi == real(0))
        continue;
      for (const term &t : r.terms) {
        if (t.i < 0 || static_cast<size_t>(t.i) >= out.size())
          continue;
        out[static_cast<size_t>(t.i)] += r.phi * t.c;
      }
    }
  }

  void add_diag(std::vector<real> &d) const {
    for (const row &r : rows) {
      for (const term &t : r.terms) {
        if (t.i < 0 || static_cast<size_t>(t.i) >= d.size())
          continue;
        d[static_cast<size_t>(t.i)] += t.c.squaredNorm();
      }
    }
  }
};

/// Per-level hard projector, projective Gram, and optional per-edge 3x3 SPD
/// metric tensor M_edge. Null hooks leave all three off (isotropic I_3).
struct sobolev_mg_hook {
  void (*build)(asawa::rod::rod &rod, sobolev_projector &P, sobolev_gram &G,
                void *ctx) = nullptr;
  void (*build_edge_metric)(asawa::rod::rod &rod, const std::vector<int> &ep0,
                            const std::vector<int> &ep1,
                            std::vector<mat3> &M_edge, void *ctx) = nullptr;
  void (*build_level_state)(asawa::rod::rod &rod, const std::vector<int> &ep0,
                            const std::vector<int> &ep1,
                            std::vector<mat3> &M_edge,
                            sobolev_edge_kernel_data &kernel_data,
                            void *ctx) = nullptr;
  void *ctx = nullptr;
  void *metric_ctx = nullptr;
  /// When >= 0, custom tensor/kernel metrics are only built for levels
  /// `0 <= ell <= max_metric_level`; coarser levels keep isotropic Sobolev MG.
  int max_metric_level = -1;
};

/// Jacobi smooth Ag≈f for n_iters (in-place on g).
inline void sobolev_jacobi_smooth(
    asawa::rod::rod &rod, const std::vector<vec3> &f,
    const std::vector<real> &diag, const sobolev_tangent_point_force_config &cfg,
    real l0_abs, int n_iters, std::vector<vec3> &g,
    const calder::edge_cov_tree *cov = nullptr,
    const sobolev_detail::cov_weight_rows *wB = nullptr,
    const sobolev_detail::cov_weight_rows *wB0 = nullptr) {
  const size_t n = f.size();
  if (n == 0 || n_iters <= 0)
    return;
  const real omega = real(0.85);
  const real bh = cfg.bh_eps;
  for (int it = 0; it < n_iters; ++it) {
    std::vector<vec3> Ag;
    sobolev_detail::matvec_A(rod, cfg.alpha_B, cfg.alpha_0, cfg.p1, l0_abs, bh,
                             g, Ag, cov, cfg.cone_eps, wB, wB0, true, nullptr,
                             nullptr, nullptr, nullptr, cfg.alpha_M);
    for (size_t i = 0; i < n; ++i)
      g[i] += omega * (f[i] - Ag[i]) / diag[i];
  }
}

/// Weighted Jacobi on Ag≈b. `apply_A` is the same projected matvec CG uses.
template <typename ApplyA>
inline void sobolev_jacobi_relax(const std::vector<vec3> &b,
                                 const std::vector<real> &diag, int n_iters,
                                 std::vector<vec3> &x, ApplyA &&apply_A) {
  const size_t n = b.size();
  if (n == 0 || n_iters <= 0)
    return;
  if (x.size() != n)
    x.assign(n, vec3::Zero());
  const real omega = real(0.85);
  for (int it = 0; it < n_iters; ++it) {
    std::vector<vec3> Ax;
    apply_A(x, Ax);
    for (size_t i = 0; i < n; ++i) {
      real d = real(1);
      if (i < diag.size() && std::isfinite(diag[i]) && diag[i] > real(0))
        d = diag[i];
      const vec3 a = i < Ax.size() ? Ax[i] : vec3::Zero();
      x[i] += omega * (b[i] - a) / d;
    }
  }
}

class sobolev_matvec;

} // namespace duchamp
} // namespace gaudi

namespace Eigen {
namespace internal {
template <>
struct traits<gaudi::duchamp::sobolev_matvec>
    : public Eigen::internal::traits<Eigen::SparseMatrix<double>> {};
} // namespace internal
} // namespace Eigen

namespace gaudi {
namespace duchamp {

/// Matrix-free A for Eigen::ConjugateGradient. Unknowns are packed x,y,z.
class sobolev_matvec : public Eigen::EigenBase<sobolev_matvec> {
public:
  typedef double Scalar;
  typedef double RealScalar;
  typedef int StorageIndex;
  enum {
    ColsAtCompileTime = Eigen::Dynamic,
    MaxColsAtCompileTime = Eigen::Dynamic,
    IsRowMajor = false
  };

  Eigen::Index n = 0;
  std::function<void(const Eigen::VectorXd &, Eigen::VectorXd &)> apply;

  Eigen::Index rows() const { return n; }
  Eigen::Index cols() const { return n; }

  template <typename Rhs>
  Eigen::Product<sobolev_matvec, Rhs, Eigen::AliasFreeProduct>
  operator*(const Eigen::MatrixBase<Rhs> &x) const {
    return Eigen::Product<sobolev_matvec, Rhs, Eigen::AliasFreeProduct>(
        *this, x.derived());
  }
};

} // namespace duchamp
} // namespace gaudi

namespace Eigen {
namespace internal {
template <typename Rhs>
struct generic_product_impl<gaudi::duchamp::sobolev_matvec, Rhs, SparseShape,
                            DenseShape, GemvProduct>
    : generic_product_impl_base<
          gaudi::duchamp::sobolev_matvec, Rhs,
          generic_product_impl<gaudi::duchamp::sobolev_matvec, Rhs>> {
  typedef typename Product<gaudi::duchamp::sobolev_matvec, Rhs>::Scalar Scalar;
  template <typename Dest>
  static void scaleAndAddTo(Dest &dst, const gaudi::duchamp::sobolev_matvec &lhs,
                            const Rhs &rhs, const Scalar &alpha) {
    Eigen::VectorXd Ax;
    lhs.apply(rhs, Ax);
    dst += alpha * Ax;
  }
};
} // namespace internal
} // namespace Eigen

namespace gaudi {
namespace duchamp {

/// CG smooth of Ag≈b for n_iters, starting from x (Appendix B.3.1).
/// Identity preconditioner, matching EigenCG in the reference hierarchy.
/// tol > 0 stops on the relative residual; otherwise Eigen keeps its default.
template <typename ApplyA>
inline void sobolev_cg_smooth(const std::vector<vec3> &b, int n_iters,
                              std::vector<vec3> &x, ApplyA &&apply_A,
                              real tol = 0) {
  const size_t n = b.size();
  if (n == 0 || n_iters <= 0)
    return;
  if (x.size() != n)
    x.assign(n, vec3::Zero());

  sobolev_matvec A;
  A.n = static_cast<Eigen::Index>(3 * n);
  A.apply = [&](const Eigen::VectorXd &v, Eigen::VectorXd &out) {
    std::vector<vec3> u(n), Au;
    for (size_t i = 0; i < n; ++i)
      u[i] = vec3(v(3 * static_cast<Eigen::Index>(i)),
                  v(3 * static_cast<Eigen::Index>(i) + 1),
                  v(3 * static_cast<Eigen::Index>(i) + 2));
    apply_A(u, Au);
    out.resize(A.n);
    for (size_t i = 0; i < n; ++i) {
      const vec3 a = (i < Au.size()) ? Au[i] : vec3::Zero();
      out(3 * static_cast<Eigen::Index>(i)) = a[0];
      out(3 * static_cast<Eigen::Index>(i) + 1) = a[1];
      out(3 * static_cast<Eigen::Index>(i) + 2) = a[2];
    }
  };

  Eigen::VectorXd rhs(A.n), guess(A.n);
  for (size_t i = 0; i < n; ++i) {
    rhs(3 * static_cast<Eigen::Index>(i)) = b[i][0];
    rhs(3 * static_cast<Eigen::Index>(i) + 1) = b[i][1];
    rhs(3 * static_cast<Eigen::Index>(i) + 2) = b[i][2];
    guess(3 * static_cast<Eigen::Index>(i)) = x[i][0];
    guess(3 * static_cast<Eigen::Index>(i) + 1) = x[i][1];
    guess(3 * static_cast<Eigen::Index>(i) + 2) = x[i][2];
  }

  Eigen::ConjugateGradient<sobolev_matvec, Eigen::Lower | Eigen::Upper,
                           Eigen::IdentityPreconditioner>
      cg;
  cg.compute(A);
  // One conjugate sequence for the whole budget, as in VCycleSolve.
  // Restarting every step drops the previous search direction.
  cg.setMaxIterations(n_iters);
  if (tol > real(0))
    cg.setTolerance(static_cast<double>(tol));
  const Eigen::VectorXd sol = cg.solveWithGuess(rhs, guess);
  if (!sol.allFinite())
    return;
  for (size_t i = 0; i < n; ++i)
    x[i] = vec3(sol(3 * static_cast<Eigen::Index>(i)),
                sol(3 * static_cast<Eigen::Index>(i) + 1),
                sol(3 * static_cast<Eigen::Index>(i) + 2));
}

/// Largest Ritz value of `apply_A` from a degree-6 Arnoldi run.
/// The seed is the current residual, which already lives in the projected
/// range. A zero residual falls back to an alternating vector so the
/// estimate is not the constant kernel.
template <typename ApplyA>
inline real sobolev_arnoldi_lambda(const std::vector<vec3> &b,
                                   const std::vector<vec3> &x,
                                   ApplyA &&apply_A) {
  const size_t n = b.size();
  if (n == 0)
    return 0;
  std::vector<vec3> v(n), Av;
  apply_A(x, Av);
  real r2 = 0;
  for (size_t i = 0; i < n; ++i) {
    const vec3 a = (i < Av.size()) ? Av[i] : vec3::Zero();
    v[i] = (i < b.size() ? b[i] : vec3::Zero()) - a;
    r2 += v[i].squaredNorm();
  }
  if (!(r2 > real(0))) {
    for (size_t i = 0; i < n; ++i)
      v[i] = (i & 1) ? vec3(1, 0, 0) : vec3(-1, 0, 0);
  }
  auto matvec = [&](const std::vector<vec3> &u) {
    std::vector<vec3> out;
    apply_A(u, out);
    if (out.size() != u.size())
      out.assign(u.size(), vec3::Zero());
    return out;
  };
  const int k = static_cast<int>(std::min<size_t>(6, n));
  const std::vector<ritz_pair> pairs = arnoldi(matvec, v, k);
  if (pairs.empty())
    return 0;
  const real lambda = pairs.front().eigenvalue;
  return (lambda > real(0) && std::isfinite(lambda)) ? lambda : real(0);
}

/// Chebyshev semi-iteration on [λ_min, λ_max]. Identity preconditioner.
/// Templates for the Solution of Linear Systems, Barrett et al.
/// `lambda_max` is the largest Ritz value; the interval is padded
/// up by 1.1 so a slightly low estimate does not make the polynomial grow.
template <typename ApplyA>
inline void sobolev_chebyshev_smooth(const std::vector<vec3> &b, int n_iters,
                                     real lambda_max, real lower,
                                     std::vector<vec3> &x, ApplyA &&apply_A) {
  const size_t n = b.size();
  if (n == 0 || n_iters <= 0 || !(lambda_max > real(0)))
    return;
  if (x.size() != n)
    x.assign(n, vec3::Zero());
  real frac = lower;
  if (!(frac > real(0)) || frac >= real(1))
    frac = real(0.3);
  const real lmax = real(1.1) * lambda_max;
  const real lmin = frac * lambda_max;
  const real d = real(0.5) * (lmax + lmin);
  const real c = real(0.5) * (lmax - lmin);
  if (!(d > real(0)) || !(c > real(0)))
    return;

  std::vector<vec3> y = x;
  std::vector<vec3> Ax, r(n), p(n), Ap;
  apply_A(y, Ax);
  for (size_t i = 0; i < n; ++i) {
    const vec3 a = (i < Ax.size()) ? Ax[i] : vec3::Zero();
    r[i] = b[i] - a;
  }
  real alpha = 0;
  for (int it = 0; it < n_iters; ++it) {
    if (it == 0) {
      p = r;
      alpha = real(1) / d;
    } else {
      const real beta = (c * alpha / real(2)) * (c * alpha / real(2));
      const real denom = d - beta / alpha;
      if (!(std::abs(denom) > real(0)) || !std::isfinite(denom))
        return;
      alpha = real(1) / denom;
      for (size_t i = 0; i < n; ++i)
        p[i] = r[i] + beta * p[i];
    }
    apply_A(p, Ap);
    bool finite = std::isfinite(alpha);
    for (size_t i = 0; i < n && finite; ++i) {
      const vec3 a = (i < Ap.size()) ? Ap[i] : vec3::Zero();
      finite = std::isfinite(a[0]) && std::isfinite(a[1]) && std::isfinite(a[2]);
    }
    if (!finite)
      return;
    for (size_t i = 0; i < n; ++i) {
      const vec3 a = (i < Ap.size()) ? Ap[i] : vec3::Zero();
      y[i] += alpha * p[i];
      r[i] -= alpha * a;
    }
  }
  for (const vec3 &a : y) {
    if (!std::isfinite(a[0]) || !std::isfinite(a[1]) || !std::isfinite(a[2]))
      return;
  }
  x.swap(y);
}

/// Smoother on every level above the coarse saddle. `solver.type` selects
/// Jacobi, Eigen CG, or Chebyshev for `solver.iter` steps. The coarsest rod
/// does not call this; it factors the KKT system. `lambda_max`, when set,
/// caches the power estimate for this level's frozen operator.
template <typename ApplyA>
inline void sobolev_relax(const sobolev_tangent_point_force_config &cfg,
                          const std::vector<vec3> &b,
                          const std::vector<real> &diag, std::vector<vec3> &x,
                          ApplyA &&apply_A, real *lambda_max = nullptr) {
  const int n = std::max(1, cfg.solver.iter);
  if (cfg.solver.type == sobolev_solver::cg) {
    sobolev_cg_smooth(b, n, x, apply_A);
    return;
  }
  if (cfg.solver.type == sobolev_solver::chebyshev) {
    real lam = (lambda_max && *lambda_max > real(0)) ? *lambda_max : real(0);
    if (!(lam > real(0))) {
      lam = sobolev_arnoldi_lambda(b, x, apply_A);
      if (lambda_max)
        *lambda_max = lam;
    }
    sobolev_chebyshev_smooth(b, n, lam, cfg.solver.chebyshev_lower, x, apply_A);
    return;
  }
  sobolev_jacobi_relax(b, diag, n, x, apply_A);
}

/// |projected| is roundoff next to |raw|. The constrained load is zero.
inline bool rhs_is_roundoff(const std::vector<vec3> &raw,
                            const std::vector<vec3> &projected) {
  real p2 = 0;
  real r2 = 0;
  const size_t n = std::max(raw.size(), projected.size());
  for (size_t i = 0; i < n; ++i) {
    if (i < projected.size())
      p2 += projected[i].squaredNorm();
    if (i < raw.size())
      r2 += raw[i].squaredNorm();
  }
  if (!(p2 > real(0)))
    return true;
  if (!(r2 > real(0)))
    return false;
  return p2 <= r2 * real(1e-24);
}

/// Solve Ag ≈ f by CG; returns g (same space as f).
inline std::vector<vec3>
sobolev_jacobi_solve(asawa::rod::rod &rod, const std::vector<vec3> &f,
                     const sobolev_tangent_point_force_config &cfg,
                     real l0_abs, calder::edge_cov_tree::ptr cov = {},
                     const sobolev_mg_hook &hook = {}) {
  const size_t n = f.size();
  std::vector<vec3> g(n, vec3::Zero());
  if (n == 0 || cfg.solver.iter <= 0)
    return f;

  if (!cov)
    cov = calder::build_rod_cov_tree(rod);
  const auto E = sobolev_detail::build_edges(rod);
  std::vector<mat3> M_edge, M_sumB, M_sum0;
  sobolev_edge_kernel_data kernel_data;
  if (hook.build_level_state) {
    hook.build_level_state(rod, E.ep0, E.ep1, M_edge, kernel_data,
                           hook.metric_ctx);
  } else if (hook.build_edge_metric) {
    hook.build_edge_metric(rod, E.ep0, E.ep1, M_edge, hook.metric_ctx);
  }
  const sobolev_edge_kernel_data *kd =
      kernel_data.active ? &kernel_data : nullptr;
  sobolev_detail::cov_weight_rows wB, wB0;
  if (cfg.alpha_B != real(0))
    wB = sobolev_detail::build_cov_weights(
        rod, E, cfg.p1, l0_abs, cfg.bh_eps, cfg.cone_eps, /*use_tp_k=*/false,
        *cov, sobolev_detail::trapezoid_edge_quad(), kd);
  if (cfg.alpha_0 != real(0))
    wB0 = sobolev_detail::build_cov_weights(
        rod, E, cfg.p1, l0_abs, cfg.bh_eps, cfg.cone_eps, /*use_tp_k=*/true,
        *cov, sobolev_detail::trapezoid_edge_quad(), kd);
  const sobolev_detail::cov_weight_rows *wBp =
      cfg.alpha_B != real(0) ? &wB : nullptr;
  const sobolev_detail::cov_weight_rows *wB0p =
      cfg.alpha_0 != real(0) ? &wB0 : nullptr;
  sobolev_projector P;
  sobolev_gram G;
  if (hook.build)
    hook.build(rod, P, G, hook.ctx);
  if (M_edge.size() == E.n) {
    const auto ell_pyr = sobolev_detail::pyramid_real(*cov, E.ell);
    if (wBp)
      M_sumB = sobolev_detail::build_M_sum(E, *cov, *wBp, ell_pyr, M_edge);
    if (wB0p)
      M_sum0 = sobolev_detail::build_M_sum(E, *cov, *wB0p, ell_pyr, M_edge);
  }
  const std::vector<mat3> *Me = M_edge.size() == E.n ? &M_edge : nullptr;
  const std::vector<mat3> *MsB = M_sumB.size() == E.n ? &M_sumB : nullptr;
  const std::vector<mat3> *Ms0 = M_sum0.size() == E.n ? &M_sum0 : nullptr;
  auto apply = [&](const std::vector<vec3> &u, std::vector<vec3> &Au) {
    std::vector<vec3> up = u;
    if (P.on)
      P.apply(up);
    sobolev_detail::matvec_A(rod, cfg.alpha_B, cfg.alpha_0, cfg.p1, l0_abs,
                             cfg.bh_eps, up, Au, cov.get(), cfg.cone_eps, wBp,
                             wB0p, true, nullptr, Me, MsB, Ms0, cfg.alpha_M);
    G.apply(up, Au);
    if (P.on)
      P.apply(Au);
  };
  std::vector<vec3> rhs = f;
  if (P.on)
    P.apply(rhs);
  // A load in the row space of C arrives as roundoff. CG treats that as a
  // right-hand side and walks the kernel. The constrained solution is 0.
  if (rhs_is_roundoff(f, rhs))
    return g;
  std::vector<real> diag;
  if (cfg.solver.type == sobolev_solver::jacobi) {
    diag = sobolev_detail::jacobi_diag(rod, cfg.alpha_B, cfg.alpha_0, cfg.p1,
                                       l0_abs, cfg.bh_eps, cov.get(),
                                       cfg.cone_eps, wBp, wB0p, Me, MsB, Ms0,
                                       cfg.alpha_M);
    G.add_diag(diag);
  }
  real lambda_max = 0;
  sobolev_relax(cfg, rhs, diag, g, apply, &lambda_max);
  if (P.on)
    P.apply(g);
  return g;
}

namespace sobolev_mg_detail {

struct level_ops {
  asawa::rod::rod::ptr rod;
  // Covariance tree of this level's rod. A coarse level builds its own from
  // that rod. Storing the fine tree here would cluster the wrong edges and
  // smooth out the scale the residual forest is meant to keep.
  calder::edge_cov_tree::ptr cov;
  // Pair weights of this level's rod. Built once for the frozen pose.
  sobolev_detail::cov_weight_rows wB;
  sobolev_detail::cov_weight_rows wB0;
  // Edge table and length pyramid. φ is the only field re-summed per multiply.
  sobolev_detail::level_frozen frozen;
  // Null-space projector for this level's rod. Identity when empty.
  sobolev_projector P;
  // Projective Gram Cᵀ W C for this level's rod. Empty when unused.
  sobolev_gram G;
  // Jacobi diagonal of this level's A. Built once for the frozen pose.
  std::vector<real> diag;
  // Optional per-edge 3x3 SPD metric tensor and precomputed Σ_j w_ij M_j sums.
  std::vector<mat3> M_edge;
  std::vector<mat3> M_sumB;
  std::vector<mat3> M_sum0;
  // Optional cyclide-derived pair kernel state for this level's edges.
  sobolev_edge_kernel_data kernel_data;
  // Top Rayleigh quotient of this level's projected matvec. Filled on the
  // first Chebyshev smooth and reused for the rest of the solve.
  real lambda_max = 0;
  // Per-level length regularization l0 (scales up with coarse edge length so
  // coarse chord intersections cannot create 1e12 spikes in B0).
  real l0_level = 0;
  // n < dense_cg_threshold: all-pairs matvec, no covariance tree.
  bool dense = false;
  // Cached LU factorization for the coarsest level.
  std::shared_ptr<Eigen::PartialPivLU<Eigen::MatrixXd>> coarsest_lu;
};

inline void apply_A_level(std::vector<level_ops> &ops,
                          const sobolev_tangent_point_force_config &cfg,
                          real l0_abs, int ell, const std::vector<vec3> &u,
                          std::vector<vec3> &Au, bool project = true) {
  auto &L = ops[static_cast<size_t>(ell)];
  const real l0_eff = (L.l0_level > real(0)) ? L.l0_level : l0_abs;
  std::vector<vec3> up = u;
  if (project && L.P.on)
    L.P.apply(up);
  if (L.dense) {
    const std::vector<mat3> *Me = L.M_edge.empty() ? nullptr : &L.M_edge;
    const sobolev_edge_kernel_data *kd =
        L.kernel_data.active ? &L.kernel_data : nullptr;
    sobolev_detail::matvec_A_dense(*L.rod, cfg.alpha_B, cfg.alpha_0, cfg.p1,
                                   l0_eff, up, Au, true, Me, cfg.alpha_M, kd);
  } else {
    const sobolev_detail::cov_weight_rows *wB =
        cfg.alpha_B != real(0) ? &L.wB : nullptr;
    const sobolev_detail::cov_weight_rows *wB0 =
        cfg.alpha_0 != real(0) ? &L.wB0 : nullptr;
    const std::vector<mat3> *Me =
        L.M_edge.size() == L.frozen.E.n ? &L.M_edge : nullptr;
    const std::vector<mat3> *MsB =
        L.M_sumB.size() == L.frozen.E.n ? &L.M_sumB : nullptr;
    const std::vector<mat3> *Ms0 =
        L.M_sum0.size() == L.frozen.E.n ? &L.M_sum0 : nullptr;
    sobolev_detail::matvec_A(*L.rod, cfg.alpha_B, cfg.alpha_0, cfg.p1, l0_eff,
                             cfg.bh_eps, up, Au, L.cov.get(), cfg.cone_eps, wB,
                             wB0, true, L.frozen.on ? &L.frozen : nullptr,
                             Me, MsB, Ms0, cfg.alpha_M);
  }
  L.G.apply(up, Au);
  if (project && L.P.on)
    L.P.apply(Au);
}

inline std::vector<vec3> level_rhs(std::vector<level_ops> &ops, int ell,
                                 const std::vector<vec3> &b) {
  std::vector<vec3> rhs = b;
  if (ops[static_cast<size_t>(ell)].P.on)
    ops[static_cast<size_t>(ell)].P.apply(rhs);
  return rhs;
}

inline real field_peak(const std::vector<vec3> &v) {
  real p = 0.0;
  for (const vec3 &a : v) {
    const real n = a.norm();
    if (std::isfinite(n))
      p = std::max(p, n);
  }
  return p;
}

/// Peak of `rhs - Ax`. A zero `Ax` is the residual of a zero guess, which is `|rhs|`.
inline real residual_peak(const std::vector<vec3> &rhs,
                          const std::vector<vec3> &Ax) {
  real p = 0.0;
  const size_t n = std::max(rhs.size(), Ax.size());
  for (size_t i = 0; i < n; ++i) {
    const vec3 a = i < rhs.size() ? rhs[i] : vec3::Zero();
    const vec3 b = i < Ax.size() ? Ax[i] : vec3::Zero();
    const real m = (a - b).norm();
    if (std::isfinite(m))
      p = std::max(p, m);
  }
  return p;
}

struct level_note {
  int pass = -1; ///< -1 is the FMG guess, otherwise the V-cycle index
  int ell = 0;
  size_t n = 0;
  real b_max = 0; ///< level load, after the constraint projection
  real r_in = 0;  ///< residual peak before the pre-smooth
  real x_pre = 0; ///< field peak after the pre-smooth, before adding J e
  real r_max = 0; ///< residual peak after the pre-smooth
  real ec_max = 0;
  real ef_max = 0;
  real x_add = 0;
  real x_post = 0;
};

inline std::vector<level_note> &level_notes() {
  static thread_local std::vector<level_note> notes;
  return notes;
}

inline int &mg_pass() {
  static thread_local int pass = -1;
  return pass;
}

inline void note_level(int ell, size_t n, real b_max, real r_in, real x_pre,
                       real r_max, real ec_max, real ef_max, real x_add,
                       real x_post) {
  level_notes().push_back(level_note{mg_pass(), ell, n, b_max, r_in, x_pre,
                                     r_max, ec_max, ef_max, x_add, x_post});
}

inline void print_level_notes(real g_max) {
  bool hot = g_max > real(1);
  for (const level_note &s : level_notes()) {
    if (s.x_pre > real(1) || s.ef_max > real(1) || s.x_add > real(1) ||
        s.x_post > real(1) || s.ec_max > real(1))
      hot = true;
  }
  if (!hot)
    return;
  for (const level_note &s : level_notes()) {
    demo_log() << "[sobolev level] pass=" << s.pass << " ell=" << s.ell
              << " n=" << s.n << " |b|_max=" << s.b_max
              << " |r|_in=" << s.r_in << " |x|_pre=" << s.x_pre
              << " |r|_max=" << s.r_max << " |e_c|_max=" << s.ec_max
              << " |e|_max=" << s.ef_max << " |x|_add=" << s.x_add
              << " |x|_post=" << s.x_post << std::endl;
  }
}

inline void coarsest_direct(std::vector<level_ops> &ops,
                            const sobolev_tangent_point_force_config &cfg,
                            real l0_abs, int ell, const std::vector<vec3> &rhs,
                            std::vector<vec3> &x) {
  const int nv = static_cast<int>(rhs.size());
  x.assign(static_cast<size_t>(std::max(nv, 0)), vec3::Zero());
  if (nv <= 0)
    return;
  auto &L = ops[static_cast<size_t>(ell)];
  const int n3 = 3 * nv;
  const bool constrained =
      L.P.on && L.P.B.rows() > 0 && L.P.B.cols() == n3;
  const int m = constrained ? static_cast<int>(L.P.B.rows()) : 0;
  const int N = n3 + m;
  if (!L.coarsest_lu) {
    Eigen::MatrixXd S = Eigen::MatrixXd::Zero(N, N);
    std::vector<vec3> u(static_cast<size_t>(nv), vec3::Zero()), Au;
    for (int j = 0; j < n3; ++j) {
      std::fill(u.begin(), u.end(), vec3::Zero());
      u[static_cast<size_t>(j / 3)][j % 3] = real(1);
      apply_A_level(ops, cfg, l0_abs, ell, u, Au, /*project=*/false);
      for (int i = 0; i < nv; ++i) {
        const vec3 a = (static_cast<size_t>(i) < Au.size())
                           ? Au[static_cast<size_t>(i)]
                           : vec3::Zero();
        S(3 * i, j) = a[0];
        S(3 * i + 1, j) = a[1];
        S(3 * i + 2, j) = a[2];
      }
    }
    real s_diag = real(0);
    for (int j = 0; j < n3; ++j)
      s_diag += std::abs(S(j, j));
    const real pin = (s_diag > real(0))
                         ? (real(1e-8) * s_diag / static_cast<real>(std::max(n3, 1)))
                         : real(1e-8);
    const real w_pin = pin / static_cast<real>(std::max(nv, 1));
    for (int i = 0; i < nv; ++i)
      for (int j = 0; j < nv; ++j)
        for (int c = 0; c < 3; ++c)
          S(3 * i + c, 3 * j + c) += w_pin;
    for (int j = 0; j < n3; ++j)
      S(j, j) += pin;
    if (m > 0) {
      const Eigen::MatrixXd C = Eigen::MatrixXd(L.P.B);
      S.block(n3, 0, m, n3) = C;
      S.block(0, n3, n3, m) = C.transpose();
    }
    L.coarsest_lu = std::make_shared<Eigen::PartialPivLU<Eigen::MatrixXd>>(S);
  }
  Eigen::VectorXd b = Eigen::VectorXd::Zero(N);
  vec3 rhs_mean = vec3::Zero();
  for (int i = 0; i < nv; ++i)
    rhs_mean += rhs[static_cast<size_t>(i)];
  rhs_mean /= static_cast<real>(std::max(nv, 1));
  for (int i = 0; i < nv; ++i) {
    const vec3 ri =
        !constrained ? vec3(rhs[static_cast<size_t>(i)] - rhs_mean)
                     : rhs[static_cast<size_t>(i)];
    b(3 * i) = ri[0];
    b(3 * i + 1) = ri[1];
    b(3 * i + 2) = ri[2];
  }
  const Eigen::VectorXd sol = L.coarsest_lu->solve(b);
  vec3 sol_mean = vec3::Zero();
  for (int i = 0; i < nv; ++i) {
    x[static_cast<size_t>(i)] =
        vec3(sol(3 * i), sol(3 * i + 1), sol(3 * i + 2));
    sol_mean += x[static_cast<size_t>(i)];
  }
  if (!constrained && nv > 0) {
    sol_mean /= static_cast<real>(nv);
    for (int i = 0; i < nv; ++i)
      x[static_cast<size_t>(i)] -= sol_mean;
  }
}

inline void vcycle(asawa::rod::residual_forest &F, std::vector<level_ops> &ops,
                   const sobolev_tangent_point_force_config &cfg, real l0_abs,
                   int ell, int n_levels, const std::vector<vec3> &b,
                   std::vector<vec3> &x) {
  const std::vector<vec3> rhs = level_rhs(ops, ell, b);
  if (rhs_is_roundoff(b, rhs)) {
    x.assign(rhs.size(), vec3::Zero());
    note_level(ell, x.size(), 0, 0, 0, 0, 0, 0, 0, 0);
    return;
  }
  const real b_max = field_peak(rhs);
  // Coarsest rod: one dense KKT factorization. Finer levels project and Jacobi.
  if (ell + 1 >= n_levels) {
    coarsest_direct(ops, cfg, l0_abs, ell, rhs, x);
    if (ops[static_cast<size_t>(ell)].P.on)
      ops[static_cast<size_t>(ell)].P.apply(x);
    auto apply = [&](const std::vector<vec3> &u, std::vector<vec3> &Au) {
      apply_A_level(ops, cfg, l0_abs, ell, u, Au);
    };
    std::vector<vec3> Ax;
    apply(x, Ax);
    const real x_peak = field_peak(x);
    note_level(ell, x.size(), b_max, b_max, 0, residual_peak(rhs, Ax), 0,
               x_peak, x_peak, x_peak);
    return;
  }
  auto apply = [&](const std::vector<vec3> &u, std::vector<vec3> &Au) {
    apply_A_level(ops, cfg, l0_abs, ell, u, Au);
  };
  real r_in = b_max;
  if (field_peak(x) > real(0)) {
    std::vector<vec3> Ax_in;
    apply(x, Ax_in);
    r_in = residual_peak(rhs, Ax_in);
  }
  sobolev_relax(cfg, rhs, ops[static_cast<size_t>(ell)].diag, x, apply,
                &ops[static_cast<size_t>(ell)].lambda_max);
  if (ops[static_cast<size_t>(ell)].P.on)
    ops[static_cast<size_t>(ell)].P.apply(x);
  const real x_pre = field_peak(x);

  std::vector<vec3> Ax;
  apply(x, Ax);
  std::vector<vec3> r(rhs.size());
  for (size_t i = 0; i < rhs.size(); ++i)
    r[i] = rhs[i] - (i < Ax.size() ? Ax[i] : vec3::Zero());
  const real r_max = field_peak(r);

  // Reference restrictWithTranspose / prolong: project on the way in and out.
  auto &Pf = ops[static_cast<size_t>(ell)].P;
  auto &Pc = ops[static_cast<size_t>(ell + 1)].P;
  if (Pf.on)
    Pf.apply(r);
  std::vector<vec3> b_c = F.restrict_JT(ell, r);
  if (Pc.on)
    Pc.apply(b_c);
  std::vector<vec3> e_c(b_c.size(), vec3::Zero());
  vcycle(F, ops, cfg, l0_abs, ell + 1, n_levels, b_c, e_c);
  if (Pc.on)
    Pc.apply(e_c);
  std::vector<vec3> e_f = F.prolong_J(ell, e_c);
  if (Pf.on)
    Pf.apply(e_f);
  real ef_scale = real(1);
  if (!e_f.empty()) {
    std::vector<vec3> Ae_f;
    apply(e_f, Ae_f);
    real num = 0, den = 0;
    for (size_t i = 0; i < x.size() && i < e_f.size() && i < Ae_f.size(); ++i) {
      num += r[i].dot(e_f[i]);
      den += e_f[i].dot(Ae_f[i]);
    }
    ef_scale = (den > real(1e-24) && num > real(0))
                   ? std::clamp(num / den, real(0), real(1.5))
                   : real(0);
  }
  for (size_t i = 0; i < x.size() && i < e_f.size(); ++i)
    x[i] += ef_scale * e_f[i];
  const real x_add = field_peak(x);

  sobolev_relax(cfg, rhs, ops[static_cast<size_t>(ell)].diag, x, apply,
                &ops[static_cast<size_t>(ell)].lambda_max);
  if (ops[static_cast<size_t>(ell)].P.on)
    ops[static_cast<size_t>(ell)].P.apply(x);
  note_level(ell, x.size(), b_max, r_in, x_pre, r_max, field_peak(e_c),
             field_peak(e_f), x_add, field_peak(x));
}

/// Appendix B.3.1 initial guess: restrict b to the coarsest rod, solve,
/// prolong, and smooth on the way up.
inline void fmg_guess(asawa::rod::residual_forest &F,
                      std::vector<level_ops> &ops,
                      const sobolev_tangent_point_force_config &cfg,
                      real l0_abs, int ell, int n_levels,
                      const std::vector<vec3> &b, std::vector<vec3> &x) {
  const std::vector<vec3> rhs = level_rhs(ops, ell, b);
  if (ell + 1 >= n_levels) {
    x.assign(rhs.size(), vec3::Zero());
    vcycle(F, ops, cfg, l0_abs, ell, n_levels, rhs, x);
    return;
  }
  auto &Pf = ops[static_cast<size_t>(ell)].P;
  auto &Pc = ops[static_cast<size_t>(ell + 1)].P;
  std::vector<vec3> b_in = rhs;
  if (Pf.on)
    Pf.apply(b_in);
  std::vector<vec3> b_c = F.restrict_JT(ell, b_in);
  if (Pc.on)
    Pc.apply(b_c);
  std::vector<vec3> e_c(b_c.size(), vec3::Zero());
  fmg_guess(F, ops, cfg, l0_abs, ell + 1, n_levels, b_c, e_c);
  if (Pc.on)
    Pc.apply(e_c);
  x = F.prolong_J(ell, e_c);
  if (Pf.on)
    Pf.apply(x);
  if (x.size() < rhs.size())
    x.resize(rhs.size(), vec3::Zero());
  else if (x.size() > rhs.size())
    x.resize(rhs.size());
  const real b_max = field_peak(rhs);
  const real x_pre = field_peak(x);
  auto apply = [&](const std::vector<vec3> &u, std::vector<vec3> &Au) {
    apply_A_level(ops, cfg, l0_abs, ell, u, Au);
  };
  real r_in = b_max;
  if (x_pre > real(0)) {
    std::vector<vec3> Ax_in;
    apply(x, Ax_in);
    r_in = residual_peak(rhs, Ax_in);
  }
  sobolev_relax(cfg, rhs, ops[static_cast<size_t>(ell)].diag, x, apply,
                &ops[static_cast<size_t>(ell)].lambda_max);
  if (ops[static_cast<size_t>(ell)].P.on)
    ops[static_cast<size_t>(ell)].P.apply(x);
  std::vector<vec3> Ax;
  apply(x, Ax);
  note_level(ell, x.size(), b_max, r_in, x_pre, residual_peak(rhs, Ax), 0,
             x_pre, x_pre, field_peak(x));
}

} // namespace sobolev_mg_detail

/// Covariance tree for one residual-forest level, built once for this pose.
/// Level 0 may reuse `fine` because that pointer is already this rod's tree.
/// Every coarser level builds from its own rod.
inline calder::edge_cov_tree::ptr
sobolev_level_cov(asawa::rod::rod &level_rod, int ell,
                  const calder::edge_cov_tree::ptr &fine) {
  if (ell == 0 && fine)
    return fine;
  return calder::build_rod_cov_tree(level_rod);
}

struct sobolev_mg_context {
  bool use_fallback = false;
  asawa::rod::rod *rod = nullptr;
  sobolev_tangent_point_force_config cfg{};
  real l0_abs = 0.0;
  calder::edge_cov_tree::ptr fine{};
  sobolev_mg_hook hook{};
  asawa::rod::residual_forest::ptr F{};
  std::vector<sobolev_mg_detail::level_ops> ops;
  int n_levels = 0;
};

/// Build the multigrid forest, covariance trees, weights, and constraints once
/// so multiple RHS solves (e.g. Schur CG constraints) reuse the hierarchy.
inline sobolev_mg_context
build_sobolev_mg_context(asawa::rod::rod &rod,
                         const sobolev_tangent_point_force_config &cfg,
                         real l0_abs, calder::edge_cov_tree::ptr fine = {},
                         const sobolev_mg_hook &hook = {}) {
  sobolev_mg_context ctx;
  ctx.rod = &rod;
  ctx.cfg = cfg;
  ctx.l0_abs = l0_abs;
  ctx.fine = std::move(fine);
  ctx.hook = hook;

  if (cfg.num_v_cycles <= 0 || cfg.max_levels == 1 || rod.x().empty()) {
    ctx.use_fallback = true;
    return ctx;
  }

  asawa::rod::rod::ptr Rptr(&rod, [](asawa::rod::rod *) {});
  ctx.F = asawa::rod::residual_forest::create(Rptr);
  if (!ctx.F || !ctx.F->valid() || ctx.F->n_levels() < 2) {
    ctx.use_fallback = true;
    return ctx;
  }

  int n_levels = ctx.F->n_levels();
  if (cfg.max_levels > 0)
    n_levels = std::min(n_levels, cfg.max_levels);
  if (n_levels < 2) {
    ctx.use_fallback = true;
    return ctx;
  }
  if (cfg.dense_cg_threshold > 0) {
    const auto below = static_cast<size_t>(cfg.dense_cg_threshold);
    while (n_levels < ctx.F->n_levels() &&
           ctx.F->level_rod(n_levels - 1)->corner_count() >= below)
      ++n_levels;
    for (int ell = 1; ell < n_levels; ++ell) {
      if (ctx.F->level_rod(ell)->corner_count() < below) {
        n_levels = ell + 1;
        break;
      }
    }
  }
  ctx.n_levels = n_levels;

  for (int ell = 0; ell + 1 < n_levels; ++ell)
    ctx.F->restrict_up(ell);

  std::vector<sobolev_mg_detail::level_ops> built_ops(
      static_cast<size_t>(n_levels));
  ctx.ops.swap(built_ops);
  for (int ell = 0; ell < n_levels; ++ell) {
    auto &op = ctx.ops[static_cast<size_t>(ell)];
    op.rod = ctx.F->level_rod(ell);
    op.dense = ell > 0 && cfg.dense_cg_threshold > 0 &&
               op.rod->corner_count() <
                   static_cast<size_t>(cfg.dense_cg_threshold);
    if (hook.build)
      hook.build(*op.rod, op.P, op.G, hook.ctx);
    const bool build_metric =
        (hook.max_metric_level < 0 || ell <= hook.max_metric_level);
    if (op.dense) {
      const auto E_dense = sobolev_detail::build_edges(*op.rod);
      real lavg_ell = real(0);
      for (real le : E_dense.ell)
        lavg_ell += le;
      if (E_dense.n > 0)
        lavg_ell /= static_cast<real>(E_dense.n);
      op.l0_level =
          (ell == 0) ? l0_abs : std::max(l0_abs, real(0.25) * lavg_ell);
      if (build_metric && hook.build_level_state) {
        hook.build_level_state(*op.rod, E_dense.ep0, E_dense.ep1, op.M_edge,
                               op.kernel_data, hook.metric_ctx);
      } else if (build_metric && hook.build_edge_metric) {
        hook.build_edge_metric(*op.rod, E_dense.ep0, E_dense.ep1, op.M_edge,
                               hook.metric_ctx);
      }
      continue;
    }
    op.cov = sobolev_level_cov(*op.rod, ell, ctx.fine);
    op.frozen = sobolev_detail::freeze_level(*op.rod, *op.cov);
    const auto &E = op.frozen.E;
    {
      real lavg_ell = real(0);
      for (real le : E.ell)
        lavg_ell += le;
      if (E.n > 0)
        lavg_ell /= static_cast<real>(E.n);
      op.l0_level =
          (ell == 0) ? l0_abs : std::max(l0_abs, real(0.25) * lavg_ell);
    }
    if (build_metric && hook.build_level_state) {
      hook.build_level_state(*op.rod, E.ep0, E.ep1, op.M_edge, op.kernel_data,
                             hook.metric_ctx);
    } else if (build_metric && hook.build_edge_metric) {
      hook.build_edge_metric(*op.rod, E.ep0, E.ep1, op.M_edge,
                             hook.metric_ctx);
    }
    const sobolev_edge_kernel_data *kd =
        op.kernel_data.active ? &op.kernel_data : nullptr;
    if (cfg.alpha_B != real(0)) {
      op.wB = sobolev_detail::build_cov_weights(
          *op.rod, E, cfg.p1, op.l0_level, cfg.bh_eps, cfg.cone_eps,
          /*use_tp_k=*/false, *op.cov, sobolev_detail::trapezoid_edge_quad(),
          kd);
      sobolev_detail::compile_cov_csr(op.wB, op.frozen.ell, E.n);
    }
    if (cfg.alpha_0 != real(0)) {
      op.wB0 = sobolev_detail::build_cov_weights(
          *op.rod, E, cfg.p1, op.l0_level, cfg.bh_eps, cfg.cone_eps,
          /*use_tp_k=*/true, *op.cov, sobolev_detail::trapezoid_edge_quad(),
          kd);
      sobolev_detail::compile_cov_csr(op.wB0, op.frozen.ell, E.n);
    }
    const sobolev_detail::cov_weight_rows *wB =
        cfg.alpha_B != real(0) ? &op.wB : nullptr;
    const sobolev_detail::cov_weight_rows *wB0 =
        cfg.alpha_0 != real(0) ? &op.wB0 : nullptr;
    const std::vector<mat3> *Me = nullptr;
    const std::vector<mat3> *MsB = nullptr;
    const std::vector<mat3> *Ms0 = nullptr;
    if (op.M_edge.size() == E.n) {
      Me = &op.M_edge;
      if (wB) {
        op.M_sumB = sobolev_detail::build_M_sum(
            E, *op.cov, *wB, op.frozen.ell, op.M_edge);
        MsB = &op.M_sumB;
      }
      if (wB0) {
        op.M_sum0 = sobolev_detail::build_M_sum(
            E, *op.cov, *wB0, op.frozen.ell, op.M_edge);
        Ms0 = &op.M_sum0;
      }
    }
    op.diag = sobolev_detail::jacobi_diag(
        *op.rod, cfg.alpha_B, cfg.alpha_0, cfg.p1, op.l0_level, cfg.bh_eps,
        op.cov.get(), cfg.cone_eps, wB, wB0, Me, MsB, Ms0, cfg.alpha_M);
    op.G.add_diag(op.diag);
  }
  return ctx;
}

inline std::vector<vec3>
sobolev_mg_solve_with_context(sobolev_mg_context &ctx,
                              const std::vector<vec3> &f) {
  const size_t n = f.size();
  if (n == 0)
    return f;
  if (ctx.use_fallback)
    return sobolev_jacobi_solve(*ctx.rod, f, ctx.cfg, ctx.l0_abs, ctx.fine,
                                ctx.hook);

  sobolev_mg_detail::level_notes().clear();
  sobolev_mg_detail::mg_pass() = -1;
  std::vector<vec3> g(n, vec3::Zero());
  sobolev_mg_detail::fmg_guess(*ctx.F, ctx.ops, ctx.cfg, ctx.l0_abs, 0,
                               ctx.n_levels, f, g);
  const int cycles = std::max(1, ctx.cfg.num_v_cycles);
  for (int c = 0; c < cycles; ++c) {
    sobolev_mg_detail::mg_pass() = c;
    sobolev_mg_detail::vcycle(*ctx.F, ctx.ops, ctx.cfg, ctx.l0_abs, 0,
                              ctx.n_levels, f, g);
  }
  sobolev_mg_detail::print_level_notes(sobolev_mg_detail::field_peak(g));
  sobolev_mg_detail::level_notes().clear();
  return g;
}

/// Solve Ag ≈ f by geometric V-cycle (Crane App. B.3) on residual_forest.
inline std::vector<vec3>
sobolev_mg_solve(asawa::rod::rod &rod, const std::vector<vec3> &f,
                 const sobolev_tangent_point_force_config &cfg, real l0_abs,
                 calder::edge_cov_tree::ptr fine = {},
                 const sobolev_mg_hook &hook = {}) {
  const size_t n = f.size();
  if (n == 0)
    return f;
  auto ctx =
      build_sobolev_mg_context(rod, cfg, l0_abs, std::move(fine), hook);
  return sobolev_mg_solve_with_context(ctx, f);
}

/// dÊ, before A^{-1}. The tree is the one the leaf evaluation just built.
struct sobolev_tp_rhs {
  std::vector<vec3> f;
  real l0 = 0.0;
  calder::edge_cov_tree::ptr cov;
};

inline sobolev_tp_rhs
sobolev_tp_energy_grad(asawa::rod::rod &rod, const asawa::rod::dynamic &dynamic,
                       const sobolev_tangent_point_force_config &cfg) {
  sobolev_tp_rhs out;
  out.l0 = cfg.l0 * dynamic._Cc;
  out.cov = calder::build_rod_cov_tree(rod);
  auto ev = sobolev_detail::eval_paper_tp(rod, cfg.tpe_alpha, cfg.tpe_beta,
                                          cfg.bh_eps);
  out.f = std::move(ev.grad);
  if (cfg.w != real(1.0)) {
    for (auto &a : out.f)
      a *= cfg.w;
  }
  auto add_binormal = [&](real weight, const std::vector<vec3> &force) {
    if (weight == real(0))
      return;
    const auto &x = rod.x();
    for (size_t i = 0; i < out.f.size() && i < force.size(); ++i) {
      const auto ci = asawa::rod::corner_id(static_cast<int>(i));
      const auto cp = rod.prev(ci);
      const auto cn = rod.next(ci);
      if (cp < asawa::rod::corner_id(0) || cn < asawa::rod::corner_id(0))
        continue;
      const size_t ip = static_cast<size_t>(static_cast<int>(cp));
      const size_t in = static_cast<size_t>(static_cast<int>(cn));
      if (ip >= x.size() || in >= x.size())
        continue;
      const vec3 tang = x[in] - x[ip];
      const vec3 curv = x[ip] - real(2) * x[i] + x[in];
      vec3 B = tang.cross(curv);
      const real b2 = B.squaredNorm();
      if (!(b2 > real(1e-24)))
        continue;
      B /= std::sqrt(b2);
      out.f[i] += weight * force[i].dot(B) * B;
    }
  };
  if (cfg.coulomb_w != real(0))
    add_binormal(cfg.coulomb_w,
                 calder::coulomb_force(rod, rod.x(), out.l0, cfg.coulomb_p));
  if (cfg.vortex_w != real(0))
    add_binormal(cfg.vortex_w,
                 calder::vortex_force(rod, rod.x(), rod.l0(), out.l0,
                                      cfg.vortex_p, cfg.vortex_q));
  return out;
}

/// dÊ then Ag = dÊ. The fine tree is reused only on level 0. Each coarser
/// forest rod gets its own covariance tree for the diagonal and every matvec.
inline std::vector<vec3>
sobolev_tp_gradient(asawa::rod::rod &rod, const asawa::rod::dynamic &dynamic,
                    const sobolev_tangent_point_force_config &cfg) {
  sobolev_tp_rhs rhs = sobolev_tp_energy_grad(rod, dynamic, cfg);
  return sobolev_mg_solve(rod, rhs.f, cfg, rhs.l0, std::move(rhs.cov));
}

inline real sobolev_quadratic_B(asawa::rod::rod &rod, real p, real l0_abs,
                                real bh_eps, const std::vector<vec3> &u,
                                const std::vector<vec3> &v) {
  std::vector<vec3> Bv;
  sobolev_detail::matvec_B(rod, v, p, l0_abs, bh_eps, Bv);
  real s = 0;
  for (size_t i = 0; i < u.size(); ++i)
    s += u[i].dot(Bv[i]);
  return s;
}

inline real sobolev_quadratic_B0(asawa::rod::rod &rod, real p, real l0_abs,
                                 real bh_eps, const std::vector<vec3> &u,
                                 const std::vector<vec3> &v) {
  std::vector<vec3> B0v;
  sobolev_detail::matvec_B0(rod, v, p, l0_abs, bh_eps, B0v);
  real s = 0;
  for (size_t i = 0; i < u.size(); ++i)
    s += u[i].dot(B0v[i]);
  return s;
}

} // namespace duchamp
} // namespace gaudi

#endif // GAUDI_DUCHAMP_TP_SOBOLEV_JACOBI_HPP
