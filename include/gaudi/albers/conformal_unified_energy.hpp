#ifndef GAUDI_ALBERS_CONFORMAL_UNIFIED_ENERGY_HPP
#define GAUDI_ALBERS_CONFORMAL_UNIFIED_ENERGY_HPP

/// Unified single-object conformal Lie/quaternion knot energy:
///
///   E = w * sum_{i != j} w_i w_j (||E_ij||^2)^{p/2}
///
/// combining under ONE squared norm and ONE O(N log N) Barnes-Hut tree:
///   - Mobius tangent+frame quaternion cocycle ||Q_ij||^2 = 1/4(K_T + K_n + K_b)
///   - Curve tangent-point Darboux term        ||T_ij||^2 = |T_i x r|^2 / s^2
///   - Lie-sphere curvature incidence          1/4 (c_{n,i}^2 + c_{b,i}^2 + c_{n,j}^2 + c_{b,j}^2)
///   - Plucker Lie-sphere Gram traces          K_n + K_b = -1/2 (S_{nn} + S_{bb})
///
/// Prototype & symbolic verification: `scripts/sympy/conformal_unified_energy.py`.

#include "gaudi/albers/curve_components.hpp"
#include "gaudi/albers/position_bvh.hpp"
#include "gaudi/common.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace gaudi {
namespace albers {

enum class conformal_energy_mode {
  lie_gram_full = 0, ///< 1/4(K_T+K_n+K_b) + curvature-sphere incidence (default)
  lie_gram_k = 1,    ///< O(4,2) Schur-Gram (K_n+K_b) + osculating curvature spheres
  lie_gram_0 = 2,    ///< Plucker plane Gram (kappa = 0)
  quat_mobius = 3,   ///< Pure Mobius-invariant quaternion cocycle ||Q_ij||^2
  quat_darboux = 4,  ///< Darboux 6-vector ||T_ij||^2 + ||Q_ij||^2
  custom = 5,        ///< Explicit (w_mobius, w_tp, w_sphere, w_plucker, use_osculating_kappa)
};

struct conformal_unified_config {
  conformal_energy_mode mode = conformal_energy_mode::lie_gram_full;
  real w = real(1.0);
  real p = real(3.0);
  real eps = real(1e-4);
  int skip_adjacent = 1;
  real bh_eps = real(0.25);   ///< <= 0 selects exact dense O(N^2)
  real cone_eps = real(0.35); ///< max frame cone shrinkage (1 - |X_bar|^2 <= cone_eps^2); <= 0 disables
  int leaf_quad_pts = 1;     ///< Near-field leaf edge quadrature order: 1 (midpoint), 2 (2x2 GL), 3 (3x3 GL)

  /// Explicit weights (used when `mode == conformal_energy_mode::custom`).
  real w_mobius = real(1.0);
  real w_tp = real(0.0);
  real w_sphere = real(1.0);
  real w_plucker = real(0.0);
  bool use_osculating_kappa = true;

  /// Length-free knot energy extensions:
  ///   E_total = w * (L^{w_scale_inv * (p - 2)} E_pair
  ///                  + w_elastic * sum_c L_c * int_c kappa^2 ds)
  real w_scale_inv = real(0.0); ///< Option A: 1.0 gives exact L^{p-2} E_pair scale invariance
  real w_elastic = real(0.0);   ///< Option B: per-component DER bending sum_c L_c * B_DER,c
  real elastic_delta = real(1e-4); ///< smooth hairpin guard in 1 + T_prv.T_i + delta
};

struct conformal_resolved_weights {
  real w_mob = real(1.0);
  real w_tp = real(0.0);
  real w_sph = real(1.0);
  real w_plucker = real(0.0);
  bool use_kappa = true;
};

inline conformal_resolved_weights
resolve_conformal_weights(const conformal_unified_config &cfg) {
  switch (cfg.mode) {
  case conformal_energy_mode::lie_gram_full:
    return {real(1.0), real(0.0), real(1.0), real(0.0), true};
  case conformal_energy_mode::lie_gram_k:
    return {real(0.0), real(0.0), real(1.0), real(1.0), true};
  case conformal_energy_mode::lie_gram_0:
    return {real(0.0), real(0.0), real(1.0), real(1.0), false};
  case conformal_energy_mode::quat_mobius:
    return {real(1.0), real(0.0), real(0.0), real(0.0), false};
  case conformal_energy_mode::quat_darboux:
    return {real(1.0), real(1.0), real(0.0), real(0.0), false};
  case conformal_energy_mode::custom:
  default:
    return {cfg.w_mobius, cfg.w_tp, cfg.w_sphere, cfg.w_plucker,
            cfg.use_osculating_kappa};
  }
}

struct conformal_edge_geom {
  int n = 0;
  curve_components comps;
  std::vector<int> nxt;
  std::vector<int> prv;

  std::vector<vec3> m;
  std::vector<real> w;
  std::vector<real> inv_w;
  std::vector<vec3> T;
  std::vector<vec3> e1;
  std::vector<vec3> e2;
  std::vector<vec3> n_vec;
  std::vector<vec3> b_vec;
  std::vector<vec3> d_ref;
  std::vector<real> d_dot_T;
  std::vector<real> inv_un;
  std::vector<real> ct;
  std::vector<real> st;

  // Discrete 3-midpoint circumcircle curvature:
  //   a = m_i - m_prv, b = m_nxt - m_i, c = m_nxt - m_prv
  //   k_vec = 2 * ((a x b) x c) / (|a| * |b| * |c|^2)
  std::vector<vec3> a;
  std::vector<vec3> b;
  std::vector<vec3> c;
  std::vector<real> la;
  std::vector<real> lb;
  std::vector<real> lc2;
  std::vector<vec3> axb;
  std::vector<real> den_k;
  std::vector<vec3> k_vec;
  std::vector<real> kn;
  std::vector<real> kb;
};

struct conformal_energy_result {
  real E = real(0.0);
  std::vector<vec3> grad_x;
  std::vector<real> grad_theta;
};

struct conformal_lie_field_sample {
  real signed_n = real(0.0);
  real signed_b = real(0.0);
  real tube_energy = real(0.0);
  vec3 grad_signed_n = vec3::Zero();
};

namespace detail_cu {

inline vec3 minimal_rot_vec(const vec3 &a, const vec3 &b, const vec3 &v) {
  const real c = a.dot(b);
  const vec3 ax = a.cross(b);
  vec3 out;
  if (real(1.0) + c > real(1e-10)) {
    const vec3 ax_v = ax.cross(v);
    out = v + ax_v + ax.cross(ax_v) / (real(1.0) + c);
  } else {
    out = -v;
  }
  out -= out.dot(b) * b;
  const real nrm = out.norm();
  if (nrm > real(1e-15))
    return out / nrm;
  vec3 ref = (std::abs(b[2]) < real(0.9)) ? vec3(0, 0, 1) : vec3(1, 0, 0);
  ref -= ref.dot(b) * b;
  return ref / std::max(ref.norm(), real(1e-15));
}

inline vec3 fallback_perp_dir(const vec3 &T) {
  vec3 ref = (std::abs(T[2]) < real(0.9)) ? vec3(0, 0, 1) : vec3(1, 0, 0);
  vec3 u = ref - ref.dot(T) * T;
  const real un = u.norm();
  return (un > real(1e-15)) ? vec3(u / un) : vec3::UnitY();
}

} // namespace detail_cu

inline std::vector<vec3>
init_conformal_bishop_refs(const std::vector<vec3> &x,
                           const curve_components &comps) {
  const int n = static_cast<int>(x.size());
  std::vector<vec3> d0(static_cast<size_t>(n), vec3::UnitY());
  if (n <= 0)
    return d0;

  std::vector<int> nxt, prv;
  comps.build_next_prev(n, nxt, prv);
  std::vector<vec3> T(static_cast<size_t>(n), vec3::UnitX());
  for (int i = 0; i < n; ++i) {
    const vec3 e = x[static_cast<size_t>(nxt[static_cast<size_t>(i)])] -
                   x[static_cast<size_t>(i)];
    const real w = e.norm();
    T[static_cast<size_t>(i)] =
        (w > real(1e-15)) ? vec3(e / w) : vec3::UnitX();
  }

  const int kcomp = comps.count();
  for (int cid = 0; cid < kcomp; ++cid) {
    const auto rg = comps.range(cid, n);
    const int c0 = rg.first;
    const int c1 = rg.second;
    if (c1 <= c0)
      continue;
    d0[static_cast<size_t>(c0)] =
        detail_cu::fallback_perp_dir(T[static_cast<size_t>(c0)]);
    for (int k = c0; k + 1 < c1; ++k) {
      d0[static_cast<size_t>(k + 1)] = detail_cu::minimal_rot_vec(
          T[static_cast<size_t>(k)], T[static_cast<size_t>(k + 1)],
          d0[static_cast<size_t>(k)]);
    }
  }
  return d0;
}

inline conformal_edge_geom build_conformal_edge_geom(
    const std::vector<vec3> &x,
    const std::vector<vec3> *d_ref_opt = nullptr,
    const std::vector<real> *theta_opt = nullptr,
    const curve_components *comps_opt = nullptr, int n0 = 0,
    bool use_osculating_kappa = true) {
  conformal_edge_geom eg;
  const int n = static_cast<int>(x.size());
  eg.n = n;
  eg.comps = curve_components::resolve(n, n0, comps_opt);
  if (n <= 0)
    return eg;

  eg.comps.build_next_prev(n, eg.nxt, eg.prv);

  const size_t sn = static_cast<size_t>(n);
  eg.m.resize(sn);
  eg.w.resize(sn);
  eg.inv_w.resize(sn);
  eg.T.resize(sn);
  eg.e1.resize(sn);
  eg.e2.resize(sn);
  eg.n_vec.resize(sn);
  eg.b_vec.resize(sn);
  eg.d_ref.resize(sn);
  eg.d_dot_T.resize(sn);
  eg.inv_un.resize(sn);
  eg.ct.resize(sn);
  eg.st.resize(sn);

  for (int i = 0; i < n; ++i) {
    const size_t si = static_cast<size_t>(i);
    const size_t ni = static_cast<size_t>(eg.nxt[si]);
    const vec3 e = x[ni] - x[si];
    eg.m[si] = real(0.5) * (x[si] + x[ni]);
    const real wi = e.norm();
    eg.w[si] = wi;
    eg.inv_w[si] = real(1.0) / std::max(wi, real(1e-15));
    eg.T[si] = (wi > real(1e-15)) ? vec3(e * eg.inv_w[si]) : vec3::UnitX();
  }

  std::vector<vec3> bishop_fallback;
  const bool have_dref = (d_ref_opt && static_cast<int>(d_ref_opt->size()) == n);
  if (!have_dref)
    bishop_fallback = init_conformal_bishop_refs(x, eg.comps);

  for (int i = 0; i < n; ++i) {
    const size_t si = static_cast<size_t>(i);
    const vec3 &Ti = eg.T[si];
    vec3 dr = have_dref ? (*d_ref_opt)[si] : bishop_fallback[si];
    real dt = dr.dot(Ti);
    vec3 u = dr - dt * Ti;
    real un = u.norm();
    if (!(un > real(1e-7))) {
      dr = detail_cu::fallback_perp_dir(Ti);
      dt = dr.dot(Ti);
      u = dr - dt * Ti;
      un = u.norm();
    }
    eg.d_ref[si] = dr;
    eg.d_dot_T[si] = dt;
    eg.inv_un[si] = real(1.0) / std::max(un, real(1e-15));
    eg.e1[si] = u * eg.inv_un[si];
    eg.e2[si] = Ti.cross(eg.e1[si]);

    const real th =
        (theta_opt && static_cast<int>(theta_opt->size()) == n)
            ? (*theta_opt)[si]
            : real(0.0);
    const real c = std::cos(th);
    const real s = std::sin(th);
    eg.ct[si] = c;
    eg.st[si] = s;
    eg.n_vec[si] = c * eg.e1[si] + s * eg.e2[si];
    eg.b_vec[si] = -s * eg.e1[si] + c * eg.e2[si];
  }

  eg.a.assign(sn, vec3::Zero());
  eg.b.assign(sn, vec3::Zero());
  eg.c.assign(sn, vec3::Zero());
  eg.la.assign(sn, real(1.0));
  eg.lb.assign(sn, real(1.0));
  eg.lc2.assign(sn, real(1.0));
  eg.axb.assign(sn, vec3::Zero());
  eg.den_k.assign(sn, real(1.0));
  eg.k_vec.assign(sn, vec3::Zero());
  eg.kn.assign(sn, real(0.0));
  eg.kb.assign(sn, real(0.0));

  for (int i = 0; i < n; ++i) {
    const size_t si = static_cast<size_t>(i);
    const size_t pi = static_cast<size_t>(eg.prv[si]);
    const size_t ni = static_cast<size_t>(eg.nxt[si]);
    const vec3 ai = eg.m[si] - eg.m[pi];
    const vec3 bi = eg.m[ni] - eg.m[si];
    const vec3 ci = eg.m[ni] - eg.m[pi];
    const real lai = std::max(ai.norm(), real(1e-15));
    const real lbi = std::max(bi.norm(), real(1e-15));
    const real lc2i = std::max(ci.squaredNorm(), real(1e-30));
    const vec3 axbi = ai.cross(bi);
    const real denki = lai * lbi * lc2i;
    const vec3 kvi = real(2.0) * axbi.cross(ci) / denki;

    eg.a[si] = ai;
    eg.b[si] = bi;
    eg.c[si] = ci;
    eg.la[si] = lai;
    eg.lb[si] = lbi;
    eg.lc2[si] = lc2i;
    eg.axb[si] = axbi;
    eg.den_k[si] = denki;
    eg.k_vec[si] = kvi;
    if (use_osculating_kappa) {
      eg.kn[si] = kvi.dot(eg.n_vec[si]);
      eg.kb[si] = kvi.dot(eg.b_vec[si]);
    }
  }

  return eg;
}

inline void pullback_conformal_edge_grads(
    const conformal_edge_geom &eg, const std::vector<vec3> &g_m,
    const std::vector<real> &g_w, const std::vector<vec3> &g_T,
    const std::vector<vec3> &g_n, const std::vector<vec3> &g_b,
    const std::vector<vec3> *g_kvec_opt, std::vector<vec3> &grad_x,
    std::vector<real> &grad_theta) {
  const int n = eg.n;
  const size_t sn = static_cast<size_t>(n);
  grad_x.assign(sn, vec3::Zero());
  grad_theta.assign(sn, real(0.0));
  if (n <= 0)
    return;

  std::vector<vec3> g_m_tot = g_m;
  if (g_kvec_opt && static_cast<int>(g_kvec_opt->size()) == n) {
    const auto &g_kvec = *g_kvec_opt;
    for (int i = 0; i < n; ++i) {
      const size_t si = static_cast<size_t>(i);
      const vec3 &gk = g_kvec[si];
      if (gk.squaredNorm() == real(0.0))
        continue;
      const size_t pi = static_cast<size_t>(eg.prv[si]);
      const size_t ni = static_cast<size_t>(eg.nxt[si]);
      const real dot_k = gk.dot(eg.k_vec[si]);
      const vec3 g_axbc = (real(2.0) / eg.den_k[si]) * gk;
      const vec3 g_axb = eg.c[si].cross(g_axbc);
      const vec3 g_c = g_axbc.cross(eg.axb[si]) -
                       (real(2.0) * dot_k / eg.lc2[si]) * eg.c[si];
      const vec3 g_a = eg.b[si].cross(g_axb) -
                       (dot_k / (eg.la[si] * eg.la[si])) * eg.a[si];
      const vec3 g_bc = g_axb.cross(eg.a[si]) -
                        (dot_k / (eg.lb[si] * eg.lb[si])) * eg.b[si];

      g_m_tot[si] += g_a - g_bc;
      g_m_tot[pi] += -g_a - g_c;
      g_m_tot[ni] += g_bc + g_c;
    }
  }

  for (int i = 0; i < n; ++i) {
    const size_t si = static_cast<size_t>(i);
    const size_t ni = static_cast<size_t>(eg.nxt[si]);
    const vec3 &gn = g_n[si];
    const vec3 &gb = g_b[si];
    grad_theta[si] = gn.dot(eg.b_vec[si]) - gb.dot(eg.n_vec[si]);

    const real ct = eg.ct[si];
    const real st = eg.st[si];
    const vec3 g_e1 = ct * gn - st * gb;
    const vec3 g_e2 = st * gn + ct * gb;

    const vec3 &Ti = eg.T[si];
    const vec3 &e1 = eg.e1[si];
    vec3 g_T_tot = g_T[si] + e1.cross(g_e2);
    const vec3 g_e1_tot = g_e1 + g_e2.cross(Ti);

    const vec3 h = (g_e1_tot - g_e1_tot.dot(e1) * e1) * eg.inv_un[si];
    const real h_dot_T = h.dot(Ti);
    g_T_tot -= h_dot_T * eg.d_ref[si] + eg.d_dot_T[si] * h;

    const vec3 g_T_perp =
        (g_T_tot - g_T_tot.dot(Ti) * Ti) * eg.inv_w[si];
    const vec3 g_e = g_T_perp + g_w[si] * Ti;

    const vec3 gm_half = real(0.5) * g_m_tot[si];
    grad_x[si] += gm_half - g_e;
    grad_x[ni] += gm_half + g_e;
  }
}

namespace detail_cu {

struct bh_moments {
  int ni = 0;
  bool with_sph = false;
  std::vector<real> M;
  std::vector<uint8_t> cone_ok;
  std::vector<vec3> m_sum;
  std::vector<vec3> T_sum;
  std::vector<vec3> n_sum;
  std::vector<vec3> b_sum;
  std::vector<real> kn2_sum;
  std::vector<real> kb2_sum;
  std::vector<vec3> kn_n_sum;
  std::vector<vec3> kb_b_sum;
  std::vector<mat3> nn_sum;
  std::vector<mat3> bb_sum;
};

struct bh_adjoints {
  int ni = 0;
  bool with_sph = false;
  std::vector<real> adj_M;
  std::vector<vec3> adj_m;
  std::vector<vec3> adj_T;
  std::vector<vec3> adj_n;
  std::vector<vec3> adj_b;
  std::vector<real> adj_kn2;
  std::vector<real> adj_kb2;
  std::vector<vec3> adj_knn;
  std::vector<vec3> adj_kbb;
  std::vector<mat3> adj_nn;
  std::vector<mat3> adj_bb;

  void init(int n_int, bool use_sph) {
    ni = n_int;
    with_sph = use_sph;
    const size_t sni = static_cast<size_t>(std::max(n_int, 0));
    adj_M.assign(sni, real(0.0));
    adj_m.assign(sni, vec3::Zero());
    adj_T.assign(sni, vec3::Zero());
    adj_n.assign(sni, vec3::Zero());
    adj_b.assign(sni, vec3::Zero());
    if (with_sph) {
      adj_kn2.assign(sni, real(0.0));
      adj_kb2.assign(sni, real(0.0));
      adj_knn.assign(sni, vec3::Zero());
      adj_kbb.assign(sni, vec3::Zero());
      adj_nn.assign(sni, mat3::Zero());
      adj_bb.assign(sni, mat3::Zero());
    }
  }

  void add_assign(const bh_adjoints &o) {
    const size_t sni = static_cast<size_t>(ni);
    for (size_t u = 0; u < sni; ++u) {
      adj_M[u] += o.adj_M[u];
      adj_m[u] += o.adj_m[u];
      adj_T[u] += o.adj_T[u];
      adj_n[u] += o.adj_n[u];
      adj_b[u] += o.adj_b[u];
    }
    if (with_sph) {
      for (size_t u = 0; u < sni; ++u) {
        adj_kn2[u] += o.adj_kn2[u];
        adj_kb2[u] += o.adj_kb2[u];
        adj_knn[u] += o.adj_knn[u];
        adj_kbb[u] += o.adj_kbb[u];
        adj_nn[u] += o.adj_nn[u];
        adj_bb[u] += o.adj_bb[u];
      }
    }
  }
};

struct grad_accum {
  int n = 0;
  std::vector<vec3> g_m;
  std::vector<real> g_w;
  std::vector<vec3> g_T;
  std::vector<vec3> g_n;
  std::vector<vec3> g_b;
  std::vector<real> g_kn;
  std::vector<real> g_kb;

  void init(int nn) {
    n = nn;
    const size_t sn = static_cast<size_t>(std::max(nn, 0));
    g_m.assign(sn, vec3::Zero());
    g_w.assign(sn, real(0.0));
    g_T.assign(sn, vec3::Zero());
    g_n.assign(sn, vec3::Zero());
    g_b.assign(sn, vec3::Zero());
    g_kn.assign(sn, real(0.0));
    g_kb.assign(sn, real(0.0));
  }

  void add_assign(const grad_accum &o) {
    const size_t sn = static_cast<size_t>(n);
    for (size_t k = 0; k < sn; ++k) {
      g_m[k] += o.g_m[k];
      g_w[k] += o.g_w[k];
      g_T[k] += o.g_T[k];
      g_n[k] += o.g_n[k];
      g_b[k] += o.g_b[k];
      g_kn[k] += o.g_kn[k];
      g_kb[k] += o.g_kb[k];
    }
  }
};

inline bh_moments build_bh_moments(const conformal_edge_geom &eg,
                                   const position_bvh &bvh, bool with_sph,
                                   real cone_eps) {
  bh_moments bm;
  const int ni = static_cast<int>(bvh.internal_nodes_.size());
  bm.ni = ni;
  bm.with_sph = with_sph;
  if (ni <= 0)
    return bm;

  const size_t sni = static_cast<size_t>(ni);
  bm.M.assign(sni, real(0.0));
  bm.cone_ok.assign(sni, uint8_t(1));
  bm.m_sum.assign(sni, vec3::Zero());
  bm.T_sum.assign(sni, vec3::Zero());
  bm.n_sum.assign(sni, vec3::Zero());
  bm.b_sum.assign(sni, vec3::Zero());
  if (with_sph) {
    bm.kn2_sum.assign(sni, real(0.0));
    bm.kb2_sum.assign(sni, real(0.0));
    bm.kn_n_sum.assign(sni, vec3::Zero());
    bm.kb_b_sum.assign(sni, vec3::Zero());
    bm.nn_sum.assign(sni, mat3::Zero());
    bm.bb_sum.assign(sni, mat3::Zero());
  }

  for (auto it = bvh.bfs_order_.rbegin(); it != bvh.bfs_order_.rend(); ++it) {
    const size_t uid = static_cast<size_t>(*it);
    const auto &node = bvh.internal_nodes_[uid];
    const index_t split = node.split;

    auto acc_child = [&](bool is_leaf, index_t cid) {
      if (is_leaf) {
        const size_t j = static_cast<size_t>(bvh.get_index(static_cast<size_t>(cid)));
        const real wj = eg.w[j];
        bm.M[uid] += wj;
        bm.m_sum[uid] += wj * eg.m[j];
        bm.T_sum[uid] += wj * eg.T[j];
        bm.n_sum[uid] += wj * eg.n_vec[j];
        bm.b_sum[uid] += wj * eg.b_vec[j];
        if (with_sph) {
          const real knj = eg.kn[j];
          const real kbj = eg.kb[j];
          bm.kn2_sum[uid] += wj * (knj * knj);
          bm.kb2_sum[uid] += wj * (kbj * kbj);
          bm.kn_n_sum[uid] += (wj * knj) * eg.n_vec[j];
          bm.kb_b_sum[uid] += (wj * kbj) * eg.b_vec[j];
          bm.nn_sum[uid].noalias() += wj * (eg.n_vec[j] * eg.n_vec[j].transpose());
          bm.bb_sum[uid].noalias() += wj * (eg.b_vec[j] * eg.b_vec[j].transpose());
        }
      } else {
        const size_t cu = static_cast<size_t>(cid);
        bm.M[uid] += bm.M[cu];
        bm.m_sum[uid] += bm.m_sum[cu];
        bm.T_sum[uid] += bm.T_sum[cu];
        bm.n_sum[uid] += bm.n_sum[cu];
        bm.b_sum[uid] += bm.b_sum[cu];
        if (with_sph) {
          bm.kn2_sum[uid] += bm.kn2_sum[cu];
          bm.kb2_sum[uid] += bm.kb2_sum[cu];
          bm.kn_n_sum[uid] += bm.kn_n_sum[cu];
          bm.kb_b_sum[uid] += bm.kb_b_sum[cu];
          bm.nn_sum[uid] += bm.nn_sum[cu];
          bm.bb_sum[uid] += bm.bb_sum[cu];
        }
      }
    };

    acc_child(split == node.start, split);
    acc_child(split + 1 == node.end, split + 1);
  }
  if (cone_eps > real(0.0)) {
    const real min_len2 =
        std::max(real(1.0) - cone_eps * cone_eps, real(0.0));
    for (size_t uid = 0; uid < sni; ++uid) {
      const real M = bm.M[uid];
      const real M2 = M * M;
      if (!(M2 > real(1e-30))) {
        bm.cone_ok[uid] = uint8_t(0);
        continue;
      }
      const real thr = min_len2 * M2;
      const bool ok = bm.T_sum[uid].squaredNorm() >= thr &&
                      bm.n_sum[uid].squaredNorm() >= thr &&
                      bm.b_sum[uid].squaredNorm() >= thr;
      bm.cone_ok[uid] = ok ? uint8_t(1) : uint8_t(0);
    }
  }
  return bm;
}

inline bool node_contains_skip_neighbor(const conformal_edge_geom &eg,
                                        const position_bvh &bvh, index_t nid,
                                        int i, int skip) {
  const vec3 &bmin = bvh.xyz_min(nid);
  const vec3 &bmax = bvh.xyz_max(nid);
  constexpr real pad = real(1e-12);
  auto in_box = [&](int idx) -> bool {
    const vec3 &p = eg.m[static_cast<size_t>(idx)];
    return (p[0] >= bmin[0] - pad && p[0] <= bmax[0] + pad &&
            p[1] >= bmin[1] - pad && p[1] <= bmax[1] + pad &&
            p[2] >= bmin[2] - pad && p[2] <= bmax[2] + pad);
  };
  if (in_box(i))
    return true;
  if (skip <= 0)
    return false;
  int fwd = i;
  int bwd = i;
  for (int s = 0; s < skip; ++s) {
    fwd = eg.nxt[static_cast<size_t>(fwd)];
    bwd = eg.prv[static_cast<size_t>(bwd)];
    if (in_box(fwd) || in_box(bwd))
      return true;
  }
  return false;
}

inline void leaf_gl_quad_rule(int q_pts, int &q_out, real xi_out[3],
                                real qw_out[3]) {
  q_out = std::clamp(q_pts, 1, 3);
  if (q_out == 1) {
    xi_out[0] = real(0.0);
    qw_out[0] = real(1.0);
    return;
  }
  if (q_out == 2) {
    // Gauss-Legendre 2-point on [-0.5, 0.5]
    constexpr real half_inv_sqrt3 = real(0.28867513459481288225);
    xi_out[0] = -half_inv_sqrt3;
    xi_out[1] = half_inv_sqrt3;
    qw_out[0] = real(0.5);
    qw_out[1] = real(0.5);
    return;
  }
  // Gauss-Legendre 3-point on [-0.5, 0.5]
  constexpr real half_sqrt3_5 = real(0.38729833462074168852);
  xi_out[0] = -half_sqrt3_5;
  xi_out[1] = real(0.0);
  xi_out[2] = half_sqrt3_5;
  qw_out[0] = real(5.0) / real(18.0);
  qw_out[1] = real(8.0) / real(18.0);
  qw_out[2] = real(5.0) / real(18.0);
}

inline real eval_pair_energy_only(
    const conformal_edge_geom &eg, const conformal_resolved_weights &rw,
    size_t i, size_t j, real eps2, real hp, real scale_w,
    int leaf_quad_pts = 1) {
  const real wi = eg.w[i];
  const real wj = eg.w[j];
  if (!(wi > real(0)) || !(wj > real(0)))
    return real(0);

  const vec3 &Ti = eg.T[i];
  const vec3 &Tj = eg.T[j];
  const vec3 &ni = eg.n_vec[i];
  const vec3 &nj = eg.n_vec[j];
  const vec3 &bi = eg.b_vec[i];
  const vec3 &bj = eg.b_vec[j];

  const real c_T = Ti.dot(Tj);
  const real c_n = ni.dot(nj);
  const real c_b = bi.dot(bj);
  const real kni = eg.kn[i];
  const real kbi = eg.kb[i];
  const real knj = eg.kn[j];
  const real kbj = eg.kb[j];

  int q = 1;
  real xi[3]{}, qw[3]{};
  leaf_gl_quad_rule(leaf_quad_pts, q, xi, qw);

  const vec3 ei = wi * Ti;
  const vec3 ej = wj * Tj;
  const vec3 &mi = eg.m[i];
  const vec3 &mj = eg.m[j];

  real E_pair = real(0.0);
  for (int qa = 0; qa < q; ++qa) {
    const vec3 pi = (xi[qa] == real(0.0)) ? mi : vec3(mi + xi[qa] * ei);
    for (int qb = 0; qb < q; ++qb) {
      const vec3 pj = (xi[qb] == real(0.0)) ? mj : vec3(mj + xi[qb] * ej);
      const vec3 r = pi - pj;
      const real r2 = r.squaredNorm();
      const real s = std::max(r2 + eps2, real(1e-30));
      const real inv_s = real(1.0) / s;
      const real inv_s2 = inv_s * inv_s;

      const real a_T = Ti.dot(r);
      const real b_T = Tj.dot(r);
      const real a_n = ni.dot(r);
      const real b_n = nj.dot(r);
      const real a_b = bi.dot(r);
      const real b_b = bj.dot(r);

      real norm2 = real(0.0);
      if (rw.w_mob != real(0.0)) {
        const real N_Q =
            real(0.25) * ((real(3.0) + c_T - c_n - c_b) * r2 -
                          real(2.0) * a_T * b_T + real(2.0) * a_n * b_n +
                          real(2.0) * a_b * b_b);
        norm2 += rw.w_mob * std::max(N_Q, real(0.0)) * inv_s2;
      }
      if (rw.w_tp != real(0.0)) {
        const real N_T = std::max(r2 - a_T * a_T, real(0.0));
        norm2 += rw.w_tp * N_T * inv_s2;
      }
      if (rw.w_plucker != real(0.0)) {
        const real raw_Kn =
            (real(1.0) - c_n) * inv_s + real(2.0) * a_n * b_n * inv_s2;
        const real raw_Kb =
            (real(1.0) - c_b) * inv_s + real(2.0) * a_b * b_b * inv_s2;
        norm2 += rw.w_plucker *
                 (std::max(raw_Kn, real(0.0)) + std::max(raw_Kb, real(0.0)));
      }
      if (rw.w_sph != real(0.0)) {
        const real cni = -kni - real(2.0) * a_n * inv_s;
        const real cbi = -kbi - real(2.0) * a_b * inv_s;
        const real cnj = -knj + real(2.0) * b_n * inv_s;
        const real cbj = -kbj + real(2.0) * b_b * inv_s;
        norm2 += rw.w_sph * real(0.25) *
                 (cni * cni + cbi * cbi + cnj * cnj + cbj * cbj);
      }

      const real base = std::max(norm2, real(0.0)) + real(1e-30);
      const real q_scale = scale_w * qw[qa] * qw[qb];
      E_pair += q_scale * wi * wj * std::pow(base, hp);
    }
  }
  return E_pair;
}

inline real eval_pair_grad(
    const conformal_edge_geom &eg, const conformal_resolved_weights &rw,
    size_t i, size_t j, real eps2, real hp, real scale_w, grad_accum &acc,
    int leaf_quad_pts = 1) {
  const real wi = eg.w[i];
  const real wj = eg.w[j];
  if (!(wi > real(0)) || !(wj > real(0)))
    return real(0);

  const vec3 &Ti = eg.T[i];
  const vec3 &Tj = eg.T[j];
  const vec3 &ni = eg.n_vec[i];
  const vec3 &nj = eg.n_vec[j];
  const vec3 &bi = eg.b_vec[i];
  const vec3 &bj = eg.b_vec[j];

  const real c_T = Ti.dot(Tj);
  const real c_n = ni.dot(nj);
  const real c_b = bi.dot(bj);
  const real kni = eg.kn[i];
  const real kbi = eg.kb[i];
  const real knj = eg.kn[j];
  const real kbj = eg.kb[j];

  int q = 1;
  real xi[3]{}, qw[3]{};
  leaf_gl_quad_rule(leaf_quad_pts, q, xi, qw);

  const vec3 ei = wi * Ti;
  const vec3 ej = wj * Tj;
  const vec3 &mi = eg.m[i];
  const vec3 &mj = eg.m[j];

  real E_pair_sum = real(0.0);
  for (int qa = 0; qa < q; ++qa) {
    const real xi_a = xi[qa];
    const vec3 pi = (xi_a == real(0.0)) ? mi : vec3(mi + xi_a * ei);
    for (int qb = 0; qb < q; ++qb) {
      const real xi_b = xi[qb];
      const vec3 pj = (xi_b == real(0.0)) ? mj : vec3(mj + xi_b * ej);
      const vec3 r = pi - pj;
      const real r2 = r.squaredNorm();
      const real s = std::max(r2 + eps2, real(1e-30));
      const real inv_s = real(1.0) / s;
      const real inv_s2 = inv_s * inv_s;

      const real a_T = Ti.dot(r);
      const real b_T = Tj.dot(r);
      const real a_n = ni.dot(r);
      const real b_n = nj.dot(r);
      const real a_b = bi.dot(r);
      const real b_b = bj.dot(r);

      real norm2 = real(0.0);
      real fQ = real(0.0), fT = real(0.0);
      real mKn = real(0.0), mKb = real(0.0);
      real cni = real(0.0), cbi = real(0.0), cnj = real(0.0), cbj = real(0.0);
      real N_Q_pos = real(0.0), N_T_pos = real(0.0);

      if (rw.w_mob != real(0.0)) {
        const real N_Q =
            real(0.25) * ((real(3.0) + c_T - c_n - c_b) * r2 -
                          real(2.0) * a_T * b_T + real(2.0) * a_n * b_n +
                          real(2.0) * a_b * b_b);
        if (N_Q > real(0.0)) {
          N_Q_pos = N_Q;
          norm2 += rw.w_mob * N_Q * inv_s2;
          fQ = rw.w_mob;
        }
      }
      if (rw.w_tp != real(0.0)) {
        const real N_T = r2 - a_T * a_T;
        if (N_T > real(0.0)) {
          N_T_pos = N_T;
          norm2 += rw.w_tp * N_T * inv_s2;
          fT = rw.w_tp;
        }
      }
      const real raw_Kn =
          (real(1.0) - c_n) * inv_s + real(2.0) * a_n * b_n * inv_s2;
      const real raw_Kb =
          (real(1.0) - c_b) * inv_s + real(2.0) * a_b * b_b * inv_s2;
      if (rw.w_plucker != real(0.0)) {
        if (raw_Kn > real(0.0)) {
          norm2 += rw.w_plucker * raw_Kn;
          mKn = rw.w_plucker;
        }
        if (raw_Kb > real(0.0)) {
          norm2 += rw.w_plucker * raw_Kb;
          mKb = rw.w_plucker;
        }
      }
      if (rw.w_sph != real(0.0)) {
        cni = -kni - real(2.0) * a_n * inv_s;
        cbi = -kbi - real(2.0) * a_b * inv_s;
        cnj = -knj + real(2.0) * b_n * inv_s;
        cbj = -kbj + real(2.0) * b_b * inv_s;
        norm2 += rw.w_sph * real(0.25) *
                 (cni * cni + cbi * cbi + cnj * cnj + cbj * cbj);
      }

      const real q_scale = scale_w * qw[qa] * qw[qb];
      const real base = std::max(norm2, real(0.0)) + real(1e-30);
      const real ker = q_scale * std::pow(base, hp);
      const real E_ab = wi * wj * ker;
      E_pair_sum += E_ab;
      const real d_norm2 =
          wi * wj * q_scale * (hp * std::pow(base, hp - real(1.0)));

      acc.g_w[i] += wj * ker;
      acc.g_w[j] += wi * ker;

      const real dn_dN = d_norm2 * inv_s2;
      const real norm2_qt = (fQ * N_Q_pos + fT * N_T_pos) * inv_s2;

      real dn_dr2 = (-real(2.0) * d_norm2 * norm2_qt * inv_s) +
                    dn_dN * (fT + fQ * real(0.25) * (real(3.0) + c_T - c_n - c_b));
      const real dn_daT = dn_dN * (-real(2.0) * fT * a_T - real(0.5) * fQ * b_T);
      const real dn_dbT = dn_dN * (-real(0.5) * fQ * a_T);
      const real dn_dcT = dn_dN * (real(0.25) * fQ * r2);

      real dn_dan = dn_dN * (real(0.5) * fQ * b_n);
      real dn_dbn = dn_dN * (real(0.5) * fQ * a_n);
      real dn_dcn = dn_dN * (-real(0.25) * fQ * r2);

      real dn_dab = dn_dN * (real(0.5) * fQ * b_b);
      real dn_dbb = dn_dN * (real(0.5) * fQ * a_b);
      real dn_dcb = dn_dN * (-real(0.25) * fQ * r2);

      if (mKn != real(0.0)) {
        const real gKn = d_norm2 * mKn;
        dn_dr2 += gKn * (-(real(1.0) - c_n) * inv_s2 -
                         real(4.0) * a_n * b_n * inv_s * inv_s2);
        dn_dan += gKn * (real(2.0) * b_n * inv_s2);
        dn_dbn += gKn * (real(2.0) * a_n * inv_s2);
        dn_dcn += gKn * (-inv_s);
      }
      if (mKb != real(0.0)) {
        const real gKb = d_norm2 * mKb;
        dn_dr2 += gKb * (-(real(1.0) - c_b) * inv_s2 -
                         real(4.0) * a_b * b_b * inv_s * inv_s2);
        dn_dab += gKb * (real(2.0) * b_b * inv_s2);
        dn_dbb += gKb * (real(2.0) * a_b * inv_s2);
        dn_dcb += gKb * (-inv_s);
      }
      if (rw.w_sph != real(0.0)) {
        const real ws = real(0.5) * rw.w_sph * d_norm2;
        const real gcni = ws * cni;
        const real gcbi = ws * cbi;
        const real gcnj = ws * cnj;
        const real gcbj = ws * cbj;
        dn_dr2 += gcni * (real(2.0) * a_n * inv_s2) +
                  gcbi * (real(2.0) * a_b * inv_s2) +
                  gcnj * (-real(2.0) * b_n * inv_s2) +
                  gcbj * (-real(2.0) * b_b * inv_s2);
        dn_dan += gcni * (-real(2.0) * inv_s);
        dn_dab += gcbi * (-real(2.0) * inv_s);
        dn_dbn += gcnj * (real(2.0) * inv_s);
        dn_dbb += gcbj * (real(2.0) * inv_s);
        if (rw.use_kappa) {
          acc.g_kn[i] -= gcni;
          acc.g_kb[i] -= gcbi;
          acc.g_kn[j] -= gcnj;
          acc.g_kb[j] -= gcbj;
        }
      }

      const vec3 g_r = real(2.0) * dn_dr2 * r + dn_daT * Ti + dn_dbT * Tj +
                       dn_dan * ni + dn_dbn * nj + dn_dab * bi + dn_dbb * bj;
      acc.g_m[i] += g_r;
      acc.g_m[j] -= g_r;
      if (xi_a != real(0.0)) {
        acc.g_w[i] += xi_a * g_r.dot(Ti);
        acc.g_T[i] += (xi_a * wi) * g_r;
      }
      if (xi_b != real(0.0)) {
        acc.g_w[j] -= xi_b * g_r.dot(Tj);
        acc.g_T[j] -= (xi_b * wj) * g_r;
      }

      acc.g_T[i] += dn_daT * r + dn_dcT * Tj;
      acc.g_T[j] += dn_dbT * r + dn_dcT * Ti;
      acc.g_n[i] += dn_dan * r + dn_dcn * nj;
      acc.g_n[j] += dn_dbn * r + dn_dcn * ni;
      acc.g_b[i] += dn_dab * r + dn_dcb * bj;
      acc.g_b[j] += dn_dbb * r + dn_dcb * bi;
    }
  }
  return E_pair_sum;
}

inline real eval_cluster_energy_only(
    const conformal_edge_geom &eg, const conformal_resolved_weights &rw,
    const bh_moments &bm, size_t i, size_t u, real eps2, real hp, real scale_w) {
  const real wi = eg.w[i];
  const real M = bm.M[u];
  if (!(wi > real(0)) || !(M > real(1e-30)))
    return real(0);

  const real invM = real(1.0) / M;
  const vec3 m_bar = bm.m_sum[u] * invM;
  const vec3 T_bar = bm.T_sum[u] * invM;
  const vec3 n_bar = bm.n_sum[u] * invM;
  const vec3 b_bar = bm.b_sum[u] * invM;

  const vec3 r = eg.m[i] - m_bar;
  const real r2 = r.squaredNorm();
  const real s = std::max(r2 + eps2, real(1e-30));
  const real inv_s = real(1.0) / s;
  const real inv_s2 = inv_s * inv_s;

  const vec3 &Ti = eg.T[i];
  const vec3 &ni = eg.n_vec[i];
  const vec3 &bi = eg.b_vec[i];

  const real a_T = Ti.dot(r);
  const real b_T = T_bar.dot(r);
  const real c_T = Ti.dot(T_bar);
  const real a_n = ni.dot(r);
  const real b_n = n_bar.dot(r);
  const real c_n = ni.dot(n_bar);
  const real a_b = bi.dot(r);
  const real b_b = b_bar.dot(r);
  const real c_b = bi.dot(b_bar);

  real norm2 = real(0.0);
  if (rw.w_mob != real(0.0)) {
    const real N_Q =
        real(0.25) * ((real(3.0) + c_T - c_n - c_b) * r2 -
                      real(2.0) * a_T * b_T + real(2.0) * a_n * b_n +
                      real(2.0) * a_b * b_b);
    norm2 += rw.w_mob * std::max(N_Q, real(0.0)) * inv_s2;
  }
  if (rw.w_tp != real(0.0)) {
    const real N_T = std::max(r2 - a_T * a_T, real(0.0));
    norm2 += rw.w_tp * N_T * inv_s2;
  }
  if (rw.w_plucker != real(0.0)) {
    const real raw_Kn = (real(1.0) - c_n) * inv_s + real(2.0) * a_n * b_n * inv_s2;
    const real raw_Kb = (real(1.0) - c_b) * inv_s + real(2.0) * a_b * b_b * inv_s2;
    norm2 += rw.w_plucker *
             (std::max(raw_Kn, real(0.0)) + std::max(raw_Kb, real(0.0)));
  }
  if (rw.w_sph != real(0.0)) {
    const real cni = -eg.kn[i] - real(2.0) * a_n * inv_s;
    const real cbi = -eg.kb[i] - real(2.0) * a_b * inv_s;
    const real kn2_bar = bm.kn2_sum[u] * invM;
    const real kb2_bar = bm.kb2_sum[u] * invM;
    const vec3 knn_bar = bm.kn_n_sum[u] * invM;
    const vec3 kbb_bar = bm.kb_b_sum[u] * invM;
    const mat3 nn_bar = bm.nn_sum[u] * invM;
    const mat3 bb_bar = bm.bb_sum[u] * invM;
    const real avg_cnj2 = std::max(
        kn2_bar - real(4.0) * knn_bar.dot(r) * inv_s +
            real(4.0) * r.dot(nn_bar * r) * inv_s2,
        real(0.0));
    const real avg_cbj2 = std::max(
        kb2_bar - real(4.0) * kbb_bar.dot(r) * inv_s +
            real(4.0) * r.dot(bb_bar * r) * inv_s2,
        real(0.0));
    norm2 += rw.w_sph * real(0.25) * (cni * cni + cbi * cbi + avg_cnj2 + avg_cbj2);
  }

  const real base = std::max(norm2, real(0.0)) + real(1e-30);
  return scale_w * wi * M * std::pow(base, hp);
}

inline real eval_cluster_grad(
    const conformal_edge_geom &eg, const conformal_resolved_weights &rw,
    const bh_moments &bm, size_t i, size_t u, real eps2, real hp, real scale_w,
    grad_accum &acc, bh_adjoints &adj) {
  const real wi = eg.w[i];
  const real M = bm.M[u];
  if (!(wi > real(0)) || !(M > real(1e-30)))
    return real(0);

  const real invM = real(1.0) / M;
  const vec3 m_bar = bm.m_sum[u] * invM;
  const vec3 T_bar = bm.T_sum[u] * invM;
  const vec3 n_bar = bm.n_sum[u] * invM;
  const vec3 b_bar = bm.b_sum[u] * invM;

  const vec3 r = eg.m[i] - m_bar;
  const real r2 = r.squaredNorm();
  const real s = std::max(r2 + eps2, real(1e-30));
  const real inv_s = real(1.0) / s;
  const real inv_s2 = inv_s * inv_s;

  const vec3 &Ti = eg.T[i];
  const vec3 &ni = eg.n_vec[i];
  const vec3 &bi = eg.b_vec[i];

  const real a_T = Ti.dot(r);
  const real b_T = T_bar.dot(r);
  const real c_T = Ti.dot(T_bar);
  const real a_n = ni.dot(r);
  const real b_n = n_bar.dot(r);
  const real c_n = ni.dot(n_bar);
  const real a_b = bi.dot(r);
  const real b_b = b_bar.dot(r);
  const real c_b = bi.dot(b_bar);

  real norm2 = real(0.0);
  real fQ = real(0.0), fT = real(0.0), N_Q_pos = real(0.0), N_T_pos = real(0.0);
  real mKn = real(0.0), mKb = real(0.0);
  real cni = real(0.0), cbi = real(0.0);
  real kn2_bar = real(0.0), kb2_bar = real(0.0);
  vec3 knn_bar = vec3::Zero(), kbb_bar = vec3::Zero();
  mat3 nn_bar = mat3::Zero(), bb_bar = mat3::Zero();
  bool act_cnj = false, act_cbj = false;

  if (rw.w_mob != real(0.0)) {
    const real N_Q =
        real(0.25) * ((real(3.0) + c_T - c_n - c_b) * r2 -
                      real(2.0) * a_T * b_T + real(2.0) * a_n * b_n +
                      real(2.0) * a_b * b_b);
    if (N_Q > real(0.0)) {
      N_Q_pos = N_Q;
      norm2 += rw.w_mob * N_Q * inv_s2;
      fQ = rw.w_mob;
    }
  }
  if (rw.w_tp != real(0.0)) {
    const real N_T = r2 - a_T * a_T;
    if (N_T > real(0.0)) {
      N_T_pos = N_T;
      norm2 += rw.w_tp * N_T * inv_s2;
      fT = rw.w_tp;
    }
  }
  const real raw_Kn = (real(1.0) - c_n) * inv_s + real(2.0) * a_n * b_n * inv_s2;
  const real raw_Kb = (real(1.0) - c_b) * inv_s + real(2.0) * a_b * b_b * inv_s2;
  if (rw.w_plucker != real(0.0)) {
    if (raw_Kn > real(0.0)) {
      norm2 += rw.w_plucker * raw_Kn;
      mKn = rw.w_plucker;
    }
    if (raw_Kb > real(0.0)) {
      norm2 += rw.w_plucker * raw_Kb;
      mKb = rw.w_plucker;
    }
  }
  if (rw.w_sph != real(0.0)) {
    cni = -eg.kn[i] - real(2.0) * a_n * inv_s;
    cbi = -eg.kb[i] - real(2.0) * a_b * inv_s;
    kn2_bar = bm.kn2_sum[u] * invM;
    kb2_bar = bm.kb2_sum[u] * invM;
    knn_bar = bm.kn_n_sum[u] * invM;
    kbb_bar = bm.kb_b_sum[u] * invM;
    nn_bar = bm.nn_sum[u] * invM;
    bb_bar = bm.bb_sum[u] * invM;
    const real cnj_raw = kn2_bar - real(4.0) * knn_bar.dot(r) * inv_s +
                         real(4.0) * r.dot(nn_bar * r) * inv_s2;
    const real cbj_raw = kb2_bar - real(4.0) * kbb_bar.dot(r) * inv_s +
                         real(4.0) * r.dot(bb_bar * r) * inv_s2;
    act_cnj = cnj_raw > real(0.0);
    act_cbj = cbj_raw > real(0.0);
    norm2 += rw.w_sph * real(0.25) *
             (cni * cni + cbi * cbi +
              (act_cnj ? cnj_raw : real(0.0)) +
              (act_cbj ? cbj_raw : real(0.0)));
  }

  const real base = std::max(norm2, real(0.0)) + real(1e-30);
  const real ker = scale_w * std::pow(base, hp);
  const real E_iu = wi * M * ker;
  const real d_norm2 = wi * M * scale_w * (hp * std::pow(base, hp - real(1.0)));

  acc.g_w[i] += M * ker;

  const real dn_dN = d_norm2 * inv_s2;
  const real norm2_qt = (fQ * N_Q_pos + fT * N_T_pos) * inv_s2;
  real dn_dr2 = (-real(2.0) * d_norm2 * norm2_qt * inv_s) +
                dn_dN * (fT + fQ * real(0.25) * (real(3.0) + c_T - c_n - c_b));
  const real dn_daT = dn_dN * (-real(2.0) * fT * a_T - real(0.5) * fQ * b_T);
  const real dn_dbT = dn_dN * (-real(0.5) * fQ * a_T);
  const real dn_dcT = dn_dN * (real(0.25) * fQ * r2);

  real dn_dan = dn_dN * (real(0.5) * fQ * b_n);
  real dn_dbn = dn_dN * (real(0.5) * fQ * a_n);
  real dn_dcn = dn_dN * (-real(0.25) * fQ * r2);

  real dn_dab = dn_dN * (real(0.5) * fQ * b_b);
  real dn_dbb = dn_dN * (real(0.5) * fQ * a_b);
  real dn_dcb = dn_dN * (-real(0.25) * fQ * r2);

  if (mKn != real(0.0)) {
    const real gKn = d_norm2 * mKn;
    dn_dr2 += gKn * (-(real(1.0) - c_n) * inv_s2 - real(4.0) * a_n * b_n * inv_s * inv_s2);
    dn_dan += gKn * (real(2.0) * b_n * inv_s2);
    dn_dbn += gKn * (real(2.0) * a_n * inv_s2);
    dn_dcn += gKn * (-inv_s);
  }
  if (mKb != real(0.0)) {
    const real gKb = d_norm2 * mKb;
    dn_dr2 += gKb * (-(real(1.0) - c_b) * inv_s2 - real(4.0) * a_b * b_b * inv_s * inv_s2);
    dn_dab += gKb * (real(2.0) * b_b * inv_s2);
    dn_dbb += gKb * (real(2.0) * a_b * inv_s2);
    dn_dcb += gKb * (-inv_s);
  }

  vec3 g_r_extra = vec3::Zero();
  real d_kn2bar = real(0.0), d_kb2bar = real(0.0);
  vec3 d_knnbar = vec3::Zero(), d_kbbbar = vec3::Zero();
  mat3 d_nnbar = mat3::Zero(), d_bbbar = mat3::Zero();

  if (rw.w_sph != real(0.0)) {
    const real ws = real(0.5) * rw.w_sph * d_norm2;
    const real gcni = ws * cni;
    const real gcbi = ws * cbi;
    dn_dr2 += gcni * (real(2.0) * a_n * inv_s2) +
              gcbi * (real(2.0) * a_b * inv_s2);
    dn_dan += gcni * (-real(2.0) * inv_s);
    dn_dab += gcbi * (-real(2.0) * inv_s);
    if (rw.use_kappa) {
      acc.g_kn[i] -= gcni;
      acc.g_kb[i] -= gcbi;
    }

    const real g_avg = real(0.25) * rw.w_sph * d_norm2;
    if (act_cnj) {
      const vec3 nn_r = nn_bar * r;
      const real r_nn_r = r.dot(nn_r);
      const real knn_r = knn_bar.dot(r);
      g_r_extra += g_avg * (-real(4.0) * inv_s * knn_bar +
                            real(8.0) * inv_s2 * nn_r);
      dn_dr2 += g_avg * (real(4.0) * inv_s2 * knn_r -
                         real(8.0) * inv_s * inv_s2 * r_nn_r);
      d_kn2bar = g_avg;
      d_knnbar = (-real(4.0) * g_avg * inv_s) * r;
      d_nnbar = (real(4.0) * g_avg * inv_s2) * (r * r.transpose());
    }
    if (act_cbj) {
      const vec3 bb_r = bb_bar * r;
      const real r_bb_r = r.dot(bb_r);
      const real kbb_r = kbb_bar.dot(r);
      g_r_extra += g_avg * (-real(4.0) * inv_s * kbb_bar +
                            real(8.0) * inv_s2 * bb_r);
      dn_dr2 += g_avg * (real(4.0) * inv_s2 * kbb_r -
                         real(8.0) * inv_s * inv_s2 * r_bb_r);
      d_kb2bar = g_avg;
      d_kbbbar = (-real(4.0) * g_avg * inv_s) * r;
      d_bbbar = (real(4.0) * g_avg * inv_s2) * (r * r.transpose());
    }
  }

  const vec3 g_r = real(2.0) * dn_dr2 * r + g_r_extra + dn_daT * Ti +
                   dn_dbT * T_bar + dn_dan * ni + dn_dbn * n_bar +
                   dn_dab * bi + dn_dbb * b_bar;

  acc.g_m[i] += g_r;
  acc.g_T[i] += dn_daT * r + dn_dcT * T_bar;
  acc.g_n[i] += dn_dan * r + dn_dcn * n_bar;
  acc.g_b[i] += dn_dab * r + dn_dcb * b_bar;

  const vec3 d_mbar = -g_r;
  const vec3 d_Tbar = dn_dbT * r + dn_dcT * Ti;
  const vec3 d_nbar = dn_dbn * r + dn_dcn * ni;
  const vec3 d_bbar = dn_dbb * r + dn_dcb * bi;

  adj.adj_m[u] += invM * d_mbar;
  adj.adj_T[u] += invM * d_Tbar;
  adj.adj_n[u] += invM * d_nbar;
  adj.adj_b[u] += invM * d_bbar;

  real m_corr = d_mbar.dot(m_bar) + d_Tbar.dot(T_bar) + d_nbar.dot(n_bar) +
                d_bbar.dot(b_bar);
  if (bm.with_sph) {
    adj.adj_kn2[u] += invM * d_kn2bar;
    adj.adj_kb2[u] += invM * d_kb2bar;
    adj.adj_knn[u] += invM * d_knnbar;
    adj.adj_kbb[u] += invM * d_kbbbar;
    adj.adj_nn[u] += invM * d_nnbar;
    adj.adj_bb[u] += invM * d_bbbar;
    m_corr += d_kn2bar * kn2_bar + d_kb2bar * kb2_bar +
              d_knnbar.dot(knn_bar) + d_kbbbar.dot(kbb_bar) +
              (d_nnbar.cwiseProduct(nn_bar)).sum() +
              (d_bbbar.cwiseProduct(bb_bar)).sum();
  }
  adj.adj_M[u] += wi * ker - invM * m_corr;

  return E_iu;
}

inline void distribute_bh_adjoints(
    const conformal_edge_geom &eg, const conformal_resolved_weights &rw,
    const position_bvh &bvh, bh_adjoints &adj, grad_accum &acc) {
  if (adj.ni <= 0)
    return;

  for (index_t nid : bvh.bfs_order_) {
    const size_t uid = static_cast<size_t>(nid);
    const auto &node = bvh.internal_nodes_[uid];
    const index_t split = node.split;

    auto push_child = [&](bool is_leaf, index_t cid) {
      if (is_leaf) {
        const size_t j =
            static_cast<size_t>(bvh.get_index(static_cast<size_t>(cid)));
        const real wj = eg.w[j];
        real gwj = adj.adj_M[uid] + adj.adj_m[uid].dot(eg.m[j]) +
                   adj.adj_T[uid].dot(eg.T[j]) +
                   adj.adj_n[uid].dot(eg.n_vec[j]) +
                   adj.adj_b[uid].dot(eg.b_vec[j]);
        acc.g_m[j] += wj * adj.adj_m[uid];
        acc.g_T[j] += wj * adj.adj_T[uid];
        acc.g_n[j] += wj * adj.adj_n[uid];
        acc.g_b[j] += wj * adj.adj_b[uid];
        if (adj.with_sph) {
          const real knj = eg.kn[j];
          const real kbj = eg.kb[j];
          const vec3 &nj = eg.n_vec[j];
          const vec3 &bj = eg.b_vec[j];
          gwj += adj.adj_kn2[uid] * (knj * knj) +
                 adj.adj_kb2[uid] * (kbj * kbj) +
                 knj * adj.adj_knn[uid].dot(nj) +
                 kbj * adj.adj_kbb[uid].dot(bj) +
                 nj.dot(adj.adj_nn[uid] * nj) +
                 bj.dot(adj.adj_bb[uid] * bj);
          acc.g_n[j] += wj * (knj * adj.adj_knn[uid] +
                              (adj.adj_nn[uid] + adj.adj_nn[uid].transpose()) * nj);
          acc.g_b[j] += wj * (kbj * adj.adj_kbb[uid] +
                              (adj.adj_bb[uid] + adj.adj_bb[uid].transpose()) * bj);
          if (rw.use_kappa) {
            acc.g_kn[j] +=
                wj * (real(2.0) * knj * adj.adj_kn2[uid] +
                      adj.adj_knn[uid].dot(nj));
            acc.g_kb[j] +=
                wj * (real(2.0) * kbj * adj.adj_kb2[uid] +
                      adj.adj_kbb[uid].dot(bj));
          }
        }
        acc.g_w[j] += gwj;
      } else {
        const size_t cu = static_cast<size_t>(cid);
        adj.adj_M[cu] += adj.adj_M[uid];
        adj.adj_m[cu] += adj.adj_m[uid];
        adj.adj_T[cu] += adj.adj_T[uid];
        adj.adj_n[cu] += adj.adj_n[uid];
        adj.adj_b[cu] += adj.adj_b[uid];
        if (adj.with_sph) {
          adj.adj_kn2[cu] += adj.adj_kn2[uid];
          adj.adj_kb2[cu] += adj.adj_kb2[uid];
          adj.adj_knn[cu] += adj.adj_knn[uid];
          adj.adj_kbb[cu] += adj.adj_kbb[uid];
          adj.adj_nn[cu] += adj.adj_nn[uid];
          adj.adj_bb[cu] += adj.adj_bb[uid];
        }
      }
    };

    push_child(split == node.start, split);
    push_child(split + 1 == node.end, split + 1);
  }
}

inline real total_curve_length(const conformal_edge_geom &eg) {
  real L = real(0.0);
  for (int i = 0; i < eg.n; ++i)
    L += eg.w[static_cast<size_t>(i)];
  return L;
}

inline real add_der_elastic_energy(const conformal_edge_geom &eg, real w_e,
                                   real delta, grad_accum *acc_opt) {
  if (!(w_e > real(0.0)))
    return real(0.0);
  const int n = eg.n;
  const int ncomp = eg.comps.count();
  const real d_safe = std::max(delta, real(1e-12));
  real E_el = real(0.0);

  for (int c = 0; c < ncomp; ++c) {
    const auto [c0, c1] = eg.comps.range(c, n);
    if (c1 - c0 < 3)
      continue;
    real Lc = real(0.0);
    for (int i = c0; i < c1; ++i)
      Lc += eg.w[static_cast<size_t>(i)];
    if (!(Lc > real(1e-15)))
      continue;

    real Bc = real(0.0);
    for (int i = c0; i < c1; ++i) {
      const size_t si = static_cast<size_t>(i);
      const size_t pi = static_cast<size_t>(eg.prv[si]);
      const real lbar =
          std::max(real(0.5) * (eg.w[pi] + eg.w[si]), real(1e-15));
      const real ci = eg.T[pi].dot(eg.T[si]);
      const real di = std::max(real(1.0) + ci + d_safe, real(1e-12));
      Bc += (real(4.0) / lbar) * (real(1.0) - ci) / di;
    }
    E_el += w_e * Lc * Bc;

    if (acc_opt != nullptr) {
      for (int i = c0; i < c1; ++i) {
        const size_t si = static_cast<size_t>(i);
        const size_t pi = static_cast<size_t>(eg.prv[si]);
        const real lbar =
            std::max(real(0.5) * (eg.w[pi] + eg.w[si]), real(1e-15));
        const real ci = eg.T[pi].dot(eg.T[si]);
        const real di = std::max(real(1.0) + ci + d_safe, real(1e-12));
        const real fi = (real(4.0) / lbar) * (real(1.0) - ci) / di;
        const real df_dlbar = -fi / lbar;
        const real df_dc =
            -(real(4.0) / lbar) * (real(2.0) + d_safe) / (di * di);

        acc_opt->g_w[si] += w_e * Bc + real(0.5) * w_e * Lc * df_dlbar;
        acc_opt->g_w[pi] += real(0.5) * w_e * Lc * df_dlbar;
        acc_opt->g_T[si] += (w_e * Lc * df_dc) * eg.T[pi];
        acc_opt->g_T[pi] += (w_e * Lc * df_dc) * eg.T[si];
      }
    }
  }
  return E_el;
}

} // namespace detail_cu

inline real eval_conformal_unified_energy(
    const conformal_edge_geom &eg, const conformal_unified_config &cfg) {
  const int n = eg.n;
  if (n < 2)
    return real(0.0);
  const conformal_resolved_weights rw = resolve_conformal_weights(cfg);
  const real eps2 = cfg.eps * cfg.eps;
  const real hp = real(0.5) * cfg.p;
  const real L = detail_cu::total_curve_length(eg);
  const real gamma = cfg.w_scale_inv * (cfg.p - real(2.0));
  const real len_scale = (gamma != real(0.0) && L > real(1e-15))
                             ? std::pow(L, gamma)
                             : real(1.0);
  const real scale_w = cfg.w * len_scale;
  const real E_el = detail_cu::add_der_elastic_energy(
      eg, cfg.w * cfg.w_elastic, cfg.elastic_delta, nullptr);

  if (cfg.bh_eps <= real(0.0) || n <= 24) {
    real E_tot = real(0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+ : E_tot) if (n > 64)
#endif
    for (int i = 0; i < n; ++i) {
      real E_i = real(0.0);
      for (int j = 0; j < n; ++j) {
        if (eg.comps.same_comp_skip(i, j, n, cfg.skip_adjacent))
          continue;
        E_i += detail_cu::eval_pair_energy_only(
            eg, rw, static_cast<size_t>(i), static_cast<size_t>(j), eps2, hp,
            scale_w, cfg.leaf_quad_pts);
      }
      E_tot += E_i;
    }
    return E_tot + E_el;
  }

  position_bvh bvh;
  bvh.build(eg.m, eg.w);
  const detail_cu::bh_moments bm = detail_cu::build_bh_moments(
      eg, bvh, rw.w_sph != real(0.0), cfg.cone_eps);
  if (bm.ni <= 0)
    return E_el;

  real E_tot = real(0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) reduction(+ : E_tot) if (n > 64)
#endif
  for (int i = 0; i < n; ++i) {
    struct stack_item {
      bool is_leaf;
      index_t id;
    };
    std::vector<stack_item> stack;
    stack.reserve(64);
    stack.push_back({false, 0});
    const vec3 &mi = eg.m[static_cast<size_t>(i)];
    real E_i = real(0.0);

    while (!stack.empty()) {
      const stack_item it = stack.back();
      stack.pop_back();
      if (it.is_leaf) {
        const int j = bvh.get_index(static_cast<size_t>(it.id));
        if (!eg.comps.same_comp_skip(i, j, n, cfg.skip_adjacent)) {
          E_i += detail_cu::eval_pair_energy_only(
              eg, rw, static_cast<size_t>(i), static_cast<size_t>(j), eps2, hp,
              scale_w, cfg.leaf_quad_pts);
        }
        continue;
      }
      const size_t uid = static_cast<size_t>(it.id);
      if (bm.cone_ok[uid] && bvh.mac(it.id, mi, cfg.bh_eps) &&
          !detail_cu::node_contains_skip_neighbor(eg, bvh, it.id, i,
                                                  cfg.skip_adjacent)) {
        E_i += detail_cu::eval_cluster_energy_only(
            eg, rw, bm, static_cast<size_t>(i), uid, eps2, hp, scale_w);
        continue;
      }
      const auto &node = bvh.internal_nodes_[uid];
      const index_t split = node.split;
      stack.push_back({split == node.start, split});
      stack.push_back({split + 1 == node.end, split + 1});
    }
    E_tot += E_i;
  }
  return E_tot + E_el;
}

inline real eval_conformal_unified_energy(
    const std::vector<vec3> &x,
    const std::vector<vec3> *d_ref_opt,
    const std::vector<real> *theta_opt,
    const conformal_unified_config &cfg,
    const curve_components *comps_opt = nullptr, int n0 = 0) {
  const conformal_resolved_weights rw = resolve_conformal_weights(cfg);
  const conformal_edge_geom eg = build_conformal_edge_geom(
      x, d_ref_opt, theta_opt, comps_opt, n0, rw.use_kappa);
  return eval_conformal_unified_energy(eg, cfg);
}

inline conformal_energy_result eval_conformal_unified_energy_and_grad(
    const conformal_edge_geom &eg, const conformal_unified_config &cfg) {
  conformal_energy_result out;
  const int n = eg.n;
  out.grad_x.assign(static_cast<size_t>(std::max(n, 0)), vec3::Zero());
  out.grad_theta.assign(static_cast<size_t>(std::max(n, 0)), real(0.0));
  if (n < 2)
    return out;

  const conformal_resolved_weights rw = resolve_conformal_weights(cfg);
  const real eps2 = cfg.eps * cfg.eps;
  const real hp = real(0.5) * cfg.p;
  const real L = detail_cu::total_curve_length(eg);
  const real gamma = cfg.w_scale_inv * (cfg.p - real(2.0));
  const real len_scale = (gamma != real(0.0) && L > real(1e-15))
                             ? std::pow(L, gamma)
                             : real(1.0);
  const real scale_w = cfg.w * len_scale;

  detail_cu::grad_accum acc;
  acc.init(n);

  if (cfg.bh_eps <= real(0.0) || n <= 24) {
    real E_tot = real(0.0);
#ifdef _OPENMP
#pragma omp parallel reduction(+ : E_tot) if (n > 64)
#endif
    {
      detail_cu::grad_accum local;
      local.init(n);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int i = 0; i < n; ++i) {
        real E_i = real(0.0);
        for (int j = 0; j < n; ++j) {
          if (eg.comps.same_comp_skip(i, j, n, cfg.skip_adjacent))
            continue;
          E_i += detail_cu::eval_pair_grad(
              eg, rw, static_cast<size_t>(i), static_cast<size_t>(j), eps2, hp,
              scale_w, local, cfg.leaf_quad_pts);
        }
        E_tot += E_i;
      }
#ifdef _OPENMP
#pragma omp critical
#endif
      {
        acc.add_assign(local);
      }
    }
    out.E = E_tot;
  } else {
    position_bvh bvh;
    bvh.build(eg.m, eg.w);
    const bool with_sph = (rw.w_sph != real(0.0));
    const detail_cu::bh_moments bm =
        detail_cu::build_bh_moments(eg, bvh, with_sph, cfg.cone_eps);
    if (bm.ni > 0) {
      detail_cu::bh_adjoints adj;
      adj.init(bm.ni, with_sph);
      real E_tot = real(0.0);

#ifdef _OPENMP
#pragma omp parallel reduction(+ : E_tot) if (n > 64)
#endif
      {
        detail_cu::grad_accum local_acc;
        local_acc.init(n);
        detail_cu::bh_adjoints local_adj;
        local_adj.init(bm.ni, with_sph);
        struct stack_item {
          bool is_leaf;
          index_t id;
        };
        std::vector<stack_item> stack;
        stack.reserve(64);

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
        for (int i = 0; i < n; ++i) {
          stack.clear();
          stack.push_back({false, 0});
          const vec3 &mi = eg.m[static_cast<size_t>(i)];
          real E_i = real(0.0);

          while (!stack.empty()) {
            const stack_item it = stack.back();
            stack.pop_back();
            if (it.is_leaf) {
              const int j = bvh.get_index(static_cast<size_t>(it.id));
              if (!eg.comps.same_comp_skip(i, j, n, cfg.skip_adjacent)) {
                E_i += detail_cu::eval_pair_grad(
                    eg, rw, static_cast<size_t>(i), static_cast<size_t>(j),
                    eps2, hp, scale_w, local_acc, cfg.leaf_quad_pts);
              }
              continue;
            }
            const size_t uid = static_cast<size_t>(it.id);
            if (bm.cone_ok[uid] && bvh.mac(it.id, mi, cfg.bh_eps) &&
                !detail_cu::node_contains_skip_neighbor(eg, bvh, it.id, i,
                                                        cfg.skip_adjacent)) {
              E_i += detail_cu::eval_cluster_grad(
                  eg, rw, bm, static_cast<size_t>(i), uid, eps2, hp, scale_w,
                  local_acc, local_adj);
              continue;
            }
            const auto &node = bvh.internal_nodes_[uid];
            const index_t split = node.split;
            stack.push_back({split == node.start, split});
            stack.push_back({split + 1 == node.end, split + 1});
          }
          E_tot += E_i;
        }

#ifdef _OPENMP
#pragma omp critical
#endif
        {
          acc.add_assign(local_acc);
          adj.add_assign(local_adj);
        }
      }

      detail_cu::distribute_bh_adjoints(eg, rw, bvh, adj, acc);
      out.E = E_tot;
    }
  }

  if (gamma != real(0.0) && L > real(1e-15) && out.E != real(0.0)) {
    const real dL_coeff = (gamma / L) * out.E;
    for (int i = 0; i < n; ++i)
      acc.g_w[static_cast<size_t>(i)] += dL_coeff;
  }
  out.E += detail_cu::add_der_elastic_energy(eg, cfg.w * cfg.w_elastic,
                                             cfg.elastic_delta, &acc);

  std::vector<vec3> g_kvec;
  const std::vector<vec3> *g_kvec_ptr = nullptr;
  if (rw.use_kappa && rw.w_sph != real(0.0)) {
    g_kvec.assign(static_cast<size_t>(n), vec3::Zero());
    for (int i = 0; i < n; ++i) {
      const size_t si = static_cast<size_t>(i);
      const real gkn = acc.g_kn[si];
      const real gkb = acc.g_kb[si];
      acc.g_n[si] += gkn * eg.k_vec[si];
      acc.g_b[si] += gkb * eg.k_vec[si];
      g_kvec[si] = gkn * eg.n_vec[si] + gkb * eg.b_vec[si];
    }
    g_kvec_ptr = &g_kvec;
  }

  pullback_conformal_edge_grads(eg, acc.g_m, acc.g_w, acc.g_T, acc.g_n,
                                acc.g_b, g_kvec_ptr, out.grad_x,
                                out.grad_theta);
  return out;
}

inline conformal_energy_result eval_conformal_unified_energy_and_grad(
    const std::vector<vec3> &x,
    const std::vector<vec3> *d_ref_opt,
    const std::vector<real> *theta_opt,
    const conformal_unified_config &cfg,
    const curve_components *comps_opt = nullptr, int n0 = 0) {
  const conformal_resolved_weights rw = resolve_conformal_weights(cfg);
  const conformal_edge_geom eg = build_conformal_edge_geom(
      x, d_ref_opt, theta_opt, comps_opt, n0, rw.use_kappa);
  return eval_conformal_unified_energy_and_grad(eg, cfg);
}

/// Induced 3D conformal Lie-sphere scalar field F_Lie(q) built directly from
/// the curve's curvature spheres (zero RBF solve):
///   c_{n,j}(q) = -kappa_{n,j} + 2 n_j . (q - m_j) / (|q - m_j|^2 + a^2)
///   c_{b,j}(q) = -kappa_{b,j} + 2 b_j . (q - m_j) / (|q - m_j|^2 + a^2)
///   signed_n(q) = sum W_j c_{n,j}(q) / sum W_j,  W_j = w_j / (|q - m_j|^2 + a^2)^2
inline conformal_lie_field_sample
eval_conformal_lie_field(const conformal_edge_geom &eg, const vec3 &q,
                         real core_a = real(0.05)) {
  conformal_lie_field_sample out;
  const int n = eg.n;
  if (n <= 0)
    return out;
  const real a2 = core_a * core_a;
  real W_sum = real(0.0);
  real num_n = real(0.0);
  real num_b = real(0.0);
  real num_e = real(0.0);
  vec3 dW_sum = vec3::Zero();
  vec3 dnum_n = vec3::Zero();

  for (int j = 0; j < n; ++j) {
    const size_t sj = static_cast<size_t>(j);
    const real wj = eg.w[sj];
    if (!(wj > real(0.0)))
      continue;
    const vec3 d = q - eg.m[sj];
    const real s = std::max(d.squaredNorm() + a2, real(1e-24));
    const real inv_s = real(1.0) / s;
    const real inv_s2 = inv_s * inv_s;
    const real Wj = wj * inv_s2;
    const vec3 dWj = (-real(4.0) * Wj * inv_s) * d;

    const vec3 &nj = eg.n_vec[sj];
    const vec3 &bj = eg.b_vec[sj];
    const real cnj = -eg.kn[sj] + real(2.0) * nj.dot(d) * inv_s;
    const real cbj = -eg.kb[sj] + real(2.0) * bj.dot(d) * inv_s;
    const vec3 dcnj =
        (real(2.0) * inv_s) * nj - (real(4.0) * nj.dot(d) * inv_s2) * d;

    W_sum += Wj;
    num_n += Wj * cnj;
    num_b += Wj * cbj;
    num_e += Wj * (cnj * cnj + cbj * cbj);
    dW_sum += dWj;
    dnum_n += dWj * cnj + Wj * dcnj;
  }

  if (W_sum > real(1e-24)) {
    const real invW = real(1.0) / W_sum;
    out.signed_n = num_n * invW;
    out.signed_b = num_b * invW;
    out.tube_energy = num_e * invW;
    out.grad_signed_n = (dnum_n - out.signed_n * dW_sum) * invW;
  }
  return out;
}

} // namespace albers
} // namespace gaudi

#endif // GAUDI_ALBERS_CONFORMAL_UNIFIED_ENERGY_HPP
