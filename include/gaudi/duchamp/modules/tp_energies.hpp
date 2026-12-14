#ifndef GAUDI_DUCHAMP_TP_ENERGIES_HPP
#define GAUDI_DUCHAMP_TP_ENERGIES_HPP

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <functional>
#include <memory>
#include <numeric>
#include <vector>

#include "gaudi/albers/conformal_seifert_energy.hpp"
#include "gaudi/albers/conformal_unified_energy.hpp"
#include "gaudi/albers/dupin_field.hpp"
#include "gaudi/albers/lie_contact_lift_energy.hpp"
#include "gaudi/albers/position_bvh.hpp"
#include "gaudi/asawa/rod/dynamic.hpp"
#include "gaudi/asawa/rod/rod.hpp"
#include "gaudi/calder/tangent_point_integrators.hpp"
#include "gaudi/common.h"
#include "gaudi/duchamp/modules/rod_edge_ccd.hpp"
#include "gaudi/duchamp/modules/tp_config.hpp"
#include "gaudi/duchamp/modules/tp_constraint_solver.hpp"
#include "gaudi/duchamp/modules/tp_line_search.hpp"
#include "gaudi/duchamp/modules/tp_sobolev_jacobi.hpp"

namespace gaudi {
namespace duchamp {

inline real tp_sum_energy(const std::vector<real> &e) {
  return std::accumulate(e.begin(), e.end(), real(0.0));
}

inline real tp_energy_regularized(asawa::rod::rod &rod,
                                  const asawa::rod::dynamic &dynamic,
                                  const tangent_point_force_config &cfg) {
  const real eps = dynamic._Cc;
  const std::vector<vec3> &x = rod.x();
  const std::vector<real> l = rod.l0();
  const std::vector<vec3> T = rod.N2c();
  const real e = tp_sum_energy(
      calder::tangent_point_energy(rod, x, l, T, cfg.l0 * eps, cfg.p));
  return cfg.w * e;
}

inline real tp_energy_soft(asawa::rod::rod &rod,
                           const soft_tangent_point_force_config &cfg_in) {
  soft_tangent_point_force_config cfg = cfg_in;
  resolve_soft_tangent_scales(cfg, rod._r);
  const std::vector<vec3> &x = rod.x();
  const std::vector<real> l = rod.l0();
  const std::vector<vec3> T = rod.N2c();
  const real e = tp_sum_energy(calder::tangent_point_energy_soft(
      rod, x, l, T, cfg.R_min, cfg.tau, cfg.p));
  return cfg.w * e;
}

inline real tp_energy_cauchy(asawa::rod::rod &rod,
                             const asawa::rod::dynamic &dynamic,
                             const cauchy_tangent_point_force_config &cfg,
                             real bh_eps = 0.25, real cone_eps = -1) {
  const real eps = dynamic._Cc;
  const std::vector<vec3> &x = rod.x();
  const std::vector<real> l = rod.l0();
  const std::vector<vec3> T = rod.N2c();
  const real e = tp_sum_energy(calder::tangent_point_energy_cauchy(
      rod, x, l, T, cfg.l0 * eps, cfg.p, bh_eps, cone_eps));
  return cfg.w * e;
}

/// ∇E from soft TP (before force negate), weighted.
inline std::vector<vec3> soft_tp_grad_energy(asawa::rod::rod &rod, real R_min,
                                             real tau, real p, real w) {
  const std::vector<vec3> &x = rod.x();
  const std::vector<real> l = rod.l0();
  const std::vector<vec3> T = rod.N2c();
  auto g = calder::tangent_point_gradient_soft(rod, x, l, T, R_min, tau, p,
                                               /*hess_alpha=*/0.0);
  if (w != 1.0) {
    for (auto &a : g)
      a *= w;
  }
  return g;
}

namespace rod_loop_detail {

/// Extract active closed corner cycles from `asawa::rod::rod` in traversal order.
/// Returns flattened positions, carried material edge normals (from `rod.N0c()`),
/// corner mapping back into `rod.x()`, and component split `n0` (0 for 1 loop,
/// loop0.size() for 2 loops; for >2 loops each cycle is processed safely).
struct rod_loop_pack {
  std::vector<std::vector<int>> loops;
};

inline rod_loop_pack extract_closed_loops(const asawa::rod::rod &rod) {
  rod_loop_pack pack;
  const int nc = static_cast<int>(rod.x().size());
  std::vector<uint8_t> vis(static_cast<size_t>(nc), 0);
  for (int start = 0; start < nc; ++start) {
    if (vis[static_cast<size_t>(start)])
      continue;
    const auto c_start = asawa::rod::corner_id(start);
    if (rod.next(c_start) == asawa::rod::corner_id(-1))
      continue;
    std::vector<int> loop;
    int cur = start;
    bool closed = false;
    for (int guard = 0; guard <= nc; ++guard) {
      if (cur < 0 || cur >= nc)
        break;
      if (vis[static_cast<size_t>(cur)]) {
        closed = (cur == start);
        break;
      }
      vis[static_cast<size_t>(cur)] = 1;
      loop.push_back(cur);
      const auto nxt = rod.next(asawa::rod::corner_id(cur));
      if (nxt == asawa::rod::corner_id(-1))
        break;
      cur = static_cast<int>(nxt);
    }
    if (closed && loop.size() >= 4)
      pack.loops.push_back(std::move(loop));
  }
  return pack;
}

inline void pack_loops_xyz_n(
    asawa::rod::rod &rod, const std::vector<std::vector<int>> &loops,
    std::vector<vec3> &x_out, std::vector<vec3> &n_out,
    std::vector<int> &corner_map, int &n0,
    albers::curve_components *comps_out = nullptr) {
  const std::vector<vec3> &rx = rod.x();
  const std::vector<vec3> rN0 = rod.N0c();
  x_out.clear();
  n_out.clear();
  corner_map.clear();
  n0 = 0;
  std::vector<int> sizes;
  sizes.reserve(loops.size());
  for (size_t li = 0; li < loops.size(); ++li) {
    if (li == 1)
      n0 = static_cast<int>(x_out.size());
    sizes.push_back(static_cast<int>(loops[li].size()));
    for (int cid : loops[li]) {
      const size_t sc = static_cast<size_t>(cid);
      x_out.push_back(rx[sc]);
      vec3 nv = (sc < rN0.size() && rN0[sc].array().isFinite().all() &&
                 rN0[sc].norm() > real(1e-10))
                    ? rN0[sc].normalized().eval()
                    : vec3(0, 0, 1);
      n_out.push_back(nv);
      corner_map.push_back(cid);
    }
  }
  if (comps_out)
    *comps_out = albers::curve_components::from_sizes(sizes);
}

inline void build_point_lie_tree(const std::vector<vec3> &x,
                                 const std::vector<real> &weights,
                                 bool compute_quad,
                                 albers::lie_sphere_tree &tree_out,
                                 std::vector<vec6> &P_out) {
  const size_t n = x.size();
  P_out.resize(n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (n > 256)
#endif
  for (size_t i = 0; i < n; ++i)
    P_out[i] = albers::lie_point(x[i]);
  tree_out.update(P_out, P_out, weights, compute_quad);
}

/// Closed-form osculating circle projection in T_i^perp via O(N log N)
/// position-space BVH (or prebuilt `ptree_in` when already built for E_bar),
/// or exact dense (when `bh_eps <= 0`).
inline void compute_conformal_proj_kappas(
    const std::vector<vec3> &x, const std::vector<vec3> &T,
    const std::vector<vec3> &N, const std::vector<vec3> &B,
    const std::vector<real> &weights, int n0, int skip_adj, real eps_cyc,
    real bh_eps, real kmax, std::vector<real> &kN_out,
    std::vector<real> &kB_out,
    const albers::lie_sphere_tree *ptree_in = nullptr,
    const std::vector<vec6> *P_in = nullptr,
    const albers::position_bvh *pos_tree_in = nullptr,
    const albers::curve_components *comps = nullptr) {
  const size_t n = x.size();
  const int num_v = static_cast<int>(n);
  kN_out.assign(n, real(0));
  kB_out.assign(n, real(0));
  if (num_v < 4)
    return;

  auto finalize_i = [&](int i, const vec3 &num, real den_w) {
    if (!(den_w > real(1e-12)))
      return;
    const size_t ui = static_cast<size_t>(i);
    const vec3 Ti = T[ui];
    const vec3 num_perp = num - num.dot(Ti) * Ti;
    const vec3 k_star = num_perp / den_w;
    real kN = k_star.dot(N[ui]);
    real kB = k_star.dot(B[ui]);
    if (kmax > real(0)) {
      kN = std::clamp(kN, -kmax, kmax);
      kB = std::clamp(kB, -kmax, kmax);
    }
    kN_out[ui] = kN;
    kB_out[ui] = kB;
  };

  if (bh_eps > real(0) && num_v > 16) {
    auto accum_node = [&](const vec3 &xi, const vec3 &xbar, real M, vec3 &num,
                          real &den_w) {
      if (M <= real(0))
        return;
      const vec3 d = xbar - xi;
      const real d2 = d.squaredNorm();
      if (d2 < real(2) * eps_cyc)
        return;
      num += M * (real(2) / d2) * d;
      den_w += M;
    };
    auto accum_leaf = [&](int i, int j, const vec3 &xi, vec3 &num,
                          real &den_w) {
      if (j == i ||
          albers::lie_lift_pair_skip(i, j, num_v, skip_adj, n0, comps))
        return;
      const vec3 d = x[static_cast<size_t>(j)] - xi;
      const real d2 = d.squaredNorm();
      if (d2 < real(2) * eps_cyc)
        return;
      const real wj =
          (static_cast<size_t>(j) < weights.size())
              ? weights[static_cast<size_t>(j)]
              : real(1);
      num += wj * (real(2) / d2) * d;
      den_w += wj;
    };

    if (ptree_in != nullptr && P_in != nullptr && P_in->size() == n) {
      const auto &ptree = *ptree_in;
      const auto &P_vec = *P_in;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (num_v > 128)
#endif
      for (int i = 0; i < num_v; ++i) {
        const vec3 xi = x[static_cast<size_t>(i)];
        vec3 num = vec3::Zero();
        real den_w = 0;
        albers::traverse_lie_opening(
            ptree, i, P_vec[static_cast<size_t>(i)], bh_eps,
            [&](index_t node_id) {
              const real M = ptree.mass(node_id);
              if (M > real(0))
                accum_node(xi, ptree.P_sum(node_id).template segment<3>(2) / M,
                           M, num, den_w);
            },
            [&](index_t /*leaf_id*/, index_t prim) {
              accum_leaf(i, static_cast<int>(prim), xi, num, den_w);
            });
        finalize_i(i, num, den_w);
      }
      return;
    }

    albers::position_bvh local_pos;
    if (pos_tree_in == nullptr) {
      local_pos.build(x, weights);
      pos_tree_in = &local_pos;
    }
    const auto &pos_tree = *pos_tree_in;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (num_v > 128)
#endif
    for (int i = 0; i < num_v; ++i) {
      const vec3 xi = x[static_cast<size_t>(i)];
      vec3 num = vec3::Zero();
      real den_w = 0;
      pos_tree.traverse(
          xi, bh_eps,
          [&](index_t node_id) {
            accum_node(xi, pos_tree.center(node_id), pos_tree.mass(node_id),
                       num, den_w);
          },
          [&](index_t /*leaf_id*/, index_t prim) {
            accum_leaf(i, static_cast<int>(prim), xi, num, den_w);
          });
      finalize_i(i, num, den_w);
    }
    return;
  }

#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (num_v > 128)
#endif
  for (int i = 0; i < num_v; ++i) {
    const vec3 xi = x[static_cast<size_t>(i)];
    vec3 num = vec3::Zero();
    real den_w = 0;
    for (int j = 0; j < num_v; ++j) {
      if (j == i ||
          albers::lie_lift_pair_skip(i, j, num_v, skip_adj, n0, comps))
        continue;
      const vec3 d = x[static_cast<size_t>(j)] - xi;
      const real d2 = d.squaredNorm();
      if (d2 < real(2) * eps_cyc)
        continue;
      const real wj =
          (static_cast<size_t>(j) < weights.size())
              ? weights[static_cast<size_t>(j)]
              : real(1);
      num += wj * (real(2) / d2) * d;
      den_w += wj;
    }
    finalize_i(i, num, den_w);
  }
}

/// Cyclide ρ_ij frame-rotation stiffness per vertex via O(N log N)
/// Gauss-Newton / Hessian stiffness of E_bar rotational tangent penalty via
/// O(N log N) position-space BVH (or exact dense when `bh_eps <= 0`).
inline void compute_rot_stiffness(
    const std::vector<vec3> &x, const std::vector<vec3> &T,
    const std::vector<vec3> &N, const std::vector<vec3> &B,
    const std::vector<real> &kN, const std::vector<real> &kB,
    const std::vector<real> &weights, int n0, int skip_adj, real eps_cyc,
    real p_cyc_in, real bh_eps, std::vector<real> &rN_out,
    std::vector<real> &rB_out,
    const albers::position_bvh *pos_tree_in = nullptr,
    const albers::curve_components *comps = nullptr) {
  const size_t n = x.size();
  const int num_v = static_cast<int>(n);
  rN_out.assign(n, real(0));
  rB_out.assign(n, real(0));
  if (num_v < 4)
    return;

  const real eps_b = std::max(eps_cyc, real(1e-3));
  const real eps_b2 = eps_b * eps_b;
  const real p_c = std::max(p_cyc_in, real(2));
  const real pm1 = std::max(p_c - real(1), real(0.25));
  const real pow_exp = real(0.5) * p_c - real(2);

  auto accum_dp = [&](const vec3 &dp, real w_j, const vec3 &Ti, const vec3 &Ni,
                      const vec3 &Bi, real kNi, real kBi, real &accN,
                      real &accB) {
    const real r2 = dp.squaredNorm() + real(1e-10);
    const real inv_r2 = real(1) / r2;
    const real td = Ti.dot(dp);
    const real rot_geom = real(4) * td * td * inv_r2 * inv_r2;
    const real rhoN = kNi - real(2) * Ni.dot(dp) * inv_r2;
    const real rhoB = kBi - real(2) * Bi.dot(dp) * inv_r2;
    const real phi2N =
        p_c * std::pow(eps_b2 + rhoN * rhoN, pow_exp) *
        (pm1 * rhoN * rhoN + eps_b2);
    const real phi2B =
        p_c * std::pow(eps_b2 + rhoB * rhoB, pow_exp) *
        (pm1 * rhoB * rhoB + eps_b2);
    accN += w_j * phi2N * rot_geom;
    accB += w_j * phi2B * rot_geom;
  };

  if (bh_eps > real(0) && num_v > 16) {
    albers::position_bvh local_pos;
    if (pos_tree_in == nullptr) {
      local_pos.build(x, weights);
      pos_tree_in = &local_pos;
    }
    const auto &pos_tree = *pos_tree_in;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (num_v > 128)
#endif
    for (int i = 0; i < num_v; ++i) {
      const size_t ui = static_cast<size_t>(i);
      const vec3 xi = x[ui], Ti = T[ui], Ni = N[ui], Bi = B[ui];
      const real kNi = kN[ui], kBi = kB[ui];
      real accN = 0, accB = 0;
      pos_tree.traverse(
          xi, bh_eps,
          [&](index_t node_id) {
            const real M = pos_tree.mass(node_id);
            if (M <= real(0))
              return;
            accum_dp(pos_tree.center(node_id) - xi, M, Ti, Ni, Bi, kNi, kBi,
                     accN, accB);
          },
          [&](index_t /*leaf_id*/, index_t prim) {
            const int j = static_cast<int>(prim);
            if (j == i ||
                albers::lie_lift_pair_skip(i, j, num_v, skip_adj, n0, comps))
              return;
            const real wj =
                (static_cast<size_t>(j) < weights.size())
                    ? weights[static_cast<size_t>(j)]
                    : real(1);
            accum_dp(x[static_cast<size_t>(j)] - xi, wj, Ti, Ni, Bi, kNi,
                     kBi, accN, accB);
          });
      rN_out[ui] = accN;
      rB_out[ui] = accB;
    }
    return;
  }

#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (num_v > 128)
#endif
  for (int i = 0; i < num_v; ++i) {
    const size_t ui = static_cast<size_t>(i);
    const vec3 xi = x[ui], Ti = T[ui], Ni = N[ui], Bi = B[ui];
    const real kNi = kN[ui], kBi = kB[ui];
    real accN = 0, accB = 0;
    for (int j = 0; j < num_v; ++j) {
      if (j == i ||
          albers::lie_lift_pair_skip(i, j, num_v, skip_adj, n0, comps))
        continue;
      const real wj =
          (static_cast<size_t>(j) < weights.size())
              ? weights[static_cast<size_t>(j)]
              : real(1);
      accum_dp(x[static_cast<size_t>(j)] - xi, wj, Ti, Ni, Bi, kNi, kBi, accN,
               accB);
    }
    rN_out[ui] = accN;
    rB_out[ui] = accB;
  }
}

struct willmore_target_entry {
  std::vector<int> cmap;
  std::vector<vec3> T_hint;
  albers::dupin_field df;
};

struct willmore_target {
  std::vector<willmore_target_entry> entries;
};

inline const willmore_target *&active_willmore_target() {
  thread_local const willmore_target *ptr = nullptr;
  return ptr;
}

inline void build_level_state_impl(
    asawa::rod::rod &rod, const std::vector<int> &ep0,
    const std::vector<int> &ep1, std::vector<mat3> &M_edge,
    sobolev_edge_kernel_data *kdata_out, const cyclide_force_config *cyc_cfg,
    ribbon_field_mode fmode, real wn_in, real ws_in, real field_shepard_p,
    real field_core_eps, const albers::conformal_seifert_config &cs_cfg) {
  const size_t ne = ep0.size();
  M_edge.assign(ne, mat3::Identity());
  if (kdata_out) {
    *kdata_out = sobolev_edge_kernel_data{};
  }
  if (ne == 0)
    return;
  const real wn = std::max(wn_in, real(1e-4));
  const real ws = std::max(ws_in, real(0));
  const bool derived = (cyc_cfg && cyc_cfg->use_derived_sobolev);

  const size_t nc = rod.x().size();
  std::vector<vec3> vert_n(nc, vec3::Zero());
  std::vector<vec3> vert_b(nc, vec3::Zero());
  std::vector<mat2> vert_S(nc, mat2::Zero());
  std::vector<real> vert_kN(nc, real(0));
  std::vector<real> vert_kB(nc, real(0));
  std::vector<real> vert_bperp(nc, real(0));
  std::vector<real> vert_rotN(nc, real(0));
  std::vector<real> vert_rotB(nc, real(0));
  std::vector<real> vert_gnorm(nc, real(1));
  std::vector<uint8_t> has_n(nc, 0);

  const auto pack = extract_closed_loops(rod);
  const bool use_field = fmode != ribbon_field_mode::frame_axis;
  auto fill_subset = [&](const std::vector<std::vector<int>> &sub_loops) {
    std::vector<vec3> x, n_edge;
    std::vector<int> cmap;
    int n0 = 0;
    albers::curve_components comps;
    pack_loops_xyz_n(rod, sub_loops, x, n_edge, cmap, n0, &comps);
    const size_t n = x.size();
    if (n < 4)
      return;
    const bool need_jac = (!use_field && ws > real(0));
    const auto mf = albers::build_conformal_seifert_manifolds(
        x, cs_cfg, n0, nullptr, nullptr, &n_edge, need_jac, &comps);
    std::vector<vec3> N_loc = mf.n_seifert;
    std::vector<mat2> S_loc(n, mat2::Zero());
    std::vector<real> gnorm_loc(n, real(1));
    if (use_field) {
      const albers::dupin_field *cached_df = nullptr;
      if (fmode == ribbon_field_mode::darboux_biharmonic) {
        if (const auto *awt = active_willmore_target()) {
          for (const auto &ent : awt->entries) {
            if (ent.cmap.size() == n && ent.df.pts.size() == n && !x.empty() &&
                (ent.df.pts[0] - x[0]).squaredNorm() < real(1e-24)) {
              cached_df = &ent.df;
              break;
            }
          }
        }
      }
      albers::dupin_field local_df;
      const albers::dupin_field *df_ptr = cached_df;
      if (!df_ptr) {
        local_df.mode = (fmode == ribbon_field_mode::darboux_biharmonic)
                            ? albers::dupin_field_mode::darboux_biharmonic
                            : albers::dupin_field_mode::darboux_sheet;
        local_df.shepard_p = field_shepard_p;
        local_df.core_eps = field_core_eps;
        if (cyc_cfg) {
          local_df.local_fit = cyc_cfg->local_fit;
          local_df.probes = cyc_cfg->probes;
          local_df.willmore = cyc_cfg->willmore;
        }
        local_df.build(x, cs_cfg, n0, &n_edge, &mf, &comps);
        df_ptr = &local_df;
      }
      const albers::dupin_field &df = *df_ptr;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (n > 128)
#endif
      for (size_t i = 0; i < n; ++i) {
        const auto s = df.eval(x[i], &mf.T[i]);
        N_loc[i] = s.normal;
        gnorm_loc[i] = std::min(s.grad_f.norm(), real(4.0));
        if (i < df.S_darboux.size() && i < df.n_in.size()) {
          S_loc[i] = (s.normal.dot(df.n_in[i]) >= real(0)) ? df.S_darboux[i]
                                                           : mat2(-df.S_darboux[i]);
        } else {
          S_loc[i] = s.S;
        }
      }
    } else if (mf.S.size() == n) {
      S_loc = mf.S;
    }

    std::vector<vec3> B_loc(n, vec3::UnitZ());
    for (size_t i = 0; i < n; ++i) {
      vec3 bi = mf.T[i].cross(N_loc[i]);
      const real bn = bi.norm();
      B_loc[i] = bn > real(1e-12) ? vec3(bi / bn) : vec3::UnitZ();
    }

    std::vector<real> kN_loc(n, real(0)), kB_loc(n, real(0));
    std::vector<real> rN_loc(n, real(0)), rB_loc(n, real(0));
    if (derived) {
      const int skip_adj = cyc_cfg->skip_adjacent;
      const real eps_cyc = cyc_cfg->eps;
      const real kmax = cyc_cfg->kappa_max;
      const bool fit_k = (cyc_cfg->kappa_mode != cyclide_kappa_mode::zero);
      const bool need_rot = (cyc_cfg->mg_rot_stiffness > real(0));
      albers::position_bvh pos_tree;
      const albers::position_bvh *pos_ptr = nullptr;
      if ((fit_k || need_rot) && cs_cfg.bh_eps > real(0) && n > 16) {
        pos_tree.build(x, mf.edge_w);
        pos_ptr = &pos_tree;
      }
      if (fit_k) {
        compute_conformal_proj_kappas(x, mf.T, N_loc, B_loc, mf.edge_w, n0,
                                      skip_adj, eps_cyc, cs_cfg.bh_eps, kmax,
                                      kN_loc, kB_loc, nullptr, nullptr,
                                      pos_ptr, &comps);
      }
      if (need_rot) {
        compute_rot_stiffness(x, mf.T, N_loc, B_loc, kN_loc, kB_loc, mf.edge_w,
                              n0, skip_adj, eps_cyc, cyc_cfg->p, cs_cfg.bh_eps,
                              rN_loc, rB_loc, pos_ptr, &comps);
      }
    }

    for (size_t i = 0; i < n; ++i) {
      const size_t cid = static_cast<size_t>(cmap[i]);
      if (cid < nc) {
        vert_n[cid] = N_loc[i];
        vert_b[cid] = B_loc[i];
        vert_S[cid] = S_loc[i];
        vert_kN[cid] = kN_loc[i];
        vert_kB[cid] = kB_loc[i];
        vert_rotN[cid] = rN_loc[i];
        vert_rotB[cid] = rB_loc[i];
        vert_gnorm[cid] = gnorm_loc[i];
        if (i < mf.B_perp_norm.size())
          vert_bperp[cid] = mf.B_perp_norm[i];
        has_n[cid] = 1;
      }
    }
  };
  if (!pack.loops.empty())
    fill_subset(pack.loops);

  // Dimensionless normalizers for Biot-Savart and cyclide rotation stiffness.
  real bperp_rms = real(0), rot_rms = real(0);
  size_t n_valid = 0;
  if (derived) {
    for (size_t i = 0; i < nc; ++i) {
      if (!has_n[i])
        continue;
      bperp_rms += vert_bperp[i] * vert_bperp[i];
      rot_rms += real(0.5) * (vert_rotN[i] * vert_rotN[i] +
                              vert_rotB[i] * vert_rotB[i]);
      ++n_valid;
    }
    if (n_valid > 0) {
      bperp_rms = std::max(std::sqrt(bperp_rms / real(n_valid)), real(1e-6));
      rot_rms = std::max(std::sqrt(rot_rms / real(n_valid)), real(1e-6));
    } else {
      bperp_rms = real(1);
      rot_rms = real(1);
    }
  }

  if (kdata_out && derived && cyc_cfg->mg_cyclide_kernel_w > real(0)) {
    kdata_out->active = true;
    kdata_out->use_dual_binormal = cyc_cfg->use_dual_binormal;
    kdata_out->w_bar = cyc_cfg->w * cyc_cfg->w_bar;
    kdata_out->w_ss = cyc_cfg->w * cyc_cfg->w_ss;
    kdata_out->p = cyc_cfg->p;
    kdata_out->eps_bar = cyc_cfg->eps;
    kdata_out->eps_ss = cyc_cfg->eps_ss;
    kdata_out->scale = cyc_cfg->mg_cyclide_kernel_w;
    kdata_out->N.assign(ne, vec3::UnitY());
    kdata_out->B.assign(ne, vec3::UnitZ());
    kdata_out->kappaN.assign(ne, real(0));
    kdata_out->kappaB.assign(ne, real(0));
  }

  const auto &rx = rod.x();
  vec3 r_mean = vec3::Zero();
  size_t r_cnt = 0;
  for (size_t i = 0; i < nc; ++i) {
    if (has_n[i]) {
      r_mean += rx[i];
      ++r_cnt;
    }
  }
  real r_rms_geom = real(0);
  if (r_cnt > 0) {
    r_mean /= static_cast<real>(r_cnt);
    for (size_t i = 0; i < nc; ++i) {
      if (has_n[i])
        r_rms_geom += (rx[i] - r_mean).squaredNorm();
    }
    r_rms_geom = std::sqrt(r_rms_geom / static_cast<real>(r_cnt));
  }
  const real shape_scale = std::max(real(0.15) * r_rms_geom, real(1e-4));
  for (size_t e = 0; e < ne; ++e) {
    const int i0 = ep0[e];
    const int i1 = ep1[e];
    if (i0 < 0 || i1 < 0 || static_cast<size_t>(i0) >= nc ||
        static_cast<size_t>(i1) >= nc)
      continue;
    const size_t u0 = static_cast<size_t>(i0);
    const size_t u1 = static_cast<size_t>(i1);
    if (!has_n[u0] || !has_n[u1])
      continue;
    vec3 Te = rx[u1] - rx[u0];
    const real tlen = Te.norm();
    if (!(tlen > real(1e-12)))
      continue;
    Te /= tlen;
    vec3 ne_vec = vert_n[u0] + vert_n[u1];
    ne_vec -= ne_vec.dot(Te) * Te;
    const real nn = ne_vec.norm();
    if (!(nn > real(1e-8)))
      continue;
    ne_vec /= nn;
    const vec3 be = Te.cross(ne_vec).normalized();
    if (kdata_out && kdata_out->active) {
      kdata_out->N[e] = ne_vec;
      kdata_out->B[e] = be;
      kdata_out->kappaN[e] = real(0.5) * (vert_kN[u0] + vert_kN[u1]);
      kdata_out->kappaB[e] = real(0.5) * (vert_kB[u0] + vert_kB[u1]);
    }
    mat3 M = mat3::Identity() + (wn - real(1)) * (ne_vec * ne_vec.transpose());
    if (cyc_cfg && cyc_cfg->willmore.ball_normal_w > real(0)) {
      const real gnf = real(0.5) * (vert_gnorm[u0] + vert_gnorm[u1]);
      M += (cyc_cfg->willmore.ball_normal_w * gnf * gnf) *
           (ne_vec * ne_vec.transpose());
    }
    if (derived) {
      if (cyc_cfg->mg_rot_stiffness > real(0)) {
        const real cN = std::clamp(
            real(0.5) * (vert_rotN[u0] + vert_rotN[u1]) / rot_rms, real(0),
            real(4));
        const real cB = std::clamp(
            real(0.5) * (vert_rotB[u0] + vert_rotB[u1]) / rot_rms, real(0),
            real(4));
        M += (cyc_cfg->mg_rot_stiffness * cN) * (ne_vec * ne_vec.transpose());
        M += (cyc_cfg->mg_rot_stiffness * cB) * (be * be.transpose());
      }
      if (cyc_cfg->mg_biotsavart_stiffness > real(0)) {
        const real b_rel =
            real(0.5) * (vert_bperp[u0] + vert_bperp[u1]) / bperp_rms;
        const real bf = std::max(cs_cfg.b_floor, real(0.25));
        const real cBS = std::clamp(
            cyc_cfg->mg_biotsavart_stiffness / (b_rel * b_rel + bf * bf),
            real(0), real(4));
        M += cBS * (ne_vec * ne_vec.transpose() + be * be.transpose());
      }
    }
    if (ws > real(0)) {
      Eigen::Matrix<real, 3, 2> Ee;
      Ee.col(0) = Te;
      Ee.col(1) = be;
      const mat2 Se = real(0.5) * (vert_S[u0] + vert_S[u1]);
      const mat2 Se_dim = shape_scale * Se;
      const mat2 S2 = Se_dim.transpose() * Se_dim;
      const real tr_s2 = S2(0, 0) + S2(1, 1);
      const mat2 S2_bnd = S2 / (real(1) + real(0.25) * tr_s2);
      M += ws * (Ee * S2_bnd * Ee.transpose());
    }
    M_edge[e] = real(0.5) * (M + M.transpose());
  }
}

inline void build_tensor_edge_metrics_impl(
    asawa::rod::rod &rod, const std::vector<int> &ep0,
    const std::vector<int> &ep1, std::vector<mat3> &M_edge,
    ribbon_field_mode fmode, real wn_in, real ws_in, real field_shepard_p,
    real field_core_eps, const albers::conformal_seifert_config &cs_cfg) {
  build_level_state_impl(rod, ep0, ep1, M_edge, nullptr, nullptr, fmode, wn_in,
                         ws_in, field_shepard_p, field_core_eps, cs_cfg);
}

} // namespace rod_loop_detail

namespace cyclide_rod_detail {

inline void build_vertex_state(
    const std::vector<vec3> &x, const std::vector<vec3> &n_edge, int n0,
    const cyclide_force_config &fcfg, std::vector<vec3> &N,
    std::vector<vec3> &B, std::vector<real> &kappa_N,
    std::vector<real> &kappa_B, std::vector<real> &ell,
    albers::lie_sphere_tree *ptree_out = nullptr,
    const albers::curve_components *comps = nullptr) {
  const size_t n = x.size();
  N.assign(n, vec3::UnitY());
  B.assign(n, vec3::UnitZ());
  kappa_N.assign(n, real(0));
  kappa_B.assign(n, real(0));
  ell.assign(n, real(0));
  if (n < 4)
    return;

  std::vector<vec3> T(n, vec3::UnitX());
  for (const auto &comp :
       albers::detail_cs::components(static_cast<int>(n), n0, comps)) {
    const int m = comp.c1 - comp.c0;
    if (m < 3)
      continue;
    for (int k = 0; k < m; ++k) {
      const int ip = comp.c0 + (k + m - 1) % m;
      const int ic = comp.c0 + k;
      const int in = comp.c0 + (k + 1) % m;
      const vec3 e0 = x[static_cast<size_t>(ic)] - x[static_cast<size_t>(ip)];
      const vec3 e1 = x[static_cast<size_t>(in)] - x[static_cast<size_t>(ic)];
      const real l0 = e0.norm();
      const real l1 = e1.norm();
      ell[static_cast<size_t>(ic)] = real(0.5) * (l0 + l1);
      const vec3 t0 = l0 > real(1e-12) ? vec3(e0 / l0) : vec3::Zero();
      const vec3 t1 = l1 > real(1e-12) ? vec3(e1 / l1) : vec3::Zero();
      vec3 tc = t0 + t1;
      const real tn = tc.norm();
      if (tn > real(1e-12))
        T[static_cast<size_t>(ic)] = tc / tn;
      else if (l1 > real(1e-12))
        T[static_cast<size_t>(ic)] = t1;
    }
  }

  albers::conformal_seifert_config cs{};
  cs.core_a = fcfg.seifert_core_a;
  cs.bh_eps = fcfg.bh_eps;
  const auto mf = albers::build_conformal_seifert_manifolds(
      x, cs, n0, nullptr, nullptr, &n_edge, /*need_jacobian=*/false, comps);
  N = mf.n_seifert;

  for (size_t i = 0; i < n; ++i) {
    vec3 bi = T[i].cross(N[i]);
    const real bn = bi.norm();
    B[i] = bn > real(1e-12) ? vec3(bi / bn) : vec3::UnitZ();
  }

  albers::lie_sphere_tree local_ptree;
  std::vector<vec6> local_P;
  albers::lie_sphere_tree *ptree_ptr = ptree_out ? ptree_out : &local_ptree;
  const std::vector<vec6> *P_ptr = nullptr;
  if (fcfg.bh_eps > real(0) && n > 16 &&
      (ptree_out != nullptr ||
       fcfg.kappa_mode == cyclide_kappa_mode::conformal_proj)) {
    const bool need_quad =
        (ptree_out != nullptr && fcfg.w_bar != real(0) &&
         !(fcfg.isotropic_bar && fcfg.use_dual_binormal));
    rod_loop_detail::build_point_lie_tree(x, ell, need_quad, *ptree_ptr,
                                          local_P);
    P_ptr = &local_P;
  }

  if (fcfg.kappa_mode == cyclide_kappa_mode::conformal_proj) {
    rod_loop_detail::compute_conformal_proj_kappas(
        x, T, N, B, ell, n0, fcfg.skip_adjacent, fcfg.eps, fcfg.bh_eps,
        fcfg.kappa_max, kappa_N, kappa_B, P_ptr ? ptree_ptr : nullptr, P_ptr,
        nullptr, comps);
  } else if (fcfg.kappa_mode == cyclide_kappa_mode::best_fit) {
    auto fit_axis = [&](const std::vector<vec3> &dir,
                        std::vector<real> &kappa_vec) {
      if (fcfg.w_bar == real(0))
        return;
      if (fcfg.bh_eps <= real(0)) {
        const int num_v = static_cast<int>(n);
        const real eps2 = fcfg.eps * fcfg.eps;
        const real hp = real(0.5) * fcfg.p;
#pragma omp parallel for schedule(static)
        for (int i = 0; i < num_v; ++i) {
          const vec3 xi = x[static_cast<size_t>(i)];
          const vec3 ni = dir[static_cast<size_t>(i)];
          const real wi = ell[static_cast<size_t>(i)];
          real ki = kappa_vec[static_cast<size_t>(i)];
          std::vector<real> a_buf, b_buf, w_buf;
          a_buf.reserve(n);
          b_buf.reserve(n);
          w_buf.reserve(n);
          for (int j = 0; j < num_v; ++j) {
            if (j == i || albers::lie_lift_pair_skip(i, j, num_v,
                                                     fcfg.skip_adjacent, n0,
                                                     comps))
              continue;
            const vec3 d = x[static_cast<size_t>(j)] - xi;
            const real dot_P = real(-0.5) * d.squaredNorm();
            real den = dot_P;
            if (std::abs(den) < fcfg.eps)
              den = den >= real(0) ? fcfg.eps : -fcfg.eps;
            a_buf.push_back(dot_P / den);
            b_buf.push_back(ni.dot(d) / den);
            w_buf.push_back(wi * ell[static_cast<size_t>(j)]);
          }
          const size_t m = a_buf.size();
          for (int it = 0; it < 5; ++it) {
            real g = 0, h2 = 0;
            for (size_t idx = 0; idx < m; ++idx) {
              const real ai = a_buf[idx];
              const real r = ki * ai + b_buf[idx];
              const real base = eps2 + r * r;
              const real wt = w_buf[idx];
              g += wt * fcfg.p * r * std::pow(base, hp - real(1)) * ai;
              h2 += wt * fcfg.p * std::pow(base, hp - real(2)) *
                    (eps2 + (fcfg.p - real(1)) * r * r) * ai * ai;
            }
            if (!(h2 > real(1e-12)))
              break;
            const real step = std::clamp(g / h2, -real(2.0), real(2.0));
            ki -= step;
            if (fcfg.kappa_max > real(0))
              ki = std::clamp(ki, -fcfg.kappa_max, fcfg.kappa_max);
            if (std::abs(step) < real(1e-7))
              break;
          }
          kappa_vec[static_cast<size_t>(i)] = ki;
        }
        return;
      }
      const real hk = real(1e-3);
      for (int it = 0; it < 4; ++it) {
        const std::vector<real> gk0 = albers::lie_lift_grad_kappa_bh(
            x, dir, kappa_vec, ell, real(1), real(0), fcfg.p, fcfg.eps,
            fcfg.skip_adjacent, n0, fcfg.bh_eps, true, comps);
        std::vector<real> k_probe(n);
        for (size_t i = 0; i < n; ++i)
          k_probe[i] = kappa_vec[i] + hk;
        const std::vector<real> gk1 = albers::lie_lift_grad_kappa_bh(
            x, dir, k_probe, ell, real(1), real(0), fcfg.p, fcfg.eps,
            fcfg.skip_adjacent, n0, fcfg.bh_eps, true, comps);
        real max_step = 0;
        for (size_t i = 0; i < n; ++i) {
          const real denom = (gk1[i] - gk0[i]) / hk;
          if (denom > real(1e-12)) {
            const real step = std::clamp(gk0[i] / denom, -real(2.0), real(2.0));
            kappa_vec[i] -= step;
            if (fcfg.kappa_max > real(0))
              kappa_vec[i] =
                  std::clamp(kappa_vec[i], -fcfg.kappa_max, fcfg.kappa_max);
            max_step = std::max(max_step, std::abs(step));
          }
        }
        if (max_step < real(1e-6))
          break;
      }
    };
    fit_axis(N, kappa_N);
    if (fcfg.use_dual_binormal)
      fit_axis(B, kappa_B);
  }
}

inline albers::lie_lift_energy_parts
eval_axis_energy(const std::vector<vec3> &x, const std::vector<vec3> &dir,
                 const std::vector<real> &kappa, const std::vector<real> &ell,
                 int n0, const cyclide_force_config &fcfg) {
  if (fcfg.w_ss == real(0) || fcfg.eps_ss == fcfg.eps) {
    return albers::lie_lift_energy_bar_ss_bh(
        x, dir, kappa, ell, fcfg.w_bar, fcfg.w_ss, fcfg.p, fcfg.eps,
        fcfg.skip_adjacent, n0, fcfg.bh_eps, true);
  }
  albers::lie_lift_energy_parts out;
  if (fcfg.w_bar != real(0)) {
    out.bar = albers::lie_lift_energy_bar_ss_bh(
                  x, dir, kappa, ell, fcfg.w_bar, real(0), fcfg.p, fcfg.eps,
                  fcfg.skip_adjacent, n0, fcfg.bh_eps, true)
                  .bar;
  }
  out.ss = albers::lie_lift_energy_bar_ss_bh(
               x, dir, kappa, ell, real(0), fcfg.w_ss, fcfg.p, fcfg.eps_ss,
               fcfg.skip_adjacent, n0, fcfg.bh_eps, true)
               .ss;
  out.total = fcfg.w_bar * out.bar + fcfg.w_ss * out.ss;
  return out;
}

inline std::vector<vec3>
eval_axis_grad(const std::vector<vec3> &x, const std::vector<vec3> &dir,
               const std::vector<real> &kappa, const std::vector<real> &ell,
               int n0, const cyclide_force_config &fcfg) {
  if (fcfg.w_ss == real(0) || fcfg.eps_ss == fcfg.eps) {
    return albers::lie_lift_grads_bh(
               x, dir, kappa, ell, fcfg.w_bar, fcfg.w_ss, fcfg.p, fcfg.eps,
               fcfg.skip_adjacent, n0, fcfg.bh_eps, true)
        .gx;
  }
  std::vector<vec3> gx(x.size(), vec3::Zero());
  if (fcfg.w_bar != real(0)) {
    gx = albers::lie_lift_grads_bh(
             x, dir, kappa, ell, fcfg.w_bar, real(0), fcfg.p, fcfg.eps,
             fcfg.skip_adjacent, n0, fcfg.bh_eps, true)
             .gx;
  }
  const auto gss =
      albers::lie_lift_grads_bh(
          x, dir, kappa, ell, real(0), fcfg.w_ss, fcfg.p, fcfg.eps_ss,
          fcfg.skip_adjacent, n0, fcfg.bh_eps, true)
          .gx;
  for (size_t i = 0; i < gx.size(); ++i)
    gx[i] += gss[i];
  return gx;
}

inline albers::lie_lift_energy_parts
eval_energy_parts(asawa::rod::rod &rod, const cyclide_force_config &fcfg) {
  albers::lie_lift_energy_parts out;
  const auto pack = rod_loop_detail::extract_closed_loops(rod);
  if (pack.loops.empty())
    return out;

  auto acc_subset = [&](const std::vector<std::vector<int>> &sub_loops) {
    std::vector<vec3> x, n_edge;
    std::vector<int> cmap;
    int n0 = 0;
    albers::curve_components comps;
    rod_loop_detail::pack_loops_xyz_n(rod, sub_loops, x, n_edge, cmap, n0,
                                      &comps);
    if (x.size() < 4)
      return;
    std::vector<vec3> N, B;
    std::vector<real> kappa_N, kappa_B, ell;
    albers::lie_sphere_tree ptree;
    build_vertex_state(x, n_edge, n0, fcfg, N, B, kappa_N, kappa_B, ell,
                       fcfg.bh_eps > real(0) ? &ptree : nullptr, &comps);
    const albers::lie_sphere_tree *ptree_ptr =
        (fcfg.bh_eps > real(0) && x.size() > 16) ? &ptree : nullptr;
    const auto e_all = albers::lie_lift_energy_dual_bar_ss_bh(
        x, N, kappa_N, fcfg.use_dual_binormal ? &B : nullptr,
        fcfg.use_dual_binormal ? &kappa_B : nullptr, ell, fcfg.w_bar,
        fcfg.w_ss, fcfg.p, fcfg.eps, fcfg.eps_ss, fcfg.skip_adjacent, n0,
        fcfg.bh_eps, true, ptree_ptr, fcfg.isotropic_bar, &comps);
    out.bar += fcfg.w * e_all.bar;
    out.ss += fcfg.w * e_all.ss;
    out.total += fcfg.w * e_all.total;
  };

  acc_subset(pack.loops);
  return out;
}

inline real eval_energy(asawa::rod::rod &rod,
                        const cyclide_force_config &fcfg) {
  return eval_energy_parts(rod, fcfg).total;
}

inline std::vector<vec3> eval_raw_grad(asawa::rod::rod &rod,
                                       const cyclide_force_config &fcfg) {
  std::vector<vec3> g_out(rod.x().size(), vec3::Zero());
  const auto pack = rod_loop_detail::extract_closed_loops(rod);
  if (pack.loops.empty())
    return g_out;

  auto grad_subset = [&](const std::vector<std::vector<int>> &sub_loops) {
    std::vector<vec3> x, n_edge;
    std::vector<int> cmap;
    int n0 = 0;
    albers::curve_components comps;
    rod_loop_detail::pack_loops_xyz_n(rod, sub_loops, x, n_edge, cmap, n0,
                                      &comps);
    const size_t n = x.size();
    if (n < 4)
      return;
    std::vector<vec3> N, B;
    std::vector<real> kappa_N, kappa_B, ell;
    albers::lie_sphere_tree ptree;
    build_vertex_state(x, n_edge, n0, fcfg, N, B, kappa_N, kappa_B, ell,
                       fcfg.bh_eps > real(0) ? &ptree : nullptr, &comps);
    const albers::lie_sphere_tree *ptree_ptr =
        (fcfg.bh_eps > real(0) && n > 16) ? &ptree : nullptr;
    const auto gx = albers::lie_lift_grad_x_dual_bar_ss_bh(
        x, N, kappa_N, fcfg.use_dual_binormal ? &B : nullptr,
        fcfg.use_dual_binormal ? &kappa_B : nullptr, ell, fcfg.w_bar,
        fcfg.w_ss, fcfg.p, fcfg.eps, fcfg.eps_ss, fcfg.skip_adjacent, n0,
        fcfg.bh_eps, true, ptree_ptr, fcfg.isotropic_bar, &comps);
    for (size_t i = 0; i < n; ++i)
      g_out[static_cast<size_t>(cmap[i])] += fcfg.w * gx[i];
  };

  grad_subset(pack.loops);
  return g_out;
}

inline bool willmore_force_active(const cyclide_force_config &fcfg) {
  return fcfg.willmore.surf_energy_w > real(0) ||
         fcfg.willmore.curvature_flow_w > real(0) ||
         fcfg.willmore.normal_inflate_w > real(0);
}

using willmore_target_entry = rod_loop_detail::willmore_target_entry;
using willmore_target = rod_loop_detail::willmore_target;

inline willmore_target build_willmore_target(asawa::rod::rod &rod,
                                             const cyclide_force_config &fcfg) {
  willmore_target wt;
  if (!willmore_force_active(fcfg))
    return wt;
  const auto pack = rod_loop_detail::extract_closed_loops(rod);
  if (pack.loops.empty())
    return wt;

  albers::conformal_seifert_config cs{};
  cs.core_a = fcfg.seifert_core_a;
  cs.bh_eps = fcfg.bh_eps;

  auto build_sub = [&](const std::vector<std::vector<int>> &sub_loops) {
    std::vector<vec3> x, n_edge;
    std::vector<int> cmap;
    int n0 = 0;
    albers::curve_components comps;
    rod_loop_detail::pack_loops_xyz_n(rod, sub_loops, x, n_edge, cmap, n0,
                                      &comps);
    if (x.size() < 4)
      return;
    const auto mf = albers::build_conformal_seifert_manifolds(
        x, cs, n0, nullptr, nullptr, &n_edge, false, &comps);
    willmore_target_entry entry;
    entry.cmap = std::move(cmap);
    entry.T_hint = mf.T;
    entry.df.mode = albers::dupin_field_mode::darboux_biharmonic;
    entry.df.shepard_p = fcfg.field_shepard_p;
    entry.df.core_eps = fcfg.field_core_eps;
    entry.df.local_fit = fcfg.local_fit;
    entry.df.probes = fcfg.probes;
    entry.df.willmore = fcfg.willmore;
    entry.df.build(x, cs, n0, &n_edge, &mf, &comps);
    wt.entries.push_back(std::move(entry));
  };

  build_sub(pack.loops);
  return wt;
}

inline real accumulate_willmore(asawa::rod::rod &rod, const willmore_target &wt,
                                const cyclide_force_config &fcfg,
                                std::vector<vec3> *g_add = nullptr) {
  if (wt.entries.empty() || !willmore_force_active(fcfg))
    return real(0);
  const auto &rx = rod.x();
  const real surf_w = std::max(fcfg.willmore.surf_energy_w, real(0));
  const real curv_w =
      g_add ? std::max(fcfg.willmore.curvature_flow_w, real(0)) : real(0);
  const real inf_w = std::max(fcfg.willmore.normal_inflate_w, real(0));
  real e_total = 0;
  for (const auto &entry : wt.entries) {
    const size_t n = entry.cmap.size();
    std::vector<vec3> x_sub(n, vec3::Zero());
    for (size_t i = 0; i < n; ++i) {
      const int cid = entry.cmap[i];
      if (cid >= 0 && static_cast<size_t>(cid) < rx.size())
        x_sub[i] = rx[static_cast<size_t>(cid)];
    }
    const auto wg = entry.df.eval_willmore_gradient(
        x_sub, surf_w, curv_w, &entry.T_hint, inf_w);
    e_total += wg.surf_energy + wg.inflate_energy;
    if (g_add) {
      for (size_t i = 0; i < n; ++i) {
        const int cid = entry.cmap[i];
        if (cid < 0 || static_cast<size_t>(cid) >= g_add->size())
          continue;
        if (i < wg.grad_surf.size())
          (*g_add)[static_cast<size_t>(cid)] += wg.grad_surf[i];
        if (i < wg.grad_flow.size())
          (*g_add)[static_cast<size_t>(cid)] += wg.grad_flow[i];
        if (i < wg.grad_inflate.size())
          (*g_add)[static_cast<size_t>(cid)] += wg.grad_inflate[i];
      }
    }
  }
  return e_total;
}

inline void build_level_state(asawa::rod::rod &rod, const std::vector<int> &ep0,
                              const std::vector<int> &ep1,
                              std::vector<mat3> &M_edge,
                              sobolev_edge_kernel_data &kernel_data,
                              void *ctx) {
  if (ctx == nullptr) {
    M_edge.assign(ep0.size(), mat3::Identity());
    kernel_data = sobolev_edge_kernel_data{};
    return;
  }
  const auto &fcfg = *static_cast<const cyclide_force_config *>(ctx);
  albers::conformal_seifert_config cs{};
  cs.core_a = fcfg.seifert_core_a;
  cs.bh_eps = fcfg.bh_eps;
  rod_loop_detail::build_level_state_impl(
      rod, ep0, ep1, M_edge, &kernel_data, &fcfg, fcfg.tensor_field_mode,
      fcfg.mg_normal_stiffness, fcfg.mg_shape_stiffness, fcfg.field_shepard_p,
      fcfg.field_core_eps, cs);
}

inline void build_tensor_edge_metrics(asawa::rod::rod &rod,
                                      const std::vector<int> &ep0,
                                      const std::vector<int> &ep1,
                                      std::vector<mat3> &M_edge, void *ctx) {
  if (ctx == nullptr) {
    M_edge.assign(ep0.size(), mat3::Identity());
    return;
  }
  const auto &fcfg = *static_cast<const cyclide_force_config *>(ctx);
  albers::conformal_seifert_config cs{};
  cs.core_a = fcfg.seifert_core_a;
  cs.bh_eps = fcfg.bh_eps;
  rod_loop_detail::build_tensor_edge_metrics_impl(
      rod, ep0, ep1, M_edge, fcfg.tensor_field_mode, fcfg.mg_normal_stiffness,
      fcfg.mg_shape_stiffness, fcfg.field_shepard_p, fcfg.field_core_eps, cs);
}

} // namespace cyclide_rod_detail

namespace conformal_rod_detail {

inline albers::conformal_unified_config
to_albers_cfg(const conformal_force_config &fcfg) {
  albers::conformal_unified_config c;
  c.mode = fcfg.mode;
  c.w = fcfg.w;
  c.p = fcfg.p;
  c.eps = fcfg.eps;
  c.skip_adjacent = fcfg.skip_adjacent;
  c.bh_eps = fcfg.bh_eps;
  c.cone_eps = fcfg.cone_eps;
  c.leaf_quad_pts = fcfg.leaf_quad_pts;
  c.w_mobius = fcfg.w_mobius;
  c.w_tp = fcfg.w_tp;
  c.w_sphere = fcfg.w_sphere;
  c.w_plucker = fcfg.w_plucker;
  c.w_scale_inv = fcfg.w_scale_inv;
  c.w_elastic = fcfg.w_elastic;
  c.use_osculating_kappa = fcfg.use_osculating_kappa;
  return c;
}

inline real eval_energy(asawa::rod::rod &rod,
                        const conformal_force_config &fcfg) {
  const auto pack = rod_loop_detail::extract_closed_loops(rod);
  if (pack.loops.empty())
    return real(0.0);
  std::vector<vec3> x, n_edge;
  std::vector<int> cmap;
  int n0 = 0;
  albers::curve_components comps;
  rod_loop_detail::pack_loops_xyz_n(rod, pack.loops, x, n_edge, cmap, n0,
                                    &comps);
  if (x.size() < 4)
    return real(0.0);
  return albers::eval_conformal_unified_energy(x, &n_edge, nullptr,
                                               to_albers_cfg(fcfg), &comps, n0);
}

inline std::vector<vec3> eval_raw_grad(asawa::rod::rod &rod,
                                       const conformal_force_config &fcfg) {
  std::vector<vec3> g_out(rod.x().size(), vec3::Zero());
  const auto pack = rod_loop_detail::extract_closed_loops(rod);
  if (pack.loops.empty())
    return g_out;
  std::vector<vec3> x, n_edge;
  std::vector<int> cmap;
  int n0 = 0;
  albers::curve_components comps;
  rod_loop_detail::pack_loops_xyz_n(rod, pack.loops, x, n_edge, cmap, n0,
                                    &comps);
  const size_t n = x.size();
  if (n < 4)
    return g_out;
  const auto res = albers::eval_conformal_unified_energy_and_grad(
      x, &n_edge, nullptr, to_albers_cfg(fcfg), &comps, n0);
  for (size_t i = 0; i < n; ++i) {
    const int cid = cmap[i];
    if (cid >= 0 && static_cast<size_t>(cid) < g_out.size())
      g_out[static_cast<size_t>(cid)] += res.grad_x[i];
  }
  return g_out;
}

inline bool needs_level_state_hook(const conformal_force_config &fcfg) {
  return fcfg.use_derived_sobolev || fcfg.mg_normal_stiffness != real(1.0) ||
         fcfg.mg_curv_stiffness > real(0.0);
}

inline void build_level_state(asawa::rod::rod &rod, const std::vector<int> &ep0,
                              const std::vector<int> &ep1,
                              std::vector<mat3> &M_edge,
                              sobolev_edge_kernel_data &kernel_data,
                              void *ctx) {
  const size_t ne = ep0.size();
  M_edge.clear();
  kernel_data = sobolev_edge_kernel_data{};
  if (ctx == nullptr || ne == 0)
    return;

  const auto &fcfg = *static_cast<const conformal_force_config *>(ctx);
  const real w_norm = std::max(fcfg.mg_normal_stiffness, real(1.0)) - real(1.0);
  const real w_curv = std::max(fcfg.mg_curv_stiffness, real(0.0));
  const bool want_tensor_M = (w_norm > real(0.0) || w_curv > real(0.0));
  if (want_tensor_M)
    M_edge.assign(ne, mat3::Identity());
  const auto pack = rod_loop_detail::extract_closed_loops(rod);
  if (pack.loops.empty())
    return;

  std::vector<vec3> x, n_edge;
  std::vector<int> cmap;
  int n0 = 0;
  albers::curve_components comps;
  rod_loop_detail::pack_loops_xyz_n(rod, pack.loops, x, n_edge, cmap, n0,
                                    &comps);
  const size_t n = x.size();
  if (n < 4)
    return;

  const auto acfg = to_albers_cfg(fcfg);
  const auto rw = albers::resolve_conformal_weights(acfg);
  const auto eg = albers::build_conformal_edge_geom(x, &n_edge, nullptr, &comps,
                                                    n0, rw.use_kappa);

  const auto &rx = rod.x();
  const size_t nc = rx.size();
  std::vector<int> loop_pos(nc, -1);
  for (size_t i = 0; i < n; ++i) {
    const int cid = cmap[i];
    if (cid >= 0 && static_cast<size_t>(cid) < nc)
      loop_pos[static_cast<size_t>(cid)] = static_cast<int>(i);
  }

  vec3 r_mean = vec3::Zero();
  for (const vec3 &xi : x)
    r_mean += xi;
  r_mean /= static_cast<real>(n);
  real r_rms2 = real(0.0);
  for (const vec3 &xi : x)
    r_rms2 += (xi - r_mean).squaredNorm();
  const real r_rms =
      std::max(std::sqrt(r_rms2 / static_cast<real>(n)), real(1e-4));

  const bool want_kdata = fcfg.use_derived_sobolev && fcfg.mg_kernel_w > real(0);
  if (want_kdata) {
    kernel_data.active = true;
    kernel_data.kind = sobolev_kernel_kind::conformal;
    kernel_data.use_dual_binormal = true;
    kernel_data.w_mob = rw.w_mob;
    kernel_data.w_tp = rw.w_tp;
    kernel_data.w_plucker = rw.w_plucker;
    kernel_data.w_sph = rw.w_sph;
    kernel_data.use_kappa = rw.use_kappa;
    kernel_data.p = fcfg.p;
    kernel_data.eps_conf = std::max(fcfg.eps, real(1e-4));
    kernel_data.norm2_floor = real(0.05) / std::max(r_rms * r_rms, real(1e-6));
    kernel_data.scale = std::max(fcfg.mg_kernel_w, real(0));
    kernel_data.N.assign(ne, vec3::UnitY());
    kernel_data.B.assign(ne, vec3::UnitZ());
    kernel_data.kappaN.assign(ne, real(0.0));
    kernel_data.kappaB.assign(ne, real(0.0));
  }

  for (size_t e = 0; e < ne; ++e) {
    const int u0 = ep0[e];
    const int u1 = ep1[e];
    if (u0 < 0 || u1 < 0 || static_cast<size_t>(u0) >= nc ||
        static_cast<size_t>(u1) >= nc)
      continue;
    const int p0 = loop_pos[static_cast<size_t>(u0)];
    const int p1 = loop_pos[static_cast<size_t>(u1)];
    if (p0 < 0 || p1 < 0)
      continue;

    int eidx = -1;
    if (eg.nxt[static_cast<size_t>(p0)] == p1)
      eidx = p0;
    else if (eg.nxt[static_cast<size_t>(p1)] == p0)
      eidx = p1;

    vec3 Te = rx[static_cast<size_t>(u1)] - rx[static_cast<size_t>(u0)];
    const real tlen = Te.norm();
    if (!(tlen > real(1e-12)))
      continue;
    Te /= tlen;

    vec3 ne_vec =
        (eidx >= 0) ? eg.n_vec[static_cast<size_t>(eidx)]
                    : vec3(eg.n_vec[static_cast<size_t>(p0)] +
                           eg.n_vec[static_cast<size_t>(p1)]);
    ne_vec -= ne_vec.dot(Te) * Te;
    const real nn = ne_vec.norm();
    if (!(nn > real(1e-8)))
      continue;
    ne_vec /= nn;
    const vec3 be = Te.cross(ne_vec).normalized();

    const real kn =
        (eidx >= 0) ? eg.kn[static_cast<size_t>(eidx)]
                    : real(0.5) * (eg.kn[static_cast<size_t>(p0)] +
                                   eg.kn[static_cast<size_t>(p1)]);
    const real kb =
        (eidx >= 0) ? eg.kb[static_cast<size_t>(eidx)]
                    : real(0.5) * (eg.kb[static_cast<size_t>(p0)] +
                                   eg.kb[static_cast<size_t>(p1)]);

    if (want_kdata) {
      kernel_data.N[e] = ne_vec;
      kernel_data.B[e] = be;
      kernel_data.kappaN[e] = kn;
      kernel_data.kappaB[e] = kb;
    }

    if (want_tensor_M) {
      mat3 M = mat3::Identity();
      if (w_norm > real(0.0))
        M.noalias() += w_norm * (ne_vec * ne_vec.transpose());
      if (w_curv > real(0.0)) {
        const real kn_rel = kn * r_rms;
        const real kb_rel = kb * r_rms;
        const real cN =
            (kn_rel * kn_rel) / (real(1.0) + real(0.25) * kn_rel * kn_rel);
        const real cB =
            (kb_rel * kb_rel) / (real(1.0) + real(0.25) * kb_rel * kb_rel);
        M.noalias() += (w_curv * cN) * (ne_vec * ne_vec.transpose());
        M.noalias() += (w_curv * cB) * (be * be.transpose());
      }
      M_edge[e] = real(0.5) * (M + M.transpose());
    }
  }
}

} // namespace conformal_rod_detail

inline real tp_gravity_floor_energy(const asawa::rod::rod &rod,
                                      const tangent_point_solver_config &cfg,
                                      const sobolev_constraint_solver *constraints,
                                      std::vector<vec3> *grad_add = nullptr) {
  const real grav = cfg.load.gravity;
  const bool do_floor =
      cfg.load.floor_enable && cfg.load.floor_stiffness > real(0);
  if (std::abs(grav) <= real(1e-15) && !do_floor)
    return real(0);

  asawa::rod::rod &R = const_cast<asawa::rod::rod &>(rod);
  const size_t n = R.x().size();
  const vec3 fn = (cfg.load.floor_normal.norm() > real(1e-12))
                      ? cfg.load.floor_normal.normalized()
                      : vec3::UnitZ();
  const real floor_d =
      constraints ? constraints->resolved_floor_d(cfg.load.floor_d)
                  : cfg.load.floor_d;
  const real k_floor = do_floor ? cfg.load.floor_stiffness : real(0);

  std::vector<real> wv(n, real(0));
  const auto E = sobolev_detail::build_edges(R);
  for (size_t e = 0; e < E.n; ++e) {
    const real h = real(0.5) * E.ell[e];
    if (E.ep0[e] >= 0 && static_cast<size_t>(E.ep0[e]) < n)
      wv[static_cast<size_t>(E.ep0[e])] += h;
    if (E.ep1[e] >= 0 && static_cast<size_t>(E.ep1[e]) < n)
      wv[static_cast<size_t>(E.ep1[e])] += h;
  }

  real energy = real(0);
  const auto &x = R.x();
  for (size_t i = 0; i < n; ++i) {
    const real wi = wv[i];
    if (wi <= real(0))
      continue;
    const real h_rel = x[i].dot(fn) - floor_d;
    energy += wi * grav * h_rel;
    if (grad_add && i < grad_add->size())
      (*grad_add)[i] += (wi * grav) * fn;
    if (k_floor > real(0) && h_rel < real(0)) {
      energy += real(0.5) * k_floor * wi * h_rel * h_rel;
      // Note: floor reaction gradient is handled by sobolev_floor_constraint in
      // constraints->project_gradient when constraints != nullptr.
      if (grad_add && !constraints && i < grad_add->size())
        (*grad_add)[i] += (k_floor * wi * h_rel) * fn;
    }
  }
  return energy;
}

inline sobolev_tangent_point_force_config
effective_sobolev_cfg(const tangent_point_solver_config &cfg) {
  sobolev_tangent_point_force_config out = cfg.sobolev;
  if (out.alpha_M <= real(0) &&
      (cfg.load.gravity != real(0) || cfg.load.floor_enable))
    out.alpha_M = cfg.load.mass_reg;
  return out;
}

/// ∇E of one kernel (energy gradient, before force negate), weighted.
inline std::vector<vec3>
tp_grad_energy_one(asawa::rod::rod &rod, const asawa::rod::dynamic &dynamic,
                   const tangent_point_solver_config &cfg,
                   tangent_point_type type,
                   sobolev_constraint_solver *constraints = nullptr,
                   const cyclide_rod_detail::willmore_target *w_target = nullptr) {
  const std::vector<vec3> &x = rod.x();
  const std::vector<real> l = rod.l0();
  const std::vector<vec3> T = rod.N2c();
  const real eps = dynamic._Cc;

  switch (type) {
  case tangent_point_type::soft: {
    soft_tangent_point_force_config soft = cfg.soft;
    resolve_soft_tangent_scales(soft, rod._r);
    return soft_tp_grad_energy(rod, soft.R_min, soft.tau, soft.p, soft.w);
  }
  case tangent_point_type::cauchy: {
    auto g = calder::tangent_point_gradient_cauchy(
        rod, x, l, T, cfg.cauchy.l0 * eps, cfg.cauchy.p);
    if (cfg.cauchy.w != 1.0) {
      for (auto &a : g)
        a *= cfg.cauchy.w;
    }
    return g;
  }
  case tangent_point_type::sobolev: {
    const auto scfg = effective_sobolev_cfg(cfg);
    sobolev_tp_rhs rhs = sobolev_tp_energy_grad(rod, dynamic, scfg);
    tp_gravity_floor_energy(rod, cfg, constraints, &rhs.f);
    if (constraints && !constraints->empty())
      return constraints->project_gradient(rod, rhs.f, scfg, rhs.l0);
    return sobolev_mg_solve(rod, rhs.f, scfg, rhs.l0, std::move(rhs.cov));
  }
  case tangent_point_type::harmonic: {
    auto g = calder::tangent_point_harmonic_gradient(
        rod, x, l, T, cfg.harmonic.l0 * eps, cfg.harmonic.p0,
        cfg.harmonic.l1 * eps, cfg.harmonic.p1);
    if (cfg.harmonic.w != 1.0) {
      for (auto &a : g)
        a *= cfg.harmonic.w;
    }
    return g;
  }
  case tangent_point_type::cyclide: {
    std::vector<vec3> g_raw =
        cyclide_rod_detail::eval_raw_grad(rod, cfg.cyclide);
    cyclide_rod_detail::willmore_target wt_local;
    const cyclide_rod_detail::willmore_target *wt_active = w_target;
    if (cyclide_rod_detail::willmore_force_active(cfg.cyclide)) {
      if (!wt_active) {
        wt_local =
            cyclide_rod_detail::build_willmore_target(rod, cfg.cyclide);
        wt_active = &wt_local;
      }
      cyclide_rod_detail::accumulate_willmore(rod, *wt_active, cfg.cyclide,
                                              &g_raw);
    }
    struct wt_scope_guard {
      const rod_loop_detail::willmore_target *prev = nullptr;
      explicit wt_scope_guard(const rod_loop_detail::willmore_target *cur)
          : prev(rod_loop_detail::active_willmore_target()) {
        rod_loop_detail::active_willmore_target() = cur;
      }
      ~wt_scope_guard() { rod_loop_detail::active_willmore_target() = prev; }
    } wt_guard(wt_active);
    tp_gravity_floor_energy(rod, cfg, constraints, &g_raw);
    if (!cfg.cyclide.use_sobolev_mg)
      return g_raw;
    const auto scfg = effective_sobolev_cfg(cfg);
    const real l0 = scfg.l0 * eps;
    sobolev_mg_hook t_hook;
    const sobolev_mg_hook *hook_ptr = nullptr;
    if (cfg.cyclide.use_derived_sobolev) {
      t_hook.build_level_state = &cyclide_rod_detail::build_level_state;
      t_hook.metric_ctx = const_cast<cyclide_force_config *>(&cfg.cyclide);
      hook_ptr = &t_hook;
    } else if (cfg.cyclide.use_tensor_mg) {
      t_hook.build_edge_metric = &cyclide_rod_detail::build_tensor_edge_metrics;
      t_hook.metric_ctx = const_cast<cyclide_force_config *>(&cfg.cyclide);
      hook_ptr = &t_hook;
    }
    if (constraints && !constraints->empty())
      return constraints->project_gradient(rod, g_raw, scfg, l0, hook_ptr);
    return hook_ptr ? sobolev_mg_solve(rod, g_raw, scfg, l0, {}, *hook_ptr)
                    : sobolev_mg_solve(rod, g_raw, scfg, l0);
  }
  case tangent_point_type::conformal: {
    std::vector<vec3> g_raw =
        conformal_rod_detail::eval_raw_grad(rod, cfg.conformal);
    tp_gravity_floor_energy(rod, cfg, constraints, &g_raw);
    if (!cfg.conformal.use_sobolev_mg)
      return g_raw;
    const auto scfg = effective_sobolev_cfg(cfg);
    const real l0 = scfg.l0 * eps;
    sobolev_mg_hook c_hook;
    const sobolev_mg_hook *hook_ptr = nullptr;
    if (conformal_rod_detail::needs_level_state_hook(cfg.conformal)) {
      c_hook.build_level_state = &conformal_rod_detail::build_level_state;
      c_hook.metric_ctx = const_cast<conformal_force_config *>(&cfg.conformal);
      hook_ptr = &c_hook;
    }
    if (constraints && !constraints->empty())
      return constraints->project_gradient(rod, g_raw, scfg, l0, hook_ptr);
    return hook_ptr ? sobolev_mg_solve(rod, g_raw, scfg, l0, {}, *hook_ptr)
                    : sobolev_mg_solve(rod, g_raw, scfg, l0);
  }
  case tangent_point_type::regularized:
  default: {
    auto g = calder::tangent_point_gradient(rod, x, l, T,
                                            cfg.regularized.l0 * eps,
                                            cfg.regularized.p);
    if (cfg.regularized.w != 1.0) {
      for (auto &a : g)
        a *= cfg.regularized.w;
    }
    return g;
  }
  }
}

inline real tp_energy_one(
    asawa::rod::rod &rod, const asawa::rod::dynamic &dynamic,
    const tangent_point_solver_config &cfg, tangent_point_type type,
    const cyclide_rod_detail::willmore_target *w_target = nullptr) {
  switch (type) {
  case tangent_point_type::soft:
    return tp_energy_soft(rod, cfg.soft);
  case tangent_point_type::cauchy:
    return tp_energy_cauchy(rod, dynamic, cfg.cauchy);
  case tangent_point_type::sobolev: {
    const auto ev = sobolev_detail::eval_paper_tp(
        rod, cfg.sobolev.tpe_alpha, cfg.sobolev.tpe_beta, cfg.sobolev.bh_eps);
    return cfg.sobolev.w * ev.energy;
  }
  case tangent_point_type::harmonic: {
    const real eps = dynamic._Cc;
    const std::vector<vec3> &x = rod.x();
    const std::vector<real> l = rod.l0();
    const std::vector<vec3> T = rod.N2c();
    return cfg.harmonic.w * tp_sum_energy(calder::tangent_point_harmonic_potential(
               rod, x, l, T, cfg.harmonic.l0 * eps, cfg.harmonic.p0,
               cfg.harmonic.l1 * eps, cfg.harmonic.p1));
  }
  case tangent_point_type::cyclide: {
    real e = cyclide_rod_detail::eval_energy(rod, cfg.cyclide);
    if (cfg.cyclide.willmore.surf_energy_w > real(0) ||
        cfg.cyclide.willmore.normal_inflate_w > real(0)) {
      if (w_target) {
        e += cyclide_rod_detail::accumulate_willmore(rod, *w_target, cfg.cyclide,
                                                     nullptr);
      } else {
        const auto wt_local =
            cyclide_rod_detail::build_willmore_target(rod, cfg.cyclide);
        e += cyclide_rod_detail::accumulate_willmore(rod, wt_local, cfg.cyclide,
                                                     nullptr);
      }
    }
    return e;
  }
  case tangent_point_type::conformal:
    return conformal_rod_detail::eval_energy(rod, cfg.conformal);
  case tangent_point_type::regularized:
  default:
    return tp_energy_regularized(rod, dynamic, cfg.regularized);
  }
}

/// ∇E summed over cfg.type. A one-element list is that kernel alone.
inline std::vector<vec3>
tp_grad_energy(asawa::rod::rod &rod, const asawa::rod::dynamic &dynamic,
               const tangent_point_solver_config &cfg,
               sobolev_constraint_solver *constraints = nullptr,
               const cyclide_rod_detail::willmore_target *w_target = nullptr) {
  if (cfg.type.empty())
    return tp_grad_energy_one(rod, dynamic, cfg, tangent_point_type::soft,
                              constraints, w_target);
  std::vector<vec3> sum = tp_grad_energy_one(rod, dynamic, cfg, cfg.type.front(),
                                             constraints, w_target);
  for (size_t k = 1; k < cfg.type.size(); ++k) {
    const std::vector<vec3> g =
        tp_grad_energy_one(rod, dynamic, cfg, cfg.type[k], constraints, w_target);
    const size_t n = std::min(sum.size(), g.size());
    for (size_t i = 0; i < n; ++i)
      sum[i] += g[i];
  }
  return sum;
}

/// Energy summed over cfg.type, matching the summed gradient.
inline real tp_energy(
    asawa::rod::rod &rod, const asawa::rod::dynamic &dynamic,
    const tangent_point_solver_config &cfg,
    const sobolev_constraint_solver *constraints = nullptr,
    const cyclide_rod_detail::willmore_target *w_target = nullptr) {
  real e = 0.0;
  if (cfg.type.empty()) {
    e = tp_energy_one(rod, dynamic, cfg, tangent_point_type::soft, w_target);
  } else {
    for (tangent_point_type type : cfg.type)
      e += tp_energy_one(rod, dynamic, cfg, type, w_target);
  }
  e += tp_gravity_floor_energy(rod, cfg, constraints, nullptr);
  if (constraints)
    e += constraints->proj_energy(rod);
  return e;
}

struct tp_curvature_propose {
  tp_line_search_result ls{};
  std::vector<vec3> displacement; ///< α_accepted · d
  std::vector<vec3> direction;    ///< search direction d (peak-norm)
  /// First collision time along direction. Line search starts at 2/3 of this.
  real tau_max = 0.0;
  real propose_ms = 0.0;
};

/// Fast FNV-1a hash of rod corner count and connectivity so stateful
/// optimizers (L-BFGS / NLCG) automatically reset history on remeshing.
inline uint64_t tp_rod_topology_hash(const asawa::rod::rod &rod) {
  uint64_t h = 14695981039346656037ULL;
  auto mix = [&](uint64_t v) {
    h ^= v;
    h *= 1099511628211ULL;
  };
  const int nc = static_cast<int>(rod.corner_count());
  mix(static_cast<uint64_t>(nc));
  for (int i = 0; i < nc; ++i) {
    const auto ci = asawa::rod::corner_id(i);
    mix(static_cast<uint64_t>(static_cast<uint32_t>(static_cast<int>(rod.prev(ci)))));
    mix(static_cast<uint64_t>(static_cast<uint32_t>(static_cast<int>(rod.next(ci)))));
  }
  return h;
}

/// Evaluate raw (Euclidean) gradient `g_raw` and return an inverse-metric
/// preconditioner `H0^{-1}` (Sobolev MG when single-kernel sobolev/cyclide;
/// identity otherwise) usable by `numeric::first_order_stepper`.
inline std::function<vecX(const vecX &)> tp_eval_raw_grad_and_precond(
    asawa::rod::rod &rod, const asawa::rod::dynamic &dynamic,
    const tangent_point_solver_config &cfg,
    sobolev_constraint_solver *constraints,
    const cyclide_rod_detail::willmore_target *w_target,
    std::vector<vec3> &g_raw_out) {
  const real eps = dynamic._Cc;
  const tangent_point_type primary = tp_primary_type(cfg);

  if (cfg.type.size() <= 1 && primary == tangent_point_type::sobolev) {
    const auto scfg = effective_sobolev_cfg(cfg);
    sobolev_tp_rhs rhs = sobolev_tp_energy_grad(rod, dynamic, scfg);
    tp_gravity_floor_energy(rod, cfg, constraints, &rhs.f);
    g_raw_out = rhs.f;
    const real l0 = rhs.l0;
    if (constraints && !constraints->empty()) {
      return [&rod, constraints, scfg, l0](const vecX &v) -> vecX {
        const auto vv = numeric::unpack_vec3(v);
        return numeric::pack_vec3(
            constraints->project_gradient(rod, vv, scfg, l0));
      };
    }
    auto mg_ctx = std::make_shared<sobolev_mg_context>(
        build_sobolev_mg_context(rod, scfg, l0, std::move(rhs.cov)));
    return [mg_ctx](const vecX &v) -> vecX {
      const auto vv = numeric::unpack_vec3(v);
      return numeric::pack_vec3(sobolev_mg_solve_with_context(*mg_ctx, vv));
    };
  }

  if (cfg.type.size() <= 1 && primary == tangent_point_type::cyclide) {
    g_raw_out = cyclide_rod_detail::eval_raw_grad(rod, cfg.cyclide);
    if (cyclide_rod_detail::willmore_force_active(cfg.cyclide)) {
      if (w_target) {
        cyclide_rod_detail::accumulate_willmore(rod, *w_target, cfg.cyclide,
                                                &g_raw_out);
      } else {
        const auto wt_local =
            cyclide_rod_detail::build_willmore_target(rod, cfg.cyclide);
        cyclide_rod_detail::accumulate_willmore(rod, wt_local, cfg.cyclide,
                                                &g_raw_out);
      }
    }
    tp_gravity_floor_energy(rod, cfg, constraints, &g_raw_out);
    if (!cfg.cyclide.use_sobolev_mg) {
      return {};
    }
    const auto scfg = effective_sobolev_cfg(cfg);
    const real l0 = scfg.l0 * eps;
    auto build_hook = [&](sobolev_mg_hook &t_hook) -> const sobolev_mg_hook * {
      if (cfg.cyclide.use_derived_sobolev) {
        t_hook.build_level_state = &cyclide_rod_detail::build_level_state;
        t_hook.metric_ctx = const_cast<cyclide_force_config *>(&cfg.cyclide);
        return &t_hook;
      }
      if (cfg.cyclide.use_tensor_mg) {
        t_hook.build_edge_metric = &cyclide_rod_detail::build_tensor_edge_metrics;
        t_hook.metric_ctx = const_cast<cyclide_force_config *>(&cfg.cyclide);
        return &t_hook;
      }
      return nullptr;
    };

    if (constraints && !constraints->empty()) {
      return [&rod, constraints, scfg, l0, cfg, w_target,
              build_hook](const vecX &v) -> vecX {
        cyclide_rod_detail::willmore_target wt_local;
        const cyclide_rod_detail::willmore_target *wt_active = w_target;
        if (!wt_active && cyclide_rod_detail::willmore_force_active(cfg.cyclide)) {
          wt_local = cyclide_rod_detail::build_willmore_target(rod, cfg.cyclide);
          wt_active = &wt_local;
        }
        struct wt_scope_guard {
          const rod_loop_detail::willmore_target *prev = nullptr;
          explicit wt_scope_guard(const rod_loop_detail::willmore_target *cur)
              : prev(rod_loop_detail::active_willmore_target()) {
            rod_loop_detail::active_willmore_target() = cur;
          }
          ~wt_scope_guard() { rod_loop_detail::active_willmore_target() = prev; }
        } wt_guard(wt_active);
        sobolev_mg_hook t_hook;
        const sobolev_mg_hook *hook_ptr = build_hook(t_hook);
        const auto vv = numeric::unpack_vec3(v);
        return numeric::pack_vec3(
            constraints->project_gradient(rod, vv, scfg, l0, hook_ptr));
      };
    }

    cyclide_rod_detail::willmore_target wt_local;
    const cyclide_rod_detail::willmore_target *wt_active = w_target;
    if (!wt_active && cyclide_rod_detail::willmore_force_active(cfg.cyclide)) {
      wt_local = cyclide_rod_detail::build_willmore_target(rod, cfg.cyclide);
      wt_active = &wt_local;
    }
    struct wt_scope_guard {
      const rod_loop_detail::willmore_target *prev = nullptr;
      explicit wt_scope_guard(const rod_loop_detail::willmore_target *cur)
          : prev(rod_loop_detail::active_willmore_target()) {
        rod_loop_detail::active_willmore_target() = cur;
      }
      ~wt_scope_guard() { rod_loop_detail::active_willmore_target() = prev; }
    } wt_guard(wt_active);
    sobolev_mg_hook t_hook;
    const sobolev_mg_hook *hook_ptr = build_hook(t_hook);
    auto mg_ctx = std::make_shared<sobolev_mg_context>(
        hook_ptr ? build_sobolev_mg_context(rod, scfg, l0, {}, *hook_ptr)
                 : build_sobolev_mg_context(rod, scfg, l0));
    return [mg_ctx](const vecX &v) -> vecX {
      const auto vv = numeric::unpack_vec3(v);
      return numeric::pack_vec3(sobolev_mg_solve_with_context(*mg_ctx, vv));
    };
  }

  if (cfg.type.size() <= 1 && primary == tangent_point_type::conformal) {
    g_raw_out = conformal_rod_detail::eval_raw_grad(rod, cfg.conformal);
    tp_gravity_floor_energy(rod, cfg, constraints, &g_raw_out);
    if (!cfg.conformal.use_sobolev_mg)
      return {};
    const auto scfg = effective_sobolev_cfg(cfg);
    const real l0 = scfg.l0 * eps;
    const bool use_hook =
        conformal_rod_detail::needs_level_state_hook(cfg.conformal);
    if (constraints && !constraints->empty()) {
      return [&rod, constraints, scfg, l0, cfg, use_hook](const vecX &v) -> vecX {
        sobolev_mg_hook c_hook;
        const sobolev_mg_hook *hook_ptr = nullptr;
        if (use_hook) {
          c_hook.build_level_state = &conformal_rod_detail::build_level_state;
          c_hook.metric_ctx =
              const_cast<conformal_force_config *>(&cfg.conformal);
          hook_ptr = &c_hook;
        }
        const auto vv = numeric::unpack_vec3(v);
        return numeric::pack_vec3(
            constraints->project_gradient(rod, vv, scfg, l0, hook_ptr));
      };
    }
    sobolev_mg_hook c_hook;
    const sobolev_mg_hook *hook_ptr = nullptr;
    if (use_hook) {
      c_hook.build_level_state = &conformal_rod_detail::build_level_state;
      c_hook.metric_ctx =
          const_cast<conformal_force_config *>(&cfg.conformal);
      hook_ptr = &c_hook;
    }
    auto mg_ctx = std::make_shared<sobolev_mg_context>(
        hook_ptr ? build_sobolev_mg_context(rod, scfg, l0, {}, *hook_ptr)
                 : build_sobolev_mg_context(rod, scfg, l0));
    return [mg_ctx](const vecX &v) -> vecX {
      const auto vv = numeric::unpack_vec3(v);
      return numeric::pack_vec3(sobolev_mg_solve_with_context(*mg_ctx, vv));
    };
  }

  g_raw_out = tp_grad_energy(rod, dynamic, cfg, constraints, w_target);
  return {};
}

/// Descent direction, then collision time, then energy search.
/// Repulsive Curves §5.4: τ_max is the first collision along the step, and
/// backtracking starts at (2/3) τ_max so the accepted step stays in the
/// same isotopy class.
inline tp_curvature_propose
tp_propose_curvature_step(asawa::rod::rod &rod,
                          const asawa::rod::dynamic &dynamic,
                          const tangent_point_solver_config &cfg,
                          sobolev_constraint_solver *constraints = nullptr,
                          numeric::first_order_stepper *stepper = nullptr) {
  using clock = std::chrono::steady_clock;
  const auto t0 = clock::now();

  tp_curvature_propose out;
  const tp_line_search_config &ls_cfg = cfg.line_search;

  bool need_cyclide_willmore = false;
  if (cyclide_rod_detail::willmore_force_active(cfg.cyclide)) {
    for (tangent_point_type t : cfg.type) {
      if (t == tangent_point_type::cyclide) {
        need_cyclide_willmore = true;
        break;
      }
    }
  }
  cyclide_rod_detail::willmore_target wt_frozen;
  const cyclide_rod_detail::willmore_target *wt_ptr = nullptr;
  if (need_cyclide_willmore) {
    wt_frozen = cyclide_rod_detail::build_willmore_target(rod, cfg.cyclide);
    wt_ptr = &wt_frozen;
  }

  if (constraints)
    constraints->prepare_step(rod);

  std::vector<vec3> g;
  if (stepper != nullptr &&
      cfg.optimizer.method != numeric::optimizer_method::steepest) {
    const auto precond = tp_eval_raw_grad_and_precond(
        rod, dynamic, cfg, constraints, wt_ptr, g);
    const vecX x_vec = numeric::pack_vec3(rod.x());
    const vecX g_vec = numeric::pack_vec3(g);
    const vecX d_vec = stepper->propose_direction(
        x_vec, g_vec, precond, tp_rod_topology_hash(rod), cfg.optimizer);
    out.direction = numeric::unpack_vec3(d_vec);
  } else {
    g = tp_grad_energy(rod, dynamic, cfg, constraints, wt_ptr);
    out.direction.resize(g.size());
    for (size_t i = 0; i < g.size(); ++i)
      out.direction[i] = -g[i];
  }
  const size_t n = std::min(g.size(), out.direction.size());
  tp_peak_normalize(out.direction);

  const std::vector<vec3> x0 = rod.x();
  const real E0 = tp_energy(rod, dynamic, cfg, constraints, wt_ptr);
  out.ls.E0 = E0;
  out.ls.E_tp0 = E0;
  out.ls.g_d = tp_field_dot(g, out.direction);

  auto eval_E = [&](real alpha) -> real {
    for (size_t i = 0; i < n; ++i)
      rod.x()[i] = x0[i] + alpha * out.direction[i];
    rod._update_frames();
    const real E = tp_energy(rod, dynamic, cfg, constraints, wt_ptr);
    for (size_t i = 0; i < n; ++i)
      rod.x()[i] = x0[i];
    rod._update_frames();
    return E;
  };

  // Geometric collision time along the unit-peak direction. The neighborhood
  // (cfl_frac, envelope, gate, chain skip, tube radius) is the query.
  // dt_max / dt_min / dx_max are apply-loop clamps, not a contact time:
  // a ray that never hits falls through to the trust cap.
  ccd_config ccd = cfg.ccd;
  ccd.dt_min = 0.0;
  ccd.dt_max = 0.0;
  ccd.dx_max = 0.0;
  ccd.neighborhood.dt_min = 0.0;
  ccd.neighborhood.dt_max = 0.0;
  cfl_neighborhood_result hit;
  ccd_velocity(rod, out.direction, ccd, &hit);
  // Trust cap is a live-edge CFL displacement bound (scales with current rod.lavg(),
  // unlike geometric energy/field kernels which use fixed dynamic._Cc).
  const real trust = tp_probe_length(rod.lavg(), ls_cfg);
  const real ray_cap =
      (trust > real(0)) ? trust : std::max(rod.lavg(), real(1e-3));
  const rod_edge_ccd_result edge_hit =
      rod_edge_edge_ray_toi(rod, out.direction, ray_cap);

  const real tau_hit = hit.dt_pre_clamp;
  real tau_best = std::numeric_limits<real>::infinity();
  if (tau_hit > real(0) && std::isfinite(tau_hit) &&
      hit.limiting != cfl_limit_term::none) {
    tau_best = std::min(tau_best, tau_hit);
  }
  if (edge_hit.hit && edge_hit.toi >= real(0) && std::isfinite(edge_hit.toi)) {
    tau_best = std::min(tau_best, edge_hit.toi);
  }

  real alpha0 = trust;
  if (std::isfinite(tau_best)) {
    // Yu, Schumacher, Crane, Repulsive Curves, §5.4.
    out.tau_max = tau_best;
    alpha0 = (real(2) / real(3)) * tau_best;
    if (trust > real(0) && alpha0 > trust)
      alpha0 = trust;
  } else {
    out.tau_max = 0.0;
  }
  out.ls = tp_best_energy_line_search(E0, alpha0, eval_E, ls_cfg);
  out.ls.E_tp0 = E0;
  out.ls.g_d = tp_field_dot(g, out.direction);
  out.displacement = tp_scaled_direction(out.direction, out.ls.alpha);

  out.propose_ms =
      real(std::chrono::duration<double, std::milli>(clock::now() - t0).count());
  return out;
}

} // namespace duchamp
} // namespace gaudi

#endif // GAUDI_DUCHAMP_TP_ENERGIES_HPP
