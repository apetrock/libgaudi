#pragma once

/// Discrete O'Hara / Kusner–Sullivan Möbius energy on polygonal knots.
///
///   E = Σ_{i≠j} (1/|p_i−p_j|² − 1/d(i,j)²) w_i w_j
///
/// with d the shorter arc length on the component and w half-sum edge masses.
/// When `n0 > 0` (two equal components), cross pairs use only 1/|p_i−p_j|².
/// Continuum cousin: Doyle–Schramm ∬(1−cos φ)/|x−y|².
///
/// Sympy: `scripts/sympy/mobius_knot_energy.py`. MATH.md 18.9.
///
/// Regularizer knobs (`mobius_kind`). With `bh_eps > 0` the step is O(N log N)
/// for energy / forces / Douglas-diag (no dense N×N LDLT). Gap scan is still
/// dense O(N²). Dense oracles when `bh_eps ≤ 0` (LDLT Douglas = O(N³)).
///   - `ks`     — equal-arc ⇒ arc constant ⇒ BH chord
///   - `cosine` — BH `(1−cos φ)/r²` (mean-tangent far field)
///   - `chord`  — BH `1/r²`

#include "gaudi/albers/lie_contact_lift_energy.hpp"
#include "gaudi/albers/lie_sphere.hpp"
#include "gaudi/albers/lie_sphere_tree.hpp"
#include "gaudi/common.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace gaudi {
namespace albers {

enum class mobius_kind {
  ks = 0,     ///< O'Hara / Kusner–Sullivan
  cosine = 1, ///< Doyle–Schramm conformal angle
  chord = 2,  ///< chord barrier only (equal-arc KS)
};

inline std::vector<vec6> mobius_point_spheres(const std::vector<vec3> &x) {
  std::vector<vec6> S(x.size());
  for (size_t i = 0; i < x.size(); ++i)
    S[i] = lie_point(x[i]);
  return S;
}

// Forward decls — BH force / Douglas sit above the dense oracles they call.
inline void mobius_component_meta(int i, int n, int n0, int &c0, int &m,
                                  int &ii);
inline void mobius_edge_len_grad(const std::vector<vec3> &x, int a, int b,
                                 std::vector<vec3> &g, real scale);
inline std::vector<vec3> mobius_chord_grad(const std::vector<vec3> &x,
                                           int n0 = 0, int skip_adjacent = 1,
                                           real p = real(2));

inline real mobius_edge_weight(const std::vector<vec3> &x, int i, int n0) {
  const int n = static_cast<int>(x.size());
  if (n0 > 0) {
    const int c0 = i < n0 ? 0 : n0;
    const int m = n0;
    const int ii = i - c0;
    const int im = c0 + (ii - 1 + m) % m;
    const int ip = c0 + (ii + 1) % m;
    return real(0.5) * ((x[static_cast<size_t>(i)] - x[static_cast<size_t>(im)]).norm() +
                        (x[static_cast<size_t>(ip)] - x[static_cast<size_t>(i)]).norm());
  }
  const int im = (i - 1 + n) % n;
  const int ip = (i + 1) % n;
  return real(0.5) * ((x[static_cast<size_t>(i)] - x[static_cast<size_t>(im)]).norm() +
                      (x[static_cast<size_t>(ip)] - x[static_cast<size_t>(i)]).norm());
}

/// Shorter arc length between `i` and `j` on the same component; 0 if i==j.
inline real mobius_arc_distance(const std::vector<vec3> &x, int i, int j,
                                int n0) {
  if (i == j)
    return real(0);
  const int n = static_cast<int>(x.size());
  int c0 = 0, m = n;
  if (n0 > 0) {
    if ((i < n0) != (j < n0))
      return std::numeric_limits<real>::infinity();
    c0 = i < n0 ? 0 : n0;
    m = n0;
    i -= c0;
    j -= c0;
  }
  real total = 0, forward = 0;
  for (int k = 0; k < m; ++k) {
    const int a = c0 + k;
    const int b = c0 + (k + 1) % m;
    total +=
        (x[static_cast<size_t>(b)] - x[static_cast<size_t>(a)]).norm();
  }
  for (int k = i; k != j; k = (k + 1) % m) {
    const int a = c0 + k;
    const int b = c0 + (k + 1) % m;
    forward +=
        (x[static_cast<size_t>(b)] - x[static_cast<size_t>(a)]).norm();
  }
  return std::min(forward, total - forward);
}

inline bool mobius_pair_skip(int i, int j, int n, int skip_adjacent, int n0) {
  if (skip_adjacent <= 0 || i == j)
    return i == j;
  if (n0 > 0) {
    if ((i < n0) != (j < n0))
      return false;
    const int ii = i < n0 ? i : i - n0;
    const int jj = j < n0 ? j : j - n0;
    const int d = std::min(std::abs(jj - ii), n0 - std::abs(jj - ii));
    return d <= skip_adjacent;
  }
  const int d = std::min(std::abs(j - i), n - std::abs(j - i));
  return d <= skip_adjacent;
}

/// Dense Kusner–Sullivan Möbius energy (full i≠j double-count convention).
inline real mobius_knot_energy(const std::vector<vec3> &x, int n0 = 0,
                               int skip_adjacent = 1) {
  const int n = static_cast<int>(x.size());
  if (n < 3)
    return real(0);
  std::vector<real> w(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    w[static_cast<size_t>(i)] = mobius_edge_weight(x, i, n0);

  real E = 0;
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      if (mobius_pair_skip(i, j, n, skip_adjacent, n0))
        continue;
      const real rij2 =
          (x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)]).squaredNorm();
      if (rij2 < real(1e-30))
        continue;
      const real wij = w[static_cast<size_t>(i)] * w[static_cast<size_t>(j)];
      const bool same = n0 <= 0 || ((i < n0) == (j < n0));
      if (same) {
        const real dij = mobius_arc_distance(x, i, j, n0);
        if (!(dij > real(1e-14)) || !std::isfinite(dij))
          continue;
        E += (real(1) / rij2 - real(1) / (dij * dij)) * wij;
      } else {
        E += (real(1) / rij2) * wij;
      }
    }
  }
  return real(2) * E;
}

/// `r^p` from `r²` (`p=2` ⇒ `rij2`).
inline real mobius_chord_rp(real rij2, real p) {
  if (p == real(2))
    return rij2;
  return std::pow(rij2, real(0.5) * p);
}

/// Chord repulsion `2 Σ_{i<j} w_i w_j / |x_i−x_j|^p` (KS without arc).
/// `p=2` classical; `p=4` steeper wall (harder to unkink / tunnel).
inline real mobius_chord_energy_dense(const std::vector<vec3> &x, int n0 = 0,
                                      int skip_adjacent = 1, real p = real(2)) {
  const int n = static_cast<int>(x.size());
  if (n < 3)
    return real(0);
  p = std::max(p, real(1));
  std::vector<real> w(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    w[static_cast<size_t>(i)] = mobius_edge_weight(x, i, n0);
  real E = 0;
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      if (mobius_pair_skip(i, j, n, skip_adjacent, n0))
        continue;
      const real rij2 =
          (x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)]).squaredNorm();
      if (rij2 < real(1e-30))
        continue;
      E += w[static_cast<size_t>(i)] * w[static_cast<size_t>(j)] /
           mobius_chord_rp(rij2, p);
    }
  }
  return real(2) * E;
}

/// cos φ for the two circles through i,j tangent at each end (central diffs).
inline real mobius_conformal_cos(const std::vector<vec3> &x, int i, int j,
                                 int n0) {
  const int n = static_cast<int>(x.size());
  auto tangent_at = [&](int k) -> vec3 {
    if (n0 > 0) {
      const int c0 = k < n0 ? 0 : n0;
      const int m = n0;
      const int kk = k - c0;
      const int im = c0 + (kk - 1 + m) % m;
      const int ip = c0 + (kk + 1) % m;
      vec3 t = x[static_cast<size_t>(ip)] - x[static_cast<size_t>(im)];
      const real nn = t.norm();
      return nn > real(1e-15) ? (t / nn).eval() : vec3(1, 0, 0);
    }
    const int im = (k - 1 + n) % n;
    const int ip = (k + 1) % n;
    vec3 t = x[static_cast<size_t>(ip)] - x[static_cast<size_t>(im)];
    const real nn = t.norm();
    return nn > real(1e-15) ? (t / nn).eval() : vec3(1, 0, 0);
  };
  const vec3 Ti = tangent_at(i), Tj = tangent_at(j);
  const vec3 d = x[static_cast<size_t>(j)] - x[static_cast<size_t>(i)];
  const real d2 = d.squaredNorm();
  if (d2 < real(1e-30))
    return real(1);
  return real(2) * d.dot(Ti) * d.dot(Tj) / d2 - Ti.dot(Tj);
}

/// Doyle–Schramm cosine form `2 Σ (1−cos φ)/r² w_i w_j` (no arc integral).
inline real mobius_cosine_energy(const std::vector<vec3> &x, int n0 = 0,
                                 int skip_adjacent = 1) {
  const int n = static_cast<int>(x.size());
  if (n < 3)
    return real(0);
  std::vector<real> w(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    w[static_cast<size_t>(i)] = mobius_edge_weight(x, i, n0);
  real E = 0;
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      if (mobius_pair_skip(i, j, n, skip_adjacent, n0))
        continue;
      const real rij2 =
          (x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)]).squaredNorm();
      if (rij2 < real(1e-30))
        continue;
      const real c = std::clamp(mobius_conformal_cos(x, i, j, n0), real(-1),
                                real(1));
      E += (real(1) - c) / rij2 * w[static_cast<size_t>(i)] *
           w[static_cast<size_t>(j)];
    }
  }
  return real(2) * E;
}

/// Arc counterterm `2 Σ_{i<j, same} w_i w_j / d(i,j)²` (KS regularizer alone).
inline real mobius_arc_energy_dense(const std::vector<vec3> &x, int n0 = 0,
                                    int skip_adjacent = 1) {
  const int n = static_cast<int>(x.size());
  if (n < 3)
    return real(0);
  std::vector<real> w(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    w[static_cast<size_t>(i)] = mobius_edge_weight(x, i, n0);
  real E = 0;
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      if (mobius_pair_skip(i, j, n, skip_adjacent, n0))
        continue;
      const bool same = n0 <= 0 || ((i < n0) == (j < n0));
      if (!same)
        continue;
      const real dij = mobius_arc_distance(x, i, j, n0);
      if (!(dij > real(1e-14)) || !std::isfinite(dij))
        continue;
      E += w[static_cast<size_t>(i)] * w[static_cast<size_t>(j)] /
           (dij * dij);
    }
  }
  return real(2) * E;
}

/// Cosine correction `2 Σ w_i w_j cosφ / r²` so
/// `E_cosine = E_chord − E_cos_corr` (Doyle–Schramm split for BH).
inline real mobius_cosine_corr_dense(const std::vector<vec3> &x, int n0 = 0,
                                     int skip_adjacent = 1) {
  const int n = static_cast<int>(x.size());
  if (n < 3)
    return real(0);
  std::vector<real> w(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    w[static_cast<size_t>(i)] = mobius_edge_weight(x, i, n0);
  real E = 0;
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      if (mobius_pair_skip(i, j, n, skip_adjacent, n0))
        continue;
      const real rij2 =
          (x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)]).squaredNorm();
      if (rij2 < real(1e-30))
        continue;
      const real c = std::clamp(mobius_conformal_cos(x, i, j, n0), real(-1),
                                real(1));
      E += c / rij2 * w[static_cast<size_t>(i)] * w[static_cast<size_t>(j)];
    }
  }
  return real(2) * E;
}

/// Central-difference unit tangents (same stencil as `mobius_conformal_cos`).
inline std::vector<vec3> mobius_tangents(const std::vector<vec3> &x,
                                         int n0 = 0) {
  const int n = static_cast<int>(x.size());
  std::vector<vec3> T(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    if (n0 > 0) {
      const int c0 = i < n0 ? 0 : n0;
      const int m = n0;
      const int ii = i - c0;
      const int im = c0 + (ii - 1 + m) % m;
      const int ip = c0 + (ii + 1) % m;
      vec3 t = x[static_cast<size_t>(ip)] - x[static_cast<size_t>(im)];
      const real nn = t.norm();
      T[static_cast<size_t>(i)] =
          nn > real(1e-15) ? (t / nn).eval() : vec3(1, 0, 0);
    } else {
      const int im = (i - 1 + n) % n;
      const int ip = (i + 1) % n;
      vec3 t = x[static_cast<size_t>(ip)] - x[static_cast<size_t>(im)];
      const real nn = t.norm();
      T[static_cast<size_t>(i)] =
          nn > real(1e-15) ? (t / nn).eval() : vec3(1, 0, 0);
    }
  }
  return T;
}

inline real mobius_conformal_cos_from_T(const vec3 &Ti, const vec3 &Tj,
                                        const vec3 &d) {
  const real d2 = d.squaredNorm();
  if (d2 < real(1e-30))
    return real(1);
  return real(2) * d.dot(Ti) * d.dot(Tj) / d2 - Ti.dot(Tj);
}

/// Mass-weighted COM / tangent / AABB pyramids on an existing tree order.
inline void mobius_tree_xt_pyramids(const lie_sphere_tree &tree,
                                   const std::vector<vec3> &x,
                                   const std::vector<vec3> &T,
                                   std::vector<vec3> &x_sum,
                                   std::vector<vec3> &T_sum,
                                   std::vector<vec3> &x_min,
                                   std::vector<vec3> &x_max) {
  const index_t n = static_cast<index_t>(tree.indices_.size());
  const real inf = std::numeric_limits<real>::infinity();
  std::vector<vec3> leaf_xm(static_cast<size_t>(n), vec3::Zero());
  std::vector<vec3> leaf_Tm(static_cast<size_t>(n), vec3::Zero());
  std::vector<vec3> leaf_lo(static_cast<size_t>(n)), leaf_hi(static_cast<size_t>(n));
  for (index_t k = 0; k < n; ++k) {
    const index_t prim = tree.get_index(static_cast<size_t>(k));
    const real m = tree.leaf_mass(k);
    const vec3 &p = x[static_cast<size_t>(prim)];
    leaf_xm[static_cast<size_t>(k)] = m * p;
    leaf_Tm[static_cast<size_t>(k)] = m * T[static_cast<size_t>(prim)];
    leaf_lo[static_cast<size_t>(k)] = p;
    leaf_hi[static_cast<size_t>(k)] = p;
  }
  x_sum = arp::build_pyramid(
      leaf_xm, tree.internal_nodes_, tree.leaf_nodes_,
      [](const vec3 &a, const vec3 &b) -> vec3 { return a + b; }, vec3::Zero());
  T_sum = arp::build_pyramid(
      leaf_Tm, tree.internal_nodes_, tree.leaf_nodes_,
      [](const vec3 &a, const vec3 &b) -> vec3 { return a + b; }, vec3::Zero());
  x_min = arp::build_pyramid(
      leaf_lo, tree.internal_nodes_, tree.leaf_nodes_,
      [](const vec3 &a, const vec3 &b) -> vec3 { return a.cwiseMin(b); },
      vec3::Constant(inf));
  x_max = arp::build_pyramid(
      leaf_hi, tree.internal_nodes_, tree.leaf_nodes_,
      [](const vec3 &a, const vec3 &b) -> vec3 { return a.cwiseMax(b); },
      vec3::Constant(-inf));
}

/// Euclidean Barnes–Hut MAC for chord `1/r²`: accept far iff
/// `½‖diag(AABB)‖ < θ · |x_i − COM|`. Lie contact MAC is wrong here — it
/// lumps long-range Euclidean near-misses that still need the wall.
inline bool mobius_eucl_mac(const vec3 &xi, const vec3 &c, const vec3 &bmin,
                            const vec3 &bmax, real theta) {
  if (theta <= real(0))
    return false;
  const real extent = real(0.5) * (bmax - bmin).norm();
  const real d = (xi - c).norm();
  if (!(d > real(1e-15)))
    return false;
  return extent < theta * d;
}

/// Tree walk with Euclidean size/distance opening (Möbius / chord kernels).
template <class OnFar, class OnLeaf>
void traverse_mobius_eucl(const lie_sphere_tree &tree, index_t /*query_id*/,
                          const vec3 &xi, const std::vector<vec3> &x_sum,
                          const std::vector<vec3> &x_min,
                          const std::vector<vec3> &x_max, real bh_eps,
                          OnFar &&on_far, OnLeaf &&on_leaf) {
  const auto &internal_nodes = tree.internal_nodes_;
  if (internal_nodes.empty()) {
    if (!tree.indices_.empty())
      on_leaf(0, tree.get_index(0));
    return;
  }
  arp::small_stack<index_t, 128> stack;
  stack.push_back(0);
  while (!stack.empty()) {
    const index_t node_id = stack.back();
    stack.pop_back();
    const auto &node = internal_nodes[static_cast<size_t>(node_id)];
    if (node.split == arp::UNULL)
      continue;
    const real M = tree.mass(node_id);
    const vec3 c =
        M > real(0) ? (x_sum[static_cast<size_t>(node_id)] / M).eval()
                    : vec3::Zero();
    if (mobius_eucl_mac(xi, c, x_min[static_cast<size_t>(node_id)],
                        x_max[static_cast<size_t>(node_id)], bh_eps)) {
      on_far(node_id);
      continue;
    }
    if (arp::left_leaf(node))
      on_leaf(node.start, tree.get_index(static_cast<size_t>(node.start)));
    else
      stack.push_back(node.split);
    if (arp::right_leaf(node))
      on_leaf(node.end, tree.get_index(static_cast<size_t>(node.end)));
    else
      stack.push_back(node.split + 1);
  }
}

/// Barnes–Hut chord `1/r^p` with Euclidean size/distance MAC.
/// Leaf terms match `mobius_chord_energy_dense`. `bh_eps ≤ 0` → dense exact.
inline real mobius_chord_energy_bh(const std::vector<vec3> &x, int n0 = 0,
                                   int skip_adjacent = 1,
                                   real bh_eps = real(0),
                                   real eps = real(1e-4),
                                   bool use_quad = true, real p = real(2)) {
  if (bh_eps <= real(0))
    return mobius_chord_energy_dense(x, n0, skip_adjacent, p);

  const int n = static_cast<int>(x.size());
  if (n == 0)
    return real(0);
  p = std::max(p, real(1));
  std::vector<real> mass(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    mass[static_cast<size_t>(i)] = mobius_edge_weight(x, i, n0);
  const auto S = mobius_point_spheres(x);
  std::vector<vec6> P(static_cast<size_t>(n), vec6::Zero());
  const lie_sphere_tree tree = *lie_sphere_tree::create(S, P, mass);
  std::vector<vec3> x_sum, T_sum, x_min, x_max;
  mobius_tree_xt_pyramids(tree, x, mobius_tangents(x, n0), x_sum, T_sum, x_min,
                          x_max);
  (void)eps;
  (void)use_quad;

  real E = 0;
  for (int i = 0; i < n; ++i) {
    real acc = 0;
    const real w_i = mass[static_cast<size_t>(i)];
    const vec3 &xi = x[static_cast<size_t>(i)];
    traverse_mobius_eucl(
        tree, i, xi, x_sum, x_min, x_max, bh_eps,
        [&](index_t node_id) {
          const real M = tree.mass(node_id);
          if (M <= real(0))
            return;
          const vec3 c = x_sum[static_cast<size_t>(node_id)] / M;
          const real rij2 = (xi - c).squaredNorm();
          if (rij2 < real(1e-30))
            return;
          acc += real(0.5) * w_i * M / mobius_chord_rp(rij2, p);
        },
        [&](index_t /*leaf_id*/, index_t prim) {
          const int j = static_cast<int>(prim);
          if (j == i || mobius_pair_skip(i, j, n, skip_adjacent, n0))
            return;
          if (j > i) {
            const real rij2 = (x[static_cast<size_t>(i)] -
                               x[static_cast<size_t>(j)])
                                  .squaredNorm();
            if (rij2 < real(1e-30))
              return;
            acc += w_i * mass[static_cast<size_t>(j)] /
                   mobius_chord_rp(rij2, p);
          }
        });
    E += acc;
  }
  return real(2) * E;
}

/// Barnes–Hut Doyle–Schramm `(1−cos φ)/r²`. Leaves exact; far uses node COM
/// and mass-weighted mean tangents. `bh_eps ≤ 0` → dense.
inline real mobius_cosine_energy_bh(const std::vector<vec3> &x, int n0 = 0,
                                    int skip_adjacent = 1,
                                    real bh_eps = real(0)) {
  if (bh_eps <= real(0))
    return mobius_cosine_energy(x, n0, skip_adjacent);

  const int n = static_cast<int>(x.size());
  if (n == 0)
    return real(0);
  std::vector<real> mass(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    mass[static_cast<size_t>(i)] = mobius_edge_weight(x, i, n0);
  const auto T = mobius_tangents(x, n0);
  const auto S = mobius_point_spheres(x);
  std::vector<vec6> P(static_cast<size_t>(n), vec6::Zero());
  const lie_sphere_tree tree = *lie_sphere_tree::create(S, P, mass);
  std::vector<vec3> x_sum, T_sum, x_min, x_max;
  mobius_tree_xt_pyramids(tree, x, T, x_sum, T_sum, x_min, x_max);

  real E = 0;
  for (int i = 0; i < n; ++i) {
    real acc = 0;
    const real w_i = mass[static_cast<size_t>(i)];
    const vec3 &xi = x[static_cast<size_t>(i)];
    const vec3 &Ti = T[static_cast<size_t>(i)];
    traverse_mobius_eucl(
        tree, i, xi, x_sum, x_min, x_max, bh_eps,
        [&](index_t node_id) {
          const real M = tree.mass(node_id);
          if (M <= real(0))
            return;
          const vec3 c = x_sum[static_cast<size_t>(node_id)] / M;
          vec3 Tj = T_sum[static_cast<size_t>(node_id)] / M;
          const real tn = Tj.norm();
          if (tn > real(1e-15))
            Tj /= tn;
          const vec3 d = c - xi;
          const real rij2 = d.squaredNorm();
          if (rij2 < real(1e-30))
            return;
          const real cphi = std::clamp(
              mobius_conformal_cos_from_T(Ti, Tj, d), real(-1), real(1));
          acc += real(0.5) * w_i * M * (real(1) - cphi) / rij2;
        },
        [&](index_t /*leaf_id*/, index_t prim) {
          const int j = static_cast<int>(prim);
          if (j == i || mobius_pair_skip(i, j, n, skip_adjacent, n0))
            return;
          if (j > i) {
            const vec3 d = x[static_cast<size_t>(j)] - xi;
            const real rij2 = d.squaredNorm();
            if (rij2 < real(1e-30))
              return;
            const real cphi = std::clamp(
                mobius_conformal_cos_from_T(Ti, T[static_cast<size_t>(j)], d),
                real(-1), real(1));
            acc += w_i * mass[static_cast<size_t>(j)] * (real(1) - cphi) /
                   rij2;
          }
        });
    E += acc;
  }
  return real(2) * E;
}

/// BH analytic ∇ of the chord `1/r^p` barrier (weight derivatives included).
inline std::vector<vec3> mobius_chord_grad_bh(const std::vector<vec3> &x,
                                              int n0 = 0,
                                              int skip_adjacent = 1,
                                              real bh_eps = real(0),
                                              real p = real(2)) {
  if (bh_eps <= real(0))
    return mobius_chord_grad(x, n0, skip_adjacent, p);

  const int n = static_cast<int>(x.size());
  std::vector<vec3> g(static_cast<size_t>(n), vec3::Zero());
  if (n < 3)
    return g;
  p = std::max(p, real(1));
  std::vector<real> mass(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    mass[static_cast<size_t>(i)] = mobius_edge_weight(x, i, n0);
  const auto S = mobius_point_spheres(x);
  std::vector<vec6> P(static_cast<size_t>(n), vec6::Zero());
  const lie_sphere_tree tree = *lie_sphere_tree::create(S, P, mass);
  std::vector<vec3> x_sum, T_dummy, x_min, x_max;
  mobius_tree_xt_pyramids(tree, x, mobius_tangents(x, n0), x_sum, T_dummy,
                          x_min, x_max);

  auto accum_weight = [&](int v, real scale) {
    int c0, m, vv;
    mobius_component_meta(v, n, n0, c0, m, vv);
    const int im = c0 + (vv - 1 + m) % m;
    const int ip = c0 + (vv + 1) % m;
    mobius_edge_len_grad(x, im, v, g, real(0.5) * scale);
    mobius_edge_len_grad(x, v, ip, g, real(0.5) * scale);
  };

  for (int i = 0; i < n; ++i) {
    const real w_i = mass[static_cast<size_t>(i)];
    const vec3 &xi = x[static_cast<size_t>(i)];
    traverse_mobius_eucl(
        tree, i, xi, x_sum, x_min, x_max, bh_eps,
        [&](index_t node_id) {
          const real M = tree.mass(node_id);
          if (M <= real(0))
            return;
          const vec3 c = x_sum[static_cast<size_t>(node_id)] / M;
          const vec3 d = xi - c;
          const real rij2 = d.squaredNorm();
          if (rij2 < real(1e-30))
            return;
          // ∂ of BH far term `wi M / r^p` (½-gather × outer 2).
          const real rp = mobius_chord_rp(rij2, p);
          const real wijM = w_i * M;
          g[static_cast<size_t>(i)] +=
              wijM * ((-p) * d) / (rp * rij2);
          accum_weight(i, M / rp);
        },
        [&](index_t /*leaf_id*/, index_t prim) {
          const int j = static_cast<int>(prim);
          if (j == i || mobius_pair_skip(i, j, n, skip_adjacent, n0))
            return;
          if (j > i) {
            const vec3 dvec =
                x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)];
            const real rij2 = dvec.squaredNorm();
            if (rij2 < real(1e-30))
              return;
            const real wij = w_i * mass[static_cast<size_t>(j)];
            const real rp = mobius_chord_rp(rij2, p);
            // E = 2 Σ wij/r^p ⇒ ∂/∂xi = −2p wij d / r^{p+2}
            const vec3 f = (real(-2) * p * wij) * dvec / (rp * rij2);
            g[static_cast<size_t>(i)] += f;
            g[static_cast<size_t>(j)] -= f;
            accum_weight(i, real(2) / rp * mass[static_cast<size_t>(j)]);
            accum_weight(j, real(2) / rp * w_i);
          }
        });
  }
  return g;
}

/// BH row-diagonal Douglas: `δ_i = g_i / (A_ii + reg)` with
/// `A_ii = Σ_j μ_ij`, `μ = w_i w_j / |⟨σ_i,σ_j⟩|` gathered on the tree.
/// Avoids dense N×N + LDLT (O(N³)).
inline std::vector<vec3>
lie_douglas_diag_direction(const std::vector<vec3> &x,
                           const std::vector<vec3> &grad, int n0 = 0,
                           int skip_adjacent = 1, real bh_eps = real(0.5),
                           real reg = real(1e-8)) {
  const int n = static_cast<int>(x.size());
  std::vector<vec3> delta(static_cast<size_t>(n), vec3::Zero());
  if (n == 0)
    return delta;

  std::vector<real> mass(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    mass[static_cast<size_t>(i)] = mobius_edge_weight(x, i, n0);
  const auto S = mobius_point_spheres(x);
  std::vector<vec6> P(static_cast<size_t>(n), vec6::Zero());
  const lie_sphere_tree tree = *lie_sphere_tree::create(S, P, mass);
  std::vector<vec3> x_sum, T_dummy, x_min, x_max;
  mobius_tree_xt_pyramids(tree, x, mobius_tangents(x, n0), x_sum, T_dummy,
                          x_min, x_max);

  std::vector<real> diag(static_cast<size_t>(n), reg);
  for (int i = 0; i < n; ++i) {
    const real w_i = mass[static_cast<size_t>(i)];
    const vec3 &xi = x[static_cast<size_t>(i)];
    traverse_mobius_eucl(
        tree, i, xi, x_sum, x_min, x_max, bh_eps,
        [&](index_t node_id) {
          const real M = tree.mass(node_id);
          if (M <= real(0))
            return;
          const vec3 c = x_sum[static_cast<size_t>(node_id)] / M;
          const real rij2 = (xi - c).squaredNorm();
          if (rij2 < real(1e-30))
            return;
          // μ_lie = 2 wi wj / r² on point spheres.
          diag[static_cast<size_t>(i)] += real(2) * w_i * M / rij2;
        },
        [&](index_t /*leaf_id*/, index_t prim) {
          const int j = static_cast<int>(prim);
          if (j == i || mobius_pair_skip(i, j, n, skip_adjacent, n0))
            return;
          const real rij2 =
              (x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)])
                  .squaredNorm();
          if (rij2 < real(1e-30))
            return;
          diag[static_cast<size_t>(i)] +=
              real(2) * w_i * mass[static_cast<size_t>(j)] / rij2;
        });
  }
  vec3 mean = vec3::Zero();
  for (int i = 0; i < n; ++i) {
    delta[static_cast<size_t>(i)] =
        grad[static_cast<size_t>(i)] / diag[static_cast<size_t>(i)];
    mean += delta[static_cast<size_t>(i)];
  }
  mean /= real(n);
  for (int i = 0; i < n; ++i)
    delta[static_cast<size_t>(i)] -= mean;
  return delta;
}

inline void mobius_component_meta(int i, int n, int n0, int &c0, int &m,
                                  int &ii) {
  if (n0 > 0) {
    c0 = i < n0 ? 0 : n0;
    m = n0;
    ii = i - c0;
    return;
  }
  c0 = 0;
  m = n;
  ii = i;
}

inline void mobius_edge_len_grad(const std::vector<vec3> &x, int a, int b,
                                 std::vector<vec3> &g, real scale) {
  const vec3 d = x[static_cast<size_t>(b)] - x[static_cast<size_t>(a)];
  const real nrm = d.norm();
  if (nrm < real(1e-15))
    return;
  const vec3 u = d / nrm;
  g[static_cast<size_t>(a)] -= scale * u;
  g[static_cast<size_t>(b)] += scale * u;
}

/// Analytic ∇ of `mobius_knot_energy` (same `n0` / skip conventions).
inline std::vector<vec3> mobius_knot_grad(const std::vector<vec3> &x,
                                          int n0 = 0,
                                          int skip_adjacent = 1) {
  const int n = static_cast<int>(x.size());
  std::vector<vec3> g(static_cast<size_t>(n), vec3::Zero());
  if (n < 3)
    return g;

  std::vector<real> w(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    w[static_cast<size_t>(i)] = mobius_edge_weight(x, i, n0);

  auto accum_weight = [&](int v, real scale) {
    int c0, m, vv;
    mobius_component_meta(v, n, n0, c0, m, vv);
    const int im = c0 + (vv - 1 + m) % m;
    const int ip = c0 + (vv + 1) % m;
    mobius_edge_len_grad(x, im, v, g, real(0.5) * scale);
    mobius_edge_len_grad(x, v, ip, g, real(0.5) * scale);
  };

  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      if (mobius_pair_skip(i, j, n, skip_adjacent, n0))
        continue;
      const bool same = n0 <= 0 || ((i < n0) == (j < n0));
      const vec3 dvec =
          x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)];
      const real rij2 = dvec.squaredNorm();
      if (rij2 < real(1e-30))
        continue;
      const real wij =
          w[static_cast<size_t>(i)] * w[static_cast<size_t>(j)];
      real alpha = real(1) / rij2;
      real dij = 0;
      if (same) {
        dij = mobius_arc_distance(x, i, j, n0);
        if (!(dij > real(1e-14)) || !std::isfinite(dij))
          continue;
        alpha -= real(1) / (dij * dij);
      }
      const real pair_scale = real(2) * wij;
      const vec3 d_inv_r2 = real(-2) * dvec / (rij2 * rij2);
      g[static_cast<size_t>(i)] += pair_scale * d_inv_r2;
      g[static_cast<size_t>(j)] -= pair_scale * d_inv_r2;

      if (same) {
        int c0, m, ii, jj;
        mobius_component_meta(i, n, n0, c0, m, ii);
        mobius_component_meta(j, n, n0, c0, m, jj);
        real total = 0;
        for (int k = 0; k < m; ++k) {
          const int a = c0 + k;
          const int b = c0 + (k + 1) % m;
          total += (x[static_cast<size_t>(b)] - x[static_cast<size_t>(a)])
                       .norm();
        }
        real fwd = 0;
        for (int k = ii; k != jj; k = (k + 1) % m) {
          const int a = c0 + k;
          const int b = c0 + (k + 1) % m;
          fwd += (x[static_cast<size_t>(b)] - x[static_cast<size_t>(a)])
                     .norm();
        }
        const bool use_fwd = fwd <= total - fwd + real(1e-15);
        const int start = use_fwd ? ii : jj;
        const int end = use_fwd ? jj : ii;
        const real d_alpha_dd = real(2) / (dij * dij * dij);
        for (int k = start; k != end; k = (k + 1) % m) {
          const int a = c0 + k;
          const int b = c0 + (k + 1) % m;
          mobius_edge_len_grad(x, a, b, g, pair_scale * d_alpha_dd);
        }
      }

      accum_weight(i, real(2) * alpha * w[static_cast<size_t>(j)]);
      accum_weight(j, real(2) * alpha * w[static_cast<size_t>(i)]);
    }
  }
  return g;
}

/// Dense Douglas `H^{1/2}` search direction: solve `A δ = g` with pair measure
/// `μ_ij = w_i w_j / |⟨σ_i,σ_j⟩|` (MATH.md §18.9.3). On point spheres
/// `σ = p(x)` one has `μ_lie = 2 μ_eucl`.
inline std::vector<vec3>
lie_douglas_search_direction(const std::vector<vec3> &x,
                             const std::vector<vec3> &grad,
                             const std::vector<vec6> &S, int n0 = 0,
                             int skip_adjacent = 1, real reg = real(1e-8)) {
  const int n = static_cast<int>(x.size());
  std::vector<vec3> delta(static_cast<size_t>(n), vec3::Zero());
  if (n == 0)
    return delta;

  std::vector<real> mass(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    mass[static_cast<size_t>(i)] = mobius_edge_weight(x, i, n0);

  Eigen::Matrix<real, Eigen::Dynamic, Eigen::Dynamic> A(n, n);
  A.setZero();
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      if (mobius_pair_skip(i, j, n, skip_adjacent, n0))
        continue;
      const real gij =
          std::abs(lie_dot(S[static_cast<size_t>(i)],
                           S[static_cast<size_t>(j)]));
      if (gij < real(1e-30))
        continue;
      const real mij =
          mass[static_cast<size_t>(i)] * mass[static_cast<size_t>(j)] / gij;
      A(i, j) = A(j, i) = -mij;
      A(i, i) += mij;
      A(j, j) += mij;
    }
  }
  A += reg * Eigen::Matrix<real, Eigen::Dynamic, Eigen::Dynamic>::Identity(n, n);
  A += (reg * real(10)) *
       Eigen::Matrix<real, Eigen::Dynamic, Eigen::Dynamic>::Ones(n, n) /
       real(n);

  Eigen::LDLT<Eigen::Matrix<real, Eigen::Dynamic, Eigen::Dynamic>> ldlt(A);
  for (int k = 0; k < 3; ++k) {
    Eigen::Matrix<real, Eigen::Dynamic, 1> rhs(n);
    for (int i = 0; i < n; ++i)
      rhs[i] = grad[static_cast<size_t>(i)][k];
    const auto sol = ldlt.solve(rhs);
    for (int i = 0; i < n; ++i)
      delta[static_cast<size_t>(i)][k] = sol[i];
  }
  vec3 mean = vec3::Zero();
  for (int i = 0; i < n; ++i)
    mean += delta[static_cast<size_t>(i)];
  mean /= real(n);
  for (int i = 0; i < n; ++i)
    delta[static_cast<size_t>(i)] -= mean;
  return delta;
}

/// Chord analytic ∇ of `2 Σ wij / r^p`. Same double-count as energy.
inline std::vector<vec3> mobius_chord_grad(const std::vector<vec3> &x, int n0,
                                           int skip_adjacent, real p) {
  const int n = static_cast<int>(x.size());
  std::vector<vec3> g(static_cast<size_t>(n), vec3::Zero());
  if (n < 3)
    return g;
  p = std::max(p, real(1));
  std::vector<real> w(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    w[static_cast<size_t>(i)] = mobius_edge_weight(x, i, n0);
  auto accum_weight = [&](int v, real scale) {
    int c0, m, vv;
    mobius_component_meta(v, n, n0, c0, m, vv);
    const int im = c0 + (vv - 1 + m) % m;
    const int ip = c0 + (vv + 1) % m;
    mobius_edge_len_grad(x, im, v, g, real(0.5) * scale);
    mobius_edge_len_grad(x, v, ip, g, real(0.5) * scale);
  };
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      if (mobius_pair_skip(i, j, n, skip_adjacent, n0))
        continue;
      const vec3 dvec =
          x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)];
      const real rij2 = dvec.squaredNorm();
      if (rij2 < real(1e-30))
        continue;
      const real wij =
          w[static_cast<size_t>(i)] * w[static_cast<size_t>(j)];
      const real rp = mobius_chord_rp(rij2, p);
      const vec3 f = (real(-2) * p * wij) * dvec / (rp * rij2);
      g[static_cast<size_t>(i)] += f;
      g[static_cast<size_t>(j)] -= f;
      accum_weight(i, real(2) / rp * w[static_cast<size_t>(j)]);
      accum_weight(j, real(2) / rp * w[static_cast<size_t>(i)]);
    }
  }
  return g;
}

/// FD ∇ of Doyle–Schramm cosine energy (tangents couple neighbours).
inline std::vector<vec3> mobius_cosine_grad_fd(const std::vector<vec3> &x,
                                               int n0 = 0,
                                               int skip_adjacent = 1,
                                               real h = real(1e-6)) {
  const int n = static_cast<int>(x.size());
  std::vector<vec3> g(static_cast<size_t>(n), vec3::Zero());
  for (int i = 0; i < n; ++i) {
    for (int k = 0; k < 3; ++k) {
      std::vector<vec3> xp = x, xm = x;
      xp[static_cast<size_t>(i)][k] += h;
      xm[static_cast<size_t>(i)][k] -= h;
      g[static_cast<size_t>(i)][k] =
          (mobius_cosine_energy(xp, n0, skip_adjacent) -
           mobius_cosine_energy(xm, n0, skip_adjacent)) /
          (real(2) * h);
    }
  }
  return g;
}

inline real mobius_energy(const std::vector<vec3> &x, mobius_kind kind,
                          int n0 = 0, int skip_adjacent = 1,
                          real bh_eps = real(0), real eps = real(1e-4),
                          bool use_quad = true, real p = real(2)) {
  switch (kind) {
  case mobius_kind::cosine:
    return mobius_cosine_energy_bh(x, n0, skip_adjacent, bh_eps);
  case mobius_kind::chord:
    return mobius_chord_energy_bh(x, n0, skip_adjacent, bh_eps, eps, use_quad,
                                  p);
  case mobius_kind::ks:
  default:
    if (bh_eps <= real(0))
      return mobius_knot_energy(x, n0, skip_adjacent);
    // Equal-arc reproject ⇒ arc counterterm is config-constant; flow ≡ chord.
    return mobius_chord_energy_bh(x, n0, skip_adjacent, bh_eps, eps, use_quad,
                                  p);
  }
}

/// `bh_eps > 0` ⇒ BH chord forces (O(N log N)). Dense oracles when `bh_eps ≤ 0`.
/// Cosine FD is O(N³) — never used on the BH path. `p` is the chord wall power.
inline std::vector<vec3> mobius_grad(const std::vector<vec3> &x,
                                     mobius_kind kind, int n0 = 0,
                                     int skip_adjacent = 1,
                                     real bh_eps = real(0),
                                     real p = real(2)) {
  if (bh_eps > real(0))
    return mobius_chord_grad_bh(x, n0, skip_adjacent, bh_eps, p);
  switch (kind) {
  case mobius_kind::cosine:
    return mobius_cosine_grad_fd(x, n0, skip_adjacent);
  case mobius_kind::chord:
    return mobius_chord_grad(x, n0, skip_adjacent, p);
  case mobius_kind::ks:
  default:
    return mobius_knot_grad(x, n0, skip_adjacent);
  }
}

struct mobius_flow_info {
  real E0 = 0;
  real E1 = 0;
  bool accepted = false;
  real gap0 = 0;
  real gap1 = 0;
};

/// RMS radius about the centroid (size gauge for scale-pinning).
inline real mobius_rms_radius(const std::vector<vec3> &x) {
  if (x.empty())
    return real(0);
  vec3 mean = vec3::Zero();
  for (const auto &p : x)
    mean += p;
  mean /= real(x.size());
  real s = 0;
  for (const auto &p : x)
    s += (p - mean).squaredNorm();
  return std::sqrt(s / real(x.size()));
}

/// Center at the origin and rescale to `rms_target`. Pure `1/r^p` chord with
/// `p>2` has E ∼ λ^{2−p}, so unconstrained descent balloons forever; the flow
/// holds this gauge so helix contacts can tighten at fixed size.
inline void mobius_center_and_scale(std::vector<vec3> &x, real rms_target) {
  if (x.empty())
    return;
  vec3 mean = vec3::Zero();
  for (auto &p : x)
    mean += p;
  mean /= real(x.size());
  for (auto &p : x)
    p -= mean;
  const real rms = mobius_rms_radius(x);
  if (rms > real(1e-15) && rms_target > real(0)) {
    const real s = rms_target / rms;
    for (auto &p : x)
      p *= s;
  }
}

/// Min Euclidean distance over non-adjacent (and cross-component) pairs.
inline real mobius_min_self_gap(const std::vector<vec3> &x, int n0 = 0,
                                int skip_adjacent = 1) {
  const int n = static_cast<int>(x.size());
  real gmin = std::numeric_limits<real>::infinity();
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      if (mobius_pair_skip(i, j, n, skip_adjacent, n0))
        continue;
      gmin = std::min(
          gmin, (x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)]).norm());
    }
  }
  return gmin;
}

/// One Armijo step. Merit is always **dense** chord/KS energy — BH monopole
/// E rises along −∇_BH while dense E falls, so BH Armijo freezes (~11k on
/// catalog). Forces: dense ∇ for N≤384 (catalog N=256; BH far ≈ orthogonal
/// to dense); BH ∇ above that with a dense-∇ fallback if a probe ascends.
/// **Scale gauge:** trials are recentered and rescaled to the step's RMS —
/// chord `1/r^p` with `p>2` has E∼λ^{2−p}, so raw descent balloons; holding
/// size lets helix contacts tighten toward a fixed-scale min. Gap scan dense
/// O(N²). Dense LDLT Douglas only if `bh_eps ≤ 0`.
/// `delta` is max-normalized so `dt` is a displacement scale.
inline mobius_flow_info mobius_flow_step(
    std::vector<vec3> &x, int n0 = 0, real dt = real(5e-3),
    int skip_adjacent = 1, int max_backtracks = 8,
    mobius_kind kind = mobius_kind::ks, real bh_eps = real(0),
    real eps = real(1e-4), bool use_quad = true,
    real gap_keep_frac = real(0), real max_move_over_gap = real(0.35),
    real min_gap_abs = real(0), real p = real(2)) {
  mobius_flow_info info;
  mobius_center_and_scale(x, mobius_rms_radius(x)); // idempotent gauge
  const real rms0 = mobius_rms_radius(x);
  info.E0 =
      mobius_energy(x, kind, n0, skip_adjacent, real(0), eps, use_quad, p);
  info.E1 = info.E0;
  info.gap0 = mobius_min_self_gap(x, n0, skip_adjacent);
  info.gap1 = info.gap0;
  const int n = static_cast<int>(x.size());
  // Catalog braids sit at N=256; BH monopole force is not a dense descent.
  constexpr int k_dense_force_cap = 384;
  const real force_bh =
      (bh_eps > real(0) && n > k_dense_force_cap) ? bh_eps : real(0);
  auto g = mobius_grad(x, kind, n0, skip_adjacent, force_bh, p);
  if (force_bh > real(0)) {
    real gmax = 0;
    for (const auto &v : g)
      gmax = std::max(gmax, v.norm());
    if (gmax > real(1e-15)) {
      const real h =
          std::min(dt * real(0.1),
                   real(0.02) * std::max(info.gap0, real(1e-6)));
      std::vector<vec3> trial = x;
      for (size_t i = 0; i < trial.size(); ++i)
        trial[i] -= (h / gmax) * g[i];
      mobius_center_and_scale(trial, rms0);
      const real E_probe = mobius_energy(trial, kind, n0, skip_adjacent,
                                         real(0), eps, use_quad, p);
      if (!(E_probe < info.E0))
        g = mobius_grad(x, kind, n0, skip_adjacent, real(0), p);
    }
  }
  std::vector<vec3> delta;
  if (force_bh > real(0) || bh_eps > real(0)) {
    // Skip LDLT Douglas on the BH path (and on dense-force catalog):
    // diag Douglas fought the monopole; catalog N is small enough for raw −∇.
    delta = g;
  } else {
    const auto S = mobius_point_spheres(x);
    delta = lie_douglas_search_direction(x, g, S, n0, skip_adjacent);
  }

  // Drop dilation (balloons p>2). On the chord/BH path also kill tangential
  // sliding — energy is nearly reparam-invariant, so raw −∇ spends the step
  // on beads racing around the knot while hairpin normals barely move.
  // Leave tangents alone for dense KS+Douglas (ellipse circularization).
  {
    real num = 0, den = 0;
    for (int i = 0; i < n; ++i) {
      num += delta[static_cast<size_t>(i)].dot(x[static_cast<size_t>(i)]);
      den += x[static_cast<size_t>(i)].squaredNorm();
    }
    if (den > real(1e-30)) {
      const real a = num / den;
      for (int i = 0; i < n; ++i)
        delta[static_cast<size_t>(i)] -= a * x[static_cast<size_t>(i)];
    }
    if (bh_eps > real(0) || kind == mobius_kind::chord) {
      const auto T = mobius_tangents(x, n0);
      for (int i = 0; i < n; ++i) {
        const vec3 &Ti = T[static_cast<size_t>(i)];
        vec3 &di = delta[static_cast<size_t>(i)];
        di -= di.dot(Ti) * Ti;
      }
    }
  }

  real dmax = 0;
  for (const auto &d : delta)
    dmax = std::max(dmax, d.norm());
  if (dmax > real(1e-15)) {
    const real inv = real(1) / dmax;
    for (auto &d : delta)
      d *= inv;
  }
  real step = dt;
  if (info.gap0 > real(1e-15) && max_move_over_gap > real(0))
    step = std::min(step, max_move_over_gap * info.gap0);

  const real gap_floor =
      std::max(min_gap_abs, gap_keep_frac > real(0)
                                ? gap_keep_frac * info.gap0
                                : real(0));

  auto apply_trial = [&](real s) {
    std::vector<vec3> trial = x;
    for (size_t i = 0; i < trial.size(); ++i)
      trial[i] -= s * delta[i];
    mobius_center_and_scale(trial, rms0);
    return trial;
  };

  std::vector<vec3> best = x;
  for (int bt = 0; bt < max_backtracks; ++bt) {
    std::vector<vec3> trial = apply_trial(step);
    const real g1 = mobius_min_self_gap(trial, n0, skip_adjacent);
    if (g1 < gap_floor) {
      step *= real(0.5);
      continue;
    }
    const real E1 = mobius_energy(trial, kind, n0, skip_adjacent, real(0), eps,
                                  use_quad, p);
    if (E1 < info.E1) {
      best = std::move(trial);
      info.E1 = E1;
      info.gap1 = g1;
      info.accepted = true;
      break;
    }
    step *= real(0.5);
  }
  // Last-ditch micro-step: steep walls (p≥4) often reject the whole
  // backtrack ladder while a tinier move still descends.
  if (!info.accepted && info.gap0 > real(1e-15)) {
    const real micro =
        std::min(dt * real(1e-2), real(0.02) * info.gap0);
    if (micro > real(0)) {
      std::vector<vec3> trial = apply_trial(micro);
      const real g1 = mobius_min_self_gap(trial, n0, skip_adjacent);
      const real E1 = mobius_energy(trial, kind, n0, skip_adjacent, real(0),
                                    eps, use_quad, p);
      if (g1 >= gap_floor && E1 < info.E1) {
        best = std::move(trial);
        info.E1 = E1;
        info.gap1 = g1;
        info.accepted = true;
      }
    }
  }
  if (info.accepted)
    x = std::move(best);
  return info;
}

} // namespace albers
} // namespace gaudi
