#ifndef GAUDI_ALBERS_POSITION_BVH_HPP
#define GAUDI_ALBERS_POSITION_BVH_HPP

/// 3D binary position-space BVH hierarchy for Euclidean Barnes–Hut (Biot–Savart,
/// Shepard/biharmonic multipoles, conformal projection, and rot stiffness).
/// Uses the same `arp::radix_tree_node` topology and O(N log N) BFS / O(N)
/// reverse-BFS bottom-up reduction pattern as `lie_sphere_tree`, but operates
/// natively in R^3 with tight AABB enclosing balls instead of lifting pure
/// positions into 6D Lie-sphere space.

#include "gaudi/arp/edge_cov_tree.hpp"
#include "gaudi/common.h"

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace gaudi {
namespace albers {

struct position_bvh {
  std::vector<index_t> indices_;
  std::vector<arp::radix_tree_node> internal_nodes_;
  std::vector<arp::radix_tree_node> leaf_nodes_;
  std::vector<index_t> bfs_order_;

  std::vector<vec3> xyz_min_;
  std::vector<vec3> xyz_max_;
  std::vector<vec3> box_center_;
  std::vector<real> half_diag_;
  std::vector<real> half_diag2_;
  std::vector<real> mass_;
  std::vector<vec3> m_sum_;

  std::vector<vec3> leaf_x_;
  std::vector<real> leaf_mass_;

  static real box_dist2(const vec3 &x, const vec3 &bmin, const vec3 &bmax) {
    const vec3 clamped = x.cwiseMax(bmin).cwiseMin(bmax);
    return (x - clamped).squaredNorm();
  }

  static real aabb_dist2(const vec3 &amin, const vec3 &amax, const vec3 &bmin,
                         const vec3 &bmax) {
    const vec3 gap =
        (bmin - amax).cwiseMax(amin - bmax).cwiseMax(vec3::Zero());
    return gap.squaredNorm();
  }

  index_t get_index(size_t leaf_id) const { return indices_[leaf_id]; }
  real mass(index_t nid) const { return mass_[static_cast<size_t>(nid)]; }
  const vec3 &m_sum(index_t nid) const {
    return m_sum_[static_cast<size_t>(nid)];
  }
  vec3 center(index_t nid) const {
    const size_t uid = static_cast<size_t>(nid);
    const real M = mass_[uid];
    return (M > real(0)) ? vec3(m_sum_[uid] / M) : box_center_[uid];
  }
  const vec3 &xyz_min(index_t nid) const {
    return xyz_min_[static_cast<size_t>(nid)];
  }
  const vec3 &xyz_max(index_t nid) const {
    return xyz_max_[static_cast<size_t>(nid)];
  }
  const vec3 &box_center(index_t nid) const {
    return box_center_[static_cast<size_t>(nid)];
  }
  real half_diag(index_t nid) const {
    return half_diag_[static_cast<size_t>(nid)];
  }
  real half_diag2(index_t nid) const {
    return half_diag2_[static_cast<size_t>(nid)];
  }

  /// Standard Euclidean 3D Barnes–Hut MAC: box encloses all subtree points
  /// within sphere `(box_center, half_diag)`. Lumps when `x` is strictly outside
  /// the enclosing sphere and `half_diag < bh_eps * |x - box_center|`.
  bool mac(index_t nid, const vec3 &x, real bh_eps,
           real floor2 = real(1e-24)) const {
    if (bh_eps <= real(0))
      return false;
    const size_t uid = static_cast<size_t>(nid);
    const real d2 = (x - box_center_[uid]).squaredNorm();
    const real r2 = half_diag2_[uid];
    return d2 > floor2 && d2 > r2 && r2 < (bh_eps * bh_eps) * d2;
  }

  void clear() {
    indices_.clear();
    internal_nodes_.clear();
    leaf_nodes_.clear();
    bfs_order_.clear();
    xyz_min_.clear();
    xyz_max_.clear();
    box_center_.clear();
    half_diag_.clear();
    half_diag2_.clear();
    mass_.clear();
    m_sum_.clear();
    leaf_x_.clear();
    leaf_mass_.clear();
  }

  void build(const std::vector<vec3> &pts,
             const std::vector<real> &weights = {}) {
    clear();
    const index_t n = static_cast<index_t>(pts.size());
    if (n == 0)
      return;

    indices_.resize(static_cast<size_t>(n));
    std::iota(indices_.begin(), indices_.end(), 0);
    leaf_nodes_.resize(static_cast<size_t>(n));
    for (index_t i = 0; i < n; ++i) {
      leaf_nodes_[static_cast<size_t>(i)].start = i;
      leaf_nodes_[static_cast<size_t>(i)].end = i + 1;
      leaf_nodes_[static_cast<size_t>(i)].split = arp::UNULL;
      leaf_nodes_[static_cast<size_t>(i)].parent = arp::UNULL;
    }

    auto fill_leaves = [&]() {
      const bool has_w = weights.size() == static_cast<size_t>(n);
      leaf_x_.resize(static_cast<size_t>(n));
      leaf_mass_.resize(static_cast<size_t>(n));
      for (index_t k = 0; k < n; ++k) {
        const size_t sk = static_cast<size_t>(k);
        const size_t prim = static_cast<size_t>(indices_[sk]);
        leaf_x_[sk] = pts[prim];
        leaf_mass_[sk] = has_w ? weights[prim] : real(1);
      }
    };

    if (n == 1) {
      fill_leaves();
      return;
    }

    const size_t ni = static_cast<size_t>(n - 1);
    internal_nodes_.resize(ni);
    bfs_order_.reserve(ni);

    struct Frame {
      index_t s, e, id, parent;
    };
    struct ChildSlot {
      Frame f{};
      bool valid = false;
    };
    std::vector<Frame> level, next;
    std::vector<ChildSlot> next_slots;
    level.push_back({0, n - 1, 0, arp::UNULL});

    while (!level.empty()) {
      for (const Frame &f : level)
        bfs_order_.push_back(f.id);
      const size_t lsz = level.size();
      next_slots.assign(2u * lsz, ChildSlot{});

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) if (lsz >= 16)
#endif
      for (size_t li = 0; li < lsz; ++li) {
        const Frame f = level[li];
        const index_t count = f.e - f.s + 1;
        const real inv = real(1) / real(count);

        vec3 mean = vec3::Zero();
        vec3 bmin = vec3::Constant(std::numeric_limits<real>::infinity());
        vec3 bmax = vec3::Constant(-std::numeric_limits<real>::infinity());
        for (index_t i = f.s; i <= f.e; ++i) {
          const vec3 &p = pts[static_cast<size_t>(indices_[static_cast<size_t>(i)])];
          mean += p;
          bmin = bmin.cwiseMin(p);
          bmax = bmax.cwiseMax(p);
        }
        mean *= inv;

        mat3 cov = mat3::Zero();
        for (index_t i = f.s; i <= f.e; ++i) {
          const vec3 u =
              pts[static_cast<size_t>(indices_[static_cast<size_t>(i)])] - mean;
          cov.noalias() += u * u.transpose();
        }
        cov *= inv;

        bool split_ok = false;
        vec3 axis = vec3::UnitX();
        if (cov.squaredNorm() > real(1e-24)) {
          Eigen::SelfAdjointEigenSolver<mat3> es(cov);
          if (es.info() == Eigen::Success &&
              es.eigenvalues()[2] > real(1e-20)) {
            axis = es.eigenvectors().col(2);
            split_ok = true;
          }
        }

        index_t n_left = 0;
        if (split_ok) {
          for (index_t i = f.s; i <= f.e; ++i) {
            const vec3 u =
                pts[static_cast<size_t>(indices_[static_cast<size_t>(i)])] -
                mean;
            if (u.dot(axis) <= real(0))
              ++n_left;
          }
        }

        index_t m = arp::UNULL;
        if (split_ok && n_left > 0 && n_left < count) {
          std::stable_partition(
              indices_.begin() + f.s, indices_.begin() + f.e + 1,
              [&](index_t prim) {
                return (pts[static_cast<size_t>(prim)] - mean).dot(axis) <=
                       real(0);
              });
          m = f.s + n_left - 1;
        } else {
          const vec3 ext = bmax - bmin;
          int slot = 0;
          if (ext[1] > ext[slot])
            slot = 1;
          if (ext[2] > ext[slot])
            slot = 2;
          const index_t mid = f.s + (f.e - f.s) / 2;
          std::nth_element(
              indices_.begin() + f.s, indices_.begin() + mid,
              indices_.begin() + f.e + 1, [&](index_t a, index_t b) {
                return pts[static_cast<size_t>(a)][slot] <
                       pts[static_cast<size_t>(b)][slot];
              });
          m = mid;
        }

        const size_t uid = static_cast<size_t>(f.id);
        internal_nodes_[uid].start = f.s;
        internal_nodes_[uid].end = f.e;
        internal_nodes_[uid].split = m;
        internal_nodes_[uid].parent = f.parent;

        if (m == f.s)
          leaf_nodes_[static_cast<size_t>(f.s)].parent = f.id;
        else
          next_slots[2u * li] = ChildSlot{Frame{f.s, m, m, f.id}, true};

        if (m + 1 == f.e)
          leaf_nodes_[static_cast<size_t>(f.e)].parent = f.id;
        else
          next_slots[2u * li + 1u] =
              ChildSlot{Frame{m + 1, f.e, m + 1, f.id}, true};
      }

      next.clear();
      next.reserve(2u * lsz);
      for (const ChildSlot &cs : next_slots)
        if (cs.valid)
          next.push_back(cs.f);
      level.swap(next);
    }

    fill_leaves();

    xyz_min_.resize(ni);
    xyz_max_.resize(ni);
    box_center_.resize(ni);
    half_diag_.resize(ni);
    half_diag2_.resize(ni);
    mass_.resize(ni, real(0));
    m_sum_.resize(ni, vec3::Zero());

    // O(N) bottom-up reduction along reverse BFS order.
    for (size_t bi = bfs_order_.size(); bi-- > 0;) {
      const size_t uid = static_cast<size_t>(bfs_order_[bi]);
      const auto &node = internal_nodes_[uid];
      if (node.split == arp::UNULL)
        continue;

      const bool ll = arp::left_leaf(node);
      const bool rl = arp::right_leaf(node);
      const size_t l_idx = static_cast<size_t>(ll ? node.start : node.split);
      const size_t r_idx = static_cast<size_t>(rl ? node.end : (node.split + 1));

      const vec3 &lmin = ll ? leaf_x_[l_idx] : xyz_min_[l_idx];
      const vec3 &lmax = ll ? leaf_x_[l_idx] : xyz_max_[l_idx];
      const vec3 &rmin = rl ? leaf_x_[r_idx] : xyz_min_[r_idx];
      const vec3 &rmax = rl ? leaf_x_[r_idx] : xyz_max_[r_idx];

      const vec3 bmin = lmin.cwiseMin(rmin);
      const vec3 bmax = lmax.cwiseMax(rmax);
      xyz_min_[uid] = bmin;
      xyz_max_[uid] = bmax;
      box_center_[uid] = real(0.5) * (bmin + bmax);
      const vec3 half_ext = real(0.5) * (bmax - bmin);
      const real hd2 = half_ext.squaredNorm();
      half_diag2_[uid] = hd2;
      half_diag_[uid] = std::sqrt(hd2);

      const real Ml = ll ? leaf_mass_[l_idx] : mass_[l_idx];
      const real Mr = rl ? leaf_mass_[r_idx] : mass_[r_idx];
      mass_[uid] = Ml + Mr;
      m_sum_[uid] = (ll ? vec3(Ml * leaf_x_[l_idx]) : m_sum_[l_idx]) +
                    (rl ? vec3(Mr * leaf_x_[r_idx]) : m_sum_[r_idx]);
    }
  }

  template <class OnFar, class OnLeaf>
  void traverse(const vec3 &x, real bh_eps, OnFar &&on_far,
                OnLeaf &&on_leaf) const {
    traverse_pred([&](index_t nid) { return mac(nid, x, bh_eps); },
                  std::forward<OnFar>(on_far), std::forward<OnLeaf>(on_leaf));
  }

  template <class CanLump, class OnFar, class OnLeaf>
  void traverse_pred(CanLump &&can_lump, OnFar &&on_far,
                     OnLeaf &&on_leaf) const {
    if (internal_nodes_.empty()) {
      if (!indices_.empty())
        on_leaf(0, indices_[0]);
      return;
    }
    arp::small_stack<index_t, 128> stack;
    stack.push_back(0);
    while (!stack.empty()) {
      const index_t nid = stack.back();
      stack.pop_back();
      const auto &node = internal_nodes_[static_cast<size_t>(nid)];
      if (node.split == arp::UNULL)
        continue;
      if (can_lump(nid)) {
        on_far(nid);
        continue;
      }
      if (arp::left_leaf(node)) {
        const index_t lid = node.start;
        on_leaf(lid, indices_[static_cast<size_t>(lid)]);
      } else {
        stack.push_back(node.split);
      }
      if (arp::right_leaf(node)) {
        const index_t lid = node.end;
        on_leaf(lid, indices_[static_cast<size_t>(lid)]);
      } else {
        stack.push_back(node.split + 1);
      }
    }
  }

  template <class CanLump, class OnFar, class OnLeaf>
  void traverse_safe(const vec3 &x, real bh_eps, CanLump &&can_lump,
                     OnFar &&on_far, OnLeaf &&on_leaf) const {
    traverse_pred(
        [&](index_t nid) {
          return mac(nid, x, bh_eps) && can_lump(nid);
        },
        std::forward<OnFar>(on_far), std::forward<OnLeaf>(on_leaf));
  }
};

} // namespace albers
} // namespace gaudi

#endif // GAUDI_ALBERS_POSITION_BVH_HPP
