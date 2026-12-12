#ifndef GAUDI_ALBERS_LIE_SPHERE_TREE_HPP
#define GAUDI_ALBERS_LIE_SPHERE_TREE_HPP

/// Binary tree over oriented Lie spheres in R^{4,2} (ambient R^6).
///
/// Analogue of `arp::edge_cov_tree`: that tree splits on the leading axis of
/// the joint covariance of scale-balanced `(dx, dT)`; this one splits on the
/// leading axis of the covariance of Euclidean-normalized sphere vectors
/// `Ŝ = S / ‖S‖₂` (orientation kept — `S` and `−S` are opposite contact
/// elements). Nodes store the mean `μ`, chord radius `r_S`, mass, and mass-
/// weighted sums of `S` and optional companion `P` (point spheres) for
/// multipole kernels.
///
/// Opening (Barnes–Hut), η-aware contact MAC: each node stores the ambient
/// AABB of leaf hats `Ŝ`. The linear form `Ŝ ↦ ⟨Ŝ_q, Ŝ⟩` attains its min/max
/// on that box in closed form (`Σ η_i q_i s_i`), so the contact band half-
/// width is exact for the chart AABB — not a Euclidean chord proxy. Accept
/// when `half < bh_eps · |⟨Ŝ_q, μ⟩|` and the band excludes 0. Near contact
/// always opens. `bh_eps ≤ 0` → leaves only.
///
/// Multipole: nodes also store mass-weighted second moments
/// `Q_S = Σ m (S − S̄)(S − S̄)ᵀ` (and `Q_P`) for a quadrupole correction of
/// `E_ss` in the far field.

#include "gaudi/albers/lie_sphere.hpp"
#include "gaudi/arp/edge_cov_tree.hpp" // cov_acc / solve / radix nodes / pyramid

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <numeric>
#include <vector>

namespace gaudi {
namespace albers {

/// Unit Euclidean chart of an oriented sphere (does not flip sign).
inline vec6 lie_sphere_hat(const vec6 &S) {
  const real n = S.norm();
  if (n < real(1e-30))
    return vec6::Zero();
  return S / n;
}

inline arp::cov_axis lie_sphere_cov_axis(const mat6 &cov) {
  return arp::solve(cov);
}

/// Build the radix topology by breadth-first 6D cov splits on `Ŝ`.
inline std::tuple<std::vector<index_t>, std::vector<arp::radix_tree_node>,
                  std::vector<arp::radix_tree_node>, std::vector<vec6>,
                  std::vector<vec6>>
build_lie_sphere_cov(const std::vector<vec6> &S,
                     std::vector<index_t> *bfs_order_out = nullptr) {
  const index_t n = static_cast<index_t>(S.size());
  std::vector<index_t> order(static_cast<size_t>(n));
  std::iota(order.begin(), order.end(), 0);
  if (bfs_order_out)
    bfs_order_out->clear();

  std::vector<vec6> all_hats(static_cast<size_t>(n), vec6::Zero());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (n > 256)
#endif
  for (index_t i = 0; i < n; ++i)
    all_hats[static_cast<size_t>(i)] = lie_sphere_hat(S[static_cast<size_t>(i)]);

  std::vector<arp::radix_tree_node> leaf(static_cast<size_t>(n));
  for (index_t i = 0; i < n; ++i) {
    leaf[static_cast<size_t>(i)].start = i;
    leaf[static_cast<size_t>(i)].end = i + 1;
    leaf[static_cast<size_t>(i)].split = arp::UNULL;
    leaf[static_cast<size_t>(i)].parent = arp::UNULL;
  }

  auto leaf_hats = [&]() {
    std::vector<vec6> hats(static_cast<size_t>(n), vec6::Zero());
    for (index_t i = 0; i < n; ++i)
      hats[static_cast<size_t>(i)] =
          all_hats[static_cast<size_t>(order[static_cast<size_t>(i)])];
    return hats;
  };

  if (n <= 1) {
    return {std::move(order), {}, std::move(leaf), {}, leaf_hats()};
  }

  std::vector<arp::radix_tree_node> internal(static_cast<size_t>(n - 1));
  std::vector<vec6> mu(static_cast<size_t>(n - 1), vec6::Zero());
  if (bfs_order_out)
    bfs_order_out->reserve(static_cast<size_t>(n - 1));

  struct Frame {
    index_t s, e, id, parent;
  };
  struct ChildSlot {
    Frame f{};
    bool valid = false;
  };
  std::vector<Frame> level;
  std::vector<Frame> next;
  std::vector<ChildSlot> next_slots;
  level.push_back({0, n - 1, 0, arp::UNULL});

  while (!level.empty()) {
    if (bfs_order_out) {
      for (const Frame &f : level)
        bfs_order_out->push_back(f.id);
    }
    const size_t lsz = level.size();
    next_slots.assign(2u * lsz, ChildSlot{});

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) if (lsz >= 16)
#endif
    for (size_t li = 0; li < lsz; ++li) {
      const Frame f = level[li];
      const index_t count = f.e - f.s + 1;
      const real inv = real(1) / real(count);

      vec6 mean = vec6::Zero();
      for (index_t i = f.s; i <= f.e; ++i)
        mean += all_hats[static_cast<size_t>(order[static_cast<size_t>(i)])];
      mean *= inv;
      const real mean_n = mean.norm();
      if (mean_n > real(1e-30))
        mean /= mean_n;
      mu[static_cast<size_t>(f.id)] = mean;

      arp::cov_acc acc;
      for (index_t i = f.s; i <= f.e; ++i) {
        const vec6 u =
            all_hats[static_cast<size_t>(order[static_cast<size_t>(i)])] - mean;
        arp::append_cov(acc, u);
      }
      const mat6 cov = arp::build_cov(acc);
      const arp::cov_axis solved = lie_sphere_cov_axis(cov);
      const bool degenerate = solved.degenerate;
      const vec6 E = solved.axis;

      index_t n_left = 0;
      if (!degenerate) {
        for (index_t i = f.s; i <= f.e; ++i) {
          const vec6 u =
              all_hats[static_cast<size_t>(order[static_cast<size_t>(i)])] -
              mean;
          if (u.dot(E) <= real(0))
            ++n_left;
        }
      }
      const bool empty_side = degenerate || n_left == 0 || n_left == count;

      index_t m = arp::UNULL;
      if (!empty_side) {
        std::stable_partition(
            order.begin() + f.s, order.begin() + f.e + 1, [&](index_t prim) {
              const vec6 u = all_hats[static_cast<size_t>(prim)] - mean;
              return u.dot(E) <= real(0);
            });
        m = f.s + n_left - 1;
      } else {
        int slot = 0;
        if (!degenerate) {
          real best = cov(0, 0);
          for (int k = 1; k < 6; ++k)
            if (cov(k, k) > best) {
              best = cov(k, k);
              slot = k;
            }
        }
        const index_t mid = f.s + (f.e - f.s) / 2;
        std::nth_element(
            order.begin() + f.s, order.begin() + mid, order.begin() + f.e + 1,
            [&](index_t a, index_t b) {
              return all_hats[static_cast<size_t>(a)][slot] <
                     all_hats[static_cast<size_t>(b)][slot];
            });
        m = mid;
      }

      internal[static_cast<size_t>(f.id)].start = f.s;
      internal[static_cast<size_t>(f.id)].end = f.e;
      internal[static_cast<size_t>(f.id)].split = m;
      internal[static_cast<size_t>(f.id)].parent = f.parent;

      if (m == f.s)
        leaf[static_cast<size_t>(f.s)].parent = f.id;
      else
        next_slots[2u * li] = ChildSlot{Frame{f.s, m, m, f.id}, true};

      if (m + 1 == f.e)
        leaf[static_cast<size_t>(f.e)].parent = f.id;
      else
        next_slots[2u * li + 1u] = ChildSlot{Frame{m + 1, f.e, m + 1, f.id}, true};
    }

    next.clear();
    next.reserve(2u * lsz);
    for (const ChildSlot &cs : next_slots) {
      if (cs.valid)
        next.push_back(cs.f);
    }
    level.swap(next);
  }

  return {std::move(order), std::move(internal), std::move(leaf), std::move(mu),
          leaf_hats()};
}

class lie_sphere_tree {
public:
  std::vector<index_t> indices_;
  std::vector<arp::radix_tree_node> internal_nodes_;
  std::vector<arp::radix_tree_node> leaf_nodes_;
  std::vector<vec6> mu_;       // internal mean Ŝ
  std::vector<vec6> leaf_hat_; // permuted leaf Ŝ
  std::vector<vec6> leaf_S_;   // permuted original S
  std::vector<vec6> leaf_P_;   // permuted companion P (may be empty → Zero)
  std::vector<vec6> hat_min_;  // internal AABB of leaf hats
  std::vector<vec6> hat_max_;
  std::vector<real> mass_;
  std::vector<real> leaf_mass_;
  std::vector<vec6> S_sum_; // mass-weighted pyramid of S
  std::vector<vec6> P_sum_;
  std::vector<mat6> S_quad_; // Σ m (S−S̄)(S−S̄)ᵀ about the node mean
  std::vector<mat6> P_quad_;
  std::vector<index_t> bfs_order_; // internal node IDs in root-to-leaf BFS order

  using ptr = std::shared_ptr<lie_sphere_tree>;

  static ptr create(const std::vector<vec6> &S,
                    const std::vector<vec6> &P = {},
                    const std::vector<real> &mass = {},
                    bool compute_quad = true) {
    auto tree = std::make_shared<lie_sphere_tree>();
    tree->update(S, P, mass, compute_quad);
    return tree;
  }

  index_t get_index(size_t i) const { return indices_[i]; }

  const vec6 &mu(index_t internal_id) const {
    return mu_[static_cast<size_t>(internal_id)];
  }
  const vec6 &hat_min(index_t internal_id) const {
    return hat_min_[static_cast<size_t>(internal_id)];
  }
  const vec6 &hat_max(index_t internal_id) const {
    return hat_max_[static_cast<size_t>(internal_id)];
  }
  real mass(index_t internal_id) const {
    return mass_[static_cast<size_t>(internal_id)];
  }
  real leaf_mass(index_t leaf_id) const {
    return leaf_mass_[static_cast<size_t>(leaf_id)];
  }
  const vec6 &S_sum(index_t internal_id) const {
    return S_sum_[static_cast<size_t>(internal_id)];
  }
  const vec6 &P_sum(index_t internal_id) const {
    return P_sum_[static_cast<size_t>(internal_id)];
  }
  const mat6 &S_quad(index_t internal_id) const {
    return S_quad_[static_cast<size_t>(internal_id)];
  }
  const mat6 &P_quad(index_t internal_id) const {
    return P_quad_[static_cast<size_t>(internal_id)];
  }
  const vec6 &leaf_S(index_t leaf_id) const {
    return leaf_S_[static_cast<size_t>(leaf_id)];
  }
  const vec6 &leaf_P(index_t leaf_id) const {
    return leaf_P_[static_cast<size_t>(leaf_id)];
  }

  void update(const std::vector<vec6> &S, const std::vector<vec6> &P = {},
              const std::vector<real> &mass_in = {},
              bool compute_quad = true) {
    const index_t n = static_cast<index_t>(S.size());
    if (n == 0) {
      indices_.clear();
      internal_nodes_.clear();
      leaf_nodes_.clear();
      mu_.clear();
      leaf_hat_.clear();
      leaf_S_.clear();
      leaf_P_.clear();
      hat_min_.clear();
      hat_max_.clear();
      mass_.clear();
      leaf_mass_.clear();
      S_sum_.clear();
      P_sum_.clear();
      S_quad_.clear();
      P_quad_.clear();
      bfs_order_.clear();
      return;
    }

    auto built = build_lie_sphere_cov(S, &bfs_order_);
    indices_ = std::move(std::get<0>(built));
    internal_nodes_ = std::move(std::get<1>(built));
    leaf_nodes_ = std::move(std::get<2>(built));
    mu_ = std::move(std::get<3>(built));
    leaf_hat_ = std::move(std::get<4>(built));

    const size_t n_sz = static_cast<size_t>(n);
    const size_t ni_sz = internal_nodes_.size();
    const bool has_P = !P.empty();
    leaf_S_.resize(n_sz);
    leaf_P_.assign(n_sz, vec6::Zero());
    leaf_mass_.resize(n_sz);
    for (index_t i = 0; i < n; ++i) {
      const size_t ui = static_cast<size_t>(i);
      const size_t prim = static_cast<size_t>(indices_[ui]);
      leaf_S_[ui] = S[prim];
      if (has_P)
        leaf_P_[ui] = P[prim];
      leaf_mass_[ui] = mass_in.empty() ? real(1) : mass_in[prim];
    }

    hat_min_.resize(ni_sz);
    hat_max_.resize(ni_sz);
    mass_.assign(ni_sz, real(0));
    S_sum_.assign(ni_sz, vec6::Zero());
    P_sum_.assign(ni_sz, vec6::Zero());
    if (compute_quad) {
      S_quad_.assign(ni_sz, mat6::Zero());
      if (has_P)
        P_quad_.assign(ni_sz, mat6::Zero());
      else
        P_quad_.clear();
    } else {
      S_quad_.clear();
      P_quad_.clear();
    }

    // Single O(N) bottom-up reverse-BFS pass for bounds, moments & Chan quads.
    for (size_t bi = bfs_order_.size(); bi-- > 0;) {
      const size_t uid = static_cast<size_t>(bfs_order_[bi]);
      const auto &node = internal_nodes_[uid];
      if (node.split == arp::UNULL)
        continue;

      const bool l_leaf = arp::left_leaf(node);
      const bool r_leaf = arp::right_leaf(node);
      const size_t l_idx =
          static_cast<size_t>(l_leaf ? node.start : node.split);
      const size_t r_idx =
          static_cast<size_t>(r_leaf ? node.end : (node.split + 1));

      const vec6 &l_hmin = l_leaf ? leaf_hat_[l_idx] : hat_min_[l_idx];
      const vec6 &l_hmax = l_leaf ? leaf_hat_[l_idx] : hat_max_[l_idx];
      const vec6 &r_hmin = r_leaf ? leaf_hat_[r_idx] : hat_min_[r_idx];
      const vec6 &r_hmax = r_leaf ? leaf_hat_[r_idx] : hat_max_[r_idx];
      hat_min_[uid] = l_hmin.cwiseMin(r_hmin);
      hat_max_[uid] = l_hmax.cwiseMax(r_hmax);

      const real Ml = l_leaf ? leaf_mass_[l_idx] : mass_[l_idx];
      const real Mr = r_leaf ? leaf_mass_[r_idx] : mass_[r_idx];
      const real M = Ml + Mr;
      mass_[uid] = M;

      const vec6 Sl_sum =
          l_leaf ? (Ml * leaf_S_[l_idx]) : S_sum_[l_idx];
      const vec6 Sr_sum =
          r_leaf ? (Mr * leaf_S_[r_idx]) : S_sum_[r_idx];
      S_sum_[uid] = Sl_sum + Sr_sum;

      vec6 Pl_sum = vec6::Zero(), Pr_sum = vec6::Zero();
      if (has_P) {
        Pl_sum = l_leaf ? (Ml * leaf_P_[l_idx]) : P_sum_[l_idx];
        Pr_sum = r_leaf ? (Mr * leaf_P_[r_idx]) : P_sum_[r_idx];
        P_sum_[uid] = Pl_sum + Pr_sum;
      }

      if (compute_quad) {
        mat6 QS = mat6::Zero();
        if (!l_leaf)
          QS += S_quad_[l_idx];
        if (!r_leaf)
          QS += S_quad_[r_idx];
        if (Ml > real(0) && Mr > real(0) && M > real(0)) {
          const vec6 dS = (Sr_sum / Mr) - (Sl_sum / Ml);
          const real coef = (Ml * Mr) / M;
          QS.noalias() += coef * (dS * dS.transpose());
        }
        S_quad_[uid] = QS;

        if (has_P) {
          mat6 QP = mat6::Zero();
          if (!l_leaf)
            QP += P_quad_[l_idx];
          if (!r_leaf)
            QP += P_quad_[r_idx];
          if (Ml > real(0) && Mr > real(0) && M > real(0)) {
            const vec6 dP = (Pr_sum / Mr) - (Pl_sum / Ml);
            const real coef = (Ml * Mr) / M;
            QP.noalias() += coef * (dP * dP.transpose());
          }
          P_quad_[uid] = QP;
        }
      }
    }
  }
};

/// ηa with η = diag(-1,1,1,1,1,-1); ⟨a,b⟩ = flat(a)·b.
inline vec6 lie_flat(const vec6 &a) {
  vec6 b = a;
  b[0] = -a[0];
  b[5] = -a[5];
  return b;
}

/// Σ m ⟨q, S−S̄⟩² = flat(q)ᵀ Q_S flat(q).
inline real lie_quad_form(const vec6 &q, const mat6 &Q) {
  const vec6 f = lie_flat(q);
  return f.dot(Q * f);
}

/// Half-width of `Ŝ ↦ ⟨q, Ŝ⟩` over an ambient AABB of hats (η-linear form).
inline real lie_dot_box_halfwidth(const vec6 &q, const vec6 &cmin,
                                  const vec6 &cmax) {
  // ⟨q,s⟩ = Σ η_i q_i s_i with η = diag(-1,1,1,1,1,-1).
  real lo = 0, hi = 0;
  for (int i = 0; i < 6; ++i) {
    const real eta_i = (i == 0 || i == 5) ? real(-1) : real(1);
    const real coeff = eta_i * q[i];
    if (coeff >= real(0)) {
      lo += coeff * cmin[i];
      hi += coeff * cmax[i];
    } else {
      lo += coeff * cmax[i];
      hi += coeff * cmin[i];
    }
  }
  return real(0.5) * (hi - lo);
}

/// Contact Barnes–Hut MAC: true ⇒ lump the node (do not open).
inline bool lie_contact_mac(const vec6 &qhat, const vec6 &mu, const vec6 &cmin,
                            const vec6 &cmax, real bh_eps,
                            real contact_floor = real(1e-8)) {
  if (bh_eps <= real(0))
    return false;
  const real sep = std::abs(lie_dot(qhat, mu));
  const real half = lie_dot_box_halfwidth(qhat, cmin, cmax);
  // Band must clear 0 by a floor (half=0 + tiny sep is still near contact).
  return (sep - half) > contact_floor && half < bh_eps * sep;
}

/// Point query in Lie-sphere space. Far clusters call `on_far(node_id)`;
/// leaves call `on_leaf(leaf_id, prim_id)`.
template <class OnFar, class OnLeaf>
void traverse_lie_opening(const lie_sphere_tree &tree, index_t query_id,
                          const vec6 &query_S, real bh_eps, OnFar &&on_far,
                          OnLeaf &&on_leaf) {
  (void)query_id;
  const auto &internal_nodes = tree.internal_nodes_;
  if (internal_nodes.empty()) {
    // Single leaf (or empty).
    if (!tree.indices_.empty())
      on_leaf(0, tree.get_index(0));
    return;
  }

  const vec6 qhat = lie_sphere_hat(query_S);
  arp::small_stack<index_t, 128> stack;
  stack.push_back(0);

  while (!stack.empty()) {
    const index_t node_id = stack.back();
    stack.pop_back();
    const auto &node = internal_nodes[static_cast<size_t>(node_id)];
    if (node.split == arp::UNULL)
      continue;

    if (lie_contact_mac(qhat, tree.mu(node_id), tree.hat_min(node_id),
                        tree.hat_max(node_id), bh_eps)) {
      on_far(node_id);
      continue;
    }

    if (arp::left_leaf(node)) {
      const index_t leaf_id = node.start;
      on_leaf(leaf_id, tree.get_index(static_cast<size_t>(leaf_id)));
    } else {
      stack.push_back(node.split);
    }

    if (arp::right_leaf(node)) {
      const index_t leaf_id = node.end;
      on_leaf(leaf_id, tree.get_index(static_cast<size_t>(leaf_id)));
    } else {
      stack.push_back(node.split + 1);
    }
  }
}

} // namespace albers
} // namespace gaudi

#endif
