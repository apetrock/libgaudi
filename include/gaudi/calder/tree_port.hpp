#ifndef GAUDI_CALDER_TREE_PORT_HPP
#define GAUDI_CALDER_TREE_PORT_HPP

#include "gaudi/common.h"
#include "gaudi/geometry_types.hpp"

#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <memory>
#include <type_traits>
#include <vector>

namespace gaudi {
namespace calder {

constexpr index_t k_null_node = static_cast<index_t>(-1);

/// C-ABI / Rust `#[repr(C)]`-compatible binary radix tree node.
/// Layout matches `arp::radix_tree_node` 1:1 for zero-copy views.
struct radix_node {
  index_t start = k_null_node;
  index_t end = k_null_node;
  index_t split = k_null_node;
  index_t parent = k_null_node;
};

inline bool left_leaf(const radix_node &n) { return n.split == n.start; }
inline bool right_leaf(const radix_node &n) { return n.split + 1 == n.end; }

/// Fixed-capacity stack for allocation-free tree traversals.
template <typename T, size_t Capacity = 128> class small_stack {
public:
  void push_back(T v) {
    assert(size_ < Capacity);
    data_[size_++] = v;
  }
  T back() const { return data_[size_ - 1]; }
  void pop_back() { --size_; }
  bool empty() const { return size_ == 0; }
  size_t size() const { return size_; }

private:
  T data_[Capacity];
  size_t size_ = 0;
};

/// Non-templated, zero-copy flat POD view of a binary BVH over N-simplices.
/// Walks directly over contiguous buffers with zero virtual dispatch.
struct bvh_view {
  const index_t *indices = nullptr;
  size_t leaf_count = 0;
  const radix_node *internal_nodes = nullptr;
  size_t internal_count = 0;
  const radix_node *leaf_nodes = nullptr;
  const ext::extents_t *leaf_bboxes = nullptr;
  const ext::extents_t *internal_bboxes = nullptr;
  const vec3 *leaf_coms = nullptr;
  const vec3 *verts = nullptr;
  size_t vert_count = 0;
  const index_t *adjacency = nullptr;
  size_t adjacency_count = 0;
  int simplex_stride = 0;

  bool empty() const { return leaf_count == 0; }
  bool has_bbox() const {
    return leaf_bboxes != nullptr && internal_bboxes != nullptr;
  }

  index_t index(index_t sorted_leaf_id) const { return indices[sorted_leaf_id]; }
  index_t get_index(index_t sorted_leaf_id) const {
    return indices[sorted_leaf_id];
  }
  index_t leaf_parent(index_t leaf_id) const {
    return leaf_nodes[leaf_id].parent;
  }
  index_t internal_parent(index_t node_id) const {
    return internal_nodes[node_id].parent;
  }

  const ext::extents_t &leaf_bbox(index_t leaf_id) const {
    return leaf_bboxes[leaf_id];
  }
  const ext::extents_t &internal_bbox(index_t node_id) const {
    return internal_bboxes[node_id];
  }

  vec3 leaf_com(index_t leaf_id) const {
    if (leaf_coms)
      return leaf_coms[leaf_id];
    const index_t orig = indices[leaf_id];
    vec3 c = vec3::Zero();
    for (int k = 0; k < simplex_stride; ++k) {
      c += verts[adjacency[static_cast<size_t>(orig) * simplex_stride + k]];
    }
    return simplex_stride > 0 ? vec3(c / real(simplex_stride)) : c;
  }

  template <int N> std::array<vec3, N> leaf_simplex(index_t leaf_id) const {
    const index_t orig = indices[leaf_id];
    std::array<vec3, N> out;
    for (int k = 0; k < N; ++k) {
      out[static_cast<size_t>(k)] =
          verts[adjacency[static_cast<size_t>(orig) * N + k]];
    }
    return out;
  }
};

/// Flat POD view of a 6D position+tangent covariance tree over edges.
struct cov_tree_view : bvh_view {
  const vec3 *mu_c = nullptr;
  const vec3 *mu_T = nullptr;
  const vec3 *leaf_mu_c = nullptr;
  const vec3 *leaf_mu_T = nullptr;
  const real *theta = nullptr;
  const real *mass = nullptr;
  const real *leaf_mass = nullptr;

  real r_x(index_t internal_id) const {
    return ext::dist_from_farthest(internal_bboxes[internal_id],
                                   mu_c[internal_id]);
  }
  real leaf_r_x(index_t leaf_id) const {
    return ext::dist_from_farthest(leaf_bboxes[leaf_id], leaf_mu_c[leaf_id]);
  }
  real cone_radius(index_t internal_id) const {
    return real(2) * std::sin(real(0.5) * theta[internal_id]);
  }
};

/// Bottom-up monoid map/reduce over any `bvh_view`.
template <typename Q0, typename Q1, typename LeafMapFn, typename NodeReduceFn>
inline std::vector<Q1> build_pyramid(const bvh_view &view,
                                     const std::vector<Q0> &leaf_data,
                                     LeafMapFn &&leaf_map,
                                     NodeReduceFn &&node_reduce,
                                     const Q1 &identity) {
  std::vector<Q1> internal_reduce(view.internal_count, identity);
  for (size_t i = 0; i < leaf_data.size(); ++i) {
    Q1 mapped = leaf_map(leaf_data[i], identity);
    index_t depth = 0;
    index_t parent = view.leaf_parent(static_cast<index_t>(i));
    while (depth < 64 && parent != k_null_node) {
      internal_reduce[static_cast<size_t>(parent)] =
          node_reduce(mapped, internal_reduce[static_cast<size_t>(parent)]);
      parent = view.internal_parent(parent);
      ++depth;
    }
  }
  return internal_reduce;
}

template <typename T, typename ReduceFn>
inline std::vector<T> build_pyramid(const bvh_view &view,
                                    const std::vector<T> &data,
                                    ReduceFn &&reduce_func,
                                    const std::type_identity_t<T> &default_val) {
  return build_pyramid<T, T>(
      view, data,
      [&](const T &a, const T &b) -> T { return reduce_func(a, b); },
      [&](const T &a, const T &b) -> T { return reduce_func(a, b); },
      default_val);
}

/// Abstract backend owning the flat buffers exposed via `bvh_view`.
struct bvh_tree_backend {
  using ptr = std::shared_ptr<bvh_tree_backend>;
  virtual ~bvh_tree_backend() = default;

  virtual bvh_view view() const = 0;
  virtual const std::vector<vec3> &verts() const = 0;
  virtual const std::vector<index_t> &adjacency() const = 0;
  virtual index_t find_nearest_point(const vec3 &p) const = 0;
};

/// Link-time default BVH backend factory implemented in `gaudi::arp_glue`.
bvh_tree_backend::ptr
make_default_bvh_backend(int simplex_stride,
                         const std::vector<index_t> &adjacency,
                         const std::vector<vec3> &vertices);

/// Concrete handle for a calder BVH over N-simplices (N = 1, 2, or 3).
/// Not templated on backend; caches flat `bvh_view` for zero-virtual traversal.
template <int N> class simplex_tree {
public:
  static constexpr int kSimplexN = N;
  using ptr = std::shared_ptr<simplex_tree<N>>;

  static ptr create(const std::vector<index_t> &adjacency,
                    const std::vector<vec3> &vertices, int lvl = 16) {
    (void)lvl;
    return std::make_shared<simplex_tree<N>>(
        make_default_bvh_backend(N, adjacency, vertices));
  }

  static ptr from_backend(bvh_tree_backend::ptr backend) {
    return std::make_shared<simplex_tree<N>>(std::move(backend));
  }

  explicit simplex_tree(bvh_tree_backend::ptr backend)
      : backend_(std::move(backend)) {
    if (backend_)
      view_ = backend_->view();
  }

  const bvh_view &view() const { return view_; }
  size_t leaf_count() const { return view_.leaf_count; }
  size_t internal_count() const { return view_.internal_count; }
  bool empty() const { return view_.empty(); }

  index_t get_index(size_t i) const {
    return view_.indices[static_cast<index_t>(i)];
  }
  const ext::extents_t &leaf_bbox(index_t i) const {
    return view_.leaf_bboxes[i];
  }
  const ext::extents_t &internal_bbox(index_t i) const {
    return view_.internal_bboxes[i];
  }
  vec3 leaf_com(index_t i) const { return view_.leaf_com(i); }
  std::array<vec3, N> leaf_simplex(index_t i) const {
    return view_.template leaf_simplex<N>(i);
  }

  const std::vector<vec3> &verts() const { return backend_->verts(); }
  const std::vector<index_t> &adjacency() const {
    return backend_->adjacency();
  }

  index_t find_nearest(const vec3 &p) const {
    return backend_ ? backend_->find_nearest_point(p) : -1;
  }
  index_t find_nearest(const std::array<vec3, 1> &q) const {
    return find_nearest(q[0]);
  }

private:
  bvh_tree_backend::ptr backend_;
  bvh_view view_{};
};

using T1 = simplex_tree<1>;
using T2 = simplex_tree<2>;
using T3 = simplex_tree<3>;

/// Abstract backend owning a 6D position+tangent covariance tree over edges.
struct cov_tree_backend {
  using ptr = std::shared_ptr<cov_tree_backend>;
  virtual ~cov_tree_backend() = default;

  virtual cov_tree_view view() const = 0;
  virtual const std::vector<vec3> &verts() const = 0;
  virtual const std::vector<index_t> &adjacency() const = 0;
};

cov_tree_backend::ptr
make_default_edge_cov_backend(const std::vector<index_t> &adjacency,
                              const std::vector<vec3> &vertices);

int default_edge_cov_build_count();

/// Concrete handle for a calder edge covariance tree (no `arp` includes).
class edge_cov_tree {
public:
  static constexpr int kSimplexN = 2;
  using ptr = std::shared_ptr<edge_cov_tree>;

  static ptr create(const std::vector<index_t> &adjacency,
                    const std::vector<vec3> &vertices) {
    return std::make_shared<edge_cov_tree>(
        make_default_edge_cov_backend(adjacency, vertices));
  }

  static ptr from_backend(cov_tree_backend::ptr backend) {
    return std::make_shared<edge_cov_tree>(std::move(backend));
  }

  static int build_count() { return default_edge_cov_build_count(); }

  explicit edge_cov_tree(cov_tree_backend::ptr backend)
      : backend_(std::move(backend)) {
    if (backend_)
      view_ = backend_->view();
  }

  const cov_tree_view &view() const { return view_; }
  size_t leaf_count() const { return view_.leaf_count; }
  size_t internal_count() const { return view_.internal_count; }
  bool empty() const { return view_.empty(); }

  index_t get_index(size_t i) const { return view_.indices[i]; }
  const radix_node &internal_node(index_t id) const {
    return view_.internal_nodes[id];
  }
  const vec3 &mu_c(index_t internal_id) const {
    return view_.mu_c[internal_id];
  }
  const vec3 &mu_T(index_t internal_id) const {
    return view_.mu_T[internal_id];
  }
  real r_x(index_t internal_id) const { return view_.r_x(internal_id); }
  real leaf_r_x(index_t leaf_id) const { return view_.leaf_r_x(leaf_id); }
  real theta(index_t internal_id) const { return view_.theta[internal_id]; }
  real r_T(index_t internal_id) const { return view_.cone_radius(internal_id); }
  real mass(index_t internal_id) const { return view_.mass[internal_id]; }
  real leaf_mass(index_t leaf_id) const { return view_.leaf_mass[leaf_id]; }

  const std::vector<vec3> &verts() const { return backend_->verts(); }
  const std::vector<index_t> &adjacency() const {
    return backend_->adjacency();
  }

private:
  cov_tree_backend::ptr backend_;
  cov_tree_view view_{};
};

/// Convert either a native `calder` tree (`simplex_tree<N>`, `edge_cov_tree`,
/// `bvh_view`) or any legacy `arp` tree exposing canonical arrays into a
/// zero-copy `bvh_view` without requiring any `arp` headers in `calder`.
inline bvh_view to_bvh_view(const bvh_view &v) { return v; }

template <typename TreeT> inline bvh_view to_bvh_view(const TreeT &tree) {
  if constexpr (requires {
                  { tree.view() } -> std::convertible_to<bvh_view>;
                }) {
    return static_cast<bvh_view>(tree.view());
  } else if constexpr (requires {
                         tree.indices_;
                         tree.internal_nodes_;
                         tree.leaf_nodes_;
                       }) {
    using NodeT = typename std::decay_t<decltype(tree.internal_nodes_)>::value_type;
    static_assert(sizeof(NodeT) == sizeof(radix_node) &&
                      alignof(NodeT) == alignof(radix_node),
                  "Tree node layout must match calder::radix_node");
    bvh_view v;
    v.indices = tree.indices_.data();
    v.leaf_count = tree.leaf_nodes_.size();
    v.internal_nodes =
        reinterpret_cast<const radix_node *>(tree.internal_nodes_.data());
    v.internal_count = tree.internal_nodes_.size();
    v.leaf_nodes =
        reinterpret_cast<const radix_node *>(tree.leaf_nodes_.data());
    if constexpr (requires {
                    tree.bvh_.leaf;
                    tree.bvh_.internal;
                  }) {
      v.leaf_bboxes = tree.bvh_.leaf.data();
      v.internal_bboxes = tree.bvh_.internal.data();
    }
    return v;
  } else {
    // Handles arp::tree_view-like types exposing indices()/internal_nodes()/leaf_nodes().
    using NodeT =
        typename std::decay_t<decltype(tree.internal_nodes())>::value_type;
    static_assert(sizeof(NodeT) == sizeof(radix_node) &&
                      alignof(NodeT) == alignof(radix_node),
                  "Tree view node layout must match calder::radix_node");
    bvh_view v;
    v.indices = tree.indices().data();
    v.leaf_count = tree.leaf_count();
    v.internal_nodes =
        reinterpret_cast<const radix_node *>(tree.internal_nodes().data());
    v.internal_count = tree.internal_count();
    v.leaf_nodes =
        reinterpret_cast<const radix_node *>(tree.leaf_nodes().data());
    if (tree.has_bbox()) {
      v.leaf_bboxes = &tree.leaf_bbox(0);
      v.internal_bboxes = &tree.internal_bbox(0);
    }
    return v;
  }
}

/// Point query against a covariance tree (position box + tangent cone MAC).
/// Runs directly over flat `cov_tree_view` arrays with zero virtual calls.
template <class OnFar, class OnLeaf>
inline void traverse_cov_opening(const edge_cov_tree &tree, index_t query_id,
                                 const vec3 &query, real box_eps, real cone_eps,
                                 OnFar &&on_far, OnLeaf &&on_leaf) {
  const cov_tree_view &v = tree.view();
  if (v.internal_count == 0)
    return;

  small_stack<index_t, 128> stack;
  stack.push_back(0);

  while (!stack.empty()) {
    const index_t node_id = stack.back();
    stack.pop_back();
    const radix_node &node = v.internal_nodes[node_id];
    if (node.split == k_null_node)
      continue;

    const real dist = (query - v.mu_c[node_id]).norm();
    if (box_eps > real(0) && cone_eps > real(0) &&
        v.r_x(node_id) < dist * box_eps &&
        v.cone_radius(node_id) < cone_eps) {
      on_far(node_id, query_id, query);
      continue;
    }

    if (left_leaf(node)) {
      const index_t leaf_id = node.start;
      on_leaf(leaf_id, v.indices[leaf_id], query_id, query);
    } else {
      stack.push_back(node.split);
    }

    if (right_leaf(node)) {
      const index_t leaf_id = node.end;
      on_leaf(leaf_id, v.indices[leaf_id], query_id, query);
    } else {
      stack.push_back(node.split + 1);
    }
  }
}

} // namespace calder
} // namespace gaudi

#endif // GAUDI_CALDER_TREE_PORT_HPP
