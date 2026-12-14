#ifndef GAUDI_ALBERS_RADIX_TREE_POD_HPP
#define GAUDI_ALBERS_RADIX_TREE_POD_HPP

#include "gaudi/common.h"

#include <Eigen/Eigenvalues>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <type_traits>
#include <vector>

namespace gaudi {
namespace albers {

constexpr index_t k_null_node = static_cast<index_t>(-1);

/// Minimal C-ABI / Rust `#[repr(C)]`-compatible binary radix tree node.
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

/// Bottom-up monoid reduction over radix_node arrays.
template <typename T, typename ReduceFn>
inline std::vector<T>
build_radix_pyramid(const std::vector<T> &leaf_data,
                    const std::vector<radix_node> &internal_nodes,
                    const std::vector<radix_node> &leaf_nodes,
                    ReduceFn &&reduce_fn,
                    const std::type_identity_t<T> &identity) {
  std::vector<T> internal_reduce(internal_nodes.size(), identity);
  for (size_t i = 0; i < leaf_data.size(); ++i) {
    const T &val = leaf_data[i];
    index_t depth = 0;
    index_t parent = leaf_nodes[i].parent;
    while (depth < 64 && parent != k_null_node) {
      internal_reduce[static_cast<size_t>(parent)] =
          reduce_fn(val, internal_reduce[static_cast<size_t>(parent)]);
      parent = internal_nodes[static_cast<size_t>(parent)].parent;
      ++depth;
    }
  }
  return internal_reduce;
}

/// 6D covariance accumulator + leading-axis eigensolver for Lie-sphere trees.
struct cov6_acc {
  mat6 C = mat6::Zero();
  index_t count = 0;
};

inline void append_cov6(cov6_acc &acc, const vec6 &u) {
  acc.C += u * u.transpose();
  ++acc.count;
}

inline mat6 build_cov6(const cov6_acc &acc) {
  if (acc.count == 0)
    return mat6::Zero();
  return acc.C / real(acc.count);
}

struct cov6_axis {
  vec6 axis = vec6::Zero();
  bool degenerate = true;
};

inline cov6_axis solve_cov6(const mat6 &cov) {
  Eigen::SelfAdjointEigenSolver<mat6> es(cov);
  cov6_axis out;
  if (es.info() != Eigen::Success)
    return out;
  vec6 axis = es.eigenvectors().col(5);
  if (es.eigenvalues()(5) < real(1e-18) || axis.squaredNorm() < real(1e-24))
    return out;
  axis.normalize();
  int k = 0;
  for (int i = 1; i < 6; ++i)
    if (std::abs(axis[i]) > std::abs(axis[k]))
      k = i;
  if (axis[k] < real(0))
    axis = -axis;
  out.axis = axis;
  out.degenerate = false;
  return out;
}

} // namespace albers
} // namespace gaudi

#endif // GAUDI_ALBERS_RADIX_TREE_POD_HPP
