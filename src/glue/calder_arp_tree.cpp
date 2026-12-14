#include "gaudi/glue/calder_arp_tree.hpp"

#include "gaudi/arp/aabb.hpp"
#include "gaudi/arp/arp.h"
#include "gaudi/arp/brute_force_tree.hpp"
#include "gaudi/arp/edge_cov_tree.hpp"
#include "gaudi/arp/hash_tree.hpp"

#include <array>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <vector>

namespace gaudi {
namespace glue {
namespace {

static_assert(sizeof(calder::radix_node) == sizeof(arp::radix_tree_node));
static_assert(alignof(calder::radix_node) == alignof(arp::radix_tree_node));
static_assert(offsetof(calder::radix_node, start) ==
              offsetof(arp::radix_tree_node, start));
static_assert(offsetof(calder::radix_node, end) ==
              offsetof(arp::radix_tree_node, end));
static_assert(offsetof(calder::radix_node, split) ==
              offsetof(arp::radix_tree_node, split));
static_assert(offsetof(calder::radix_node, parent) ==
              offsetof(arp::radix_tree_node, parent));

template <typename TreeT>
class arp_bvh_tree_backend final : public calder::bvh_tree_backend {
public:
  arp_bvh_tree_backend(const std::vector<index_t> &adjacency,
                       const std::vector<vec3> &vertices)
      : tree_(std::make_shared<TreeT>(vertices, adjacency)) {
    leaf_coms_.resize(tree_->coms_.size());
    for (size_t i = 0; i < tree_->coms_.size(); ++i) {
      leaf_coms_[i] = std::get<1>(tree_->coms_[i]);
    }
  }

  calder::bvh_view view() const override {
    calder::bvh_view v;
    v.indices = tree_->indices_.data();
    v.leaf_count = tree_->leaf_nodes_.size();
    v.internal_nodes = reinterpret_cast<const calder::radix_node *>(
        tree_->internal_nodes_.data());
    v.internal_count = tree_->internal_nodes_.size();
    v.leaf_nodes = reinterpret_cast<const calder::radix_node *>(
        tree_->leaf_nodes_.data());
    v.leaf_bboxes = tree_->bvh_.leaf.data();
    v.internal_bboxes = tree_->bvh_.internal.data();
    v.leaf_coms = leaf_coms_.data();
    v.verts = tree_->data_.data();
    v.vert_count = tree_->data_.size();
    v.adjacency = tree_->adjacency_.data();
    v.adjacency_count = tree_->adjacency_.size();
    v.simplex_stride = TreeT::kSimplexN;
    return v;
  }

  const std::vector<vec3> &verts() const override { return tree_->verts(); }
  const std::vector<index_t> &adjacency() const override {
    return tree_->adjacency();
  }

  index_t find_nearest_point(const vec3 &p) const override {
    if (!tree_ || tree_->leaf_nodes_.empty())
      return -1;
    const std::array<vec3, 1> q{p};
    return tree_->find_nearest(q);
  }

private:
  mutable typename TreeT::ptr tree_;
  std::vector<vec3> leaf_coms_;
};

template <int N>
calder::bvh_tree_backend::ptr
make_arp_bvh_n(const std::vector<index_t> &adjacency,
               const std::vector<vec3> &vertices,
               calder_arp_bvh_backend backend) {
  switch (backend) {
  case calder_arp_bvh_backend::aabb_tree:
    return std::make_shared<arp_bvh_tree_backend<arp::aabb_tree<N>>>(adjacency,
                                                                     vertices);
  case calder_arp_bvh_backend::brute_force:
    return std::make_shared<arp_bvh_tree_backend<arp::brute_force_tree<N>>>(
        adjacency, vertices);
  case calder_arp_bvh_backend::morton_bvh:
  default:
    return std::make_shared<arp_bvh_tree_backend<arp::bvh_tree<N>>>(adjacency,
                                                                    vertices);
  }
}

class arp_edge_cov_backend final : public calder::cov_tree_backend {
public:
  arp_edge_cov_backend(const std::vector<index_t> &adjacency,
                       const std::vector<vec3> &vertices)
      : tree_(arp::edge_cov_tree<2>::create(adjacency, vertices)) {}

  calder::cov_tree_view view() const override {
    calder::cov_tree_view v;
    v.indices = tree_->indices_.data();
    v.leaf_count = tree_->leaf_nodes_.size();
    v.internal_nodes = reinterpret_cast<const calder::radix_node *>(
        tree_->internal_nodes_.data());
    v.internal_count = tree_->internal_nodes_.size();
    v.leaf_nodes = reinterpret_cast<const calder::radix_node *>(
        tree_->leaf_nodes_.data());
    v.leaf_bboxes = tree_->bvh_.leaf.data();
    v.internal_bboxes = tree_->bvh_.internal.data();
    v.leaf_coms = tree_->leaf_mu_c_.data();
    v.verts = tree_->data_.data();
    v.vert_count = tree_->data_.size();
    v.adjacency = tree_->adjacency_.data();
    v.adjacency_count = tree_->adjacency_.size();
    v.simplex_stride = 2;
    v.mu_c = tree_->mu_c_.data();
    v.mu_T = tree_->mu_T_.data();
    v.leaf_mu_c = tree_->leaf_mu_c_.data();
    v.leaf_mu_T = tree_->leaf_mu_T_.data();
    v.theta = tree_->theta_.data();
    v.mass = tree_->mass_.data();
    v.leaf_mass = tree_->leaf_mass_.data();
    return v;
  }

  const std::vector<vec3> &verts() const override { return tree_->data_; }
  const std::vector<index_t> &adjacency() const override {
    return tree_->adjacency_;
  }

private:
  arp::edge_cov_tree<2>::ptr tree_;
};

} // namespace

calder::bvh_tree_backend::ptr
make_calder_arp_bvh_backend(int simplex_stride,
                            const std::vector<index_t> &adjacency,
                            const std::vector<vec3> &vertices,
                            calder_arp_bvh_backend backend) {
  switch (simplex_stride) {
  case 1:
    return make_arp_bvh_n<1>(adjacency, vertices, backend);
  case 2:
    return make_arp_bvh_n<2>(adjacency, vertices, backend);
  case 3:
    return make_arp_bvh_n<3>(adjacency, vertices, backend);
  default:
    throw std::invalid_argument("Unsupported simplex_stride for calder BVH");
  }
}

} // namespace glue

namespace calder {

bvh_tree_backend::ptr
make_default_bvh_backend(int simplex_stride,
                         const std::vector<index_t> &adjacency,
                         const std::vector<vec3> &vertices) {
  return glue::make_calder_arp_bvh_backend(
      simplex_stride, adjacency, vertices,
      glue::calder_arp_bvh_backend::morton_bvh);
}

cov_tree_backend::ptr
make_default_edge_cov_backend(const std::vector<index_t> &adjacency,
                              const std::vector<vec3> &vertices) {
  return std::make_shared<glue::arp_edge_cov_backend>(adjacency, vertices);
}

int default_edge_cov_build_count() {
  return arp::edge_cov_tree<2>::build_count();
}

} // namespace calder
} // namespace gaudi
