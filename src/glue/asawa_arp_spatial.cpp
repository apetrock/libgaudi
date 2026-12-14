#include "gaudi/glue/asawa_arp_spatial.hpp"

#include "gaudi/arp/aabb.hpp"
#include "gaudi/arp/arp.h"
#include "gaudi/arp/brute_force_tree.hpp"
#include "gaudi/arp/hash_tree.hpp"

#include <array>
#include <memory>
#include <vector>

namespace gaudi {
namespace glue {
namespace {

template <typename TreeT>
class arp_proximity_index final : public asawa::proximity_index {
public:
  void update(const std::vector<vec3> &vertices,
              const std::vector<index_t> &adjacency) override {
    if (adjacency.size() < static_cast<size_t>(TreeT::kSimplexN)) {
      tree_.reset();
      return;
    }
    if (!tree_) {
      tree_ = std::make_shared<TreeT>(vertices, adjacency);
    } else {
      tree_->update(vertices, adjacency);
    }
  }

  std::vector<index_t> find_point_neighbors(const vec3 &p,
                                            real tol) const override {
    if (!tree_)
      return {};
    const std::array<vec3, 1> q{p};
    return tree_->find_neighbors(q, tol);
  }

  std::vector<index_t> find_edge_neighbors(const vec3 &a, const vec3 &b,
                                           real tol) const override {
    if (!tree_)
      return {};
    const std::array<vec3, 2> q{a, b};
    return tree_->find_neighbors(q, tol);
  }

private:
  // Underlying arp tree queries are read-only / OpenMP-safe despite non-const
  // method qualification in legacy tree classes.
  mutable typename TreeT::ptr tree_;
};

} // namespace

asawa::proximity_index::ptr
make_asawa_arp_edge_index(asawa_arp_backend backend) {
  switch (backend) {
  case asawa_arp_backend::aabb_tree:
    return std::make_shared<arp_proximity_index<arp::aabb_tree<2>>>();
  case asawa_arp_backend::brute_force:
    return std::make_shared<arp_proximity_index<arp::brute_force_tree<2>>>();
  case asawa_arp_backend::morton_bvh:
  default:
    return std::make_shared<arp_proximity_index<arp::bvh_tree<2>>>();
  }
}

asawa::proximity_index::ptr
make_asawa_arp_face_index(asawa_arp_backend backend) {
  switch (backend) {
  case asawa_arp_backend::aabb_tree:
    return std::make_shared<arp_proximity_index<arp::aabb_tree<3>>>();
  case asawa_arp_backend::brute_force:
    return std::make_shared<arp_proximity_index<arp::brute_force_tree<3>>>();
  case asawa_arp_backend::morton_bvh:
  default:
    return std::make_shared<arp_proximity_index<arp::bvh_tree<3>>>();
  }
}

} // namespace glue

namespace asawa {

proximity_index::ptr make_default_edge_index() {
  return glue::make_asawa_arp_edge_index(glue::asawa_arp_backend::morton_bvh);
}

proximity_index::ptr make_default_face_index() {
  return glue::make_asawa_arp_face_index(glue::asawa_arp_backend::morton_bvh);
}

} // namespace asawa
} // namespace gaudi
