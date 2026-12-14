#include "gaudi/glue/hepworth_arp_ray.hpp"

#include "gaudi/arp/aabb.hpp"
#include "gaudi/arp/brute_force_tree.hpp"
#include "gaudi/arp/hash_tree.hpp"
#include "gaudi/arp/ray_traversal.hpp"

#include <memory>
#include <vector>

namespace gaudi {
namespace glue {
namespace {

template <typename TreeT>
class arp_triangle_ray_index final
    : public hepworth::block::triangle_ray_index {
public:
  void update(const std::vector<vec3> &vertices,
              const std::vector<index_t> &tri_adj) override {
    if (tri_adj.size() < 3) {
      tree_.reset();
      return;
    }
    if (!tree_) {
      tree_ = std::make_shared<TreeT>(vertices, tri_adj);
    } else {
      tree_->update(vertices, tri_adj);
    }
  }

  std::vector<hepworth::block::slab_ray_hit>
  ray_slop_pierce(const hepworth::block::slab_ray &ray,
                  real slop) const override {
    if (!tree_)
      return {};
    const arp::Ray arp_ray(ray.origin, ray.dir, ray.t_min, ray.t_max);
    const std::vector<arp::ray_hit<3>> raw =
        arp::ray_slop_pierce_tree(*tree_, arp_ray, slop);
    std::vector<hepworth::block::slab_ray_hit> out;
    out.reserve(raw.size());
    for (const arp::ray_hit<3> &h : raw) {
      hepworth::block::slab_ray_hit sh;
      sh.id = h.id;
      sh.t_ray = h.t_ray;
      sh.local.u = h.local.u;
      sh.local.v = h.local.v;
      sh.point = h.point;
      sh.valid = h.valid;
      out.push_back(sh);
    }
    return out;
  }

private:
  typename TreeT::ptr tree_;
};

} // namespace

hepworth::block::triangle_ray_index::ptr
make_hepworth_arp_triangle_ray_index(hepworth_arp_ray_backend backend) {
  switch (backend) {
  case hepworth_arp_ray_backend::aabb_tree:
    return std::make_shared<arp_triangle_ray_index<arp::aabb_tree<3>>>();
  case hepworth_arp_ray_backend::brute_force:
    return std::make_shared<arp_triangle_ray_index<arp::brute_force_tree<3>>>();
  case hepworth_arp_ray_backend::morton_bvh:
  default:
    return std::make_shared<arp_triangle_ray_index<arp::bvh_tree<3>>>();
  }
}

} // namespace glue

namespace hepworth {
namespace block {

triangle_ray_index::ptr make_default_triangle_ray_index() {
  return glue::make_hepworth_arp_triangle_ray_index(
      glue::hepworth_arp_ray_backend::morton_bvh);
}

} // namespace block
} // namespace hepworth
} // namespace gaudi
