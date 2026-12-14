#ifndef GAUDI_GLUE_HEPWORTH_ARP_RAY_HPP
#define GAUDI_GLUE_HEPWORTH_ARP_RAY_HPP

#include "gaudi/hepworth/constraints/slab/ray_index.hpp"

namespace gaudi {
namespace glue {

enum class hepworth_arp_ray_backend {
  morton_bvh,
  aabb_tree,
  brute_force,
};

hepworth::block::triangle_ray_index::ptr make_hepworth_arp_triangle_ray_index(
    hepworth_arp_ray_backend backend = hepworth_arp_ray_backend::morton_bvh);

} // namespace glue
} // namespace gaudi

#endif // GAUDI_GLUE_HEPWORTH_ARP_RAY_HPP
