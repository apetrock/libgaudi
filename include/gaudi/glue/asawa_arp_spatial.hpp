#ifndef GAUDI_GLUE_ASAWA_ARP_SPATIAL_HPP
#define GAUDI_GLUE_ASAWA_ARP_SPATIAL_HPP

#include "gaudi/asawa/spatial_index.hpp"

namespace gaudi {
namespace glue {

/// Concrete `arp` acceleration backends available through `gaudi::arp_glue`.
/// Header stays free of `arp` includes; all instantiations live in
/// `src/glue/asawa_arp_spatial.cpp`.
enum class asawa_arp_backend {
  /// Default 64-bit Morton/radix BVH (`arp::bvh_tree<N>`).
  morton_bvh,
  /// Half-space median-split AABB tree (`arp::aabb_tree<N>`).
  aabb_tree,
  /// Linear-scan reference backend (`arp::brute_force_tree<N>`).
  brute_force,
};

asawa::proximity_index::ptr
make_asawa_arp_edge_index(asawa_arp_backend backend = asawa_arp_backend::morton_bvh);

asawa::proximity_index::ptr
make_asawa_arp_face_index(asawa_arp_backend backend = asawa_arp_backend::morton_bvh);

} // namespace glue
} // namespace gaudi

#endif // GAUDI_GLUE_ASAWA_ARP_SPATIAL_HPP
