#ifndef GAUDI_GLUE_CALDER_ARP_TREE_HPP
#define GAUDI_GLUE_CALDER_ARP_TREE_HPP

#include "gaudi/calder/tree_port.hpp"

namespace gaudi {
namespace glue {

enum class calder_arp_bvh_backend {
  morton_bvh,
  aabb_tree,
  brute_force,
};

calder::bvh_tree_backend::ptr make_calder_arp_bvh_backend(
    int simplex_stride, const std::vector<index_t> &adjacency,
    const std::vector<vec3> &vertices,
    calder_arp_bvh_backend backend = calder_arp_bvh_backend::morton_bvh);

template <int N>
inline typename calder::simplex_tree<N>::ptr make_calder_arp_tree(
    const std::vector<index_t> &adjacency, const std::vector<vec3> &vertices,
    calder_arp_bvh_backend backend = calder_arp_bvh_backend::morton_bvh) {
  return calder::simplex_tree<N>::from_backend(
      make_calder_arp_bvh_backend(N, adjacency, vertices, backend));
}

} // namespace glue
} // namespace gaudi

#endif // GAUDI_GLUE_CALDER_ARP_TREE_HPP
