#ifndef GAUDI_ASAWA_SPATIAL_INDEX_HPP
#define GAUDI_ASAWA_SPATIAL_INDEX_HPP

#include "gaudi/common.h"

#include <memory>
#include <vector>

namespace gaudi {
namespace asawa {

/// Consumer-owned proximity index port for simplex meshes and rods.
///
/// Keeps `asawa` completely independent of `arp` (and free of BVH/SimplexView
/// template instantiations). Concrete backends live in glue translation units
/// (e.g. `src/glue/asawa_arp_spatial.cpp` or a future Rust `gaudi-arp` FFI
/// crate), or can be injected directly at runtime in tests/demos.
struct proximity_index {
  using ptr = std::shared_ptr<proximity_index>;

  virtual ~proximity_index() = default;

  /// Rebuild or refresh the index from flat vertex positions and N-strided
  /// simplex vertex indices (N=2 for edges, N=3 for triangles).
  virtual void update(const std::vector<vec3> &vertices,
                      const std::vector<index_t> &adjacency) = 0;

  /// Return original simplex indices within Euclidean distance < tol of p.
  /// Implementations must be safe for concurrent read-only calls (OpenMP).
  virtual std::vector<index_t> find_point_neighbors(const vec3 &p,
                                                    real tol) const = 0;

  /// Return original simplex indices within Euclidean distance < tol of segment [a, b].
  /// Implementations must be safe for concurrent read-only calls (OpenMP).
  virtual std::vector<index_t> find_edge_neighbors(const vec3 &a, const vec3 &b,
                                                   real tol) const = 0;
};

/// Link-time default factories implemented by the spatial glue library
/// (`gaudi::arp_glue`). Swapping the linked glue target swaps the default
/// spatial backend for all `asawa` consumers without recompiling `asawa`.
proximity_index::ptr make_default_edge_index();
proximity_index::ptr make_default_face_index();

} // namespace asawa
} // namespace gaudi

#endif // GAUDI_ASAWA_SPATIAL_INDEX_HPP
