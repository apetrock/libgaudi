#ifndef GAUDI_HEPWORTH_SLAB_RAY_INDEX_HPP
#define GAUDI_HEPWORTH_SLAB_RAY_INDEX_HPP

#include "gaudi/common.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

struct slab_ray {
  vec3 origin = vec3::Zero();
  vec3 dir = vec3::UnitZ();
  real t_min = real(0);
  real t_max = std::numeric_limits<real>::infinity();

  slab_ray() = default;
  slab_ray(vec3 origin_in, vec3 dir_in, real t_min_in = real(0),
           real t_max_in = std::numeric_limits<real>::infinity())
      : origin(std::move(origin_in)), dir(std::move(dir_in)), t_min(t_min_in),
        t_max(t_max_in) {
    const real n = dir.norm();
    if (n > real(1e-12))
      dir /= n;
  }

  vec3 at(real t) const { return origin + t * dir; }
};

struct slab_tri_local {
  real u = real(0);
  real v = real(0);
  real w() const { return real(1) - u - v; }
};

struct slab_ray_hit {
  index_t id = -1;
  real t_ray = real(0);
  slab_tri_local local{};
  vec3 point = vec3::Zero();
  bool valid = false;
};

inline real slab_ray_distance_to_point(const slab_ray &ray, const vec3 &p) {
  const vec3 w = p - ray.origin;
  const vec3 perp = w - ray.dir * w.dot(ray.dir);
  return perp.norm();
}

inline std::optional<slab_ray_hit>
slab_ray_pierce_triangle(const slab_ray &ray, const vec3 &v0, const vec3 &v1,
                         const vec3 &v2, index_t id = -1,
                         real eps = real(1e-8)) {
  const vec3 e1 = v1 - v0;
  const vec3 e2 = v2 - v0;
  const vec3 pvec = ray.dir.cross(e2);
  const real det = e1.dot(pvec);
  if (std::abs(det) < eps)
    return std::nullopt;

  const vec3 tvec = ray.origin - v0;
  const real u = tvec.dot(pvec) / det;
  if (u < -eps || u > real(1) + eps)
    return std::nullopt;

  const vec3 qvec = tvec.cross(e1);
  const real v = ray.dir.dot(qvec) / det;
  if (v < -eps || u + v > real(1) + eps)
    return std::nullopt;

  const real t = e2.dot(qvec) / det;
  if (t < ray.t_min - eps || t > ray.t_max + eps)
    return std::nullopt;

  slab_ray_hit out;
  out.id = id;
  out.t_ray = t;
  out.local.u = u;
  out.local.v = v;
  out.point = ray.at(t);
  out.valid = true;
  return out;
}

struct slab_ray_hit_heap_cmp {
  const slab_ray *ray = nullptr;

  bool operator()(const slab_ray_hit &a, const slab_ray_hit &b) const {
    constexpr real tie = real(1e-10);
    if (a.t_ray > b.t_ray + tie)
      return true;
    if (b.t_ray > a.t_ray + tie)
      return false;
    if (!ray)
      return false;
    return slab_ray_distance_to_point(*ray, a.point) >
           slab_ray_distance_to_point(*ray, b.point);
  }
};

inline void slab_ray_hits_make_min_heap(std::vector<slab_ray_hit> &hits,
                                        const slab_ray *ray = nullptr) {
  std::make_heap(hits.begin(), hits.end(), slab_ray_hit_heap_cmp{ray});
}

inline slab_ray_hit slab_ray_hits_pop_min(std::vector<slab_ray_hit> &hits,
                                          const slab_ray *ray = nullptr) {
  std::pop_heap(hits.begin(), hits.end(), slab_ray_hit_heap_cmp{ray});
  slab_ray_hit out = hits.back();
  hits.pop_back();
  return out;
}

/// Consumer-owned triangle fat-ray query port for hepworth slab stencils.
/// Keeps `hepworth` completely free of `arp` includes and BVH templates.
struct triangle_ray_index {
  using ptr = std::shared_ptr<triangle_ray_index>;

  virtual ~triangle_ray_index() = default;

  virtual void update(const std::vector<vec3> &vertices,
                      const std::vector<index_t> &tri_adj) = 0;

  virtual std::vector<slab_ray_hit> ray_slop_pierce(const slab_ray &ray,
                                                    real slop) const = 0;
};

/// Link-time default factory implemented in `gaudi::arp_glue`.
triangle_ray_index::ptr make_default_triangle_ray_index();

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif // GAUDI_HEPWORTH_SLAB_RAY_INDEX_HPP
