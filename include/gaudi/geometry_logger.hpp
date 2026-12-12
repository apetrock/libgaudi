#ifndef __LIBGAUDI_GEOMETRY_LOGGER__
#define __LIBGAUDI_GEOMETRY_LOGGER__

#include "common.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace gaudi {
namespace geometry_logger {

struct logger_bbox {
  vec3 min = vec3::Constant(std::numeric_limits<real>::infinity());
  vec3 max = vec3::Constant(-std::numeric_limits<real>::infinity());
  bool valid = false;

  void reset() {
    min = vec3::Constant(std::numeric_limits<real>::infinity());
    max = vec3::Constant(-std::numeric_limits<real>::infinity());
    valid = false;
  }

  static bool is_finite(const vec3 &p) {
    return std::isfinite(p.x()) && std::isfinite(p.y()) && std::isfinite(p.z());
  }

  void expand_point(const vec3 &p) {
    if (!is_finite(p))
      return;
    if (!valid) {
      min = p;
      max = p;
      valid = true;
    } else {
      min = min.cwiseMin(p);
      max = max.cwiseMax(p);
    }
  }

  void expand_sphere(const vec3 &c, real r) {
    if (!is_finite(c) || !std::isfinite(r))
      return;
    const real rr = std::max(real(0.0), r);
    const vec3 rv(rr, rr, rr);
    expand_point(c - rv);
    expand_point(c + rv);
  }

  void expand_torus(const vec3 &c, const vec3 &axis, real major_r,
                    real minor_r) {
    if (!is_finite(c) || !is_finite(axis) || !std::isfinite(major_r) ||
        !std::isfinite(minor_r))
      return;
    const real R = std::max(real(0.0), major_r);
    const real r = std::max(real(0.0), minor_r);
    const real nlen = axis.norm();
    vec3 ext;
    if (nlen > real(1.0e-12)) {
      const vec3 n = axis / nlen;
      ext = vec3(
          R * std::sqrt(std::max(real(0.0), real(1.0) - n.x() * n.x())) + r,
          R * std::sqrt(std::max(real(0.0), real(1.0) - n.y() * n.y())) + r,
          R * std::sqrt(std::max(real(0.0), real(1.0) - n.z() * n.z())) + r);
    } else {
      ext = vec3::Constant(R + r);
    }
    expand_point(c - ext);
    expand_point(c + ext);
  }

  void merge(const logger_bbox &other) {
    if (!other.valid)
      return;
    expand_point(other.min);
    expand_point(other.max);
  }

  vec3 center() const {
    return valid ? vec3(real(0.5) * (min + max)) : vec3(vec3::Zero());
  }

  vec3 half_extents() const {
    return valid ? vec3(real(0.5) * (max - min)) : vec3(vec3::Zero());
  }

  std::array<vec3, 8> corners() const {
    return {
        vec3(min.x(), min.y(), min.z()), vec3(max.x(), min.y(), min.z()),
        vec3(min.x(), max.y(), min.z()), vec3(max.x(), max.y(), min.z()),
        vec3(min.x(), min.y(), max.z()), vec3(max.x(), min.y(), max.z()),
        vec3(min.x(), max.y(), max.z()), vec3(max.x(), max.y(), max.z()),
    };
  }
};

inline vec4 sdf4(double d) {
  const vec4 inside(0.0, 1.0, 0.0, 1.0);
  const vec4 outside(1.0, 0.0, 0.0, 1.0);
  if (d < 0.0)
    return std::abs(d) * inside;
  return std::abs(d) * outside;
}

constexpr real k_default_line_radius = 0.01;

struct logged_tri {
  vec3 p0;
  vec3 p1;
  vec3 p2;
  vec4 c0;
  vec4 c1;
  vec4 c2;
  vec3 n0 = vec3::Zero();
  vec3 n1 = vec3::Zero();
  vec3 n2 = vec3::Zero();
  bool has_normals = false;
};

// Geometry visualization functions
void line(const vec3 &p0, const vec3 &p1, const vec4 &color,
          real radius = k_default_line_radius);
void ext(const vec3 &mn, const vec3 &mx, const vec4 &col);
void frame(const mat3 &M, const vec3 &c, double C);
void point(const vec3 &p0, const vec4 &color);
void sphere(const vec3 &center, real radius, const vec4 &color);
void torus(const vec3 &center, const vec3 &axis, real major_radius,
           real minor_radius, const vec4 &color);
void tri(const vec3 &p0, const vec3 &p1, const vec3 &p2, const vec4 &color);
void tri(const vec3 &p0, const vec3 &p1, const vec3 &p2, const vec4 &c0,
         const vec4 &c1, const vec4 &c2);
void tri(const vec3 &p0, const vec3 &p1, const vec3 &p2, const vec4 &c0,
         const vec4 &c1, const vec4 &c2, const vec3 &n0, const vec3 &n1,
         const vec3 &n2);
void clear();

// Data access functions
const std::vector<vec3> &get_lines();
const std::vector<vec4> &get_line_colors();
const std::vector<vec3> &get_points();
const std::vector<vec4> &get_point_colors();
const std::vector<vec3> &get_tris();
const std::vector<vec4> &get_tri_colors();
/// Thread-safe move-and-clear of logged triangles (used by Vermeer frame capture).
std::vector<logged_tri> steal_tris();

/// Current-frame bounding box of primitives logged since the last clear/steal.
logger_bbox get_bbox();
/// Running session high-water bounding box across clears (until reset_running_bbox).
logger_bbox get_running_bbox();
/// Reset the running high-water bounding box (e.g. on demo reset).
void reset_running_bbox();
/// Thread-safe read-and-clear of the current-frame logger bounding box.
logger_bbox steal_bbox();

} // namespace geometry_logger
} // namespace gaudi

#endif
