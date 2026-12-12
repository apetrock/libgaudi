#include "gaudi/geometry_logger.hpp"

#include <array>
#include <mutex>
#include <vector>

#include "lewitt/geometry_logger.h"

namespace gaudi {
namespace geometry_logger {
namespace {

constexpr float kDebugPointRadius = 0.025f;

glm::vec3 to_glm_vec3(const vec3 &v) {
  return glm::vec3(static_cast<float>(v.x()), static_cast<float>(v.y()),
                   static_cast<float>(v.z()));
}

glm::vec3 to_glm_color(const vec4 &v) {
  return glm::vec3(static_cast<float>(v.x()), static_cast<float>(v.y()),
                   static_cast<float>(v.z()));
}

std::mutex &tri_mutex() {
  static std::mutex m;
  return m;
}

std::vector<logged_tri> &tri_storage() {
  static std::vector<logged_tri> tris;
  return tris;
}

std::mutex &bbox_mutex() {
  static std::mutex m;
  return m;
}

logger_bbox &frame_bbox_storage() {
  static logger_bbox b;
  return b;
}

logger_bbox &running_bbox_storage() {
  static logger_bbox b;
  return b;
}

void record_sphere_bounds(const vec3 &c, real r) {
  std::lock_guard<std::mutex> lock(bbox_mutex());
  frame_bbox_storage().expand_sphere(c, r);
  running_bbox_storage().expand_sphere(c, r);
}

void record_segment_bounds(const vec3 &p0, const vec3 &p1, real r) {
  std::lock_guard<std::mutex> lock(bbox_mutex());
  frame_bbox_storage().expand_sphere(p0, r);
  frame_bbox_storage().expand_sphere(p1, r);
  running_bbox_storage().expand_sphere(p0, r);
  running_bbox_storage().expand_sphere(p1, r);
}

void record_torus_bounds(const vec3 &c, const vec3 &axis, real major_r,
                         real minor_r) {
  std::lock_guard<std::mutex> lock(bbox_mutex());
  frame_bbox_storage().expand_torus(c, axis, major_r, minor_r);
  running_bbox_storage().expand_torus(c, axis, major_r, minor_r);
}

void record_tri_bounds(const vec3 &p0, const vec3 &p1, const vec3 &p2) {
  std::lock_guard<std::mutex> lock(bbox_mutex());
  frame_bbox_storage().expand_point(p0);
  frame_bbox_storage().expand_point(p1);
  frame_bbox_storage().expand_point(p2);
  running_bbox_storage().expand_point(p0);
  running_bbox_storage().expand_point(p1);
  running_bbox_storage().expand_point(p2);
}

} // namespace

void line(const vec3 &p0, const vec3 &p1, const vec4 &color, real radius) {
  record_segment_bounds(p0, p1, radius);
  const std::array<glm::vec3, 2> segment = {to_glm_vec3(p0), to_glm_vec3(p1)};
  lewitt::logger::geometry::line(segment, to_glm_color(color),
                                 static_cast<float>(radius));
}

void box(const vec3 &cen, const vec3 &h, const vec4 &col) {
  const vec3 mn = cen - h;
  const vec3 mx = cen + h;
  vec3 p000(mn[0], mn[1], mn[2]);
  vec3 p001(mn[0], mn[1], mx[2]);
  vec3 p010(mn[0], mx[1], mn[2]);
  vec3 p011(mn[0], mx[1], mx[2]);

  vec3 p100(mx[0], mn[1], mn[2]);
  vec3 p101(mx[0], mn[1], mx[2]);
  vec3 p110(mx[0], mx[1], mn[2]);
  vec3 p111(mx[0], mx[1], mx[2]);

  line(p000, p001, col);
  line(p001, p011, col);
  line(p011, p010, col);
  line(p010, p000, col);



  /*
  line(vec3(mn[0], mn[1], mx[2]), vec3(mx[0], mn[1], mx[2]), col);
  line(vec3(mx[0], mn[1], mx[2]), vec3(mx[0], mx[1], mx[2]), col);
  line(vec3(mx[0], mx[1], mx[2]), vec3(mn[0], mx[1], mx[2]), col);
  line(vec3(mn[0], mx[1], mx[2]), vec3(mn[0], mn[1], mx[2]), col);

  line(vec3(mn[0], mn[1], mn[2]), vec3(mn[0], mn[1], mx[2]), col);
  line(vec3(mx[0], mn[1], mn[2]), vec3(mx[0], mn[1], mx[2]), col);
  line(vec3(mx[0], mx[1], mn[2]), vec3(mx[0], mx[1], mx[2]), col);
  line(vec3(mn[0], mx[1], mn[2]), vec3(mn[0], mx[1], mx[2]), col);
 */
}

void ext(const vec3 &mn, const vec3 &mx, const vec4 &col) {
  vec3 p000(mn[0], mn[1], mn[2]);
  vec3 p001(mn[0], mn[1], mx[2]);
  vec3 p010(mn[0], mx[1], mn[2]);
  vec3 p011(mn[0], mx[1], mx[2]);

  vec3 p100(mx[0], mn[1], mn[2]);
  vec3 p101(mx[0], mn[1], mx[2]);
  vec3 p110(mx[0], mx[1], mn[2]);
  vec3 p111(mx[0], mx[1], mx[2]);

  line(p101, p111, col);
  line(p000, p010, col);
  line(p100, p110, col);
  line(p001, p011, col);

  // y = mn
  line(p000, p100, col);
  line(p100, p101, col);
  line(p101, p001, col);
  line(p001, p000, col);

  // y = mx
  line(p010, p110, col);
  line(p110, p111, col);
  line(p111, p011, col);
  line(p011, p010, col);
}

void frame(const mat3 &M, const vec3 &c, double C) {
  line(c, c + C * M.col(0), vec4(1.0, 0.0, 0.0, 1.0));
  line(c, c + C * M.col(1), vec4(0.0, 1.0, 0.0, 1.0));
  line(c, c + C * M.col(2), vec4(0.0, 0.0, 1.0, 1.0));
}

void point(const vec3 &p0, const vec4 &color) {
  record_sphere_bounds(p0, static_cast<real>(kDebugPointRadius));
  lewitt::logger::geometry::point(to_glm_vec3(p0), to_glm_color(color),
                                  kDebugPointRadius);
}

void sphere(const vec3 &center, real radius, const vec4 &color) {
  record_sphere_bounds(center, radius);
  lewitt::logger::geometry::sphere(to_glm_vec3(center),
                                   static_cast<float>(radius),
                                   to_glm_color(color));
}

void torus(const vec3 &center, const vec3 &axis, real major_radius,
           real minor_radius, const vec4 &color) {
  record_torus_bounds(center, axis, major_radius, minor_radius);
  lewitt::logger::geometry::torus(to_glm_vec3(center), to_glm_vec3(axis),
                                  static_cast<float>(major_radius),
                                  static_cast<float>(minor_radius),
                                  to_glm_color(color));
}

void tri(const vec3 &p0, const vec3 &p1, const vec3 &p2, const vec4 &color) {
  tri(p0, p1, p2, color, color, color);
}

void tri(const vec3 &p0, const vec3 &p1, const vec3 &p2, const vec4 &c0,
         const vec4 &c1, const vec4 &c2) {
  record_tri_bounds(p0, p1, p2);
  std::lock_guard<std::mutex> lock(tri_mutex());
  tri_storage().push_back({p0, p1, p2, c0, c1, c2});
}

void tri(const vec3 &p0, const vec3 &p1, const vec3 &p2, const vec4 &c0,
         const vec4 &c1, const vec4 &c2, const vec3 &n0, const vec3 &n1,
         const vec3 &n2) {
  record_tri_bounds(p0, p1, p2);
  std::lock_guard<std::mutex> lock(tri_mutex());
  tri_storage().push_back({p0, p1, p2, c0, c1, c2, n0, n1, n2, true});
}

void clear() {
  lewitt::logger::geometry::clear();
  {
    std::lock_guard<std::mutex> lock(tri_mutex());
    tri_storage().clear();
  }
  {
    std::lock_guard<std::mutex> lock(bbox_mutex());
    frame_bbox_storage().reset();
  }
}

const std::vector<vec3> &get_lines() {
  static const std::vector<vec3> empty;
  return empty;
}

const std::vector<vec4> &get_line_colors() {
  static const std::vector<vec4> empty;
  return empty;
}

const std::vector<vec3> &get_points() {
  static const std::vector<vec3> empty;
  return empty;
}

const std::vector<vec4> &get_point_colors() {
  static const std::vector<vec4> empty;
  return empty;
}

const std::vector<vec3> &get_tris() {
  static const std::vector<vec3> empty;
  return empty;
}

const std::vector<vec4> &get_tri_colors() {
  static const std::vector<vec4> empty;
  return empty;
}

std::vector<logged_tri> steal_tris() {
  std::lock_guard<std::mutex> lock(tri_mutex());
  std::vector<logged_tri> out;
  out.swap(tri_storage());
  return out;
}

logger_bbox get_bbox() {
  std::lock_guard<std::mutex> lock(bbox_mutex());
  return frame_bbox_storage();
}

logger_bbox get_running_bbox() {
  std::lock_guard<std::mutex> lock(bbox_mutex());
  return running_bbox_storage();
}

void reset_running_bbox() {
  std::lock_guard<std::mutex> lock(bbox_mutex());
  running_bbox_storage().reset();
}

logger_bbox steal_bbox() {
  std::lock_guard<std::mutex> lock(bbox_mutex());
  logger_bbox out = frame_bbox_storage();
  frame_bbox_storage().reset();
  return out;
}

} // namespace geometry_logger
} // namespace gaudi
