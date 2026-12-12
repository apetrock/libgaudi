#include "gaudi/geometry_logger.hpp"
#include "gaudi/common.h"
#include <cstdint>
#include <iostream>
#include <mutex>
#include <vector>

namespace gaudi {
namespace geometry_logger {

// Static data storage
static std::vector<vec3> s_lines;
static std::vector<vec4> s_line_colors;
static std::vector<vec3> s_points;
static std::vector<vec4> s_point_colors;
static std::vector<vec3> s_tris;
static std::vector<vec4> s_tri_colors;
static std::vector<vec3> s_tri_normals;
static std::vector<uint8_t> s_tri_has_normals;
static std::mutex s_tri_mutex;
static std::mutex s_bbox_mutex;
static logger_bbox s_frame_bbox;
static logger_bbox s_running_bbox;

// Geometry visualization functions
void line(const vec3 &p0, const vec3 &p1, const vec4 &color, real radius) {
    {
        std::lock_guard<std::mutex> lock(s_bbox_mutex);
        s_frame_bbox.expand_sphere(p0, radius);
        s_frame_bbox.expand_sphere(p1, radius);
        s_running_bbox.expand_sphere(p0, radius);
        s_running_bbox.expand_sphere(p1, radius);
    }
    s_lines.push_back(p0);
    s_lines.push_back(p1);
    s_line_colors.push_back(color);
    s_line_colors.push_back(color);
}

void ext(const vec3 &min, const vec3 &max, const vec4 &col) {
    // Bottom face
    line(vec3(min[0], min[1], min[2]), vec3(max[0], min[1], min[2]), col);
    line(vec3(max[0], min[1], min[2]), vec3(max[0], max[1], min[2]), col);
    line(vec3(max[0], max[1], min[2]), vec3(min[0], max[1], min[2]), col);
    line(vec3(min[0], max[1], min[2]), vec3(min[0], min[1], min[2]), col);

    // Top face
    /*
    line(vec3(min[0], min[1], max[2]), vec3(max[0], min[1], max[2]), col);
    line(vec3(max[0], min[1], max[2]), vec3(max[0], max[1], max[2]), col);
    line(vec3(max[0], max[1], max[2]), vec3(min[0], max[1], max[2]), col);
    line(vec3(min[0], max[1], max[2]), vec3(min[0], min[1], max[2]), col);
    */
    // Vertical edges
    line(vec3(min[0], min[1], min[2]), vec3(min[0], min[1], max[2]), col);
    line(vec3(max[0], min[1], min[2]), vec3(max[0], min[1], max[2]), col);
    line(vec3(max[0], max[1], min[2]), vec3(max[0], max[1], max[2]), col);
    line(vec3(min[0], max[1], min[2]), vec3(min[0], max[1], max[2]), col);
}

void frame(const mat3 &M, const vec3 &c, double C) {
    vec3 x_axis = C * M.col(0);
    vec3 y_axis = C * M.col(1);
    vec3 z_axis = C * M.col(2);

    line(c, c + x_axis, vec4(1.0, 0.0, 0.0, 1.0)); // X axis - red
    line(c, c + y_axis, vec4(0.0, 1.0, 0.0, 1.0)); // Y axis - green
    line(c, c + z_axis, vec4(0.0, 0.0, 1.0, 1.0)); // Z axis - blue
}

void point(const vec3 &p0, const vec4 &color) {
    {
        std::lock_guard<std::mutex> lock(s_bbox_mutex);
        s_frame_bbox.expand_point(p0);
        s_running_bbox.expand_point(p0);
    }
    s_points.push_back(p0);
    s_point_colors.push_back(color);
}

void sphere(const vec3 &center, real radius, const vec4 & /*color*/) {
    std::lock_guard<std::mutex> lock(s_bbox_mutex);
    s_frame_bbox.expand_sphere(center, radius);
    s_running_bbox.expand_sphere(center, radius);
}

void torus(const vec3 &center, const vec3 &axis, real major_radius,
           real minor_radius, const vec4 & /*color*/) {
    std::lock_guard<std::mutex> lock(s_bbox_mutex);
    s_frame_bbox.expand_torus(center, axis, major_radius, minor_radius);
    s_running_bbox.expand_torus(center, axis, major_radius, minor_radius);
}

void tri(const vec3 &p0, const vec3 &p1, const vec3 &p2, const vec4 &color) {
    tri(p0, p1, p2, color, color, color);
}

void tri(const vec3 &p0, const vec3 &p1, const vec3 &p2, const vec4 &c0,
         const vec4 &c1, const vec4 &c2) {
    {
        std::lock_guard<std::mutex> lock(s_bbox_mutex);
        s_frame_bbox.expand_point(p0);
        s_frame_bbox.expand_point(p1);
        s_frame_bbox.expand_point(p2);
        s_running_bbox.expand_point(p0);
        s_running_bbox.expand_point(p1);
        s_running_bbox.expand_point(p2);
    }
    std::lock_guard<std::mutex> lock(s_tri_mutex);
    s_tris.push_back(p0);
    s_tris.push_back(p1);
    s_tris.push_back(p2);
    s_tri_colors.push_back(c0);
    s_tri_colors.push_back(c1);
    s_tri_colors.push_back(c2);
    s_tri_normals.push_back(vec3::Zero());
    s_tri_normals.push_back(vec3::Zero());
    s_tri_normals.push_back(vec3::Zero());
    s_tri_has_normals.push_back(0);
}

void tri(const vec3 &p0, const vec3 &p1, const vec3 &p2, const vec4 &c0,
         const vec4 &c1, const vec4 &c2, const vec3 &n0, const vec3 &n1,
         const vec3 &n2) {
    {
        std::lock_guard<std::mutex> lock(s_bbox_mutex);
        s_frame_bbox.expand_point(p0);
        s_frame_bbox.expand_point(p1);
        s_frame_bbox.expand_point(p2);
        s_running_bbox.expand_point(p0);
        s_running_bbox.expand_point(p1);
        s_running_bbox.expand_point(p2);
    }
    std::lock_guard<std::mutex> lock(s_tri_mutex);
    s_tris.push_back(p0);
    s_tris.push_back(p1);
    s_tris.push_back(p2);
    s_tri_colors.push_back(c0);
    s_tri_colors.push_back(c1);
    s_tri_colors.push_back(c2);
    s_tri_normals.push_back(n0);
    s_tri_normals.push_back(n1);
    s_tri_normals.push_back(n2);
    s_tri_has_normals.push_back(1);
}

void clear() {
    s_lines.clear();
    s_line_colors.clear();
    s_points.clear();
    s_point_colors.clear();
    {
        std::lock_guard<std::mutex> lock(s_tri_mutex);
        s_tris.clear();
        s_tri_colors.clear();
        s_tri_normals.clear();
        s_tri_has_normals.clear();
    }
    std::lock_guard<std::mutex> lock(s_bbox_mutex);
    s_frame_bbox.reset();
}

// Data access functions
const std::vector<vec3> &get_lines() {
    return s_lines;
}

const std::vector<vec4> &get_line_colors() {
    return s_line_colors;
}

const std::vector<vec3> &get_points() {
    return s_points;
}

const std::vector<vec4> &get_point_colors() {
    return s_point_colors;
}

const std::vector<vec3> &get_tris() {
    return s_tris;
}

const std::vector<vec4> &get_tri_colors() {
    return s_tri_colors;
}

std::vector<logged_tri> steal_tris() {
    std::lock_guard<std::mutex> lock(s_tri_mutex);
    std::vector<logged_tri> out;
    const size_t n = s_tris.size() / 3;
    const bool has_norm_storage =
        (s_tri_normals.size() >= 3 * n) && (s_tri_has_normals.size() >= n);
    out.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        logged_tri lt{s_tris[3 * i + 0], s_tris[3 * i + 1], s_tris[3 * i + 2],
                      s_tri_colors[3 * i + 0], s_tri_colors[3 * i + 1],
                      s_tri_colors[3 * i + 2]};
        if (has_norm_storage && s_tri_has_normals[i] != 0) {
            lt.n0 = s_tri_normals[3 * i + 0];
            lt.n1 = s_tri_normals[3 * i + 1];
            lt.n2 = s_tri_normals[3 * i + 2];
            lt.has_normals = true;
        }
        out.push_back(lt);
    }
    s_tris.clear();
    s_tri_colors.clear();
    s_tri_normals.clear();
    s_tri_has_normals.clear();
    return out;
}

logger_bbox get_bbox() {
    std::lock_guard<std::mutex> lock(s_bbox_mutex);
    return s_frame_bbox;
}

logger_bbox get_running_bbox() {
    std::lock_guard<std::mutex> lock(s_bbox_mutex);
    return s_running_bbox;
}

void reset_running_bbox() {
    std::lock_guard<std::mutex> lock(s_bbox_mutex);
    s_running_bbox.reset();
}

logger_bbox steal_bbox() {
    std::lock_guard<std::mutex> lock(s_bbox_mutex);
    logger_bbox out = s_frame_bbox;
    s_frame_bbox.reset();
    return out;
}

} // namespace geometry_logger
} // namespace gaudi
