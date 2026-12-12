#include "../include/wasm_geometry_logger.h"
#include "gaudi/geometry_logger.hpp"
#include "gaudi/common.h"
#include <vector>

namespace gaudi {
namespace geometry_logger {

static logger_bbox s_wasm_frame_bbox;
static logger_bbox s_wasm_running_bbox;

void line(const vec3 &p0, const vec3 &p1, const vec4 &color, real radius) {
    s_wasm_frame_bbox.expand_sphere(p0, radius);
    s_wasm_frame_bbox.expand_sphere(p1, radius);
    s_wasm_running_bbox.expand_sphere(p0, radius);
    s_wasm_running_bbox.expand_sphere(p1, radius);
    wasm_geometry_logger::line(p0, p1, color);
}

void box(const vec3 &cen, const vec3 &h, const vec4 &col) {
    s_wasm_frame_bbox.expand_point(cen - h);
    s_wasm_frame_bbox.expand_point(cen + h);
    s_wasm_running_bbox.expand_point(cen - h);
    s_wasm_running_bbox.expand_point(cen + h);
    wasm_geometry_logger::box(cen, h, col);
}

void ext(const vec3 &mn, const vec3 &mx, const vec4 &col) {
    s_wasm_frame_bbox.expand_point(mn);
    s_wasm_frame_bbox.expand_point(mx);
    s_wasm_running_bbox.expand_point(mn);
    s_wasm_running_bbox.expand_point(mx);
    wasm_geometry_logger::ext(mn, mx, col);
}

void frame(const mat3 &M, const vec3 &c, double C) {
    s_wasm_frame_bbox.expand_point(c);
    s_wasm_frame_bbox.expand_point(c + C * M.col(0));
    s_wasm_frame_bbox.expand_point(c + C * M.col(1));
    s_wasm_frame_bbox.expand_point(c + C * M.col(2));
    s_wasm_running_bbox.expand_point(c);
    s_wasm_running_bbox.expand_point(c + C * M.col(0));
    s_wasm_running_bbox.expand_point(c + C * M.col(1));
    s_wasm_running_bbox.expand_point(c + C * M.col(2));
    wasm_geometry_logger::frame(M, c, C);
}

void point(const vec3 &p0, const vec4 &color) {
    s_wasm_frame_bbox.expand_point(p0);
    s_wasm_running_bbox.expand_point(p0);
    wasm_geometry_logger::point(p0, color);
}

void sphere(const vec3 &center, real radius, const vec4 & /*color*/) {
    s_wasm_frame_bbox.expand_sphere(center, radius);
    s_wasm_running_bbox.expand_sphere(center, radius);
}

void torus(const vec3 &center, const vec3 &axis, real major_radius,
           real minor_radius, const vec4 & /*color*/) {
    s_wasm_frame_bbox.expand_torus(center, axis, major_radius, minor_radius);
    s_wasm_running_bbox.expand_torus(center, axis, major_radius, minor_radius);
}

void tri(const vec3 &p0, const vec3 &p1, const vec3 &p2,
         const vec4 & /*color*/) {
    s_wasm_frame_bbox.expand_point(p0);
    s_wasm_frame_bbox.expand_point(p1);
    s_wasm_frame_bbox.expand_point(p2);
    s_wasm_running_bbox.expand_point(p0);
    s_wasm_running_bbox.expand_point(p1);
    s_wasm_running_bbox.expand_point(p2);
}

void tri(const vec3 &p0, const vec3 &p1, const vec3 &p2,
         const vec4 & /*c0*/, const vec4 & /*c1*/, const vec4 & /*c2*/) {
    s_wasm_frame_bbox.expand_point(p0);
    s_wasm_frame_bbox.expand_point(p1);
    s_wasm_frame_bbox.expand_point(p2);
    s_wasm_running_bbox.expand_point(p0);
    s_wasm_running_bbox.expand_point(p1);
    s_wasm_running_bbox.expand_point(p2);
}

void clear() {
    s_wasm_frame_bbox.reset();
    wasm_geometry_logger::clear();
}

// Data access functions - these need to be implemented to return actual data from wasm_geometry_logger
const std::vector<vec3> &get_lines() {
    // TODO: Implement to return data from wasm_geometry_logger singleton
    static std::vector<vec3> empty;
    return empty;
}

const std::vector<vec4> &get_line_colors() {
    // TODO: Implement to return data from wasm_geometry_logger singleton
    static std::vector<vec4> empty;
    return empty;
}

const std::vector<vec3> &get_points() {
    // TODO: Implement to return data from wasm_geometry_logger singleton
    static std::vector<vec3> empty;
    return empty;
}

const std::vector<vec4> &get_point_colors() {
    // TODO: Implement to return data from wasm_geometry_logger singleton
    static std::vector<vec4> empty;
    return empty;
}

const std::vector<vec3> &get_tris() {
    static std::vector<vec3> empty;
    return empty;
}

const std::vector<vec4> &get_tri_colors() {
    static std::vector<vec4> empty;
    return empty;
}

std::vector<logged_tri> steal_tris() {
    return {};
}

logger_bbox get_bbox() {
    return s_wasm_frame_bbox;
}

logger_bbox get_running_bbox() {
    return s_wasm_running_bbox;
}

void reset_running_bbox() {
    s_wasm_running_bbox.reset();
}

logger_bbox steal_bbox() {
    logger_bbox out = s_wasm_frame_bbox;
    s_wasm_frame_bbox.reset();
    return out;
}

} // namespace geometry_logger
} // namespace gaudi 