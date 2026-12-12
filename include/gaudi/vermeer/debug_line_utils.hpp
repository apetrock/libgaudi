#pragma once

#include <memory>
#include <vector>

#include <glm/glm.hpp>

#include "gaudi/duchamp/demo_trait.hpp"
#include "gaudi/vermeer/scene_frame.hpp"
#include "lewitt/debug_line_buffer.hpp"
#include "lewitt/debug_sphere_buffer.hpp"
#include "lewitt/debug_torus_buffer.hpp"
#include "lewitt/debug_tri_buffer.hpp"
#include "lewitt/geometry_logger.h"

namespace gaudi {
namespace vermeer {

inline std::vector<lewitt::debug_line_buffer::line>
lines_from_rod_snapshot(const duchamp::rod_snapshot &snapshot) {
  std::vector<lewitt::debug_line_buffer::line> lines;
  if (snapshot.positions.size() < 2) {
    return lines;
  }

  const glm::vec3 default_color(1.0f, 0.45f, 0.15f);
  // Positions are edge pairs: (p0,p1), (p0,p1), ...
  for (size_t i = 0; i + 1 < snapshot.positions.size(); i += 2) {
    lewitt::debug_line_buffer::line entry{};
    entry.p0 = glm::vec3(static_cast<float>(snapshot.positions[i].x()),
                         static_cast<float>(snapshot.positions[i].y()),
                         static_cast<float>(snapshot.positions[i].z()));
    entry.p1 = glm::vec3(static_cast<float>(snapshot.positions[i + 1].x()),
                         static_cast<float>(snapshot.positions[i + 1].y()),
                         static_cast<float>(snapshot.positions[i + 1].z()));
    if (i < snapshot.colors.size()) {
      entry.color = glm::vec3(static_cast<float>(snapshot.colors[i].x()),
                              static_cast<float>(snapshot.colors[i].y()),
                              static_cast<float>(snapshot.colors[i].z()));
    } else {
      entry.color = default_color;
    }
    entry.radius = 0.018f;
    lines.push_back(entry);
  }
  return lines;
}

inline void sync_debug_line_buffer_from_rod(const duchamp::demo_trait &demo,
                                            lewitt::debug_line_buffer &buffer) {
  buffer.clear();
  if (auto polyline = demo.rod_polyline()) {
    buffer.set_lines(lines_from_rod_snapshot(*polyline));
  }
}

inline void append_debug_lines_from_logger(std::vector<lewitt::debug_line_buffer::line> &lines) {
  const auto exported = lewitt::logger::geometry::export_lines();
  for (const auto &line : exported) {
    lines.push_back({glm::vec3(line.p0.x, line.p0.y, line.p0.z),
                     glm::vec3(line.p1.x, line.p1.y, line.p1.z),
                     glm::vec3(line.color.x, line.color.y, line.color.z),
                     line.radius});
  }
}

inline void apply_scene_debug_lines(const std::vector<scene_debug_line> &src,
                                    lewitt::debug_line_buffer &buffer) {
  std::vector<lewitt::debug_line_buffer::line> lines;
  lines.reserve(src.size());
  for (const auto &line : src) {
    lines.push_back({line.p0, line.p1, line.color, line.radius});
  }
  buffer.set_lines(lines);
}

inline void append_debug_line_buffer_from_logger(lewitt::debug_line_buffer &buffer) {
  std::vector<lewitt::debug_line_buffer::line> lines;
  append_debug_lines_from_logger(lines);
  for (const auto &line : lines) {
    buffer.add_line(line.p0, line.p1, line.color, line.radius);
  }
}

inline void sync_debug_line_buffer(const duchamp::demo_trait &demo,
                                   lewitt::debug_line_buffer &buffer) {
  std::vector<lewitt::debug_line_buffer::line> lines;
  if (auto polyline = demo.rod_polyline()) {
    lines = lines_from_rod_snapshot(*polyline);
  }
  append_debug_lines_from_logger(lines);
  buffer.set_lines(lines);
}

inline std::vector<std::weak_ptr<lewitt::debug_line_buffer>>
debug_line_weak_refs(const std::vector<lewitt::debug_line_buffer::ptr> &buffers) {
  std::vector<std::weak_ptr<lewitt::debug_line_buffer>> refs;
  refs.reserve(buffers.size());
  for (const auto &buffer : buffers) {
    refs.push_back(buffer);
  }
  return refs;
}

inline void apply_scene_debug_spheres(const std::vector<scene_debug_sphere> &src,
                                      lewitt::debug_sphere_buffer &buffer) {
  std::vector<lewitt::debug_sphere_buffer::sphere> spheres;
  spheres.reserve(src.size());
  for (const auto &s : src) {
    spheres.push_back({s.center, s.radius, s.color});
  }
  buffer.set_spheres(spheres);
}

inline void apply_scene_debug_tori(const std::vector<scene_debug_torus> &src,
                                   lewitt::debug_torus_buffer &buffer) {
  std::vector<lewitt::debug_torus_buffer::torus> tori;
  tori.reserve(src.size());
  for (const auto &t : src) {
    tori.push_back(
        {t.center, t.axis, t.major_radius, t.minor_radius, t.color});
  }
  buffer.set_tori(tori);
}

inline std::vector<std::weak_ptr<lewitt::debug_sphere_buffer>>
debug_sphere_weak_refs(
    const std::vector<lewitt::debug_sphere_buffer::ptr> &buffers) {
  std::vector<std::weak_ptr<lewitt::debug_sphere_buffer>> refs;
  refs.reserve(buffers.size());
  for (const auto &buffer : buffers) {
    refs.push_back(buffer);
  }
  return refs;
}

inline std::vector<std::weak_ptr<lewitt::debug_torus_buffer>>
debug_torus_weak_refs(
    const std::vector<lewitt::debug_torus_buffer::ptr> &buffers) {
  std::vector<std::weak_ptr<lewitt::debug_torus_buffer>> refs;
  refs.reserve(buffers.size());
  for (const auto &buffer : buffers) {
    refs.push_back(buffer);
  }
  return refs;
}

inline void apply_scene_debug_tris(const std::vector<scene_debug_tri> &src,
                                   lewitt::debug_tri_buffer &buffer) {
  std::vector<lewitt::debug_tri_buffer::tri> tris;
  tris.reserve(src.size());
  for (const auto &t : src) {
    tris.push_back(
        {t.p0, t.p1, t.p2, t.c0, t.c1, t.c2, t.n0, t.n1, t.n2, t.has_normals});
  }
  buffer.set_tris(tris);
}

inline std::vector<std::weak_ptr<lewitt::debug_tri_buffer>>
debug_tri_weak_refs(
    const std::vector<lewitt::debug_tri_buffer::ptr> &buffers) {
  std::vector<std::weak_ptr<lewitt::debug_tri_buffer>> refs;
  refs.reserve(buffers.size());
  for (const auto &buffer : buffers) {
    refs.push_back(buffer);
  }
  return refs;
}

} // namespace vermeer
} // namespace gaudi
