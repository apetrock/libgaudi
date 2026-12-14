#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "gaudi/asawa/datums.hpp"
#include "gaudi/asawa/rod/rod.hpp"
#include "gaudi/asawa/shell/shell.hpp"
#include "gaudi/common.h"
#include "gaudi/duchamp/demo_trait.hpp"
#include "gaudi/vec_addendum.h"

namespace gaudi {
namespace duchamp {

inline mesh_snapshot make_shell_mesh_snapshot(asawa::shell::shell &mesh,
                                              const vec3 &color) {
  mesh_snapshot snapshot;
  snapshot.positions = asawa::get_vec_data(mesh, 0);

  const std::vector<index_t> face_vert_ids = mesh.get_face_vert_ids(true);
  snapshot.indices.reserve(face_vert_ids.size());
  std::transform(face_vert_ids.begin(), face_vert_ids.end(),
                 std::back_inserter(snapshot.indices),
                 [](index_t idx) { return static_cast<uint32_t>(idx); });

  snapshot.colors.assign(snapshot.positions.size(), color);
  return snapshot;
}

/// Per-vertex RGBA colors (vec4 alpha ignored; mapped to rgb for snapshot).
inline mesh_snapshot make_shell_mesh_snapshot(asawa::shell::shell &mesh,
                                              const std::vector<vec4> &colors) {
  mesh_snapshot snapshot;
  snapshot.positions = asawa::get_vec_data(mesh, 0);

  const std::vector<index_t> face_vert_ids = mesh.get_face_vert_ids(true);
  snapshot.indices.reserve(face_vert_ids.size());
  std::transform(face_vert_ids.begin(), face_vert_ids.end(),
                 std::back_inserter(snapshot.indices),
                 [](index_t idx) { return static_cast<uint32_t>(idx); });

  const size_t n = snapshot.positions.size();
  snapshot.colors.resize(n, vec3(0.7, 0.7, 0.7));
  for (size_t i = 0; i < n && i < colors.size(); ++i) {
    snapshot.colors[i] = colors[i].head<3>();
  }
  return snapshot;
}

namespace snapshot_detail {

inline mesh_snapshot make_rod_mesh_snapshot_impl(
    const asawa::rod::rod &rod, const std::vector<vec3> &x,
    const std::vector<quat> &u, const std::vector<vec3> *corner_colors,
    const vec3 &fallback_color, int section_count) {
  mesh_snapshot snapshot;
  if (rod.corner_count() == 0 || section_count < 3) {
    return snapshot;
  }

  const int Nc = section_count;
  const real radius = rod._r;

  matX section(3, Nc);
  for (int i = 0; i < Nc; ++i) {
    const real theta = 2.0 * M_PI * real(i) / real(Nc);
    section.col(i) << radius * cos(theta), radius * sin(theta), 0.0;
  }

  snapshot.positions.reserve(static_cast<size_t>(rod.corner_count()) *
                             static_cast<size_t>(Nc));
  snapshot.colors.reserve(static_cast<size_t>(rod.corner_count()) *
                          static_cast<size_t>(Nc));
  for (int i = 0; i < static_cast<int>(rod.corner_count()); ++i) {
    const vec3 center = i < static_cast<int>(x.size()) ? x[i] : vec3::Zero();
    const quat frame = i < static_cast<int>(u.size()) ? u[i] : quat::Identity();
    const matX section_world = frame.toRotationMatrix() * section;
    const vec3 col =
        (corner_colors && static_cast<size_t>(i) < corner_colors->size())
            ? (*corner_colors)[static_cast<size_t>(i)]
            : fallback_color;
    for (int j = 0; j < Nc; ++j) {
      snapshot.positions.push_back(center + section_world.col(j));
      snapshot.colors.push_back(col);
    }
  }

  snapshot.indices.reserve(static_cast<size_t>(rod.corner_count()) *
                           static_cast<size_t>(Nc) * 6);
  for (int i0 = 0; i0 < static_cast<int>(rod.corner_count()); ++i0) {
    const auto ci0 = asawa::rod::corner_id(i0);
    const auto ci1 = rod.next(ci0);
    if (ci1 < asawa::rod::corner_id(0)) {
      continue;
    }
    const int i1 = static_cast<int>(ci1);
    for (int j0 = 0; j0 < Nc; ++j0) {
      const int j1 = (j0 + 1) % Nc;
      const uint32_t v00 = static_cast<uint32_t>(Nc * i0 + j0);
      const uint32_t v01 = static_cast<uint32_t>(Nc * i0 + j1);
      const uint32_t v10 = static_cast<uint32_t>(Nc * i1 + j0);
      const uint32_t v11 = static_cast<uint32_t>(Nc * i1 + j1);
      snapshot.indices.push_back(v00);
      snapshot.indices.push_back(v01);
      snapshot.indices.push_back(v11);
      snapshot.indices.push_back(v00);
      snapshot.indices.push_back(v11);
      snapshot.indices.push_back(v10);
    }
  }

  return snapshot;
}

} // namespace snapshot_detail

inline mesh_snapshot make_rod_mesh_snapshot(const asawa::rod::rod &rod,
                                            const std::vector<vec3> &x,
                                            const std::vector<quat> &u,
                                            const vec3 &color,
                                            int section_count = 32) {
  return snapshot_detail::make_rod_mesh_snapshot_impl(rod, x, u, nullptr, color,
                                                      section_count);
}

inline mesh_snapshot make_rod_mesh_snapshot(const asawa::rod::rod &rod,
                                            const std::vector<vec3> &x,
                                            const std::vector<quat> &u,
                                            const std::vector<vec3> &corner_colors,
                                            const vec3 &fallback_color,
                                            int section_count = 32) {
  return snapshot_detail::make_rod_mesh_snapshot_impl(
      rod, x, u, &corner_colors, fallback_color, section_count);
}

inline mesh_snapshot make_rod_mesh_snapshot(const asawa::rod::rod &rod,
                                            const vec3 &color,
                                            int section_count = 32) {
  return make_rod_mesh_snapshot(rod, rod.x(), rod.u(), color, section_count);
}

inline mesh_snapshot make_rod_mesh_snapshot(const asawa::rod::rod &rod,
                                            const std::vector<vec3> &corner_colors,
                                            const vec3 &fallback_color,
                                            int section_count = 32) {
  return make_rod_mesh_snapshot(rod, rod.x(), rod.u(), corner_colors,
                                fallback_color, section_count);
}

inline rod_snapshot make_rod_snapshot(const asawa::rod::rod &rod,
                                      const vec3 &color) {
  // Emit one segment per rod edge (via next), as position pairs.
  // Debug-line conversion strides by 2 — do not assume corner-index order.
  rod_snapshot snapshot;
  snapshot.positions.reserve(rod.corner_count() * 2);
  snapshot.colors.reserve(rod.corner_count() * 2);
  for (size_t i = 0; i < rod.corner_count(); ++i) {
    const auto ci = asawa::rod::corner_id(static_cast<int>(i));
    const auto cj = rod.next(ci);
    if (cj < asawa::rod::corner_id(0)) {
      continue;
    }
    snapshot.positions.push_back(rod.x()[i]);
    snapshot.positions.push_back(rod.x()[static_cast<size_t>(cj)]);
    snapshot.colors.push_back(color);
    snapshot.colors.push_back(color);
  }
  return snapshot;
}

} // namespace duchamp
} // namespace gaudi
