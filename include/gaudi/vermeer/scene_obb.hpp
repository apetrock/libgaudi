#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <vector>

#include <Eigen/Eigenvalues>

#include "gaudi/common.h"
#include "gaudi/duchamp/demo_trait.hpp"
#include "gaudi/geometry_logger.hpp"

namespace gaudi {
namespace vermeer {

struct oriented_bbox {
  vec3 com = vec3::Zero();    // sample mean of primary geometry
  vec3 center = vec3::Zero(); // geometric OBB center (look-at)
  // Ascending eigenvalues: axes.col(0) smallest extent direction,
  // axes.col(2) largest extent direction.
  mat3 axes = mat3::Identity();
  vec3 extents = vec3::Zero(); // half-sizes along axes (includes extra_bbox)
  mat3 covariance = mat3::Zero();
  vec3 aabb_min = vec3::Zero();
  vec3 aabb_max = vec3::Zero();
  real sphere_radius = 0.0; // max distance from center to any point/corner
  bool ok = false;

  std::array<vec3, 8> corners() const {
    const vec3 a0 = axes.col(0) * extents[0];
    const vec3 a1 = axes.col(1) * extents[1];
    const vec3 a2 = axes.col(2) * extents[2];
    return {
        center - a0 - a1 - a2, center + a0 - a1 - a2,
        center - a0 + a1 - a2, center + a0 + a1 - a2,
        center - a0 - a1 + a2, center + a0 - a1 + a2,
        center - a0 + a1 + a2, center + a0 + a1 + a2,
    };
  }
};

inline bool is_finite_vec3(const vec3 &p) {
  return std::isfinite(p.x()) && std::isfinite(p.y()) && std::isfinite(p.z());
}

inline void append_snapshot_points(const std::optional<duchamp::mesh_snapshot> &snap,
                                   std::vector<vec3> &pts) {
  if (!snap)
    return;
  pts.reserve(pts.size() + snap->positions.size());
  for (const vec3 &p : snap->positions) {
    if (is_finite_vec3(p))
      pts.push_back(p);
  }
}

inline void append_rod_polyline_points(
    const std::optional<duchamp::rod_snapshot> &poly,
    std::vector<vec3> &pts) {
  if (!poly)
    return;
  pts.reserve(pts.size() + poly->positions.size());
  for (const vec3 &p : poly->positions) {
    if (is_finite_vec3(p))
      pts.push_back(p);
  }
}

inline oriented_bbox
oriented_bbox_from_points_and_bbox(const std::vector<vec3> &pts,
                                   const geometry_logger::logger_bbox &extra) {
  oriented_bbox out;
  const bool has_extra = extra.valid;
  if (pts.empty() && !has_extra)
    return out;

  // Build PCA basis from primary geometry when available (>= 3 points),
  // otherwise from the extra logger AABB corners.
  std::vector<vec3> pca_pts;
  if (pts.size() >= 3) {
    pca_pts = pts;
  } else if (has_extra) {
    const auto c = extra.corners();
    pca_pts.assign(c.begin(), c.end());
    for (const vec3 &p : pts)
      pca_pts.push_back(p);
  } else {
    pca_pts = pts;
  }

  vec3 mean = vec3::Zero();
  for (const vec3 &p : pca_pts)
    mean += p;
  mean /= real(pca_pts.size());

  mat3 C = mat3::Zero();
  for (const vec3 &p : pca_pts) {
    const vec3 d = p - mean;
    C += d * d.transpose();
  }
  C /= real(pca_pts.size());

  mat3 axes = mat3::Identity();
  if (pca_pts.size() >= 3) {
    Eigen::SelfAdjointEigenSolver<mat3> es(C);
    if (es.info() == Eigen::Success) {
      axes = es.eigenvectors();
      if (axes.determinant() < 0.0)
        axes.col(0) = -axes.col(0);
    }
  }

  out.com = mean;
  out.axes = axes;

  vec3 bmin = vec3::Constant(std::numeric_limits<real>::infinity());
  vec3 bmax = vec3::Constant(-std::numeric_limits<real>::infinity());
  vec3 amin = vec3::Constant(std::numeric_limits<real>::infinity());
  vec3 amax = vec3::Constant(-std::numeric_limits<real>::infinity());

  auto project_point = [&](const vec3 &p) {
    const vec3 q = axes.transpose() * (p - mean);
    bmin = bmin.cwiseMin(q);
    bmax = bmax.cwiseMax(q);
    amin = amin.cwiseMin(p);
    amax = amax.cwiseMax(p);
  };

  for (const vec3 &p : pts)
    project_point(p);
  if (has_extra) {
    for (const vec3 &c : extra.corners())
      project_point(c);
  }

  out.extents = real(0.5) * (bmax - bmin);
  const vec3 local_c = real(0.5) * (bmin + bmax);
  out.center = mean + axes * local_c;
  out.aabb_min = amin;
  out.aabb_max = amax;

  // Combine primary covariance with the outer box covariance when extra bounds
  // substantially expand the scene so viewpoint scoring sees the full extent.
  const vec3 e2 = out.extents.cwiseProduct(out.extents) / real(3.0);
  const mat3 box_C = axes * e2.asDiagonal() * axes.transpose();
  if (pts.size() >= 3) {
    const real tr_pts = C.trace();
    const real tr_box = box_C.trace();
    if (tr_box > real(2.0) * tr_pts && tr_box > real(1.0e-12)) {
      const real w_box = std::clamp((tr_box - tr_pts) / tr_box, real(0.0), real(0.75));
      out.covariance = (real(1.0) - w_box) * C + w_box * box_C;
    } else {
      out.covariance = C;
    }
  } else {
    out.covariance = box_C;
  }

  real r2 = 0.0;
  for (const vec3 &p : pts)
    r2 = std::max(r2, (p - out.center).squaredNorm());
  if (has_extra) {
    for (const vec3 &c : extra.corners())
      r2 = std::max(r2, (c - out.center).squaredNorm());
  }
  out.sphere_radius = std::sqrt(r2);
  out.ok = out.sphere_radius > real(1.0e-8);
  return out;
}

inline oriented_bbox oriented_bbox_from_points(const std::vector<vec3> &pts) {
  return oriented_bbox_from_points_and_bbox(pts, geometry_logger::logger_bbox{});
}

inline oriented_bbox
oriented_bbox_from_snapshots(const std::optional<duchamp::mesh_snapshot> &shell,
                             const std::optional<duchamp::mesh_snapshot> &rod) {
  std::vector<vec3> pts;
  pts.reserve((shell ? shell->positions.size() : 0) +
              (rod ? rod->positions.size() : 0));
  append_snapshot_points(shell, pts);
  append_snapshot_points(rod, pts);
  return oriented_bbox_from_points(pts);
}

inline oriented_bbox oriented_bbox_from_scene(
    const std::optional<duchamp::mesh_snapshot> &shell,
    const std::optional<duchamp::mesh_snapshot> &rod,
    const std::optional<duchamp::rod_snapshot> &rod_polyline,
    const geometry_logger::logger_bbox &logger_box,
    std::vector<vec3> *out_primary_pts = nullptr) {
  std::vector<vec3> local_pts;
  std::vector<vec3> &pts = out_primary_pts ? *out_primary_pts : local_pts;
  pts.clear();
  pts.reserve((shell ? shell->positions.size() : 0) +
              (rod ? rod->positions.size() : 0) +
              (rod_polyline ? rod_polyline->positions.size() : 0));
  append_snapshot_points(shell, pts);
  append_snapshot_points(rod, pts);
  append_rod_polyline_points(rod_polyline, pts);
  return oriented_bbox_from_points_and_bbox(pts, logger_box);
}

} // namespace vermeer
} // namespace gaudi
