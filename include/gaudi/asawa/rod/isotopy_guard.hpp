#ifndef GAUDI_ASAWA_ROD_ISOTOPY_GUARD_HPP
#define GAUDI_ASAWA_ROD_ISOTOPY_GUARD_HPP

#include <algorithm>
#include <cmath>
#include <vector>

#include "gaudi/asawa/rod/rod.hpp"
#include "gaudi/common.h"

namespace gaudi {
namespace asawa {
namespace rod {

struct segment_closest_result {
  real dist = real(0);
  real s = real(0);
  real u = real(0);
  vec3 dP = vec3::Zero(); ///< p_A(s) - p_B(u)
};

/// Exact clamped 3D segment-segment closest points (Ericson §5.1.9).
/// Handles zero-length segments cleanly without division by zero.
inline segment_closest_result
segment_segment_closest(const vec3 &a0, const vec3 &a1, const vec3 &b0,
                        const vec3 &b1) {
  constexpr real eps = real(1e-24);
  const vec3 d1 = a1 - a0;
  const vec3 d2 = b1 - b0;
  const vec3 r = a0 - b0;
  const real a = d1.squaredNorm();
  const real e = d2.squaredNorm();
  const real f = d2.dot(r);

  real s = real(0);
  real t = real(0);

  if (a <= eps && e <= eps) {
    s = real(0);
    t = real(0);
  } else if (a <= eps) {
    s = real(0);
    t = std::clamp(f / e, real(0), real(1));
  } else {
    const real c = d1.dot(r);
    if (e <= eps) {
      t = real(0);
      s = std::clamp(-c / a, real(0), real(1));
    } else {
      const real b = d1.dot(d2);
      const real denom = a * e - b * b;
      if (denom > eps * std::max(real(1), a * e)) {
        s = std::clamp((b * f - c * e) / denom, real(0), real(1));
      } else {
        s = real(0);
      }
      t = (b * s + f) / e;
      if (t < real(0)) {
        t = real(0);
        s = std::clamp(-c / a, real(0), real(1));
      } else if (t > real(1)) {
        t = real(1);
        s = std::clamp((b - c) / a, real(0), real(1));
      }
    }
  }

  const vec3 c1 = a0 + s * d1;
  const vec3 c2 = b0 + t * d2;
  const vec3 dP = c1 - c2;
  return {dP.norm(), s, t, dP};
}

namespace isotopy_detail {

inline bool point_in_triangle_3d(const vec3 &p, const vec3 &v0, const vec3 &v1,
                                 const vec3 &v2, real tol) {
  const vec3 e0 = v1 - v0;
  const vec3 e1 = v2 - v0;
  const vec3 n = e0.cross(e1);
  const real n2 = n.squaredNorm();
  if (!(n2 > real(1e-24)))
    return false;
  const real plane_dist = std::abs((p - v0).dot(n)) / std::sqrt(n2);
  if (plane_dist > tol)
    return false;
  const real d00 = e0.dot(e0);
  const real d01 = e0.dot(e1);
  const real d11 = e1.dot(e1);
  const vec3 w = p - v0;
  const real d20 = w.dot(e0);
  const real d21 = w.dot(e1);
  const real denom = d00 * d11 - d01 * d01;
  if (!(std::abs(denom) > real(1e-24)))
    return false;
  const real u = (d11 * d20 - d01 * d21) / denom;
  const real v = (d00 * d21 - d01 * d20) / denom;
  return u >= -tol && v >= -tol && (u + v) <= real(1) + tol;
}

} // namespace isotopy_detail

/// Exact closed segment [p0, p1] vs triangle (v0, v1, v2) intersection test.
inline bool segment_intersects_triangle(const vec3 &p0, const vec3 &p1,
                                        const vec3 &v0, const vec3 &v1,
                                        const vec3 &v2,
                                        real tol = real(1e-9)) {
  const vec3 d = p1 - p0;
  const vec3 e1 = v1 - v0;
  const vec3 e2 = v2 - v0;
  const vec3 tri_n = e1.cross(e2);
  const real tri_area2 = tri_n.norm();
  if (!(tri_area2 > real(1e-18))) {
    // Degenerate triangle: fall back to segment-vs-edge proximity.
    return segment_segment_closest(p0, p1, v0, v1).dist <= tol ||
           segment_segment_closest(p0, p1, v1, v2).dist <= tol ||
           segment_segment_closest(p0, p1, v2, v0).dist <= tol;
  }

  const vec3 pvec = d.cross(e2);
  const real det = e1.dot(pvec);
  const real scale = std::max(real(1), d.norm()) * tri_area2;

  if (std::abs(det) > real(1e-12) * scale) {
    const real inv_det = real(1) / det;
    const vec3 tvec = p0 - v0;
    const real u = tvec.dot(pvec) * inv_det;
    const vec3 qvec = tvec.cross(e1);
    const real v = d.dot(qvec) * inv_det;
    const real t = e2.dot(qvec) * inv_det;
    const real b_tol = std::min(tol, real(1e-6));
    if (t >= -b_tol && t <= real(1) + b_tol && u >= -b_tol && v >= -b_tol &&
        (u + v) <= real(1) + b_tol) {
      return true;
    }
    return false;
  }

  // Coplanar / nearly parallel fallback: distance to plane must be small.
  const vec3 n_hat = tri_n / tri_area2;
  const real dist0 = std::abs((p0 - v0).dot(n_hat));
  const real dist1 = std::abs((p1 - v0).dot(n_hat));
  if (std::min(dist0, dist1) > tol)
    return false;
  if (isotopy_detail::point_in_triangle_3d(p0, v0, v1, v2, tol) ||
      isotopy_detail::point_in_triangle_3d(p1, v0, v1, v2, tol)) {
    return true;
  }
  return segment_segment_closest(p0, p1, v0, v1).dist <= tol ||
         segment_segment_closest(p0, p1, v1, v2).dist <= tol ||
         segment_segment_closest(p0, p1, v2, v0).dist <= tol;
}

/// Returns true if triangle (v0, v1, v2) is pierced by any active rod edge
/// whose endpoints do not appear in excluded_verts[0..n_excluded-1].
inline bool rod_triangle_pierces_any_edge(const rod &R, const vec3 &v0,
                                          const vec3 &v1, const vec3 &v2,
                                          const int *excluded_verts,
                                          int n_excluded,
                                          real tol = real(1e-9)) {
  const auto &x = R.x();
  const int n = static_cast<int>(x.size());
  if (n < 3)
    return false;

  const vec3 tri_lo = v0.cwiseMin(v1).cwiseMin(v2).array() - tol;
  const vec3 tri_hi = v0.cwiseMax(v1).cwiseMax(v2).array() + tol;

  auto is_excluded = [&](int vid) -> bool {
    for (int k = 0; k < n_excluded; ++k) {
      if (excluded_verts[k] == vid)
        return true;
    }
    return false;
  };

  for (int i0 = 0; i0 < n; ++i0) {
    const CornerId cn = R.next(corner_id(i0));
    const int i1 = static_cast<int>(cn);
    if (i1 < 0 || i1 >= n || i1 == i0)
      continue;
    if (is_excluded(i0) || is_excluded(i1))
      continue;

    const vec3 &a = x[static_cast<size_t>(i0)];
    const vec3 &b = x[static_cast<size_t>(i1)];
    if (std::max(a[0], b[0]) < tri_lo[0] || std::min(a[0], b[0]) > tri_hi[0])
      continue;
    if (std::max(a[1], b[1]) < tri_lo[1] || std::min(a[1], b[1]) > tri_hi[1])
      continue;
    if (std::max(a[2], b[2]) < tri_lo[2] || std::min(a[2], b[2]) > tri_hi[2])
      continue;

    if (segment_intersects_triangle(a, b, v0, v1, v2, tol))
      return true;
  }
  return false;
}

/// Returns true if replacing [xp, xc, xn, xnn] with [xp, x_mid, xnn] does not
/// pull any non-incident active edge into or closer within min_clear
/// (shrinking separation below shrink_ratio * d_old).
inline bool rod_collapse_preserves_clearance(
    const rod &R, const vec3 &xp, const vec3 &xc, const vec3 &xn,
    const vec3 &xnn, const vec3 &x_mid, const int *excluded_verts,
    int n_excluded, real min_clear, real shrink_ratio = real(0.85)) {
  if (!(min_clear > real(0)))
    return true;
  const auto &x = R.x();
  const int n = static_cast<int>(x.size());
  if (n < 4)
    return true;

  const vec3 box_lo = xp.cwiseMin(xc)
                          .cwiseMin(xn)
                          .cwiseMin(xnn)
                          .cwiseMin(x_mid)
                          .array() -
                      min_clear;
  const vec3 box_hi = xp.cwiseMax(xc)
                          .cwiseMax(xn)
                          .cwiseMax(xnn)
                          .cwiseMax(x_mid)
                          .array() +
                      min_clear;

  auto is_excluded = [&](int vid) -> bool {
    for (int k = 0; k < n_excluded; ++k) {
      if (excluded_verts[k] == vid)
        return true;
    }
    return false;
  };

  for (int i0 = 0; i0 < n; ++i0) {
    const CornerId cn = R.next(corner_id(i0));
    const int i1 = static_cast<int>(cn);
    if (i1 < 0 || i1 >= n || i1 == i0)
      continue;
    if (is_excluded(i0) || is_excluded(i1))
      continue;

    const vec3 &a = x[static_cast<size_t>(i0)];
    const vec3 &b = x[static_cast<size_t>(i1)];
    if (std::max(a[0], b[0]) < box_lo[0] || std::min(a[0], b[0]) > box_hi[0])
      continue;
    if (std::max(a[1], b[1]) < box_lo[1] || std::min(a[1], b[1]) > box_hi[1])
      continue;
    if (std::max(a[2], b[2]) < box_lo[2] || std::min(a[2], b[2]) > box_hi[2])
      continue;

    const real d_new =
        std::min(segment_segment_closest(a, b, xp, x_mid).dist,
                 segment_segment_closest(a, b, x_mid, xnn).dist);
    if (d_new < min_clear) {
      const real d_old =
          std::min({segment_segment_closest(a, b, xp, xc).dist,
                    segment_segment_closest(a, b, xc, xn).dist,
                    segment_segment_closest(a, b, xn, xnn).dist});
      if (d_new < shrink_ratio * d_old)
        return false;
    }
  }
  return true;
}

} // namespace rod
} // namespace asawa
} // namespace gaudi

#endif // GAUDI_ASAWA_ROD_ISOTOPY_GUARD_HPP
