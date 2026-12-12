#ifndef GAUDI_TEST_LIE_SPHERE_TESTS_HPP
#define GAUDI_TEST_LIE_SPHERE_TESTS_HPP

#include "gaudi/albers/chord_contact_energy.hpp"
#include "gaudi/albers/conformal_seifert_energy.hpp"
#include "gaudi/albers/knot_lightfield_mc.hpp"
#include "gaudi/albers/lie_tp_chord_energy.hpp"
#include "gaudi/albers/lie_contact_lift_energy.hpp"
#include "gaudi/albers/lie_dupin.hpp"
#include "gaudi/albers/lie_soft_sigma_energy.hpp"
#include "gaudi/albers/lie_sphere.hpp"
#include "gaudi/albers/lie_sphere_contact_energy.hpp"
#include "gaudi/albers/lie_sphere_tree.hpp"
#include "gaudi/albers/lie_tp_joint_ls.hpp"
#include "gaudi/albers/mobius_knot_energy.hpp"
#include "gaudi/duchamp/lie_contact_lift_demo.hpp"
#include "gaudi/test/test.hpp"

#include <Eigen/Geometry>
#include <algorithm>
#include <cmath>
#include <random>
#include <set>
#include <tuple>
#include <vector>

namespace gaudi {
namespace test {
namespace lie_sphere_detail {

using namespace albers;

/// Point and outward normal of the canonical torus at spine angle `th` and
/// tube angle `ph`.
inline void torus_contact(real R, real r, real th, real ph, vec3 &p, vec3 &n) {
  n = vec3(std::cos(ph) * std::cos(th), std::cos(ph) * std::sin(th),
           std::sin(ph));
  p = vec3(R * std::cos(th), R * std::sin(th), 0) + r * n;
}

/// Pushes the contact element `(p, n)` through `A` and decodes it.
inline bool push_contact(const mat6 &A, vec3 &p, vec3 &n) {
  const lie_contact_element L = lie_contact(p, n);
  return lie_contact_decode(A * L.point, A * L.plane, p, n);
}

inline real sigma_distance(const lie_dupin &a, const lie_dupin &b) {
  return (a.sigma - b.sigma).cwiseAbs().maxCoeff();
}

/// Distance up to the sign that swaps the two curvature families.
inline real unsigned_sigma_distance(const lie_dupin &a, const lie_dupin &b) {
  return std::min((a.sigma - b.sigma).cwiseAbs().maxCoeff(),
                  (a.sigma + b.sigma).cwiseAbs().maxCoeff());
}

/// A Möbius-and-rigid map that turns the canonical torus into a generic Dupin
/// cyclide: inversion in a sphere off the torus, then a rigid motion.
inline mat6 cyclide_map() {
  const mat3 R =
      Eigen::AngleAxis<real>(0.7, vec3(1, 2, -0.5).normalized()).toRotationMatrix();
  return lie_rigid(R, vec3(0.3, -0.2, 0.5)) *
         lie_reflection(lie_inversion_sphere(vec3(0.4, 2.2, 1.1), 1.5));
}

} // namespace lie_sphere_detail

GAUDI_TEST(lie_sphere_vectors_are_null_and_decode) {
  using namespace albers;
  const vec3 c(0.3, -1.2, 2.0);
  const vec6 s = lie_sphere(c, -0.7);
  GAUDI_EXPECT(std::abs(lie_dot(s, s)) < 1e-12);
  const lie_sphere_decoded ds = lie_decode(3.5 * s);
  GAUDI_EXPECT(ds.type == lie_sphere_decoded::kind::sphere);
  GAUDI_EXPECT((ds.c - c).norm() < 1e-12);
  GAUDI_EXPECT(std::abs(ds.r + 0.7) < 1e-12);

  const vec3 n = vec3(1, -2, 0.5).normalized();
  const vec6 t = lie_plane(n, 0.8);
  GAUDI_EXPECT(std::abs(lie_dot(t, t)) < 1e-12);
  const lie_sphere_decoded dt = lie_decode(-2.0 * t);
  GAUDI_EXPECT(dt.type == lie_sphere_decoded::kind::plane);
  GAUDI_EXPECT((dt.n - n).norm() < 1e-12);
  GAUDI_EXPECT(std::abs(dt.h - 0.8) < 1e-12);

  GAUDI_EXPECT(std::abs(lie_dot(lie_infinity(), lie_infinity())) < 1e-15);
  GAUDI_EXPECT(std::abs(lie_dot(lie_infinity(), t)) < 1e-15);
  GAUDI_EXPECT(lie_decode(lie_infinity()).type ==
               lie_sphere_decoded::kind::infinity);
}

GAUDI_TEST(lie_sphere_contact_is_orthogonality) {
  using namespace albers;
  // <s, t> = (|r1 - r2|^2 - |c1 - c2|^2) / 2.
  const vec3 c1(0.1, 0.2, 0.3), c2(1.0, -0.5, 0.7);
  const real r1 = 0.4, r2 = -0.9;
  const real expect = 0.5 * ((r1 - r2) * (r1 - r2) - (c1 - c2).squaredNorm());
  GAUDI_EXPECT(std::abs(lie_dot(lie_sphere(c1, r1), lie_sphere(c2, r2)) - expect) <
               1e-12);

  // Internally tangent, same orientation.
  const vec3 d = vec3(1, 1, -1).normalized();
  GAUDI_EXPECT(std::abs(lie_dot(lie_sphere(c1, 2.0), lie_sphere(c1 + 0.5 * d, 1.5))) <
               1e-12);
  // Point on a sphere, point on a plane, sphere touching a plane at
  // x = c - r n.
  const vec3 n = vec3(0.2, -0.3, 0.9).normalized();
  GAUDI_EXPECT(std::abs(lie_dot(lie_point(c1 + 0.8 * d), lie_sphere(c1, -0.8))) < 1e-12);
  GAUDI_EXPECT(std::abs(lie_dot(lie_point(c2), lie_plane(n, n.dot(c2)))) < 1e-12);
  GAUDI_EXPECT(std::abs(lie_dot(lie_sphere(c2 + 0.6 * n, 0.6), lie_plane(n, n.dot(c2)))) <
               1e-12);
  // The opposite orientation does not touch.
  GAUDI_EXPECT(std::abs(lie_dot(lie_sphere(c2 + 0.6 * n, -0.6), lie_plane(n, n.dot(c2)))) >
               0.1);
}

GAUDI_TEST(lie_sphere_curvature_spheres_are_the_contact_pencil) {
  using namespace albers;
  const vec3 p(0.4, -0.1, 1.3);
  const vec3 n = vec3(-0.3, 0.8, 0.5).normalized();
  const vec6 s = lie_curvature_sphere(p, n, 2.5);
  const lie_sphere_decoded ds = lie_decode(s);
  GAUDI_EXPECT(ds.type == lie_sphere_decoded::kind::sphere);
  GAUDI_EXPECT((ds.c - (p + n / 2.5)).norm() < 1e-12);
  GAUDI_EXPECT(std::abs(ds.r - 1.0 / 2.5) < 1e-12);
  // k = 0 is the tangent plane.
  const lie_sphere_decoded d0 = lie_decode(lie_curvature_sphere(p, n, 0.0));
  GAUDI_EXPECT(d0.type == lie_sphere_decoded::kind::plane);
  GAUDI_EXPECT((d0.n - n).norm() < 1e-12);

  // Every member is null and touches every other: the pencil is a null line.
  const vec6 a = lie_curvature_sphere(p, n, -1.7);
  GAUDI_EXPECT(std::abs(lie_dot(a, a)) < 1e-12);
  GAUDI_EXPECT(std::abs(lie_dot(a, s)) < 1e-12);

  // Any two curvature spheres give the contact element back.
  vec3 q, m;
  GAUDI_EXPECT(lie_contact_decode(a, s, q, m));
  GAUDI_EXPECT((q - p).norm() < 1e-10);
  GAUDI_EXPECT((m - n).norm() < 1e-10);
}

GAUDI_TEST(lie_sphere_transforms_are_in_the_group) {
  using namespace albers;
  const mat3 R =
      Eigen::AngleAxis<real>(1.1, vec3(0.3, -1, 0.4).normalized()).toRotationMatrix();
  const std::vector<mat6> A = {
      lie_rotation(R),
      lie_translation(vec3(0.5, -1.5, 2.0)),
      lie_rigid(R, vec3(-0.2, 0.1, 0.9)),
      lie_scale(1.7),
      lie_normal_offset(0.35),
      lie_orientation_flip(),
      lie_reflection(lie_mirror_plane(vec3(0, 0.6, 0.8), 0.25)),
      lie_reflection(lie_inversion_sphere(vec3(1, 2, 3), 0.75)),
  };
  for (const mat6 &a : A) {
    // Round-off grows with the entries (an inversion far from the origin has
    // entries in the hundreds).
    const real tol = 1e-14 * std::max(real(1), a.squaredNorm());
    GAUDI_EXPECT(lie_group_defect(a) < tol);
    GAUDI_EXPECT((lie_inverse(a) * a - mat6::Identity()).cwiseAbs().maxCoeff() < tol);
  }

  vec15 w;
  for (int k = 0; k < 15; ++k)
    w[k] = 0.1 * std::sin(1.0 + 2.3 * k);
  const mat6 X = lie_algebra(w);
  GAUDI_EXPECT(lie_algebra_defect(X) < 1e-15);
  GAUDI_EXPECT((lie_algebra_coords(X) - w).norm() < 1e-15);
  GAUDI_EXPECT(lie_group_defect(lie_exp(X)) < 1e-12);
  GAUDI_EXPECT(lie_group_defect(lie_cayley(X)) < 1e-12);
  GAUDI_EXPECT((lie_log(lie_exp(X)) - X).cwiseAbs().maxCoeff() < 1e-10);
  // Rotations are positive under the invariant form, boosts negative.
  GAUDI_EXPECT(lie_algebra_form(lie_algebra_generator(2, 3)) > 0);
  GAUDI_EXPECT(lie_algebra_form(lie_algebra_generator(0, 2)) < 0);
}

GAUDI_TEST(lie_sphere_transforms_act_as_named) {
  using namespace albers;
  const vec3 c(0.3, 0.4, -0.5);
  const real r = 0.6;
  const mat3 R = Eigen::AngleAxis<real>(0.9, vec3::UnitY()).toRotationMatrix();
  const vec3 t(1, -2, 0.5);

  lie_sphere_decoded d = lie_decode(lie_rigid(R, t) * lie_sphere(c, r));
  GAUDI_EXPECT((d.c - (R * c + t)).norm() < 1e-12);
  GAUDI_EXPECT(std::abs(d.r - r) < 1e-12);

  d = lie_decode(lie_scale(2.5) * lie_sphere(c, r));
  GAUDI_EXPECT((d.c - 2.5 * c).norm() < 1e-12);
  GAUDI_EXPECT(std::abs(d.r - 2.5 * r) < 1e-12);

  d = lie_decode(lie_normal_offset(0.2) * lie_sphere(c, r));
  GAUDI_EXPECT((d.c - c).norm() < 1e-12);
  GAUDI_EXPECT(std::abs(d.r - (r - 0.2)) < 1e-12);

  const vec3 n = vec3(0, 0.6, 0.8);
  d = lie_decode(lie_normal_offset(0.3) * lie_plane(n, 1.0));
  GAUDI_EXPECT(d.type == lie_sphere_decoded::kind::plane);
  GAUDI_EXPECT(std::abs(d.h - 1.3) < 1e-12);

  // Mirror in the plane n.x = h.
  const vec3 x(0.7, -0.4, 1.9);
  d = lie_decode(lie_reflection(lie_mirror_plane(n, 0.25)) * lie_point(x));
  GAUDI_EXPECT((d.c - (x - 2.0 * (n.dot(x) - 0.25) * n)).norm() < 1e-12);

  // Inversion in the sphere (c, rho): x -> c + rho^2 (x - c) / |x - c|^2.
  const vec3 ic(0.1, 0.2, -0.3);
  const real rho = 0.8;
  d = lie_decode(lie_reflection(lie_inversion_sphere(ic, rho)) * lie_point(x));
  const vec3 xi = ic + rho * rho * (x - ic) / (x - ic).squaredNorm();
  GAUDI_EXPECT((d.c - xi).norm() < 1e-12);
  GAUDI_EXPECT(std::abs(d.r) < 1e-12);

  // A rigid motion moves contact elements: (p, n) -> (R p + t, R n).
  vec3 p = x, m = n;
  GAUDI_EXPECT(lie_sphere_detail::push_contact(lie_rigid(R, t), p, m));
  GAUDI_EXPECT((p - (R * x + t)).norm() < 1e-12);
  GAUDI_EXPECT((m - R * n).norm() < 1e-12);
  // The offset slides it along its own normal.
  p = x;
  m = n;
  GAUDI_EXPECT(lie_sphere_detail::push_contact(lie_normal_offset(0.4), p, m));
  GAUDI_EXPECT((p - (x + 0.4 * n)).norm() < 1e-12);
  GAUDI_EXPECT((m - n).norm() < 1e-12);
}

GAUDI_TEST(lie_dupin_torus_is_a_cyclide_coordinate) {
  using namespace albers;
  const lie_dupin d = lie_dupin_torus(1.3, 0.4);
  GAUDI_EXPECT(lie_dupin_defect(d) < 1e-12);
  GAUDI_EXPECT(lie_group_defect(d.sigma) < 1e-12);
  GAUDI_EXPECT(lie_dupin_signature(d, 1) == Eigen::Vector2i(2, 1));
  GAUDI_EXPECT(lie_dupin_signature(d, -1) == Eigen::Vector2i(2, 1));
  // A spindle torus (r > R) is one too.
  const lie_dupin spindle = lie_dupin_torus(0.3, 0.5);
  GAUDI_EXPECT(lie_dupin_defect(spindle) < 1e-12);
  GAUDI_EXPECT(lie_dupin_signature(spindle, 1) == Eigen::Vector2i(2, 1));
}

GAUDI_TEST(lie_dupin_torus_contains_its_contact_elements) {
  using namespace albers;
  const real R = 1.3, r = 0.4;
  const lie_dupin d = lie_dupin_torus(R, r);
  real on = 0, off_point = 1e9, off_normal = 1e9;
  for (int i = 0; i < 12; ++i)
    for (int j = 0; j < 9; ++j) {
      vec3 p, n;
      lie_sphere_detail::torus_contact(R, r, 0.5 * i, 0.7 * j + 0.1, p, n);
      on = std::max(on, lie_dupin_contact_residual(d, p, n));
      off_point = std::min(off_point, lie_dupin_contact_residual(d, p + 0.05 * n, n));
      const vec3 tilt = (n + 0.1 * n.cross(vec3(0.3, 0.1, 1)).normalized()).normalized();
      off_normal = std::min(off_normal, lie_dupin_contact_residual(d, p, tilt));
    }
  GAUDI_EXPECT(on < 1e-12);
  GAUDI_EXPECT(off_point > 1e-3);
  GAUDI_EXPECT(off_normal > 1e-3);
  // Reversing the normal leaves the surface (orientation is part of it).
  vec3 p, n;
  lie_sphere_detail::torus_contact(R, r, 0.3, 0.9, p, n);
  GAUDI_EXPECT(lie_dupin_contact_residual(d, p, -n) > 1e-2);
  GAUDI_EXPECT(lie_dupin_contact_residual(lie_dupin_transform(lie_orientation_flip(), d),
                                          p, -n) < 1e-12);
}

GAUDI_TEST(lie_dupin_torus_curvatures_are_its_principal_curvatures) {
  using namespace albers;
  const real R = 1.3, r = 0.4;
  const lie_dupin d = lie_dupin_torus(R, r);
  for (real ph : {0.0, 0.6, 1.4, 2.5, M_PI}) {
    vec3 p, n;
    lie_sphere_detail::torus_contact(R, r, 0.8, ph, p, n);
    const lie_dupin_curvature_pair k = lie_dupin_curvatures(d, p, n);
    GAUDI_EXPECT(std::abs(k.k_u + 1.0 / r) < 1e-10);
    GAUDI_EXPECT(std::abs(k.k_v + std::cos(ph) / (R + r * std::cos(ph))) < 1e-10);
    GAUDI_EXPECT(k.res_u < 1e-12);
    GAUDI_EXPECT(k.res_v < 1e-12);
  }
  // On top of the tube the parallel is a flat circle's tangent: k_v = 0, with
  // no special case.
  vec3 p, n;
  lie_sphere_detail::torus_contact(R, r, 0.2, 0.5 * M_PI, p, n);
  GAUDI_EXPECT(std::abs(lie_dupin_curvatures(d, p, n).k_v) < 1e-10);
}

GAUDI_TEST(lie_dupin_advects_by_conjugation) {
  using namespace albers;
  const real R = 1.1, r = 0.3;
  const vec3 c(0.5, -0.2, 0.8);
  const vec3 axis = vec3(0.3, 0.4, 1).normalized();
  const lie_dupin moved = lie_dupin_torus(c, axis, R, r);
  GAUDI_EXPECT(lie_dupin_defect(moved) < 1e-12);

  // Pushing the canonical torus's contact elements through the same motion
  // lands them on the moved torus.
  const mat3 Rz = Eigen::Quaternion<real>::FromTwoVectors(vec3::UnitZ(), axis)
                      .toRotationMatrix();
  real worst = 0;
  for (int i = 0; i < 8; ++i) {
    vec3 p, n;
    lie_sphere_detail::torus_contact(R, r, 0.8 * i, 0.5 + 0.6 * i, p, n);
    worst = std::max(worst, lie_dupin_contact_residual(moved, Rz * p + c, Rz * n));
  }
  GAUDI_EXPECT(worst < 1e-12);

  // A Laguerre offset by d is the torus with tube r + d.
  const lie_dupin grown =
      lie_dupin_transform(lie_normal_offset(0.15), lie_dupin_torus(R, r));
  GAUDI_EXPECT(lie_sphere_detail::sigma_distance(grown, lie_dupin_torus(R, r + 0.15)) <
               1e-12);
  // So is a uniform scale.
  const lie_dupin scaled = lie_dupin_transform(lie_scale(2.0), lie_dupin_torus(R, r));
  GAUDI_EXPECT(lie_sphere_detail::sigma_distance(scaled, lie_dupin_torus(2 * R, 2 * r)) <
               1e-12);
}

GAUDI_TEST(lie_dupin_mobius_image_is_a_cyclide) {
  using namespace albers;
  const real R = 1.3, r = 0.4;
  const mat6 A = lie_sphere_detail::cyclide_map();
  const lie_dupin cyc = lie_dupin_transform(A, lie_dupin_torus(R, r));
  GAUDI_EXPECT(lie_dupin_defect(cyc) < 1e-10);
  GAUDI_EXPECT(lie_dupin_signature(cyc, 1) == Eigen::Vector2i(2, 1));

  real worst = 0;
  real k_spread = 0;
  real k_first = 0;
  for (int i = 0; i < 10; ++i) {
    vec3 p, n;
    lie_sphere_detail::torus_contact(R, r, 0.6 * i, 0.4 + 0.5 * i, p, n);
    GAUDI_EXPECT(lie_sphere_detail::push_contact(A, p, n));
    worst = std::max(worst, lie_dupin_contact_residual(cyc, p, n));
    const lie_dupin_curvature_pair k = lie_dupin_curvatures(cyc, p, n);
    GAUDI_EXPECT(k.res_u < 1e-10);
    GAUDI_EXPECT(k.res_v < 1e-10);
    if (i == 0)
      k_first = k.k_u;
    k_spread = std::max(k_spread, std::abs(k.k_u - k_first));
  }
  GAUDI_EXPECT(worst < 1e-10);
  // Not a torus: the tube curvature varies around the surface.
  GAUDI_EXPECT(k_spread > 1e-2);
}

GAUDI_TEST(lie_dupin_fit_recovers_torus_and_cyclide) {
  using namespace albers;
  const real R = 1.3, r = 0.4;
  const mat6 A = lie_sphere_detail::cyclide_map();
  const lie_dupin torus = lie_dupin_torus(R, r);
  const lie_dupin cyc = lie_dupin_transform(A, torus);

  for (int which = 0; which < 2; ++which) {
    const lie_dupin &truth = which == 0 ? torus : cyc;
    lie_dupin_fit fit;
    for (int i = 0; i < 12; ++i) {
      vec3 p, n;
      lie_sphere_detail::torus_contact(R, r, 0.53 * i, 0.31 + 0.77 * i, p, n);
      if (which == 1)
        GAUDI_EXPECT(lie_sphere_detail::push_contact(A, p, n));
      fit.accumulate(1.0, p, n);
    }
    const lie_dupin_fit::result res = fit.solve();
    GAUDI_EXPECT(res.ok);
    GAUDI_EXPECT(res.gap < 1e-8);
    GAUDI_EXPECT(lie_sphere_detail::unsigned_sigma_distance(res.cyclide, truth) < 1e-6);
  }

  // A local patch (a one-ring sized neighbourhood) still pins the torus.
  lie_dupin_fit local;
  for (int i = 0; i < 7; ++i) {
    vec3 p, n;
    lie_sphere_detail::torus_contact(R, r, 0.4 + 0.08 * std::cos(0.9 * i),
                                     1.0 + 0.08 * std::sin(0.9 * i), p, n);
    local.accumulate(1.0, p, n);
  }
  const lie_dupin_fit::result lres = local.solve(1e-2);
  GAUDI_EXPECT(lie_sphere_detail::unsigned_sigma_distance(lres.cyclide, torus) < 1e-4);

  // Three contact elements leave a pencil: no unique cyclide.
  lie_dupin_fit three;
  for (int i = 0; i < 3; ++i) {
    vec3 p, n;
    lie_sphere_detail::torus_contact(R, r, 1.1 * i, 0.4 + 1.3 * i, p, n);
    three.accumulate(1.0, p, n);
  }
  GAUDI_EXPECT(!three.solve().ok);
}

GAUDI_TEST(lie_dupin_normalize_projects_onto_cyclides) {
  using namespace albers;
  const lie_dupin truth = lie_dupin_torus(1.3, 0.4);
  mat6 noise;
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j)
      noise(i, j) = 1e-3 * std::sin(1.0 + 7.0 * i + 3.0 * j);
  const lie_dupin d = lie_dupin_normalize(truth.sigma + noise);
  GAUDI_EXPECT(lie_dupin_defect(d) < 1e-12);
  GAUDI_EXPECT(lie_dupin_signature(d, 1) == Eigen::Vector2i(2, 1));
  GAUDI_EXPECT(lie_sphere_detail::sigma_distance(d, truth) < 1e-2);
  // A cyclide is a fixed point.
  GAUDI_EXPECT(lie_sphere_detail::sigma_distance(lie_dupin_normalize(truth.sigma), truth) <
               1e-14);
}

GAUDI_TEST(lie_dupin_transvection_log_and_geodesic) {
  using namespace albers;
  const lie_dupin a = lie_dupin_torus(1.3, 0.4);
  vec15 w;
  for (int k = 0; k < 15; ++k)
    w[k] = 0.15 * std::cos(0.5 + 1.7 * k);
  const lie_dupin b = lie_dupin_transform(lie_exp(lie_algebra(w)), a);

  const mat6 g = lie_dupin_transvection(a, b);
  GAUDI_EXPECT(lie_group_defect(g) < 1e-10);
  GAUDI_EXPECT(lie_sphere_detail::sigma_distance(lie_dupin_transform(g, a), b) < 1e-10);

  const mat6 xi = lie_dupin_log(a, b);
  GAUDI_EXPECT(lie_algebra_defect(xi) < 1e-10);
  // A tangent vector anticommutes with the base point.
  GAUDI_EXPECT((a.sigma * xi + xi * a.sigma).cwiseAbs().maxCoeff() < 1e-10);

  GAUDI_EXPECT(lie_sphere_detail::sigma_distance(lie_dupin_geodesic(a, b, 0), a) < 1e-12);
  GAUDI_EXPECT(lie_sphere_detail::sigma_distance(lie_dupin_geodesic(a, b, 1), b) < 1e-10);
  const lie_dupin mid = lie_dupin_geodesic(a, b, 0.5);
  GAUDI_EXPECT(lie_dupin_defect(mid) < 1e-10);
  // The midpoint is equidistant: the geodesic symmetry at mid swaps a and b.
  const lie_dupin swapped = lie_dupin_transform(mid.sigma, a);
  GAUDI_EXPECT(lie_sphere_detail::sigma_distance(swapped, b) < 1e-9);
}

GAUDI_TEST(lie_dupin_holonomy_fixes_the_base_cyclide) {
  using namespace albers;
  const lie_dupin a = lie_dupin_torus(1.3, 0.4);
  const lie_dupin b = lie_dupin_torus(vec3(0.1, 0, 0), vec3(0, 0.1, 1).normalized(), 1.25, 0.42);
  const lie_dupin c = lie_dupin_torus(vec3(0, -0.1, 0.05), vec3(0.1, 0, 1).normalized(), 1.35, 0.38);
  const mat6 H = lie_holonomy(lie_dupin_transvection(a, b), lie_dupin_transvection(b, c),
                              lie_dupin_transvection(c, a));
  GAUDI_EXPECT(lie_group_defect(H) < 1e-10);
  GAUDI_EXPECT(lie_sphere_detail::sigma_distance(lie_dupin_transform(H, a), a) < 1e-10);
  // A generic triangle has holonomy; three equal cyclides have none.
  GAUDI_EXPECT((H - mat6::Identity()).cwiseAbs().maxCoeff() > 1e-6);
  const mat6 H0 = lie_holonomy(lie_dupin_transvection(a, a), lie_dupin_transvection(a, a),
                               lie_dupin_transvection(a, a));
  GAUDI_EXPECT((H0 - mat6::Identity()).cwiseAbs().maxCoeff() < 1e-12);
}

GAUDI_TEST(lie_dupin_tangent_space_is_nine_dimensional) {
  using namespace albers;
  const lie_dupin a = lie_dupin_transform(lie_sphere_detail::cyclide_map(),
                                          lie_dupin_torus(1.3, 0.4));
  const std::vector<mat6> basis = lie_dupin_tangent_basis(a);
  GAUDI_EXPECT(basis.size() == 9);
  for (const mat6 &X : basis) {
    GAUDI_EXPECT(lie_algebra_defect(X) < 1e-12);
    GAUDI_EXPECT((a.sigma * X + X * a.sigma).cwiseAbs().maxCoeff() < 1e-10);
  }
}

GAUDI_TEST(lie_dupin_correct_moves_minimally_onto_new_data) {
  using namespace albers;
  const real R = 1.3, r = 0.4;
  const lie_dupin truth = lie_dupin_torus(R, r);
  std::vector<vec3> ps, ns;
  for (int i = 0; i < 10; ++i) {
    vec3 p, n;
    lie_sphere_detail::torus_contact(R, r, 0.61 * i, 0.27 + 0.83 * i, p, n);
    ps.push_back(p);
    ns.push_back(n);
  }
  const std::vector<real> w(ps.size(), 1.0);

  // Start from a nearby cyclide, as an advected state would be.
  vec15 v;
  for (int k = 0; k < 15; ++k)
    v[k] = 0.02 * std::sin(2.0 + 1.3 * k);
  const lie_dupin start = lie_dupin_transform(lie_exp(lie_algebra(v)), truth);
  GAUDI_EXPECT(lie_sphere_detail::sigma_distance(start, truth) > 1e-3);

  const lie_dupin fixed = lie_dupin_correct(start, ps, ns, w, 1e-12, 6);
  GAUDI_EXPECT(lie_dupin_defect(fixed) < 1e-10);
  GAUDI_EXPECT(lie_sphere_detail::sigma_distance(fixed, truth) < 1e-7);
  real worst = 0;
  for (size_t k = 0; k < ps.size(); ++k)
    worst = std::max(worst, lie_dupin_contact_residual(fixed, ps[k], ns[k]));
  GAUDI_EXPECT(worst < 1e-8);

  // A heavy prior holds the advected state.
  const lie_dupin held = lie_dupin_correct(start, ps, ns, w, 1e6, 2);
  GAUDI_EXPECT(lie_sphere_detail::sigma_distance(held, start) < 1e-5);
}

GAUDI_TEST(lie_lift_pencil_ratio_recovers_tp_at_kappa_zero) {
  using namespace albers;
  // Unit circle samples; kappa=0 ⇒ |ratio| = 1/R_TP.
  const int n = 16;
  std::vector<vec3> x(n), N(n);
  for (int i = 0; i < n; ++i) {
    const real th = real(2) * std::acos(real(-1)) * real(i) / real(n);
    x[i] = vec3(std::cos(th), std::sin(th), 0);
    N[i] = vec3(-std::cos(th), -std::sin(th), 0);
  }
  real max_err = 0;
  for (int i = 0; i < n; ++i) {
    const lie_contact_element Li = lie_contact(x[i], N[i]);
    const vec6 S = Li.plane; // kappa = 0
    for (int j = 0; j < n; ++j) {
      if (i == j)
        continue;
      const vec3 dp = x[j] - x[i];
      if (dp.norm() < 1e-14)
        continue;
      const lie_contact_element Lj = lie_contact(x[j], N[j]);
      const real r =
          std::abs(lie_lift_pencil_ratio(S, Li.point, Lj.point, 1e-12));
      const real tp = lie_lift_inv_R_tp(dp, N[i]);
      max_err = std::max(max_err, std::abs(r - tp));
    }
  }
  GAUDI_EXPECT(max_err < 1e-9);
}

GAUDI_TEST(lie_lift_ss_blows_up_on_coincident_spheres) {
  using namespace albers;
  // Two sites, same curvature sphere ⇒ oriented contact ⇒ E_ss huge.
  std::vector<vec3> x = {vec3(0, 0, 0), vec3(1e-9, 0, 0)};
  std::vector<vec3> N = {vec3(0, 0, 1), vec3(0, 0, 1)};
  std::vector<real> kappa = {1, 1};
  const auto close =
      lie_lift_energy_bar_ss(x, N, kappa, {}, 0, 1, 2, 1e-12, 0, 0);

  std::vector<vec3> xf = {vec3(0, 0, 0), vec3(2, 0, 0)};
  const auto far =
      lie_lift_energy_bar_ss(xf, N, kappa, {}, 0, 1, 2, 1e-12, 0, 0);
  GAUDI_EXPECT(close.ss > real(10) * far.ss);
  GAUDI_EXPECT(close.ss > real(1e6));
}

GAUDI_TEST(lie_lift_bar_rises_as_circles_approach) {
  using namespace albers;
  auto two_circles = [](int n, real gap) {
    std::vector<vec3> x(2 * n), N(2 * n);
    std::vector<real> kappa(2 * n, 0), ell(2 * n);
    const real twopi = real(2) * std::acos(real(-1));
    for (int c = 0; c < 2; ++c) {
      const real cx = c == 0 ? real(0) : real(2) + gap;
      for (int i = 0; i < n; ++i) {
        const real th = twopi * real(i) / real(n);
        const int k = c * n + i;
        x[k] = vec3(cx + std::cos(th), std::sin(th), 0);
        N[k] = vec3(std::cos(th), std::sin(th), 0); // outward
      }
    }
    for (int c = 0; c < 2; ++c) {
      for (int i = 0; i < n; ++i) {
        const int k = c * n + i;
        const int kn = c * n + (i + 1) % n;
        ell[k] = (x[kn] - x[k]).norm();
      }
    }
    return std::make_tuple(x, N, kappa, ell);
  };

  const int n = 10;
  const real gaps[3] = {real(1), real(0.2), real(0.05)};
  real bars[3], fairs[3];
  for (int g = 0; g < 3; ++g) {
    auto [x, N, kappa, ell] = two_circles(n, gaps[g]);
    const auto e =
        lie_lift_energy_total(x, N, kappa, ell, 1, 1, 0, 2, 1e-4, 1, n);
    bars[g] = e.bar;
    fairs[g] = e.fair;
  }
  GAUDI_EXPECT(bars[0] < bars[1]);
  GAUDI_EXPECT(bars[1] < bars[2]);
  // Fairing is not the contact barrier (ratio stays O(1)).
  GAUDI_EXPECT(fairs[0] > 0);
  GAUDI_EXPECT(fairs[2] / fairs[0] < real(3));
}

GAUDI_TEST(lie_lift_fair_vanishes_on_rigid_motion) {
  using namespace albers;
  // Identical contacts → zero transport log.
  const mat6 g0 =
      lie_contact_transport(vec3(0, 0, 0), vec3(0, 0, 1), vec3(0, 0, 0),
                            vec3(0, 0, 1));
  GAUDI_EXPECT(lie_frobenius(lie_rigid_log(g0)) < 1e-12);

  // Pure translation of a shared normal: log is the translation generator.
  const mat6 gt =
      lie_contact_transport(vec3(0, 0, 0), vec3(0, 0, 1), vec3(1, 0, 0),
                            vec3(0, 0, 1));
  const mat6 xi = lie_rigid_log(gt);
  GAUDI_EXPECT(lie_frobenius(xi) > real(0.5));
  GAUDI_EXPECT(lie_frobenius(xi - lie_X_trans(vec3(1, 0, 0))) < 1e-8);
}

GAUDI_TEST(lie_lift_section_spheres_are_null) {
  using namespace albers;
  const vec3 p(0.2, -0.4, 0.7);
  const vec3 n = vec3(0.1, 0.2, 0.9).normalized();
  for (real k : {real(0), real(0.5), real(2), real(-1.3)}) {
    const vec6 S = lie_curvature_sphere(p, n, k);
    GAUDI_EXPECT(std::abs(lie_dot(S, S)) < 1e-10);
  }
}

GAUDI_TEST(lie_lift_grads_analytic_match_fd) {
  using namespace albers;
  const int n = 8;
  const real twopi = real(2) * std::acos(real(-1));
  std::vector<vec3> x(2 * n), N(2 * n);
  std::vector<real> kappa(2 * n, 2), ell(2 * n);
  for (int c = 0; c < 2; ++c) {
    const real cx = c == 0 ? real(0) : real(2.3);
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      const int k = c * n + i;
      x[k] = vec3(cx + std::cos(th), std::sin(th), 0);
      N[k] = vec3(std::cos(th), std::sin(th), 0);
    }
  }
  for (int c = 0; c < 2; ++c)
    for (int i = 0; i < n; ++i) {
      const int k = c * n + i;
      ell[k] = (x[c * n + (i + 1) % n] - x[k]).norm();
    }

  const real w_bar = 1, w_ss = 0.25, p = 2, eps = 1e-4;
  const auto ga = lie_lift_grads_analytic(x, N, kappa, ell, w_bar, w_ss, p, eps,
                                          1, n);
  const auto gfd =
      lie_lift_grads_fd(x, N, kappa, ell, w_bar, w_ss, p, eps, 1, n, 1e-5);
  real err_k = 0, err_x = 0;
  for (int i = 0; i < 2 * n; ++i) {
    err_k = std::max(err_k, std::abs(ga.gk[i] - gfd.gk[i]));
    err_x = std::max(err_x, (ga.gx[i] - gfd.gx[i]).norm());
  }
  GAUDI_EXPECT(err_k < 1e-4);
  GAUDI_EXPECT(err_x < 1e-4);
}

GAUDI_TEST(lie_lift_fd_grads_descent_opens_gap) {
  using namespace albers;
  const int n = 8;
  const real twopi = real(2) * std::acos(real(-1));
  const real gap0 = 0.25;
  std::vector<vec3> x(2 * n), N(2 * n);
  std::vector<real> kappa(2 * n, 2), ell(2 * n);
  for (int c = 0; c < 2; ++c) {
    const real cx = c == 0 ? real(0) : real(2) + gap0;
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      const int k = c * n + i;
      x[k] = vec3(cx + std::cos(th), std::sin(th), 0);
      N[k] = vec3(std::cos(th), std::sin(th), 0);
    }
  }
  auto fill_ell = [&]() {
    for (int c = 0; c < 2; ++c)
      for (int i = 0; i < n; ++i) {
        const int k = c * n + i;
        ell[k] = (x[c * n + (i + 1) % n] - x[k]).norm();
      }
  };
  fill_ell();

  auto gap = [&]() {
    real dmin = 1e9;
    for (int i = 0; i < n; ++i)
      for (int j = n; j < 2 * n; ++j)
        dmin = std::min(dmin, (x[i] - x[j]).norm());
    return dmin;
  };

  const real w_bar = 1, w_ss = 0.1, p = 2, eps = 1e-4;
  const real E0 =
      lie_lift_energy_bar_ss(x, N, kappa, ell, w_bar, w_ss, p, eps, 1, n)
          .total;
  const real g0 = gap();
  const auto g =
      lie_lift_grads_fd(x, N, kappa, ell, w_bar, w_ss, p, eps, 1, n, 1e-5);
  const real dt = 2e-4;
  for (int i = 0; i < 2 * n; ++i) {
    x[i] -= dt * g.gx[i];
    kappa[i] = std::clamp(kappa[i] - 5e-3 * g.gk[i], real(0.5), real(5));
  }
  // Refresh outward normals from component centroids.
  for (int c = 0; c < 2; ++c) {
    vec3 ctr = vec3::Zero();
    for (int i = 0; i < n; ++i)
      ctr += x[c * n + i];
    ctr /= real(n);
    for (int i = 0; i < n; ++i) {
      N[c * n + i] = (x[c * n + i] - ctr).normalized();
    }
  }
  fill_ell();
  const real E1 =
      lie_lift_energy_bar_ss(x, N, kappa, ell, w_bar, w_ss, p, eps, 1, n)
          .total;
  GAUDI_EXPECT(E1 < E0);
  GAUDI_EXPECT(gap() > g0);
}

GAUDI_TEST(lie_sphere_tree_permutation_and_mass) {
  using namespace albers;
  const int n = 24;
  const real twopi = real(2) * std::acos(real(-1));
  std::vector<vec6> S(n), P(n);
  std::vector<real> mass(n);
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    const vec3 x(std::cos(th), std::sin(th), 0.1 * std::sin(2 * th));
    const vec3 N = vec3(std::cos(th), std::sin(th), 0).normalized();
    const lie_contact_element L = lie_contact(x, N);
    P[i] = L.point;
    S[i] = real(1.5) * L.point + L.plane;
    mass[i] = real(1) + real(0.1) * (i % 3);
  }
  const auto tree = lie_sphere_tree::create(S, P, mass);
  GAUDI_EXPECT(static_cast<int>(tree->indices_.size()) == n);
  std::set<index_t> seen(tree->indices_.begin(), tree->indices_.end());
  GAUDI_EXPECT(static_cast<int>(seen.size()) == n);
  if (n > 1) {
    GAUDI_EXPECT(static_cast<int>(tree->internal_nodes_.size()) == n - 1);
    GAUDI_EXPECT(static_cast<int>(tree->mu_.size()) == n - 1);
    GAUDI_EXPECT(static_cast<int>(tree->hat_min_.size()) == n - 1);
    GAUDI_EXPECT(static_cast<int>(tree->hat_max_.size()) == n - 1);
    GAUDI_EXPECT(static_cast<int>(tree->S_quad_.size()) == n - 1);
    GAUDI_EXPECT(static_cast<int>(tree->P_quad_.size()) == n - 1);
    real mass_sum = 0;
    for (real m : mass)
      mass_sum += m;
    GAUDI_EXPECT(std::abs(tree->mass(0) - mass_sum) < 1e-10);
  }
  // Leaves-only walk visits every primitive once.
  std::vector<int> hits(n, 0);
  traverse_lie_opening(
      *tree, 0, S[0], real(0),
      [&](index_t) { GAUDI_EXPECT(false); }, // never far at bh_eps=0
      [&](index_t, index_t prim) { hits[static_cast<size_t>(prim)]++; });
  for (int i = 0; i < n; ++i)
    GAUDI_EXPECT(hits[i] == 1);
}

GAUDI_TEST(lie_contact_mac_opens_near_contact) {
  using namespace albers;
  // Null spheres: ⟨Ŝ, Ŝ⟩ = 0 ⇒ self-mean node is always contact-near.
  const vec6 S = lie_sphere(vec3(0.3, -0.1, 0.5), 0.7);
  const vec6 hat = lie_sphere_hat(S);
  GAUDI_EXPECT(std::abs(lie_dot(hat, hat)) < 1e-12);
  const vec6 tiny = vec6::Constant(real(1e-3));
  GAUDI_EXPECT(!lie_contact_mac(hat, hat, hat - tiny, hat + tiny, real(0.5)));

  // Tight box around a far μ: band small vs |⟨q, μ⟩| ⇒ accept.
  const vec6 mu = lie_sphere_hat(lie_sphere(vec3(5, 0, 0), 0.5));
  const real sep = std::abs(lie_dot(hat, mu));
  GAUDI_EXPECT(sep > real(0.05));
  const vec6 slim = vec6::Constant(real(1e-4));
  GAUDI_EXPECT(lie_contact_mac(hat, mu, mu - slim, mu + slim, real(0.5)));
  // Fat box: η-halfwidth covers contact ⇒ open.
  const vec6 fat = vec6::Constant(real(2));
  GAUDI_EXPECT(!lie_contact_mac(hat, mu, mu - fat, mu + fat, real(0.5)));

  // Coincident section spheres: walk must not lump (every leaf).
  const int n = 12;
  std::vector<vec6> Ss(n), Pp(n);
  for (int i = 0; i < n; ++i) {
    const vec3 x(1e-9 * i, 0, 0);
    const lie_contact_element L = lie_contact(x, vec3(0, 0, 1));
    Pp[i] = L.point;
    Ss[i] = L.point + L.plane; // κ = 1, nearly the same sphere
  }
  const auto tree = lie_sphere_tree::create(Ss, Pp);
  int far = 0, leaves = 0;
  traverse_lie_opening(
      *tree, 0, Ss[0], real(0.5),
      [&](index_t) { ++far; },
      [&](index_t, index_t) { ++leaves; });
  GAUDI_EXPECT(far == 0);
  GAUDI_EXPECT(leaves == n);
}

GAUDI_TEST(lie_lift_bh_eps_zero_matches_dense) {
  using namespace albers;
  const int n = 10;
  const real twopi = real(2) * std::acos(real(-1));
  std::vector<vec3> x(2 * n), N(2 * n);
  std::vector<real> kappa(2 * n, 1.5), ell(2 * n);
  for (int c = 0; c < 2; ++c) {
    const real cx = c == 0 ? real(0) : real(2.4);
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      const int k = c * n + i;
      x[k] = vec3(cx + std::cos(th), std::sin(th), 0);
      N[k] = vec3(std::cos(th), std::sin(th), 0);
    }
  }
  for (int c = 0; c < 2; ++c)
    for (int i = 0; i < n; ++i) {
      const int k = c * n + i;
      ell[k] = (x[c * n + (i + 1) % n] - x[k]).norm();
    }

  const auto dense =
      lie_lift_energy_bar_ss(x, N, kappa, ell, 1, 0.5, 2, 1e-4, 1, n);
  const auto bh0 = lie_lift_energy_bar_ss_bh(x, N, kappa, ell, 1, 0.5, 2, 1e-4,
                                             1, n, real(0));
  GAUDI_EXPECT(std::abs(bh0.bar - dense.bar) < 1e-12);
  GAUDI_EXPECT(std::abs(bh0.ss - dense.ss) < 1e-12);
}

GAUDI_TEST(lie_lift_grad_kappa_bh_matches_dense) {
  using namespace albers;
  const int n = 10;
  const real twopi = real(2) * std::acos(real(-1));
  std::vector<vec3> x(2 * n), N(2 * n);
  std::vector<real> kappa(2 * n, 1.4), ell(2 * n);
  for (int c = 0; c < 2; ++c) {
    const real cx = c == 0 ? real(0) : real(2.4);
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      const int k = c * n + i;
      x[k] = vec3(cx + std::cos(th), std::sin(th), 0);
      N[k] = vec3(std::cos(th), std::sin(th), 0);
    }
  }
  for (int c = 0; c < 2; ++c)
    for (int i = 0; i < n; ++i) {
      const int k = c * n + i;
      ell[k] = (x[c * n + (i + 1) % n] - x[k]).norm();
    }

  const real w_bar = 1, w_ss = 0.5, p = 2, eps = 1e-4;
  const auto dense =
      lie_lift_grad_kappa(x, N, kappa, ell, w_bar, w_ss, p, eps, 1, n);
  const auto bh0 = lie_lift_grad_kappa_bh(x, N, kappa, ell, w_bar, w_ss, p,
                                          eps, 1, n, real(0));
  real err0 = 0;
  for (int i = 0; i < 2 * n; ++i)
    err0 = std::max(err0, std::abs(bh0[i] - dense[i]));
  GAUDI_EXPECT(err0 < 1e-12);

  const auto bh = lie_lift_grad_kappa_bh(x, N, kappa, ell, w_bar, w_ss, p, eps,
                                         1, n, real(0.5));
  real num = 0, den = 0;
  for (int i = 0; i < 2 * n; ++i) {
    num += (bh[i] - dense[i]) * (bh[i] - dense[i]);
    den += dense[i] * dense[i];
  }
  GAUDI_EXPECT(den > 0);
  GAUDI_EXPECT(std::sqrt(num / den) < real(0.2));
}

GAUDI_TEST(lie_lift_grads_bh_descent_opens_gap) {
  using namespace albers;
  const int n = 8;
  const real twopi = real(2) * std::acos(real(-1));
  const real gap0 = 0.25;
  std::vector<vec3> x(2 * n), N(2 * n);
  std::vector<real> kappa(2 * n, 2), ell(2 * n);
  for (int c = 0; c < 2; ++c) {
    const real cx = c == 0 ? real(0) : real(2) + gap0;
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      const int k = c * n + i;
      x[k] = vec3(cx + std::cos(th), std::sin(th), 0);
      N[k] = vec3(std::cos(th), std::sin(th), 0);
    }
  }
  auto fill_ell = [&](std::vector<real> &e, const std::vector<vec3> &xx) {
    for (int c = 0; c < 2; ++c)
      for (int i = 0; i < n; ++i) {
        const int k = c * n + i;
        e[k] = (xx[c * n + (i + 1) % n] - xx[k]).norm();
      }
  };
  fill_ell(ell, x);
  auto gap_of = [&](const std::vector<vec3> &xx) {
    real dmin = 1e9;
    for (int i = 0; i < n; ++i)
      for (int j = n; j < 2 * n; ++j)
        dmin = std::min(dmin, (xx[i] - xx[j]).norm());
    return dmin;
  };

  const real w_bar = 1, w_ss = 0.1, p = 2, eps = 1e-4;
  auto step = [&](real bh) {
    const real E0 =
        lie_lift_energy_bar_ss_bh(x, N, kappa, ell, w_bar, w_ss, p, eps, 1, n,
                                  bh)
            .total;
    const real g0 = gap_of(x);
    const auto g =
        lie_lift_grads_bh(x, N, kappa, ell, w_bar, w_ss, p, eps, 1, n, bh);
    const real dt = 2e-4;
    std::vector<vec3> x1 = x;
    std::vector<real> k1 = kappa;
    std::vector<vec3> N1 = N;
    for (int i = 0; i < 2 * n; ++i) {
      x1[i] -= dt * g.gx[i];
      k1[i] = std::clamp(k1[i] - 5e-3 * g.gk[i], real(0.5), real(5));
    }
    for (int c = 0; c < 2; ++c) {
      vec3 ctr = vec3::Zero();
      for (int i = 0; i < n; ++i)
        ctr += x1[c * n + i];
      ctr /= real(n);
      for (int i = 0; i < n; ++i)
        N1[c * n + i] = (x1[c * n + i] - ctr).normalized();
    }
    std::vector<real> ell1 = ell;
    fill_ell(ell1, x1);
    const real E1 =
        lie_lift_energy_bar_ss_bh(x1, N1, k1, ell1, w_bar, w_ss, p, eps, 1, n,
                                  bh)
            .total;
    return std::make_tuple(E0, E1, g0, gap_of(x1));
  };

  {
    auto [E0, E1, g0, g1] = step(real(0));
    GAUDI_EXPECT(E1 < E0);
    GAUDI_EXPECT(g1 > g0);
  }
  // Analytic forces on the current η-MAC piece: joint step opens the gap.
  {
    auto [E0, E1, g0, g1] = step(real(0.5));
    GAUDI_EXPECT(E1 < E0);
    GAUDI_EXPECT(g1 > g0);
  }
}

GAUDI_TEST(lie_lift_bh_approximates_dense) {
  using namespace albers;
  const int n = 16;
  const real twopi = real(2) * std::acos(real(-1));
  std::vector<vec3> x(2 * n), N(2 * n);
  std::vector<real> kappa(2 * n, 1.2), ell(2 * n);
  for (int c = 0; c < 2; ++c) {
    const real cx = c == 0 ? real(0) : real(2.5);
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      const int k = c * n + i;
      x[k] = vec3(cx + std::cos(th), std::sin(th), 0.05 * std::sin(2 * th));
      N[k] = vec3(std::cos(th), std::sin(th), 0).normalized();
    }
  }
  for (int c = 0; c < 2; ++c)
    for (int i = 0; i < n; ++i) {
      const int k = c * n + i;
      ell[k] = (x[c * n + (i + 1) % n] - x[k]).norm();
    }

  const auto dense =
      lie_lift_energy_bar_ss(x, N, kappa, ell, 1, 0.5, 2, 1e-4, 1, n);
  const auto quad = lie_lift_energy_bar_ss_bh(x, N, kappa, ell, 1, 0.5, 2, 1e-4,
                                              1, n, real(0.5), true);
  GAUDI_EXPECT(dense.bar > 0);
  GAUDI_EXPECT(dense.ss > 0);
  const real rel_bar = std::abs(quad.bar - dense.bar) / dense.bar;
  const real rel_ss = std::abs(quad.ss - dense.ss) / dense.ss;
  // Integrated BH error is not monotone in the multipole order (half-weight
  // walk); local Taylor improvement is checked in lie_lift_ss_far_quad_*.
  GAUDI_EXPECT(rel_bar < real(0.15));
  GAUDI_EXPECT(rel_ss < real(0.15));
}

GAUDI_TEST(lie_lift_ss_far_quad_matches_taylor) {
  using namespace albers;
  // Two-leaf cluster: exact Σ m φ vs monopole + quad Taylor.
  const vec6 S0 = lie_sphere(vec3(0, 0, 0), 1);
  const vec6 S1 = lie_sphere(vec3(0.2, 0, 0), 1.05);
  const real m0 = 1, m1 = 1.5;
  const real M = m0 + m1;
  const vec6 Sbar = (m0 * S0 + m1 * S1) / M;
  const vec6 d0 = S0 - Sbar, d1 = S1 - Sbar;
  const mat6 Q = m0 * d0 * d0.transpose() + m1 * d1 * d1.transpose();
  const vec6 Sq = lie_sphere(vec3(4, 1, 0), 0.8);
  const real p = 2, eps = 1e-4;
  const real exact =
      m0 * std::pow(eps + std::abs(lie_dot(Sq, S0)), -p) +
      m1 * std::pow(eps + std::abs(lie_dot(Sq, S1)), -p);
  const real mono = lie_lift_ss_far(Sq, M, Sbar, Q, p, eps, false);
  const real quad = lie_lift_ss_far(Sq, M, Sbar, Q, p, eps, true);
  GAUDI_EXPECT(std::abs(quad - exact) < std::abs(mono - exact));
}

GAUDI_TEST(lie_lift_bar_far_quad_matches_taylor) {
  using namespace albers;
  // Contact element at origin; two-leaf point cluster along the normal —
  // same P_j = lie_point layout as dense E_bar.
  const vec3 xi = vec3::Zero();
  const vec3 Ni = vec3(0, 0, 1);
  const real kappa = 0.5;
  const vec6 Pi = lie_point(xi);
  const vec6 Si = kappa * Pi + lie_plane(Ni, Ni.dot(xi));
  const vec6 P0 = lie_point(vec3(0.2, 0.1, 3.0));
  const vec6 P1 = lie_point(vec3(-0.15, -0.05, 3.05));
  const real m0 = 1, m1 = 1.2;
  const real M = m0 + m1;
  const vec6 Pbar = (m0 * P0 + m1 * P1) / M;
  const vec6 d0 = P0 - Pbar, d1 = P1 - Pbar;
  const mat6 Q = m0 * d0 * d0.transpose() + m1 * d1 * d1.transpose();
  const real p = 2, eps = 1e-4;
  auto term = [&](const vec6 &Pj) {
    const real r = lie_lift_pencil_ratio(Si, Pi, Pj, eps);
    return std::pow(eps * eps + r * r, real(0.5) * p);
  };
  const real exact = m0 * term(P0) + m1 * term(P1);
  const real mono = lie_lift_bar_far(Si, Pi, M, Pbar, Q, p, eps, false);
  const real quad = lie_lift_bar_far(Si, Pi, M, Pbar, Q, p, eps, true);
  GAUDI_EXPECT(std::abs(quad - exact) < std::abs(mono - exact));
}

// ---------------------------------------------------------------------------
// Multi-step three-term flow (sympy --flow parity): BH forces + E_fair
// ---------------------------------------------------------------------------

namespace lie_lift_flow_detail {
using namespace albers;

inline void fill_component_ell(std::vector<real> &ell,
                               const std::vector<vec3> &x, int n0) {
  const int n = static_cast<int>(x.size());
  ell.resize(static_cast<size_t>(n));
  for (int c = 0; c < 2; ++c)
    for (int i = 0; i < n0; ++i) {
      const int k = c * n0 + i;
      ell[static_cast<size_t>(k)] =
          (x[static_cast<size_t>(c * n0 + (i + 1) % n0)] -
           x[static_cast<size_t>(k)])
              .norm();
    }
}

inline void refresh_component_normals(std::vector<vec3> &N,
                                      const std::vector<vec3> &x, int n0) {
  N.resize(x.size());
  for (int c = 0; c < 2; ++c) {
    vec3 ctr = vec3::Zero();
    for (int i = 0; i < n0; ++i)
      ctr += x[static_cast<size_t>(c * n0 + i)];
    ctr /= real(n0);
    for (int i = 0; i < n0; ++i)
      N[static_cast<size_t>(c * n0 + i)] =
          (x[static_cast<size_t>(c * n0 + i)] - ctr).normalized();
  }
}

inline real component_gap(const std::vector<vec3> &x, int n0) {
  real dmin = 1e9;
  for (int i = 0; i < n0; ++i)
    for (int j = n0; j < 2 * n0; ++j)
      dmin = std::min(dmin, (x[static_cast<size_t>(i)] -
                             x[static_cast<size_t>(j)])
                                .norm());
  return dmin;
}

inline real min_ss_abs(const std::vector<vec3> &x, const std::vector<vec3> &N,
                       const std::vector<real> &kappa, int n0) {
  const int n = static_cast<int>(x.size());
  std::vector<vec6> S(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    S[static_cast<size_t>(i)] =
        lie_curvature_sphere(x[static_cast<size_t>(i)], N[static_cast<size_t>(i)],
                             kappa[static_cast<size_t>(i)]);
  real m = 1e9;
  for (int i = 0; i < n; ++i)
    for (int j = i + 1; j < n; ++j) {
      if (lie_lift_pair_skip(i, j, n, 1, n0))
        continue;
      m = std::min(m, std::abs(lie_dot(S[static_cast<size_t>(i)],
                                       S[static_cast<size_t>(j)])));
    }
  return m;
}

inline real gauss_linking(const std::vector<vec3> &x, int n0) {
  real link = 0;
  const real four_pi = real(4) * real(M_PI);
  for (int i = 0; i < n0; ++i) {
    const vec3 &a0 = x[static_cast<size_t>(i)];
    const vec3 &a1 = x[static_cast<size_t>((i + 1) % n0)];
    const vec3 ma = real(0.5) * (a0 + a1);
    const vec3 da = a1 - a0;
    for (int j = 0; j < n0; ++j) {
      const vec3 &b0 = x[static_cast<size_t>(n0 + j)];
      const vec3 &b1 = x[static_cast<size_t>(n0 + (j + 1) % n0)];
      const vec3 mb = real(0.5) * (b0 + b1);
      const vec3 db = b1 - b0;
      const vec3 r = ma - mb;
      const real nrm = r.norm();
      if (nrm < real(1e-14))
        continue;
      link += da.dot(db.cross(r)) / (nrm * nrm * nrm);
    }
  }
  return link / four_pi;
}

inline void two_near_circles(int n, real gap, std::vector<vec3> &x,
                             std::vector<vec3> &N, std::vector<real> &ell) {
  const real twopi = real(2) * real(M_PI);
  x.resize(static_cast<size_t>(2 * n));
  N.resize(static_cast<size_t>(2 * n));
  for (int c = 0; c < 2; ++c) {
    const real cx = c == 0 ? real(0) : real(2) + gap;
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      const int k = c * n + i;
      x[static_cast<size_t>(k)] = vec3(cx + std::cos(th), std::sin(th), 0);
      N[static_cast<size_t>(k)] = vec3(std::cos(th), std::sin(th), 0);
    }
  }
  fill_component_ell(ell, x, n);
}

inline void hopf_link_circles(int n, std::vector<vec3> &x, std::vector<vec3> &N,
                              std::vector<real> &ell) {
  const real twopi = real(2) * real(M_PI);
  const real radius = 1;
  x.resize(static_cast<size_t>(2 * n));
  N.resize(static_cast<size_t>(2 * n));
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    x[static_cast<size_t>(i)] =
        vec3(radius * std::cos(th), radius * std::sin(th), 0);
    N[static_cast<size_t>(i)] = vec3(std::cos(th), std::sin(th), 0);
    x[static_cast<size_t>(n + i)] = vec3(radius + radius * std::cos(th), 0,
                                         radius * std::sin(th));
    N[static_cast<size_t>(n + i)] =
        (x[static_cast<size_t>(n + i)] - vec3(radius, 0, 0)).normalized();
  }
  fill_component_ell(ell, x, n);
}

} // namespace lie_lift_flow_detail

GAUDI_TEST(lie_lift_flow_joint_kappa_opens_gap) {
  using namespace albers;
  using namespace lie_lift_flow_detail;
  const int n = 8;
  const real w_fair = 0.05, w_bar = 1, w_ss = 0.1, p = 2, eps = 1e-4;
  const real bh = 0.5;
  const real dt_x = 2e-4, dt_k = 5e-3;
  const int steps = 12;

  std::vector<vec3> x, N;
  std::vector<real> ell, kappa(static_cast<size_t>(2 * n), 2);
  two_near_circles(n, real(0.25), x, N, ell);

  const real E0 =
      lie_lift_energy_total_bh(x, N, kappa, ell, w_fair, w_bar, w_ss, p, eps, 1,
                               n, bh)
          .total;
  const real g0 = component_gap(x, n);
  const real ss0 = min_ss_abs(x, N, kappa, n);
  GAUDI_EXPECT(ss0 > real(1e-3));

  for (int s = 0; s < steps; ++s) {
    const auto g = lie_lift_grads_total_bh(x, N, kappa, ell, w_fair, w_bar,
                                           w_ss, p, eps, 1, n, bh);
    for (int i = 0; i < 2 * n; ++i) {
      x[static_cast<size_t>(i)] -= dt_x * g.gx[static_cast<size_t>(i)];
      kappa[static_cast<size_t>(i)] = std::clamp(
          kappa[static_cast<size_t>(i)] - dt_k * g.gk[static_cast<size_t>(i)],
          real(0.5), real(5));
    }
    refresh_component_normals(N, x, n);
    fill_component_ell(ell, x, n);
  }

  const real E1 =
      lie_lift_energy_total_bh(x, N, kappa, ell, w_fair, w_bar, w_ss, p, eps, 1,
                               n, bh)
          .total;
  const real g1 = component_gap(x, n);
  const real ss1 = min_ss_abs(x, N, kappa, n);
  GAUDI_EXPECT(E1 < E0);
  GAUDI_EXPECT(g1 > g0);
  GAUDI_EXPECT(ss1 > real(1e-3));
}

GAUDI_TEST(lie_lift_flow_hopf_joint_kappa) {
  using namespace albers;
  using namespace lie_lift_flow_detail;
  const int n = 8;
  const real w_fair = 0.05, w_bar = 1, w_ss = 0.15, p = 2, eps = 1e-4;
  const real bh = 0.5;
  const real dt_x = 1.5e-4, dt_k = 3e-3;
  const int steps = 10;

  std::vector<vec3> x, N;
  std::vector<real> ell, kappa(static_cast<size_t>(2 * n), 2);
  hopf_link_circles(n, x, N, ell);

  const real E0 =
      lie_lift_energy_total_bh(x, N, kappa, ell, w_fair, w_bar, w_ss, p, eps, 1,
                               n, bh)
          .total;
  const real ss0 = min_ss_abs(x, N, kappa, n);
  const real gap0 = component_gap(x, n);
  const real link0 = gauss_linking(x, n);
  GAUDI_EXPECT(ss0 > real(1e-3));
  GAUDI_EXPECT(std::abs(link0) > real(0.7));

  for (int s = 0; s < steps; ++s) {
    const auto g = lie_lift_grads_total_bh(x, N, kappa, ell, w_fair, w_bar,
                                           w_ss, p, eps, 1, n, bh);
    for (int i = 0; i < 2 * n; ++i) {
      x[static_cast<size_t>(i)] -= dt_x * g.gx[static_cast<size_t>(i)];
      kappa[static_cast<size_t>(i)] = std::clamp(
          kappa[static_cast<size_t>(i)] - dt_k * g.gk[static_cast<size_t>(i)],
          real(0.5), real(5));
    }
    refresh_component_normals(N, x, n);
    fill_component_ell(ell, x, n);
  }

  const real E1 =
      lie_lift_energy_total_bh(x, N, kappa, ell, w_fair, w_bar, w_ss, p, eps, 1,
                               n, bh)
          .total;
  const real ss1 = min_ss_abs(x, N, kappa, n);
  const real gap1 = component_gap(x, n);
  const real link1 = gauss_linking(x, n);
  GAUDI_EXPECT(E1 < E0);
  GAUDI_EXPECT(ss1 > real(1e-3));
  GAUDI_EXPECT(gap1 > real(0.05));
  GAUDI_EXPECT(std::abs(link1) > real(0.5));
  (void)gap0;
}

// ---------------------------------------------------------------------------
// Discrete Möbius / Kusner–Sullivan (first cut)
// ---------------------------------------------------------------------------

GAUDI_TEST(mobius_ks_rises_as_circles_approach) {
  using namespace albers;
  const int n = 10;
  auto make = [&](real gap) {
    std::vector<vec3> x(static_cast<size_t>(2 * n));
    const real twopi = real(2) * real(M_PI);
    for (int c = 0; c < 2; ++c) {
      const real cx = c == 0 ? real(0) : real(2) + gap;
      for (int i = 0; i < n; ++i) {
        const real th = twopi * real(i) / real(n);
        x[static_cast<size_t>(c * n + i)] =
            vec3(cx + std::cos(th), std::sin(th), 0);
      }
    }
    return x;
  };
  const real E1 = mobius_knot_energy(make(1.0), n);
  const real E2 = mobius_knot_energy(make(0.25), n);
  const real E3 = mobius_knot_energy(make(0.08), n);
  GAUDI_EXPECT(E1 < E2);
  GAUDI_EXPECT(E2 < E3);
}

GAUDI_TEST(mobius_ks_grad_matches_fd) {
  using namespace albers;
  const int n = 8;
  std::vector<vec3> x(static_cast<size_t>(2 * n));
  const real twopi = real(2) * real(M_PI);
  for (int c = 0; c < 2; ++c) {
    const real cx = c == 0 ? real(0) : real(2.3);
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      // Break equal-arc ties (opposite vertices on a regular ring).
      const real r = real(1) + real(0.04) * real(i) / real(n) +
                     real(0.02) * real(c);
      x[static_cast<size_t>(c * n + i)] =
          vec3(cx + r * std::cos(th), r * std::sin(th),
               real(0.05) * std::sin(th + real(0.7) * real(i)));
    }
  }
  const auto ga = mobius_knot_grad(x, n);
  const real h = 1e-6;
  real abs_err = 0, scale = 0;
  for (int i = 0; i < 2 * n; ++i) {
    for (int k = 0; k < 3; ++k) {
      std::vector<vec3> xp = x, xm = x;
      xp[static_cast<size_t>(i)][k] += h;
      xm[static_cast<size_t>(i)][k] -= h;
      const real fd =
          (mobius_knot_energy(xp, n) - mobius_knot_energy(xm, n)) /
          (real(2) * h);
      const real d = ga[static_cast<size_t>(i)][k] - fd;
      abs_err += d * d;
      scale += fd * fd;
    }
  }
  abs_err = std::sqrt(abs_err);
  scale = std::sqrt(scale) + real(1e-12);
  GAUDI_EXPECT(abs_err / scale < real(1e-5));
}

GAUDI_TEST(mobius_ks_flow_opens_gap) {
  using namespace albers;
  const int n = 10;
  const real gap0 = 0.25;
  std::vector<vec3> x(static_cast<size_t>(2 * n));
  const real twopi = real(2) * real(M_PI);
  for (int c = 0; c < 2; ++c) {
    const real cx = c == 0 ? real(0) : real(2) + gap0;
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      x[static_cast<size_t>(c * n + i)] =
          vec3(cx + std::cos(th), std::sin(th), 0);
    }
  }
  auto gap = [&]() {
    real d = 1e9;
    for (int i = 0; i < n; ++i)
      for (int j = n; j < 2 * n; ++j)
        d = std::min(d, (x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)])
                            .norm());
    return d;
  };
  const real g0 = gap();
  const real E0 = mobius_knot_energy(x, n);
  const real dt = 2e-3;
  for (int s = 0; s < 12; ++s) {
    const auto g = mobius_knot_grad(x, n);
    for (int i = 0; i < 2 * n; ++i)
      x[static_cast<size_t>(i)] -= dt * g[static_cast<size_t>(i)];
  }
  const real g1 = gap();
  const real E1 = mobius_knot_energy(x, n);
  GAUDI_EXPECT(g1 > g0);
  GAUDI_EXPECT(E1 < E0);
}

// ---------------------------------------------------------------------------
// Chord residual E_N + soft sphere-cloud contact (reuses lie_sphere_tree BH)
// ---------------------------------------------------------------------------

GAUDI_TEST(chord_contact_circle_is_near_zero) {
  using namespace albers;
  const int n = 24;
  std::vector<vec3> x(static_cast<size_t>(n));
  const real twopi = real(2) * real(M_PI);
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    x[static_cast<size_t>(i)] = vec3(std::cos(th), std::sin(th), 0);
  }
  const real E = chord_contact_energy(x);
  GAUDI_EXPECT(E < real(1e-6));
}

GAUDI_TEST(chord_contact_rises_as_circles_approach) {
  using namespace albers;
  const int n = 10;
  const real twopi = real(2) * real(M_PI);
  auto make = [&](real gap) {
    std::vector<vec3> x(static_cast<size_t>(2 * n));
    for (int c = 0; c < 2; ++c) {
      const real cx = c == 0 ? real(0) : real(2) + gap;
      for (int i = 0; i < n; ++i) {
        const real th = twopi * real(i) / real(n);
        x[static_cast<size_t>(c * n + i)] =
            vec3(cx + std::cos(th), std::sin(th), 0);
      }
    }
    return x;
  };
  const real e1 = chord_contact_energy(make(1.0), n);
  const real e2 = chord_contact_energy(make(0.25), n);
  const real e3 = chord_contact_energy(make(0.08), n);
  GAUDI_EXPECT(e1 < e2);
  GAUDI_EXPECT(e2 < e3);
}

GAUDI_TEST(lie_sphere_contact_bh_eps_zero_matches_dense) {
  using namespace albers;
  const int n = 12;
  const real twopi = real(2) * real(M_PI);
  std::vector<vec3> x(static_cast<size_t>(2 * n)), N(static_cast<size_t>(2 * n));
  std::vector<real> kappa(static_cast<size_t>(2 * n), real(1)),
      mass(static_cast<size_t>(2 * n), real(1));
  for (int c = 0; c < 2; ++c) {
    const real cx = c == 0 ? real(0) : real(2.4);
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      const int k = c * n + i;
      x[static_cast<size_t>(k)] =
          vec3(cx + std::cos(th), std::sin(th), 0.05 * std::sin(2 * th));
      N[static_cast<size_t>(k)] =
          vec3(std::cos(th), std::sin(th), 0).normalized();
    }
  }
  const auto S = lie_adjoint_spheres(x, N, kappa, real(0.1));
  const real dense =
      lie_sphere_contact_energy_dense(S, mass, real(1), real(1e-4), 1, n);
  const real bh0 = lie_sphere_contact_energy_bh(S, mass, real(1), real(1e-4), 1,
                                                n, real(0), true);
  GAUDI_EXPECT(std::abs(dense - bh0) < real(1e-12) * (dense + real(1)));
  GAUDI_EXPECT(dense > real(0));
}

GAUDI_TEST(lie_sphere_contact_bh_approximates_dense) {
  using namespace albers;
  const int n = 16;
  const real twopi = real(2) * real(M_PI);
  std::vector<vec3> x(static_cast<size_t>(2 * n)), N(static_cast<size_t>(2 * n));
  std::vector<real> kappa(static_cast<size_t>(2 * n), real(1.1)),
      mass(static_cast<size_t>(2 * n));
  for (int c = 0; c < 2; ++c) {
    const real cx = c == 0 ? real(0) : real(2.5);
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      const int k = c * n + i;
      x[static_cast<size_t>(k)] =
          vec3(cx + std::cos(th), std::sin(th), 0.05 * std::sin(2 * th));
      N[static_cast<size_t>(k)] =
          vec3(std::cos(th), std::sin(th), 0).normalized();
    }
  }
  for (int c = 0; c < 2; ++c)
    for (int i = 0; i < n; ++i) {
      const int k = c * n + i;
      mass[static_cast<size_t>(k)] =
          (x[static_cast<size_t>(c * n + (i + 1) % n)] -
           x[static_cast<size_t>(k)])
              .norm();
    }
  const auto S = lie_adjoint_spheres(x, N, kappa, real(0.1));
  const real dense =
      lie_sphere_contact_energy_dense(S, mass, real(1), real(1e-4), 1, n);
  const real bh = lie_sphere_contact_energy_bh(S, mass, real(1), real(1e-4), 1,
                                               n, real(0.5), true);
  GAUDI_EXPECT(dense > real(0));
  const real rel = std::abs(bh - dense) / dense;
  GAUDI_EXPECT(rel < real(0.15));
}

GAUDI_TEST(chord_contact_flow_opens_gap) {
  using namespace albers;
  const int n = 8;
  const real gap0 = 0.3;
  const real twopi = real(2) * real(M_PI);
  auto make = [&]() {
    std::vector<vec3> x(static_cast<size_t>(2 * n));
    for (int c = 0; c < 2; ++c) {
      const real cx = c == 0 ? real(0) : real(2) + gap0;
      for (int i = 0; i < n; ++i) {
        const real th = twopi * real(i) / real(n);
        x[static_cast<size_t>(c * n + i)] = vec3(
            cx + std::cos(th), std::sin(th),
            c == 0 ? real(0.12) * std::sin(2 * th) : real(0));
      }
    }
    return x;
  };
  std::vector<vec3> x = make();
  auto gap = [&]() {
    real d = 1e9;
    for (int i = 0; i < n; ++i)
      for (int j = n; j < 2 * n; ++j)
        d = std::min(d, (x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)])
                            .norm());
    return d;
  };
  const real g0 = gap();
  const real E0 = chord_contact_energy(x, n);
  for (int s = 0; s < 12; ++s)
    chord_contact_flow_step(x, n, real(8e-3));
  const real g1 = gap();
  const real E1 = chord_contact_energy(x, n);
  GAUDI_EXPECT(g1 > g0);
  GAUDI_EXPECT(E1 < E0);
}

/// Chord-normal TP Lie sphere: κ = 2|d×T|/|d|², sphere incident on both ends.
GAUDI_TEST(lie_tp_chord_kappa_and_sphere_incident) {
  using namespace albers;
  const vec3 x_s = vec3::Zero();
  const vec3 T(1, 0, 0);
  const vec3 x_t(1, 1, 0);
  const vec3 d = x_t - x_s;
  const real kap = lie_tp_chord_kappa(T, d);
  const vec3 n = lie_tp_chord_normal(T, d);
  GAUDI_EXPECT(std::abs(kap - real(2) * n.dot(d) / d.squaredNorm()) <
               real(1e-12));
  GAUDI_EXPECT(std::abs(kap - real(1)) < real(1e-12));
  vec3 n2;
  real k2;
  lie_tp_chord_sphere(x_s, T, x_t, &n2, &k2);
  const vec3 c = x_s + n2 / k2;
  const real r = real(1) / k2;
  GAUDI_EXPECT(std::abs((c - x_s).norm() - r) < real(1e-10));
  GAUDI_EXPECT(std::abs((c - x_t).norm() - r) < real(1e-10));
  GAUDI_EXPECT(std::abs((c - x_s).dot(T)) < real(1e-10));
}

GAUDI_TEST(lie_tp_chord_rises_as_circles_approach) {
  using namespace albers;
  const int n = 10;
  const real twopi = real(2) * real(M_PI);
  auto make = [&](real gap) {
    std::vector<vec3> x(static_cast<size_t>(2 * n));
    for (int c = 0; c < 2; ++c) {
      const real cx = c == 0 ? real(0) : real(2) + gap;
      for (int i = 0; i < n; ++i) {
        const real th = twopi * real(i) / real(n);
        x[static_cast<size_t>(c * n + i)] =
            vec3(cx + std::cos(th), std::sin(th), 0);
      }
    }
    return x;
  };
  const real e1 = lie_tp_chord_energy(make(1.0), n, 1, real(4), real(0.25));
  const real e2 = lie_tp_chord_energy(make(0.35), n, 1, real(4), real(0.25));
  const real e3 = lie_tp_chord_energy(make(0.12), n, 1, real(4), real(0.25));
  GAUDI_EXPECT(e1 < e2);
  GAUDI_EXPECT(e2 < e3);
}

GAUDI_TEST(lie_tp_chord_flow_opens_gap) {
  using namespace albers;
  const int n = 8;
  const real gap0 = 0.28;
  const real twopi = real(2) * real(M_PI);
  std::vector<vec3> x(static_cast<size_t>(2 * n));
  for (int c = 0; c < 2; ++c) {
    const real cx = c == 0 ? real(0) : real(2) + gap0;
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      x[static_cast<size_t>(c * n + i)] = vec3(
          cx + std::cos(th), std::sin(th),
          c == 0 ? real(0.12) * std::sin(2 * th) : real(0));
    }
  }
  auto gap = [&]() {
    real d = 1e9;
    for (int i = 0; i < n; ++i)
      for (int j = n; j < 2 * n; ++j)
        d = std::min(d, (x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)])
                            .norm());
    return d;
  };
  const real g0 = gap();
  const real E0 = lie_tp_chord_energy(x, n, 1, real(4), real(0.25));
  int accepts = 0;
  for (int s = 0; s < 30; ++s) {
    const auto info = lie_tp_chord_flow_step(
        x, n, real(2e-2), 1, real(4), 12, true, real(0.25));
    if (info.accepted)
      ++accepts;
  }
  const real g1 = gap();
  const real E1 = lie_tp_chord_energy(x, n, 1, real(4), real(0.25));
  GAUDI_EXPECT(accepts >= 5);
  GAUDI_EXPECT(E1 < E0);
  GAUDI_EXPECT(g1 > g0 * real(1.05));
}

GAUDI_TEST(lie_tp_chord_ellipse_circularizes) {
  using namespace albers;
  const int n = 24;
  const real twopi = real(2) * real(M_PI);
  std::vector<vec3> x(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    x[static_cast<size_t>(i)] =
        vec3(real(1.6) * std::cos(th), real(0.4) * std::sin(th), 0);
  }
  auto aspect = [&]() {
    real xmin = 1e9, xmax = -1e9, ymin = 1e9, ymax = -1e9;
    for (const auto &p : x) {
      xmin = std::min(xmin, p[0]);
      xmax = std::max(xmax, p[0]);
      ymin = std::min(ymin, p[1]);
      ymax = std::max(ymax, p[1]);
    }
    return (xmax - xmin) / std::max(ymax - ymin, real(1e-15));
  };
  const real a0 = aspect();
  const real E0 = lie_tp_chord_energy(x, 0, 1, real(4), real(0.1));
  int accepts = 0;
  for (int s = 0; s < 40; ++s) {
    const auto info = lie_tp_chord_flow_step(
        x, 0, real(3e-2), 1, real(4), 12, true, real(0.1));
    if (info.accepted)
      ++accepts;
  }
  const real a1 = aspect();
  const real E1 = lie_tp_chord_energy(x, 0, 1, real(4), real(0.1));
  GAUDI_EXPECT(accepts >= 8);
  GAUDI_EXPECT(E1 < E0);
  GAUDI_EXPECT(a1 < a0 * real(0.9));
}

GAUDI_TEST(lie_tp_chord_bh_eps_zero_matches_dense) {
  using namespace albers;
  const int n = 24;
  const real twopi = real(2) * real(M_PI);
  std::vector<vec3> ring(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    ring[static_cast<size_t>(i)] =
        vec3(std::cos(th), std::sin(th), real(0.15) * std::sin(3 * th));
  }
  // Dense fallback until dual-tree BH.
  const real dense0 = lie_tp_chord_energy(ring, 0, 1, real(4), real(0.25));
  const real bh0 =
      lie_tp_chord_energy_bh(ring, 0, 1, real(4), real(0), real(0.25));
  GAUDI_EXPECT(std::abs(dense0 - bh0) / std::max(dense0, real(1e-15)) <
               real(1e-14));
  const real bh =
      lie_tp_chord_energy_bh(ring, 0, 1, real(4), real(0.5), real(0.25));
  GAUDI_EXPECT(std::abs(bh - dense0) / std::max(dense0, real(1e-15)) <
               real(1e-14));
}

GAUDI_TEST(lie_adjoint_contact_flow_opens_gap) {
  using namespace albers;
  const int n = 8;
  const real gap0 = 0.3;
  const real twopi = real(2) * real(M_PI);
  std::vector<vec3> x(static_cast<size_t>(2 * n));
  for (int c = 0; c < 2; ++c) {
    const real cx = c == 0 ? real(0) : real(2) + gap0;
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      x[static_cast<size_t>(c * n + i)] = vec3(
          cx + std::cos(th), std::sin(th),
          c == 0 ? real(0.15) * std::sin(2 * th) : real(0));
    }
  }
  auto gap = [&]() {
    real d = 1e9;
    for (int i = 0; i < n; ++i)
      for (int j = n; j < 2 * n; ++j)
        d = std::min(d, (x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)])
                            .norm());
    return d;
  };
  std::vector<vec3> x_start = x;
  const real g0 = gap();
  const real E0 =
      lie_adjoint_contact_energy(x, n, real(0.1), real(1), real(1e-4), 1);
  for (int s = 0; s < 10; ++s)
    lie_adjoint_contact_flow_step(x, n, real(4e-3), real(0.1));
  const real g1 = gap();
  const real E1 =
      lie_adjoint_contact_energy(x, n, real(0.1), real(1), real(1e-4), 1);
  GAUDI_EXPECT(g1 > g0);
  GAUDI_EXPECT(E1 < E0);
  GAUDI_EXPECT(lie_adjoint_contact_energy(x_start, n) > E1 - real(1e-9));
}

GAUDI_TEST(lie_sphere_contact_grads_analytic_match_fd) {
  using namespace albers;
  const int n = 8;
  const real twopi = real(2) * real(M_PI);
  std::vector<vec3> c(static_cast<size_t>(2 * n));
  std::vector<real> r(static_cast<size_t>(2 * n)),
      mass(static_cast<size_t>(2 * n), real(1));
  for (int comp = 0; comp < 2; ++comp) {
    const real cx = comp == 0 ? real(0) : real(2.4);
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      const int k = comp * n + i;
      c[static_cast<size_t>(k)] =
          vec3(cx + 0.8 * std::cos(th), 0.8 * std::sin(th),
               0.05 * std::sin(2 * th));
      r[static_cast<size_t>(k)] = real(0.35) + real(0.02) * std::cos(th);
    }
  }
  const real p = real(1), eps = real(1e-4);
  const auto ga =
      lie_sphere_contact_grads_dense(c, r, mass, p, eps, 1, n);
  const auto gfd =
      lie_sphere_contact_grads_fd(c, r, mass, p, eps, 1, n, real(1e-5));
  real err_c = 0, err_r = 0;
  for (int i = 0; i < 2 * n; ++i) {
    err_c = std::max(err_c, (ga.gc[static_cast<size_t>(i)] -
                             gfd.gc[static_cast<size_t>(i)])
                                .norm());
    err_r = std::max(
        err_r, std::abs(ga.gr[static_cast<size_t>(i)] -
                        gfd.gr[static_cast<size_t>(i)]));
  }
  GAUDI_EXPECT(err_c < real(1e-4));
  GAUDI_EXPECT(err_r < real(1e-4));
}

GAUDI_TEST(lie_sphere_contact_grads_bh_eps_zero_matches_dense) {
  using namespace albers;
  const int n = 10;
  const real twopi = real(2) * real(M_PI);
  std::vector<vec3> c(static_cast<size_t>(2 * n));
  std::vector<real> r(static_cast<size_t>(2 * n)),
      mass(static_cast<size_t>(2 * n));
  for (int comp = 0; comp < 2; ++comp) {
    const real cx = comp == 0 ? real(0) : real(2.5);
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      const int k = comp * n + i;
      c[static_cast<size_t>(k)] =
          vec3(cx + std::cos(th), std::sin(th), 0.04 * std::cos(th));
      r[static_cast<size_t>(k)] = real(0.4);
      mass[static_cast<size_t>(k)] = real(0.5) + real(0.1) * real(i % 3);
    }
  }
  const auto gd =
      lie_sphere_contact_grads_dense(c, r, mass, real(1), real(1e-4), 1, n);
  const auto gb0 = lie_sphere_contact_grads_bh(c, r, mass, real(1), real(1e-4),
                                               1, n, real(0));
  real err = 0;
  for (int i = 0; i < 2 * n; ++i) {
    err = std::max(err, (gd.gc[static_cast<size_t>(i)] -
                         gb0.gc[static_cast<size_t>(i)])
                            .norm());
    err = std::max(err, std::abs(gd.gr[static_cast<size_t>(i)] -
                                 gb0.gr[static_cast<size_t>(i)]));
  }
  GAUDI_EXPECT(err < real(1e-12));
}

GAUDI_TEST(lie_soft_sigma_strong_pull_restores_adjoint) {
  using namespace albers;
  const int n = 8;
  const real twopi = real(2) * real(M_PI);
  std::vector<vec3> x(static_cast<size_t>(2 * n));
  for (int comp = 0; comp < 2; ++comp) {
    const real cx = comp == 0 ? real(0) : real(2.35);
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      x[static_cast<size_t>(comp * n + i)] =
          vec3(cx + std::cos(th), std::sin(th), 0);
    }
  }
  std::vector<vec3> c_star;
  std::vector<real> r_star;
  lie_adjoint_centers_radii(x, n, c_star, r_star, real(0.1));
  std::vector<vec3> c = c_star;
  std::vector<real> r = r_star;
  for (int i = 0; i < 2 * n; ++i) {
    c[static_cast<size_t>(i)] +=
        vec3(0.05 * std::sin(real(i)), -0.04 * std::cos(real(i)), 0.02);
    r[static_cast<size_t>(i)] += real(0.02) * ((i % 2) ? real(1) : real(-1));
  }
  auto drift = [&]() {
    real s = 0;
    for (int i = 0; i < 2 * n; ++i) {
      s += (c[static_cast<size_t>(i)] - c_star[static_cast<size_t>(i)])
               .squaredNorm();
      const real dr =
          r[static_cast<size_t>(i)] - r_star[static_cast<size_t>(i)];
      s += dr * dr;
    }
    return std::sqrt(s / real(2 * n));
  };
  const real d0 = drift();
  lie_soft_sigma_weights w;
  w.w_m = real(0);
  w.w_c = real(0);
  w.w_t = real(20);
  w.w_p = real(0);
  w.w_f = real(0);
  // E_target = w_t |δ|² ⇒ exact Newton step α = 1/(2 w_t).
  const real alpha = real(1) / (real(2) * w.w_t);
  for (int s = 0; s < 4; ++s) {
    const auto g =
        lie_soft_sigma_grad_cr(x, c, r, n, real(0.1), w);
    for (int i = 0; i < 2 * n; ++i) {
      c[static_cast<size_t>(i)] -= alpha * g.gc[static_cast<size_t>(i)];
      r[static_cast<size_t>(i)] -= alpha * g.gr[static_cast<size_t>(i)];
    }
  }
  const real d1 = drift();
  GAUDI_EXPECT(d1 < real(0.25) * d0);
  GAUDI_EXPECT(d1 < real(1e-6));
}

GAUDI_TEST(lie_soft_sigma_flow_opens_gap) {
  using namespace albers;
  const int n = 8;
  const real gap0 = 0.3;
  const real twopi = real(2) * real(M_PI);
  std::vector<vec3> x(static_cast<size_t>(2 * n));
  for (int comp = 0; comp < 2; ++comp) {
    const real cx = comp == 0 ? real(0) : real(2) + gap0;
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      x[static_cast<size_t>(comp * n + i)] = vec3(
          cx + std::cos(th), std::sin(th),
          comp == 0 ? real(0.15) * std::sin(2 * th) : real(0));
    }
  }
  std::vector<vec3> c;
  std::vector<real> r;
  lie_adjoint_centers_radii(x, n, c, r, real(0.1));
  lie_project_incidence(x, c, r);

  auto gap = [&]() {
    real d = 1e9;
    for (int i = 0; i < n; ++i)
      for (int j = n; j < 2 * n; ++j)
        d = std::min(d, (x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)])
                            .norm());
    return d;
  };

  lie_soft_sigma_weights w;
  w.w_m = real(1);
  w.w_c = real(0.35);
  w.w_t = real(8);
  w.w_p = real(1);
  w.w_f = real(0.05);
  const real g0 = gap();
  const real E0 =
      lie_soft_sigma_energy(x, c, r, n, real(0.1), w).total;
  const real M0 =
      lie_soft_sigma_energy(x, c, r, n, real(0.1), w).mobius;
  for (int s = 0; s < 18; ++s)
    lie_soft_sigma_flow_step(x, c, r, n, real(0.1), real(5e-3), real(3e-3), 4,
                             w);
  const real g1 = gap();
  const auto parts1 = lie_soft_sigma_energy(x, c, r, n, real(0.1), w);
  const real E1 = parts1.total;
  const real M1 = parts1.mobius;
  GAUDI_EXPECT(g1 > g0);
  GAUDI_EXPECT(E1 < E0);
  GAUDI_EXPECT(M1 < M0);
  // Covering held: incidence near zero after projection.
  GAUDI_EXPECT(lie_incidence_energy(x, c, r) < real(1e-20));
}

// ---------------------------------------------------------------------------
// Joint LS = TP in Lie form (MATH §18.9.5)
// ---------------------------------------------------------------------------

GAUDI_TEST(lie_tp_circle_residuals_vanish) {
  using namespace albers;
  const int n = 32;
  const real twopi = real(2) * real(M_PI);
  std::vector<vec3> x(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    x[static_cast<size_t>(i)] = vec3(std::cos(th), std::sin(th), 0);
  }
  std::vector<real> k(static_cast<size_t>(n), real(1));
  std::vector<real> k_star;
  const auto a =
      lie_tp_accumulate(x, k, 0, real(4), 1, real(1), real(1), &k_star);
  GAUDI_EXPECT(a.fit < real(1e-8));
  GAUDI_EXPECT(a.geo < real(1e-8));
  GAUDI_EXPECT(a.contact < real(1e-8));
  real kmean = 0;
  for (real ks : k_star)
    kmean += ks;
  kmean /= real(n);
  GAUDI_EXPECT(std::abs(kmean - real(1)) < real(1e-5));
}

GAUDI_TEST(lie_tp_identity_at_best_fit) {
  using namespace albers;
  const int n = 24;
  const real twopi = real(2) * real(M_PI);
  std::mt19937 rng(0);
  std::normal_distribution<real> noise(0, real(0.02));
  std::vector<vec3> x(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    x[static_cast<size_t>(i)] =
        vec3(std::cos(th), std::sin(th), real(0.15) * std::sin(real(2) * th)) +
        vec3(noise(rng), noise(rng), noise(rng));
  }
  const auto k_star = lie_tp_best_fit_k(x, 0, real(4), 1);
  const auto a = lie_tp_accumulate(x, k_star, 0, real(4), 1, real(1), real(0));
  const real lhs = a.tp_pair;
  const real rhs = a.local + a.fit + a.geo;
  const real rel = std::abs(lhs - rhs) / std::max(lhs, real(1e-15));
  GAUDI_EXPECT(rel < real(1e-10));
}

GAUDI_TEST(lie_tp_G_matches_lie_dot) {
  using namespace albers;
  const int n = 16;
  const real twopi = real(2) * real(M_PI);
  std::vector<vec3> x(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    x[static_cast<size_t>(i)] = vec3(std::cos(th), std::sin(th), 0);
  }
  lie_tp_frame f;
  lie_tp_frenet_TNB(x, 0, f);
  std::vector<real> k(static_cast<size_t>(n), real(1.2));
  const int s = 0, t = 5;
  const vec3 d = x[static_cast<size_t>(t)] - x[static_cast<size_t>(s)];
  const real G = lie_tp_G(k[static_cast<size_t>(s)], k[static_cast<size_t>(t)],
                          f.N[static_cast<size_t>(s)],
                          f.N[static_cast<size_t>(t)], d);
  const vec6 Ss = lie_curvature_sphere(x[static_cast<size_t>(s)],
                                       f.N[static_cast<size_t>(s)],
                                       k[static_cast<size_t>(s)]);
  const vec6 St = lie_curvature_sphere(x[static_cast<size_t>(t)],
                                       f.N[static_cast<size_t>(t)],
                                       k[static_cast<size_t>(t)]);
  GAUDI_EXPECT(std::abs(G + lie_dot(Ss, St)) < real(1e-10));
}

GAUDI_TEST(lie_tp_near_circles_barrier) {
  using namespace albers;
  using namespace lie_lift_flow_detail;
  const real gaps[3] = {real(1), real(0.35), real(0.12)};
  real Es[3] = {};
  for (int gi = 0; gi < 3; ++gi) {
    const int n = 12;
    std::vector<vec3> x, N;
    std::vector<real> ell;
    two_near_circles(n, gaps[gi], x, N, ell);
    const real twopi = real(2) * real(M_PI);
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      x[static_cast<size_t>(i)][2] += real(0.08) * std::sin(real(2) * th);
    }
    const auto k = lie_tp_best_fit_k(x, n, real(4), 1);
    Es[gi] = lie_tp_energy(x, k, n, real(4), 1, real(1), real(0)).E;
  }
  GAUDI_EXPECT(Es[0] < Es[1]);
  GAUDI_EXPECT(Es[1] < Es[2]);
}

GAUDI_TEST(lie_tp_flow_lowers_energy_near_circles) {
  using namespace albers;
  using namespace lie_lift_flow_detail;
  const int n = 10;
  std::vector<vec3> x, N;
  std::vector<real> ell;
  two_near_circles(n, real(0.3), x, N, ell);
  const real twopi = real(2) * real(M_PI);
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    x[static_cast<size_t>(i)][2] += real(0.1) * std::sin(real(2) * th);
  }
  auto k = lie_tp_best_fit_k(x, n, real(4), 1);
  const real E0 = lie_tp_energy(x, k, n, real(4), 1, real(1), real(0)).E;
  const real g0 = [&]() {
    real dmin = 1e9;
    for (int i = 0; i < n; ++i)
      for (int j = n; j < 2 * n; ++j)
        dmin = std::min(dmin, (x[static_cast<size_t>(i)] -
                               x[static_cast<size_t>(j)])
                                  .norm());
    return dmin;
  }();
  for (int s = 0; s < 12; ++s)
    lie_tp_flow_step(x, k, n, real(4), real(1), real(0), real(3e-3),
                     real(8e-3), real(0.2), real(5), 1);
  const real E1 = lie_tp_energy(x, k, n, real(4), 1, real(1), real(0)).E;
  real g1 = 1e9;
  for (int i = 0; i < n; ++i)
    for (int j = n; j < 2 * n; ++j)
      g1 = std::min(g1, (x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)])
                            .norm());
  GAUDI_EXPECT(E1 < E0);
  GAUDI_EXPECT(g1 > g0);
}

GAUDI_TEST(lie_tp_grad_k_matches_fd) {
  using namespace albers;
  using namespace lie_lift_flow_detail;
  const int n = 8;
  std::vector<vec3> x, N;
  std::vector<real> ell;
  two_near_circles(n, real(0.35), x, N, ell);
  const real twopi = real(2) * real(M_PI);
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    x[static_cast<size_t>(i)][2] += real(0.1) * std::sin(real(2) * th);
  }
  auto k = lie_tp_best_fit_k(x, n, real(4), 1);
  for (real &kv : k)
    kv += real(0.35);
  for (real lam : {real(0), real(0.3)}) {
    const auto ga = lie_tp_grad_k(x, k, n, real(4), 1, real(1), lam);
    const auto gf = lie_tp_grad_k_fd(x, k, n, real(4), 1, real(1), lam);
    real num = 0, den = 0;
    for (size_t i = 0; i < ga.size(); ++i) {
      num += (ga[i] - gf[i]) * (ga[i] - gf[i]);
      den += gf[i] * gf[i];
    }
    GAUDI_EXPECT(std::sqrt(num) / std::max(std::sqrt(den), real(1e-15)) <
                 real(1e-5));
  }
  const auto k_star = lie_tp_best_fit_k(x, n, real(4), 1);
  const auto g0 = lie_tp_grad_k(x, k_star, n, real(4), 1, real(1), real(0));
  real nrm = 0;
  for (real g : g0)
    nrm += g * g;
  GAUDI_EXPECT(std::sqrt(nrm) < real(1e-10));
}

GAUDI_TEST(lie_tp_jacobian_k_matches_energy_grad) {
  using namespace albers;
  using namespace lie_lift_flow_detail;
  const int n = 6;
  std::vector<vec3> x, N;
  std::vector<real> ell;
  two_near_circles(n, real(0.4), x, N, ell);
  const real twopi = real(2) * real(M_PI);
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    x[static_cast<size_t>(i)][2] += real(0.08) * std::sin(real(2) * th);
  }
  auto k = lie_tp_best_fit_k(x, n, real(4), 1);
  for (real &kv : k)
    kv += real(0.25);
  const real lam = real(0.25);
  const real scale = real(1); // beta=4
  const auto jk =
      lie_tp_jacobian_k(x, k, n, real(4), 1, real(1), lam, scale);
  // 2 J_k^T r == ∂E/∂k
  const int m = static_cast<int>(jk.first.size());
  Eigen::VectorXd r(m);
  for (int i = 0; i < m; ++i)
    r(i) = jk.first[static_cast<size_t>(i)];
  const Eigen::VectorXd gJ = real(2) * (jk.second.transpose() * r);
  const auto gE = lie_tp_grad_k(x, k, n, real(4), 1, real(1), lam);
  real num = 0, den = 0;
  for (int i = 0; i < n; ++i) {
    const real d = gJ(i) - gE[static_cast<size_t>(i)];
    num += d * d;
    den += gE[static_cast<size_t>(i)] * gE[static_cast<size_t>(i)];
  }
  GAUDI_EXPECT(std::sqrt(num) / std::max(std::sqrt(den), real(1e-15)) <
               real(1e-8));
}

GAUDI_TEST(lie_tp_bh_eps_zero_matches_dense) {
  using namespace albers;
  using namespace lie_lift_flow_detail;
  const int n = 10;
  std::vector<vec3> x, N;
  std::vector<real> ell;
  two_near_circles(n, real(0.3), x, N, ell);
  const real twopi = real(2) * real(M_PI);
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    x[static_cast<size_t>(i)][2] += real(0.1) * std::sin(real(2) * th);
  }
  const auto k = lie_tp_best_fit_k(x, n, real(4), 1);
  const auto dense =
      lie_tp_energy(x, k, n, real(4), 1, real(1), real(0.2));
  const auto bh0 =
      lie_tp_energy_bh(x, k, n, real(4), 1, real(1), real(0.2), real(0));
  GAUDI_EXPECT(std::abs(dense.E - bh0.E) / std::max(dense.E, real(1e-15)) <
               real(1e-14));
  const auto bh =
      lie_tp_energy_bh(x, k, n, real(4), 1, real(1), real(0), real(0.5));
  const auto dense0 =
      lie_tp_energy(x, k, n, real(4), 1, real(1), real(0));
  // Coarse monopole: ballpark only (sympy ~0.15; AABB opening can be worse).
  const real rel =
      std::abs(bh.E - dense0.E) / std::max(dense0.E, real(1e-15));
  GAUDI_EXPECT(std::isfinite(bh.E));
  GAUDI_EXPECT(bh.E > real(0));
  GAUDI_EXPECT(rel < real(0.75));
}

GAUDI_TEST(lie_tp_residual_matches_energy) {
  using namespace albers;
  using namespace lie_lift_flow_detail;
  const int n = 8;
  std::vector<vec3> x, N;
  std::vector<real> ell;
  two_near_circles(n, real(0.35), x, N, ell);
  const real twopi = real(2) * real(M_PI);
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    x[static_cast<size_t>(i)][2] += real(0.1) * std::sin(real(2) * th);
  }
  const auto k = lie_tp_best_fit_k(x, n, real(4), 1);
  for (real lam : {real(0), real(0.25)}) {
    const real E = lie_tp_energy(x, k, n, real(4), 1, real(1), lam).E;
    const auto r = lie_tp_stack_residuals(x, k, n, real(4), 1, real(1), lam);
    real Er = 0;
    for (real ri : r)
      Er += ri * ri;
    const real rel = std::abs(E - Er) / std::max(E, real(1e-15));
    GAUDI_EXPECT(rel < real(1e-10));
  }
}

GAUDI_TEST(lie_tp_lm_circle_fixed) {
  using namespace albers;
  const int n = 16;
  const real twopi = real(2) * real(M_PI);
  std::vector<vec3> x(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    x[static_cast<size_t>(i)] = vec3(std::cos(th), std::sin(th), 0);
  }
  std::vector<real> k(static_cast<size_t>(n), real(1));
  const std::vector<vec3> x0 = x;
  const std::vector<real> k0 = k;
  const auto info =
      lie_tp_lm_step(x, k, 0, real(4), real(1), real(1), real(1e-2));
  GAUDI_EXPECT(info.E0 < real(1e-8));
  GAUDI_EXPECT(info.E1 <= info.E0 + real(1e-12));
  real dx = 0, dk = 0;
  for (int i = 0; i < n; ++i) {
    dx += (x[static_cast<size_t>(i)] - x0[static_cast<size_t>(i)]).squaredNorm();
    dk += std::abs(k[static_cast<size_t>(i)] - k0[static_cast<size_t>(i)]);
  }
  GAUDI_EXPECT(std::sqrt(dx) < real(1e-5));
  GAUDI_EXPECT(dk < real(1e-5));
}

GAUDI_TEST(lie_tp_lm_opens_gap) {
  using namespace albers;
  using namespace lie_lift_flow_detail;
  const int n = 10;
  std::vector<vec3> x, N;
  std::vector<real> ell;
  two_near_circles(n, real(0.3), x, N, ell);
  const real twopi = real(2) * real(M_PI);
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    x[static_cast<size_t>(i)][2] += real(0.12) * std::sin(real(2) * th);
  }
  auto k = lie_tp_best_fit_k(x, n, real(4), 1);
  const real E0 = lie_tp_energy(x, k, n, real(4), 1, real(1), real(0)).E;
  real g0 = 1e9;
  for (int i = 0; i < n; ++i)
    for (int j = n; j < 2 * n; ++j)
      g0 = std::min(g0, (x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)])
                            .norm());
  int accepts = 0;
  for (int s = 0; s < 6; ++s) {
    const auto info = lie_tp_lm_step(x, k, n, real(4), real(1), real(0),
                                     real(5e-2), real(0.2), real(5), 1);
    if (info.accepted)
      ++accepts;
  }
  const real E1 = lie_tp_energy(x, k, n, real(4), 1, real(1), real(0)).E;
  real g1 = 1e9;
  for (int i = 0; i < n; ++i)
    for (int j = n; j < 2 * n; ++j)
      g1 = std::min(g1, (x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)])
                            .norm());
  GAUDI_EXPECT(E1 < E0);
  GAUDI_EXPECT(g1 > g0);
  GAUDI_EXPECT(accepts >= 1);
}

/// Single-component coverage the two-circle suite never had: free ellipse → circle.
GAUDI_TEST(lie_tp_lm_circularizes_ellipse) {
  using namespace albers;
  const int n = 20;
  const real twopi = real(2) * real(M_PI);
  std::vector<vec3> x(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    x[static_cast<size_t>(i)] = vec3(real(2) * std::cos(th),
                                      real(0.5) * std::sin(th), 0);
  }
  auto k = lie_tp_best_fit_k(x, 0, real(4), 1);
  auto rad_dev = [&]() {
    vec3 c = vec3::Zero();
    for (const auto &p : x)
      c += p;
    c /= real(n);
    real rmean = 0;
    for (const auto &p : x)
      rmean += (p - c).norm();
    rmean /= real(n);
    real s = 0;
    for (const auto &p : x) {
      const real d = (p - c).norm() - rmean;
      s += d * d;
    }
    return std::sqrt(s / real(n)) / std::max(rmean, real(1e-12));
  };
  const real d0 = rad_dev();
  GAUDI_EXPECT(d0 > real(0.2));
  for (int s = 0; s < 25; ++s)
    lie_tp_lm_step(x, k, 0, real(4), real(1), real(0), real(5e-2), real(0.1),
                   real(8), 1);
  GAUDI_EXPECT(rad_dev() < real(1e-3));
}

/// Coincident non-adjacent samples must not be a false energy well (pair drop).
GAUDI_TEST(lie_tp_coalesce_is_not_a_well) {
  using namespace albers;
  const int n = 8;
  const real twopi = real(2) * real(M_PI);
  std::vector<vec3> x(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    x[static_cast<size_t>(i)] = vec3(std::cos(th), std::sin(th), 0);
  }
  auto k = lie_tp_best_fit_k(x, 0, real(4), 1);
  const real E_circle = lie_tp_energy(x, k, 0, real(4), 1, real(1), real(0)).E;
  x[4] = x[0]; // coalesce opposite sample onto sample 0
  k = lie_tp_best_fit_k(x, 0, real(4), 1);
  const real E_coalesce =
      lie_tp_energy(x, k, 0, real(4), 1, real(1), real(0)).E;
  GAUDI_EXPECT(E_circle < real(1e-6));
  GAUDI_EXPECT(E_coalesce > real(1e6));
}

namespace lie_lift_demo_detail {
inline real max_turn_closed(const std::vector<vec3> &x) {
  const int n = static_cast<int>(x.size());
  real worst = 0;
  for (int i = 0; i < n; ++i) {
    vec3 e0 = x[static_cast<size_t>(i)] -
              x[static_cast<size_t>((i + n - 1) % n)];
    vec3 e1 = x[static_cast<size_t>((i + 1) % n)] -
              x[static_cast<size_t>(i)];
    const real a = e0.norm(), b = e1.norm();
    if (a < real(1e-12) || b < real(1e-12)) {
      worst = std::max(worst, real(3.14));
      continue;
    }
    e0 /= a;
    e1 /= b;
    worst = std::max(
        worst, std::acos(std::clamp(e0.dot(e1), real(-1), real(1))));
  }
  return worst;
}

inline real edge_ratio_closed(const std::vector<vec3> &x) {
  const int n = static_cast<int>(x.size());
  real mn = 1e9, mx = 0;
  for (int i = 0; i < n; ++i) {
    const real L =
        (x[static_cast<size_t>((i + 1) % n)] - x[static_cast<size_t>(i)])
            .norm();
    mn = std::min(mn, L);
    mx = std::max(mx, L);
  }
  return mx / std::max(mn, real(1e-12));
}
} // namespace lie_lift_demo_detail

/// Catalog Möbius seed must clear a tube-scale gap (else 1/r² explodes at t=0).
GAUDI_TEST(mobius_catalog_seed_has_clearance) {
  using namespace duchamp;
  auto cfg = k_lie_contact_lift_mobius_catalog;
  cfg.log_every = 0;
  auto demo = lie_contact_lift_demo::create(cfg);
  const auto &x = demo->x();
  const int n = static_cast<int>(x.size());
  const real want_gap = real(4) * cfg.rod_radius;
  real gmin = 1e9;
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      if (std::min(j - i, n - (j - i)) <= cfg.skip_adjacent)
        continue;
      gmin = std::min(
          gmin, (x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)]).norm());
    }
  }
  GAUDI_EXPECT(gmin >= want_gap * real(0.95));
  GAUDI_EXPECT(gmin > real(3) * cfg.rod_radius);
  const real Eks =
      albers::mobius_energy(x, albers::mobius_kind::ks, 0, cfg.skip_adjacent);
  GAUDI_EXPECT(std::isfinite(Eks));
  GAUDI_EXPECT(Eks < real(800));
}

GAUDI_TEST(mobius_ks_cosine_bh_matches_dense_split) {
  using namespace albers;
  using namespace lie_lift_flow_detail;
  const int n = 10;
  std::vector<vec3> x, N;
  std::vector<real> ell;
  two_near_circles(n, real(0.35), x, N, ell);
  const real Eks = mobius_knot_energy(x, n, 1);
  const real Eks_bh =
      mobius_energy(x, mobius_kind::ks, n, 1, real(0));
  GAUDI_EXPECT(std::abs(Eks - Eks_bh) / std::max(Eks, real(1e-15)) <
               real(1e-12));
  // Split identity: chord − arc = KS (dense).
  const real split = mobius_chord_energy_dense(x, n, 1) -
                     mobius_arc_energy_dense(x, n, 1);
  GAUDI_EXPECT(std::abs(split - Eks) / std::max(Eks, real(1e-15)) <
               real(1e-10));
  const real Ecos = mobius_cosine_energy(x, n, 1);
  const real cos_split = mobius_chord_energy_dense(x, n, 1) -
                         mobius_cosine_corr_dense(x, n, 1);
  GAUDI_EXPECT(std::abs(cos_split - Ecos) / std::max(Ecos, real(1e-15)) <
               real(1e-10));
  // BH error is on the chord; KS = chord−arc can be much smaller, so compare
  // chord multipole — not relative residual on the cancelled KS value.
  const real Ech = mobius_chord_energy_dense(x, n, 1);
  const real Ech_bh = mobius_chord_energy_bh(x, n, 1, real(0.5));
  GAUDI_EXPECT(std::isfinite(Ech_bh));
  GAUDI_EXPECT(std::abs(Ech_bh - Ech) / std::max(Ech, real(1e-15)) <
               real(0.75));
  // Cosine BH walks (1−cosφ)/r² on the tree — no dense O(N²) corr.
  const real Ecos_bh0 = mobius_cosine_energy_bh(x, n, 1, real(0));
  GAUDI_EXPECT(std::abs(Ecos_bh0 - Ecos) / std::max(Ecos, real(1e-15)) <
               real(1e-12));
  const real Ecos_bh = mobius_cosine_energy_bh(x, n, 1, real(0.5));
  GAUDI_EXPECT(std::isfinite(Ecos_bh));
  GAUDI_EXPECT(std::abs(Ecos_bh - Ecos) / std::max(Ecos, real(1e-15)) <
               real(0.75));
  // Equal-arc KS production path ≡ chord BH.
  const real Eks_tree =
      mobius_energy(x, mobius_kind::ks, n, 1, real(0.5));
  GAUDI_EXPECT(std::isfinite(Eks_tree));
  GAUDI_EXPECT(std::abs(Eks_tree - Ech_bh) / std::max(Ech_bh, real(1e-15)) <
               real(1e-12));
}

/// Catalog braid charts are polygonal; after fairing the seed must be smooth.
GAUDI_TEST(lie_lift_catalog_seed_is_smooth) {
  using namespace duchamp;
  using namespace lie_lift_demo_detail;
  auto cfg = k_lie_contact_lift_joint_catalog;
  cfg.n_per = 32;
  cfg.log_every = 0;
  auto demo = lie_contact_lift_demo::create(cfg);
  // Raw braid charts sit near π; fairing should cut that substantially.
  GAUDI_EXPECT(max_turn_closed(demo->x()) < real(2.0));
  GAUDI_EXPECT(edge_ratio_closed(demo->x()) < real(2.5));
}

/// Joint-LS on a faired catalog knot: every sample moves, edges stay uniform.
GAUDI_TEST(lie_lift_catalog_all_points_move_and_stay_uniform) {
  using namespace duchamp;
  using namespace lie_lift_demo_detail;
  auto cfg = k_lie_contact_lift_joint_catalog;
  cfg.n_per = 24;
  cfg.log_every = 0;
  auto demo = lie_contact_lift_demo::create(cfg);
  const auto x0 = demo->x();
  const int n = static_cast<int>(x0.size());
  for (int f = 0; f < 4; ++f)
    demo->step(f);
  const auto &x1 = demo->x();
  vec3 c0 = vec3::Zero(), c1 = vec3::Zero();
  for (const auto &p : x0)
    c0 += p;
  c0 /= real(n);
  for (const auto &p : x1)
    c1 += p;
  c1 /= real(n);
  int moved = 0;
  for (int i = 0; i < n; ++i) {
    const real d =
        ((x1[static_cast<size_t>(i)] - c1) - (x0[static_cast<size_t>(i)] - c0))
            .norm();
    if (d > real(1e-6))
      ++moved;
  }
  GAUDI_EXPECT(moved == n);
  GAUDI_EXPECT(edge_ratio_closed(x1) < real(3));
  // Self-gap must not collapse under β=4 (the coalesce false-well).
  real gmin = 1e9;
  for (int i = 0; i < n; ++i)
    for (int j = i + cfg.skip_adjacent + 1; j < n; ++j) {
      if (std::min(j - i, n - (j - i)) <= cfg.skip_adjacent)
        continue;
      gmin = std::min(
          gmin, (x1[static_cast<size_t>(i)] - x1[static_cast<size_t>(j)])
                    .norm());
    }
  GAUDI_EXPECT(gmin > real(1e-3));
}

/// Douglas H^{1/2} Möbius flow circularizes a free ellipse.
GAUDI_TEST(mobius_douglas_circularizes_ellipse) {
  using namespace albers;
  const int n = 24;
  const real twopi = real(2) * real(M_PI);
  std::vector<vec3> x(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    x[static_cast<size_t>(i)] =
        vec3(real(2) * std::cos(th), real(0.55) * std::sin(th), 0);
  }
  auto rad_dev = [&]() {
    vec3 c = vec3::Zero();
    for (const auto &p : x)
      c += p;
    c /= real(n);
    real rmean = 0;
    for (const auto &p : x)
      rmean += (p - c).norm();
    rmean /= real(n);
    real s = 0;
    for (const auto &p : x) {
      const real d = (p - c).norm() - rmean;
      s += d * d;
    }
    return std::sqrt(s / real(n)) / std::max(rmean, real(1e-12));
  };
  const real d0 = rad_dev();
  GAUDI_EXPECT(d0 > real(0.15));
  const real E0 = mobius_knot_energy(x, 0, 1);
  int accepts = 0;
  for (int s = 0; s < 80; ++s) {
    const auto info = mobius_flow_step(x, 0, real(5e-2), 1);
    if (info.accepted)
      ++accepts;
  }
  const real d1 = rad_dev();
  GAUDI_EXPECT(accepts >= 10);
  GAUDI_EXPECT(mobius_knot_energy(x, 0, 1) < E0);
  // Oracle motion: clear circularization progress (full land is slow under
  // dense Douglas without a length pin).
  GAUDI_EXPECT(d1 < real(0.65) * d0);
}

/// Douglas Möbius opens a near-circle gap without edge collapse.
GAUDI_TEST(mobius_douglas_opens_gap_uniform) {
  using namespace albers;
  using namespace lie_lift_demo_detail;
  const int n = 12;
  const real gap0 = 0.28;
  std::vector<vec3> x(static_cast<size_t>(2 * n));
  const real twopi = real(2) * real(M_PI);
  for (int c = 0; c < 2; ++c) {
    const real cx = c == 0 ? real(0) : real(2) + gap0;
    for (int i = 0; i < n; ++i) {
      const real th = twopi * real(i) / real(n);
      x[static_cast<size_t>(c * n + i)] =
          vec3(cx + std::cos(th), std::sin(th),
               real(0.08) * std::sin(real(2) * th + real(c)));
    }
  }
  auto gap = [&]() {
    real d = 1e9;
    for (int i = 0; i < n; ++i)
      for (int j = n; j < 2 * n; ++j)
        d = std::min(d, (x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)])
                            .norm());
    return d;
  };
  const real g0 = gap();
  const real E0 = mobius_knot_energy(x, n, 1);
  for (int s = 0; s < 20; ++s)
    mobius_flow_step(x, n, real(1.5e-2), 1);
  GAUDI_EXPECT(mobius_knot_energy(x, n, 1) < E0);
  GAUDI_EXPECT(gap() > g0);
  GAUDI_EXPECT(edge_ratio_closed(std::vector<vec3>(x.begin(), x.begin() + n)) <
               real(3));
}

/// Vermeer Möbius catalog: energy drops, edges stay uniform, no coalesce.
GAUDI_TEST(mobius_catalog_lowers_energy_and_stays_uniform) {
  using namespace duchamp;
  using namespace lie_lift_demo_detail;
  auto cfg = k_lie_contact_lift_mobius_catalog;
  cfg.n_per = 24;
  cfg.log_every = 0;
  cfg.fair_iters = 80;
  auto demo = lie_contact_lift_demo::create(cfg);
  const auto x0 = demo->x();
  const int n = static_cast<int>(x0.size());
  const real E0 =
      albers::mobius_energy(x0, cfg.mobius_reg, 0, cfg.skip_adjacent);
  for (int f = 0; f < 8; ++f)
    demo->step(f);
  const auto &x1 = demo->x();
  const real E1 =
      albers::mobius_energy(x1, cfg.mobius_reg, 0, cfg.skip_adjacent);
  GAUDI_EXPECT(E1 < E0);
  GAUDI_EXPECT(edge_ratio_closed(x1) < real(3.5));
  real gmin = 1e9;
  for (int i = 0; i < n; ++i)
    for (int j = i + cfg.skip_adjacent + 1; j < n; ++j) {
      if (std::min(j - i, n - (j - i)) <= cfg.skip_adjacent)
        continue;
      gmin = std::min(
          gmin, (x1[static_cast<size_t>(i)] - x1[static_cast<size_t>(j)])
                    .norm());
    }
  GAUDI_EXPECT(gmin > real(1e-3));
}

GAUDI_TEST(mobius_cosine_circle_near_zero_and_rises) {
  using namespace albers;
  const int n = 20;
  const real twopi = real(2) * real(M_PI);
  std::vector<vec3> circle(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const real th = twopi * real(i) / real(n);
    circle[static_cast<size_t>(i)] = vec3(std::cos(th), std::sin(th), 0);
  }
  GAUDI_EXPECT(mobius_cosine_energy(circle, 0, 1) < real(1e-4));

  auto make = [&](real gap) {
    std::vector<vec3> x(static_cast<size_t>(2 * n));
    for (int c = 0; c < 2; ++c) {
      const real cx = c == 0 ? real(0) : real(2) + gap;
      for (int i = 0; i < n; ++i) {
        const real th = twopi * real(i) / real(n);
        x[static_cast<size_t>(c * n + i)] =
            vec3(cx + std::cos(th), std::sin(th), 0);
      }
    }
    return x;
  };
  GAUDI_EXPECT(mobius_cosine_energy(make(1.0), n, 1) <
               mobius_cosine_energy(make(0.2), n, 1));
}

GAUDI_TEST(mobius_chord_bh_eps_zero_matches_dense) {
  using namespace albers;
  using namespace lie_lift_flow_detail;
  const int n = 10;
  std::vector<vec3> x, N;
  std::vector<real> ell;
  two_near_circles(n, real(0.35), x, N, ell);
  const real dense = mobius_chord_energy_dense(x, n, 1);
  const real bh0 = mobius_chord_energy_bh(x, n, 1, real(0));
  GAUDI_EXPECT(std::abs(dense - bh0) / std::max(dense, real(1e-15)) <
               real(1e-14));
  const real bh = mobius_chord_energy_bh(x, n, 1, real(0.5));
  GAUDI_EXPECT(std::isfinite(bh));
  GAUDI_EXPECT(bh > real(0));
  const real rel = std::abs(bh - dense) / std::max(dense, real(1e-15));
  GAUDI_EXPECT(rel < real(0.75));
}

GAUDI_TEST(mobius_cosine_and_chord_flows_open_gap) {
  using namespace albers;
  const int n = 10;
  const real gap0 = 0.28;
  const real twopi = real(2) * real(M_PI);
  auto make = [&]() {
    std::vector<vec3> x(static_cast<size_t>(2 * n));
    for (int c = 0; c < 2; ++c) {
      const real cx = c == 0 ? real(0) : real(2) + gap0;
      for (int i = 0; i < n; ++i) {
        const real th = twopi * real(i) / real(n);
        x[static_cast<size_t>(c * n + i)] =
            vec3(cx + std::cos(th), std::sin(th),
                 real(0.06) * std::sin(th + real(c)));
      }
    }
    return x;
  };
  auto gap = [&](const std::vector<vec3> &x) {
    real d = 1e9;
    for (int i = 0; i < n; ++i)
      for (int j = n; j < 2 * n; ++j)
        d = std::min(d, (x[static_cast<size_t>(i)] - x[static_cast<size_t>(j)])
                            .norm());
    return d;
  };
  for (mobius_kind kind : {mobius_kind::cosine, mobius_kind::chord}) {
    auto x = make();
    const real g0 = gap(x);
    const real E0 = mobius_energy(x, kind, n, 1, real(0));
    for (int s = 0; s < 16; ++s)
      mobius_flow_step(x, n, real(1.2e-2), 1, 8, kind, real(0));
    GAUDI_EXPECT(mobius_energy(x, kind, n, 1, real(0)) < E0);
    GAUDI_EXPECT(gap(x) > g0);
  }
}

GAUDI_TEST(conformal_seifert_invariants_and_fd) {
  using namespace albers;
  const real twopi = real(2) * real(M_PI);

  // 1) Exact zero of K_T and K_n on regular 32-gon (eps=0).
  const int nc = 32;
  std::vector<vec3> xc(static_cast<size_t>(nc));
  std::vector<vec3> nc_flat(static_cast<size_t>(nc), vec3(0, 0, 1));
  for (int i = 0; i < nc; ++i) {
    const real th = twopi * real(i) / real(nc);
    xc[static_cast<size_t>(i)] = vec3(std::cos(th), std::sin(th), real(0));
  }
  const conformal_seifert_config cfg_zero{
      .solver = conformal_seifert_solver_mode::coupled,
      .frame_mode = conformal_seifert_frame_mode::carried,
      .lam_n = real(1.0),
      .w_tp = real(0.0),
      .p_tp = real(2.0),
      .w_len = real(10.0),
      .eps = real(0.0),
      .core_a = real(0.08),
      .skip_adjacent = 1,
      .bh_eps = real(0.0),
      .use_curvature = true,
      .b_floor = real(1e-3),
      .kappa_max = real(5.0),
      .mu = real(1.0),
      .alpha = real(20.0),
      .beta = real(8.0),
      .alpha_n = real(12.0),
      .normal_scale = real(0.35),
      .dipole_dt = real(0.15),
      .seifert_align = real(0.05),
      .max_move_frac = real(0.15),
      .dmin_floor = real(0.04),
      .max_step_abs = real(0.12),
      .scale_pin = true,
      .max_backtracks = 14,
  };
  const auto ev_c = conformal_seifert_energy_and_grad(xc, nc_flat, cfg_zero, 0, false);
  GAUDI_EXPECT(std::abs(ev_c.E_T) < real(1e-12));
  GAUDI_EXPECT(std::abs(ev_c.E_n) < real(1e-12));
  GAUDI_EXPECT(std::abs(ev_c.E_len) < real(1e-12));

  // 2) Analytic grad_x, grad_n, and Biot-Savart ∇B vs FD on (2,3) trefoil.
  const int nt = 18;
  std::vector<vec3> xt(static_cast<size_t>(nt));
  for (int i = 0; i < nt; ++i) {
    const real t = twopi * real(i) / real(nt);
    const real R = real(1) + real(0.35) * std::cos(real(3) * t);
    xt[static_cast<size_t>(i)] =
        vec3(R * std::cos(real(2) * t), R * std::sin(real(2) * t),
             real(0.35) * std::sin(real(3) * t));
  }
  const auto n_edge = conformal_seifert_init_edge_normals_bishop(xt, 0);
  const conformal_seifert_config cfg_fd{
      .solver = conformal_seifert_solver_mode::coupled,
      .frame_mode = conformal_seifert_frame_mode::carried,
      .lam_n = real(0.7),
      .w_tp = real(0.4),
      .p_tp = real(3.5),
      .w_len = real(10.0),
      .eps = real(0.05),
      .core_a = real(0.08),
      .skip_adjacent = 1,
      .bh_eps = real(0.0),
      .use_curvature = true,
      .b_floor = real(1e-3),
      .kappa_max = real(5.0),
      .mu = real(1.3),
      .alpha = real(7.0),
      .beta = real(2.5),
      .alpha_n = real(12.0),
      .normal_scale = real(0.35),
      .dipole_dt = real(0.15),
      .seifert_align = real(0.05),
      .max_move_frac = real(0.15),
      .dmin_floor = real(0.04),
      .max_step_abs = real(0.12),
      .scale_pin = true,
      .max_backtracks = 14,
  };
  const auto ev_t = conformal_seifert_energy_and_grad(xt, n_edge, cfg_fd, 0, true);
  const real h = real(1e-6);
  real err_gx = 0, norm_gx = 0, err_gn = 0, norm_gn = 0;
  for (int i = 0; i < nt; ++i) {
    for (int c = 0; c < 3; ++c) {
      auto xp = xt, xm = xt;
      xp[static_cast<size_t>(i)][c] += h;
      xm[static_cast<size_t>(i)][c] -= h;
      const real ep = conformal_seifert_energy_and_grad(xp, n_edge, cfg_fd, 0, false).E;
      const real em = conformal_seifert_energy_and_grad(xm, n_edge, cfg_fd, 0, false).E;
      const real fd = (ep - em) / (real(2) * h);
      const real an = ev_t.grad_x[static_cast<size_t>(i)][c];
      err_gx += (an - fd) * (an - fd);
      norm_gx += fd * fd;

      auto np = n_edge, nm = n_edge;
      np[static_cast<size_t>(i)][c] += h;
      nm[static_cast<size_t>(i)][c] -= h;
      const real epn = conformal_seifert_energy_and_grad(xt, np, cfg_fd, 0, false).E;
      const real emn = conformal_seifert_energy_and_grad(xt, nm, cfg_fd, 0, false).E;
      const real fdn = (epn - emn) / (real(2) * h);
      const real ann = ev_t.grad_n[static_cast<size_t>(i)][c];
      err_gn += (ann - fdn) * (ann - fdn);
      norm_gn += fdn * fdn;
    }
  }
  GAUDI_EXPECT(std::sqrt(err_gx / norm_gx) < real(1e-6));
  GAUDI_EXPECT(std::sqrt(err_gn / norm_gn) < real(1e-6));

  // Biot-Savart ∇B vs FD + exact div B == 0
  std::vector<vec3> q = {vec3(0.35, -0.2, 0.55), vec3(-0.4, 0.6, -0.3)};
  std::vector<vec3> Bq;
  std::vector<mat3> Jq;
  conformal_seifert_biot_savart_and_jacobian(q, xt, cfg_fd.core_a, 0, false, real(0), Bq, Jq);
  real err_J = 0, norm_J = 0;
  for (size_t qi = 0; qi < q.size(); ++qi) {
    GAUDI_EXPECT(std::abs(Jq[qi].trace()) < real(1e-13));
    for (int col = 0; col < 3; ++col) {
      auto qp = q, qm = q;
      qp[qi][col] += h;
      qm[qi][col] -= h;
      std::vector<vec3> Bp, Bm;
      std::vector<mat3> Jp, Jm;
      conformal_seifert_biot_savart_and_jacobian(qp, xt, cfg_fd.core_a, 0, false, real(0), Bp, Jp);
      conformal_seifert_biot_savart_and_jacobian(qm, xt, cfg_fd.core_a, 0, false, real(0), Bm, Jm);
      const vec3 fd_col = (Bp[qi] - Bm[qi]) / (real(2) * h);
      err_J += (Jq[qi].col(col) - fd_col).squaredNorm();
      norm_J += fd_col.squaredNorm();
    }
  }
  GAUDI_EXPECT(std::sqrt(err_J / norm_J) < real(1e-6));

  // 3) O(N) cyclic 2x2-block pentadiagonal & cyclic tridiagonal vs dense LDLT.
  const auto mf = build_conformal_seifert_manifolds(xt, cfg_fd, 0);
  std::mt19937 rng(42);
  std::normal_distribution<real> nd(real(0), real(1));
  std::vector<vec3> F(static_cast<size_t>(nt));
  std::vector<real> fn(static_cast<size_t>(nt));
  for (int i = 0; i < nt; ++i) {
    F[static_cast<size_t>(i)] = vec3(nd(rng), nd(rng), nd(rng));
    fn[static_cast<size_t>(i)] = nd(rng);
  }
  // 5a) O(N) cyclic 2x2-block pentadiagonal & scalar tridiagonal vs dense (index mode).
  conformal_seifert_config cfg_idx = cfg_fd;
  cfg_idx.arc_length_metric = false;
  const auto xi_fast = solve_immersed_manifold_step(mf, F, cfg_idx, 0);
  matX Ad = matX::Zero(2 * nt, 2 * nt);
  vecX bd(2 * nt);
  for (int i = 0; i < nt; ++i) {
    const int i1 = (i + 1) % nt;
    const int i2 = (i + 2) % nt;
    const size_t si = static_cast<size_t>(i);
    const size_t s1 = static_cast<size_t>(i1);
    const size_t s2 = static_cast<size_t>(i2);
    Eigen::Matrix<real, 3, 2> E0, E1, E2;
    E0.col(0) = mf.T[si]; E0.col(1) = mf.b[si];
    E1.col(0) = mf.T[s1]; E1.col(1) = mf.b[s1];
    E2.col(0) = mf.T[s2]; E2.col(1) = mf.b[s2];
    const mat2 M1 = E0.transpose() * E1;
    const mat2 M2 = E0.transpose() * E2;
    Ad.block<2, 2>(2 * i, 2 * i) +=
        (cfg_fd.mu + real(2) * cfg_fd.alpha + real(6) * cfg_fd.beta) * mat2::Identity() +
        cfg_idx.shape_stiffness_w * (mf.S[si].transpose() * mf.S[si]);
    Ad.block<2, 2>(2 * i, 2 * i1) += -(cfg_fd.alpha + real(4) * cfg_fd.beta) * M1;
    Ad.block<2, 2>(2 * i1, 2 * i) += -(cfg_fd.alpha + real(4) * cfg_fd.beta) * M1.transpose();
    Ad.block<2, 2>(2 * i, 2 * i2) += cfg_fd.beta * M2;
    Ad.block<2, 2>(2 * i2, 2 * i) += cfg_fd.beta * M2.transpose();
    bd.segment<2>(2 * i) = vec2(mf.T[si].dot(F[si]), mf.b[si].dot(F[si]));
  }
  const vecX xi_dense = Ad.ldlt().solve(bd);
  real blk_err = 0, blk_norm = 0;
  for (int i = 0; i < nt; ++i) {
    blk_err += (xi_fast[static_cast<size_t>(i)] - xi_dense.segment<2>(2 * i)).squaredNorm();
    blk_norm += xi_dense.segment<2>(2 * i).squaredNorm();
  }
  GAUDI_EXPECT(std::sqrt(blk_err / blk_norm) < real(1e-13));

  const auto wn_fast = solve_cyclic_scalar_tridiagonal(
      cfg_idx.mu, cfg_idx.alpha_n, fn, 0, nullptr, false);
  matX As = matX::Zero(nt, nt);
  vecX bs(nt);
  for (int i = 0; i < nt; ++i) {
    const int i1 = (i + 1) % nt;
    As(i, i) += cfg_fd.mu + real(2) * cfg_fd.alpha_n;
    As(i, i1) -= cfg_fd.alpha_n;
    As(i1, i) -= cfg_fd.alpha_n;
    bs[i] = fn[static_cast<size_t>(i)];
  }
  const vecX wn_dense = As.ldlt().solve(bs);
  real sc_err = 0, sc_norm = 0;
  for (int i = 0; i < nt; ++i) {
    const real d = wn_fast[static_cast<size_t>(i)] - wn_dense[i];
    sc_err += d * d;
    sc_norm += wn_dense[i] * wn_dense[i];
  }
  GAUDI_EXPECT(std::sqrt(sc_err / sc_norm) < real(1e-13));

  // 4) Geodesic Darboux + Dupin shape operator in the 2x2 strip solver (shape_stiffness_w > 0)
  {
    conformal_seifert_config cfg_d2 = cfg_fd;
    cfg_d2.fit_darboux_dupin = true;
    cfg_d2.shape_stiffness_w = real(0.25);
    const auto mf_d2 = build_conformal_seifert_manifolds(xt, cfg_d2, 0);
    real max_tg = 0;
    for (const mat2 &Si : mf_d2.S)
      max_tg = std::max(max_tg, std::abs(Si(0, 1)));
    GAUDI_EXPECT(max_tg > real(0.05)); // off-diagonal geodesic torsion active in 2x2 S
    const auto xi_d2 = solve_immersed_manifold_step(mf_d2, F, cfg_d2, 0);
    real dot_pos = 0;
    for (int i = 0; i < nt; ++i) {
      const size_t si = static_cast<size_t>(i);
      const vec3 v = xi_d2[si][0] * mf_d2.T[si] + xi_d2[si][1] * mf_d2.b[si];
      dot_pos += v.dot(F[si]);
    }
    GAUDI_EXPECT(dot_pos > real(0));

    std::vector<vec3> xt_step = xt;
    auto nt_step = n_edge;
    std::vector<vec3> prev_s;
    const real E_b = conformal_seifert_energy_and_grad(xt_step, nt_step, cfg_d2, 0, false).E;
    const auto sres = conformal_seifert_step(xt_step, nt_step, prev_s, real(1), cfg_d2, 0);
    const real E_a = conformal_seifert_energy_and_grad(xt_step, nt_step, cfg_d2, 0, false).E;
    GAUDI_EXPECT(sres.accepted && E_a < E_b);
  }
}

GAUDI_TEST(conformal_seifert_bh_matches_dense) {
  using namespace albers;
  const real twopi = real(2) * real(M_PI);
  const int n = 48;
  std::vector<vec3> xt(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const real t = twopi * real(i) / real(n);
    const real R = real(1) + real(0.35) * std::cos(real(3) * t);
    xt[static_cast<size_t>(i)] =
        vec3(R * std::cos(real(2) * t), R * std::sin(real(2) * t),
             real(0.35) * std::sin(real(3) * t));
  }
  const auto n_edge = conformal_seifert_init_edge_normals_bishop(xt, 0);
  conformal_seifert_config cfg{
      .solver = conformal_seifert_solver_mode::coupled,
      .frame_mode = conformal_seifert_frame_mode::carried,
      .lam_n = real(0.25),
      .w_tp = real(1.5),
      .p_tp = real(3.5),
      .w_len = real(25.0),
      .eps = real(1e-3),
      .core_a = real(0.08),
      .skip_adjacent = 1,
      .bh_eps = real(0.0),
      .use_curvature = true,
      .b_floor = real(1e-3),
      .kappa_max = real(5.0),
      .mu = real(1.0),
      .alpha = real(20.0),
      .beta = real(8.0),
      .alpha_n = real(12.0),
      .normal_scale = real(0.35),
      .dipole_dt = real(0.15),
      .seifert_align = real(0.05),
      .max_move_frac = real(0.15),
      .dmin_floor = real(0.04),
      .max_step_abs = real(0.12),
      .scale_pin = true,
      .max_backtracks = 14,
  };
  const auto dense = conformal_seifert_energy_and_grad(xt, n_edge, cfg, 0, true);

  // Leaf-only BH walk (tiny bh_eps) must match exact dense oracle to machine precision.
  cfg.bh_eps = real(1e-9);
  const auto bh_leaf = conformal_seifert_energy_and_grad(xt, n_edge, cfg, 0, true);
  GAUDI_EXPECT(std::abs(bh_leaf.E - dense.E) / dense.E < real(1e-12));
  real gx_err = 0, gx_norm = 0, gn_err = 0, gn_norm = 0;
  for (size_t i = 0; i < xt.size(); ++i) {
    gx_err += (bh_leaf.grad_x[i] - dense.grad_x[i]).squaredNorm();
    gx_norm += dense.grad_x[i].squaredNorm();
    gn_err += (bh_leaf.grad_n[i] - dense.grad_n[i]).squaredNorm();
    gn_norm += dense.grad_n[i].squaredNorm();
  }
  GAUDI_EXPECT(std::sqrt(gx_err / gx_norm) < real(1e-12));
  GAUDI_EXPECT(std::sqrt(gn_err / gn_norm) < real(1e-12));

  // Production BH (bh_eps = 0.25) approximates dense E and grad accurately.
  cfg.bh_eps = real(0.25);
  const auto bh_fast = conformal_seifert_energy_and_grad(xt, n_edge, cfg, 0, true);
  GAUDI_EXPECT(std::abs(bh_fast.E - dense.E) / dense.E < real(0.06));
  real gxf_err = 0;
  for (size_t i = 0; i < xt.size(); ++i)
    gxf_err += (bh_fast.grad_x[i] - dense.grad_x[i]).squaredNorm();
  GAUDI_EXPECT(std::sqrt(gxf_err / gx_norm) < real(0.08));
}

GAUDI_TEST(conformal_seifert_flow_circularizes_and_holds_trefoil) {
  using namespace albers;
  const real twopi = real(2) * real(M_PI);
  const conformal_seifert_config cfg{
      .solver = conformal_seifert_solver_mode::coupled,
      .frame_mode = conformal_seifert_frame_mode::carried,
      .lam_n = real(0.25),
      .w_tp = real(1.5),
      .p_tp = real(3.5),
      .w_len = real(25.0),
      .eps = real(1e-3),
      .core_a = real(0.08),
      .skip_adjacent = 1,
      .bh_eps = real(0.25),
      .use_curvature = true,
      .b_floor = real(1e-3),
      .kappa_max = real(5.0),
      .mu = real(1.0),
      .alpha = real(20.0),
      .beta = real(8.0),
      .alpha_n = real(12.0),
      .normal_scale = real(0.35),
      .dipole_dt = real(0.15),
      .seifert_align = real(0.05),
      .max_move_frac = real(0.15),
      .dmin_floor = real(0.04),
      .max_step_abs = real(0.12),
      .scale_pin = true,
      .max_backtracks = 14,
  };

  // 1) Ellipse circularizes cleanly.
  const int ne = 48;
  std::vector<vec3> xe(static_cast<size_t>(ne));
  for (int i = 0; i < ne; ++i) {
    const real th = twopi * real(i) / real(ne);
    xe[static_cast<size_t>(i)] = vec3(real(1.6) * std::cos(th), real(0.45) * std::sin(th), real(0));
  }
  xe = detail_cs::recenter_scale(xe, real(1), true);
  auto ne_vec = conformal_seifert_init_edge_normals_bishop(xe, 0);
  std::vector<vec3> prev_n;
  const real ET0 = conformal_seifert_energy_and_grad(xe, ne_vec, cfg, 0, false).E_T;
  for (int s = 0; s < 80; ++s)
    conformal_seifert_step(xe, ne_vec, prev_n, real(1), cfg, 0);
  const real ET1 = conformal_seifert_energy_and_grad(xe, ne_vec, cfg, 0, false).E_T;
  real rmin = 1e9, rmax = 0;
  for (const auto &p : xe) {
    const real r = p.norm();
    rmin = std::min(rmin, r);
    rmax = std::max(rmax, r);
  }
  GAUDI_EXPECT(ET1 < ET0 * real(0.05));
  GAUDI_EXPECT(rmin / rmax > real(0.92));

  // 2) Trefoil relaxes energy while keeping clearance >= initial.
  const int nt = 64;
  std::vector<vec3> xt(static_cast<size_t>(nt));
  for (int i = 0; i < nt; ++i) {
    const real t = twopi * real(i) / real(nt);
    const real R = real(1) + real(0.35) * std::cos(real(3) * t);
    xt[static_cast<size_t>(i)] =
        vec3(R * std::cos(real(2) * t), R * std::sin(real(2) * t),
             real(0.35) * std::sin(real(3) * t));
  }
  xt = detail_cs::recenter_scale(xt, real(1), true);
  auto nt_vec = conformal_seifert_init_edge_normals_bishop(xt, 0);
  prev_n.clear();
  const real E_t0 = conformal_seifert_energy_and_grad(xt, nt_vec, cfg, 0, false).E;
  const real d_t0 = conformal_seifert_min_seg_distance(xt, 0, 2);
  for (int s = 0; s < 35; ++s)
    conformal_seifert_step(xt, nt_vec, prev_n, real(1), cfg, 0);
  const real E_t1 = conformal_seifert_energy_and_grad(xt, nt_vec, cfg, 0, false).E;
  const real d_t1 = conformal_seifert_min_seg_distance(xt, 0, 2);
  GAUDI_EXPECT(E_t1 < E_t0 * real(0.85));
  GAUDI_EXPECT(d_t1 >= d_t0 * real(0.95));
}

GAUDI_TEST(conformal_seifert_demo_preset_smoke) {
  auto demo = duchamp::lie_contact_lift_demo::create(
      duchamp::k_lie_contact_lift_conformal_seifert_catalog);
  GAUDI_ASSERT(demo != nullptr);
  const auto x0 = demo->x();
  GAUDI_ASSERT(x0.size() == 80);
  const auto n0_e = albers::conformal_seifert_init_edge_normals_bishop(x0, 0);
  const real E0 = albers::conformal_seifert_energy_and_grad(
                      x0, n0_e, demo->config().conformal_seifert, 0, false)
                      .E;
  const real d0 = albers::conformal_seifert_min_seg_distance(x0, 0, 2);
  for (int f = 1; f <= 8; ++f)
    demo->step(f);
  const auto &x1 = demo->x();
  GAUDI_ASSERT(x1.size() == x0.size());
  real disp = 0;
  for (size_t i = 0; i < x0.size(); ++i)
    disp = std::max(disp, (x1[i] - x0[i]).norm());
  const real d1 = albers::conformal_seifert_min_seg_distance(x1, 0, 2);
  const real E1 = albers::conformal_seifert_energy_and_grad(
                      x1, demo->N(), demo->config().conformal_seifert, 0, false)
                      .E;
  GAUDI_EXPECT(disp > real(1e-3));
  GAUDI_EXPECT(E1 < E0);
  GAUDI_EXPECT(d1 >= d0);
  GAUDI_EXPECT(albers::mobius_min_self_gap(x1, 0, 1) > real(0.04));
}

GAUDI_TEST(conformal_seifert_subdivision_invariance) {
  using namespace albers;
  const real twopi = real(2) * real(M_PI);

  // Build a non-uniformly subdivided trefoil: first quarter subdivided 4x denser
  // (mimicking adaptive local rod splits).
  auto trefoil_pt = [&](real t) {
    const real R = real(1) + real(0.35) * std::cos(real(3) * t);
    return vec3(R * std::cos(real(2) * t), R * std::sin(real(2) * t),
                real(0.35) * std::sin(real(3) * t));
  };
  std::vector<vec3> x_nu;
  const int n_coarse = 48;
  for (int i = 0; i < n_coarse; ++i) {
    const real t0 = twopi * real(i) / real(n_coarse);
    const real t1 = twopi * real(i + 1) / real(n_coarse);
    const int sub = (i < n_coarse / 4) ? 4 : 1;
    for (int k = 0; k < sub; ++k) {
      const real t = t0 + (t1 - t0) * real(k) / real(sub);
      x_nu.push_back(trefoil_pt(t));
    }
  }
  x_nu = detail_cs::recenter_scale(x_nu, real(1), true);
  const int n_nu = static_cast<int>(x_nu.size());
  const auto n_nu_e = conformal_seifert_init_edge_normals_bishop(x_nu, 0);

  // 1) Non-uniform BH vs Dense energy & gradient (verifies prim_min/prim_max
  // guard prevents tiny adjacent split edges from being lumped into far nodes).
  conformal_seifert_config cfg_d;
  cfg_d.bh_eps = real(0);
  conformal_seifert_config cfg_b = cfg_d;
  cfg_b.bh_eps = real(0.35);
  const auto ev_d = conformal_seifert_energy_and_grad(x_nu, n_nu_e, cfg_d, 0, true);
  const auto ev_b = conformal_seifert_energy_and_grad(x_nu, n_nu_e, cfg_b, 0, true);
  const real e_rel = std::abs(ev_b.E - ev_d.E) / std::max(std::abs(ev_d.E), real(1e-12));
  real g_err2 = 0, g_ref2 = 0;
  for (int i = 0; i < n_nu; ++i) {
    g_err2 += (ev_b.grad_x[static_cast<size_t>(i)] - ev_d.grad_x[static_cast<size_t>(i)]).squaredNorm();
    g_ref2 += ev_d.grad_x[static_cast<size_t>(i)].squaredNorm();
  }
  const real g_rel = std::sqrt(g_err2 / std::max(g_ref2, real(1e-20)));
  GAUDI_EXPECT(e_rel < real(0.05));
  GAUDI_EXPECT(g_rel < real(0.08));

  // 2) Exact O(N) arc-length variational pentadiagonal & scalar tridiagonal vs
  // dense SPD matrix on the non-uniform subdivided trefoil.
  const auto mf_nu = build_conformal_seifert_manifolds(x_nu, cfg_d, 0);
  const auto xi_nu = solve_immersed_manifold_step(mf_nu, ev_d.grad_x, cfg_d, 0);
  real L_nu = 0;
  for (real w : mf_nu.edge_w)
    L_nu += w;
  std::vector<real> wt(static_cast<size_t>(n_nu)), ht(static_cast<size_t>(n_nu));
  for (int i = 0; i < n_nu; ++i)
    wt[static_cast<size_t>(i)] = mf_nu.edge_w[static_cast<size_t>(i)] / L_nu;
  for (int i = 0; i < n_nu; ++i)
    ht[static_cast<size_t>(i)] =
        real(0.5) * (wt[static_cast<size_t>((i + n_nu - 1) % n_nu)] + wt[static_cast<size_t>(i)]);
  const real alpha_s = cfg_d.alpha / (real(64) * real(64));
  const real beta_s = cfg_d.beta / (real(64) * real(64) * real(64) * real(64));
  const real alpha_ns = cfg_d.alpha_n / (real(64) * real(64));

  matX A_arc = matX::Zero(2 * n_nu, 2 * n_nu);
  vecX b_arc(2 * n_nu);
  std::vector<Eigen::Matrix<real, 3, 2>> E_nu(static_cast<size_t>(n_nu));
  for (int i = 0; i < n_nu; ++i) {
    const size_t si = static_cast<size_t>(i);
    E_nu[si].col(0) = mf_nu.T[si];
    E_nu[si].col(1) = mf_nu.b[si];
    b_arc.segment<2>(2 * i) = E_nu[si].transpose() * ev_d.grad_x[si];
    A_arc.block<2, 2>(2 * i, 2 * i) +=
        (cfg_d.mu * ht[si]) * mat2::Identity() +
        (cfg_d.shape_stiffness_w * ht[si]) * (mf_nu.S[si].transpose() * mf_nu.S[si]);
  }
  for (int i = 0; i < n_nu; ++i) {
    const int i1 = (i + 1) % n_nu;
    const size_t si = static_cast<size_t>(i), s1 = static_cast<size_t>(i1);
    const real c1 = alpha_s / wt[si];
    const mat2 G1 = E_nu[si].transpose() * E_nu[s1];
    A_arc.block<2, 2>(2 * i, 2 * i) += c1 * mat2::Identity();
    A_arc.block<2, 2>(2 * i1, 2 * i1) += c1 * mat2::Identity();
    A_arc.block<2, 2>(2 * i, 2 * i1) -= c1 * G1;
    A_arc.block<2, 2>(2 * i1, 2 * i) -= c1 * G1.transpose();
  }
  for (int j = 0; j < n_nu; ++j) {
    const int jm = (j + n_nu - 1) % n_nu, jp = (j + 1) % n_nu;
    const real a = real(1) / wt[static_cast<size_t>(jm)];
    const real cc = real(1) / wt[static_cast<size_t>(j)];
    const real b = -(a + cc);
    const real s = beta_s / ht[static_cast<size_t>(j)];
    const int idx[3] = {jm, j, jp};
    const real wcoef[3] = {a, b, cc};
    for (int p = 0; p < 3; ++p) {
      for (int q = 0; q < 3; ++q) {
        A_arc.block<2, 2>(2 * idx[p], 2 * idx[q]) +=
            (s * wcoef[p] * wcoef[q]) *
            (E_nu[static_cast<size_t>(idx[p])].transpose() *
             E_nu[static_cast<size_t>(idx[q])]);
      }
    }
  }
  const vecX xi_arc_dense = A_arc.ldlt().solve(b_arc);
  real arc_err = 0, arc_norm = 0;
  for (int i = 0; i < n_nu; ++i) {
    arc_err += (xi_nu[static_cast<size_t>(i)] - xi_arc_dense.segment<2>(2 * i)).squaredNorm();
    arc_norm += xi_arc_dense.segment<2>(2 * i).squaredNorm();
  }
  GAUDI_EXPECT(std::sqrt(arc_err / std::max(arc_norm, real(1e-20))) < real(1e-11));

  // Vector-coupled non-uniform arc-length normal tridiagonal vs dense (tests n_k · n_{k+1})
  std::vector<real> gn(static_cast<size_t>(n_nu));
  matX An_arc = matX::Zero(n_nu, n_nu);
  vecX bn_arc(n_nu);
  for (int i = 0; i < n_nu; ++i) {
    const size_t si = static_cast<size_t>(i);
    gn[si] = mf_nu.n[si].dot(ev_d.grad_x[si]);
    bn_arc[i] = gn[si];
    const int im = (i + n_nu - 1) % n_nu;
    const int ip = (i + 1) % n_nu;
    const real nd = std::clamp(mf_nu.n[si].dot(mf_nu.n[static_cast<size_t>(ip)]),
                               real(-1), real(1));
    An_arc(i, i) = cfg_d.mu * ht[si] + alpha_ns / wt[static_cast<size_t>(im)] +
                   alpha_ns / wt[si];
    An_arc(i, ip) -= (alpha_ns / wt[si]) * nd;
    An_arc(ip, i) -= (alpha_ns / wt[si]) * nd;
  }
  const auto wn_nu = solve_cyclic_scalar_tridiagonal(
      cfg_d.mu, cfg_d.alpha_n, gn, 0, &mf_nu.edge_w, true, &mf_nu.n);
  const vecX wn_dense = An_arc.ldlt().solve(bn_arc);
  real sn_err = 0, sn_norm = 0;
  for (int i = 0; i < n_nu; ++i) {
    const real d = wn_nu[static_cast<size_t>(i)] - wn_dense[i];
    sn_err += d * d;
    sn_norm += wn_dense[i] * wn_dense[i];
  }
  GAUDI_EXPECT(std::sqrt(sn_err / std::max(sn_norm, real(1e-20))) < real(1e-12));

  // 3) Uniform subdivision ladder N = 64, 128, 256, 512 on trefoil:
  // energy E(N) and preconditioned velocity norm stay subdivision-consistent.
  real prev_E = -1;
  real prev_vmax = -1;
  for (int N : {64, 128, 256, 512}) {
    std::vector<vec3> xs(static_cast<size_t>(N));
    for (int i = 0; i < N; ++i)
      xs[static_cast<size_t>(i)] = trefoil_pt(twopi * real(i) / real(N));
    xs = detail_cs::recenter_scale(xs, real(1), true);
    auto ns = conformal_seifert_init_edge_normals_bishop(xs, 0);
    conformal_seifert_config c = cfg_b;
    c.w_len = real(0);
    const auto mf = build_conformal_seifert_manifolds(xs, c, 0);
    const auto ev = conformal_seifert_energy_and_grad(xs, ns, c, 0, true);
    const auto xi = solve_immersed_manifold_step(mf, ev.grad_x, c, 0);
    real vmax = 0;
    real dot_desc = 0;
    for (int i = 0; i < N; ++i) {
      const size_t si = static_cast<size_t>(i);
      const vec3 v = xi[si][0] * mf.T[si] + xi[si][1] * mf.b[si];
      vmax = std::max(vmax, v.norm());
      dot_desc += v.dot(ev.grad_x[si]);
    }
    std::cout << "[conformal_seifert subdiv] N=" << N << " E=" << ev.E
              << " E_T=" << ev.E_T << " E_tp=" << ev.E_tp
              << " vmax=" << vmax << " <v,g>=" << dot_desc << std::endl;
    GAUDI_EXPECT(std::isfinite(ev.E) && ev.E > real(0));
    GAUDI_EXPECT(dot_desc > real(0));
    if (prev_E > real(0)) {
      // Energy and arc-length-preconditioned peak velocity stay within tight
      // continuum factor across 2x subdivisions (no h^2 or h^4 blowup/collapse).
      GAUDI_EXPECT(std::abs(ev.E - prev_E) / prev_E < real(0.20));
      GAUDI_EXPECT(vmax > prev_vmax * real(0.5) && vmax < prev_vmax * real(2.0));
    }
    prev_E = ev.E;
    prev_vmax = vmax;
  }
}

GAUDI_TEST(knot_lightfield_mc_sphere_and_trefoil) {
  using namespace albers;

  // 1) Analytic unit sphere f(x) = |x| - R: verify exact area ≈ 4πR² and outward normals
  const int N = 24;
  const real R = real(0.65);
  const vec3 bmin(-1, -1, -1), bmax(1, 1, 1);
  const size_t npts = static_cast<size_t>(N * N * N);
  std::vector<real> gf(npts);
  std::vector<vec4> gc(npts, vec4(0.2, 0.7, 0.9, 1.0));
  for (int iz = 0; iz < N; ++iz) {
    for (int iy = 0; iy < N; ++iy) {
      for (int ix = 0; ix < N; ++ix) {
        const size_t id = static_cast<size_t>((iz * N + iy) * N + ix);
        const vec3 p = bmin + vec3(real(2) * real(ix) / real(N - 1),
                                   real(2) * real(iy) / real(N - 1),
                                   real(2) * real(iz) / real(N - 1));
        gf[id] = p.norm() - R;
      }
    }
  }
  real total_area = 0;
  real min_ndot = 1;
  const int ntris_sph = march_cubes_grid(
      bmin, bmax, N, N, N, gf, gc, real(0),
      [](int, int, int) { return true; },
      [&](const vec3 &p0, const vec3 &p1, const vec3 &p2, const vec4 &,
          const vec4 &, const vec4 &) {
        const vec3 cr = (p1 - p0).cross(p2 - p0);
        const real area = real(0.5) * cr.norm();
        if (area > real(1e-12)) {
          total_area += area;
          const vec3 nrm = cr / (real(2) * area);
          const vec3 cen = (p0 + p1 + p2) / real(3);
          min_ndot = std::min(min_ndot, nrm.dot(cen.normalized()));
        }
      });
  const real exact_area = real(4) * real(M_PI) * R * R;
  GAUDI_EXPECT(ntris_sph > 500);
  GAUDI_EXPECT(std::abs(total_area - exact_area) / exact_area < real(0.03));
  GAUDI_EXPECT(min_ndot > real(0.95));

  // 2) `calder::fast_winding` spanning-cone BH vs exact all-triangle solid angle on trefoil
  const int M = 64;
  std::vector<vec3> tref(static_cast<size_t>(M));
  const real twopi = real(2) * real(M_PI);
  for (int i = 0; i < M; ++i) {
    const real t = twopi * real(i) / real(M);
    const real rr = real(1) + real(0.35) * std::cos(real(3) * t);
    tref[static_cast<size_t>(i)] =
        vec3(rr * std::cos(real(2) * t), rr * std::sin(real(2) * t),
             real(0.35) * std::sin(real(3) * t));
  }
  const std::vector<vec3> queries = {
      vec3(0.1, 0.2, 0.8), vec3(-0.9, 0.4, -0.5), vec3(1.5, -1.2, 0.6),
      vec3(0.0, 0.0, 1.8), vec3(0.4, -0.3, 0.15)};
  const auto sa_exact = detail_lf::eval_solid_angle_calder({tref}, queries, real(0));
  const auto sa_fast = detail_lf::eval_solid_angle_calder({tref}, queries, real(0.35));
  for (size_t qi = 0; qi < queries.size(); ++qi) {
    GAUDI_EXPECT(std::abs(sa_fast[qi] - sa_exact[qi]) < real(0.08));
  }

  // 3) Option A: Exact Kedia–Irvine (2013) Fig. 2 Bateman–Hopf invariant check
  //    (B · ∇Re(α^p β^q) ≡ 0 to machine precision for all t ≥ 0) + all 3 presets
  //    (2,3) trefoil, (2,5) cinquefoil, (2,2) 4-Hopf linked rings.
  for (auto pq : {std::pair<int, int>{2, 3}, std::pair<int, int>{2, 5},
                  std::pair<int, int>{2, 2}}) {
    for (real t : {real(0.0), real(0.45)}) {
      vec3 B, gpsi;
      real psi;
      detail_lf::kedia_eval_B_psi(vec3(0.35, -0.42, 0.28), pq.first, pq.second,
                                  t, B, psi, gpsi);
      const real cos_err = std::abs(B.dot(gpsi)) / (B.norm() * gpsi.norm());
      GAUDI_EXPECT(cos_err < real(1e-13));
    }
    geometry_logger::clear();
    knot_lightfield_mc_config kcfg;
    kcfg.mode = knot_lightfield_mode::kedia_irvine_hopf;
    kcfg.kedia_p = pq.first;
    kcfg.kedia_q = pq.second;
    kcfg.grid_res = 28;
    kcfg.field_line_steps = 300;
    const auto st = emit_knot_lightfield_mc({}, kcfg);
    std::cout << "[kedia_irvine_hopf] (" << pq.first << "," << pq.second
              << ") tris=" << st.triangles_emitted
              << " lines=" << st.field_line_segments
              << " iso=" << st.iso_used << std::endl;
    GAUDI_EXPECT(st.triangles_emitted > 500);
    GAUDI_EXPECT(st.field_line_segments > 200);
  }

  // 4) Volumetric Clebsch / Kedia-2016 B = ∇ρ × (p ∇θ - q ∇φ_lon) exact checks
  //    (B · ∇ρ ≡ 0, analytic ∇ρ vs FD) + all dynamic knot modes on trefoil.
  {
    detail_lf::clebsch_curve_field cf;
    cf.build({tref}, real(14.0), real(0.03));
    const vec3 probe = tref[0] + vec3(0.0, 0.0, 0.14);
    vec3 Bc, grc;
    real rhoc;
    cf.eval_B_rho_grad(probe, real(2), real(7), Bc, rhoc, grc);
    GAUDI_EXPECT(std::abs(Bc.dot(grc)) / (Bc.norm() * grc.norm()) < real(1e-13));
    const real eps = real(1e-6);
    vec3 gr_fd = vec3::Zero();
    for (int k = 0; k < 3; ++k) {
      vec3 e = vec3::Zero();
      e[k] = eps;
      real rp, rm, bp, bm;
      cf.eval_rho_and_bmag(probe + e, rp, bp);
      cf.eval_rho_and_bmag(probe - e, rm, bm);
      gr_fd[k] = (rp - rm) / (real(2) * eps);
    }
    GAUDI_EXPECT((grc - gr_fd).norm() < real(1e-8));
  }

  // 4b) S³ quaternionic Hopf field ∩ {ρ_S3 = c} exact orthogonality & Villarceau
  //     Hopf circle closure on a unit circle, plus legacy Clebsch toggle on trefoil.
  {
    std::vector<vec3> circle(64);
    for (int i = 0; i < 64; ++i) {
      const real th = twopi * real(i) / real(64);
      circle[static_cast<size_t>(i)] = vec3(std::cos(th), std::sin(th), real(0));
    }
    detail_lf::clebsch_curve_field cf_c;
    cf_c.build({circle}, real(6.0), real(0.035));
    const vec3 u0(real(1.45), real(0.0), real(0.25));
    const vec4 q0 = detail_lf::clebsch_curve_field::lift_s3(u0);
    real rho_s3 = 0, rho_u = 0, bmag_u = 0;
    vec4 n_s3 = vec4::Zero();
    cf_c.eval_rho_and_n_s3(q0, rho_s3, n_s3);
    cf_c.eval_rho_and_bmag_norm(u0, rho_u, bmag_u);
    GAUDI_EXPECT(std::abs(rho_s3 - rho_u) < real(1e-13));
    GAUDI_EXPECT(std::abs(n_s3.dot(q0)) < real(1e-13));

    for (real tilt : {real(0.0), real(0.45)}) {
      const vec4 v = cf_c.eval_quat_iso_tangent(q0, real(3.0), tilt, true);
      GAUDI_EXPECT(std::abs(v.norm() - real(1.0)) < real(1e-12));
      GAUDI_EXPECT(std::abs(v.dot(q0)) < real(1e-13));
      GAUDI_EXPECT(std::abs(v.dot(n_s3)) / n_s3.norm() < real(1e-13));
    }

    // Integrate exact Villarceau Hopf circle on S³ at target_rho = rho_s3
    const real h = real(0.05);
    vec4 q = q0;
    real max_rho_err = 0;
    int closed_step = -1;
    for (int s = 0; s < 160; ++s) {
      const vec4 k1 = cf_c.eval_quat_iso_tangent(q, real(3.0), real(0.0), true);
      const vec4 k2 = cf_c.eval_quat_iso_tangent((q + real(0.5) * h * k1).normalized(), real(3.0), real(0.0), true);
      const vec4 k3 = cf_c.eval_quat_iso_tangent((q + real(0.5) * h * k2).normalized(), real(3.0), real(0.0), true);
      const vec4 k4 = cf_c.eval_quat_iso_tangent((q + h * k3).normalized(), real(3.0), real(0.0), true);
      vec4 dq = (k1 + real(2) * k2 + real(2) * k3 + k4) / real(6);
      dq -= dq.dot(q) * q;
      auto [q_next, ok_p] = cf_c.project_iso_s3((q + (h / dq.norm()) * dq).normalized(), rho_s3, 2);
      GAUDI_EXPECT(ok_p);
      q = q_next;
      real rv = 0;
      vec4 ns = vec4::Zero();
      cf_c.eval_rho_and_n_s3(q, rv, ns);
      max_rho_err = std::max(max_rho_err, std::abs(rv - rho_s3));
      if (s > 24 && (q - q0).norm() < real(1.35) * h) {
        closed_step = s + 1;
        break;
      }
    }
    std::cout << "[quat_hopf_iso circle] closed_step=" << closed_step
              << " max_rho_err=" << max_rho_err << std::endl;
    GAUDI_EXPECT(closed_step >= 115 && closed_step <= 135);
    GAUDI_EXPECT(max_rho_err < real(1e-6));

    // Verify legacy Clebsch toggle (`clebsch_use_quat_field = false`) on trefoil
    geometry_logger::clear();
    knot_lightfield_mc_config legacy_cfg;
    legacy_cfg.mode = knot_lightfield_mode::clebsch_knotted_field;
    legacy_cfg.clebsch_use_quat_field = false;
    legacy_cfg.grid_res = 24;
    legacy_cfg.field_line_steps = 200;
    const auto st_leg = emit_knot_lightfield_mc({tref}, legacy_cfg);
    GAUDI_EXPECT(st_leg.triangles_emitted > 100);
    GAUDI_EXPECT(st_leg.field_line_segments > 50);
  }

  for (auto mode : {knot_lightfield_mode::clebsch_knotted_field,
                    knot_lightfield_mode::hopf_torus_foliation,
                    knot_lightfield_mode::magnetic_envelope,
                    knot_lightfield_mode::seifert_surface,
                    knot_lightfield_mode::biot_savart_intensity,
                    knot_lightfield_mode::harmonic_channel}) {
    geometry_logger::clear();
    knot_lightfield_mc_config lcfg;
    lcfg.mode = mode;
    lcfg.grid_res = 28;
    lcfg.field_line_steps = 260;
    const auto st = emit_knot_lightfield_mc({tref}, lcfg);
    const auto &logged = geometry_logger::get_tris();
    std::cout << "[knot_lightfield_mc] mode=" << static_cast<int>(mode)
              << " tris=" << st.triangles_emitted
              << " lines=" << st.field_line_segments
              << " stitched=" << st.boundary_stitched_tris
              << " iso=" << st.iso_used << std::endl;
    GAUDI_EXPECT(st.triangles_emitted > 200);
    GAUDI_EXPECT(logged.size() == static_cast<size_t>(st.triangles_emitted) * 3);
    for (const vec3 &v : logged)
      GAUDI_EXPECT(v.array().isFinite().all());

    if (mode == knot_lightfield_mode::clebsch_knotted_field ||
        mode == knot_lightfield_mode::hopf_torus_foliation ||
        mode == knot_lightfield_mode::magnetic_envelope) {
      GAUDI_EXPECT(st.field_line_segments > 50);
      GAUDI_EXPECT(geometry_logger::get_lines().size() ==
                   static_cast<size_t>(st.field_line_segments) * 2);
    }
    if (mode == knot_lightfield_mode::seifert_surface) {
      GAUDI_EXPECT(st.boundary_stitched_tris > 10);
      real min_wire_d = real(1e9);
      for (const vec3 &v : logged)
        min_wire_d = std::min(min_wire_d, detail_lf::min_dist_to_loops(v, {tref}));
      // Stitched boundary vertices land directly on the knot wire!
      GAUDI_EXPECT(min_wire_d < real(1e-6));
    }

    const auto stolen = geometry_logger::steal_tris();
    GAUDI_EXPECT(stolen.size() == static_cast<size_t>(st.triangles_emitted));
    for (const auto &t : stolen) {
      GAUDI_EXPECT(t.c0[3] > real(0.04) && t.c0[3] < real(0.96));
      GAUDI_EXPECT(t.c1[3] > real(0.04) && t.c1[3] < real(0.96));
      GAUDI_EXPECT(t.c2[3] > real(0.04) && t.c2[3] < real(0.96));
    }
    GAUDI_EXPECT(geometry_logger::get_tris().empty());
  }
}

} // namespace test
} // namespace gaudi

#endif
