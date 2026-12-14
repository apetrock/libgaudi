#ifndef __GAUDI_TEST_VIEW_FRAMING_TESTS_HPP__
#define __GAUDI_TEST_VIEW_FRAMING_TESTS_HPP__

#include <cmath>
#include <limits>
#include <vector>

#include "gaudi/common.h"
#include "gaudi/duchamp/braid_wrap_tween.hpp"
#include "gaudi/geometry_logger.hpp"
#include "gaudi/test/test.hpp"
#include "gaudi/vermeer/scene_obb.hpp"
#include "gaudi/vermeer/view_framing_math.hpp"
#include "gaudi/windychien/knot_config.hpp"

namespace gaudi {
namespace test {

GAUDI_TEST(geometry_logger_running_bbox) {
  namespace gl = gaudi::geometry_logger;
  gl::clear();
  gl::reset_running_bbox();

  GAUDI_EXPECT(!gl::get_bbox().valid);
  GAUDI_EXPECT(!gl::get_running_bbox().valid);

  // Z-axis torus at origin: R=1, r=0.25 => x,y in [-1.25, 1.25], z in [-0.25, 0.25].
  gl::torus(vec3(0.0, 0.0, 0.0), vec3(0.0, 0.0, 1.0), 1.0, 0.25,
            vec4(0, 0, 1, 1));
  const gl::logger_bbox bt = gl::get_bbox();
  GAUDI_EXPECT(bt.valid);
  GAUDI_EXPECT(std::abs(bt.min.x() - (-1.25)) < 1e-9);
  GAUDI_EXPECT(std::abs(bt.max.x() - 1.25) < 1e-9);
  GAUDI_EXPECT(std::abs(bt.min.z() - (-0.25)) < 1e-9);
  GAUDI_EXPECT(std::abs(bt.max.z() - 0.25) < 1e-9);

  // Sphere + line + NaN guard.
  gl::sphere(vec3(2.0, 0.0, 0.0), 0.5, vec4(1, 0, 0, 1));
  gl::line(vec3(-1.0, 0.0, 0.0), vec3(0.0, 3.0, 0.0), vec4(0, 1, 0, 1), 0.1);
  const real nan_v = std::numeric_limits<real>::quiet_NaN();
  gl::point(vec3(nan_v, 0.0, 0.0), vec4(1, 1, 1, 1));

  const gl::logger_bbox b1 = gl::get_bbox();
  GAUDI_EXPECT(b1.valid);
  GAUDI_EXPECT(std::abs(b1.min.x() - (-1.25)) < 1e-9);
  GAUDI_EXPECT(std::abs(b1.max.x() - 2.5) < 1e-9);
  GAUDI_EXPECT(std::abs(b1.min.y() - (-1.25)) < 1e-9);
  GAUDI_EXPECT(std::abs(b1.max.y() - 3.1) < 1e-9);
  GAUDI_EXPECT(std::abs(b1.min.z() - (-0.5)) < 1e-9);
  GAUDI_EXPECT(std::abs(b1.max.z() - 0.5) < 1e-9);

  // clear() resets per-frame bbox, keeps running bbox intact.
  gl::clear();
  GAUDI_EXPECT(!gl::get_bbox().valid);
  const gl::logger_bbox r1 = gl::get_running_bbox();
  GAUDI_EXPECT(r1.valid);
  GAUDI_EXPECT(std::abs(r1.max.y() - 3.1) < 1e-9);

  // New smaller frame expands running bbox along -z only.
  gl::tri(vec3(0, 0, -2.0), vec3(0.1, 0, -2.0), vec3(0, 0.1, -2.0),
          vec4(1, 1, 1, 1));
  const gl::logger_bbox b2 = gl::steal_bbox();
  GAUDI_EXPECT(b2.valid);
  GAUDI_EXPECT(std::abs(b2.min.z() - (-2.0)) < 1e-9);
  GAUDI_EXPECT(!gl::get_bbox().valid);

  const gl::logger_bbox r2 = gl::get_running_bbox();
  GAUDI_EXPECT(std::abs(r2.max.y() - 3.1) < 1e-9);
  GAUDI_EXPECT(std::abs(r2.min.z() - (-2.0)) < 1e-9);

  gl::reset_running_bbox();
  GAUDI_EXPECT(!gl::get_running_bbox().valid);
}

GAUDI_TEST(logger_bbox_tracker_decaying_and_monotonic) {
  namespace gl = gaudi::geometry_logger;
  namespace vm = gaudi::vermeer;

  vm::logger_bbox_tracker tracker;
  gl::logger_bbox big;
  big.expand_point(vec3(-5.0, -5.0, -1.0));
  big.expand_point(vec3(5.0, 5.0, 1.0));

  gl::logger_bbox small;
  small.expand_point(vec3(-1.0, -1.0, -0.5));
  small.expand_point(vec3(1.0, 1.0, 0.5));

  gl::logger_bbox empty;

  // Frame 0: big box enters -> instant expansion.
  auto out0 = tracker.update(big, big, 0.0f, vm::logger_bbox_mode::decaying,
                             4.0f, 2.0f);
  GAUDI_EXPECT(out0.valid);
  GAUDI_EXPECT(std::abs(out0.max.x() - 5.0) < 1e-9);

  // Frame 1 (empty pre-step): decaying envelope holds across brief gap.
  auto out1 = tracker.update(empty, big, 0.5f, vm::logger_bbox_mode::decaying,
                             4.0f, 2.0f);
  GAUDI_EXPECT(out1.valid);
  GAUDI_EXPECT(std::abs(out1.max.x() - 5.0) < 1e-9);

  // Frame 2 (smaller box after 4s): decays toward small box smoothly.
  auto out2 = tracker.update(small, big, 4.5f, vm::logger_bbox_mode::decaying,
                             4.0f, 2.0f);
  GAUDI_EXPECT(out2.valid);
  GAUDI_EXPECT(out2.max.x() < 5.0 - 1.0);
  GAUDI_EXPECT(out2.max.x() > 1.0 + 0.5);

  // Switching to monotonic returns the high-water mark without losing decaying state.
  auto out_mono = tracker.update(small, big, 5.0f,
                                 vm::logger_bbox_mode::monotonic, 4.0f, 2.0f);
  GAUDI_EXPECT(out_mono.valid);
  GAUDI_EXPECT(std::abs(out_mono.max.x() - 5.0) < 1e-9);

  // Sustained empty frames eventually expire decaying envelope.
  auto out_exp = tracker.update(empty, big, 20.0f,
                                vm::logger_bbox_mode::decaying, 4.0f, 2.0f);
  GAUDI_EXPECT(!out_exp.valid);
  auto out_mono2 = tracker.update(empty, big, 20.0f,
                                  vm::logger_bbox_mode::monotonic, 4.0f, 2.0f);
  GAUDI_EXPECT(out_mono2.valid);
  GAUDI_EXPECT(std::abs(out_mono2.max.x() - 5.0) < 1e-9);
}

GAUDI_TEST(view_selection_never_parks_on_top_planar_braid) {
  namespace vm = gaudi::vermeer;

  // Flat planar braid lying in XY plane (Z-up floor), similar to braid_planar_demo.
  std::vector<vec3> pts;
  for (int i = 0; i < 60; ++i) {
    const real t = real(2.0 * M_PI) * real(i) / real(60);
    pts.push_back(vec3(1.5 * std::cos(t), 1.0 * std::sin(2.0 * t),
                       0.04 * std::sin(3.0 * t)));
  }
  const vm::oriented_bbox obb = vm::oriented_bbox_from_points(pts);
  GAUDI_EXPECT(obb.ok);

  const real aspect = 16.0 / 9.0;
  const vec3 pole_dir(0.0, 0.0, 1.0);
  const vec3 default_dir = vec3(0.6, 0.6, 0.5).normalized();

  for (vm::view_selection_mode mode :
       {vm::view_selection_mode::perceptual_sphere,
        vm::view_selection_mode::pca_three_quarter}) {
    vm::view_framing_params params;
    params.view_mode = mode;

    for (const vec3 &start : {pole_dir, default_dir}) {
      const vec3 v = vm::select_view_direction(obb, aspect, start, params);
      const real el_deg = vm::rad_to_deg(vm::elevation_rad(v));
      GAUDI_EXPECT(std::abs(v.norm() - 1.0) < 1e-6);
      // Never directly on top (> 58 deg) and never flat edge-on (< 10 deg).
      GAUDI_EXPECT(el_deg >= 10.0);
      GAUDI_EXPECT(el_deg <= static_cast<real>(params.max_elevation_deg) + 1e-3);
    }
  }
}

GAUDI_TEST(exact_perspective_fit_contains_mesh_and_logger_bbox) {
  namespace gl = gaudi::geometry_logger;
  namespace vm = gaudi::vermeer;

  // Small rod near origin + large logger bbox extending far to +X and +Z.
  std::vector<vec3> pts;
  for (int i = 0; i < 32; ++i) {
    const real a = real(2.0 * M_PI) * real(i) / real(32);
    pts.push_back(vec3(0.5 * std::cos(a), 0.5 * std::sin(a), 0.05 * std::cos(3 * a)));
  }
  gl::logger_bbox log_box;
  log_box.expand_point(vec3(-0.5, -1.0, -0.2));
  log_box.expand_point(vec3(3.5, 1.5, 2.0));

  const vm::oriented_bbox obb =
      vm::oriented_bbox_from_points_and_bbox(pts, log_box);
  GAUDI_EXPECT(obb.ok);

  const real aspect = 16.0 / 9.0;
  const real fov_y = 45.0 * static_cast<real>(M_PI) / 180.0;
  vm::view_framing_params params;
  params.fill_ratio = 0.72f;

  for (vm::view_selection_mode mode :
       {vm::view_selection_mode::perceptual_sphere,
        vm::view_selection_mode::pca_three_quarter}) {
    params.view_mode = mode;
    const vec3 v =
        vm::select_view_direction(obb, aspect, vec3(0.6, 0.5, 0.5), params);
    const real dist = vm::compute_fit_distance(
        obb.center, v, pts, log_box, obb.sphere_radius, aspect, fov_y,
        params.fill_ratio);

    const vm::live_framing_metrics m = vm::evaluate_live_framing(
        obb.center, v, dist, obb.center, pts, log_box, aspect, fov_y);
    GAUDI_EXPECT(!m.any_behind_camera);
    // Exact containment at fill_ratio: never clipped, and tight on limiting axis.
    GAUDI_EXPECT(m.max_ndc <= static_cast<real>(params.fill_ratio) + 1e-4);
    GAUDI_EXPECT(m.max_ndc >= static_cast<real>(params.fill_ratio) - 1e-3);
  }
}

GAUDI_TEST(decide_retarget_handles_clipping_and_zenith) {
  namespace gl = gaudi::geometry_logger;
  namespace vm = gaudi::vermeer;

  std::vector<vec3> pts;
  for (int i = 0; i < 40; ++i) {
    const real t = real(2.0 * M_PI) * real(i) / real(40);
    pts.push_back(vec3(1.2 * std::cos(t), 1.0 * std::sin(t), 0.1 * std::cos(2 * t)));
  }
  const gl::logger_bbox empty;
  const vm::oriented_bbox obb = vm::oriented_bbox_from_points(pts);
  const real aspect = 16.0 / 9.0;
  const real fov_y = 45.0 * static_cast<real>(M_PI) / 180.0;
  vm::view_framing_params params;

  const vec3 good_v =
      vm::select_view_direction(obb, aspect, vec3(0.6, 0.6, 0.5), params);
  const real good_d = vm::compute_fit_distance(
      obb.center, good_v, pts, empty, obb.sphere_radius, aspect, fov_y,
      params.fill_ratio);

  // 1. Good 3/4 view at fitted distance => hold.
  GAUDI_EXPECT(vm::decide_retarget(obb.center, good_v, good_d, good_v, obb, pts,
                                   empty, aspect, fov_y, params) ==
               vm::retarget_action::hold);

  // 2. Same good 3/4 angle, but zoomed in too close (clipping) => reframe_only.
  GAUDI_EXPECT(vm::decide_retarget(obb.center, good_v, 0.5 * good_d, good_v,
                                   obb, pts, empty, aspect, fov_y, params) ==
               vm::retarget_action::reframe_only);

  // 3. Camera parked directly on top (~85 deg) => retarget_full.
  const vec3 zenith = vec3(0.08, 0.0, 1.0).normalized();
  GAUDI_EXPECT(vm::decide_retarget(obb.center, zenith, good_d, good_v, obb, pts,
                                   empty, aspect, fov_y, params) ==
               vm::retarget_action::retarget_full);
}

GAUDI_TEST(braid_wrap_tween_endpoints_and_mobius_sphere) {
  namespace dc = gaudi::duchamp;
  constexpr real pi = static_cast<real>(M_PI);
  const real R = 1.0;

  // All 6 easing functions: exact 0->0, 1->1, finite, monotone non-decreasing.
  for (dc::braid_wrap_ease e :
       {dc::braid_wrap_ease::min_jerk, dc::braid_wrap_ease::smoothstep,
        dc::braid_wrap_ease::cubic_in_out, dc::braid_wrap_ease::sine_in_out,
        dc::braid_wrap_ease::exp_in_out, dc::braid_wrap_ease::linear}) {
    GAUDI_EXPECT(std::abs(dc::eval_braid_wrap_ease(0.0, e)) < 1e-12);
    GAUDI_EXPECT(std::abs(dc::eval_braid_wrap_ease(1.0, e) - 1.0) < 1e-12);
    real prev = -1.0;
    for (int i = 0; i <= 40; ++i) {
      const real s = real(i) / real(40);
      const real v = dc::eval_braid_wrap_ease(s, e);
      GAUDI_EXPECT(std::isfinite(v));
      GAUDI_EXPECT(v >= prev - 1e-12);
      prev = v;
    }
  }

  // All 3 spatial styles must land identically on project_rod_to_sphere at tau=1
  // and remain smooth/finite near tau=0 (including u=0 and u=+/-pi).
  for (dc::braid_wrap_style style :
       {dc::braid_wrap_style::mobius_stereographic,
        dc::braid_wrap_style::strip_then_mobius,
        dc::braid_wrap_style::isometric_curl}) {
    for (real u : {-pi, -real(1.2), real(0.0), real(0.7), pi}) {
      for (real lat : {real(-0.45), real(0.0), real(0.45)}) {
        for (real z_off : {real(-0.02), real(0.0), real(0.02)}) {
          const real lon = u + pi;
          const real r = R + z_off;
          const vec3 expected_end(r * std::cos(lat) * std::cos(lon),
                                  r * std::cos(lat) * std::sin(lon),
                                  r * std::sin(lat));
          const vec3 p1 =
              dc::eval_braid_wrap_point(u, lat, z_off, R, real(1.0), style);
          GAUDI_EXPECT((p1 - expected_end).norm() < 1e-11);

          for (real tau : {real(0.0), real(1e-7), real(0.25), real(0.5),
                           real(0.75), real(1.0)}) {
            const vec3 p =
                dc::eval_braid_wrap_point(u, lat, z_off, R, tau, style);
            GAUDI_EXPECT(p.array().isFinite().all());
          }
        }
      }
    }
  }

  // Exact Mobius sphere invariant for mobius_stereographic (z_off = 0):
  // for every tau in (0, 1], every point lies on the sphere of radius
  // R_sph = R * (1 + tau^2) / (2 * tau) centered at (0, 0, -R * (1 - tau^2) / (2 * tau)).
  for (real tau : {real(0.15), real(0.4), real(0.7), real(1.0)}) {
    const real R_sph = R * (real(1) + tau * tau) / (real(2) * tau);
    const vec3 cen(real(0), real(0),
                   -R * (real(1) - tau * tau) / (real(2) * tau));
    for (real u : {-real(2.1), real(0.3), real(1.8)}) {
      for (real lat : {real(-0.45), real(0.1), real(0.45)}) {
        const vec3 p = dc::eval_braid_wrap_point(
            u, lat, real(0.0), R, tau,
            dc::braid_wrap_style::mobius_stereographic);
        GAUDI_EXPECT(std::abs((p - cen).norm() - R_sph) < 1e-11);
      }
    }
  }
}

GAUDI_TEST(mobius_closure_and_band_layout) {
  namespace wc = gaudi::windychien;
  constexpr real pi = static_cast<real>(M_PI);

  // 1. Algebraic closure twists: Delta_n * Delta_n^{-1} = id, delta_n * delta_n^{-1} = id.
  for (int n : {2, 3, 4, 5}) {
    wc::braid id_b{"id", n, {}};
    const wc::braid half_pos = wc::apply_closure_twist(id_b, 1, 0);
    const auto rows_pos = wc::braid_end_rows(half_pos);
    for (int s = 0; s < n; ++s) {
      GAUDI_EXPECT(rows_pos[static_cast<size_t>(s)] == n - 1 - s);
    }

    const wc::braid cancel_half = wc::apply_closure_twist(half_pos, -1, 0);
    const auto rows_id = wc::braid_end_rows(cancel_half);
    for (int s = 0; s < n; ++s) {
      GAUDI_EXPECT(rows_id[static_cast<size_t>(s)] == s);
    }

    const wc::braid shift_pos = wc::apply_closure_twist(id_b, 0, 1);
    const auto rows_sh = wc::braid_end_rows(shift_pos);
    for (int s = 0; s < n; ++s) {
      GAUDI_EXPECT(rows_sh[static_cast<size_t>(s)] == (s + 1) % n);
    }
    const wc::braid cancel_sh = wc::apply_closure_twist(shift_pos, 0, -1);
    const auto rows_sh_id = wc::braid_end_rows(cancel_sh);
    for (int s = 0; s < n; ++s) {
      GAUDI_EXPECT(rows_sh_id[static_cast<size_t>(s)] == s);
    }
  }

  // 2. Classic Mobius / torus knot identities via Alexander polynomial:
  //    2-strand + 1 half-twist => unknot ({1})
  //    2-strand + 3 half-twists => trefoil 3_1 ({1, -1, 1})
  //    3-strand + 1 half-twist => Hopf link (2 components)
  {
    const wc::braid b2_1 = wc::apply_closure_twist(wc::braid{"id2", 2, {}}, 1, 0);
    const auto ap_unknot = wc::braid_alexander_polynomial(b2_1);
    GAUDI_EXPECT(ap_unknot.size() == 1 && ap_unknot[0] == 1);

    const wc::braid b2_3 = wc::apply_closure_twist(wc::braid{"id2", 2, {}}, 3, 0);
    const auto ap_trefoil = wc::braid_alexander_polynomial(b2_3);
    GAUDI_EXPECT(ap_trefoil.size() == 3 && ap_trefoil[0] == 1 &&
                 ap_trefoil[1] == -1 && ap_trefoil[2] == 1);

    const wc::braid b3_1 = wc::apply_closure_twist(wc::braid{"id3", 3, {}}, 1, 0);
    GAUDI_EXPECT(wc::braid_component_count(b3_1) == 2);
  }

  // 3. Geometric twist seam continuity & wrap landing across ALL braid-chart layouts
  //    for k in {-1, 0, 1, 2, 3}:
  //    eval_layout_point(+pi, v, z_off, lp, k) ==
  //        eval_layout_point(-pi, (-1)^k v, (-1)^k z_off, lp, k),
  //    and eval_wrap_point(..., tau=1, style, k) matches eval_layout_point to < 1e-11.
  for (wc::layout_type lt :
       {wc::layout_type::planar_annulus, wc::layout_type::sphere_circle,
        wc::layout_type::baseball_seam, wc::layout_type::saddle,
        wc::layout_type::torus_sleeve, wc::layout_type::stadium}) {
    for (int k : {-1, 0, 1, 2, 3}) {
      wc::layout_params lp;
      lp.type = lt;
      lp.radius = 1.0;
      const real sgn = ((k & 1) != 0) ? real(-1) : real(1);

      for (real v : {real(-1.0), real(0.0), real(1.0)}) {
        for (real z_off : {real(-0.02), real(0.0), real(0.02)}) {
          const vec3 p_right = wc::eval_layout_point(pi, v, z_off, lp, k);
          const vec3 p_left =
              wc::eval_layout_point(-pi, sgn * v, sgn * z_off, lp, k);
          GAUDI_EXPECT((p_right - p_left).norm() < 1e-11);

          for (real u : {-pi, real(-1.1), real(0.0), real(1.3), pi}) {
            const vec3 p_end = wc::eval_layout_point(u, v, z_off, lp, k);
            const vec3 p_wrap1 = wc::eval_wrap_point(
                u, v, z_off, lp, real(1.0), wc::wrap_style::strip_then_mobius, k);
            GAUDI_EXPECT((p_end - p_wrap1).norm() < 1e-11);
            const vec3 p_wrap0 = wc::eval_wrap_point(
                u, v, z_off, lp, real(0.0), wc::wrap_style::strip_then_mobius, k);
            GAUDI_EXPECT(p_wrap0.array().isFinite().all());
          }
        }
      }
    }
  }

  // 3b. Verify twist-before-curl choreography on planar_annulus (half_twists = 1):
  //     at tau = 0.0: flat in XY (z == 0 for z_off == 0);
  //     at tau = 0.25: straight centerline (x == 0 on v == 0), twisted out of XY (|z| > 0.15 at u = pi, v = 1);
  //     at tau = 1.0: closed 3D Mobius strip (|z| > 0.30 at u = pi, v = 1).
  {
    wc::layout_params lp;
    lp.type = wc::layout_type::planar_annulus;
    lp.radius = 1.0;
    const vec3 p0 = wc::eval_wrap_point(pi, real(1.0), real(0.0), lp, real(0.0),
                                        wc::wrap_style::strip_then_mobius, 1);
    const vec3 p_mid = wc::eval_wrap_point(
        pi, real(1.0), real(0.0), lp, real(0.25),
        wc::wrap_style::strip_then_mobius, 1);
    const vec3 p_mid_c = wc::eval_wrap_point(
        pi, real(0.0), real(0.0), lp, real(0.25),
        wc::wrap_style::strip_then_mobius, 1);
    const vec3 p1 = wc::eval_wrap_point(pi, real(1.0), real(0.0), lp, real(1.0),
                                        wc::wrap_style::strip_then_mobius, 1);
    GAUDI_EXPECT(std::abs(p0.z()) < 1e-12);
    GAUDI_EXPECT(std::abs(p_mid_c.x()) < 1e-12); // still straight centerline in Stage 1
    GAUDI_EXPECT(std::abs(p_mid.z()) > 0.15);    // visibly twisting in Stage 1
    GAUDI_EXPECT(std::abs(p1.z()) > 0.30);       // full 3D Mobius strip at tau = 1
  }

  // 4. End-to-end planar_annulus + wrap.half_twists = 1 on triangles(5, 16) and plain_weave(4, 8):
  //    Verify smooth edge lengths across the 0 <-> N-1 seam (no giant jump),
  //    3D Mobius extent in Z, knot_config forwarding, and exact component count match
  //    against algebraic Delta_n!
  for (const wc::knot_spec &spec :
       {wc::knot_spec{.name = "plain_weave", .strands = 4, .frames = 8},
        wc::knot_spec{.name = "triangles", .strands = 5, .frames = 16}}) {
    const wc::braid br = wc::make_knot(spec);
    const wc::braid br_alg = wc::apply_closure_twist(br, 1, 0);
    const int expected_comps = wc::braid_component_count(br_alg);

    wc::knot_config kcfg;
    kcfg.spec = spec;
    kcfg.layout.type = wc::layout_type::planar_annulus;
    kcfg.layout.n_lat = 128;
    kcfg.wrap.frames = 120;
    kcfg.wrap.style = wc::wrap_style::strip_then_mobius;
    kcfg.wrap.half_twists = 1;

    wc::planar_params pp;
    pp.eps_z = 0.02;
    auto R = wc::to_layout_rod(kcfg, pp);
    GAUDI_EXPECT(R != nullptr && R->corner_count() > 64);

    // Count closed loops, check max edge length & 3D Z span of the Mobius strip.
    std::vector<char> vis(R->corner_count(), 0);
    int loop_count = 0;
    real max_edge = 0.0;
    real max_abs_z = 0.0;
    for (size_t i = 0; i < R->corner_count(); ++i) {
      max_abs_z = std::max(max_abs_z, std::abs(R->x()[i].z()));
      const auto ci = asawa::rod::corner_id(static_cast<int>(i));
      const auto cj = R->next(ci);
      if (cj < asawa::rod::corner_id(0))
        continue;
      max_edge = std::max(max_edge, (R->x()[static_cast<size_t>(cj)] - R->x()[i]).norm());
      if (vis[i])
        continue;
      ++loop_count;
      auto cur = ci;
      while (cur >= asawa::rod::corner_id(0) && !vis[static_cast<size_t>(cur)]) {
        vis[static_cast<size_t>(cur)] = 1;
        cur = R->next(cur);
      }
    }
    GAUDI_EXPECT(loop_count == expected_comps);
    GAUDI_EXPECT(max_edge < 0.25);
    GAUDI_EXPECT(max_abs_z > 0.30);

    auto ws = wc::make_wrap_state(kcfg, pp, 0.015);
    GAUDI_EXPECT(ws.valid());
    GAUDI_EXPECT(ws.half_twists == 1);
    ws.evaluate(real(1.0), wc::wrap_style::strip_then_mobius);
    for (const vec3 &p : ws.rod->x()) {
      GAUDI_EXPECT(p.array().isFinite().all());
    }
  }
}

} // namespace test
} // namespace gaudi

#endif
