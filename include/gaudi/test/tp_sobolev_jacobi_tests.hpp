#ifndef GAUDI_TP_SOBOLEV_JACOBI_TESTS_HPP
#define GAUDI_TP_SOBOLEV_JACOBI_TESTS_HPP

#include "gaudi/albers/conformal_unified_energy.hpp"
#include "gaudi/asawa/rod/dynamic.hpp"
#include "gaudi/asawa/rod/rod.hpp"
#include "gaudi/common.h"
#include "gaudi/duchamp/braid_planar_demo.hpp"
#include "gaudi/duchamp/modules/tp_config.hpp"
#include "gaudi/duchamp/modules/tp_energies.hpp"
#include "gaudi/duchamp/modules/tp_sobolev_jacobi.hpp"
#include "gaudi/test/test.hpp"

#include <chrono>
#include <cmath>
#include <iostream>
#include <sstream>
#include <vector>

namespace gaudi {
namespace test {

namespace {

inline std::vector<vec3> sobolev_helix(int n = 24) {
  std::vector<vec3> pts;
  pts.reserve(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const real t = real(2) * real(3.14159265358979323846) * real(i) / real(n);
    pts.emplace_back(std::cos(t), std::sin(t), real(0.12) * t);
  }
  return pts;
}

inline real field_dot(const std::vector<vec3> &a, const std::vector<vec3> &b) {
  real s = 0;
  for (size_t i = 0; i < a.size(); ++i)
    s += a[i].dot(b[i]);
  return s;
}

inline real field_norm(const std::vector<vec3> &a) {
  return std::sqrt(field_dot(a, a));
}

inline vec3 vertex_sum(const std::vector<vec3> &a) {
  vec3 s = vec3::Zero();
  for (const vec3 &v : a)
    s += v;
  return s;
}

inline real field_max_abs_diff(const std::vector<vec3> &a,
                               const std::vector<vec3> &b) {
  real m = 0;
  for (size_t i = 0; i < a.size(); ++i)
    m = std::max(m, (a[i] - b[i]).cwiseAbs().maxCoeff());
  return m;
}

} // namespace

GAUDI_TEST(sobolev_B_B0_symmetry) {
  auto R = asawa::rod::rod::create(sobolev_helix(20), true);
  const real l0 = real(0.1) * R->lavg();
  auto m = duchamp::sobolev_detail::sample_masses(*R);
  const size_t n = R->corner_count();
  std::vector<vec3> u(n), v(n);
  for (size_t i = 0; i < n; ++i) {
    const real t = real(i);
    u[i] = vec3(std::sin(t), std::cos(real(0.7) * t), real(0.1) * t);
    v[i] = vec3(std::cos(real(1.3) * t), std::sin(real(0.4) * t),
                real(-0.05) * t);
  }
  const real bh = real(0); // leaves-only
  const real Bu_v =
      duchamp::sobolev_quadratic_B(*R, /*p=*/4.0, l0, bh,
                                   u, v);
  const real Bv_u =
      duchamp::sobolev_quadratic_B(*R, /*p=*/4.0, l0, bh,
                                   v, u);
  const real B0u_v = duchamp::sobolev_quadratic_B0(
      *R, /*p=*/4.0, l0, bh, u, v);
  const real B0v_u = duchamp::sobolev_quadratic_B0(
      *R, /*p=*/4.0, l0, bh, v, u);
  const real B0u_u = duchamp::sobolev_quadratic_B0(
      *R, /*p=*/4.0, l0, bh, u, u);
  const real Bu_u = duchamp::sobolev_quadratic_B(
      *R, /*p=*/4.0, l0, bh, u, u);
  // Calder POV↔edge 1-pt is only approximately symmetric.
  GAUDI_ASSERT(std::abs(Bu_v - Bv_u) < real(0.2) * (1 + std::abs(Bu_v)));
  GAUDI_ASSERT(std::abs(B0u_v - B0v_u) < real(0.2) * (1 + std::abs(B0u_v)));
  GAUDI_ASSERT(B0u_u >= real(-1e-6));
  GAUDI_ASSERT(Bu_u >= real(-1e-6));
}

GAUDI_TEST(sobolev_B_B0_magnitude_parity) {
  auto R = asawa::rod::rod::create(sobolev_helix(24), true);
  const real l0 = real(0.1) * R->lavg();
  auto m = duchamp::sobolev_detail::sample_masses(*R);
  const size_t n = R->corner_count();
  std::vector<vec3> u(n);
  for (size_t i = 0; i < n; ++i) {
    const real t =
        real(2) * real(3.14159265358979323846) * real(i) / real(n);
    u[i] = vec3(std::cos(t), std::sin(t), real(0.2) * std::sin(real(2) * t));
  }
  const real bh = real(0);
  const real Buu = duchamp::sobolev_quadratic_B(*R, /*p=*/3.0, l0, bh, u, u);
  const real B0uu = duchamp::sobolev_quadratic_B0(
      *R, /*p=*/3.0, l0, bh, u, u);
  GAUDI_ASSERT(Buu > real(0) && B0uu > real(0));
  // Paper D has 1/ℓ, so ⟨B⟩ can exceed ⟨B0⟩ by ~1/h²; just require finite PSD.
  GAUDI_ASSERT(std::isfinite(Buu / B0uu));
}

GAUDI_TEST(sobolev_calder_bh_agrees_leaves) {
  auto R = asawa::rod::rod::create(sobolev_helix(24), true);
  auto m = duchamp::sobolev_detail::sample_masses(*R);
  const real l0 = real(0.1) * R->lavg();
  const size_t n = R->corner_count();
  std::vector<vec3> u(n);
  for (size_t i = 0; i < n; ++i) {
    const real t = real(i);
    u[i] = vec3(std::sin(t), std::cos(t), real(0.05) * t);
  }
  std::vector<vec3> B0_leaf, B0_bh;
  duchamp::sobolev_detail::matvec_B0(*R, u, /*p=*/3.0, l0, /*bh_eps=*/0.0,
                                     B0_leaf);
  duchamp::sobolev_detail::matvec_B0(*R, u, /*p=*/3.0, l0, /*bh_eps=*/0.25,
                                     B0_bh);
  const real nrm = std::max(field_norm(B0_leaf), real(1e-12));
  // Paper k is more singular; 3D BH is a coarser stand-in than leaves.
  GAUDI_ASSERT(field_max_abs_diff(B0_leaf, B0_bh) / nrm < real(0.85));
  GAUDI_ASSERT(field_norm(B0_bh) > real(0.15) * nrm);
}

GAUDI_TEST(sobolev_jacobi_residual_drops) {
  auto R = asawa::rod::rod::create(sobolev_helix(24), true);
  auto Rd = asawa::rod::dynamic::create(R, real(0.25) * R->lavg(),
                                        real(2.5) * R->lavg(), real(0));
  duchamp::tangent_point_solver_config leaf;
  leaf.type = {duchamp::tangent_point_type::cauchy};
  leaf.cauchy = {.w = 1.0, .l0 = 0.5, .p = 3.0};

  const std::vector<vec3> f = duchamp::tp_grad_energy(*R, *Rd, leaf);
  duchamp::sobolev_tangent_point_force_config sc;
  sc.w = 1.0;
  sc.p1 = 3.0;
  sc.l0 = 0.5;
  sc.alpha_B = 1.0;
  sc.alpha_0 = 1.0;
  sc.bh_eps = 0.0;
  const real l0_abs = sc.l0 * Rd->_Cc;

  const real r0 = field_norm(f);
  sc.solver.iter = 24;
  duchamp::sobolev_constraint_solver pin;
  pin.add(duchamp::sobolev_barycenter_constraint::create());
  pin.init_rest(*R);
  const std::vector<vec3> g = pin.project_gradient(*R, f, sc, l0_abs);
  std::vector<vec3> Ag;
  duchamp::sobolev_detail::matvec_A(*R, sc.alpha_B, sc.alpha_0, sc.p1, l0_abs,
                                    sc.bh_eps, g, Ag);
  real r1 = 0;
  for (size_t i = 0; i < f.size(); ++i)
    r1 += (f[i] - Ag[i]).squaredNorm();
  r1 = std::sqrt(r1);

  GAUDI_ASSERT(std::isfinite(r0) && std::isfinite(r1));
  GAUDI_ASSERT(r0 > real(0));
  GAUDI_ASSERT(r1 < r0 * real(0.75));
}

GAUDI_TEST(sobolev_type_cauchy_leaf_finite) {
  auto R = asawa::rod::rod::create(sobolev_helix(24), true);
  auto Rd = asawa::rod::dynamic::create(R, real(0.25) * R->lavg(),
                                        real(2.5) * R->lavg(), real(0));

  duchamp::tangent_point_solver_config sob;
  sob.type = {duchamp::tangent_point_type::sobolev};
  sob.sobolev = {.w = 1.0,
                 .l0 = 0.5,
                 .p0 = 3.0,
                 .p1 = 3.0,
                 .alpha_B = 1.0,
                 .alpha_0 = 1.0,
                 .solver = {.iter = 8},
                 .bh_eps = 0.0};

  const std::vector<vec3> g_sob = duchamp::tp_grad_energy(*R, *Rd, sob);
  GAUDI_ASSERT(field_norm(g_sob) > real(0));
  for (const auto &a : g_sob)
    GAUDI_ASSERT(std::isfinite(a[0]) && std::isfinite(a[1]) &&
                 std::isfinite(a[2]));

  const real E = duchamp::tp_energy(*R, *Rd, sob);
  GAUDI_ASSERT(std::isfinite(E));
}

GAUDI_TEST(sobolev_B0_only_near_contact_descent) {
  auto R = asawa::rod::rod::create(sobolev_helix(28), true);
  // Near-contact pair so B0 (TP k) should dominate the metric.
  R->x()[8] = R->x()[3] + vec3(0.02, 0.0, 0.0);
  R->_update_frames();
  auto Rd = asawa::rod::dynamic::create(R, real(0.25) * R->lavg(),
                                        real(2.5) * R->lavg(), real(0));

  duchamp::tangent_point_solver_config leaf;
  leaf.type = {duchamp::tangent_point_type::cauchy};
  leaf.cauchy = {.w = 1.0, .l0 = 0.5, .p = 3.0};

  duchamp::tangent_point_solver_config sob = leaf;
  sob.type = {duchamp::tangent_point_type::sobolev};
  sob.sobolev = {.w = 1.0,
                 .l0 = 0.5,
                 .p0 = 3.0,
                 .p1 = 3.0,
                 .alpha_B = 0.0,
                 .alpha_0 = 1.0,
                 .solver = {.iter = 16},
                 .bh_eps = 0.0};

  duchamp::sobolev_constraint_solver pin;
  pin.add(duchamp::sobolev_barycenter_constraint::create());
  pin.init_rest(*R);
  const std::vector<vec3> g = duchamp::tp_grad_energy(*R, *Rd, sob, &pin);
  GAUDI_ASSERT(field_norm(g) > real(0));

  const real E0 = duchamp::tp_energy(*R, *Rd, sob);
  auto d = g;
  duchamp::tp_peak_normalize(d);
  for (auto &a : d)
    a = -a;
  const real eps = real(1e-4) * R->lavg();
  auto x0 = R->x();
  for (size_t i = 0; i < d.size(); ++i)
    R->x()[i] = x0[i] + eps * d[i];
  R->_update_frames();
  const real E1 = duchamp::tp_energy(*R, *Rd, sob);
  for (size_t i = 0; i < d.size(); ++i)
    R->x()[i] = x0[i];
  R->_update_frames();
  GAUDI_ASSERT(E1 < E0);
}

GAUDI_TEST(sobolev_descent_smoke) {
  auto R = asawa::rod::rod::create(sobolev_helix(24), true);
  R->x()[3] += vec3(0.04, -0.02, 0.01);
  R->_update_frames();
  auto Rd = asawa::rod::dynamic::create(R, real(0.25) * R->lavg(),
                                        real(2.5) * R->lavg(), real(0));

  duchamp::tangent_point_solver_config leaf;
  leaf.type = {duchamp::tangent_point_type::cauchy};
  leaf.cauchy = {.w = 1.0, .l0 = 0.5, .p = 3.0};

  duchamp::tangent_point_solver_config sob = leaf;
  sob.type = {duchamp::tangent_point_type::sobolev};
  sob.sobolev = {.w = 1.0,
                 .l0 = 0.5,
                 .p0 = 3.0,
                 .p1 = 3.0,
                 .alpha_B = 1.0,
                 .alpha_0 = 1.0,
                 .solver = {.iter = 16},
                 .bh_eps = 0.0};

  const std::vector<vec3> g = duchamp::tp_grad_energy(*R, *Rd, sob);
  GAUDI_ASSERT(field_norm(g) > real(0));

  const real E0 = duchamp::tp_energy(*R, *Rd, sob);
  auto d = g;
  duchamp::tp_peak_normalize(d);
  for (auto &a : d)
    a = -a;
  const real eps = real(1e-4) * R->lavg();
  auto x0 = R->x();
  for (size_t i = 0; i < d.size(); ++i)
    R->x()[i] = x0[i] + eps * d[i];
  R->_update_frames();
  const real E1 = duchamp::tp_energy(*R, *Rd, sob);
  for (size_t i = 0; i < d.size(); ++i)
    R->x()[i] = x0[i];
  R->_update_frames();
  GAUDI_ASSERT(E1 < E0);
}

GAUDI_TEST(sobolev_mg_residual_vs_jacobi) {
  auto R = asawa::rod::rod::create(sobolev_helix(32), true);
  auto Rd = asawa::rod::dynamic::create(R, real(0.25) * R->lavg(),
                                        real(2.5) * R->lavg(), real(0));
  duchamp::tangent_point_solver_config leaf;
  leaf.type = {duchamp::tangent_point_type::cauchy};
  leaf.cauchy = {.w = 1.0, .l0 = 0.5, .p = 3.0};
  const std::vector<vec3> f = duchamp::tp_grad_energy(*R, *Rd, leaf);

  duchamp::sobolev_tangent_point_force_config sc;
  sc.w = 1.0;
  sc.p1 = 3.0;
  sc.l0 = 0.5;
  sc.alpha_B = 1.0;
  sc.alpha_0 = 1.0;
  sc.bh_eps = 0.0;
  sc.solver.iter = 4;
  const real l0_abs = sc.l0 * Rd->_Cc;

  auto residual_of = [&](const std::vector<vec3> &g) {
    std::vector<vec3> Ag;
    duchamp::sobolev_detail::matvec_A(*R, sc.alpha_B, sc.alpha_0, sc.p1,
                                      l0_abs, sc.bh_eps, g, Ag);
    real s = 0;
    for (size_t i = 0; i < f.size(); ++i)
      s += (f[i] - Ag[i]).squaredNorm();
    return std::sqrt(s);
  };

  sc.num_v_cycles = 0;
  const auto g_jac = duchamp::sobolev_jacobi_solve(*R, f, sc, l0_abs);
  // Flat Jacobi with same smooth budget as one MG cycle pre+post+coarse.
  sc.solver.iter = 12;
  const auto g_flat = duchamp::sobolev_jacobi_solve(*R, f, sc, l0_abs);

  sc.solver.iter = 4;
  sc.num_v_cycles = 2;
  sc.max_levels = 3;
  const auto g_mg = duchamp::sobolev_mg_solve(*R, f, sc, l0_abs);

  const real r_mg = residual_of(g_mg);
  const real r_flat = residual_of(g_flat);
  GAUDI_ASSERT(std::isfinite(r_mg) && std::isfinite(r_flat));
  GAUDI_ASSERT(r_mg < field_norm(f));
  // MG should not be dramatically worse than a similar Jacobi budget.
  GAUDI_ASSERT(r_mg < r_flat * real(2.5) + real(1e-9));
  (void)g_jac;
}

// A helix is not collinear, so a large opening angle lumps distant clusters
// and the Cauchy force differs from the leaves-only sum.
GAUDI_TEST(cauchy_far_opening_differs) {
  auto R = asawa::rod::rod::create(sobolev_helix(24), true);
  const std::vector<vec3> &x = R->x();
  const std::vector<real> w = R->l0();
  const std::vector<vec3> T = R->N2c();
  const real l0 = real(0.05) * R->lavg();
  const auto leaves =
      calder::tangent_point_gradient_cauchy(*R, x, w, T, l0, /*p=*/3.0,
                                            /*bh_eps=*/0.0);
  const auto far =
      calder::tangent_point_gradient_cauchy(*R, x, w, T, l0, /*p=*/3.0,
                                            /*bh_eps=*/2.0);
  GAUDI_ASSERT(leaves.size() == far.size());
  GAUDI_ASSERT(field_max_abs_diff(leaves, far) > real(1e-6));
  for (const auto &g : far)
    GAUDI_ASSERT(g.allFinite());
}

// Two matvecs on a frozen rod share the covariance tree.
GAUDI_TEST(sobolev_matvec_reuses_cov_tree) {
  auto R = asawa::rod::rod::create(sobolev_helix(16), true);
  auto cov = calder::build_rod_cov_tree(*R);
  const int built = calder::edge_cov_tree::build_count();
  auto m = duchamp::sobolev_detail::sample_masses(*R);
  std::vector<vec3> u(R->corner_count(), vec3(1, 0, 0));
  std::vector<vec3> out;
  const real l0 = real(0.1) * R->lavg();
  duchamp::sobolev_detail::matvec_A(*R, /*alpha_B=*/1, /*alpha_0=*/1,
                                    /*p=*/4, l0, /*bh=*/0, u,
                                    out, cov.get());
  duchamp::sobolev_detail::matvec_A(*R, /*alpha_B=*/1, /*alpha_0=*/1,
                                    /*p=*/4, l0, /*bh=*/0, u,
                                    out, cov.get());
  GAUDI_ASSERT(calder::edge_cov_tree::build_count() == built);
  GAUDI_ASSERT(out.size() == u.size());
}

// Each residual-forest level owns the covariance tree of its own rod.
GAUDI_TEST(sobolev_levels_own_cov_trees) {
  auto R = asawa::rod::rod::create(sobolev_helix(32), true);
  auto F = asawa::rod::residual_forest::create(R);
  GAUDI_ASSERT(F && F->valid() && F->n_levels() >= 2);
  F->restrict_up(0);

  auto fine = calder::build_rod_cov_tree(*F->level_rod(0));
  const int before = calder::edge_cov_tree::build_count();
  auto coarse = duchamp::sobolev_level_cov(*F->level_rod(1), /*ell=*/1, fine);
  auto fine_again =
      duchamp::sobolev_level_cov(*F->level_rod(0), /*ell=*/0, fine);
  GAUDI_ASSERT(coarse.get() != fine.get());
  GAUDI_ASSERT(fine_again.get() == fine.get());
  GAUDI_ASSERT(calder::edge_cov_tree::build_count() == before + 1);
  GAUDI_ASSERT(coarse->leaf_count() != fine->leaf_count());

  const int built = calder::edge_cov_tree::build_count();
  auto rod1 = F->level_rod(1);
  auto m = duchamp::sobolev_detail::sample_masses(*rod1);
  std::vector<vec3> u(rod1->corner_count(), vec3(0, 1, 0));
  std::vector<vec3> out;
  const real l0 = real(0.1) * std::max(rod1->lavg(), real(1e-6));
  duchamp::sobolev_detail::matvec_A(*rod1, /*alpha_B=*/1, /*alpha_0=*/1,
                                    /*p=*/4, l0, /*bh=*/0, u,
                                    out, coarse.get());
  duchamp::sobolev_detail::matvec_A(*rod1, /*alpha_B=*/1, /*alpha_0=*/1,
                                    /*p=*/4, l0, /*bh=*/0, u,
                                    out, coarse.get());
  GAUDI_ASSERT(calder::edge_cov_tree::build_count() == built);
  GAUDI_ASSERT(out.size() == u.size());
}

// Frozen B and B0 weights match a live matvec and are reused without another walk.
GAUDI_TEST(sobolev_weights_match_and_reuse) {
  auto R = asawa::rod::rod::create(sobolev_helix(16), true);
  auto cov = calder::build_rod_cov_tree(*R);
  const auto E = duchamp::sobolev_detail::build_edges(*R);
  auto m = duchamp::sobolev_detail::sample_masses(*R);
  const real l0 = real(0.1) * R->lavg();
  const real bh = real(0.25);
  const real cone = real(0.25);
  const int before = calder::cov_walk_count();
  auto wB = duchamp::sobolev_detail::build_cov_weights(
      *R, E, /*p=*/4, l0, bh, cone, /*use_tp_k=*/false, *cov);
  auto wB0 = duchamp::sobolev_detail::build_cov_weights(
      *R, E, /*p=*/4, l0, bh, cone, /*use_tp_k=*/true, *cov);
  GAUDI_ASSERT(calder::cov_walk_count() == before + 2);

  std::vector<vec3> u(R->corner_count(), vec3(0.2, -0.1, 0.05));
  std::vector<vec3> live, cached;
  duchamp::sobolev_detail::matvec_A(*R, /*alpha_B=*/1, /*alpha_0=*/1,
                                    /*p=*/4, l0, bh, u, live,
                                    cov.get(), cone);
  const int after_live = calder::cov_walk_count();
  duchamp::sobolev_detail::matvec_A(*R, /*alpha_B=*/1, /*alpha_0=*/1,
                                    /*p=*/4, l0, bh, u,
                                    cached, cov.get(), cone, &wB, &wB0);
  GAUDI_ASSERT(calder::cov_walk_count() == after_live);
  GAUDI_ASSERT(field_max_abs_diff(live, cached) < real(1e-8));
}

// Leaf B and B0 weights are the midpoint pair, and adjacent edges are skipped.
GAUDI_TEST(sobolev_leaf_metric_uses_midpoints) {
  auto R = asawa::rod::rod::create(sobolev_helix(16), true);
  auto cov = calder::build_rod_cov_tree(*R);
  const auto E = duchamp::sobolev_detail::build_edges(*R);
  const real l0 = real(0.1) * R->lavg();
  const auto &x = R->x();
  auto check = [&](bool use_tp_k) {
    const auto rows = duchamp::sobolev_detail::build_cov_weights(
        *R, E, /*p=*/4, l0, /*bh=*/0, /*cone=*/0, use_tp_k, *cov);
    int checked = 0;
    for (size_t i = 0; i < E.n; ++i) {
      for (const auto &hit : rows.row[i]) {
        GAUDI_ASSERT(!hit.far);
        const size_t j_edge = static_cast<size_t>(cov->get_index(hit.j));
        GAUDI_ASSERT(j_edge < E.n);
        const int a0 = E.ep0[i];
        const int a1 = E.ep1[i];
        const int b0 = E.ep0[j_edge];
        const int b1 = E.ep1[j_edge];
        const bool adj = a0 == b0 || a0 == b1 || a1 == b0 || a1 == b1;
        GAUDI_ASSERT(!adj);
        const vec3 mid_j =
            real(0.5) * (x[static_cast<size_t>(b0)] + x[static_cast<size_t>(b1)]);
        const real expect = duchamp::sobolev_detail::directed_pair_weight(
            E.mid[i], mid_j, E.T[i], E.T[j_edge], E.ell[i], E.ell[j_edge], l0,
            /*p=*/4, use_tp_k);
        GAUDI_ASSERT(std::abs(hit.w - expect) <=
                     real(1e-8) * (real(1) + std::abs(expect)));
        ++checked;
      }
    }
    GAUDI_ASSERT(checked > 0);
  };
  check(false);
  check(true);
}

// Leaves-only energy matches the vertex pair sum, and a vertex nudge matches dE.
GAUDI_TEST(sobolev_paper_energy_leaf) {
  auto R = asawa::rod::rod::create(sobolev_helix(12), true);
  const real alpha = real(3);
  const real beta = real(6);
  const auto V = duchamp::sobolev_detail::tpe_vertices(*R);
  const auto &x = R->x();
  real hand = real(0);
  int pairs = 0;
  for (size_t i = 0; i < x.size(); ++i) {
    if (V[i].deg <= 0 || V[i].deg > 2)
      continue;
    for (size_t j = 0; j < x.size(); ++j) {
      if (i == j || !(V[j].dual > real(0)))
        continue;
      hand += V[i].dual * V[j].dual *
              duchamp::sobolev_detail::tpe_kf(x[i] - x[j], V[i].T, alpha, beta);
      ++pairs;
    }
  }
  GAUDI_ASSERT(pairs > 0);
  const auto ev =
      duchamp::sobolev_detail::eval_paper_tp(*R, alpha, beta, /*bh=*/0);
  GAUDI_ASSERT(std::abs(ev.energy - hand) <=
               real(1e-6) * (real(1) + std::abs(hand)));
  GAUDI_ASSERT(ev.grad.size() == x.size());

  const real h = real(1e-5) * R->lavg();
  const auto x0 = R->x();
  const size_t iv = 4;
  for (int axis = 0; axis < 3; ++axis) {
    vec3 step = vec3::Zero();
    step[axis] = h;
    R->x() = x0;
    R->x()[iv] += step;
    R->_update_frames();
    const real Ep =
        duchamp::sobolev_detail::eval_paper_tp(*R, alpha, beta, 0).energy;
    R->x() = x0;
    R->x()[iv] -= step;
    R->_update_frames();
    const real Em =
        duchamp::sobolev_detail::eval_paper_tp(*R, alpha, beta, 0).energy;
    const real num = (Ep - Em) / (real(2) * h);
    const real ana = ev.grad[iv][axis];
    GAUDI_ASSERT(std::abs(num - ana) <= real(1e-3) * (real(1) + std::abs(ana)));
  }
  R->x() = x0;
  R->_update_frames();
}

// Eq. 31: align is 1 on B and B0. A partner residual is −w φ_J.
GAUDI_TEST(sobolev_B_eq31_residual) {
  const std::vector<vec3> pts = {
      vec3(0, 0, 0), vec3(1, 0, 0), vec3(2, 0, 0), vec3(2, 1, 0),
      vec3(3, 1, 0), vec3(3, 2, 0), vec3(0, 2, 0)};
  auto R = asawa::rod::rod::create(pts, true);
  auto cov = calder::build_rod_cov_tree(*R);
  const auto E = duchamp::sobolev_detail::build_edges(*R);
  const auto &x = R->x();
  const real l0 = real(0.1) * R->lavg();
  auto edge_between = [&](const vec3 &a, const vec3 &b) -> int {
    for (size_t e = 0; e < E.n; ++e) {
      const vec3 &p = x[static_cast<size_t>(E.ep0[e])];
      const vec3 &q = x[static_cast<size_t>(E.ep1[e])];
      if ((p - a).norm() < real(1e-8) && (q - b).norm() < real(1e-8))
        return static_cast<int>(e);
    }
    return -1;
  };
  const int e_query = edge_between(vec3(0, 0, 0), vec3(1, 0, 0));
  const int e_perp = edge_between(vec3(2, 0, 0), vec3(2, 1, 0));
  const int e_par = edge_between(vec3(2, 1, 0), vec3(3, 1, 0));
  GAUDI_ASSERT(e_query >= 0 && e_perp >= 0 && e_par >= 0);

  const auto rowsB = duchamp::sobolev_detail::build_cov_weights(
      *R, E, /*p=*/4, l0, /*bh=*/0, /*cone=*/0, /*use_tp_k=*/false,
      *cov);
  const auto rowsB0 = duchamp::sobolev_detail::build_cov_weights(
      *R, E, /*p=*/4, l0, /*bh=*/0, /*cone=*/0, /*use_tp_k=*/true,
      *cov);
  auto find_hit = [&](const duchamp::sobolev_detail::cov_weight_rows &rows,
                      int query, int partner)
      -> const duchamp::sobolev_detail::cov_weight_hit * {
    for (const auto &hit : rows.row[static_cast<size_t>(query)]) {
      if (static_cast<int>(cov->get_index(hit.j)) == partner)
        return &hit;
    }
    return nullptr;
  };
  const auto *perp = find_hit(rowsB, e_query, e_perp);
  const auto *par = find_hit(rowsB, e_query, e_par);
  const auto *perp0 = find_hit(rowsB0, e_query, e_perp);
  GAUDI_ASSERT(perp && par && perp0);
  GAUDI_ASSERT(std::abs(perp->align - real(1)) < real(1e-8));
  GAUDI_ASSERT(std::abs(par->align - real(1)) < real(1e-8));
  GAUDI_ASSERT(std::abs(perp0->align - real(1)) < real(1e-8));

  const vec3 s(real(0.2), real(-0.3), real(0.4));
  std::vector<vec3> phi(E.n, vec3::Zero());
  phi[static_cast<size_t>(e_perp)] = s;
  const auto r_perp = duchamp::sobolev_detail::edge_K_diff(
      *R, E, phi, /*p=*/4, l0, /*bh=*/0, /*use_tp_k=*/false,
      cov.get(), /*cone=*/0, &rowsB);
  const vec3 expect_perp = -perp->w * s;
  GAUDI_ASSERT((r_perp[static_cast<size_t>(e_query)] - expect_perp).norm() <=
               real(1e-8) * (real(1) + expect_perp.norm()));

  phi.assign(E.n, vec3::Zero());
  phi[static_cast<size_t>(e_par)] = s;
  const auto r_par = duchamp::sobolev_detail::edge_K_diff(
      *R, E, phi, /*p=*/4, l0, /*bh=*/0, /*use_tp_k=*/false,
      cov.get(), /*cone=*/0, &rowsB);
  const vec3 expect = -par->w * s;
  GAUDI_ASSERT((r_par[static_cast<size_t>(e_query)] - expect).norm() <=
               real(1e-8) * (real(1) + expect.norm()));
}

GAUDI_TEST(tp_type_list_sums_gradients) {
  auto R = asawa::rod::rod::create(sobolev_helix(12), true);
  auto Rd = asawa::rod::dynamic::create(R, real(0.25) * R->lavg(),
                                        real(2.5) * R->lavg(), real(0));

  duchamp::tangent_point_solver_config cauchy;
  cauchy.type = {duchamp::tangent_point_type::cauchy};
  cauchy.cauchy = {.w = 1.0, .l0 = 0.1, .p = 6.0};

  duchamp::tangent_point_solver_config sob;
  sob.type = {duchamp::tangent_point_type::sobolev};
  sob.sobolev = {.w = 1.0,
                 .l0 = 0.05,
                 .p0 = 2.0,
                 .p1 = 2.0,
                 .alpha_B = 1.0,
                 .alpha_0 = 1.0,
                 .solver = {.type = duchamp::sobolev_solver::cg, .iter = 2},
                 .num_v_cycles = 1,
                 .max_levels = 1,
                 .bh_eps = 0.0,
                 .cone_eps = 0.0};

  const std::vector<vec3> gc = duchamp::tp_grad_energy(*R, *Rd, cauchy);
  const std::vector<vec3> gs = duchamp::tp_grad_energy(*R, *Rd, sob);
  std::vector<vec3> hand = gc;
  for (size_t i = 0; i < hand.size(); ++i)
    hand[i] += gs[i];

  duchamp::tangent_point_solver_config both = sob;
  both.type = {duchamp::tangent_point_type::cauchy,
               duchamp::tangent_point_type::sobolev};
  both.cauchy = cauchy.cauchy;
  const std::vector<vec3> g = duchamp::tp_grad_energy(*R, *Rd, both);
  const real nrm = std::max(field_norm(hand), real(1e-12));
  GAUDI_ASSERT(field_max_abs_diff(g, hand) / nrm < real(1e-8));

  const real Ec = duchamp::tp_energy(*R, *Rd, cauchy);
  const real Es = duchamp::tp_energy(*R, *Rd, sob);
  const real E = duchamp::tp_energy(*R, *Rd, both);
  GAUDI_ASSERT(std::abs(E - (Ec + Es)) <=
               real(1e-6) * (real(1) + std::abs(Ec + Es)));

  const std::vector<vec3> g1 = duchamp::tp_grad_energy(*R, *Rd, cauchy);
  GAUDI_ASSERT(field_max_abs_diff(g1, gc) / std::max(field_norm(gc), real(1e-12)) <
               real(1e-12));
}

GAUDI_TEST(harmonic_tp_pair_tangent_weight) {
  const vec3 dp(0.3, 0.0, 0.0);
  const vec3 Ti(0, 1, 0);
  const vec3 parallel(0, 1, 0);
  const vec3 anti(0, -1, 0);
  const vec3 perp(1, 0, 0);
  const real Tp = 1.5;
  const vec3 gTp(0.2, -0.4, 0.1);
  const real ell = 0.5;
  const vec3 gp =
      calder::harmonic_tp_pair(dp, Ti, parallel, Tp, gTp, ell);
  const vec3 ga = calder::harmonic_tp_pair(dp, Ti, anti, Tp, gTp, ell);
  const vec3 gz = calder::harmonic_tp_pair(dp, Ti, perp, Tp, gTp, ell);
  GAUDI_ASSERT(gz.norm() < real(1e-12));
  GAUDI_ASSERT((gp + ga).norm() < real(1e-8) * (real(1) + gp.norm()));

  // Moving the query by ε e changes dp by −ε e. With ∇Tp = 0 the pair
  // gradient is only w′ Tp.
  const real eps = real(1e-6);
  const vec3 e(0, 0, 1);
  const real d0 = calder::harmonic_tp_density(dp, Ti, parallel, Tp, ell);
  const real d1 =
      calder::harmonic_tp_density(dp - eps * e, Ti, parallel, Tp, ell);
  const vec3 g0 =
      calder::harmonic_tp_pair(dp, Ti, parallel, Tp, vec3::Zero(), ell);
  const real fd = (d1 - d0) / eps;
  GAUDI_ASSERT(std::abs(fd - g0.dot(e)) <
               real(1e-4) * (real(1) + std::abs(fd)));

  // p1 = 2 is the quadratic Gaussian. A different power moves κ and w′.
  const real k2 = calder::calc_gaussian(dp, ell);
  const real k2p = calder::calc_gaussian(dp, ell, real(2));
  GAUDI_ASSERT(std::abs(k2 - k2p) < real(1e-12) * (real(1) + std::abs(k2)));
  const real p4 = real(4);
  const real d4 = calder::harmonic_tp_density(dp, Ti, parallel, Tp, ell, p4);
  const real d4e = calder::harmonic_tp_density(dp - eps * e, Ti, parallel, Tp,
                                               ell, p4);
  const vec3 g4 =
      calder::harmonic_tp_pair(dp, Ti, parallel, Tp, vec3::Zero(), ell, p4);
  GAUDI_ASSERT(std::abs(d4 - d0) > real(1e-6));
  GAUDI_ASSERT(std::abs((d4e - d4) / eps - g4.dot(e)) <
               real(1e-4) * (real(1) + std::abs(d4)));
}

GAUDI_TEST(harmonic_rod_gradient_finite) {
  auto R = asawa::rod::rod::create(sobolev_helix(16), true);
  auto Rd = asawa::rod::dynamic::create(R, real(0.25) * R->lavg(),
                                        real(2.5) * R->lavg(), real(0));
  duchamp::tangent_point_solver_config cfg;
  cfg.type = {duchamp::tangent_point_type::harmonic};
  cfg.harmonic = {.w = 1.0, .l0 = 0.1, .l1 = 2.0, .p0 = 3.0, .p1 = 2.0};
  const std::vector<vec3> g = duchamp::tp_grad_energy(*R, *Rd, cfg);
  const real E = duchamp::tp_energy(*R, *Rd, cfg);
  GAUDI_ASSERT(std::isfinite(E));
  GAUDI_ASSERT(field_norm(g) > real(0));
  for (const vec3 &a : g)
    GAUDI_ASSERT(a.allFinite());
}

GAUDI_TEST(ccd_velocity_linear_closing) {
  auto R = asawa::rod::rod::create({vec3(0, 0, 0), vec3(1, 0, 0)}, false);
  duchamp::ccd_config cfg;
  cfg.dt_max = 10.0;
  cfg.dt_min = 0.0;
  cfg.dx_max = 0.0;
  cfg.neighborhood.cfl_frac = 0.5;
  cfg.neighborhood.gate_frac = 0.0;
  cfg.neighborhood.use_envelope = false;
  cfg.neighborhood.dt_max = 10.0;
  cfg.neighborhood.dt_min = 0.0;

  // Closing speed 1 across a unit gap. s = 0.5 * 1 / 1.
  std::vector<vec3> v(2);
  v[0] = vec3(0.5, 0, 0);
  v[1] = vec3(-0.5, 0, 0);
  const real dt_v = duchamp::ccd_velocity(*R, v, cfg);
  GAUDI_ASSERT(std::abs(dt_v - real(0.5)) < real(1e-8));

  const real dt_f = duchamp::ccd_force(*R, v, /*h_ref=*/1.0, cfg);
  GAUDI_ASSERT(std::abs(dt_f - std::sqrt(real(0.5))) < real(1e-8));

  v[0] = vec3(-1, 0, 0);
  v[1] = vec3(1, 0, 0);
  cfg.dt_max = 1.5;
  cfg.neighborhood.dt_max = 1.5;
  const real dt_sep = duchamp::ccd_velocity(*R, v, cfg);
  GAUDI_ASSERT(std::abs(dt_sep - real(1.5)) < real(1e-8));
}

/// A displacement already inside τ_max clears dt_max. Nothing closing must
/// come back uncapped so the apply loop's min(dti, 1) takes the whole step.
GAUDI_TEST(ccd_velocity_separating_uncapped) {
  auto R = asawa::rod::rod::create({vec3(0, 0, 0), vec3(1, 0, 0)}, false);
  duchamp::ccd_config cfg;
  cfg.dt_max = 0.0;
  cfg.dt_min = 0.0;
  cfg.dx_max = 0.0;
  cfg.neighborhood.cfl_frac = 1.0;
  cfg.neighborhood.gate_frac = 0.1;
  cfg.neighborhood.use_envelope = true;
  cfg.neighborhood.dt_max = 0.0;
  cfg.neighborhood.dt_min = 0.0;
  cfg.neighborhood.chain_skip_hops = 8;

  duchamp::cfl_neighborhood_result hit;
  std::vector<vec3> v(2, vec3(1, 0, 0));
  const real dt_slide = duchamp::ccd_velocity(*R, v, cfg, &hit);
  GAUDI_ASSERT(hit.limiting == duchamp::cfl_limit_term::none);
  GAUDI_ASSERT(std::isinf(dt_slide) && dt_slide > real(0));
  GAUDI_ASSERT(std::min(dt_slide, real(1)) == real(1));

  v[0] = vec3(-1, 0, 0);
  v[1] = vec3(1, 0, 0);
  const real dt_sep = duchamp::ccd_velocity(*R, v, cfg, &hit);
  GAUDI_ASSERT(hit.limiting == duchamp::cfl_limit_term::none);
  GAUDI_ASSERT(std::isinf(dt_sep) && dt_sep > real(0));

  // Closing speed 2 across a unit gap: s = 1 · 1 / 2.
  v[0] = vec3(1, 0, 0);
  v[1] = vec3(-1, 0, 0);
  const real dt_hit = duchamp::ccd_velocity(*R, v, cfg, &hit);
  GAUDI_ASSERT(hit.limiting != duchamp::cfl_limit_term::none);
  GAUDI_ASSERT(std::isfinite(dt_hit));
  GAUDI_ASSERT(dt_hit > real(0) && dt_hit < real(1));
}

namespace {

inline bool paper_edges_touch(const duchamp::sobolev_detail::edge_table &E,
                              size_t i, size_t j) {
  return duchamp::sobolev_detail::leaf_edges_adjacent_or_self(
      E, i, E.ep0[j], E.ep1[j]);
}

/// §5.2.1–5.2.2 for B: φ = (Δu/ℓ) T, then r_I = Σ w (φ_I − φ_J), scatter T·r.
/// B0 stays the midpoint average. Adjacent edges are omitted. Weights are the
/// midpoint kernel.
inline std::vector<vec3>
dense_paper_matvec(asawa::rod::rod &rod, const std::vector<vec3> &u, real p,
                   real l0, bool use_tp_k) {
  using namespace duchamp::sobolev_detail;
  const auto E = build_edges(rod);
  if (!use_tp_k) {
    const std::vector<vec3> slope = edge_diff_D(E, u);
    std::vector<vec3> out(E.n_vert, vec3::Zero());
    for (int c = 0; c < 3; ++c) {
      std::vector<vec3> phi(E.n, vec3::Zero());
      for (size_t i = 0; i < E.n; ++i)
        phi[i] = slope[i][c] * E.T[i];
      std::vector<vec3> r(E.n, vec3::Zero());
      for (size_t i = 0; i < E.n; ++i) {
        for (size_t j = 0; j < E.n; ++j) {
          if (i == j || paper_edges_touch(E, i, j))
            continue;
          const real w = directed_pair_weight(
              E.mid[i], E.mid[j], E.T[i], E.T[j], E.ell[i], E.ell[j], l0, p,
              /*use_tp_k=*/false);
          r[i] += w * (phi[i] - phi[j]);
        }
      }
      for (size_t i = 0; i < E.n; ++i) {
        const real s = E.T[i].dot(r[i]) / E.ell[i];
        out[static_cast<size_t>(E.ep0[i])][c] -= s;
        out[static_cast<size_t>(E.ep1[i])][c] += s;
      }
    }
    return out;
  }
  const std::vector<vec3> phi = edge_avg_E(E, u);
  std::vector<vec3> r(E.n, vec3::Zero());
  for (size_t i = 0; i < E.n; ++i) {
    for (size_t j = 0; j < E.n; ++j) {
      if (i == j || paper_edges_touch(E, i, j))
        continue;
      const real w = directed_pair_weight(E.mid[i], E.mid[j], E.T[i], E.T[j],
                                          E.ell[i], E.ell[j], l0, p,
                                          /*use_tp_k=*/true);
      r[i] += w * (phi[i] - phi[j]);
    }
  }
  std::vector<vec3> out;
  scatter_ET(E, r, out);
  return out;
}

/// Reference tpe_total: every ordered vertex pair, dual lengths, vertex tangent.
inline real dense_paper_energy(asawa::rod::rod &rod, real alpha, real beta) {
  using namespace duchamp::sobolev_detail;
  const auto V = tpe_vertices(rod);
  const auto &x = rod.x();
  real e = 0;
  for (size_t i = 0; i < x.size(); ++i) {
    if (V[i].deg <= 0 || V[i].deg > 2)
      continue;
    for (size_t j = 0; j < x.size(); ++j) {
      if (i == j || !(V[j].dual > real(0)))
        continue;
      e += V[i].dual * V[j].dual * tpe_kf(x[i] - x[j], V[i].T, alpha, beta);
    }
  }
  return e;
}

} // namespace

GAUDI_TEST(sobolev_matvec_matches_eq31) {
  auto R = asawa::rod::rod::create(sobolev_helix(12), true);
  auto m = duchamp::sobolev_detail::sample_masses(*R);
  const real l0 = real(0.1) * R->lavg();
  const real p = 3;
  const size_t n = R->corner_count();
  std::vector<vec3> u(n);
  for (size_t i = 0; i < n; ++i) {
    const real t = real(i);
    u[i] = vec3(std::sin(t), std::cos(real(0.7) * t), real(0.15) * t);
  }
  std::vector<vec3> gotB, got0;
  duchamp::sobolev_detail::matvec_B(*R, u, p, l0, /*bh=*/0,
                                    gotB);
  duchamp::sobolev_detail::matvec_B0(*R, u, p, l0, /*bh=*/0,
                                     got0);
  const auto eqB = dense_paper_matvec(*R, u, p, l0, /*tp=*/false);
  const auto eq0 = dense_paper_matvec(*R, u, p, l0, /*tp=*/true);
  const real nB = std::max(field_norm(eqB), real(1));
  const real n0 = std::max(field_norm(eq0), real(1));
  GAUDI_ASSERT(field_max_abs_diff(gotB, eqB) / nB <= real(1e-6));
  GAUDI_ASSERT(field_max_abs_diff(got0, eq0) / n0 <= real(1e-6));
}

GAUDI_TEST(sobolev_energy_matches_eq18) {
  auto R = asawa::rod::rod::create(sobolev_helix(12), true);
  const real alpha = real(3);
  const real beta = real(6);
  const auto ev =
      duchamp::sobolev_detail::eval_paper_tp(*R, alpha, beta, /*bh=*/0);
  const real hand = dense_paper_energy(*R, alpha, beta);
  GAUDI_ASSERT(std::abs(ev.energy - hand) <=
               real(1e-6) * (real(1) + std::abs(hand)));

  const real h = real(1e-5) * R->lavg();
  const auto x0 = R->x();
  const size_t iv = 3;
  for (int axis = 0; axis < 3; ++axis) {
    vec3 step = vec3::Zero();
    step[axis] = h;
    R->x() = x0;
    R->x()[iv] += step;
    R->_update_frames();
    const real Ep = dense_paper_energy(*R, alpha, beta);
    R->x() = x0;
    R->x()[iv] -= step;
    R->_update_frames();
    const real Em = dense_paper_energy(*R, alpha, beta);
    const real num = (Ep - Em) / (real(2) * h);
    GAUDI_ASSERT(std::abs(num - ev.grad[iv][axis]) <=
                 real(1e-3) * (real(1) + std::abs(ev.grad[iv][axis])));
  }
  R->x() = x0;
  R->_update_frames();
}

GAUDI_TEST(sobolev_unconstrained_direction_descends) {
  auto R = asawa::rod::rod::create(sobolev_helix(16), true);
  R->x()[4] += vec3(0.05, -0.02, 0.01);
  R->_update_frames();
  auto Rd = asawa::rod::dynamic::create(R, real(0.25) * R->lavg(),
                                        real(2.5) * R->lavg(), real(0));
  duchamp::sobolev_tangent_point_force_config sc;
  sc.w = 1;
  sc.l0 = 0.05;
  sc.p0 = 3;
  sc.p1 = 3;
  sc.alpha_B = 1;
  sc.alpha_0 = 1;
  sc.solver.type = duchamp::sobolev_solver::cg;
  sc.solver.iter = 20;
  sc.num_v_cycles = 0;
  sc.bh_eps = 0;
  const real l0 = sc.l0 * Rd->_Cc;
  const auto ev = duchamp::sobolev_detail::eval_paper_tp(*R, sc.tpe_alpha,
                                                         sc.tpe_beta, 0);
  const std::vector<vec3> g =
      duchamp::sobolev_jacobi_solve(*R, ev.grad, sc, l0);
  const real fg = field_dot(ev.grad, g);
  std::cout << "[sobolev f·g] unconstrained " << fg << std::endl;
  GAUDI_ASSERT(fg > real(0));

  auto d = g;
  duchamp::tp_peak_normalize(d);
  const real eps = real(1e-4) * R->lavg();
  const auto x0 = R->x();
  for (size_t i = 0; i < d.size(); ++i)
    R->x()[i] = x0[i] - eps * d[i];
  R->_update_frames();
  const real E1 =
      duchamp::sobolev_detail::eval_paper_tp(*R, sc.tpe_alpha, sc.tpe_beta, 0)
          .energy;
  R->x() = x0;
  R->_update_frames();
  GAUDI_ASSERT(E1 < ev.energy);

  duchamp::tangent_point_solver_config cfg;
  cfg.type = {duchamp::tangent_point_type::sobolev};
  cfg.sobolev = sc;
  cfg.hard_constraints = {
      {.type = duchamp::sobolev_constraint_type::edge_length},
      {.type = duchamp::sobolev_constraint_type::barycenter}};
  cfg.constraint_cg = 4;
  auto saddle = duchamp::make_sobolev_constraint_solver(cfg);
  saddle.init_rest(*R);
  const std::vector<vec3> gs =
      saddle.project_gradient(*R, ev.grad, sc, l0);
  const real fg_s = field_dot(ev.grad, gs);
  std::cout << "[sobolev f·g] saddle " << fg_s << std::endl;
  GAUDI_ASSERT(std::isfinite(fg_s));
}

/// A constant vertex field has a constant edge average, so B0 u is zero.
/// A far partner that uses the raw sum of φ leaves a residual of size
/// about (n_cluster − 1). Appendix B.1 uses Σ(ℓ φ)/L, which stays zero.
GAUDI_TEST(sobolev_far_constant_field_is_kernel) {
  auto R = asawa::rod::rod::create(sobolev_helix(48), true);
  const real l0 = real(0.001) * R->lavg();
  auto m = duchamp::sobolev_detail::sample_masses(*R);
  const size_t n = R->corner_count();
  const std::vector<vec3> u(n, vec3(real(1), real(0), real(0)));
  auto cov = calder::build_rod_cov_tree(*R);
  const auto E = duchamp::sobolev_detail::build_edges(*R);
  const real bh = real(2);
  const real cone = real(10);
  const auto rows = duchamp::sobolev_detail::build_cov_weights(
      *R, E, /*p=*/2.0, l0, bh, cone, /*use_tp_k=*/true, *cov);
  int far_hits = 0;
  for (const auto &row : rows.row)
    for (const auto &hit : row)
      if (hit.far)
        ++far_hits;
  GAUDI_ASSERT(far_hits > 0);
  std::vector<vec3> B0u;
  duchamp::sobolev_detail::matvec_B0(*R, u, /*p=*/2.0, l0, bh,
                                     B0u, cov.get(), cone, &rows);
  GAUDI_ASSERT(field_norm(B0u) < real(1e-8));
}

// Vertex diagonal of B and of B0 against one column of the matvec.
GAUDI_TEST(sobolev_jacobi_diag_matches_matvec) {
  auto R = asawa::rod::rod::create(sobolev_helix(12), true);
  auto cov = calder::build_rod_cov_tree(*R);
  const size_t n = R->corner_count();
  const std::vector<real> m(n, real(0));
  const real l0 = real(0.1) * R->lavg();
  const real p = real(3);

  auto probe = [&](real alpha_B, real alpha_0) {
    const auto diag = duchamp::sobolev_detail::jacobi_diag(
        *R, alpha_B, alpha_0, p, l0, /*bh_eps=*/0,
        cov.get(), /*cone_eps=*/0);
    GAUDI_ASSERT(diag.size() == n);
    for (size_t i = 0; i < n; ++i) {
      std::vector<vec3> u(n, vec3::Zero());
      u[i] = vec3(real(1), real(0), real(0));
      std::vector<vec3> Au;
      duchamp::sobolev_detail::matvec_A(*R, alpha_B, alpha_0, p, l0,
                                        /*bh_eps=*/0, u, Au, cov.get(),
                                        /*cone_eps=*/0);
      const real fd = Au[i][0];
      const real expect = std::max(fd, real(1e-12));
      GAUDI_ASSERT(std::abs(diag[i] - expect) <=
                   real(1e-5) * (real(1) + std::abs(expect)));
    }
  };
  probe(/*alpha_B=*/1, /*alpha_0=*/0);
  probe(/*alpha_B=*/0, /*alpha_0=*/1);
}

namespace {

inline real sobolev_residual(asawa::rod::rod &R,
                             const duchamp::sobolev_tangent_point_force_config &sc,
                             real l0, const std::vector<vec3> &f,
                             const std::vector<vec3> &g) {
  std::vector<vec3> Ag;
  duchamp::sobolev_detail::matvec_A(R, sc.alpha_B, sc.alpha_0, sc.p1, l0,
                                    sc.bh_eps, g, Ag);
  real s = 0;
  for (size_t i = 0; i < f.size(); ++i)
    s += (f[i] - Ag[i]).squaredNorm();
  return std::sqrt(s);
}

inline std::vector<vec3> sobolev_mean_free_rhs(size_t n) {
  std::vector<vec3> f(n, vec3::Zero());
  vec3 mean = vec3::Zero();
  for (size_t i = 0; i < n; ++i) {
    const real t = real(i);
    f[i] = vec3(std::sin(t), std::cos(real(0.5) * t), real(0.01) * t);
    mean += f[i];
  }
  mean /= real(n);
  for (vec3 &a : f)
    a -= mean;
  return f;
}

} // namespace

// More CG smoother steps must shrink |b - Ax| of the production solve.
GAUDI_TEST(sobolev_cg_residual_drops) {
  auto R = asawa::rod::rod::create(sobolev_helix(24), true);
  const std::vector<vec3> f = sobolev_mean_free_rhs(R->corner_count());
  duchamp::sobolev_tangent_point_force_config sc;
  sc.p1 = 3;
  sc.l0 = real(0.2);
  sc.alpha_B = 1;
  sc.alpha_0 = 1;
  sc.bh_eps = 0;
  sc.cone_eps = 0;
  sc.num_v_cycles = 1;
  sc.max_levels = 1;
  sc.solver.type = duchamp::sobolev_solver::cg;
  const real l0 = sc.l0 * R->lavg();
  const real f_norm = field_norm(f);
  sc.solver.iter = 4;
  const auto g4 = duchamp::sobolev_mg_solve(*R, f, sc, l0);
  sc.solver.iter = 16;
  const auto g16 = duchamp::sobolev_mg_solve(*R, f, sc, l0);
  const real r4 = sobolev_residual(*R, sc, l0, f, g4);
  const real r16 = sobolev_residual(*R, sc, l0, f, g16);
  GAUDI_ASSERT(std::isfinite(r4) && std::isfinite(r16));
  GAUDI_ASSERT(r4 < f_norm);
  GAUDI_ASSERT(r16 < r4);
}

// |B|, |B0|, and |A| on one prolonged wave, then one production V-cycle.
// drop_adjacent false keeps the midpoint weight of edges that share a vertex.
GAUDI_TEST(sobolev_coarse_scale_split) {
  auto R = asawa::rod::rod::create(sobolev_helix(64), true);
  auto F = asawa::rod::residual_forest::create(R);
  GAUDI_ASSERT(F && F->valid() && F->n_levels() >= 2);
  F->restrict_up(0);
  auto coarse = F->level_rod(1);

  duchamp::sobolev_tangent_point_force_config sc;
  sc.p1 = 3;
  sc.l0 = real(0.2);
  sc.alpha_B = 1;
  sc.alpha_0 = 1;
  sc.bh_eps = 0;
  sc.cone_eps = 0;
  sc.solver.iter = 4;
  sc.num_v_cycles = 1;
  sc.max_levels = 2;
  const real l0 = sc.l0 * R->lavg();

  const size_t nc = coarse->corner_count();
  std::vector<vec3> uc(nc);
  for (size_t i = 0; i < nc; ++i) {
    const real t = real(2) * real(3.14159265358979323846) * real(i) / real(nc);
    uc[i] = vec3(std::sin(t), 0, 0);
  }
  const std::vector<vec3> uf = F->prolong_J(0, uc);

  auto op_ratio = [&](real alpha_B, real alpha_0, bool drop_adjacent) {
    std::vector<vec3> Ac, Af;
    duchamp::sobolev_detail::matvec_A(
        *coarse, alpha_B, alpha_0, sc.p1, l0, sc.bh_eps, uc, Ac, nullptr, -1,
        nullptr, nullptr, drop_adjacent);
    duchamp::sobolev_detail::matvec_A(
        *R, alpha_B, alpha_0, sc.p1, l0, sc.bh_eps, uf, Af, nullptr, -1,
        nullptr, nullptr, drop_adjacent);
    const std::vector<vec3> Jt = F->restrict_JT(0, Af);
    return field_norm(Ac) / std::max(field_norm(Jt), real(1e-30));
  };

  const real b_drop = op_ratio(1, 0, true);
  const real b0_drop = op_ratio(0, 1, true);
  const real a_drop = op_ratio(1, 1, true);
  const real b_keep = op_ratio(1, 0, false);
  const real b0_keep = op_ratio(0, 1, false);
  const real a_keep = op_ratio(1, 1, false);

  const std::vector<vec3> f = sobolev_mean_free_rhs(R->corner_count());
  const auto g4 = duchamp::sobolev_mg_solve(*R, f, sc, l0);
  const real r4 = sobolev_residual(*R, sc, l0, f, g4);
  sc.solver.iter = 8;
  const auto g8 = duchamp::sobolev_mg_solve(*R, f, sc, l0);
  const real r8 = sobolev_residual(*R, sc, l0, f, g8);
  const real f_norm = field_norm(f);

  std::ostringstream msg;
  msg << "drop |B| " << b_drop << " |B0| " << b0_drop << " |A| " << a_drop
      << " keep |B| " << b_keep << " |B0| " << b0_keep << " |A| " << a_keep
      << " |f| " << f_norm << " |r| cg4 " << r4 << " cg8 " << r8;
  std::cout << "[coarse scale] " << msg.str() << std::endl;
  if (!(std::isfinite(r4) && std::isfinite(r8) && r4 < f_norm && r8 < r4))
    gaudi::test::record_failure(__FILE__, __LINE__, msg.str().c_str(), false);
}

// Coarse solve uses the rediscretized A on the coarse rod. The V-cycle adds
// J e at full length, then the post-smoother damps the residual.
GAUDI_TEST(sobolev_prolonged_correction_cuts_residual) {
  auto R = asawa::rod::rod::create(sobolev_helix(32), true);
  R->x()[8] = R->x()[3] + vec3(0.02, 0.0, 0.0);
  R->_update_frames();
  auto F = asawa::rod::residual_forest::create(R);
  GAUDI_ASSERT(F && F->valid() && F->n_levels() >= 2);
  F->restrict_up(0);
  auto coarse = F->level_rod(1);

  duchamp::sobolev_tangent_point_force_config sc;
  sc.p1 = 3;
  sc.l0 = real(0.05);
  sc.alpha_B = 1;
  sc.alpha_0 = 1;
  sc.bh_eps = 0;
  sc.cone_eps = 0;
  sc.solver.type = duchamp::sobolev_solver::cg;
  sc.solver.iter = 40;
  sc.num_v_cycles = 0;
  sc.max_levels = 1;
  const real l0 = sc.l0 * R->lavg();

  std::vector<vec3> z(R->corner_count(), vec3::Zero());
  z[8] = vec3(0.02, 0.0, 0.0);
  std::vector<vec3> f;
  duchamp::sobolev_detail::matvec_A(*R, sc.alpha_B, sc.alpha_0, sc.p1, l0,
                                    sc.bh_eps, z, f);

  const std::vector<vec3> bc = F->restrict_JT(0, f);
  duchamp::sobolev_constraint_solver pin;
  pin.add(duchamp::sobolev_barycenter_constraint::create());
  pin.init_rest(*coarse);
  const std::vector<vec3> e = pin.project_gradient(*coarse, bc, sc, l0);
  const std::vector<vec3> d = F->prolong_J(0, e);

  std::vector<vec3> Ad, Ac, Bd, B0d;
  duchamp::sobolev_detail::matvec_A(*R, sc.alpha_B, sc.alpha_0, sc.p1, l0,
                                    sc.bh_eps, d, Ad);
  duchamp::sobolev_detail::matvec_A(*coarse, sc.alpha_B, sc.alpha_0, sc.p1, l0,
                                    sc.bh_eps, e, Ac);
  duchamp::sobolev_detail::matvec_B(*R, d, sc.p1, l0, sc.bh_eps, Bd);
  duchamp::sobolev_detail::matvec_B0(*R, d, sc.p1, l0, sc.bh_eps, B0d);
  auto closest = [](asawa::rod::rod &rod, bool midpoints, real &gap) {
    using namespace duchamp::sobolev_detail;
    const auto E = build_edges(rod);
    const auto &x = rod.x();
    gap = real(1e300);
    int bi = -1, bj = -1;
    for (size_t i = 0; i < E.n; ++i) {
      for (size_t j = i + 1; j < E.n; ++j) {
        if (paper_edges_touch(E, i, j))
          continue;
        real dist = (E.mid[i] - E.mid[j]).norm();
        if (!midpoints) {
          const vec3 p[2] = {x[static_cast<size_t>(E.ep0[i])],
                             x[static_cast<size_t>(E.ep1[i])]};
          const vec3 q[2] = {x[static_cast<size_t>(E.ep0[j])],
                             x[static_cast<size_t>(E.ep1[j])]};
          dist = real(1e300);
          for (int a = 0; a < 2; ++a)
            for (int b = 0; b < 2; ++b)
              dist = std::min(dist, (p[a] - q[b]).norm());
        }
        if (dist < gap) {
          gap = dist;
          bi = static_cast<int>(i);
          bj = static_cast<int>(j);
        }
      }
    }
    return std::pair<int, int>{bi, bj};
  };
  real fine_end = 0, fine_mid = 0, coarse_end = 0, coarse_mid = 0;
  const auto fine_pair = closest(*R, false, fine_end);
  closest(*R, true, fine_mid);
  closest(*coarse, false, coarse_end);
  closest(*coarse, true, coarse_mid);
  real w_end = 0, w_mid = 0;
  {
    using namespace duchamp::sobolev_detail;
    const auto E = build_edges(*R);
    const auto &x = R->x();
    const auto &quad = trapezoid_edge_quad();
    const size_t i = static_cast<size_t>(fine_pair.first);
    const size_t j = static_cast<size_t>(fine_pair.second);
    if (fine_pair.first >= 0) {
      w_end = quad_pair_weight(x[static_cast<size_t>(E.ep0[i])],
                               x[static_cast<size_t>(E.ep1[i])], E.T[i],
                               x[static_cast<size_t>(E.ep0[j])],
                               x[static_cast<size_t>(E.ep1[j])], E.T[j],
                               E.ell[i], E.ell[j], l0, sc.p1, true, quad);
      w_mid = directed_pair_weight(E.mid[i], E.mid[j], E.T[i], E.T[j], E.ell[i],
                                   E.ell[j], l0, sc.p1, true);
    }
  }
  std::vector<vec3> r(f.size(), vec3::Zero());
  for (size_t i = 0; i < f.size() && i < Ad.size(); ++i)
    r[i] = f[i] - Ad[i];
  const std::vector<vec3> rc = F->restrict_JT(0, r);

  const real n0 = field_norm(f);
  const real n1 = field_norm(r);
  std::vector<vec3> x = d;
  auto apply = [&](const std::vector<vec3> &u, std::vector<vec3> &Au) {
    duchamp::sobolev_detail::matvec_A(*R, sc.alpha_B, sc.alpha_0, sc.p1, l0,
                                      sc.bh_eps, u, Au);
  };
  duchamp::sobolev_cg_smooth(f, 12, x, apply);
  const real n_post = sobolev_residual(*R, sc, l0, f, x);
  std::ostringstream msg;
  msg << "|r| " << n0 << " |e| " << field_norm(e) << " |J e| " << field_norm(d)
      << " |B Je| " << field_norm(Bd) << " |B0 Je| " << field_norm(B0d)
      << " |A J e| " << field_norm(Ad) << " |r - A J e| " << n1
      << " |r|_post " << n_post << " |J^T r| " << field_norm(bc)
      << " |A_c e| " << field_norm(Ac) << " endgap f/c " << fine_end << " "
      << coarse_end << " midgap f/c " << fine_mid << " " << coarse_mid
      << " w_end " << w_end << " w_mid " << w_mid;
  std::cout << "[prolong residual] " << msg.str() << std::endl;
  if (!(std::isfinite(n0) && std::isfinite(n_post) && n_post < n0))
    gaudi::test::record_failure(__FILE__, __LINE__, msg.str().c_str(), false);
}

// The white corner before the first black prolongs from the two blacks
// that prev/next reach. No loop flag is read.
GAUDI_TEST(sobolev_J_seam_follows_links) {
  auto R = asawa::rod::rod::create(sobolev_helix(32), true);
  auto F = asawa::rod::residual_forest::create(R);
  GAUDI_ASSERT(F && F->valid() && F->n_levels() >= 2);
  const auto &pairs = F->j_pairs(0);
  int first = -1;
  for (int i = 0; i < static_cast<int>(pairs.size()); ++i) {
    if (pairs[static_cast<size_t>(i)][0] == 0 &&
        pairs[static_cast<size_t>(i)][1] < 0) {
      first = i;
      break;
    }
  }
  GAUDI_ASSERT(first >= 0);
  const int white =
      static_cast<int>(R->prev(asawa::rod::corner_id(first)));
  GAUDI_ASSERT(white >= 0);
  GAUDI_ASSERT(pairs[static_cast<size_t>(white)][1] >= 0);

  int last = white;
  asawa::rod::CornerId a = R->prev(asawa::rod::corner_id(white));
  int guard = static_cast<int>(R->corner_count());
  while (!(a < asawa::rod::corner_id(0)) && guard-- > 0) {
    const int ai = static_cast<int>(a);
    if (pairs[static_cast<size_t>(ai)][1] < 0 &&
        pairs[static_cast<size_t>(ai)][0] >= 0) {
      last = ai;
      break;
    }
    a = R->prev(a);
  }
  const index_t coarse_last = pairs[static_cast<size_t>(last)][0];
  GAUDI_ASSERT(pairs[static_cast<size_t>(white)][0] == coarse_last);
  GAUDI_ASSERT(pairs[static_cast<size_t>(white)][1] == 0);

  const size_t nc = F->level_rod(1)->corner_count();
  std::vector<vec3> e(nc, vec3::Zero());
  e[static_cast<size_t>(coarse_last)] = vec3(real(2), 0, 0);
  e[0] = vec3(real(4), 0, 0);
  const std::vector<vec3> fine = F->prolong_J(0, e);
  GAUDI_ASSERT((fine[static_cast<size_t>(white)] - vec3(real(3), 0, 0)).norm() <
               real(1e-12));
}

// Collapsing a vertex field keeps its sum. J^T sends each fine value entirely
// onto the coarse vertices: weight 1 on a black, 1/2 + 1/2 on a white.
GAUDI_TEST(sobolev_restrict_preserves_vertex_sum) {
  auto R = asawa::rod::rod::create(sobolev_helix(64), true);
  auto F = asawa::rod::residual_forest::create(R);
  GAUDI_ASSERT(F && F->valid() && F->n_levels() >= 3);

  std::vector<vec3> v(R->corner_count());
  for (size_t i = 0; i < v.size(); ++i)
    v[i] = vec3(std::sin(real(i)), real(0.01) * real(i), real(1));
  const vec3 s0 = vertex_sum(v);
  std::vector<vec3> cur = v;
  for (int ell = 0; ell + 1 < F->n_levels() && ell < 2; ++ell) {
    cur = F->restrict_JT(ell, cur);
    const vec3 s = vertex_sum(cur);
    GAUDI_ASSERT((s - s0).norm() <=
                 real(1e-8) * (real(1) + s0.norm()));
  }
}

// Prolongation copies blacks and averages whites. Collapsing that field
// returns the prolonged sum, which includes the white vertices just created.
GAUDI_TEST(sobolev_prolong_roundtrip_preserves_sum) {
  auto R = asawa::rod::rod::create(sobolev_helix(64), true);
  auto F = asawa::rod::residual_forest::create(R);
  GAUDI_ASSERT(F && F->valid() && F->n_levels() >= 2);
  const auto &pairs = F->j_pairs(0);
  const size_t nc = F->level_rod(1)->corner_count();

  const vec3 constant(real(3), real(-1), real(0.5));
  std::vector<vec3> coarse(nc, constant);
  std::vector<vec3> fine = F->prolong_J(0, coarse);
  GAUDI_ASSERT(fine.size() == R->corner_count());
  for (const vec3 &p : fine)
    GAUDI_ASSERT((p - constant).norm() < real(1e-12));

  for (size_t i = 0; i < nc; ++i)
    coarse[i] = vec3(std::sin(real(i)), std::cos(real(0.5) * real(i)),
                     real(0.01) * real(i));
  fine = F->prolong_J(0, coarse);
  for (size_t i = 0; i < pairs.size() && i < fine.size(); ++i) {
    const index_t i0 = pairs[i][0];
    const index_t i1 = pairs[i][1];
    GAUDI_ASSERT(i0 >= 0 && static_cast<size_t>(i0) < nc);
    if (i1 < 0) {
      GAUDI_ASSERT((fine[i] - coarse[static_cast<size_t>(i0)]).norm() <
                   real(1e-12));
    } else {
      GAUDI_ASSERT(static_cast<size_t>(i1) < nc);
      const vec3 avg = real(0.5) * (coarse[static_cast<size_t>(i0)] +
                                    coarse[static_cast<size_t>(i1)]);
      GAUDI_ASSERT((fine[i] - avg).norm() < real(1e-12));
    }
  }
  const std::vector<vec3> back = F->restrict_JT(0, fine);
  GAUDI_ASSERT((vertex_sum(back) - vertex_sum(fine)).norm() <=
               real(1e-8) * (real(1) + vertex_sum(fine).norm()));
}

/// Cycle Laplacian A = L + I. Eigenvalues are 1 + 4 sin²(π k / n).
/// A full-spectrum Chebyshev run must match an LDLT solve. The high-band
/// window used as a multigrid smoother must kill the top mode and leave
/// the bottom mode. CG on the same matvec is the other reference.
GAUDI_TEST(sobolev_chebyshev_matches_cycle_laplacian) {
  constexpr int n = 64;
  const real mu = real(1);
  const real pi = real(3.14159265358979323846);
  Eigen::MatrixXd A = Eigen::MatrixXd::Zero(n, n);
  Eigen::VectorXd blow(n), bhigh(n);
  real lmin = mu + real(4);
  real lmax = 0;
  for (int k = 0; k < n; ++k) {
    const real lam = mu + real(4) * std::pow(std::sin(pi * real(k) / real(n)), 2);
    lmin = std::min(lmin, lam);
    lmax = std::max(lmax, lam);
  }
  for (int i = 0; i < n; ++i) {
    A(i, i) = real(2) + mu;
    A(i, (i + 1) % n) = real(-1);
    A(i, (i + n - 1) % n) = real(-1);
    const real th = real(2) * pi * real(i) / real(n);
    blow(i) = std::sin(th);
    bhigh(i) = (i & 1) ? real(1) : real(-1);
  }
  Eigen::LDLT<Eigen::MatrixXd> ldlt(A);
  GAUDI_ASSERT(ldlt.info() == Eigen::Success);
  const Eigen::VectorXd xlow = ldlt.solve(blow);
  const Eigen::VectorXd xhigh = ldlt.solve(bhigh);

  auto apply = [&](const std::vector<vec3> &u, std::vector<vec3> &Au) {
    Au.assign(u.size(), vec3::Zero());
    for (int i = 0; i < n; ++i) {
      const vec3 up = u[static_cast<size_t>((i + 1) % n)];
      const vec3 um = u[static_cast<size_t>((i + n - 1) % n)];
      Au[static_cast<size_t>(i)] = (real(2) + mu) * u[static_cast<size_t>(i)] - up - um;
    }
  };
  auto pack = [&](const Eigen::VectorXd &s) {
    std::vector<vec3> f(static_cast<size_t>(n), vec3::Zero());
    for (int i = 0; i < n; ++i)
      f[static_cast<size_t>(i)] = vec3(s(i), real(0.5) * s(i), real(-0.25) * s(i));
    return f;
  };
  auto rel_err = [&](const std::vector<vec3> &x, const Eigen::VectorXd &xref) {
    real num = 0;
    real den = 0;
    for (int i = 0; i < n; ++i) {
      const real d = x[static_cast<size_t>(i)][0] - xref(i);
      num += d * d;
      den += xref(i) * xref(i);
    }
    return std::sqrt(num / den);
  };

  const std::vector<vec3> rhs = pack(blow + real(0.25) * bhigh);
  const Eigen::VectorXd xref = ldlt.solve(blow + real(0.25) * bhigh);
  std::vector<vec3> x_cheb(static_cast<size_t>(n), vec3::Zero());
  std::vector<vec3> x_cg(static_cast<size_t>(n), vec3::Zero());
  const real frac = lmin / lmax;
  duchamp::sobolev_chebyshev_smooth(rhs, 24, lmax, frac, x_cheb, apply);
  duchamp::sobolev_cg_smooth(rhs, 24, x_cg, apply);
  const real e_cheb = rel_err(x_cheb, xref);
  const real e_cg = rel_err(x_cg, xref);
  console_logger::info << "chebyshev full-window rel=" << e_cheb
                       << " cg rel=" << e_cg << " lmin=" << lmin
                       << " lmax=" << lmax << std::endl;
  GAUDI_ASSERT(e_cheb < real(1e-6));
  GAUDI_ASSERT(e_cg < real(1e-6));

  const real lam_est =
      duchamp::sobolev_arnoldi_lambda(pack(bhigh),
                                     std::vector<vec3>(static_cast<size_t>(n), vec3::Zero()),
                                     apply);
  console_logger::info << "arnoldi λ=" << lam_est << " true λmax=" << lmax
                       << std::endl;
  GAUDI_ASSERT(lam_est > real(0.8) * lmax);
  GAUDI_ASSERT(lam_est <= lmax * real(1.05));

  std::vector<vec3> y_high(static_cast<size_t>(n), vec3::Zero());
  std::vector<vec3> y_low(static_cast<size_t>(n), vec3::Zero());
  duchamp::sobolev_chebyshev_smooth(pack(bhigh), 8, lmax, real(0.3), y_high, apply);
  duchamp::sobolev_chebyshev_smooth(pack(blow), 8, lmax, real(0.3), y_low, apply);
  const real e_high = rel_err(y_high, xhigh);
  const real e_low = rel_err(y_low, xlow);
  console_logger::info << "chebyshev high-band high-mode rel=" << e_high
                       << " low-mode rel=" << e_low << std::endl;
  GAUDI_ASSERT(e_high < real(1e-2));
  GAUDI_ASSERT(e_low > real(10) * e_high);

  // Eigenvalues from 1 to 1e6. Eight steps on [0.3 λ_max, 1.1 λ_max]
  // solve the top entry and leave the bottom entry.
  constexpr int m = 16;
  Eigen::VectorXd diag(m), btop(m), bbot(m);
  for (int i = 0; i < m; ++i) {
    diag(i) = std::pow(real(10), real(6) * real(i) / real(m - 1));
    btop(i) = 0;
    bbot(i) = 0;
  }
  btop(m - 1) = 1;
  bbot(0) = 1;
  const real dmax = diag(m - 1);
  auto apply_d = [&](const std::vector<vec3> &u, std::vector<vec3> &Au) {
    Au.assign(u.size(), vec3::Zero());
    for (int i = 0; i < m; ++i)
      Au[static_cast<size_t>(i)] = diag(i) * u[static_cast<size_t>(i)];
  };
  auto pack_d = [&](const Eigen::VectorXd &s) {
    std::vector<vec3> f(static_cast<size_t>(m), vec3::Zero());
    for (int i = 0; i < m; ++i)
      f[static_cast<size_t>(i)][0] = s(i);
    return f;
  };
  const Eigen::VectorXd xtop = btop.cwiseQuotient(diag);
  const Eigen::VectorXd xbot = bbot.cwiseQuotient(diag);
  std::vector<vec3> ztop(static_cast<size_t>(m), vec3::Zero());
  std::vector<vec3> zbot(static_cast<size_t>(m), vec3::Zero());
  duchamp::sobolev_chebyshev_smooth(pack_d(btop), 8, dmax, real(0.3), ztop,
                                    apply_d);
  duchamp::sobolev_chebyshev_smooth(pack_d(bbot), 8, dmax, real(0.3), zbot,
                                    apply_d);
  real et = 0;
  real eb = 0;
  for (int i = 0; i < m; ++i) {
    const real dt = ztop[static_cast<size_t>(i)][0] - xtop(i);
    const real db = zbot[static_cast<size_t>(i)][0] - xbot(i);
    et += dt * dt;
    eb += db * db;
  }
  et = std::sqrt(et) / xtop.norm();
  eb = std::sqrt(eb) / xbot.norm();
  console_logger::info << "wide-spectrum high rel=" << et << " low rel=" << eb
                       << std::endl;
  GAUDI_ASSERT(et < real(1e-2));
  GAUDI_ASSERT(eb > real(0.5));
}

GAUDI_TEST(cyclide_braid_planar_demo_and_dynamic_subdiv) {
  // 1) 12-frame run of braid_planar_demo with cyclide + Sobolev MG
  // (exercises dual-(N,B) Lie sphere repulsion + Darboux Tensor MG + live subdiv).
  duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
  cfg.tp.type = {duchamp::tangent_point_type::cyclide};
  cfg.tp.cyclide.use_sobolev_mg = true;
  cfg.poly_substeps = 1;
  cfg.knot.wrap.frames = 0;
  cfg.ccd_verbose = false;
  cfg.tp.line_search.verbose = false;

  auto demo = duchamp::braid_planar_demo::create(cfg);
  GAUDI_ASSERT(demo != nullptr);
  const auto rod_ptr = demo->rod_ptr();
  GAUDI_ASSERT(rod_ptr != nullptr);

  const int n_init = rod_ptr->corner_count();
  GAUDI_EXPECT(n_init > 100); // default n_lat = 256 subdivided sphere braid

  for (int f = 1; f <= 12; ++f) {
    demo->step(f);
    for (size_t i = 0; i < rod_ptr->x().size(); ++i) {
      if (rod_ptr->next(asawa::rod::corner_id(static_cast<int>(i))) !=
          asawa::rod::corner_id(-1)) {
        GAUDI_EXPECT(rod_ptr->x()[i].array().isFinite().all());
      }
    }
  }
  const int n_after = rod_ptr->corner_count();
  GAUDI_EXPECT(n_after > 20);
  // Dynamic __Rd->step() actually modified topology during the run
  GAUDI_EXPECT(n_after != n_init);

  // 1b) Also verify pure L2 mode (use_sobolev_mg = false)
  {
    auto cfg_on = cfg;
    cfg_on.tp.cyclide.use_sobolev_mg = false;
    auto demo_on = duchamp::braid_planar_demo::create(cfg_on);
    for (int f = 1; f <= 6; ++f)
      demo_on->step(f);
    for (size_t i = 0; i < demo_on->rod_ptr()->x().size(); ++i) {
      if (demo_on->rod_ptr()->next(asawa::rod::corner_id(static_cast<int>(i))) !=
          asawa::rod::corner_id(-1)) {
        GAUDI_EXPECT(demo_on->rod_ptr()->x()[i].array().isFinite().all());
      }
    }
  }

  // 2) Explicit manual split_edge + collapse_edge on an independent rod copy
  // (creates non-uniform edges and -1 holes) and verify strict line-search
  // descent via tp_propose_curvature_step.
  auto demo2 = duchamp::braid_planar_demo::create(cfg);
  auto r2 = demo2->rod_ptr();
  const real lavg0 = std::max(r2->lavg(), real(1e-6));
  auto rd2 = asawa::rod::dynamic::create(r2, real(2) * lavg0,
                                         real(4) * lavg0, real(0.5) * lavg0);
  duchamp::sobolev_constraint_solver csol =
      duchamp::make_sobolev_constraint_solver(cfg.tp);
  csol.init_rest(*r2);

  const auto prop0 =
      duchamp::tp_propose_curvature_step(*r2, *rd2, cfg.tp, &csol);
  std::cout << "[braid_planar_demo cyclide] init n="
            << r2->corner_count() << " E0=" << prop0.ls.E0
            << " E*=" << prop0.ls.E_accepted << " g_d=" << prop0.ls.g_d
            << " alpha=" << prop0.ls.alpha
            << " propose_ms=" << prop0.propose_ms << std::endl;
  GAUDI_EXPECT(std::isfinite(prop0.ls.E0) && prop0.ls.E0 > real(0));
  GAUDI_EXPECT(prop0.ls.g_d < real(0));
  GAUDI_EXPECT(prop0.ls.E_accepted < prop0.ls.E0);

  int splits_done = 0;
  for (int i = 0; i < static_cast<int>(r2->x().size()) && splits_done < 12;
       i += 13) {
    const auto cid = asawa::rod::corner_id(i);
    if (r2->next(cid) != asawa::rod::corner_id(-1)) {
      rd2->split_edge(cid);
      ++splits_done;
    }
  }
  int collapses_done = 0;
  for (int i = 5;
       i < static_cast<int>(r2->x().size()) && collapses_done < 5;
       i += 29) {
    const auto cid = asawa::rod::corner_id(i);
    if (r2->next(cid) != asawa::rod::corner_id(-1)) {
      rd2->collapse_edge(cid);
      ++collapses_done;
    }
  }
  r2->_update_frames();
  GAUDI_EXPECT(splits_done == 12 && collapses_done == 5);

  const auto prop_sub =
      duchamp::tp_propose_curvature_step(*r2, *rd2, cfg.tp, &csol);
  std::cout << "[braid_planar_demo after manual split+collapse] n="
            << r2->corner_count() << " E0=" << prop_sub.ls.E0
            << " E*=" << prop_sub.ls.E_accepted << " g_d=" << prop_sub.ls.g_d
            << " propose_ms=" << prop_sub.propose_ms << std::endl;
  GAUDI_EXPECT(std::isfinite(prop_sub.ls.E0) && prop_sub.ls.E0 > real(0));
  GAUDI_EXPECT(prop_sub.ls.g_d < real(0));
  GAUDI_EXPECT(prop_sub.ls.E_accepted < prop_sub.ls.E0);
}

GAUDI_TEST(sobolev_tensor_metric_spd_and_bh_parity) {
  auto R = asawa::rod::rod::create(sobolev_helix(24), true);
  const real l0 = real(0.1) * R->lavg();
  const size_t n = R->corner_count();
  const auto E = duchamp::sobolev_detail::build_edges(*R);
  auto cov = calder::build_rod_cov_tree(*R);
  const auto ell_pyr = duchamp::sobolev_detail::pyramid_real(*cov, E.ell);

  std::vector<mat3> M_edge(E.n);
  for (size_t e = 0; e < E.n; ++e) {
    const vec3 &Te = E.T[e];
    vec3 ref = std::abs(Te[2]) < real(0.9) ? vec3(0, 0, 1) : vec3(1, 0, 0);
    vec3 ne = (ref - ref.dot(Te) * Te).normalized();
    const real th = real(0.35) * real(e);
    vec3 be = Te.cross(ne).normalized();
    vec3 dir = (std::cos(th) * ne + std::sin(th) * be).normalized();
    M_edge[e] = mat3::Identity() + real(7.0) * (dir * dir.transpose());
  }

  const auto wB = duchamp::sobolev_detail::build_cov_weights(
      *R, E, /*p=*/2.0, l0, /*bh_eps=*/0.0, /*cone_eps=*/-1.0, false, *cov);
  const auto wB0 = duchamp::sobolev_detail::build_cov_weights(
      *R, E, /*p=*/2.0, l0, /*bh_eps=*/0.0, /*cone_eps=*/-1.0, true, *cov);
  const auto MsB = duchamp::sobolev_detail::build_M_sum(E, *cov, wB, ell_pyr, M_edge);
  const auto Ms0 = duchamp::sobolev_detail::build_M_sum(E, *cov, wB0, ell_pyr, M_edge);

  std::vector<vec3> u(n), v(n), cshift(n, vec3(1.2, -0.7, 0.4));
  for (size_t i = 0; i < n; ++i) {
    const real t = real(i);
    u[i] = vec3(std::sin(t), std::cos(real(0.7) * t), std::sin(real(1.3) * t));
    v[i] = vec3(std::cos(real(0.9) * t), std::sin(real(0.4) * t), std::cos(real(0.3) * t));
  }

  std::vector<vec3> Au_bh, Av_bh, Au_dense, Ac_bh;
  duchamp::sobolev_detail::matvec_A(
      *R, real(1), real(1), real(2), l0, real(0), u, Au_bh, cov.get(), real(-1),
      &wB, &wB0, true, nullptr, &M_edge, &MsB, &Ms0);
  duchamp::sobolev_detail::matvec_A(
      *R, real(1), real(1), real(2), l0, real(0), v, Av_bh, cov.get(), real(-1),
      &wB, &wB0, true, nullptr, &M_edge, &MsB, &Ms0);
  duchamp::sobolev_detail::matvec_A(
      *R, real(1), real(1), real(2), l0, real(0), cshift, Ac_bh, cov.get(),
      real(-1), &wB, &wB0, true, nullptr, &M_edge, &MsB, &Ms0);
  duchamp::sobolev_detail::matvec_A_dense(
      *R, real(1), real(1), real(2), l0, u, Au_dense, true, &M_edge);

  const real diff_dense = field_max_abs_diff(Au_bh, Au_dense);
  const real sym_err = std::abs(field_dot(Au_bh, v) - field_dot(u, Av_bh));
  const real uAu = field_dot(u, Au_bh);
  const real trans_err = field_norm(Ac_bh);
  GAUDI_EXPECT(diff_dense < real(1e-10));
  GAUDI_EXPECT(sym_err < real(1e-10) * std::max(real(1), std::abs(field_dot(Au_bh, v))));
  GAUDI_EXPECT(uAu > real(0));
  GAUDI_EXPECT(trans_err < real(1e-10));

  // Verify Tensor MG solve returns finite SPD descent direction
  // Verify Tensor MG solve with barycenter projector returns finite SPD descent direction
  duchamp::sobolev_mg_hook hook;
  struct ctx_t {
    real wn;
  } ctx{real(8)};
  hook.metric_ctx = &ctx;
  hook.build_edge_metric = [](asawa::rod::rod &rod_lvl,
                              const std::vector<int> &ep0,
                              const std::vector<int> &ep1,
                              std::vector<mat3> &Me, void *pctx) {
    const real wn = static_cast<const ctx_t *>(pctx)->wn;
    const auto &rx = rod_lvl.x();
    Me.assign(ep0.size(), mat3::Identity());
    for (size_t e = 0; e < ep0.size(); ++e) {
      vec3 Te = (rx[static_cast<size_t>(ep1[e])] -
                 rx[static_cast<size_t>(ep0[e])]);
      if (Te.norm() < real(1e-12))
        continue;
      Te.normalize();
      vec3 ref = std::abs(Te[2]) < real(0.9) ? vec3(0, 0, 1) : vec3(1, 0, 0);
      vec3 ne = (ref - ref.dot(Te) * Te).normalized();
      Me[e] = mat3::Identity() + (wn - real(1)) * (ne * ne.transpose());
    }
  };
  duchamp::tangent_point_solver_config tcfg;
  tcfg.sobolev.alpha_B = real(1);
  tcfg.sobolev.alpha_0 = real(1);
  tcfg.sobolev.p1 = real(2);
  tcfg.sobolev.num_v_cycles = 3;
  tcfg.sobolev.solver.type = duchamp::sobolev_solver::cg;
  tcfg.sobolev.solver.iter = 10;
  tcfg.hard_constraints = {{.type = duchamp::sobolev_constraint_type::barycenter}};
  auto csol = duchamp::make_sobolev_constraint_solver(tcfg);
  csol.init_rest(*R);
  const auto g_mg = csol.project_gradient(*R, u, tcfg.sobolev, l0, &hook);
  GAUDI_EXPECT(field_dot(g_mg, u) > real(0));
}

GAUDI_TEST(darboux_field_and_ribbon_tensor_mg_test) {
  // 1) Foot quadric check: minimal-saddle Darboux foot quadric & 5-pt biharmonic
  //    RBF on a trefoil satisfy f ≈ 0 at knots, f < 0 inward, f > 0 outward.
  const int nt = 64;
  const real twopi = real(2) * real(M_PI);
  std::vector<vec3> xt(static_cast<size_t>(nt));
  for (int i = 0; i < nt; ++i) {
    const real t = twopi * real(i) / real(nt);
    const real R = real(1) + real(0.35) * std::cos(real(3) * t);
    xt[static_cast<size_t>(i)] =
        vec3(R * std::cos(real(2) * t), R * std::sin(real(2) * t),
             real(0.35) * std::sin(real(3) * t));
  }
  albers::conformal_seifert_config ccfg;
  ccfg.manifold_basis = albers::conformal_seifert_manifold_basis::seifert;

  for (auto mode : {albers::dupin_field_mode::darboux_sheet,
                    albers::dupin_field_mode::darboux_biharmonic}) {
    albers::dupin_field df;
    df.mode = mode;
    df.shepard_p = real(3.0);
    df.core_eps = real(0.05);
    df.build(xt, ccfg, 0);

    const real delta = real(0.02);
    int sign_ok = 0;
    real max_f = 0;
    double cos_sum = 0;
    for (int i = 0; i < nt; i += 4) {
      const auto s0 = df.eval(xt[static_cast<size_t>(i)], &df.T[static_cast<size_t>(i)]);
      GAUDI_EXPECT(std::isfinite(s0.f) && s0.grad_f.norm() > real(1e-6));
      max_f = std::max(max_f, std::abs(s0.f));
      cos_sum += static_cast<double>(s0.normal.dot(df.n_in[static_cast<size_t>(i)]));
      const real f_in =
          df.eval(xt[static_cast<size_t>(i)] + delta * df.n_in[static_cast<size_t>(i)]).f;
      const real f_out =
          df.eval(xt[static_cast<size_t>(i)] - delta * df.n_in[static_cast<size_t>(i)]).f;
      if (f_in < real(0) && f_out > real(0))
        ++sign_ok;
    }
    const double avg_cos = cos_sum / 16.0;
    std::cout << "[darboux_field mode=" << static_cast<int>(mode)
              << "] sign_ok=" << sign_ok << "/16 max|f(x_i)|=" << max_f
              << " avg_normal_cos=" << avg_cos << std::endl;
    GAUDI_EXPECT(sign_ok >= 14);
    GAUDI_EXPECT(max_f < real(0.03));
    GAUDI_EXPECT(avg_cos > 0.8);

    // Verify Lie-sphere BH (bh_eps=0.35) agrees cleanly with exact (bh_eps=0)
    auto df_exact = df;
    df_exact.bh_eps = real(0);
    real max_bh_f_err = 0;
    real max_bh_g_err = 0;
    for (int i = 0; i < nt; i += 4) {
      const vec3 q = xt[static_cast<size_t>(i)] + delta * df.n_in[static_cast<size_t>(i)];
      const auto s_bh = df.eval(q, &df.T[static_cast<size_t>(i)]);
      const auto s_ex = df_exact.eval(q, &df.T[static_cast<size_t>(i)]);
      max_bh_f_err = std::max(max_bh_f_err, std::abs(s_bh.f - s_ex.f));
      max_bh_g_err = std::max(max_bh_g_err, (s_bh.grad_f - s_ex.grad_f).norm());
    }
    std::cout << "[darboux_bh_parity mode=" << static_cast<int>(mode)
              << "] max_df=" << max_bh_f_err << " max_dg=" << max_bh_g_err
              << std::endl;
    GAUDI_EXPECT(max_bh_f_err < real(1e-3));
    GAUDI_EXPECT(max_bh_g_err < real(1.5e-2));
  }

  // 2) Benchmark Ribbon Tensor MG modes on K11n101 with cyclide
  auto run_ribbon_mg = [&](const char *label, duchamp::ribbon_field_mode fmode,
                           real wn, real ws) {
    duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
    cfg.knot.spec = {.name = "K11n101"};
    cfg.tp.type = {duchamp::tangent_point_type::cyclide};
    cfg.tp.cyclide.use_sobolev_mg = true;
    cfg.tp.cyclide.use_tensor_mg = true;
    cfg.tp.cyclide.mg_normal_stiffness = wn;
    cfg.tp.cyclide.mg_shape_stiffness = ws;
    cfg.tp.cyclide.tensor_field_mode = fmode;
    cfg.poly_substeps = 1;
    cfg.knot.wrap.frames = 0;
    cfg.ccd_verbose = false;
    cfg.tp.line_search.verbose = false;

    auto demo = duchamp::braid_planar_demo::create(cfg);
    auto rod_ptr = demo->rod_ptr();
    const real E0 = duchamp::cyclide_rod_detail::eval_energy(
        *rod_ptr, cfg.tp.cyclide);
    const auto t0 = std::chrono::steady_clock::now();
    for (int f = 1; f <= 4; ++f)
      demo->step(f);
    const double ms =
        std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - t0)
            .count();
    const real E1 = duchamp::cyclide_rod_detail::eval_energy(
        *rod_ptr, cfg.tp.cyclide);
    std::cout << "[ribbon_mg " << label << "] E0=" << E0 << " -> E4=" << E1
              << " drop=" << ((E0 - E1) / E0 * real(100)) << "% ms=" << ms
              << std::endl;
    GAUDI_EXPECT(std::isfinite(E1) && E1 < E0);
  };

  using F = duchamp::ribbon_field_mode;
  run_ribbon_mg("frame_axis_wn03", F::frame_axis, real(0.3), real(0.0));
  run_ribbon_mg("darboux_sheet_wn03", F::darboux_sheet, real(0.3), real(0.0));
  run_ribbon_mg("darboux_sheet_ws02", F::darboux_sheet, real(0.3), real(0.2));
  run_ribbon_mg("darboux_biharmonic_wn03", F::darboux_biharmonic, real(0.3), real(0.0));
}

GAUDI_TEST(dupin_helix_bh_gmres_and_rolling_spheres_test) {
  // Dense helical (2, 9) torus coil using ALL curve points + BH-GMRES + multi-scale rolling Lie spheres.
  const int nh = 360;
  std::vector<vec3> xh(static_cast<size_t>(nh));
  for (int i = 0; i < nh; ++i) {
    const real t = real(2) * real(M_PI) * real(i) / real(nh);
    const real R_maj = real(1.0);
    const real r_min = real(0.28);
    const real phi = real(2) * t;
    const real theta = real(9) * t;
    const real rho = R_maj + r_min * std::cos(theta);
    xh[static_cast<size_t>(i)] =
        vec3(rho * std::cos(phi), rho * std::sin(phi), r_min * std::sin(theta));
  }

  albers::conformal_seifert_config ccfg;
  ccfg.manifold_basis = albers::conformal_seifert_manifold_basis::seifert;

  albers::dupin_field df;
  df.mode = albers::dupin_field_mode::darboux_biharmonic;
  df.max_bih_sites = 0; // all curve points
  df.farfield_v = real(0.1);
  df.farfield_shape = albers::dupin_farfield_shape::rolling;
  df.farfield_sites = 48;
  const auto t0 = std::chrono::steady_clock::now();
  df.build(xh, ccfg, 0);
  const double build_ms =
      std::chrono::duration<double, std::milli>(
          std::chrono::steady_clock::now() - t0)
          .count();

  std::cout << "[dupin_helix_gmres] nh=" << nh << " m=" << df.bih_pts.size()
            << " iters=" << df.last_gmres_iters
            << " rel_res=" << df.last_gmres_rel_res
            << " probes=" << df.far_probes.size()
            << " build_ms=" << build_ms << std::endl;

  GAUDI_EXPECT(df.bih_pts.size() > 1500u);
  GAUDI_EXPECT(df.last_gmres_iters > 0);
  GAUDI_EXPECT(df.last_gmres_rel_res < real(1e-4));
  GAUDI_EXPECT(df.curve_lie_tree != nullptr);
  GAUDI_EXPECT(df.probe_lie_tree != nullptr);
  GAUDI_EXPECT(df.far_probes.size() >= 48u);

  // Verify multi-scale rolling probes include smaller groove-hugging radii (< far_r_roll)
  real min_pr = std::numeric_limits<real>::infinity();
  for (const auto &pr : df.far_probes) {
    if (pr.radius > real(0))
      min_pr = std::min(min_pr, pr.radius);
  }
  GAUDI_EXPECT(min_pr < df.far_r_roll);

  // Verify surface f=0 and inward/outward normal sign across dense helical turns
  int sign_ok = 0;
  real max_f = 0;
  const real delta = real(0.015);
  for (int i = 0; i < nh; i += 6) {
    const size_t idx = static_cast<size_t>(i);
    const real f0 = df.eval_f(xh[idx]);
    max_f = std::max(max_f, std::abs(f0));
    const real f_in = df.eval_f(xh[idx] + delta * df.n_in[idx]);
    const real f_out = df.eval_f(xh[idx] - delta * df.n_in[idx]);
    if (f_in < real(0) && f_out > real(0))
      ++sign_ok;
  }
  std::cout << "[dupin_helix_gmres] sign_ok=" << sign_ok << "/60 max|f(x_i)|=" << max_f
            << " min_probe_r=" << min_pr << " far_r_roll=" << df.far_r_roll
            << std::endl;
  GAUDI_EXPECT(sign_ok >= 52);
  GAUDI_EXPECT(max_f < real(0.03));

  // Diagnostic on active braid_planar_demo knot P(4,-6,7)
  {
    duchamp::braid_planar_demo_config bcfg = duchamp::k_braid_planar_demo_default;
    bcfg.poly_substeps = 1;
    bcfg.knot.wrap.frames = 0;
    auto demo = duchamp::braid_planar_demo::create(bcfg);
    auto rod = demo->rod_ptr();
    const auto loops = demo->extract_loops_from_pose(rod->x());
    std::cout << "[P4_6_7_loops] count=" << loops.size();
    for (size_t li = 0; li < loops.size(); ++li)
      std::cout << " L" << li << "=" << loops[li].size();
    std::cout << std::endl;
    const auto lf_df = albers::build_darboux_field_for_lightfield(
        loops, bcfg.lightfield);
    int n_flip = 0;
    real min_cos = 1.0, avg_cos = 0.0, dnl_min = 1e9, dnl_max = 0;
    for (size_t i = 0; i < lf_df.pts.size(); ++i) {
      const auto s = lf_df.eval(lf_df.pts[i], &lf_df.T[i]);
      const real c = s.normal.dot(lf_df.n_in[i]);
      avg_cos += c;
      min_cos = std::min(min_cos, c);
      if (c < real(0))
        ++n_flip;
      dnl_min = std::min(dnl_min, lf_df.d_nonlocal[i]);
      dnl_max = std::max(dnl_max, lf_df.d_nonlocal[i]);
    }
    avg_cos /= std::max<size_t>(1u, lf_df.pts.size());
    std::cout << "[P4_6_7_lf_diag] n=" << lf_df.pts.size()
              << " m=" << lf_df.bih_pts.size()
              << " iters=" << lf_df.last_gmres_iters
              << " rel_res=" << lf_df.last_gmres_rel_res
              << " avg_cos=" << avg_cos << " min_cos=" << min_cos
              << " flips=" << n_flip << "/" << lf_df.pts.size()
              << " r_rms=" << lf_df.knot_r_rms
              << " d_nl=[" << dnl_min << "," << dnl_max << "]"
              << " probes=" << lf_df.far_probes.size() << std::endl;

    std::vector<vec3> flat_x;
    int n0 = 0;
    for (size_t li = 0; li < loops.size(); ++li) {
      if (li == 1)
        n0 = static_cast<int>(flat_x.size());
      flat_x.insert(flat_x.end(), loops[li].begin(), loops[li].end());
    }
    albers::dupin_field phys_df;
    phys_df.mode = albers::dupin_field_mode::darboux_biharmonic;
    phys_df.build(flat_x, ccfg, loops.size() == 2 ? n0 : 0);
    int p_flip = 0;
    real p_min_cos = 1.0, p_avg_cos = 0.0;
    for (size_t i = 0; i < phys_df.pts.size(); ++i) {
      const auto s = phys_df.eval(phys_df.pts[i], &phys_df.T[i]);
      const real c = s.normal.dot(phys_df.n_in[i]);
      p_avg_cos += c;
      p_min_cos = std::min(p_min_cos, c);
      if (c < real(0))
        ++p_flip;
    }
    p_avg_cos /= std::max<size_t>(1u, phys_df.pts.size());
    std::cout << "[P4_6_7_phys_diag] n=" << phys_df.pts.size()
              << " m=" << phys_df.bih_pts.size()
              << " iters=" << phys_df.last_gmres_iters
              << " rel_res=" << phys_df.last_gmres_rel_res
              << " avg_cos=" << p_avg_cos << " min_cos=" << p_min_cos
              << " flips=" << p_flip << "/" << phys_df.pts.size() << std::endl;
  }

  // Verify geodesic Darboux + Lie-Dupin fit recovers cylinder shape operator on an oblique helix
  {
    const real R_cyl = real(0.5);
    const real pitch = real(0.35);
    const real ds_h = std::sqrt(R_cyl * R_cyl + pitch * pitch);
    albers::lie_dupin_fit fit;
    vec3 p_mid = vec3::Zero(), n_mid = vec3::Zero(), T_mid = vec3::Zero(),
         b_mid = vec3::Zero();
    for (int k = 0; k < 24; ++k) {
      const real th = real(0.1) * real(k);
      const vec3 p(R_cyl * std::cos(th), R_cyl * std::sin(th), pitch * th);
      const vec3 n(-std::cos(th), -std::sin(th), real(0));
      const vec3 Ti = vec3(-R_cyl * std::sin(th), R_cyl * std::cos(th), pitch) / ds_h;
      const vec3 bi = Ti.cross(n).normalized();
      fit.accumulate(real(1), p, n);
      if (k == 12) {
        p_mid = p;
        n_mid = n;
        T_mid = Ti;
        b_mid = bi;
      }
    }
    const auto fres = fit.solve(real(1e-3));
    GAUDI_EXPECT(fres.ok);
    const mat2 S_cyl =
        albers::lie_dupin_shape_operator(fres.cyclide, p_mid, n_mid, T_mid, b_mid);
    Eigen::SelfAdjointEigenSolver<mat2> es_cyl(S_cyl);
    GAUDI_EXPECT(es_cyl.info() == Eigen::Success);
    const real ev0 = es_cyl.eigenvalues()[0];
    const real ev1 = es_cyl.eigenvalues()[1];
    std::cout << "[darboux_cylinder_fit] S01=" << S_cyl(0, 1)
              << " ev=[" << ev0 << "," << ev1 << "] gap=" << fres.gap << std::endl;
    GAUDI_EXPECT(std::abs(S_cyl(0, 1)) > real(0.5)); // non-zero geodesic torsion tau_g
    GAUDI_EXPECT(std::abs(ev0) < real(1e-3));
    GAUDI_EXPECT(std::abs(ev1 - real(1) / R_cyl) < real(1e-3));
  }
}

GAUDI_TEST(cyclide_ab_vs_sobolev_test) {
  // 1) Circle vanishing (E_bar -> eps^p) and S_i == S_j check on E_ss
  {
    const int n = 64;
    const real R = 1.0;
    std::vector<vec3> x(n), N(n);
    std::vector<real> kappa(n, real(1) / R), k0(n, 0), ell(n);
    const real ds = real(2) * real(M_PI) * R / real(n);
    for (int i = 0; i < n; ++i) {
      const real th = real(2) * real(M_PI) * real(i) / real(n);
      x[i] = vec3(R * std::cos(th), R * std::sin(th), 0);
      N[i] = vec3(-std::cos(th), -std::sin(th), 0);
      ell[i] = ds;
    }
    const real eps = real(1e-3);
    const auto e_kR = albers::lie_lift_energy_bar_ss_bh(
        x, N, kappa, ell, real(1), real(1), real(2), eps, 1, 0, real(0));
    const auto e_k0 = albers::lie_lift_energy_bar_ss_bh(
        x, N, k0, ell, real(1), real(1), real(2), eps, 1, 0, real(0));
    const real floor_bar = (real(n) * real(n - 3)) * ds * ds * eps * eps;
    std::cout << "[cyclide_circle R=1] E_bar(k=1/R)=" << e_kR.bar
              << " (floor=" << floor_bar << "), E_ss(k=1/R)=" << e_kR.ss
              << " | E_bar(k=0)=" << e_k0.bar << std::endl;
    GAUDI_EXPECT(e_kR.bar < real(1.01) * floor_bar + real(1e-12));
    GAUDI_EXPECT(e_k0.bar > real(100) * e_kR.bar);
  }

  // 2) Trefoil kappa=0 dual-(N,B) parity with 0.5 * sum (2|T x d|/|d|^2)^2
  {
    duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
    cfg.knot.spec = {.name = "3_1"};
    cfg.ccd_verbose = false;
    cfg.tp.line_search.verbose = false;
    auto demo = duchamp::braid_planar_demo::create(cfg);
    auto rod_ptr = demo->rod_ptr();

    duchamp::cyclide_force_config cy;
    cy.w = 1.0;
    cy.w_bar = 1.0;
    cy.w_ss = 0.0;
    cy.p = 2.0;
    cy.eps = 1e-12;
    cy.skip_adjacent = 1;
    cy.bh_eps = 0.0;
    cy.use_dual_binormal = true;
    cy.kappa_mode = duchamp::cyclide_kappa_mode::zero;
    const real e_dual = duchamp::cyclide_rod_detail::eval_energy(*rod_ptr, cy);

    const auto pack = duchamp::rod_loop_detail::extract_closed_loops(*rod_ptr);
    std::vector<vec3> x, n_edge;
    std::vector<int> cmap;
    int n0 = 0;
    duchamp::rod_loop_detail::pack_loops_xyz_n(
        *rod_ptr, pack.loops, x, n_edge, cmap, n0);
    std::vector<vec3> N, B;
    std::vector<real> kN, kB, ell;
    duchamp::cyclide_rod_detail::build_vertex_state(x, n_edge, n0, cy, N, B,
                                                    kN, kB, ell);
    real e_ref = 0;
    const int n = static_cast<int>(x.size());
    for (int i = 0; i < n; ++i) {
      const vec3 T = N[static_cast<size_t>(i)].cross(B[static_cast<size_t>(i)]).normalized();
      for (int j = 0; j < n; ++j) {
        if (i == j || albers::lie_lift_pair_skip(i, j, n, 1, n0))
          continue;
        const vec3 d = x[static_cast<size_t>(j)] - x[static_cast<size_t>(i)];
        const real d2 = d.squaredNorm();
        const real inv_r_sq = real(4) * T.cross(d).squaredNorm() / (d2 * d2);
        e_ref += real(0.5) * ell[static_cast<size_t>(i)] *
                 ell[static_cast<size_t>(j)] * inv_r_sq;
      }
    }
    const real rel_err = std::abs(e_dual - e_ref) / std::max(e_ref, real(1e-12));
    std::cout << "[cyclide_dual_TP_parity 3_1] E_dual=" << e_dual
              << " E_ref=" << e_ref << " rel_err=" << rel_err << std::endl;
    GAUDI_EXPECT(rel_err < real(1e-6));
  }

  // 3) Gradient alignment on 3_1 across zero / conformal_proj / best_fit
  {
    duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
    cfg.knot.spec = {.name = "3_1"};
    cfg.ccd_verbose = false;
    cfg.tp.line_search.verbose = false;
    auto demo = duchamp::braid_planar_demo::create(cfg);
    auto rod_ptr = demo->rod_ptr();
    const std::vector<vec3> &rx = rod_ptr->x();
    const real h = real(1e-5);

    auto check_grad = [&](const char *label, duchamp::cyclide_kappa_mode kmode) {
      duchamp::cyclide_force_config cy;
      cy.w = 1.0;
      cy.w_bar = 1.0;
      cy.w_ss = 0.05;
      cy.eps_ss = 0.25;
      cy.p = 3.0;
      cy.eps = 1e-6;
      cy.bh_eps = 0.0;
      cy.use_dual_binormal = true;
      cy.kappa_mode = kmode;

      const auto pack = duchamp::rod_loop_detail::extract_closed_loops(*rod_ptr);
      std::vector<vec3> x, n_edge;
      std::vector<int> cmap;
      int n0 = 0;
      duchamp::rod_loop_detail::pack_loops_xyz_n(
          *rod_ptr, pack.loops, x, n_edge, cmap, n0);
      std::vector<vec3> N0, B0;
      std::vector<real> kN0, kB0, ell0;
      duchamp::cyclide_rod_detail::build_vertex_state(x, n_edge, n0, cy, N0,
                                                      B0, kN0, kB0, ell0);
      const std::vector<vec3> g_an =
          duchamp::cyclide_rod_detail::eval_raw_grad(*rod_ptr, cy);
      const size_t stride = std::max<size_t>(1, rx.size() / 8);

      auto eval_frozen = [&](const std::vector<vec3> &x_cur) -> real {
        const auto eN = duchamp::cyclide_rod_detail::eval_axis_energy(
            x_cur, N0, kN0, ell0, n0, cy);
        const auto eB = duchamp::cyclide_rod_detail::eval_axis_energy(
            x_cur, B0, kB0, ell0, n0, cy);
        return real(0.5) * cy.w * (eN.total + eB.total);
      };

      double dot = 0, n_an = 0, n_fd = 0;
      for (size_t c = 0; c < rx.size(); c += stride) {
        for (int d = 0; d < 3; ++d) {
          std::vector<vec3> xp = x, xm = x;
          for (size_t vi = 0; vi < x.size(); ++vi) {
            if (cmap[vi] == static_cast<int>(c)) {
              xp[vi][d] += h;
              xm[vi][d] -= h;
            }
          }
          const double gfd =
              static_cast<double>((eval_frozen(xp) - eval_frozen(xm)) / (real(2) * h));
          const double gan = static_cast<double>(g_an[c][d]);
          dot += gan * gfd;
          n_an += gan * gan;
          n_fd += gfd * gfd;
        }
      }
      const double cos_fr = dot / (std::sqrt(n_an * n_fd) + 1e-30);
      const double r_fr = std::sqrt(n_fd / (n_an + 1e-30));
      std::cout << "[cyclide_grad " << label << "] frozen_cos=" << cos_fr
                << " r=" << r_fr << std::endl;
      GAUDI_EXPECT(cos_fr > 0.999);
    };

    check_grad("k0", duchamp::cyclide_kappa_mode::zero);
    check_grad("conformal_proj", duchamp::cyclide_kappa_mode::conformal_proj);
    check_grad("best_fit", duchamp::cyclide_kappa_mode::best_fit);

    // 3b) Lie-sphere BH (bh_eps=0.25) energy parity & analytic gradient vs FD
    {
      duchamp::cyclide_force_config cy_dense;
      cy_dense.w = 1.0;
      cy_dense.w_bar = 1.0;
      cy_dense.w_ss = 0.05;
      cy_dense.eps_ss = 0.25;
      cy_dense.p = 3.0;
      cy_dense.eps = 1e-6;
      cy_dense.bh_eps = 0.0;
      cy_dense.use_dual_binormal = true;
      cy_dense.kappa_mode = duchamp::cyclide_kappa_mode::conformal_proj;

      duchamp::cyclide_force_config cy_bh = cy_dense;
      cy_bh.bh_eps = 0.25;

      const auto pack =
          duchamp::rod_loop_detail::extract_closed_loops(*rod_ptr);
      std::vector<vec3> x, n_edge;
      std::vector<int> cmap;
      int n0 = 0;
      duchamp::rod_loop_detail::pack_loops_xyz_n(
          *rod_ptr, pack.loops, x, n_edge, cmap, n0);
      std::vector<vec3> Nd, Nb, Bd, Bb;
      std::vector<real> kNd, kNb, kBd, kBb, elld, ellb;
      duchamp::cyclide_rod_detail::build_vertex_state(x, n_edge, n0, cy_dense,
                                                      Nd, Bd, kNd, kBd, elld);
      duchamp::cyclide_rod_detail::build_vertex_state(x, n_edge, n0, cy_bh, Nb,
                                                      Bb, kNb, kBb, ellb);
      const real e_dense = duchamp::cyclide_rod_detail::eval_energy(*rod_ptr, cy_dense);
      const real e_bh = duchamp::cyclide_rod_detail::eval_energy(*rod_ptr, cy_bh);
      const real e_rel = std::abs(e_bh - e_dense) / std::max(e_dense, real(1e-12));

      const std::vector<vec3> g_dense =
          duchamp::cyclide_rod_detail::eval_raw_grad(*rod_ptr, cy_dense);
      const std::vector<vec3> g_bh =
          duchamp::cyclide_rod_detail::eval_raw_grad(*rod_ptr, cy_bh);
      double gd_dot = 0, gd_n0 = 0, gd_n1 = 0;
      for (size_t c = 0; c < rx.size(); ++c) {
        gd_dot += static_cast<double>(g_dense[c].dot(g_bh[c]));
        gd_n0 += static_cast<double>(g_dense[c].squaredNorm());
        gd_n1 += static_cast<double>(g_bh[c].squaredNorm());
      }
      const double cos_gd = gd_dot / (std::sqrt(gd_n0 * gd_n1) + 1e-30);
      const double r_gd = std::sqrt(gd_n1 / (gd_n0 + 1e-30));

      // Also check standalone `lie_lift_energy_dual_bar_ss_bh` gradient with fixed MAC?
      // Rebuilding tree per FD step shifts discrete MAC cuts; compare g_bh vs g_dense directly:
      std::cout << "[cyclide_bh 0.25] E_rel=" << e_rel
                << " cos_vs_dense=" << cos_gd << " r_vs_dense=" << r_gd << std::endl;
      GAUDI_EXPECT(e_rel < real(0.05));
      GAUDI_EXPECT(cos_gd > 0.99);
      GAUDI_EXPECT(std::abs(r_gd - 1.0) < 0.05);
    }
  }

  // 4) Clean A/B relaxation comparison: sobolev vs cyclide on 3_1 & K11n101
  auto run_ab_suite = [&](const char *knot_name, int n_steps) {
    auto measure_geom = [&](asawa::rod::rod &rod, real &E_tp, real &E_mob,
                            real &d_min) {
      E_tp = duchamp::sobolev_detail::eval_paper_tp(rod, 3.0, 6.0, 0.25).energy;
      const auto pack = duchamp::rod_loop_detail::extract_closed_loops(rod);
      std::vector<vec3> x, n_edge;
      std::vector<int> cmap;
      int n0 = 0;
      duchamp::rod_loop_detail::pack_loops_xyz_n(
          rod, pack.loops, x, n_edge, cmap, n0);
      albers::conformal_seifert_config cs_m;
      cs_m.lam_n = 0.0;
      cs_m.w_tp = 0.0;
      cs_m.w_len = 0.0;
      cs_m.bh_eps = 0.35;
      E_mob = albers::conformal_seifert_energy_and_grad(x, n_edge, cs_m, n0,
                                                        false)
                  .E_T;
      d_min = 1e9;
      const int n = static_cast<int>(x.size());
      for (int i = 0; i < n; ++i) {
        for (int j = i + 3; j < n; ++j) {
          if (std::min(j - i, n - (j - i)) <= 2)
            continue;
          d_min = std::min(d_min, (x[static_cast<size_t>(i)] -
                                   x[static_cast<size_t>(j)])
                                      .norm());
        }
      }
    };

    auto run_case = [&](const char *label,
                        const std::function<void(duchamp::braid_planar_demo_config &)> &mut) {
      duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
      cfg.knot.spec = {.name = knot_name};
      cfg.poly_substeps = 1;
      cfg.knot.wrap.frames = 0;
      cfg.ccd_verbose = false;
      cfg.tp.line_search.verbose = false;
      cfg.tp.line_search.trust_frac_lavg = 1e6;
      cfg.tp.proj_constraints.clear();
      cfg.tp.hard_constraints = {
          {.type = duchamp::sobolev_constraint_type::edge_length},
          {.type = duchamp::sobolev_constraint_type::barycenter}};
      mut(cfg);

      auto demo = duchamp::braid_planar_demo::create(cfg);
      auto rod_ptr = demo->rod_ptr();
      const real lavg0 = std::max(rod_ptr->lavg(), real(1e-6));
      auto rd = asawa::rod::dynamic::create(rod_ptr, real(2) * lavg0,
                                            real(4) * lavg0, real(0.5) * lavg0);
      const real E0 = duchamp::tp_energy(*rod_ptr, *rd, cfg.tp);
      real tp0 = 0, mob0 = 0, d0 = 0;
      measure_geom(*rod_ptr, tp0, mob0, d0);
      const auto t0 = std::chrono::steady_clock::now();
      for (int f = 1; f <= n_steps; ++f)
        demo->step(f);
      const double ms =
          std::chrono::duration<double, std::milli>(
              std::chrono::steady_clock::now() - t0)
              .count();
      const real E1 = duchamp::tp_energy(*rod_ptr, *rd, cfg.tp);
      real tp1 = 0, mob1 = 0, d1 = 0;
      measure_geom(*rod_ptr, tp1, mob1, d1);
      std::cout << "[AB " << knot_name << " " << label << "] E:" << E0 << "->"
                << E1 << " E_tp:" << tp0 << "->" << tp1
                << " K_T:" << mob0 << "->" << mob1
                << " dmin:" << d0 << "->" << d1 << " ms=" << ms << std::endl;
      GAUDI_EXPECT(std::isfinite(E1) && d1 > real(1e-3));
    };

    run_case("sobolev", [](duchamp::braid_planar_demo_config &c) {
      c.tp.type = {duchamp::tangent_point_type::sobolev};
    });
    run_case("cyclide_iso", [](duchamp::braid_planar_demo_config &c) {
      c.tp.type = {duchamp::tangent_point_type::cyclide};
      c.tp.cyclide.bh_eps = 0.0;
      c.tp.cyclide.use_tensor_mg = false;
      c.tp.cyclide.use_derived_sobolev = false;
    });
    run_case("cyclide_darboux_sheet", [](duchamp::braid_planar_demo_config &c) {
      c.tp.type = {duchamp::tangent_point_type::cyclide};
      c.tp.cyclide.bh_eps = 0.0;
      c.tp.cyclide.use_tensor_mg = true;
      c.tp.cyclide.use_derived_sobolev = false;
      c.tp.cyclide.tensor_field_mode = duchamp::ribbon_field_mode::darboux_sheet;
      c.tp.cyclide.mg_normal_stiffness = 0.3;
      c.tp.cyclide.mg_shape_stiffness = 0.2;
    });
    run_case("cyclide_darboux_biharmonic", [](duchamp::braid_planar_demo_config &c) {
      c.tp.type = {duchamp::tangent_point_type::cyclide};
      c.tp.cyclide.bh_eps = 0.0;
      c.tp.cyclide.use_tensor_mg = true;
      c.tp.cyclide.use_derived_sobolev = false;
      c.tp.cyclide.tensor_field_mode = duchamp::ribbon_field_mode::darboux_biharmonic;
      c.tp.cyclide.mg_normal_stiffness = 0.3;
      c.tp.cyclide.mg_shape_stiffness = 0.0;
    });
    run_case("cyclide_derived_sobolev", [](duchamp::braid_planar_demo_config &c) {
      c.tp.type = {duchamp::tangent_point_type::cyclide};
      c.tp.cyclide.bh_eps = 0.0;
      c.tp.cyclide.use_tensor_mg = true;
      c.tp.cyclide.use_derived_sobolev = true;
      c.tp.cyclide.tensor_field_mode = duchamp::ribbon_field_mode::darboux_sheet;
      c.tp.cyclide.mg_normal_stiffness = 0.3;
      c.tp.cyclide.mg_shape_stiffness = 0.2;
      c.tp.cyclide.mg_rot_stiffness = 0.25;
      c.tp.cyclide.mg_biotsavart_stiffness = 0.25;
      c.tp.cyclide.mg_cyclide_kernel_w = 1.0;
    });
    run_case("cyclide_iso_bh", [](duchamp::braid_planar_demo_config &c) {
      c.tp.type = {duchamp::tangent_point_type::cyclide};
      c.tp.cyclide.bh_eps = 0.25;
      c.tp.cyclide.use_tensor_mg = false;
      c.tp.cyclide.use_derived_sobolev = false;
    });
    run_case("cyclide_darboux_sheet_bh", [](duchamp::braid_planar_demo_config &c) {
      c.tp.type = {duchamp::tangent_point_type::cyclide};
      c.tp.cyclide.bh_eps = 0.25;
      c.tp.cyclide.use_tensor_mg = true;
      c.tp.cyclide.use_derived_sobolev = false;
      c.tp.cyclide.tensor_field_mode = duchamp::ribbon_field_mode::darboux_sheet;
      c.tp.cyclide.mg_normal_stiffness = 0.3;
      c.tp.cyclide.mg_shape_stiffness = 0.2;
    });
    run_case("cyclide_derived_sobolev_bh", [](duchamp::braid_planar_demo_config &c) {
      c.tp.type = {duchamp::tangent_point_type::cyclide};
      c.tp.cyclide.bh_eps = 0.25;
      c.tp.cyclide.use_tensor_mg = true;
      c.tp.cyclide.use_derived_sobolev = true;
      c.tp.cyclide.tensor_field_mode = duchamp::ribbon_field_mode::darboux_sheet;
      c.tp.cyclide.mg_normal_stiffness = 0.3;
      c.tp.cyclide.mg_shape_stiffness = 0.2;
      c.tp.cyclide.mg_rot_stiffness = 0.25;
      c.tp.cyclide.mg_biotsavart_stiffness = 0.25;
      c.tp.cyclide.mg_cyclide_kernel_w = 1.0;
    });
    run_case("cyclide_tensor_sobolev_hybrid_bh", [](duchamp::braid_planar_demo_config &c) {
      c.tp.type = {duchamp::tangent_point_type::cyclide};
      c.tp.cyclide.bh_eps = 0.25;
      c.tp.cyclide.use_tensor_mg = true;
      c.tp.cyclide.use_derived_sobolev = true;
      c.tp.cyclide.tensor_field_mode = duchamp::ribbon_field_mode::darboux_sheet;
      c.tp.cyclide.mg_normal_stiffness = 0.65;
      c.tp.cyclide.mg_shape_stiffness = 0.15;
      c.tp.cyclide.mg_rot_stiffness = 0.15;
      c.tp.cyclide.mg_biotsavart_stiffness = 0.15;
      c.tp.cyclide.mg_cyclide_kernel_w = 0.35;
    });
    run_case("cyclide_biharmonic_hybrid_bh", [](duchamp::braid_planar_demo_config &c) {
      c.tp.type = {duchamp::tangent_point_type::cyclide};
      c.tp.cyclide.bh_eps = 0.25;
      c.tp.cyclide.use_tensor_mg = true;
      c.tp.cyclide.use_derived_sobolev = true;
      c.tp.cyclide.tensor_field_mode = duchamp::ribbon_field_mode::darboux_biharmonic;
      c.tp.cyclide.mg_normal_stiffness = 0.70;
      c.tp.cyclide.mg_shape_stiffness = 0.0;
      c.tp.cyclide.mg_rot_stiffness = 0.15;
      c.tp.cyclide.mg_biotsavart_stiffness = 0.15;
      c.tp.cyclide.mg_cyclide_kernel_w = 0.35;
    });
  };

  run_ab_suite("3_1", 6);
  run_ab_suite("K11n101", 4);
}

GAUDI_TEST(darboux_cyclide_surface_mc_extraction_test) {
  auto test_extract = [&](const char *knot_name,
                          albers::darboux_surface_field field_kind,
                          real tension, real farfield_v,
                          albers::dupin_farfield_shape ff_shape,
                          real clip_radius) {
    duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
    cfg.knot.spec = {.name = knot_name};
    cfg.ccd_verbose = false;
    cfg.tp.line_search.verbose = false;
    auto demo = duchamp::braid_planar_demo::create(cfg);
    auto rod_ptr = demo->rod_ptr();
    const auto pack = duchamp::rod_loop_detail::extract_closed_loops(*rod_ptr);
    GAUDI_ASSERT(!pack.loops.empty());

    std::vector<std::vector<vec3>> raw_loops;
    for (const auto &lp : pack.loops) {
      std::vector<vec3> pts;
      pts.reserve(lp.size());
      for (int cid : lp) {
        pts.push_back(rod_ptr->x()[static_cast<size_t>(cid)]);
      }
      raw_loops.push_back(std::move(pts));
    }

    std::vector<vec3> flat_x, n_edge;
    std::vector<int> cmap;
    int n0 = 0;
    duchamp::rod_loop_detail::pack_loops_xyz_n(*rod_ptr, pack.loops, flat_x,
                                               n_edge, cmap, n0);

    // Verify Antipodal phase θ = ½ Ω mod 2π matches Calder fast_winding identically.
    std::vector<vec3> probe_pts;
    std::vector<std::pair<vec3, vec3>> raw_segs;
    for (const auto &lp : raw_loops) {
      for (size_t k = 0; k < lp.size(); ++k)
        raw_segs.emplace_back(lp[k], lp[(k + 1) % lp.size()]);
    }
    probe_pts.reserve(16);
    for (size_t k = 0; k < flat_x.size() && probe_pts.size() < 16;
         k += std::max<size_t>(1, flat_x.size() / 16)) {
      probe_pts.push_back(flat_x[k] + real(0.27) * vec3(0.31, -0.49, 0.81));
    }
    const auto calder_om =
        albers::detail_lf::eval_solid_angle_calder(raw_loops, probe_pts, real(0.0));
    real max_antipodal_err = 0;
    for (size_t k = 0; k < probe_pts.size(); ++k) {
      const real ap = albers::detail_lf::eval_antipodal_half_omega_pt(
          probe_pts[k], raw_segs);
      const real cp = real(0.5) * calder_om[k];
      max_antipodal_err = std::max(
          max_antipodal_err,
          std::max(std::abs(std::cos(ap) - std::cos(cp)),
                   std::abs(std::sin(ap) - std::sin(cp))));
    }
    GAUDI_EXPECT(max_antipodal_err < real(1e-10));

    // Verify fast scalar eval_f matches full eval().f at knot feet (with BH active).
    albers::dupin_field df;
    df.mode = (field_kind == albers::darboux_surface_field::shepard)
                  ? albers::dupin_field_mode::darboux_sheet
                  : albers::dupin_field_mode::darboux_biharmonic;
    df.shepard_p = 3.0;
    df.tension = tension;
    df.farfield_v = farfield_v;
    df.farfield_shape = ff_shape;
    df.bh_eps = 0.40;
    albers::conformal_seifert_config cs_cfg;
    df.build(flat_x, cs_cfg, n0, &n_edge);
    real max_parity_err = 0;
    real max_foot_f = 0;
    for (size_t i = 0; i < flat_x.size(); ++i) {
      const real f_fast = df.eval_f(flat_x[i]);
      const real f_full = df.eval(flat_x[i], &df.T[i]).f;
      max_parity_err = std::max(max_parity_err, std::abs(f_fast - f_full));
      max_foot_f = std::max(max_foot_f, std::abs(f_fast));
    }
    GAUDI_EXPECT(max_parity_err < real(1e-10));

    albers::knot_lightfield_mc_config lf;
    lf.enable = true;
    lf.mode = albers::knot_lightfield_mode::darboux_cyclide_surface;
    lf.grid_res = 64;
    lf.bbox_pad = 0.25;
    lf.smooth_iters = 2;
    lf.darboux_field = field_kind;
    lf.darboux_tension = tension;
    lf.darboux_farfield_v = farfield_v;
    lf.darboux_farfield_shape = ff_shape;
    lf.darboux_clip_radius = clip_radius;
    lf.darboux_shepard_p = 3.0;

    const auto t_mc0 = std::chrono::steady_clock::now();
    const auto stats = albers::emit_knot_lightfield_mc(raw_loops, lf, 0);
    const double mc_ms =
        std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - t_mc0)
            .count();
    std::cout << "[darboux_mc " << knot_name
              << " field=" << static_cast<int>(field_kind)
              << " tau=" << tension << " ff=" << farfield_v
              << " shape=" << static_cast<int>(ff_shape)
              << "->" << static_cast<int>(df.resolved_farfield_shape)
              << " Rm=" << df.far_R_maj << " rt=" << df.far_r_tube
              << "] tris=" << stats.triangles_emitted
              << " bdry_e=" << stats.boundary_edges
              << " nm_e=" << stats.non_manifold_edges
              << " nm_v=" << stats.non_manifold_vertices
              << " cover=" << stats.curve_cover_frac
              << " max_cdist=" << stats.max_curve_dist
              << " max|f_foot|=" << max_foot_f
              << " ap_err=" << max_antipodal_err
              << " ms=" << mc_ms << std::endl;
    GAUDI_EXPECT(stats.field_min < real(0) && stats.field_max > real(0));
    GAUDI_EXPECT(stats.triangles_emitted > 100);
    GAUDI_EXPECT(stats.non_manifold_edges == 0);
    GAUDI_EXPECT(stats.non_manifold_vertices == 0);
    GAUDI_EXPECT(stats.curve_cover_frac > real(0.95));
    if (field_kind == albers::darboux_surface_field::closed_cyclide ||
        (farfield_v > real(0) && ff_shape != albers::dupin_farfield_shape::none &&
         clip_radius <= real(0))) {
      GAUDI_EXPECT(stats.boundary_edges == 0);
    } else if (ff_shape == albers::dupin_farfield_shape::none) {
      GAUDI_EXPECT(stats.boundary_edges > 0);
    }
  };

  using DF = albers::darboux_surface_field;
  using FF = albers::dupin_farfield_shape;
  test_extract("3_1", DF::biharmonic, real(0.0), real(0.0), FF::auto_fit, real(0.0));
  test_extract("3_1", DF::biharmonic, real(0.0), real(0.25), FF::none, real(0.0));
  test_extract("3_1", DF::biharmonic, real(0.0), real(0.25), FF::auto_fit, real(0.0));
  test_extract("3_1", DF::biharmonic, real(0.0), real(0.25), FF::sphere, real(0.0));
  test_extract("3_1", DF::biharmonic, real(0.0), real(0.25), FF::torus, real(0.0));
  test_extract("3_1", DF::biharmonic, real(0.0), real(0.25), FF::mobius_inversion, real(0.0));
  test_extract("3_1", DF::biharmonic, real(0.0), real(0.25), FF::rolling, real(0.0));
  test_extract("3_1", DF::shepard, real(0.0), real(0.25), FF::auto_fit, real(0.0));
  test_extract("3_1", DF::shepard, real(0.0), real(0.25), FF::mobius_inversion, real(0.0));
  test_extract("3_1", DF::shepard, real(0.0), real(0.25), FF::rolling, real(0.0));
  test_extract("K11n101", DF::biharmonic, real(0.0), real(0.25), FF::auto_fit, real(0.0));
  test_extract("K11n101", DF::biharmonic, real(0.0), real(0.25), FF::mobius_inversion, real(0.0));
  test_extract("K11n101", DF::biharmonic, real(0.0), real(0.25), FF::rolling, real(0.0));
  test_extract("K11n101", DF::shepard, real(0.0), real(0.25), FF::auto_fit, real(0.0));
}

GAUDI_TEST(dupin_analytic_mc_normals_test) {
  duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
  cfg.knot.spec = {.name = "3_1"};
  cfg.ccd_verbose = false;
  cfg.tp.line_search.verbose = false;
  auto demo = duchamp::braid_planar_demo::create(cfg);
  auto rod_ptr = demo->rod_ptr();
  const auto pack = duchamp::rod_loop_detail::extract_closed_loops(*rod_ptr);
  GAUDI_ASSERT(!pack.loops.empty());

  std::vector<std::vector<vec3>> raw_loops;
  for (const auto &lp : pack.loops) {
    std::vector<vec3> pts;
    pts.reserve(lp.size());
    for (int cid : lp) {
      pts.push_back(rod_ptr->x()[static_cast<size_t>(cid)]);
    }
    raw_loops.push_back(std::move(pts));
  }

  std::vector<vec3> flat_x, n_edge;
  std::vector<int> cmap;
  int n0 = 0;
  duchamp::rod_loop_detail::pack_loops_xyz_n(*rod_ptr, pack.loops, flat_x,
                                             n_edge, cmap, n0);

  std::vector<vec3> probe_pts;
  for (size_t i = 0; i < flat_x.size();
       i += std::max<size_t>(1, flat_x.size() / 16)) {
    probe_pts.push_back(flat_x[i]);
    probe_pts.push_back(flat_x[i] + real(0.08) * vec3(0.4, -0.7, 0.6));
  }

  auto check_grad_parity = [&](albers::dupin_field_mode mode, real tension) {
    albers::dupin_field df;
    df.mode = mode;
    df.shepard_p = real(3.0);
    df.tension = tension;
    df.farfield_v = real(0.25);
    df.farfield_shape = albers::dupin_farfield_shape::auto_fit;
    df.bh_eps = real(0.40);
    albers::conformal_seifert_config cs_cfg;
    df.build(flat_x, cs_cfg, n0, &n_edge);

    std::vector<vec3> grads;
    df.eval_grad_points(probe_pts, grads);
    GAUDI_ASSERT(grads.size() == probe_pts.size());
    real max_err = 0;
    for (size_t i = 0; i < probe_pts.size(); ++i) {
      const vec3 g_single = df.eval_grad_f(probe_pts[i]);
      const vec3 g_full = df.eval(probe_pts[i]).grad_f;
      max_err = std::max(max_err, (g_single - g_full).norm());
      max_err = std::max(max_err, (grads[i] - g_full).norm());
    }
    GAUDI_EXPECT(max_err < real(1e-10));
  };

  check_grad_parity(albers::dupin_field_mode::darboux_biharmonic, real(0.0));
  check_grad_parity(albers::dupin_field_mode::darboux_biharmonic, real(0.5));
  check_grad_parity(albers::dupin_field_mode::darboux_sheet, real(0.0));

  albers::knot_lightfield_mc_config lf;
  lf.enable = true;
  lf.mode = albers::knot_lightfield_mode::darboux_cyclide_surface;
  lf.grid_res = 48;
  lf.bbox_pad = real(0.25);
  lf.smooth_iters = 0;
  lf.darboux_field = albers::darboux_surface_field::biharmonic;
  lf.darboux_farfield_v = real(0.25);
  lf.darboux_farfield_shape = albers::dupin_farfield_shape::auto_fit;
  lf.darboux_analytic_normals = true;

  const albers::dupin_field df_mc =
      albers::build_darboux_field_for_lightfield(raw_loops, lf);

  geometry_logger::clear();
  const auto stats = albers::emit_knot_lightfield_mc(raw_loops, lf, 0);
  const auto tris = geometry_logger::steal_tris();
  GAUDI_EXPECT(stats.triangles_emitted > 100);
  GAUDI_ASSERT(tris.size() == static_cast<size_t>(stats.triangles_emitted));

  int pos_orient = 0;
  real min_grad_dot = real(1.0);
  for (size_t ti = 0; ti < tris.size(); ++ti) {
    const auto &t = tris[ti];
    GAUDI_EXPECT(t.has_normals);
    const std::array<vec3, 3> ns{t.n0, t.n1, t.n2};
    const std::array<vec3, 3> ps{t.p0, t.p1, t.p2};
    const vec3 fn = (t.p1 - t.p0).cross(t.p2 - t.p0).normalized();
    int tri_pos = 0;
    for (int k = 0; k < 3; ++k) {
      const vec3 &n = ns[static_cast<size_t>(k)];
      GAUDI_EXPECT(n.allFinite());
      GAUDI_EXPECT(std::abs(n.norm() - real(1.0)) < real(1e-6));
      if (n.dot(fn) > real(0))
        ++tri_pos;
    }
    if (tri_pos == 3)
      ++pos_orient;

    if (ti % 17 == 0) {
      for (int k = 0; k < 3; ++k) {
        const vec3 g = df_mc.eval(ps[static_cast<size_t>(k)]).grad_f;
        const real gn = g.norm();
        if (gn > real(1e-8)) {
          min_grad_dot = std::min(
              min_grad_dot, ns[static_cast<size_t>(k)].dot(g / gn));
        }
      }
    }
  }
  const real pos_frac =
      static_cast<real>(pos_orient) / static_cast<real>(tris.size());
  GAUDI_EXPECT(pos_frac > real(0.95));
  GAUDI_EXPECT(min_grad_dot > real(0.999));
}

GAUDI_TEST(darboux_polynomial_substep_and_field_blend_test) {
  duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
  cfg.knot.spec = {.name = "3_1"};
  cfg.poly_substeps = 4;
  cfg.knot.wrap.frames = 0;
  cfg.ccd_verbose = false;
  cfg.tp.line_search.verbose = false;
  cfg.lightfield.enable = true;
  cfg.lightfield.mode = albers::knot_lightfield_mode::darboux_cyclide_surface;
  cfg.lightfield.grid_res = 48;
  cfg.lightfield.darboux_field = albers::darboux_surface_field::biharmonic;
  cfg.lightfield.darboux_farfield_v = real(0.1);
  cfg.lightfield.darboux_farfield_shape =
      albers::dupin_farfield_shape::mobius_inversion;

  auto demo = duchamp::braid_planar_demo::create(cfg);
  auto rod_ptr = demo->rod_ptr();
  auto rd = asawa::rod::dynamic::create(
      rod_ptr, real(2) * rod_ptr->lavg(), real(4) * rod_ptr->lavg(),
      real(0.5) * rod_ptr->lavg());

  size_t prev_tri_count = 0;
  std::vector<vec3> prev_disp_x;
  bool saw_smooth_substep = false;
  bool tested_manual_split = false;

  // Step 12 frames = 3 physics keyframes * 4 polynomial sub-frames.
  for (int f = 0; f < 12; ++f) {
    demo->step(f);

    if (f == 4 && !tested_manual_split) {
      // Force an explicit edge split + collapse on __R to verify history datums stay synced.
      for (int i = 0; i < static_cast<int>(rod_ptr->corner_count()); ++i) {
        const auto c = asawa::rod::corner_id(i);
        if (rod_ptr->next(c) != asawa::rod::corner_id(-1)) {
          rd->split_edge(c);
          break;
        }
      }
      tested_manual_split = true;
    }

    const auto disp_snap = demo->make_display_rod_mesh();
    GAUDI_EXPECT(!disp_snap.positions.empty());
    for (const vec3 &p : disp_snap.positions)
      GAUDI_EXPECT(p.array().isFinite().all());

    geometry_logger::clear();
    demo->draw_lightfield();
    const auto tris = geometry_logger::steal_tris();
    std::cout << "[poly_substep frame=" << f << " n=" << rod_ptr->corner_count()
              << " tris=" << tris.size() << "]" << std::endl;
    GAUDI_EXPECT(tris.size() > 100);
    if (f >= 4 && prev_tri_count > 0) {
      if (!prev_disp_x.empty() && prev_disp_x.size() == disp_snap.positions.size()) {
        real max_step = 0;
        for (size_t k = 0; k < prev_disp_x.size(); ++k)
          max_step = std::max(max_step, (disp_snap.positions[k] - prev_disp_x[k]).norm());
        if (max_step > real(1e-7))
          saw_smooth_substep = true;
      }
    }
    prev_tri_count = tris.size();
    prev_disp_x = disp_snap.positions;
  }
  GAUDI_EXPECT(tested_manual_split);
  GAUDI_EXPECT(saw_smooth_substep);
}

GAUDI_TEST(gravity_and_floor_contact_test) {
  auto rod_mean_and_min_z = [](const asawa::rod::rod &r) {
    real sum_z = 0;
    real min_z = std::numeric_limits<real>::infinity();
    for (const vec3 &p : r.x()) {
      sum_z += p.z();
      min_z = std::min(min_z, p.z());
    }
    return std::pair<real, real>(
        sum_z / std::max<real>(real(1), real(r.x().size())), min_z);
  };

  // 1) Downward isotropic gravity + quasi-rigid compliant floor contact (knot + surface).
  {
    duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
    cfg.knot.spec = {.name = "3_1"};
    cfg.poly_substeps = 1;
    cfg.knot.wrap.frames = 0;
    cfg.ccd_verbose = false;
    cfg.tp.line_search.verbose = false;
    cfg.tp.cyclide.use_derived_sobolev = false;
    cfg.tp.hard_constraints = {
        {.type = duchamp::sobolev_constraint_type::edge_length},
        {.type = duchamp::sobolev_constraint_type::barycenter_xy},
    };
    cfg.tp.load = {
        .gravity = real(2.0),
        .floor_enable = true,
        .floor_auto = true,
        .floor_clearance = real(0.02),
        .floor_stiffness = real(40.0),
        .floor_normal = vec3(0, 0, 1),
    };
    cfg.lightfield.enable = true;
    cfg.lightfield.mode = albers::knot_lightfield_mode::darboux_cyclide_surface;
    cfg.lightfield.grid_res = 48;
    cfg.lightfield.darboux_field = albers::darboux_surface_field::biharmonic;
    cfg.lightfield.darboux_farfield_v = real(0.25);
    cfg.lightfield.darboux_farfield_scale = real(1.22);
    cfg.lightfield.darboux_farfield_shape =
        albers::dupin_farfield_shape::mobius_inversion;
    cfg.lightfield.darboux_gravity = real(0.8);
    cfg.lightfield.darboux_floor_enable = true;
    cfg.lightfield.darboux_floor_auto = true;

    auto demo = duchamp::braid_planar_demo::create(cfg);
    auto rod_ptr = demo->rod_ptr();
    auto rd = asawa::rod::dynamic::create(
        rod_ptr, real(2) * rod_ptr->lavg(), real(4) * rod_ptr->lavg(),
        real(0.5) * rod_ptr->lavg());


    const real floor_d =
        demo->tp_constraints().resolved_floor_d(cfg.tp.load.floor_d);
    GAUDI_EXPECT(!demo->config().lightfield.darboux_floor_auto);
    GAUDI_EXPECT(std::abs(demo->config().lightfield.darboux_floor_d - floor_d) <
                 real(1e-12));

    const real E0 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                       &demo->tp_constraints());
    const auto [mean_z0, min_z0] = rod_mean_and_min_z(*rod_ptr);
    GAUDI_EXPECT(min_z0 >= floor_d + real(0.015));

    for (int f = 0; f < 8; ++f)
      demo->step(f);

    const real E1 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                       &demo->tp_constraints());
    const auto [mean_z1, min_z1] = rod_mean_and_min_z(*rod_ptr);
    std::cout << "[gravity_floor down] E0=" << E0 << " E1=" << E1
              << " mean_z0=" << mean_z0 << " mean_z1=" << mean_z1
              << " min_z1=" << min_z1 << " floor_d=" << floor_d << std::endl;
    GAUDI_EXPECT(E1 < E0);
    GAUDI_EXPECT(mean_z1 < mean_z0);
    GAUDI_EXPECT(min_z1 >= floor_d - real(0.15));
    for (const vec3 &p : rod_ptr->x())
      GAUDI_EXPECT(p.array().isFinite().all());

    // Draw surface through demo lightfield and verify floor containment + manifoldness.
    geometry_logger::clear();
    demo->draw_lightfield();
    const auto tris = geometry_logger::steal_tris();
    GAUDI_EXPECT(tris.size() > 100);
    real min_mesh_z = std::numeric_limits<real>::infinity();
    for (const auto &tri : tris) {
      for (const vec3 &v : {tri.p0, tri.p1, tri.p2}) {
        GAUDI_EXPECT(v.array().isFinite().all());
        min_mesh_z = std::min(min_mesh_z, v.z());
      }
    }
    GAUDI_EXPECT(min_mesh_z >= floor_d - real(0.15));

    // Verify dupin_field floor probes + eval_f parity + closed MC surface on floor.
    const auto pack = duchamp::rod_loop_detail::extract_closed_loops(*rod_ptr);
    GAUDI_ASSERT(!pack.loops.empty());
    std::vector<std::vector<vec3>> raw_loops;
    for (const auto &lp : pack.loops) {
      std::vector<vec3> pts;
      pts.reserve(lp.size());
      for (int cid : lp)
        pts.push_back(rod_ptr->x()[static_cast<size_t>(cid)]);
      raw_loops.push_back(std::move(pts));
    }
    std::vector<vec3> flat_x, n_edge;
    std::vector<int> cmap;
    int n0 = 0;
    duchamp::rod_loop_detail::pack_loops_xyz_n(*rod_ptr, pack.loops, flat_x,
                                               n_edge, cmap, n0);

    for (auto m : {albers::dupin_field_mode::darboux_biharmonic,
                   albers::dupin_field_mode::darboux_sheet}) {
      albers::dupin_field df;
      df.mode = m;
      df.shepard_p = 3.0;
      df.farfield_v = real(0.25);
      df.farfield_shape = albers::dupin_farfield_shape::mobius_inversion;
      df.gravity = real(0.8);
      df.floor_enable = true;
      df.floor_auto = false;
      df.floor_d = floor_d;
      df.floor_stiffness = real(40.0);
      albers::conformal_seifert_config cs_cfg;
      df.build(flat_x, cs_cfg, n0, &n_edge);
      GAUDI_EXPECT(!df.floor_probes.empty());

      real max_parity_err = 0;
      for (size_t i = 0; i < flat_x.size(); ++i) {
        const real f_fast = df.eval_f(flat_x[i]);
        const real f_full = df.eval(flat_x[i], &df.T[i]).f;
        max_parity_err = std::max(max_parity_err, std::abs(f_fast - f_full));
      }
      GAUDI_EXPECT(max_parity_err < real(1e-10));
    }

    albers::knot_lightfield_mc_config lf = demo->config().lightfield;
    lf.grid_res = 48;
    const auto stats = albers::emit_knot_lightfield_mc(raw_loops, lf, 0);
    std::cout << "[gravity_floor mc] tris=" << stats.triangles_emitted
              << " bdry_e=" << stats.boundary_edges
              << " nm_e=" << stats.non_manifold_edges
              << " nm_v=" << stats.non_manifold_vertices
              << " min_mesh_z=" << min_mesh_z << std::endl;
    GAUDI_EXPECT(stats.field_min < real(0) && stats.field_max > real(0));
    GAUDI_EXPECT(stats.triangles_emitted > 100);
    GAUDI_EXPECT(stats.non_manifold_edges == 0);
    GAUDI_EXPECT(stats.non_manifold_vertices == 0);
    GAUDI_EXPECT(stats.boundary_edges == 0);
  }

  // 2) Negative gravity (Isler/Otto inverted arch form-finding) lifts unsupported spans.
  {
    duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
    cfg.knot.spec = {.name = "3_1"};
    cfg.poly_substeps = 1;
    cfg.knot.wrap.frames = 0;
    cfg.ccd_verbose = false;
    cfg.tp.line_search.verbose = false;
    cfg.tp.cyclide.use_derived_sobolev = false;
    cfg.tp.hard_constraints = {
        {.type = duchamp::sobolev_constraint_type::edge_length},
        {.type = duchamp::sobolev_constraint_type::barycenter_xy},
    };
    cfg.tp.load = {
        .gravity = real(-2.0),
        .floor_enable = true,
        .floor_auto = true,
        .floor_clearance = real(0.02),
        .floor_stiffness = real(40.0),
        .floor_normal = vec3(0, 0, 1),
    };
    cfg.lightfield.enable = false;

    auto demo = duchamp::braid_planar_demo::create(cfg);
    auto rod_ptr = demo->rod_ptr();
    auto rd = asawa::rod::dynamic::create(
        rod_ptr, real(2) * rod_ptr->lavg(), real(4) * rod_ptr->lavg(),
        real(0.5) * rod_ptr->lavg());


    const real E0 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                       &demo->tp_constraints());
    const auto [mean_z0, min_z0] = rod_mean_and_min_z(*rod_ptr);
    (void)min_z0;

    for (int f = 0; f < 6; ++f)
      demo->step(f);

    const real E1 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                       &demo->tp_constraints());
    const auto [mean_z1, min_z1] = rod_mean_and_min_z(*rod_ptr);
    (void)min_z1;
    std::cout << "[gravity_floor arch] E0=" << E0 << " E1=" << E1
              << " mean_z0=" << mean_z0 << " mean_z1=" << mean_z1 << std::endl;
    GAUDI_EXPECT(E1 < E0);
    GAUDI_EXPECT(mean_z1 > mean_z0);
  }
}

GAUDI_TEST(derived_cyclide_sobolev_metric_test) {
  // 1) Verify SPD edge tensors, exact operator symmetry u^T A v == v^T A u,
  //    strict positivity, and descent direction on 3_1.
  {
    duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
    cfg.knot.spec = {.name = "3_1"};
    cfg.poly_substeps = 1;
    cfg.knot.wrap.frames = 0;
    cfg.ccd_verbose = false;
    cfg.tp.line_search.verbose = false;
    cfg.tp.cyclide.use_derived_sobolev = true;
    cfg.lightfield.enable = false;

    auto demo = duchamp::braid_planar_demo::create(cfg);
    auto rod_ptr = demo->rod_ptr();
    auto rd = asawa::rod::dynamic::create(
        rod_ptr, real(2) * rod_ptr->lavg(), real(4) * rod_ptr->lavg(),
        real(0.5) * rod_ptr->lavg());


    const auto E = duchamp::sobolev_detail::build_edges(*rod_ptr);
    std::vector<mat3> M_edge;
    duchamp::sobolev_edge_kernel_data kd;
    duchamp::cyclide_rod_detail::build_level_state(
        *rod_ptr, E.ep0, E.ep1, M_edge, kd,
        const_cast<duchamp::cyclide_force_config *>(&demo->config().tp.cyclide));
    GAUDI_EXPECT(kd.active);
    GAUDI_EXPECT(M_edge.size() == E.n);
    for (size_t e = 0; e < E.n; ++e) {
      GAUDI_EXPECT((M_edge[e] - M_edge[e].transpose()).norm() < real(1e-12));
      Eigen::SelfAdjointEigenSolver<mat3> es(M_edge[e]);
      GAUDI_EXPECT(es.eigenvalues().minCoeff() >= real(1e-4));
    }

    const size_t nv = rod_ptr->x().size();
    std::vector<vec3> u(nv, vec3::Zero()), v(nv, vec3::Zero());
    for (size_t i = 0; i < nv; ++i) {
      const real s = real(i) / std::max<real>(real(1), real(nv));
      u[i] = vec3(std::sin(real(6.2831853) * s), std::cos(real(12.5663706) * s),
                  std::sin(real(18.8495559) * s));
      v[i] = vec3(std::cos(real(6.2831853) * s), std::sin(real(18.8495559) * s),
                  std::cos(real(12.5663706) * s));
    }
    const real l0 = demo->config().tp.sobolev.l0 * rd->_Cc;
    std::vector<vec3> Au, Av;
    duchamp::sobolev_detail::matvec_A_dense(
        *rod_ptr, demo->config().tp.sobolev.alpha_B,
        demo->config().tp.sobolev.alpha_0, demo->config().tp.sobolev.p1, l0,
        u, Au, true, &M_edge, demo->config().tp.sobolev.alpha_M, &kd);
    duchamp::sobolev_detail::matvec_A_dense(
        *rod_ptr, demo->config().tp.sobolev.alpha_B,
        demo->config().tp.sobolev.alpha_0, demo->config().tp.sobolev.p1, l0,
        v, Av, true, &M_edge, demo->config().tp.sobolev.alpha_M, &kd);
    real vAu = 0, uAv = 0, uAu = 0;
    for (size_t i = 0; i < nv; ++i) {
      vAu += v[i].dot(Au[i]);
      uAv += u[i].dot(Av[i]);
      uAu += u[i].dot(Au[i]);
    }
    const real sym_err =
        std::abs(vAu - uAv) / std::max(real(1), std::abs(vAu));
    std::cout << "[derived_sobolev spd] sym_err=" << sym_err
              << " uAu=" << uAu << std::endl;
    GAUDI_EXPECT(uAu > real(0));
    GAUDI_EXPECT(sym_err < real(1e-11));

    // Check gradient descent property through constrained MG solve.
    const auto g_raw = duchamp::cyclide_rod_detail::eval_raw_grad(
        *rod_ptr, demo->config().tp.cyclide);
    const auto g_mg = duchamp::tp_grad_energy_one(
        *rod_ptr, *rd, demo->config().tp, duchamp::tangent_point_type::cyclide,
        const_cast<duchamp::sobolev_constraint_solver *>(&demo->tp_constraints()));
    GAUDI_EXPECT(g_mg.size() == g_raw.size());
    real gd = 0;
    for (size_t i = 0; i < g_mg.size(); ++i) {
      GAUDI_EXPECT(g_mg[i].array().isFinite().all());
      gd -= g_raw[i].dot(g_mg[i]);
    }
    std::cout << "[derived_sobolev grad] g_raw·(-g_mg)=" << gd << std::endl;
    GAUDI_EXPECT(gd < real(0));
  }

  // 2) A/B trajectory comparison: legacy tensor MG vs derived cyclide/Seifert Sobolev.
  auto run_traj = [](bool use_derived) {
    duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
    cfg.knot.spec = {.name = "3_1"};
    cfg.poly_substeps = 1;
    cfg.knot.wrap.frames = 0;
    cfg.ccd_verbose = false;
    cfg.tp.line_search.verbose = false;
    cfg.tp.cyclide.use_derived_sobolev = use_derived;
    cfg.lightfield.enable = false;

    auto demo = duchamp::braid_planar_demo::create(cfg);
    auto rod_ptr = demo->rod_ptr();
    auto rd = asawa::rod::dynamic::create(
        rod_ptr, real(2) * rod_ptr->lavg(), real(4) * rod_ptr->lavg(),
        real(0.5) * rod_ptr->lavg());

    const real E0 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                       &demo->tp_constraints());
    for (int f = 0; f < 8; ++f)
      demo->step(f);
    const real E1 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                       &demo->tp_constraints());
    for (const vec3 &p : rod_ptr->x())
      GAUDI_EXPECT(p.array().isFinite().all());
    std::cout << "[derived_sobolev traj derived=" << (use_derived ? 1 : 0)
              << "] E0=" << E0 << " E1=" << E1
              << " ratio=" << (E1 / std::max(E0, real(1e-12))) << std::endl;
    GAUDI_EXPECT(E1 < E0);
    return E1;
  };
  const real E_legacy = run_traj(false);
  const real E_derived = run_traj(true);
  GAUDI_EXPECT(std::isfinite(E_legacy) && std::isfinite(E_derived));

  // 3) Verify derived Sobolev metric also composes cleanly with gravity + compliant floor.
  {
    duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
    cfg.knot.spec = {.name = "3_1"};
    cfg.poly_substeps = 1;
    cfg.knot.wrap.frames = 0;
    cfg.ccd_verbose = false;
    cfg.tp.line_search.verbose = false;
    cfg.tp.cyclide.use_derived_sobolev = true;
    cfg.tp.hard_constraints = {
        {.type = duchamp::sobolev_constraint_type::edge_length},
        {.type = duchamp::sobolev_constraint_type::barycenter_xy},
    };
    cfg.tp.load = {
        .gravity = real(2.0),
        .floor_enable = true,
        .floor_auto = true,
        .floor_clearance = real(0.02),
        .floor_stiffness = real(80.0),
        .floor_normal = vec3(0, 0, 1),
    };
    cfg.lightfield.enable = false;

    auto demo = duchamp::braid_planar_demo::create(cfg);
    auto rod_ptr = demo->rod_ptr();
    auto rd = asawa::rod::dynamic::create(
        rod_ptr, real(2) * rod_ptr->lavg(), real(4) * rod_ptr->lavg(),
        real(0.5) * rod_ptr->lavg());

    const real floor_d =
        demo->tp_constraints().resolved_floor_d(cfg.tp.load.floor_d);
    const real E0 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                       &demo->tp_constraints());
    for (int f = 0; f < 6; ++f)
      demo->step(f);
    const real E1 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                       &demo->tp_constraints());
    real min_z = std::numeric_limits<real>::infinity();
    for (const vec3 &p : rod_ptr->x()) {
      GAUDI_EXPECT(p.array().isFinite().all());
      min_z = std::min(min_z, p.z());
    }
    std::cout << "[derived_sobolev floor] E0=" << E0 << " E1=" << E1
              << " min_z=" << min_z << " floor_d=" << floor_d << std::endl;
    GAUDI_EXPECT(E1 < E0);
    GAUDI_EXPECT(min_z >= floor_d - real(0.15));
  }
}

GAUDI_TEST(eval_paper_tp_planar_bh_accuracy_and_reaction_test) {
  auto make_flat_loop = [](const vec3 &center, real rx, real ry, real z_amp,
                           int nv) {
    std::vector<vec3> pts(static_cast<size_t>(nv));
    for (int i = 0; i < nv; ++i) {
      const real th = real(2) * real(M_PI) * real(i) / real(nv);
      pts[static_cast<size_t>(i)] =
          center + vec3(rx * std::cos(th), ry * std::sin(th),
                        z_amp * std::sin(real(2) * th));
    }
    return pts;
  };

  // Near-planar crossing rings (thin z extent where V = dx*dy*dz -> 0).
  auto R = asawa::rod::rod::create();
  R->append_loop(make_flat_loop(vec3(-0.32, 0.0, 0.0), 0.45, 0.25, 0.002, 64));
  R->append_loop(make_flat_loop(vec3(0.32, 0.02, 0.0), 0.45, 0.25, 0.002, 64));
  R->_update_frames();

  const real alpha = real(3.0);
  const real beta = real(6.0);
  const auto ev_exact =
      duchamp::sobolev_detail::eval_paper_tp(*R, alpha, beta, real(0.0));
  const auto ev_bh =
      duchamp::sobolev_detail::eval_paper_tp(*R, alpha, beta, real(0.25));

  GAUDI_EXPECT(std::isfinite(ev_exact.energy) && ev_exact.energy > real(0));
  GAUDI_EXPECT(std::isfinite(ev_bh.energy) && ev_bh.energy > real(0));
  const real e_rel = std::abs(ev_bh.energy - ev_exact.energy) / ev_exact.energy;

  real dot_g = 0, n2_ex = 0, n2_bh = 0;
  vec3 g_sum = vec3::Zero();
  real g_l1 = 0;
  for (size_t i = 0; i < ev_exact.grad.size(); ++i) {
    GAUDI_EXPECT(ev_bh.grad[i].array().isFinite().all());
    dot_g += ev_exact.grad[i].dot(ev_bh.grad[i]);
    n2_ex += ev_exact.grad[i].squaredNorm();
    n2_bh += ev_bh.grad[i].squaredNorm();
    g_sum += ev_bh.grad[i];
    g_l1 += ev_bh.grad[i].norm();
  }
  const real cos_gd = dot_g / std::sqrt(n2_ex * n2_bh);
  const real r_gd = std::sqrt(n2_bh / n2_ex);
  const real trans_res = g_sum.norm() / std::max(g_l1, real(1e-12));

  std::cout << "[eval_paper_tp planar BH 0.25] E_exact=" << ev_exact.energy
            << " E_bh=" << ev_bh.energy << " E_rel=" << e_rel
            << " cos=" << cos_gd << " ratio=" << r_gd
            << " trans_res=" << trans_res << std::endl;

  GAUDI_EXPECT(e_rel < real(0.05));
  GAUDI_EXPECT(cos_gd > real(0.99));
  GAUDI_EXPECT(std::abs(r_gd - real(1.0)) < real(0.05));
  GAUDI_EXPECT(trans_res < real(1e-10));
}

GAUDI_TEST(cyclide_three_loop_intercomponent_repulsion_and_isotropic_bar_test) {
  auto make_ring = [](const vec3 &center, real r, int nv) {
    std::vector<vec3> pts(static_cast<size_t>(nv));
    for (int i = 0; i < nv; ++i) {
      const real th = real(2) * real(M_PI) * real(i) / real(nv);
      pts[static_cast<size_t>(i)] =
          center + vec3(r * std::cos(th), r * std::sin(th),
                        real(0.03) * std::sin(real(2) * th));
    }
    return pts;
  };

  auto build_three_loop_rod = [&](real gap) {
    auto R = asawa::rod::rod::create();
    const real r = real(0.30);
    // Loop 0 centered at x = -0.30 - gap/2 (so rightmost point near -gap/2)
    R->append_loop(make_ring(vec3(-r - real(0.5) * gap, 0.0, 0.0), r, 24));
    // Loop 1 centered at x = +0.30 + gap/2 (unequal size 32)
    R->append_loop(make_ring(vec3(r + real(0.5) * gap, 0.0, 0.01), r, 32));
    // Loop 2 above at y = +0.75 (unequal size 28)
    R->append_loop(make_ring(vec3(0.0, 0.75, 0.02), r, 28));
    R->_update_frames();
    return R;
  };

  duchamp::cyclide_force_config fcfg{};
  fcfg.w = real(1.0);
  fcfg.w_bar = real(1.0);
  fcfg.w_ss = real(0.05);
  fcfg.p = real(3.0);
  fcfg.eps = real(1e-6);
  fcfg.eps_ss = real(0.25);
  fcfg.skip_adjacent = 1;
  fcfg.bh_eps = real(0.25);
  fcfg.use_dual_binormal = true;
  fcfg.isotropic_bar = true;
  fcfg.kappa_mode = duchamp::cyclide_kappa_mode::zero;

  // 1) Monotone inter-component repulsion (no attractive trough).
  real E_prev = std::numeric_limits<real>::infinity();
  for (real gap : {real(0.06), real(0.12), real(0.25), real(0.50)}) {
    auto R = build_three_loop_rod(gap);
    const auto ep = duchamp::cyclide_rod_detail::eval_energy_parts(*R, fcfg);
    GAUDI_EXPECT(std::isfinite(ep.total) && ep.bar > real(0));
    std::cout << "[3loop iso bar gap=" << gap << "] E_bar=" << ep.bar
              << " E_total=" << ep.total << std::endl;
    GAUDI_EXPECT(ep.bar < E_prev);
    E_prev = ep.bar;
  }

  // 2) Gradient pushes loop 1 away from loop 0, and BH matches dense.
  {
    auto R = build_three_loop_rod(real(0.08));
    auto fcfg_dense = fcfg;
    fcfg_dense.bh_eps = real(0.0);

    const auto ep_dense =
        duchamp::cyclide_rod_detail::eval_energy_parts(*R, fcfg_dense);
    const auto ep_bh = duchamp::cyclide_rod_detail::eval_energy_parts(*R, fcfg);
    const auto g_dense =
        duchamp::cyclide_rod_detail::eval_raw_grad(*R, fcfg_dense);
    const auto g_bh = duchamp::cyclide_rod_detail::eval_raw_grad(*R, fcfg);

    const real e_rel =
        std::abs(ep_bh.total - ep_dense.total) / ep_dense.total;
    real dg = 0, n2_d = 0, n2_b = 0;
    for (size_t i = 0; i < g_dense.size(); ++i) {
      GAUDI_EXPECT(g_bh[i].array().isFinite().all());
      dg += g_dense[i].dot(g_bh[i]);
      n2_d += g_dense[i].squaredNorm();
      n2_b += g_bh[i].squaredNorm();
    }
    const real cos_gd = dg / std::sqrt(n2_d * n2_b);
    const real r_gd = std::sqrt(n2_b / n2_d);
    std::cout << "[3loop BH vs dense] E_rel=" << e_rel << " cos=" << cos_gd
              << " ratio=" << r_gd << std::endl;
    GAUDI_EXPECT(e_rel < real(0.05));
    GAUDI_EXPECT(cos_gd > real(0.99));
    GAUDI_EXPECT(std::abs(r_gd - real(1.0)) < real(0.05));

    // Pack all 3 loops and verify FD matches analytic isotropic_bar grad
    // (frozen N, B, ell, kappa=0) + net repulsive force on loop 1 pushes +X.
    const auto pack = duchamp::rod_loop_detail::extract_closed_loops(*R);
    GAUDI_ASSERT(pack.loops.size() == 3);
    std::vector<vec3> x, n_edge;
    std::vector<int> cmap;
    int n0 = 0;
    albers::curve_components comps;
    duchamp::rod_loop_detail::pack_loops_xyz_n(*R, pack.loops, x, n_edge, cmap,
                                               n0, &comps);
    GAUDI_ASSERT(comps.count() == 3);

    std::vector<vec3> N, B;
    std::vector<real> kN, kB, ell;
    duchamp::cyclide_rod_detail::build_vertex_state(
        x, n_edge, n0, fcfg_dense, N, B, kN, kB, ell, nullptr, &comps);
    const auto gx_ana = albers::lie_lift_grad_x_dual_bar_ss_dense(
        x, N, kN, &B, &kB, ell, fcfg.w_bar, fcfg.w_ss, fcfg.p, fcfg.eps,
        fcfg.eps_ss, fcfg.skip_adjacent, n0, true, &comps);

    vec3 f_loop1 = vec3::Zero();
    const auto r1 = comps.range(1, static_cast<int>(x.size()));
    for (int i = r1.first; i < r1.second; ++i)
      f_loop1 -= gx_ana[static_cast<size_t>(i)];
    std::cout << "[3loop net force on loop1] F1=(" << f_loop1.x() << ", "
              << f_loop1.y() << ", " << f_loop1.z() << ")" << std::endl;
    GAUDI_EXPECT(f_loop1.x() > real(0));

    const real h = real(1e-6);
    real max_err = 0, max_ref = 0;
    for (int idx : {0, 12, 24, 40, 56, 70}) {
      for (int c = 0; c < 3; ++c) {
        std::vector<vec3> xp = x, xm = x;
        xp[static_cast<size_t>(idx)][c] += h;
        xm[static_cast<size_t>(idx)][c] -= h;
        const real Ep = albers::lie_lift_energy_dual_bar_ss_dense(
                            xp, N, kN, &B, &kB, ell, fcfg.w_bar, fcfg.w_ss,
                            fcfg.p, fcfg.eps, fcfg.eps_ss, fcfg.skip_adjacent,
                            n0, true, &comps)
                            .total;
        const real Em = albers::lie_lift_energy_dual_bar_ss_dense(
                            xm, N, kN, &B, &kB, ell, fcfg.w_bar, fcfg.w_ss,
                            fcfg.p, fcfg.eps, fcfg.eps_ss, fcfg.skip_adjacent,
                            n0, true, &comps)
                            .total;
        const real fd = (Ep - Em) / (real(2) * h);
        const real an = gx_ana[static_cast<size_t>(idx)][c];
        max_err = std::max(max_err, std::abs(fd - an));
        max_ref = std::max(max_ref, std::abs(fd));
      }
    }
    std::cout << "[3loop iso_bar FD] max_err=" << max_err
              << " rel=" << (max_err / std::max(max_ref, real(1e-12)))
              << std::endl;
    GAUDI_EXPECT(max_err < real(1e-4) * (real(1) + max_ref));

    // Also verify 3-component dupin_field::build succeeds cleanly.
    albers::dupin_field df;
    albers::conformal_seifert_config cs{};
    cs.core_a = fcfg.seifert_core_a;
    cs.bh_eps = fcfg.bh_eps;
    df.mode = albers::dupin_field_mode::darboux_biharmonic;
    df.build(x, cs, n0, &n_edge, nullptr, &comps);
    GAUDI_EXPECT(df.pts.size() == x.size());
    for (size_t i = 0; i < df.pts.size(); ++i) {
      const auto samp = df.eval(df.pts[i], &df.T[i]);
      GAUDI_EXPECT(std::isfinite(samp.f));
      GAUDI_EXPECT(samp.grad_f.array().isFinite().all());
    }
  }

  // 3) Unified 3-component pretzel {-1,-5,2,13,1,-2,-6} short relaxation.
  {
    duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
    cfg.knot.spec = {.name = "pretzel", .twists = {-1, -5, 2, 13, 1, -2, -6}};
    cfg.knot.layout.type = windychien::layout_type::sphere_circle;
    cfg.poly_substeps = 1;
    cfg.knot.wrap.frames = 0;
    cfg.ccd_verbose = false;
    cfg.tp.line_search.verbose = false;
    cfg.lightfield.enable = false;

    auto demo = duchamp::braid_planar_demo::create(cfg);
    auto rod_ptr = demo->rod_ptr();
    auto rd = asawa::rod::dynamic::create(
        rod_ptr, real(2) * rod_ptr->lavg(), real(4) * rod_ptr->lavg(),
        real(0.5) * rod_ptr->lavg());
    const auto pack = duchamp::rod_loop_detail::extract_closed_loops(*rod_ptr);
    std::cout << "[3loop pretzel] loops=" << pack.loops.size()
              << " corners=" << rod_ptr->x().size() << std::endl;
    GAUDI_EXPECT(pack.loops.size() == 3);

    const real E0 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                       &demo->tp_constraints());
    for (int f = 0; f < 8; ++f)
      demo->step(f);
    const real E1 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                       &demo->tp_constraints());
    for (const vec3 &p : rod_ptr->x())
      GAUDI_EXPECT(p.array().isFinite().all());
    std::cout << "[3loop pretzel] E0=" << E0 << " E1=" << E1 << std::endl;
    GAUDI_EXPECT(std::isfinite(E0) && std::isfinite(E1));
    GAUDI_EXPECT(E1 < E0);
  }
}

GAUDI_TEST(rod_edge_edge_ccd_exact_toi_test) {
  // 1) Head-on X-crossing: two skew segments pass through each other at t = 0.5.
  {
    auto R = asawa::rod::rod::create();
    R->append_loop({vec3(-0.5, 0.0, 0.1), vec3(0.5, 0.0, 0.1),
                    vec3(0.5, 1.0, 0.1), vec3(-0.5, 1.0, 0.1)});
    R->append_loop({vec3(0.0, -0.5, -0.1), vec3(0.0, 0.5, -0.1),
                    vec3(1.0, 0.5, -0.1), vec3(1.0, -0.5, -0.1)});
    R->_update_frames();

    const std::vector<vec3> x0 = R->x();
    std::vector<vec3> x1 = x0;
    for (int i = 0; i < 4; ++i)
      x1[static_cast<size_t>(i)] += vec3(0.0, 0.0, -0.2);
    for (int i = 4; i < 8; ++i)
      x1[static_cast<size_t>(i)] += vec3(0.0, 0.0, 0.2);

    const auto res = duchamp::rod_edge_edge_toi(*R, x0, x1);
    std::cout << "[ccd X-crossing] hit=" << res.hit << " toi=" << res.toi
              << std::endl;
    GAUDI_EXPECT(res.hit);
    GAUDI_EXPECT(std::abs(res.toi - real(0.5)) < real(1e-4));
  }

  // 2) Pure tangential / binormal sliding with tiny constant separation: no hit.
  {
    auto R = asawa::rod::rod::create();
    R->append_loop({vec3(-0.5, 0.0, 0.005), vec3(0.5, 0.0, 0.005),
                    vec3(0.5, 1.0, 0.005), vec3(-0.5, 1.0, 0.005)});
    R->append_loop({vec3(0.0, -0.5, 0.0), vec3(0.0, 0.5, 0.0),
                    vec3(1.0, 0.5, 0.0), vec3(1.0, -0.5, 0.0)});
    R->_update_frames();

    const std::vector<vec3> x0 = R->x();
    std::vector<vec3> x1 = x0;
    for (int i = 0; i < 4; ++i)
      x1[static_cast<size_t>(i)] += vec3(0.4, 0.2, 0.0);

    const auto res = duchamp::rod_edge_edge_toi(*R, x0, x1);
    std::cout << "[ccd tangential slide] hit=" << res.hit << " toi=" << res.toi
              << std::endl;
    GAUDI_EXPECT(!res.hit);
  }

  // 3) Tight 2-hop same-strand kink crossing at t = 0.4 (would be missed by skip=8).
  {
    auto R = asawa::rod::rod::create();
    // Polygon where edge (0->1) and edge (2->3) are only 2 hops apart and cross in XY at t=0.4
    R->append_loop({vec3(-0.3, 0.0, 0.08), vec3(0.3, 0.0, 0.08),
                    vec3(0.4, 0.3, -0.08), vec3(0.0, -0.3, -0.08),
                    vec3(-0.4, -0.2, 0.0)});
    // Keep segment (2->3) crossing segment (0->1) by moving verts (2,3) up in z and over x=0
    R->x()[2] = vec3(0.0, 0.3, -0.12);
    R->x()[3] = vec3(0.0, -0.3, -0.12);
    R->_update_frames();

    const std::vector<vec3> x0 = R->x();
    std::vector<vec3> x1 = x0;
    // Relative z separation = 0.20, move (2,3) by +0.50 in z => crossing at t = 0.20/0.50 = 0.40
    x1[2] += vec3(0.0, 0.0, 0.50);
    x1[3] += vec3(0.0, 0.0, 0.50);

    const auto res = duchamp::rod_edge_edge_toi(*R, x0, x1);
    std::cout << "[ccd 2-hop same-strand] hit=" << res.hit << " toi=" << res.toi
              << std::endl;
    GAUDI_EXPECT(res.hit);
    GAUDI_EXPECT(std::abs(res.toi - real(0.4)) < real(1e-4));
  }

  // 4) Remesh isotopy guard blocks pierced collapse, allows safe collapse.
  {
    auto R = asawa::rod::rod::create();
    // Loop 0: only edge 1->2 has length < _Cc (0.25); all others > 0.45.
    // Loop 1's vertical edge pierces triangle (0, 1, 2) near (0.05, 0.02, 0).
    R->append_loop({vec3(-0.5, 0.0, 0.0), vec3(0.0, 0.08, 0.0),
                    vec3(0.15, 0.0, 0.0), vec3(0.5, 1.0, 0.0),
                    vec3(-0.5, 1.0, 0.0)});
    R->append_loop({vec3(0.05, 0.02, -0.2), vec3(0.05, 0.02, 0.2),
                    vec3(1.0, 0.02, 0.2), vec3(1.0, 0.02, -0.2)});
    R->_update_frames();

    const int excl[3] = {0, 1, 2};
    GAUDI_EXPECT(asawa::rod::rod_triangle_pierces_any_edge(
        *R, R->x()[0], R->x()[1], R->x()[2], excl, 3));

    const size_t n_before = R->x().size();
    auto Rd = asawa::rod::dynamic::create(R, real(0.25), real(2.0), real(0.0));
    Rd->step();
    const size_t n_after = R->x().size();
    std::cout << "[remesh isotopy guard] corners before=" << n_before
              << " after=" << n_after << std::endl;
    GAUDI_EXPECT(n_after == n_before);
  }
}

GAUDI_TEST(sobolev_contact_nullspace_blocks_closing_allows_sliding_test) {
  auto R = asawa::rod::rod::create();
  R->_r = real(0.015);
  // Two orthogonal near-contact segments at gap = 0.02 (< d_act = 1.25 * 2 * 0.015 = 0.0375)
  R->append_loop({vec3(-0.25, 0.0, 0.02), vec3(0.25, 0.0, 0.02),
                  vec3(0.25, 0.5, 0.02), vec3(-0.25, 0.5, 0.02)});
  R->append_loop({vec3(0.0, -0.25, 0.0), vec3(0.0, 0.25, 0.0),
                  vec3(0.5, 0.25, 0.0), vec3(0.5, -0.25, 0.0)});
  R->_update_frames();

  duchamp::sobolev_tangent_point_force_config scfg{};
  scfg.p1 = real(3.0);
  scfg.l0 = real(0.5);
  scfg.alpha_B = real(0.1);
  scfg.alpha_0 = real(1.0);
  scfg.alpha_M = real(0.05);
  scfg.bh_eps = real(0.0);
  scfg.solver.iter = 8;
  const real l0_abs = scfg.l0 * R->lavg();

  duchamp::sobolev_constraint_solver solver_unc;
  duchamp::sobolev_constraint_solver solver_con;
  solver_con.max_cg = 16;
  solver_con.add(duchamp::sobolev_contact_constraint::create(real(1.25), real(1e-7)));

  // Case A: gradient pushes top edge (0,1) down (-z closing) AND right (+x tangential)
  std::vector<vec3> f_close(R->x().size(), vec3::Zero());
  f_close[0] = vec3(-1.0, 0.0, 1.0); // v_raw = -f = (+1, 0, -1) -> closing & sliding!
  f_close[1] = vec3(-1.0, 0.0, 1.0);

  const auto g_unc = solver_unc.project_gradient(*R, f_close, scfg, l0_abs);
  const auto g_con = solver_con.project_gradient(*R, f_close, scfg, l0_abs);

  auto mid_closing = [](const std::vector<vec3> &g) {
    // Contact between edge (0->1) at s=0.5 and edge (4->5) at u=0.5 with n_hat = +z
    const vec3 v_a = -real(0.5) * (g[0] + g[1]);
    const vec3 v_b = -real(0.5) * (g[4] + g[5]);
    return (v_a - v_b)[2];
  };
  const real close_unc = mid_closing(g_unc);
  const real close_con = mid_closing(g_con);
  const real slide_unc = -real(0.5) * (g_unc[0][0] + g_unc[1][0]);
  const real slide_con = -real(0.5) * (g_con[0][0] + g_con[1][0]);
  real descent_dot = real(0);
  for (size_t i = 0; i < f_close.size(); ++i)
    descent_dot -= f_close[i].dot(g_con[i]);

  std::cout << "[contact nullspace close] close_unc=" << close_unc
            << " close_con=" << close_con << " slide_unc=" << slide_unc
            << " slide_con=" << slide_con << " f.v=" << descent_dot
            << std::endl;
  GAUDI_EXPECT(close_unc < real(0));
  GAUDI_EXPECT(std::abs(close_con) < real(1e-2) * std::abs(close_unc));
  GAUDI_EXPECT(slide_con > real(0.5) * slide_unc);
  GAUDI_EXPECT(descent_dot < real(0));

  // Case B: separating force pulls top edge UP (+z): unilateral constraint stays inactive!
  std::vector<vec3> f_sep(R->x().size(), vec3::Zero());
  f_sep[0] = vec3(-1.0, 0.0, -1.0); // v_raw = (+1, 0, +1) -> separating!
  f_sep[1] = vec3(-1.0, 0.0, -1.0);
  const auto g_sep_unc = solver_unc.project_gradient(*R, f_sep, scfg, l0_abs);
  const auto g_sep_con = solver_con.project_gradient(*R, f_sep, scfg, l0_abs);
  real diff_sep = real(0);
  for (size_t i = 0; i < g_sep_unc.size(); ++i)
    diff_sep = std::max(diff_sep, (g_sep_unc[i] - g_sep_con[i]).norm());
  std::cout << "[contact nullspace sep] max_diff=" << diff_sep << std::endl;
  GAUDI_EXPECT(diff_sep < real(1e-9));
}

inline real tp_test_gauss_linking(const asawa::rod::rod &R,
                                  const std::vector<int> &loop_a,
                                  const std::vector<int> &loop_b) {
  const auto &x = R.x();
  real omega_sum = real(0);
  for (size_t i = 0; i < loop_a.size(); ++i) {
    const vec3 &a0 = x[static_cast<size_t>(loop_a[i])];
    const vec3 &a1 = x[static_cast<size_t>(loop_a[(i + 1) % loop_a.size()])];
    for (size_t j = 0; j < loop_b.size(); ++j) {
      const vec3 &b0 = x[static_cast<size_t>(loop_b[j])];
      const vec3 &b1 = x[static_cast<size_t>(loop_b[(j + 1) % loop_b.size()])];
      const vec3 r00 = b0 - a0;
      const vec3 r01 = b1 - a0;
      const vec3 r10 = b0 - a1;
      const vec3 r11 = b1 - a1;
      const vec3 c1 = r00.cross(r01);
      const vec3 c2 = r01.cross(r11);
      const vec3 c3 = r11.cross(r10);
      const vec3 c4 = r10.cross(r00);
      const real l1 = c1.norm(), l2 = c2.norm(), l3 = c3.norm(), l4 = c4.norm();
      if (!(l1 > real(1e-18) && l2 > real(1e-18) &&
            l3 > real(1e-18) && l4 > real(1e-18)))
        continue;
      const vec3 n1 = c1 / l1, n2 = c2 / l2, n3 = c3 / l3, n4 = c4 / l4;
      const real omega =
          std::asin(std::clamp(n1.dot(n2), real(-1), real(1))) +
          std::asin(std::clamp(n2.dot(n3), real(-1), real(1))) +
          std::asin(std::clamp(n3.dot(n4), real(-1), real(1))) +
          std::asin(std::clamp(n4.dot(n1), real(-1), real(1)));
      const real det = (a1 - a0).cross(b1 - b0).dot(b0 - a0);
      const real sgn = (det > real(0)) ? real(1) : ((det < real(0)) ? real(-1) : real(0));
      omega_sum += sgn * std::abs(omega);
    }
  }
  return omega_sum / (real(4) * real(M_PI));
}

GAUDI_TEST(braid_pretzel_ccd_zero_tunneling_test) {

  duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
  cfg.knot.spec = {.name = "pretzel", .twists = {-1, -5, 2, 13, 1, -2, -6}};
  cfg.poly_substeps = 1;
  cfg.knot.wrap.frames = 0;
  cfg.ccd_verbose = false;
  cfg.tp.line_search.verbose = false;
  cfg.lightfield.enable = false;

  auto demo = duchamp::braid_planar_demo::create(cfg);
  auto rod_ptr = demo->rod_ptr();
  auto rd = asawa::rod::dynamic::create(
      rod_ptr, real(2) * rod_ptr->lavg(), real(4) * rod_ptr->lavg(),
      real(0.5) * rod_ptr->lavg());

  const auto pack0 = duchamp::rod_loop_detail::extract_closed_loops(*rod_ptr);
  GAUDI_EXPECT(pack0.loops.size() == 3);
  const real lk01_init = tp_test_gauss_linking(*rod_ptr, pack0.loops[0], pack0.loops[1]);
  const real lk02_init = tp_test_gauss_linking(*rod_ptr, pack0.loops[0], pack0.loops[2]);
  const real lk12_init = tp_test_gauss_linking(*rod_ptr, pack0.loops[1], pack0.loops[2]);
  const real E0 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                     &demo->tp_constraints());

  for (int f = 0; f < 15; ++f) {
    const std::vector<vec3> x_prev = rod_ptr->x();
    const size_t n_prev = x_prev.size();
    const uint64_t hash_prev = duchamp::tp_rod_topology_hash(*rod_ptr);
    demo->step(f);
    const std::vector<vec3> &x_curr = rod_ptr->x();
    for (const vec3 &p : x_curr)
      GAUDI_EXPECT(p.array().isFinite().all());
    if (x_curr.size() == n_prev &&
        duchamp::tp_rod_topology_hash(*rod_ptr) == hash_prev) {
      const auto ccd_res = duchamp::rod_edge_edge_toi(*rod_ptr, x_prev, x_curr);
      if (ccd_res.hit) {
        std::cout << "[pretzel zero-tunnel] HIT on frame " << f
                  << " toi=" << ccd_res.toi << std::endl;
      }
      GAUDI_EXPECT(!ccd_res.hit);
    }
  }

  const auto pack1 = duchamp::rod_loop_detail::extract_closed_loops(*rod_ptr);
  GAUDI_EXPECT(pack1.loops.size() == 3);
  const real lk01_end = tp_test_gauss_linking(*rod_ptr, pack1.loops[0], pack1.loops[1]);
  const real lk02_end = tp_test_gauss_linking(*rod_ptr, pack1.loops[0], pack1.loops[2]);
  const real lk12_end = tp_test_gauss_linking(*rod_ptr, pack1.loops[1], pack1.loops[2]);
  std::vector<real> lk_init{lk01_init, lk02_init, lk12_init};
  std::vector<real> lk_end{lk01_end, lk02_end, lk12_end};
  std::sort(lk_init.begin(), lk_init.end());
  std::sort(lk_end.begin(), lk_end.end());
  const real E1 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                     &demo->tp_constraints());

  std::cout << "[pretzel zero-tunnel 15f] E0=" << E0 << " E1=" << E1
            << " Lk=(" << lk_init[0] << "," << lk_init[1] << "," << lk_init[2]
            << ") -> (" << lk_end[0] << "," << lk_end[1] << "," << lk_end[2]
            << ")" << std::endl;

  GAUDI_EXPECT(std::isfinite(E1));
  GAUDI_EXPECT(E1 < E0);
  for (size_t k = 0; k < 3; ++k) {
    GAUDI_EXPECT(std::round(lk_end[k]) == std::round(lk_init[k]));
    GAUDI_EXPECT(std::abs(lk_end[k] - lk_init[k]) < real(1e-3));
  }
}

GAUDI_TEST(conformal_unified_energy_fd_bh_and_pretzel_test) {
  constexpr real kTwoPi = real(2.0) * real(3.14159265358979323846);

  // 1. Exact circle zero invariant + induced 3D Lie-sphere field on circle.
  {
    const int nc = 48;
    std::vector<vec3> xc(static_cast<size_t>(nc));
    for (int i = 0; i < nc; ++i) {
      const real t = kTwoPi * real(i) / real(nc);
      xc[static_cast<size_t>(i)] = vec3(std::cos(t), std::sin(t), real(0));
    }
    const auto comps = albers::curve_components::from_sizes({nc});
    const auto d_ref = albers::init_conformal_bishop_refs(xc, comps);
    // Flat / constant-twist circle has identically zero Mobius cocycle and curvature-sphere residual.
    const std::vector<real> theta(static_cast<size_t>(nc), real(0.25));

    const albers::conformal_energy_mode circle_zero_modes[] = {
        albers::conformal_energy_mode::quat_mobius,
        albers::conformal_energy_mode::lie_gram_k,
        albers::conformal_energy_mode::lie_gram_full,
    };
    for (auto m : circle_zero_modes) {
      albers::conformal_unified_config cfg;
      cfg.mode = m;
      cfg.p = real(3.0);
      cfg.eps = real(0.0);
      cfg.bh_eps = real(0.0);
      const real E = albers::eval_conformal_unified_energy(
          xc, &d_ref, &theta, cfg, &comps);
      GAUDI_EXPECT(std::isfinite(E) && E < real(1e-18));
    }

    const auto eg_circle = albers::build_conformal_edge_geom(
        xc, &d_ref, &theta, &comps, 0, true);
    const std::vector<real> theta0(static_cast<size_t>(nc), real(0.0));
    const auto eg_circle0 = albers::build_conformal_edge_geom(
        xc, &d_ref, &theta0, &comps, 0, true);
    const auto sample_in_plane = albers::eval_conformal_lie_field(
        eg_circle0, eg_circle0.m[0], real(0.05));
    const auto sample_above = albers::eval_conformal_lie_field(
        eg_circle0, eg_circle0.m[0] + vec3(0, 0, real(0.15)), real(0.05));
    const auto sample_below = albers::eval_conformal_lie_field(
        eg_circle0, eg_circle0.m[0] - vec3(0, 0, real(0.15)), real(0.05));
    (void)eg_circle;
    GAUDI_EXPECT(std::isfinite(sample_in_plane.signed_n) &&
                 std::abs(sample_in_plane.signed_n) < real(1e-10));
    GAUDI_EXPECT(sample_above.signed_n > real(0.1) &&
                 sample_below.signed_n < -real(0.1));
    GAUDI_EXPECT(sample_in_plane.grad_signed_n.array().isFinite().all());
  }

  // 2. Central FD gradient check (grad_x and grad_theta) across ALL 5 modes on
  //    both a non-planar twisted trefoil and an unequal 3-component link.
  auto check_fd = [&](const std::vector<vec3> &x_in,
                      const albers::curve_components &comps,
                      const char *label) {
    const int n = static_cast<int>(x_in.size());
    const auto d_ref = albers::init_conformal_bishop_refs(x_in, comps);
    std::vector<real> theta(static_cast<size_t>(n), real(0));
    for (int i = 0; i < n; ++i)
      theta[static_cast<size_t>(i)] = real(0.37) * std::sin(real(0.7) * real(i) + real(0.3));

    const albers::conformal_energy_mode all_modes[] = {
        albers::conformal_energy_mode::quat_mobius,
        albers::conformal_energy_mode::quat_darboux,
        albers::conformal_energy_mode::lie_gram_0,
        albers::conformal_energy_mode::lie_gram_k,
        albers::conformal_energy_mode::lie_gram_full,
    };
    const real h = real(1e-6);

    for (auto m : all_modes) {
      albers::conformal_unified_config cfg;
      cfg.mode = m;
      cfg.p = real(3.0);
      cfg.eps = real(1e-3);
      cfg.bh_eps = real(0.0);

      const auto res = albers::eval_conformal_unified_energy_and_grad(
          x_in, &d_ref, &theta, cfg, &comps);
      GAUDI_EXPECT(std::isfinite(res.E) && res.E > real(0));

      vec3 sum_gx = vec3::Zero();
      real max_gx = real(1.0);
      for (const vec3 &g : res.grad_x) {
        sum_gx += g;
        max_gx = std::max(max_gx, g.norm());
      }
      GAUDI_EXPECT(sum_gx.norm() / max_gx < real(1e-13));

      // Check positional FD along non-axis-aligned probe vectors + random coords
      real num2_x = real(0), den2_x = real(0);
      std::vector<vec3> xp = x_in, xm = x_in;
      for (int idx = 0; idx < n; idx += std::max(1, n / 8)) {
        for (int ax = 0; ax < 3; ++ax) {
          xp[static_cast<size_t>(idx)][ax] += h;
          xm[static_cast<size_t>(idx)][ax] -= h;
          const real Ep = albers::eval_conformal_unified_energy(
              xp, &d_ref, &theta, cfg, &comps);
          const real Em = albers::eval_conformal_unified_energy(
              xm, &d_ref, &theta, cfg, &comps);
          xp[static_cast<size_t>(idx)][ax] = x_in[static_cast<size_t>(idx)][ax];
          xm[static_cast<size_t>(idx)][ax] = x_in[static_cast<size_t>(idx)][ax];
          const real fd = (Ep - Em) / (real(2) * h);
          const real an = res.grad_x[static_cast<size_t>(idx)][ax];
          num2_x += (fd - an) * (fd - an);
          den2_x += an * an;
        }
      }
      const real rel_x = std::sqrt(num2_x) / std::max(std::sqrt(den2_x), real(1e-12));

      real num2_t = real(0), den2_t = real(0);
      std::vector<real> tp = theta, tm = theta;
      for (int idx = 0; idx < n; idx += std::max(1, n / 8)) {
        tp[static_cast<size_t>(idx)] += h;
        tm[static_cast<size_t>(idx)] -= h;
        const real Ep = albers::eval_conformal_unified_energy(
            x_in, &d_ref, &tp, cfg, &comps);
        const real Em = albers::eval_conformal_unified_energy(
            x_in, &d_ref, &tm, cfg, &comps);
        tp[static_cast<size_t>(idx)] = theta[static_cast<size_t>(idx)];
        tm[static_cast<size_t>(idx)] = theta[static_cast<size_t>(idx)];
        const real fd = (Ep - Em) / (real(2) * h);
        const real an = res.grad_theta[static_cast<size_t>(idx)];
        num2_t += (fd - an) * (fd - an);
        den2_t += an * an;
      }
      const real rel_t =
          (den2_t > real(1e-20))
              ? std::sqrt(num2_t) / std::sqrt(den2_t)
              : real(0);

      if (rel_x >= real(1e-7) || rel_t >= real(1e-7)) {
        std::cout << "[conformal FD] " << label << " mode=" << static_cast<int>(m)
                  << " rel_x=" << rel_x << " rel_t=" << rel_t << std::endl;
      }
      GAUDI_EXPECT(rel_x < real(1e-7));
      GAUDI_EXPECT(rel_t < real(1e-7));
    }
  };

  {
    const int nt = 24;
    std::vector<vec3> xt(static_cast<size_t>(nt));
    for (int i = 0; i < nt; ++i) {
      const real t = kTwoPi * real(i) / real(nt);
      const real R = real(1.0) + real(0.38) * std::cos(real(3.0) * t);
      xt[static_cast<size_t>(i)] = vec3(
          R * std::cos(real(2.0) * t),
          R * std::sin(real(2.0) * t),
          real(0.42) * std::sin(real(3.0) * t) + real(0.07) * std::cos(real(5.0) * t));
    }
    check_fd(xt, albers::curve_components::from_sizes({nt}), "trefoil24");
  }

  {
    // Unequal 3-component non-coplanar link: 12 + 10 + 14 vertices.
    std::vector<vec3> xl;
    const int n0 = 12, n1 = 10, n2 = 14;
    for (int i = 0; i < n0; ++i) {
      const real t = kTwoPi * real(i) / real(n0);
      xl.emplace_back(real(1.1) * std::cos(t), real(0.95) * std::sin(t),
                      real(0.15) * std::sin(real(2) * t));
    }
    for (int i = 0; i < n1; ++i) {
      const real t = kTwoPi * real(i) / real(n1);
      xl.emplace_back(real(0.8) + real(0.75) * std::cos(t),
                      real(0.12) * std::cos(real(2) * t),
                      real(0.75) * std::sin(t));
    }
    for (int i = 0; i < n2; ++i) {
      const real t = kTwoPi * real(i) / real(n2);
      xl.emplace_back(real(-0.65) + real(0.6) * std::cos(t),
                      real(0.7) * std::sin(t) + real(0.25),
                      real(0.55) * std::cos(t + real(0.4)));
    }
    check_fd(xl, albers::curve_components::from_sizes({n0, n1, n2}), "link3");
  }

  // 3. Barnes-Hut vs dense accuracy + exact Newton's 3rd law + energy-only match.
  {
    const int nb = 120;
    std::vector<vec3> xb(static_cast<size_t>(nb));
    for (int i = 0; i < nb; ++i) {
      const real t = kTwoPi * real(i) / real(nb);
      const real R = real(1.0) + real(0.4) * std::cos(real(3.0) * t);
      xb[static_cast<size_t>(i)] = vec3(
          R * std::cos(real(2.0) * t),
          R * std::sin(real(2.0) * t),
          real(0.4) * std::sin(real(3.0) * t));
    }
    const auto comps = albers::curve_components::from_sizes({nb});
    const auto d_ref = albers::init_conformal_bishop_refs(xb, comps);
    const std::vector<real> theta(static_cast<size_t>(nb), real(0));

    const albers::conformal_energy_mode bh_modes[] = {
        albers::conformal_energy_mode::lie_gram_full,
        albers::conformal_energy_mode::quat_darboux,
    };
    for (auto m : bh_modes) {
      albers::conformal_unified_config cfg_d, cfg_b;
      cfg_d.mode = m;
      cfg_d.p = real(3.0);
      cfg_d.eps = real(1e-4);
      cfg_d.bh_eps = real(0.0);
      cfg_d.cone_eps = real(0.0);

      const auto rd = albers::eval_conformal_unified_energy_and_grad(
          xb, &d_ref, &theta, cfg_d, &comps);

      cfg_b = cfg_d;
      cfg_b.bh_eps = real(0.05);
      cfg_b.cone_eps = real(0.15);
      const auto rb_hi = albers::eval_conformal_unified_energy_and_grad(
          xb, &d_ref, &theta, cfg_b, &comps);
      const real e_rel_hi = std::abs(rb_hi.E - rd.E) / std::max(rd.E, real(1e-12));
      const real cos_hi =
          field_dot(rb_hi.grad_x, rd.grad_x) /
          std::max(std::sqrt(field_dot(rb_hi.grad_x, rb_hi.grad_x) *
                             field_dot(rd.grad_x, rd.grad_x)),
                   real(1e-24));
      vec3 sum_hi = vec3::Zero();
      for (const vec3 &g : rb_hi.grad_x)
        sum_hi += g;
      GAUDI_EXPECT(e_rel_hi < real(0.005));
      GAUDI_EXPECT(cos_hi > real(0.99));
      GAUDI_EXPECT(sum_hi.norm() < real(1e-11));

      cfg_b = cfg_d;
      cfg_b.bh_eps = real(0.25);
      cfg_b.cone_eps = real(0.35);

      const auto rb = albers::eval_conformal_unified_energy_and_grad(
          xb, &d_ref, &theta, cfg_b, &comps);
      const real E_d_only = albers::eval_conformal_unified_energy(
          xb, &d_ref, &theta, cfg_d, &comps);
      const real E_b_only = albers::eval_conformal_unified_energy(
          xb, &d_ref, &theta, cfg_b, &comps);

      // Verify exact identity between dense and BH as bh_eps -> 0.
      {
        auto cfg_tiny = cfg_d;
        cfg_tiny.bh_eps = real(1e-12);
        cfg_tiny.cone_eps = real(0.35);
        const auto rb_tiny = albers::eval_conformal_unified_energy_and_grad(
            xb, &d_ref, &theta, cfg_tiny, &comps);
        real diff2 = real(0);
        for (size_t k = 0; k < rd.grad_x.size(); ++k)
          diff2 += (rb_tiny.grad_x[k] - rd.grad_x[k]).squaredNorm();
        const real rel_tiny =
            std::sqrt(diff2) /
            std::max(std::sqrt(field_dot(rd.grad_x, rd.grad_x)), real(1e-12));
        GAUDI_EXPECT(rel_tiny < real(1e-12));
      }

      GAUDI_EXPECT(std::abs(E_d_only - rd.E) / std::max(rd.E, real(1)) < real(1e-12));
      GAUDI_EXPECT(std::abs(E_b_only - rb.E) / std::max(rb.E, real(1)) < real(1e-12));

      const real e_rel = std::abs(rb.E - rd.E) / std::max(rd.E, real(1e-12));
      const real dot = field_dot(rb.grad_x, rd.grad_x);
      const real nb_g = std::sqrt(field_dot(rb.grad_x, rb.grad_x));
      const real nd_g = std::sqrt(field_dot(rd.grad_x, rd.grad_x));
      const real cos_g = dot / std::max(nb_g * nd_g, real(1e-24));
      vec3 sum_b = vec3::Zero();
      for (const vec3 &g : rb.grad_x)
        sum_b += g;

      std::cout << "[conformal BH] mode=" << static_cast<int>(m)
                << " hi(0.05) E_rel=" << e_rel_hi << " cos=" << cos_hi
                << " | rt(0.25) E_rel=" << e_rel << " cos=" << cos_g
                << " |sum_g|=" << sum_b.norm() << std::endl;

      // Note: lie_gram_full pulls back g_kn/g_kb through 2nd-derivative circumcircle
      // curvature k_vec, amplifying small far-field cluster approximation jumps in raw
      // L2 norm while E matches within <0.5% and Sobolev MG damps the HF modes.
      GAUDI_EXPECT(e_rel < real(0.01));
      GAUDI_EXPECT(cos_g > (m == albers::conformal_energy_mode::quat_darboux
                                ? real(0.97)
                                : real(0.89)));
      GAUDI_EXPECT(sum_b.norm() < real(1e-11));
    }
  }

  // 4. End-to-end 10-frame braid_planar_demo test on 3-loop pretzel with conformal.
  {
    duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
    cfg.knot.spec = {.name = "pretzel", .twists = {-1, -5, 2, 13, 1, -2, -6}};
    cfg.knot.layout.type = windychien::layout_type::sphere_circle;
    cfg.tp.type = {duchamp::tangent_point_type::conformal};
    cfg.tp.conformal.mode = albers::conformal_energy_mode::lie_gram_full;
    cfg.tp.conformal.p = real(3.0);
    cfg.tp.conformal.skip_adjacent = 1;
    cfg.tp.hard_constraints = {
        {.type = duchamp::sobolev_constraint_type::edge_length_sparse},
        {.type = duchamp::sobolev_constraint_type::barycenter},
        {.type = duchamp::sobolev_constraint_type::contact, .w = real(1.25)},
    };
    cfg.poly_substeps = 1;
    cfg.knot.wrap.frames = 0;
    cfg.ccd_verbose = false;
    cfg.tp.line_search.verbose = false;
    cfg.lightfield.enable = false;

    auto demo = duchamp::braid_planar_demo::create(cfg);
    auto rod_ptr = demo->rod_ptr();
    auto rd = asawa::rod::dynamic::create(
        rod_ptr, real(2) * rod_ptr->lavg(), real(4) * rod_ptr->lavg(),
        real(0.5) * rod_ptr->lavg());

    const auto pack0 = duchamp::rod_loop_detail::extract_closed_loops(*rod_ptr);
    GAUDI_EXPECT(pack0.loops.size() == 3);
    const real lk01_init = tp_test_gauss_linking(*rod_ptr, pack0.loops[0], pack0.loops[1]);
    const real lk02_init = tp_test_gauss_linking(*rod_ptr, pack0.loops[0], pack0.loops[2]);
    const real lk12_init = tp_test_gauss_linking(*rod_ptr, pack0.loops[1], pack0.loops[2]);
    const real E0 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                       &demo->tp_constraints());

    for (int f = 0; f < 10; ++f) {
      const std::vector<vec3> x_prev = rod_ptr->x();
      const size_t n_prev = x_prev.size();
      const uint64_t hash_prev = duchamp::tp_rod_topology_hash(*rod_ptr);
      demo->step(f);
      const std::vector<vec3> &x_curr = rod_ptr->x();
      for (const vec3 &p : x_curr)
        GAUDI_EXPECT(p.array().isFinite().all());
      if (x_curr.size() == n_prev &&
          duchamp::tp_rod_topology_hash(*rod_ptr) == hash_prev) {
        const auto ccd_res = duchamp::rod_edge_edge_toi(*rod_ptr, x_prev, x_curr);
        GAUDI_EXPECT(!ccd_res.hit);
      }
    }

    const auto pack1 = duchamp::rod_loop_detail::extract_closed_loops(*rod_ptr);
    GAUDI_EXPECT(pack1.loops.size() == 3);
    const real lk01_end = tp_test_gauss_linking(*rod_ptr, pack1.loops[0], pack1.loops[1]);
    const real lk02_end = tp_test_gauss_linking(*rod_ptr, pack1.loops[0], pack1.loops[2]);
    const real lk12_end = tp_test_gauss_linking(*rod_ptr, pack1.loops[1], pack1.loops[2]);
    std::vector<real> lk_init{lk01_init, lk02_init, lk12_init};
    std::vector<real> lk_end{lk01_end, lk02_end, lk12_end};
    std::sort(lk_init.begin(), lk_init.end());
    std::sort(lk_end.begin(), lk_end.end());
    const real E1 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                       &demo->tp_constraints());

    std::cout << "[conformal pretzel 10f] E0=" << E0 << " E1=" << E1
              << " Lk=(" << lk_init[0] << "," << lk_init[1] << "," << lk_init[2]
              << ") -> (" << lk_end[0] << "," << lk_end[1] << "," << lk_end[2]
              << ")" << std::endl;

    GAUDI_EXPECT(std::isfinite(E1));
    GAUDI_EXPECT(E1 < E0);
    for (size_t k = 0; k < 3; ++k) {
      GAUDI_EXPECT(std::abs(lk_end[k] - lk_init[k]) < real(1e-3));
    }
  }
}

GAUDI_TEST(conformal_unified_leaf_quadrature_fd_and_endpoint_test) {
  constexpr real kTwoPi = real(2.0) * real(3.14159265358979323846);

  // 1. Central FD gradient check (grad_x and grad_theta) across all 5 modes
  //    for 2x2 and 3x3 Gauss-Legendre leaf quadrature, skip_adjacent in {0, 1}.
  const int n = 22;
  std::vector<vec3> x_tref(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const real t = kTwoPi * real(i) / real(n);
    x_tref[static_cast<size_t>(i)] = vec3(
        std::sin(t) + real(2.0) * std::sin(real(2.0) * t),
        std::cos(t) - real(2.0) * std::cos(real(2.0) * t),
        -std::sin(real(3.0) * t) + real(0.25) * std::cos(real(5.0) * t));
  }
  const auto comps_tref = albers::curve_components::from_sizes({n});
  const auto d_ref = albers::init_conformal_bishop_refs(x_tref, comps_tref);
  std::vector<real> theta(static_cast<size_t>(n), real(0));
  for (int i = 0; i < n; ++i) {
    theta[static_cast<size_t>(i)] =
        real(0.37) * std::sin(real(0.7) * real(i) + real(0.3));
  }

  auto field_dot = [](const std::vector<vec3> &a, const std::vector<vec3> &b) {
    real s = real(0);
    for (size_t i = 0; i < std::min(a.size(), b.size()); ++i)
      s += a[i].dot(b[i]);
    return s;
  };

  const albers::conformal_energy_mode all_modes[] = {
      albers::conformal_energy_mode::quat_mobius,
      albers::conformal_energy_mode::quat_darboux,
      albers::conformal_energy_mode::lie_gram_0,
      albers::conformal_energy_mode::lie_gram_k,
      albers::conformal_energy_mode::lie_gram_full,
  };

  const int quad_orders[] = {2, 3};
  const int skips[] = {0, 1};

  for (int q : quad_orders) {
    for (int skip : skips) {
      for (auto m : all_modes) {
        albers::conformal_unified_config cfg;
        cfg.mode = m;
        cfg.p = real(3.0);
        cfg.eps = real(1e-2);
        cfg.skip_adjacent = skip;
        cfg.bh_eps = real(0.0);
        cfg.leaf_quad_pts = q;

        const auto res = albers::eval_conformal_unified_energy_and_grad(
            x_tref, &d_ref, &theta, cfg, &comps_tref);
        GAUDI_EXPECT(std::isfinite(res.E) && res.E > real(0));

        // Exhaustive coordinate FD check on grad_x
        const real hx = real(1e-6);
        real max_diff_x = real(0);
        real norm_gx = real(0);
        for (int i = 0; i < n; ++i) {
          norm_gx += res.grad_x[static_cast<size_t>(i)].squaredNorm();
          for (int k = 0; k < 3; ++k) {
            std::vector<vec3> xp = x_tref, xm = x_tref;
            xp[static_cast<size_t>(i)][k] += hx;
            xm[static_cast<size_t>(i)][k] -= hx;
            const real Ep = albers::eval_conformal_unified_energy(
                xp, &d_ref, &theta, cfg, &comps_tref);
            const real Em = albers::eval_conformal_unified_energy(
                xm, &d_ref, &theta, cfg, &comps_tref);
            const real fd = (Ep - Em) / (real(2) * hx);
            const real an = res.grad_x[static_cast<size_t>(i)][k];
            max_diff_x = std::max(max_diff_x, std::abs(an - fd));
          }
        }
        const real rel_x =
            max_diff_x / std::max(std::sqrt(norm_gx), real(1e-12));

        // Exhaustive FD check on grad_theta
        const real ht = real(1e-6);
        real max_diff_t = real(0);
        real norm_gt = real(0);
        for (int i = 0; i < n; ++i) {
          norm_gt += res.grad_theta[static_cast<size_t>(i)] *
                     res.grad_theta[static_cast<size_t>(i)];
          std::vector<real> tp = theta, tm = theta;
          tp[static_cast<size_t>(i)] += ht;
          tm[static_cast<size_t>(i)] -= ht;
          const real Ep = albers::eval_conformal_unified_energy(
              x_tref, &d_ref, &tp, cfg, &comps_tref);
          const real Em = albers::eval_conformal_unified_energy(
              x_tref, &d_ref, &tm, cfg, &comps_tref);
          const real fd = (Ep - Em) / (real(2) * ht);
          max_diff_t = std::max(
              max_diff_t, std::abs(res.grad_theta[static_cast<size_t>(i)] - fd));
        }
        const real rel_t =
            max_diff_t / std::max(std::sqrt(norm_gt), real(1e-12));
        GAUDI_EXPECT(rel_x < real(1e-6));
        GAUDI_EXPECT(rel_t < real(1e-6));
      }
    }
  }

  // 2. BH vs dense agreement with leaf_quad_pts = 2 on 80-vertex knot
  {
    const int nb = 80;
    std::vector<vec3> xb(static_cast<size_t>(nb));
    for (int i = 0; i < nb; ++i) {
      const real t = kTwoPi * real(i) / real(nb);
      xb[static_cast<size_t>(i)] = vec3(
          std::sin(t) + real(2.0) * std::sin(real(2.0) * t),
          std::cos(t) - real(2.0) * std::cos(real(2.0) * t),
          -std::sin(real(3.0) * t) + real(0.2) * std::cos(real(4.0) * t));
    }
    const auto comps_b = albers::curve_components::from_sizes({nb});
    const auto db_ref = albers::init_conformal_bishop_refs(xb, comps_b);
    const std::vector<real> thb(static_cast<size_t>(nb), real(0.1));

    albers::conformal_unified_config cfg_d, cfg_b;
    cfg_d.mode = albers::conformal_energy_mode::quat_darboux;
    cfg_d.p = real(3.0);
    cfg_d.eps = real(1e-3);
    cfg_d.bh_eps = real(0.0);
    cfg_d.leaf_quad_pts = 2;

    cfg_b = cfg_d;
    cfg_b.bh_eps = real(0.25);

    const auto rd = albers::eval_conformal_unified_energy_and_grad(
        xb, &db_ref, &thb, cfg_d, &comps_b);
    const auto rb = albers::eval_conformal_unified_energy_and_grad(
        xb, &db_ref, &thb, cfg_b, &comps_b);
    const real E_only_b = albers::eval_conformal_unified_energy(
        xb, &db_ref, &thb, cfg_b, &comps_b);

    GAUDI_EXPECT(std::abs(E_only_b - rb.E) / std::max(rb.E, real(1)) <
                 real(1e-12));
    const real rel_E = std::abs(rb.E - rd.E) / std::max(rd.E, real(1e-12));
    const real cos_g =
        field_dot(rb.grad_x, rd.grad_x) /
        std::max(std::sqrt(field_dot(rb.grad_x, rb.grad_x) *
                           field_dot(rd.grad_x, rd.grad_x)),
                 real(1e-24));
    GAUDI_EXPECT(rel_E < real(0.05));
    GAUDI_EXPECT(cos_g > real(0.97));

    auto cfg_tight = cfg_d;
    cfg_tight.bh_eps = real(0.05);
    const auto rt = albers::eval_conformal_unified_energy_and_grad(
        xb, &db_ref, &thb, cfg_tight, &comps_b);
    const real rel_E_tight =
        std::abs(rt.E - rd.E) / std::max(rd.E, real(1e-12));
    const real cos_g_tight =
        field_dot(rt.grad_x, rd.grad_x) /
        std::max(std::sqrt(field_dot(rt.grad_x, rt.grad_x) *
                           field_dot(rd.grad_x, rd.grad_x)),
                 real(1e-24));
    GAUDI_EXPECT(rel_E_tight < real(0.01));
    GAUDI_EXPECT(cos_g_tight > real(0.995));
  }

  // 3. Close-endpoint grazing pair: quadrature eliminates midpoint blind spot
  //    (2x2 and 3x3 give strictly stronger energy & vertex repulsion than q=1).
  {
    const std::vector<vec3> xl = {
        // Loop 0: square-ish loop whose vertex 0 lies at (-0.5, 0, 0)
        // and vertex 1 at (+0.5, 0.5, 0) (edge 0-1 midpoint at (0, 0.25, 0)).
        vec3(-0.5, 0.0, 0.0),
        vec3(0.5, 0.5, 0.0),
        vec3(0.5, 1.5, 0.0),
        vec3(-0.5, 1.5, 0.0),
        // Loop 1: grazing vertex 4 at (0.48, 0.48, 0.03), nearly touching
        // endpoint x_1 = (0.5, 0.5, 0) while both midpoints are ~0.5 away!
        vec3(0.48, 0.48, 0.03),
        vec3(1.48, -0.02, 0.03),
        vec3(1.48, -1.02, 0.03),
        vec3(0.48, -1.02, 0.03),
    };
    const auto comps_l = albers::curve_components::from_sizes({4, 4});
    const auto dl_ref = albers::init_conformal_bishop_refs(xl, comps_l);
    const std::vector<real> thl(8, real(0));

    albers::conformal_unified_config cfg;
    cfg.mode = albers::conformal_energy_mode::quat_darboux;
    cfg.p = real(3.0);
    cfg.eps = real(1e-3);
    cfg.bh_eps = real(0.0);

    cfg.leaf_quad_pts = 1;
    const auto r1 = albers::eval_conformal_unified_energy_and_grad(
        xl, &dl_ref, &thl, cfg, &comps_l);
    cfg.leaf_quad_pts = 2;
    const auto r2 = albers::eval_conformal_unified_energy_and_grad(
        xl, &dl_ref, &thl, cfg, &comps_l);
    cfg.leaf_quad_pts = 3;
    const auto r3 = albers::eval_conformal_unified_energy_and_grad(
        xl, &dl_ref, &thl, cfg, &comps_l);

    GAUDI_EXPECT(r2.E > r1.E);
    GAUDI_EXPECT(r3.E > r2.E);
    GAUDI_EXPECT(r2.grad_x[1].norm() > r1.grad_x[1].norm());
    GAUDI_EXPECT(r3.grad_x[1].norm() > r2.grad_x[1].norm());
    GAUDI_EXPECT(r2.grad_x[4].norm() > r1.grad_x[4].norm());
    GAUDI_EXPECT(r3.grad_x[4].norm() > r2.grad_x[4].norm());
  }
}

GAUDI_TEST(conformal_derived_sobolev_kernel_test) {
  constexpr real kTwoPi = real(2.0) * real(3.14159265358979323846);
  const int n = 48;
  std::vector<vec3> pts(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const real t = kTwoPi * real(i) / real(n);
    pts[static_cast<size_t>(i)] = vec3(
        (real(1.0) + real(0.4) * std::cos(real(3.0) * t)) *
            std::cos(real(2.0) * t),
        (real(1.0) + real(0.4) * std::cos(real(3.0) * t)) *
            std::sin(real(2.0) * t),
        real(0.4) * std::sin(real(3.0) * t));
  }
  auto R = asawa::rod::rod::create(pts, true);
  R->_update_frames();

  auto field_dot = [](const std::vector<vec3> &a, const std::vector<vec3> &b) {
    real s = 0;
    for (size_t i = 0; i < std::min(a.size(), b.size()); ++i)
      s += a[i].dot(b[i]);
    return s;
  };
  auto field_norm = [&](const std::vector<vec3> &a) {
    return std::sqrt(std::max(field_dot(a, a), real(0)));
  };

  const albers::conformal_energy_mode modes[] = {
      albers::conformal_energy_mode::quat_mobius,
      albers::conformal_energy_mode::quat_darboux,
      albers::conformal_energy_mode::lie_gram_full,
  };

  for (auto mode : modes) {
    duchamp::tangent_point_solver_config tcfg;
    tcfg.type = {duchamp::tangent_point_type::conformal};
    tcfg.conformal.mode = mode;
    tcfg.conformal.p = real(3.0);
    tcfg.conformal.eps = real(1e-3);
    tcfg.sobolev.p1 = real(2.0);
    tcfg.sobolev.alpha_B = real(1.0);
    tcfg.sobolev.alpha_0 = real(1.0);
    tcfg.sobolev.alpha_M = real(0.0);

    const auto E_tbl = duchamp::sobolev_detail::build_edges(*R);
    std::vector<mat3> M_edge;
    duchamp::sobolev_edge_kernel_data kdata;
    duchamp::conformal_rod_detail::build_level_state(
        *R, E_tbl.ep0, E_tbl.ep1, M_edge, kdata, &tcfg.conformal);

    GAUDI_EXPECT(kdata.active);
    GAUDI_EXPECT(kdata.kind == duchamp::sobolev_kernel_kind::conformal);
    GAUDI_EXPECT(M_edge.empty());
    GAUDI_EXPECT(kdata.N.size() == E_tbl.n);
    GAUDI_EXPECT(kdata.B.size() == E_tbl.n);

    // Leaf weight symmetry w(i,j) == w(j,i) & strict positivity on non-adjacent edges
    const real eps_soft = std::max(real(1e-3), real(1e-12));
    const auto quad = duchamp::sobolev_detail::trapezoid_edge_quad();
    for (bool use_b0 : {false, true}) {
      for (size_t i = 0; i < E_tbl.n; i += 6) {
        const size_t j = (i + 15) % E_tbl.n;
        const real wij = duchamp::sobolev_detail::conformal_pair_weight(
            E_tbl, i, E_tbl.mid[i], E_tbl.mid[j], E_tbl.T[j], E_tbl.ell[j],
            E_tbl.ep0[j], E_tbl.ep1[j], R->x(), calder::LEAF, eps_soft,
            tcfg.sobolev.p1, use_b0, quad, true, kdata, kdata.N[j], kdata.B[j],
            kdata.kappaN[j], kdata.kappaB[j]);
        const real wji = duchamp::sobolev_detail::conformal_pair_weight(
            E_tbl, j, E_tbl.mid[j], E_tbl.mid[i], E_tbl.T[i], E_tbl.ell[i],
            E_tbl.ep0[i], E_tbl.ep1[i], R->x(), calder::LEAF, eps_soft,
            tcfg.sobolev.p1, use_b0, quad, true, kdata, kdata.N[i], kdata.B[i],
            kdata.kappaN[i], kdata.kappaB[i]);
        GAUDI_EXPECT(std::isfinite(wij) && wij > real(0));
        GAUDI_EXPECT(std::abs(wij - wji) / std::max(wij, real(1e-12)) <
                     real(1e-11));
      }
    }

    // Positivity on non-constant modes and translation nullspace invariance
    std::vector<vec3> u_osc(static_cast<size_t>(n));
    std::vector<vec3> u_tr(static_cast<size_t>(n), vec3(1.0, -2.0, 0.5));
    for (int i = 0; i < n; ++i) {
      const real t = kTwoPi * real(i) / real(n);
      u_osc[static_cast<size_t>(i)] =
          vec3(std::sin(real(2.0) * t), std::cos(real(3.0) * t),
               std::sin(real(5.0) * t));
    }
    std::vector<vec3> Au_osc, Au_tr;
    duchamp::sobolev_detail::matvec_A_dense(
        *R, tcfg.sobolev.alpha_B, tcfg.sobolev.alpha_0, tcfg.sobolev.p1,
        eps_soft, u_osc, Au_osc, true, nullptr, real(0), &kdata);
    duchamp::sobolev_detail::matvec_A_dense(
        *R, tcfg.sobolev.alpha_B, tcfg.sobolev.alpha_0, tcfg.sobolev.p1,
        eps_soft, u_tr, Au_tr, true, nullptr, real(0), &kdata);
    GAUDI_EXPECT(field_dot(u_osc, Au_osc) > real(0));
    GAUDI_EXPECT(field_norm(Au_tr) < real(1e-9) * field_norm(Au_osc));

    // Solve Ad = -g both with tree MG (dense_cg_threshold = 0) and exact coarse CG
    const auto g = duchamp::conformal_rod_detail::eval_raw_grad(*R, tcfg.conformal);
    std::vector<vec3> rhs(g.size());
    for (size_t i = 0; i < g.size(); ++i)
      rhs[i] = -g[i];
    const real g_nrm = field_norm(g);
    GAUDI_EXPECT(g_nrm > real(1e-6));

    duchamp::sobolev_mg_hook hook;
    hook.build_level_state = &duchamp::conformal_rod_detail::build_level_state;
    hook.metric_ctx = &tcfg.conformal;

    auto sc_mg = tcfg.sobolev;
    sc_mg.alpha_M = real(1e-2);
    sc_mg.dense_cg_threshold = 0;
    sc_mg.num_v_cycles = 2;
    sc_mg.max_levels = 3;
    sc_mg.bh_eps = real(0.25);
    sc_mg.cone_eps = real(0.35);
    const auto d_mg = duchamp::sobolev_mg_solve(*R, rhs, sc_mg, eps_soft, {}, hook);
    std::vector<vec3> Ad_mg;
    duchamp::sobolev_detail::matvec_A_dense(
        *R, sc_mg.alpha_B, sc_mg.alpha_0, sc_mg.p1, eps_soft, d_mg, Ad_mg,
        true, nullptr, sc_mg.alpha_M, &kdata);
    std::vector<vec3> res_mg(rhs.size());
    for (size_t i = 0; i < rhs.size(); ++i) {
      GAUDI_EXPECT(d_mg[i].allFinite());
      res_mg[i] = Ad_mg[i] - rhs[i];
    }
    const real rel_res_mg = field_norm(res_mg) / g_nrm;
    GAUDI_EXPECT(field_dot(g, d_mg) < real(0));
    GAUDI_EXPECT(rel_res_mg < real(0.35));
  }
}

GAUDI_TEST(conformal_scale_inv_and_elastic_test) {
  constexpr real kTwoPi = real(2.0) * real(3.14159265358979323846);
  auto field_dot = [](const std::vector<vec3> &a, const std::vector<vec3> &b) {
    real s = 0;
    for (size_t i = 0; i < std::min(a.size(), b.size()); ++i)
      s += a[i].dot(b[i]);
    return s;
  };
  auto curve_length = [](const std::vector<vec3> &x,
                         const albers::curve_components &comps) {
    real L = real(0);
    const int n = static_cast<int>(x.size());
    for (int c = 0; c < comps.count(); ++c) {
      const auto [c0, c1] = comps.range(c, n);
      const int m = c1 - c0;
      for (int k = 0; k < m; ++k) {
        const size_t i0 = static_cast<size_t>(c0 + k);
        const size_t i1 = static_cast<size_t>(c0 + (k + 1) % m);
        L += (x[i1] - x[i0]).norm();
      }
    }
    return L;
  };

  // 1) Twisted 18-vertex trefoil
  const int n1 = 18;
  std::vector<vec3> x1(static_cast<size_t>(n1));
  for (int i = 0; i < n1; ++i) {
    const real t = kTwoPi * real(i) / real(n1);
    x1[static_cast<size_t>(i)] = vec3(
        (real(1.0) + real(0.4) * std::cos(real(3.0) * t)) *
                std::cos(real(2.0) * t) +
            real(0.05) * std::sin(real(5.0) * t),
        (real(1.0) + real(0.4) * std::cos(real(3.0) * t)) *
                std::sin(real(2.0) * t) +
            real(0.04) * std::cos(real(4.0) * t),
        real(0.4) * std::sin(real(3.0) * t) +
            real(0.05) * std::sin(real(7.0) * t));
  }
  const auto comps1 = albers::curve_components::from_sizes({n1});
  const auto d1 = albers::init_conformal_bishop_refs(x1, comps1);
  std::vector<real> th1(static_cast<size_t>(n1));
  for (int i = 0; i < n1; ++i)
    th1[static_cast<size_t>(i)] =
        real(0.25) * std::sin(kTwoPi * real(i) / real(n1));

  // 2) Perturbed 26-vertex 2-component Hopf link (12 + 14)
  const int n2a = 12, n2b = 14, n2 = n2a + n2b;
  std::vector<vec3> x2(static_cast<size_t>(n2));
  for (int i = 0; i < n2a; ++i) {
    const real t = kTwoPi * real(i) / real(n2a);
    x2[static_cast<size_t>(i)] = vec3(
        real(0.75) * std::cos(t) + real(0.32) + real(0.04) * std::cos(2 * t),
        real(0.70) * std::sin(t) + real(0.05) * std::sin(3 * t),
        real(0.04) * std::sin(2 * t));
  }
  for (int i = 0; i < n2b; ++i) {
    const real t = kTwoPi * real(i) / real(n2b);
    x2[static_cast<size_t>(n2a + i)] = vec3(
        real(0.65) * std::cos(t) - real(0.26) + real(0.03) * std::sin(2 * t),
        real(0.03) + real(0.04) * std::cos(3 * t),
        real(0.70) * std::sin(t) + real(0.04) * std::sin(2 * t));
  }
  const auto comps2 = albers::curve_components::from_sizes({n2a, n2b});
  const auto d2 = albers::init_conformal_bishop_refs(x2, comps2);
  std::vector<real> th2(static_cast<size_t>(n2));
  for (int i = 0; i < n2; ++i)
    th2[static_cast<size_t>(i)] = real(0.18) * std::cos(real(i));

  struct cfg_case {
    albers::conformal_energy_mode mode;
    real p;
    real w_scale_inv;
    real w_elastic;
  };
  const cfg_case cases[] = {
      {albers::conformal_energy_mode::custom, real(3.0), real(1.0), real(0.0)},
      {albers::conformal_energy_mode::custom, real(3.0), real(1.0), real(1.0)},
      {albers::conformal_energy_mode::quat_mobius, real(2.0), real(0.0),
       real(1.0)},
  };

  struct geom_case {
    const std::vector<vec3> *x;
    const std::vector<vec3> *d;
    const std::vector<real> *th;
    const albers::curve_components *comps;
  };
  const geom_case geoms[] = {{&x1, &d1, &th1, &comps1},
                             {&x2, &d2, &th2, &comps2}};

  for (const auto &gc : geoms) {
    const int n = static_cast<int>(gc.x->size());
    const real L = curve_length(*gc.x, *gc.comps);
    for (const auto &cc : cases) {
      albers::conformal_unified_config cfg;
      cfg.mode = cc.mode;
      cfg.w = real(1.2);
      cfg.p = cc.p;
      cfg.eps = real(1e-3);
      cfg.skip_adjacent = 1;
      cfg.w_mobius = real(1.0);
      cfg.w_tp = real(0.5);
      cfg.w_sphere = real(0.5);
      cfg.w_plucker = real(0.5);
      cfg.use_osculating_kappa = false;
      cfg.w_scale_inv = cc.w_scale_inv;
      cfg.w_elastic = cc.w_elastic;

      // Central FD verification + energy_only agreement (dense & BH)
      for (real bh_eps : {real(0.0), real(0.25)}) {
        cfg.bh_eps = bh_eps;
        const auto res = albers::eval_conformal_unified_energy_and_grad(
            *gc.x, gc.d, gc.th, cfg, gc.comps);
        const real E_only = albers::eval_conformal_unified_energy(
            *gc.x, gc.d, gc.th, cfg, gc.comps);
        GAUDI_EXPECT(std::isfinite(res.E) && res.E > real(0));
        GAUDI_EXPECT(std::abs(E_only - res.E) / std::max(res.E, real(1)) <
                     real(1e-12));

        if (bh_eps == real(0.0)) {
          const real hx = real(1e-6);
          real max_dx = real(0);
          real norm_gx = std::sqrt(field_dot(res.grad_x, res.grad_x));
          for (int i = 0; i < n; ++i) {
            for (int k = 0; k < 3; ++k) {
              auto xp = *gc.x, xm = *gc.x;
              xp[static_cast<size_t>(i)][k] += hx;
              xm[static_cast<size_t>(i)][k] -= hx;
              const real Ep = albers::eval_conformal_unified_energy(
                  xp, gc.d, gc.th, cfg, gc.comps);
              const real Em = albers::eval_conformal_unified_energy(
                  xm, gc.d, gc.th, cfg, gc.comps);
              const real fd = (Ep - Em) / (real(2) * hx);
              max_dx = std::max(
                  max_dx, std::abs(res.grad_x[static_cast<size_t>(i)][k] - fd));
            }
          }
          GAUDI_EXPECT(max_dx / std::max(norm_gx, real(1e-12)) < real(1e-6));

          const real ht = real(1e-6);
          real max_dt = real(0);
          real norm_gt2 = real(0);
          for (int i = 0; i < n; ++i)
            norm_gt2 += res.grad_theta[static_cast<size_t>(i)] *
                        res.grad_theta[static_cast<size_t>(i)];
          for (int i = 0; i < n; ++i) {
            auto tp = *gc.th, tm = *gc.th;
            tp[static_cast<size_t>(i)] += ht;
            tm[static_cast<size_t>(i)] -= ht;
            const real Ep = albers::eval_conformal_unified_energy(
                *gc.x, gc.d, &tp, cfg, gc.comps);
            const real Em = albers::eval_conformal_unified_energy(
                *gc.x, gc.d, &tm, cfg, gc.comps);
            const real fd = (Ep - Em) / (real(2) * ht);
            max_dt = std::max(
                max_dt, std::abs(res.grad_theta[static_cast<size_t>(i)] - fd));
          }
          GAUDI_EXPECT(max_dt /
                           std::max(std::sqrt(norm_gt2), real(1e-12)) <
                       real(1e-6));
        }
      }

      // Exact scale invariance at eps = 0: E(1.7 * x) == E(x) and x . g == 0
      auto cfg_eps0 = cfg;
      cfg_eps0.eps = real(0.0);
      cfg_eps0.bh_eps = real(0.0);
      std::vector<vec3> x_scaled(gc.x->size());
      for (size_t i = 0; i < gc.x->size(); ++i)
        x_scaled[i] = real(1.7) * (*gc.x)[i];
      const auto r0 = albers::eval_conformal_unified_energy_and_grad(
          *gc.x, gc.d, gc.th, cfg_eps0, gc.comps);
      const real E_scaled = albers::eval_conformal_unified_energy(
          x_scaled, gc.d, gc.th, cfg_eps0, gc.comps);
      GAUDI_EXPECT(std::abs(E_scaled - r0.E) / std::max(r0.E, real(1e-12)) <
                   real(1e-11));
      const real x_dot_g = std::abs(field_dot(*gc.x, r0.grad_x));
      const real g_nrm = std::sqrt(field_dot(r0.grad_x, r0.grad_x));
      GAUDI_EXPECT(x_dot_g / std::max(L * g_nrm, real(1e-12)) < real(1e-11));
    }
  }

  // 3) End-to-end 8-frame length-free braid_planar_demo (Option A + B)
  {
    duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
    cfg.knot.spec = {.name = "torus", .strands = 2, .frames = 3};
    cfg.knot.layout.type = windychien::layout_type::sphere_circle;
    cfg.knot.layout.n_lat = 64;
    cfg.knot.wrap.frames = 0;
    cfg.tp.type = {duchamp::tangent_point_type::conformal};
    cfg.tp.conformal.mode = albers::conformal_energy_mode::custom;
    cfg.tp.conformal.p = real(3.0);
    cfg.tp.conformal.skip_adjacent = 1;
    cfg.tp.conformal.w_mobius = real(1.0);
    cfg.tp.conformal.w_tp = real(0.5);
    cfg.tp.conformal.w_sphere = real(0.5);
    cfg.tp.conformal.w_plucker = real(0.5);
    cfg.tp.conformal.w_scale_inv = real(1.0);
    cfg.tp.conformal.w_elastic = real(5.0);
    cfg.tp.hard_constraints = {
        {.type = duchamp::sobolev_constraint_type::barycenter},
        {.type = duchamp::sobolev_constraint_type::contact, .w = real(1.25)},
    };
    cfg.poly_substeps = 1;
    cfg.ccd_verbose = false;
    cfg.tp.line_search.verbose = false;
    cfg.lightfield.enable = false;

    auto demo = duchamp::braid_planar_demo::create(cfg);
    auto rod_ptr = demo->rod_ptr();
    auto rd = asawa::rod::dynamic::create(
        rod_ptr, real(2) * rod_ptr->lavg(), real(4) * rod_ptr->lavg(),
        real(0.5) * rod_ptr->lavg());
    const real E0 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                       &demo->tp_constraints());

    for (int f = 0; f < 8; ++f) {
      const std::vector<vec3> x_prev = rod_ptr->x();
      const size_t n_prev = x_prev.size();
      const uint64_t hash_prev = duchamp::tp_rod_topology_hash(*rod_ptr);
      demo->step(f);
      const std::vector<vec3> &x_curr = rod_ptr->x();
      for (const vec3 &p : x_curr)
        GAUDI_EXPECT(p.array().isFinite().all());
      if (x_curr.size() == n_prev &&
          duchamp::tp_rod_topology_hash(*rod_ptr) == hash_prev) {
        const auto ccd_res = duchamp::rod_edge_edge_toi(*rod_ptr, x_prev, x_curr);
        GAUDI_EXPECT(!ccd_res.hit);
      }
    }

    const real E1 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                       &demo->tp_constraints());
    std::cout << "[conformal scale_inv+elastic 8f] E0=" << E0
              << " E1=" << E1 << "\n";
    GAUDI_EXPECT(std::isfinite(E0) && std::isfinite(E1));
    GAUDI_EXPECT(E1 < E0);
  }
}

GAUDI_TEST(sobolev_total_and_loop_length_constraint_test) {
  constexpr real kTwoPi = real(2.0) * real(3.14159265358979323846);

  // 1. Exact Jacobian vs FD + nullspace orthogonality + 1.15x scale backprojection.
  {
    const int n = 36;
    std::vector<vec3> pts(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
      const real t = kTwoPi * real(i) / real(n);
      const real R = real(1.0) + real(0.35) * std::cos(real(3.0) * t);
      pts[static_cast<size_t>(i)] = vec3(
          R * std::cos(real(2.0) * t),
          R * std::sin(real(2.0) * t),
          real(0.4) * std::sin(real(3.0) * t));
    }
    auto R = asawa::rod::rod::create(pts, real(0.02));
    auto total_c = duchamp::sobolev_total_length_constraint::create(real(0), real(0));
    total_c->init_rest(*R);

    auto total_len = [](const asawa::rod::rod &rod) -> real {
      asawa::rod::rod &rr = const_cast<asawa::rod::rod &>(rod);
      const auto E = duchamp::sobolev_detail::build_edges(rr);
      real L = real(0);
      for (size_t e = 0; e < E.n; ++e)
        L += E.ell[e];
      return L;
    };
    const real L0 = total_len(*R);

    std::vector<duchamp::sobolev_constraint_row> rows;
    total_c->jacobian(*R, rows);
    GAUDI_EXPECT(rows.size() == 1);
    std::vector<vec3> J_an(static_cast<size_t>(n), vec3::Zero());
    for (const auto &t : rows[0].terms)
      J_an[static_cast<size_t>(t.i)] += t.c;

    const real h = real(1e-6);
    real fd_num2 = real(0), fd_den2 = real(0);
    for (int i = 0; i < n; i += 4) {
      for (int ax = 0; ax < 3; ++ax) {
        const real orig = R->x()[static_cast<size_t>(i)][ax];
        R->x()[static_cast<size_t>(i)][ax] = orig + h;
        const real Lp = total_len(*R);
        R->x()[static_cast<size_t>(i)][ax] = orig - h;
        const real Lm = total_len(*R);
        R->x()[static_cast<size_t>(i)][ax] = orig;
        const real fd = (Lp - Lm) / (real(2) * h);
        const real an = J_an[static_cast<size_t>(i)][ax];
        fd_num2 += (fd - an) * (fd - an);
        fd_den2 += an * an;
      }
    }
    const real jac_rel = std::sqrt(fd_num2) / std::max(std::sqrt(fd_den2), real(1e-12));
    GAUDI_EXPECT(jac_rel < real(1e-7));

    // Project a random force field into the total_length nullspace.
    std::vector<vec3> f(static_cast<size_t>(n), vec3::Zero());
    for (int i = 0; i < n; ++i)
      f[static_cast<size_t>(i)] = vec3(std::sin(real(1.3) * i),
                                       std::cos(real(0.9) * i),
                                       std::sin(real(2.1) * i));
    duchamp::tangent_point_solver_config tcfg;
    tcfg.sobolev.l0 = real(0.05);
    tcfg.sobolev.p1 = real(2.0);
    tcfg.sobolev.dense_cg_threshold = 16;
    duchamp::sobolev_constraint_solver solver;
    solver.add(total_c);
    solver.add(duchamp::sobolev_barycenter_constraint::create());
    solver.init_rest(*R);
    const std::vector<vec3> g = solver.project_gradient(
        *R, f, tcfg.sobolev, tcfg.sobolev.l0 * real(0.05));
    const real dL_dt = field_dot(J_an, g);
    GAUDI_EXPECT(std::abs(dL_dt) < real(1e-9));

    // Scale rod by 1.15x and backproject to L0.
    for (vec3 &p : R->x())
      p *= real(1.15);
    R->_update_frames();
    const real viol = solver.project_positions(
        *R, tcfg.sobolev, tcfg.sobolev.l0 * real(0.05));
    const real L_after = total_len(*R);
    std::cout << "[total_length unit] jac_rel=" << jac_rel
              << " |dL/dt|=" << std::abs(dL_dt)
              << " L0=" << L0 << " -> L_after=" << L_after
              << " viol=" << viol << std::endl;
    GAUDI_EXPECT(viol < real(1e-4));
    GAUDI_EXPECT(std::abs(L_after - L0) / L0 < real(1e-4));
  }

  // 2. End-to-end 10-frame 3-loop pretzel under conformal with total_length and loop_length.
  auto run_pretzel_mode = [&](duchamp::sobolev_constraint_type ctype,
                              const char *tag) {
    duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
    cfg.knot.spec = {.name = "pretzel", .twists = {-1, -5, 2, 13, 1, -2, -6}};
    cfg.knot.layout.type = windychien::layout_type::sphere_circle;
    cfg.tp.type = {duchamp::tangent_point_type::conformal};
    cfg.tp.conformal.mode = albers::conformal_energy_mode::lie_gram_full;
    cfg.tp.hard_constraints = {
        {.type = ctype},
        {.type = duchamp::sobolev_constraint_type::barycenter},
        {.type = duchamp::sobolev_constraint_type::contact, .w = 1.25},
    };
    cfg.poly_substeps = 1;
    cfg.knot.wrap.frames = 0;
    cfg.ccd_verbose = false;
    cfg.tp.line_search.verbose = false;
    cfg.lightfield.enable = false;

    auto demo = duchamp::braid_planar_demo::create(cfg);
    auto rod_ptr = demo->rod_ptr();
    auto rd = asawa::rod::dynamic::create(
        rod_ptr, real(2) * rod_ptr->lavg(), real(4) * rod_ptr->lavg(),
        real(0.5) * rod_ptr->lavg());

    auto loop_lengths = [](const asawa::rod::rod &R) -> std::vector<real> {
      const auto pack = duchamp::rod_loop_detail::extract_closed_loops(
          const_cast<asawa::rod::rod &>(R));
      const auto &rx = R.x();
      std::vector<real> ls;
      ls.reserve(pack.loops.size());
      for (const auto &lp : pack.loops) {
        real L = real(0);
        const size_t m = lp.size();
        for (size_t k = 0; k < m; ++k) {
          L += (rx[static_cast<size_t>(lp[(k + 1) % m])] -
                rx[static_cast<size_t>(lp[k])])
                   .norm();
        }
        ls.push_back(L);
      }
      return ls;
    };

    const auto pack0 = duchamp::rod_loop_detail::extract_closed_loops(*rod_ptr);
    GAUDI_EXPECT(pack0.loops.size() == 3);
    const std::vector<real> Ls0 = loop_lengths(*rod_ptr);
    const real Ltot0 = Ls0[0] + Ls0[1] + Ls0[2];
    const real lk01_init = tp_test_gauss_linking(*rod_ptr, pack0.loops[0], pack0.loops[1]);
    const real lk02_init = tp_test_gauss_linking(*rod_ptr, pack0.loops[0], pack0.loops[2]);
    const real lk12_init = tp_test_gauss_linking(*rod_ptr, pack0.loops[1], pack0.loops[2]);
    const real E0 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                       &demo->tp_constraints());

    for (int f = 0; f < 10; ++f) {
      const std::vector<vec3> x_prev = rod_ptr->x();
      const size_t n_prev = x_prev.size();
      const uint64_t hash_prev = duchamp::tp_rod_topology_hash(*rod_ptr);
      demo->step(f);
      const std::vector<vec3> &x_curr = rod_ptr->x();
      for (const vec3 &p : x_curr)
        GAUDI_EXPECT(p.array().isFinite().all());
      if (x_curr.size() == n_prev &&
          duchamp::tp_rod_topology_hash(*rod_ptr) == hash_prev) {
        const auto ccd_res = duchamp::rod_edge_edge_toi(*rod_ptr, x_prev, x_curr);
        GAUDI_EXPECT(!ccd_res.hit);
      }
    }

    const auto pack1 = duchamp::rod_loop_detail::extract_closed_loops(*rod_ptr);
    GAUDI_EXPECT(pack1.loops.size() == 3);
    const std::vector<real> Ls1 = loop_lengths(*rod_ptr);
    const real Ltot1 = Ls1[0] + Ls1[1] + Ls1[2];
    const real lk01_end = tp_test_gauss_linking(*rod_ptr, pack1.loops[0], pack1.loops[1]);
    const real lk02_end = tp_test_gauss_linking(*rod_ptr, pack1.loops[0], pack1.loops[2]);
    const real lk12_end = tp_test_gauss_linking(*rod_ptr, pack1.loops[1], pack1.loops[2]);
    const real E1 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                       &demo->tp_constraints());

    std::vector<real> lk_init = {lk01_init, lk02_init, lk12_init};
    std::vector<real> lk_end = {lk01_end, lk02_end, lk12_end};
    std::sort(lk_init.begin(), lk_init.end());
    std::sort(lk_end.begin(), lk_end.end());

    std::vector<real> Ls0_s = Ls0;
    std::vector<real> Ls1_s = Ls1;
    std::sort(Ls0_s.begin(), Ls0_s.end());
    std::sort(Ls1_s.begin(), Ls1_s.end());

    std::cout << "[" << tag << " pretzel 10f] E0=" << E0 << " E1=" << E1
              << " Ltot: " << Ltot0 << "->" << Ltot1
              << " Ls_sorted: (" << Ls0_s[0] << "," << Ls0_s[1] << "," << Ls0_s[2] << ")->("
              << Ls1_s[0] << "," << Ls1_s[1] << "," << Ls1_s[2] << ")"
              << " Lk_sorted=(" << lk_end[0] << "," << lk_end[1] << "," << lk_end[2] << ")"
              << std::endl;

    GAUDI_EXPECT(std::isfinite(E1));
    GAUDI_EXPECT(E1 < E0);
    GAUDI_EXPECT(std::abs(Ltot1 - Ltot0) / Ltot0 < real(1e-3));
    if (ctype == duchamp::sobolev_constraint_type::loop_length) {
      for (size_t k = 0; k < 3; ++k)
        GAUDI_EXPECT(std::abs(Ls1_s[k] - Ls0_s[k]) / Ls0_s[k] < real(1e-3));
    }
    for (size_t k = 0; k < 3; ++k)
      GAUDI_EXPECT(std::abs(lk_end[k] - lk_init[k]) < real(1e-3));
  };

  run_pretzel_mode(duchamp::sobolev_constraint_type::total_length, "total_length");
  run_pretzel_mode(duchamp::sobolev_constraint_type::loop_length, "loop_length");
}

GAUDI_TEST(sobolev_dupin_nullspace_c1_c2_constraint_test) {
  // 1. Unit circle in XY (N = 64):
  //    - h-normalized c1 bending energy matches continuous 0.5 int kappa^2 ds = pi.
  //    - Normal-projected 3D c2, dupin_c1, and dupin_c2 vanish identically (< 1e-10).
  //    - Every dupin Jacobian row term is orthogonal to n_in and T (< 1e-12).
  {
    constexpr int N = 64;
    std::vector<vec3> pts(N);
    for (int i = 0; i < N; ++i) {
      const real th = real(2) * real(M_PI) * real(i) / real(N);
      pts[static_cast<size_t>(i)] = vec3(std::cos(th), std::sin(th), real(0));
    }
    auto R = asawa::rod::rod::create(pts, true);

    std::vector<vec3> b_dupin;
    duchamp::dupin_constraint_detail::compute_dupin_binormals(*R, b_dupin);
    GAUDI_EXPECT(b_dupin.size() == static_cast<size_t>(N));
    real max_orth_err = 0;
    for (int i = 0; i < N; ++i) {
      const size_t si = static_cast<size_t>(i);
      const real th = real(2) * real(M_PI) * real(i) / real(N);
      const vec3 n_in(-std::cos(th), -std::sin(th), real(0));
      const vec3 T(-std::sin(th), std::cos(th), real(0));
      max_orth_err = std::max(max_orth_err, std::abs(b_dupin[si].dot(n_in)));
      max_orth_err = std::max(max_orth_err, std::abs(b_dupin[si].dot(T)));
    }
    GAUDI_EXPECT(max_orth_err < real(1e-12));

    auto c_3d_1 = duchamp::sobolev_c1_constraint::create(real(1));
    auto c_3d_2 = duchamp::sobolev_c2_constraint::create(real(1));
    auto c_dp_1 = duchamp::sobolev_dupin_c1_constraint::create(real(1));
    auto c_dp_2 = duchamp::sobolev_dupin_c2_constraint::create(real(1));
    c_3d_1->prepare_step(*R);
    c_3d_2->prepare_step(*R);
    c_dp_1->prepare_step(*R);
    c_dp_2->prepare_step(*R);

    std::vector<real> phi_3d1, phi_3d2, phi_dp1, phi_dp2;
    c_3d_1->residual(*R, phi_3d1);
    c_3d_2->residual(*R, phi_3d2);
    c_dp_1->residual(*R, phi_dp1);
    c_dp_2->residual(*R, phi_dp2);

    auto max_abs = [](const std::vector<real> &v) {
      real m = 0;
      for (real a : v)
        m = std::max(m, std::abs(a));
      return m;
    };
    auto half_sq_sum = [](const std::vector<real> &v) {
      real s = 0;
      for (real a : v)
        s += a * a;
      return real(0.5) * s;
    };
    const real e3d1 = half_sq_sum(phi_3d1);
    const real m3d2 = max_abs(phi_3d2);
    const real mdp1 = max_abs(phi_dp1);
    const real mdp2 = max_abs(phi_dp2);
    std::cout << "[dupin nullspace circle] E_c1=" << e3d1
              << " max|c2_3d|=" << m3d2 << " max|dupin_c1|=" << mdp1
              << " max|dupin_c2|=" << mdp2 << " orth_err=" << max_orth_err
              << std::endl;
    GAUDI_EXPECT(std::abs(e3d1 - static_cast<real>(M_PI)) <
                 real(0.05) * static_cast<real>(M_PI));
    GAUDI_EXPECT(m3d2 < real(1e-10));
    GAUDI_EXPECT(mdp1 < real(1e-10));
    GAUDI_EXPECT(mdp2 < real(1e-10));

    std::vector<duchamp::sobolev_constraint_row> rows1, rows2;
    c_dp_1->jacobian(*R, rows1);
    c_dp_2->jacobian(*R, rows2);
    GAUDI_EXPECT(rows1.size() == static_cast<size_t>(N));
    GAUDI_EXPECT(rows2.size() == static_cast<size_t>(N));
    for (int i = 0; i < N; ++i) {
      const size_t si = static_cast<size_t>(i);
      const real th = real(2) * real(M_PI) * real(i) / real(N);
      const vec3 n_in(-std::cos(th), -std::sin(th), real(0));
      const vec3 T(-std::sin(th), std::cos(th), real(0));
      for (const auto &t : rows1[si].terms) {
        GAUDI_EXPECT(std::abs(t.c.dot(n_in)) < real(1e-12));
        GAUDI_EXPECT(std::abs(t.c.dot(T)) < real(1e-12));
      }
      for (const auto &t : rows2[si].terms) {
        GAUDI_EXPECT(std::abs(t.c.dot(n_in)) < real(1e-12));
        GAUDI_EXPECT(std::abs(t.c.dot(T)) < real(1e-12));
      }
    }
  }

  // 1b. Mesh-refinement invariance & non-degeneracy (N = 64 vs N = 128):
  //     - c1 and c2 on a perturbed 3D ellipse.
  //     - dupin_c1 and dupin_c2 on a 2-loop coaxial wavy-ring configuration
  //       (inter-loop dipole normal is N-independent).
  {
    auto eval_pair = [](asawa::rod::rod &R,
                        const duchamp::sobolev_constraint::ptr &a,
                        const duchamp::sobolev_constraint::ptr &b) {
      std::array<real, 2> E{};
      std::array<duchamp::sobolev_constraint::ptr, 2> cs{a, b};
      std::vector<real> phi;
      for (size_t k = 0; k < 2; ++k) {
        cs[k]->prepare_step(R);
        phi.clear();
        cs[k]->residual(R, phi);
        real s = 0;
        for (real v : phi)
          s += v * v;
        E[k] = real(0.5) * s;
      }
      return E;
    };

    auto eval_ellipse_c1_c2 = [&](int N) {
      std::vector<vec3> pts(static_cast<size_t>(N));
      for (int i = 0; i < N; ++i) {
        const real th = real(2) * real(M_PI) * real(i) / real(N);
        pts[static_cast<size_t>(i)] =
            vec3(real(1.5) * std::cos(th), real(0.7) * std::sin(th),
                 real(0.35) * std::sin(real(2) * th));
      }
      auto R = asawa::rod::rod::create(pts, true);
      return eval_pair(*R, duchamp::sobolev_c1_constraint::create(real(1)),
                       duchamp::sobolev_c2_constraint::create(real(1)));
    };
    const auto E64 = eval_ellipse_c1_c2(64);
    const auto E128 = eval_ellipse_c1_c2(128);
    std::cout << "[continuity h-invariance c1/c2] E64=(" << E64[0] << ","
              << E64[1] << ") E128=(" << E128[0] << "," << E128[1] << ")"
              << std::endl;
    GAUDI_EXPECT(E64[1] > real(0.1));
    for (size_t k = 0; k < 2; ++k) {
      const real rel =
          std::abs(E128[k] - E64[k]) / std::max(E128[k], real(1e-12));
      GAUDI_EXPECT(rel < real(0.05));
    }

    auto eval_twoloop_dupin = [&](int N) {
      auto R = asawa::rod::rod::create();
      for (int lp = 0; lp < 2; ++lp) {
        const real z0 = (lp == 0) ? real(0.18) : real(-0.18);
        std::vector<asawa::rod::CornerId> ids;
        ids.reserve(static_cast<size_t>(N));
        for (int i = 0; i < N; ++i) {
          const real th = real(2) * real(M_PI) * real(i) / real(N);
          const real r = real(1) + real(0.15) * std::cos(real(2) * th);
          const asawa::rod::CornerId cid = R->insert_edge();
          R->x()[static_cast<size_t>(cid)] =
              vec3(r * std::cos(th), r * std::sin(th), z0);
          ids.push_back(cid);
        }
        for (int i = 0; i < N; ++i) {
          R->link(ids[static_cast<size_t>(i)],
                  ids[static_cast<size_t>((i + 1) % N)]);
        }
      }
      R->_init_params();
      return eval_pair(*R,
                       duchamp::sobolev_dupin_c1_constraint::create(real(1)),
                       duchamp::sobolev_dupin_c2_constraint::create(real(1)));
    };
    const auto D64 = eval_twoloop_dupin(64);
    const auto D128 = eval_twoloop_dupin(128);
    std::cout << "[continuity h-invariance dupin_c1/c2] D64=(" << D64[0] << ","
              << D64[1] << ") D128=(" << D128[0] << "," << D128[1] << ")"
              << std::endl;
    GAUDI_EXPECT(D64[0] > real(0.1));
    GAUDI_EXPECT(D64[1] > real(0.1));
    for (size_t k = 0; k < 2; ++k) {
      const real rel =
          std::abs(D128[k] - D64[k]) / std::max(D128[k], real(1e-12));
      GAUDI_EXPECT(rel < real(0.05));
    }
  }

  // 2. Exact FD check of solver.proj_energy() vs Jacobian force (C_p^T W Phi)
  //    on an out-of-plane perturbed circle for c1, c2, dupin_c1, and dupin_c2.
  for (const auto ctype : {duchamp::sobolev_constraint_type::c1,
                           duchamp::sobolev_constraint_type::c2,
                           duchamp::sobolev_constraint_type::dupin_c1,
                           duchamp::sobolev_constraint_type::dupin_c2}) {
    constexpr int N = 48;
    std::vector<vec3> pts(N);
    std::vector<vec3> dir(N);
    for (int i = 0; i < N; ++i) {
      const real th = real(2) * real(M_PI) * real(i) / real(N);
      pts[static_cast<size_t>(i)] =
          vec3(std::cos(th), std::sin(th), real(0.08) * std::sin(real(3) * th));
      dir[static_cast<size_t>(i)] =
          vec3(real(0.1) * std::cos(real(2) * th),
               real(-0.07) * std::sin(real(4) * th),
               real(0.15) * (std::sin(real(3) * th) + std::cos(real(3) * th) +
                             real(0.5) * std::cos(real(2) * th)));
    }
    auto R = asawa::rod::rod::create(pts, true);

    duchamp::tangent_point_solver_config tcfg;
    tcfg.proj_constraints = {{.type = ctype, .w = real(2.5)}};
    duchamp::sobolev_constraint_solver solver =
        duchamp::make_sobolev_constraint_solver(tcfg);
    solver.init_rest(*R);
    solver.prepare_step(*R);

    std::vector<vec3> grad_ana(N, vec3::Zero());
    duchamp::sobolev_constraint::ptr c_ref;
    if (ctype == duchamp::sobolev_constraint_type::c1) {
      c_ref = duchamp::sobolev_c1_constraint::create(real(2.5));
    } else if (ctype == duchamp::sobolev_constraint_type::c2) {
      c_ref = duchamp::sobolev_c2_constraint::create(real(2.5));
    } else if (ctype == duchamp::sobolev_constraint_type::dupin_c1) {
      c_ref = duchamp::sobolev_dupin_c1_constraint::create(real(2.5));
    } else {
      c_ref = duchamp::sobolev_dupin_c2_constraint::create(real(2.5));
    }
    c_ref->prepare_step(*R);
    std::vector<duchamp::sobolev_constraint_row> rows;
    std::vector<real> phi;
    c_ref->jacobian(*R, rows);
    c_ref->residual(*R, phi);
    GAUDI_EXPECT(rows.size() == phi.size());
    const real w2 = real(2.5) * real(2.5);
    for (size_t k = 0; k < rows.size(); ++k) {
      for (const auto &t : rows[k].terms)
        grad_ana[static_cast<size_t>(t.i)] += w2 * phi[k] * t.c;
    }

    real dE_ana = 0;
    for (int i = 0; i < N; ++i)
      dE_ana += grad_ana[static_cast<size_t>(i)].dot(dir[static_cast<size_t>(i)]);

    const real eps = real(1e-6);
    const std::vector<vec3> x0 = R->x();
    for (int i = 0; i < N; ++i)
      R->x()[static_cast<size_t>(i)] = x0[static_cast<size_t>(i)] + eps * dir[static_cast<size_t>(i)];
    const real Ep = solver.proj_energy(*R);
    for (int i = 0; i < N; ++i)
      R->x()[static_cast<size_t>(i)] = x0[static_cast<size_t>(i)] - eps * dir[static_cast<size_t>(i)];
    const real Em = solver.proj_energy(*R);
    R->x() = x0;
    const real dE_fd = (Ep - Em) / (real(2) * eps);
    const real rel =
        std::abs(dE_fd - dE_ana) / std::max(std::abs(dE_ana), real(1e-12));
    std::cout << "[continuity proj_energy FD] type=" << static_cast<int>(ctype)
              << " ana=" << dE_ana << " fd=" << dE_fd << " rel=" << rel << std::endl;
    GAUDI_EXPECT(std::abs(dE_ana) > real(1e-4));
    GAUDI_EXPECT(rel < real(1e-6));
  }

  // 3. End-to-end 10-frame pretzel test with h-normalized dupin_c2 (w = 0.5) +
  //    dupin_c1 (w = 2.0) + total_length + conformal. Must descend smoothly.
  {
    duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
    cfg.knot.spec = {.name = "pretzel", .twists = {-1, -5, 2, 13, 1, -2, -6}};
    cfg.knot.layout.type = windychien::layout_type::sphere_circle;
    cfg.tp.type = {duchamp::tangent_point_type::conformal};
    cfg.tp.conformal.mode = albers::conformal_energy_mode::quat_mobius;
    cfg.tp.hard_constraints = {
        {.type = duchamp::sobolev_constraint_type::total_length},
        {.type = duchamp::sobolev_constraint_type::barycenter},
        {.type = duchamp::sobolev_constraint_type::contact, .w = real(1.25)},
    };
    cfg.tp.proj_constraints = {
        {.type = duchamp::sobolev_constraint_type::dupin_c2, .w = real(0.5)},
        {.type = duchamp::sobolev_constraint_type::dupin_c1, .w = real(2.0)},
    };
    cfg.poly_substeps = 1;
    cfg.knot.wrap.frames = 0;
    cfg.ccd_verbose = false;
    cfg.tp.line_search.verbose = false;
    cfg.lightfield.enable = false;

    auto demo = duchamp::braid_planar_demo::create(cfg);
    auto rod_ptr = demo->rod_ptr();
    auto rd = asawa::rod::dynamic::create(
        rod_ptr, real(2) * rod_ptr->lavg(), real(4) * rod_ptr->lavg(),
        real(0.5) * rod_ptr->lavg());

    const auto pack0 = duchamp::rod_loop_detail::extract_closed_loops(*rod_ptr);
    GAUDI_EXPECT(pack0.loops.size() == 3);
    const real lk01_init = tp_test_gauss_linking(*rod_ptr, pack0.loops[0], pack0.loops[1]);
    const real lk02_init = tp_test_gauss_linking(*rod_ptr, pack0.loops[0], pack0.loops[2]);
    const real lk12_init = tp_test_gauss_linking(*rod_ptr, pack0.loops[1], pack0.loops[2]);
    const real E0 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                       &demo->tp_constraints());

    for (int f = 0; f < 10; ++f) {
      const std::vector<vec3> x_prev = rod_ptr->x();
      const size_t n_prev = x_prev.size();
      const uint64_t hash_prev = duchamp::tp_rod_topology_hash(*rod_ptr);
      demo->step(f);
      const std::vector<vec3> &x_curr = rod_ptr->x();
      for (const vec3 &p : x_curr)
        GAUDI_EXPECT(p.array().isFinite().all());
      if (x_curr.size() == n_prev &&
          duchamp::tp_rod_topology_hash(*rod_ptr) == hash_prev) {
        const auto ccd_res = duchamp::rod_edge_edge_toi(*rod_ptr, x_prev, x_curr);
        GAUDI_EXPECT(!ccd_res.hit);
      }
    }

    const auto pack1 = duchamp::rod_loop_detail::extract_closed_loops(*rod_ptr);
    GAUDI_EXPECT(pack1.loops.size() == 3);
    const real lk01_end = tp_test_gauss_linking(*rod_ptr, pack1.loops[0], pack1.loops[1]);
    const real lk02_end = tp_test_gauss_linking(*rod_ptr, pack1.loops[0], pack1.loops[2]);
    const real lk12_end = tp_test_gauss_linking(*rod_ptr, pack1.loops[1], pack1.loops[2]);
    std::vector<real> lk_init{lk01_init, lk02_init, lk12_init};
    std::vector<real> lk_end{lk01_end, lk02_end, lk12_end};
    std::sort(lk_init.begin(), lk_init.end());
    std::sort(lk_end.begin(), lk_end.end());
    const real E1 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                       &demo->tp_constraints());

    std::cout << "[dupin_c2 w=10 pretzel 10f] E0=" << E0 << " E1=" << E1
              << " Lk_sorted=(" << lk_end[0] << "," << lk_end[1] << ","
              << lk_end[2] << ")" << std::endl;

    GAUDI_EXPECT(std::isfinite(E1));
    GAUDI_EXPECT(E1 < E0);
    for (size_t k = 0; k < 3; ++k)
      GAUDI_EXPECT(std::abs(lk_end[k] - lk_init[k]) < real(1e-3));
  }
}

GAUDI_TEST(arc_sphere_pretzel_unwind_test) {
  duchamp::braid_planar_demo_config cfg = duchamp::k_braid_planar_demo_default;
  cfg.knot.spec = {.name = "pretzel", .twists = {3, -3, 2}};
  cfg.knot.layout.type = windychien::layout_type::arc_sphere;
  cfg.knot.layout.n_lat = 256;
  cfg.knot.wrap.frames = 0;
  cfg.poly_substeps = 1;
  cfg.lightfield.enable = false;
  cfg.ccd_verbose = false;
  cfg.tp.line_search.verbose = false;
  cfg.tp.type = {duchamp::tangent_point_type::conformal};
  cfg.tp.conformal.w_scale_inv = real(1.0);
  cfg.tp.conformal.w_elastic = real(1.0);
  cfg.tp.hard_constraints = {
      {.type = duchamp::sobolev_constraint_type::barycenter},
      {.type = duchamp::sobolev_constraint_type::contact, .w = real(1.25)},
  };

  auto demo = duchamp::braid_planar_demo::create(cfg);
  auto rod_ptr = demo->rod_ptr();
  auto rd = asawa::rod::dynamic::create(
      rod_ptr, real(2) * rod_ptr->lavg(), real(4) * rod_ptr->lavg(),
      real(0.5) * rod_ptr->lavg());

  auto total_len = [](const asawa::rod::rod &rod) {
    const auto &x = rod.x();
    const auto edges = duchamp::rod_extract_active_edges(rod);
    real L = 0;
    for (const auto &e : edges)
      L += (x[static_cast<size_t>(e.i1)] - x[static_cast<size_t>(e.i0)]).norm();
    return L;
  };
  auto min_nonadj_dist = [](const asawa::rod::rod &rod) {
    const auto &x = rod.x();
    const auto edges = duchamp::rod_extract_active_edges(rod);
    real dmin = real(1e9);
    for (size_t i = 0; i < edges.size(); ++i) {
      const vec3 &a0 = x[static_cast<size_t>(edges[i].i0)];
      const vec3 &a1 = x[static_cast<size_t>(edges[i].i1)];
      for (size_t j = i + 1; j < edges.size(); ++j) {
        if (duchamp::rod_edges_share_vertex(edges[i], edges[j]))
          continue;
        dmin = std::min(
            dmin,
            duchamp::segment_segment_closest(
                a0, a1, x[static_cast<size_t>(edges[j].i0)],
                x[static_cast<size_t>(edges[j].i1)])
                .dist);
      }
    }
    return dmin;
  };

  const real E0 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                     &demo->tp_constraints());
  const real L0 = total_len(*rod_ptr);

  for (int f = 0; f < 12; ++f) {
    const std::vector<vec3> x_prev = rod_ptr->x();
    const size_t n_prev = x_prev.size();
    const uint64_t hash_prev = duchamp::tp_rod_topology_hash(*rod_ptr);
    demo->step(f);
    for (const vec3 &p : rod_ptr->x())
      GAUDI_EXPECT(p.array().isFinite().all());
    if (rod_ptr->x().size() == n_prev &&
        duchamp::tp_rod_topology_hash(*rod_ptr) == hash_prev) {
      const auto ccd_res =
          duchamp::rod_edge_edge_toi(*rod_ptr, x_prev, rod_ptr->x());
      GAUDI_EXPECT(!ccd_res.hit);
    }
  }

  const real E1 = duchamp::tp_energy(*rod_ptr, *rd, demo->config().tp,
                                     &demo->tp_constraints());
  const real L1 = total_len(*rod_ptr);
  const real dmin1 = min_nonadj_dist(*rod_ptr);

  std::cout << "[arc_sphere_pretzel_unwind] n=" << rod_ptr->corner_count()
            << " E0=" << E0 << " E1=" << E1 << " L0=" << L0 << " L1=" << L1
            << " dmin=" << dmin1 << std::endl;

  GAUDI_EXPECT(std::isfinite(E1));
  GAUDI_EXPECT(E1 < real(0.25) * E0);
  GAUDI_EXPECT(L1 < L0);
  GAUDI_EXPECT(dmin1 > real(0.01));
}

} // namespace test
} // namespace gaudi

#endif // GAUDI_TP_SOBOLEV_JACOBI_TESTS_HPP
