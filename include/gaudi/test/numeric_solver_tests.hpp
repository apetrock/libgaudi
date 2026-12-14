#ifndef GAUDI_TEST_NUMERIC_SOLVER_TESTS_HPP
#define GAUDI_TEST_NUMERIC_SOLVER_TESTS_HPP

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <random>
#include <vector>

#include "gaudi/albers/dupin_field.hpp"
#include "gaudi/duchamp/braid_planar_demo.hpp"
#include "gaudi/numeric/kernels.hpp"
#include "gaudi/numeric/krylov.hpp"
#include "gaudi/numeric/line_search.hpp"
#include "gaudi/numeric/optimizer.hpp"
#include "gaudi/test/test.hpp"

GAUDI_TEST(numeric_krylov_backends_test) {
  using namespace gaudi::numeric;

  // 1) 80x80 SPD tridiagonal + diag-shifted system
  {
    constexpr int n = 80;
    gaudi::matX A = gaudi::matX::Zero(n, n);
    for (int i = 0; i < n; ++i) {
      A(i, i) = gaudi::real(4.0) + gaudi::real(0.05) * static_cast<gaudi::real>(i % 7);
      if (i + 1 < n) {
        A(i, i + 1) = gaudi::real(-1.0);
        A(i + 1, i) = gaudi::real(-1.0);
      }
    }
    gaudi::vecX x_true(n);
    for (int i = 0; i < n; ++i)
      x_true[i] = std::sin(gaudi::real(0.17) * static_cast<gaudi::real>(i + 1));
    const gaudi::vecX b = A * x_true;

    linear_op_fn apply_A = [&](const gaudi::vecX &x, gaudi::vecX &y) {
      y.noalias() = A * x;
    };
    linear_op_fn apply_M_inv = [&](const gaudi::vecX &r, gaudi::vecX &z) {
      z = r.cwiseQuotient(A.diagonal());
    };

    const std::vector<krylov_method> spd_methods = {
        krylov_method::restarted_gmres, krylov_method::eigen_gmres,
        krylov_method::eigen_minres,    krylov_method::eigen_bicgstab,
        krylov_method::eigen_cg,        krylov_method::pcg};

    for (krylov_method m : spd_methods) {
      krylov_config kcfg;
      kcfg.method = m;
      kcfg.max_iters = 400;
      kcfg.restart = 40;
      kcfg.tol = gaudi::real(1e-10);
      gaudi::vecX x = gaudi::vecX::Zero(n);
      const linear_op_fn *pre =
          (m == krylov_method::pcg || m == krylov_method::restarted_gmres)
              ? &apply_M_inv
              : nullptr;
      const krylov_result res = krylov_solve(n, apply_A, b, x, kcfg, pre);
      GAUDI_EXPECT(res.converged);
      GAUDI_EXPECT(res.rel_res < gaudi::real(1e-8));
      GAUDI_EXPECT((x - x_true).norm() < gaudi::real(1e-7));
    }
  }

  // 2) 84x84 symmetric-indefinite KKT saddle system
  {
    constexpr int m_pts = 80;
    constexpr int n_sys = 84;
    gaudi::matX S = gaudi::matX::Zero(n_sys, n_sys);
    for (int i = 0; i < m_pts; ++i) {
      S(i, i) = gaudi::real(5.0);
      if (i + 1 < m_pts) {
        S(i, i + 1) = gaudi::real(-1.0);
        S(i + 1, i) = gaudi::real(-1.0);
      }
      const gaudi::real t = static_cast<gaudi::real>(i) / static_cast<gaudi::real>(m_pts);
      const gaudi::real c0 = gaudi::real(1.0);
      const gaudi::real c1 = t - gaudi::real(0.5);
      const gaudi::real c2 = std::cos(gaudi::real(6.28318) * t);
      const gaudi::real c3 = std::sin(gaudi::real(6.28318) * t);
      S(i, m_pts + 0) = S(m_pts + 0, i) = c0;
      S(i, m_pts + 1) = S(m_pts + 1, i) = c1;
      S(i, m_pts + 2) = S(m_pts + 2, i) = c2;
      S(i, m_pts + 3) = S(m_pts + 3, i) = c3;
    }

    gaudi::vecX x_true = gaudi::vecX::Zero(n_sys);
    for (int i = 0; i < n_sys; ++i)
      x_true[i] = std::cos(gaudi::real(0.23) * static_cast<gaudi::real>(i + 1));
    const gaudi::vecX b = S * x_true;

    linear_op_fn apply_S = [&](const gaudi::vecX &x, gaudi::vecX &y) {
      y.noalias() = S * x;
    };

    const std::vector<krylov_method> saddle_methods = {
        krylov_method::restarted_gmres, krylov_method::eigen_gmres,
        krylov_method::eigen_minres, krylov_method::eigen_bicgstab};
    for (krylov_method m : saddle_methods) {
      krylov_config kcfg;
      kcfg.method = m;
      kcfg.max_iters = 600;
      kcfg.restart = 80;
      kcfg.tol = gaudi::real(1e-10);
      gaudi::vecX x = gaudi::vecX::Zero(n_sys);
      const krylov_result res = krylov_solve(n_sys, apply_S, b, x, kcfg);
      GAUDI_EXPECT(res.converged);
      GAUDI_EXPECT(res.rel_res < gaudi::real(1e-8));
      GAUDI_EXPECT((x - x_true).norm() < gaudi::real(1e-7));
    }
  }
}

GAUDI_TEST(numeric_dupin_krylov_backends_test) {
  gaudi::duchamp::braid_planar_demo_config cfg =
      gaudi::duchamp::k_braid_planar_demo_default;
  cfg.knot.spec = {.name = "3_1"};
  cfg.ccd_verbose = false;
  cfg.tp.line_search.verbose = false;
  auto demo = gaudi::duchamp::braid_planar_demo::create(cfg);
  auto rod_ptr = demo->rod_ptr();
  const auto pack = gaudi::duchamp::rod_loop_detail::extract_closed_loops(*rod_ptr);
  GAUDI_ASSERT(!pack.loops.empty());

  std::vector<gaudi::vec3> flat_x, n_edge;
  std::vector<int> cmap;
  int n0 = 0;
  gaudi::duchamp::rod_loop_detail::pack_loops_xyz_n(
      *rod_ptr, pack.loops, flat_x, n_edge, cmap, n0);

  auto solve_with = [&](gaudi::numeric::krylov_method m, gaudi::real bh_eps) {
    gaudi::albers::dupin_field df;
    df.mode = gaudi::albers::dupin_field_mode::darboux_biharmonic;
    df.farfield_v = gaudi::real(0.25);
    df.farfield_shape = gaudi::albers::dupin_farfield_shape::auto_fit;
    df.bh_eps = bh_eps;
    df.bh_gmres_threshold = 32; // force Krylov path instead of dense LU
    df.bh_gmres_tol = gaudi::real(1e-6);
    df.bh_gmres_max_iters = 600;
    df.bh_krylov_method = m;
    gaudi::albers::conformal_seifert_config cs_cfg;
    df.build(flat_x, cs_cfg, n0, &n_edge);
    return df;
  };

  // BH-lumped polyharmonic saddle system: compare GMRES-family backends
  // (`restarted_gmres` and `eigen_gmres`) at both bh_eps = 0 and bh_eps = 0.40.
  for (gaudi::real eps : {gaudi::real(0.0), gaudi::real(0.40)}) {
    const auto df_ref =
        solve_with(gaudi::numeric::krylov_method::restarted_gmres, eps);
    const auto df_egm =
        solve_with(gaudi::numeric::krylov_method::eigen_gmres, eps);

    GAUDI_EXPECT(df_ref.last_gmres_rel_res < gaudi::real(1e-5));
    GAUDI_EXPECT(df_egm.last_gmres_rel_res < gaudi::real(1e-5));

    gaudi::real max_diff = 0;
    for (size_t i = 0; i < flat_x.size();
         i += std::max<size_t>(1, flat_x.size() / 24)) {
      const gaudi::vec3 q =
          flat_x[i] + gaudi::real(0.09) * gaudi::vec3(0.3, -0.5, 0.8);
      max_diff = std::max(max_diff, std::abs(df_ref.eval_f(q) - df_egm.eval_f(q)));
    }
    GAUDI_EXPECT(max_diff < gaudi::real(1e-3));
  }
}

GAUDI_TEST(numeric_line_search_and_lbfgspp_test) {
  using namespace gaudi::numeric;

  // 1) Line search methods on 1D quadratic phi(a) = (a - 0.37)^2
  {
    const gaudi::real E0 = gaudi::real(0.37 * 0.37);
    const gaudi::real g_d = gaudi::real(-2.0 * 0.37);
    auto eval_E = [](gaudi::real a) {
      const gaudi::real d = a - gaudi::real(0.37);
      return d * d;
    };
    auto eval_E_dE = [](gaudi::real a) -> std::pair<gaudi::real, gaudi::real> {
      const gaudi::real d = a - gaudi::real(0.37);
      return {d * d, gaudi::real(2.0) * d};
    };

    line_search_config bcfg;
    bcfg.method = line_search_method::bracket_bisect;
    bcfg.max_refine = 10;
    const auto br = bracket_bisect_search(E0, gaudi::real(1.0), eval_E, bcfg);
    GAUDI_EXPECT(br.accepted);
    GAUDI_EXPECT(std::abs(br.alpha - gaudi::real(0.37)) < gaudi::real(2e-3));

    const auto arm = armijo_backtrack_search(E0, g_d, gaudi::real(1.0), eval_E, bcfg);
    GAUDI_EXPECT(arm.accepted && arm.E_accepted < E0);

    line_search_config wcfg;
    wcfg.method = line_search_method::strong_wolfe;
    const auto sw = strong_wolfe_search(E0, g_d, gaudi::real(2.0), eval_E_dE, wcfg);
    GAUDI_EXPECT(sw.accepted && sw.E_accepted < E0);
  }

  // 2) 8D Rosenbrock across native lbfgs, nlcg, and vendored LBFGSpp::LBFGSSolver
  first_order_problem rosen;
  rosen.value_and_grad = [](const gaudi::vecX &x, gaudi::vecX &g) -> gaudi::real {
    const int n = static_cast<int>(x.size());
    g.setZero(n);
    gaudi::real f = 0;
    for (int i = 0; i < n; i += 2) {
      const gaudi::real t1 = gaudi::real(1) - x[i];
      const gaudi::real t2 = gaudi::real(10) * (x[i + 1] - x[i] * x[i]);
      f += t1 * t1 + t2 * t2;
      g[i + 1] += gaudi::real(200) * (x[i + 1] - x[i] * x[i]);
      g[i] += -gaudi::real(2) * t1 -
              gaudi::real(400) * x[i] * (x[i + 1] - x[i] * x[i]);
    }
    return f;
  };
  rosen.value = [&](const gaudi::vecX &x) -> gaudi::real {
    gaudi::vecX g;
    return rosen.value_and_grad(x, g);
  };

  gaudi::vecX x_init(8);
  x_init << -1.2, 1.0, -1.2, 1.0, -1.2, 1.0, -1.2, 1.0;

  for (optimizer_method m :
       {optimizer_method::lbfgs, optimizer_method::nlcg,
        optimizer_method::lbfgspp}) {
    gaudi::vecX x = x_init;
    optimizer_config ocfg;
    ocfg.method = m;
    ocfg.lbfgs_m = 10;
    ocfg.max_iters = 500;
    ocfg.grad_tol = gaudi::real(1e-7);
    ocfg.line_search.method = line_search_method::strong_wolfe;
    const auto r = minimize_first_order(rosen, x, ocfg);
    GAUDI_EXPECT(r.converged);
    GAUDI_EXPECT(r.E < gaudi::real(1e-8));
    GAUDI_EXPECT((x - gaudi::vecX::Ones(8)).norm() < gaudi::real(1e-4));
  }

  // 3) Box-constrained quadratic via LBFGSpp::LBFGSBSolver (`lbfgspp_box`)
  {
    gaudi::vecX target(6);
    target << -1.0, 0.2, 0.8, 1.5, 3.0, 1.0;
    gaudi::vecX lb = gaudi::vecX::Constant(6, gaudi::real(0.5));
    gaudi::vecX ub = gaudi::vecX::Constant(6, gaudi::real(2.0));
    const gaudi::vecX x_opt = target.cwiseMax(lb).cwiseMin(ub);

    first_order_problem box_prob;
    box_prob.value_and_grad = [&](const gaudi::vecX &x, gaudi::vecX &g) -> gaudi::real {
      const gaudi::vecX diff = x - target;
      g = diff;
      return gaudi::real(0.5) * diff.squaredNorm();
    };
    box_prob.value = [&](const gaudi::vecX &x) -> gaudi::real {
      return gaudi::real(0.5) * (x - target).squaredNorm();
    };

    gaudi::vecX x = gaudi::vecX::Constant(6, gaudi::real(1.2));
    optimizer_config ocfg;
    ocfg.method = optimizer_method::lbfgspp_box;
    ocfg.max_iters = 100;
    ocfg.grad_tol = gaudi::real(1e-7);
    const auto r = minimize_first_order(box_prob, x, ocfg, &lb, &ub);
    GAUDI_EXPECT(r.converged);
    GAUDI_EXPECT((x - x_opt).norm() < gaudi::real(1e-6));
  }
}

GAUDI_TEST(numeric_sobolev_lbfgs_knot_stepper_test) {
  gaudi::duchamp::braid_planar_demo_config cfg =
      gaudi::duchamp::k_braid_planar_demo_default;
  cfg.knot.spec = {.name = "3_1"};
  cfg.knot.wrap.frames = 0;
  cfg.poly_substeps = 1;
  cfg.ccd_verbose = false;
  cfg.tp.line_search.verbose = false;
  cfg.tp.optimizer.method = gaudi::numeric::optimizer_method::lbfgs;
  cfg.tp.optimizer.lbfgs_m = 6;
  cfg.tp.optimizer.use_precond_as_H0 = true;

  auto demo = gaudi::duchamp::braid_planar_demo::create(cfg);
  auto rod_ptr = demo->rod_ptr();
  auto rd = gaudi::asawa::rod::dynamic::create(
      rod_ptr, gaudi::real(2) * rod_ptr->lavg(),
      gaudi::real(4) * rod_ptr->lavg(), gaudi::real(0.5) * rod_ptr->lavg());

  const gaudi::real E0 =
      gaudi::duchamp::tp_energy(*rod_ptr, *rd, cfg.tp, &demo->tp_constraints());

  bool split_done = false;
  for (int f = 0; f < 6; ++f) {
    demo->step(f);
    if (f == 2 && !split_done) {
      for (int i = 0; i < static_cast<int>(rod_ptr->corner_count()); ++i) {
        const auto c = gaudi::asawa::rod::corner_id(i);
        if (rod_ptr->next(c) != gaudi::asawa::rod::corner_id(-1)) {
          rd->split_edge(c);
          break;
        }
      }
      split_done = true;
    }
    for (const gaudi::vec3 &p : rod_ptr->x()) {
      GAUDI_EXPECT(p.array().isFinite().all());
    }
  }

  const gaudi::real E_end =
      gaudi::duchamp::tp_energy(*rod_ptr, *rd, cfg.tp, &demo->tp_constraints());
  GAUDI_EXPECT(split_done);
  GAUDI_EXPECT(std::isfinite(E_end));
  GAUDI_EXPECT(E_end < E0);
}

GAUDI_TEST(numeric_kernels_and_along_strand_quadric_test) {
  using namespace gaudi::numeric;

  // 1) Unit properties of all radial kernels & IRLS weights
  const std::vector<radial_kernel> all_k = {
      radial_kernel::wendland_c2, radial_kernel::wendland_c4,
      radial_kernel::gaussian,    radial_kernel::super_gaussian,
      radial_kernel::cosine_hann, radial_kernel::cubic_bump,
      radial_kernel::cauchy,      radial_kernel::inverse_distance,
      radial_kernel::uniform};
  for (radial_kernel k : all_k) {
    radial_kernel_config kcfg;
    kcfg.type = k;
    kcfg.sigma_frac = gaudi::real(0.5);
    kcfg.power = gaudi::real(2.0);
    GAUDI_EXPECT(std::abs(eval_radial_kernel(gaudi::real(0), kcfg) - gaudi::real(1)) <
                 gaudi::real(1e-12));
    for (int s = 0; s <= 10; ++s) {
      const gaudi::real q = gaudi::real(0.1) * static_cast<gaudi::real>(s);
      const gaudi::real w = eval_radial_kernel(q, kcfg);
      GAUDI_EXPECT(std::isfinite(w) && w >= gaudi::real(0));
    }
    const bool compact =
        (k == radial_kernel::wendland_c2 || k == radial_kernel::wendland_c4 ||
         k == radial_kernel::cosine_hann || k == radial_kernel::cubic_bump ||
         k == radial_kernel::uniform);
    if (compact) {
      GAUDI_EXPECT(eval_radial_kernel(gaudi::real(1.0), kcfg) == gaudi::real(0));
      GAUDI_EXPECT(eval_radial_kernel(gaudi::real(1.5), kcfg) == gaudi::real(0));
    }
  }
  GAUDI_EXPECT(huber_weight(gaudi::real(0.5), gaudi::real(1.0)) == gaudi::real(1.0));
  GAUDI_EXPECT(std::abs(huber_weight(gaudi::real(-4.0), gaudi::real(1.0)) -
                        gaudi::real(0.25)) < gaudi::real(1e-12));
  GAUDI_EXPECT(tukey_biweight(gaudi::real(0.0), gaudi::real(1.0)) == gaudi::real(1.0));
  GAUDI_EXPECT(tukey_biweight(gaudi::real(1.0), gaudi::real(1.0)) == gaudi::real(0.0));

  // 1b) Default dupin_local_fit_config uses quadric shape & wide-kernel along_strand Gaussian
  {
    gaudi::albers::dupin_local_fit_config ldef{};
    GAUDI_EXPECT(ldef.shape == gaudi::albers::dupin_local_fit_shape::quadric);
    GAUDI_EXPECT(ldef.coverage ==
                 gaudi::albers::dupin_local_coverage::along_strand);
    GAUDI_EXPECT(ldef.seg_reach == gaudi::real(0));
    GAUDI_EXPECT(ldef.ref_seg_len == gaudi::real(0));
    GAUDI_EXPECT(std::abs(ldef.strand_arc_frac - gaudi::real(3.5)) <
                 gaudi::real(1e-12));
    GAUDI_EXPECT(ldef.max_samples == 64);
    GAUDI_EXPECT(ldef.kernel.type == radial_kernel::gaussian);
    GAUDI_EXPECT(std::abs(ldef.kernel.sigma_frac - gaudi::real(0.80)) <
                 gaudi::real(1e-12));
  }

  // 2) Closed cylindrical helix fit (strictly along-strand, no 3D ball)
  constexpr int n_helix = 360;
  constexpr int n_ret = 60;
  const gaudi::real R = gaudi::real(0.35);
  const gaudi::real turns = gaudi::real(6.0);
  const gaudi::real half_z = gaudi::real(1.2);
  const gaudi::real th_max = gaudi::real(2) * gaudi::real(M_PI) * turns;

  std::vector<gaudi::vec3> pts;
  std::vector<size_t> eval_idx;
  std::vector<gaudi::vec3> true_n;
  for (int i = 0; i < n_helix; ++i) {
    const gaudi::real s = static_cast<gaudi::real>(i) / static_cast<gaudi::real>(n_helix - 1);
    const gaudi::real th = th_max * s;
    const gaudi::real z = -half_z + gaudi::real(2) * half_z * s;
    pts.emplace_back(R * std::cos(th), R * std::sin(th), z);
    if (i >= n_helix / 6 && i < (5 * n_helix) / 6) {
      eval_idx.push_back(static_cast<size_t>(i));
      true_n.emplace_back(-std::cos(th), -std::sin(th), gaudi::real(0));
    }
  }
  const gaudi::vec3 p_end = pts.back();
  const gaudi::vec3 p_start = pts.front();
  const gaudi::vec3 dir_rad =
      gaudi::vec3(std::cos(gaudi::real(0.5) * th_max),
                  std::sin(gaudi::real(0.5) * th_max), gaudi::real(0))
          .normalized();
  const gaudi::vec3 p_mid1 =
      p_end + gaudi::real(3.5) * R * dir_rad + gaudi::vec3(0, 0, gaudi::real(0.4) * half_z);
  const gaudi::vec3 p_mid2 =
      p_start + gaudi::real(3.5) * R * dir_rad - gaudi::vec3(0, 0, gaudi::real(0.4) * half_z);
  for (int k = 1; k <= n_ret; ++k) {
    const gaudi::real t = static_cast<gaudi::real>(k) / static_cast<gaudi::real>(n_ret + 1);
    const gaudi::real u = gaudi::real(1) - t;
    pts.push_back((u * u * u) * p_end + (gaudi::real(3) * u * u * t) * p_mid1 +
                  (gaudi::real(3) * u * t * t) * p_mid2 + (t * t * t) * p_start);
  }

  auto eval_helix = [&](const std::vector<gaudi::vec3> &pts_in, int n0_in,
                        radial_kernel_config kcfg, bool mid_only,
                        gaudi::real &avg_cos_out, gaudi::real &mean_r_err_out) {
    gaudi::albers::dupin_field df;
    df.mode = gaudi::albers::dupin_field_mode::darboux_sheet;
    df.farfield_shape = gaudi::albers::dupin_farfield_shape::none;
    df.farfield_v = gaudi::real(0);
    df.local_fit.kernel = kcfg;
    gaudi::albers::conformal_seifert_config cs;
    df.build(pts_in, cs, n0_in);

    avg_cos_out = 0;
    mean_r_err_out = 0;
    size_t count = 0;
    for (size_t e = 0; e < eval_idx.size(); ++e) {
      const size_t vi = eval_idx[e];
      if (mid_only && (vi < n_helix / 3 || vi >= (2 * n_helix) / 3))
        continue;
      avg_cos_out += df.n_in[vi].dot(true_n[e]);
      gaudi::mat2 S;
      S << df.kappa_n[vi], df.tau_g[vi], df.tau_g[vi], df.kappa_perp[vi];
      Eigen::SelfAdjointEigenSolver<gaudi::mat2> es(S);
      const gaudi::real k_tube =
          std::max(std::abs(es.eigenvalues()[0]), std::abs(es.eigenvalues()[1]));
      const gaudi::real r_est =
          (k_tube > gaudi::real(1e-8)) ? (gaudi::real(1) / k_tube) : gaudi::real(1e6);
      mean_r_err_out += std::abs(r_est - R) / R;
      ++count;
    }
    avg_cos_out /= static_cast<gaudi::real>(std::max<size_t>(1, count));
    mean_r_err_out /= static_cast<gaudi::real>(std::max<size_t>(1, count));
  };

  auto check_helix_fit = [&](radial_kernel_config kcfg,
                             gaudi::real min_cos, gaudi::real max_r_err) {
    gaudi::real avg_cos = 0, mean_r_err = 0;
    eval_helix(pts, 0, kcfg, false, avg_cos, mean_r_err);
    GAUDI_EXPECT(avg_cos > min_cos);
    GAUDI_EXPECT(mean_r_err < max_r_err);
  };

  // Default wide Gaussian along_strand + Stage B Schur complement
  check_helix_fit({radial_kernel::gaussian, gaudi::real(0.80), gaudi::real(2.0)},
                  gaudi::real(0.995), gaudi::real(0.08));
  check_helix_fit({radial_kernel::super_gaussian, gaudi::real(0.85), gaudi::real(6.0)},
                  gaudi::real(0.995), gaudi::real(0.15));

  // Noisy cylindrical helix (sigma = 0.025 R) on interior middle third
  {
    std::mt19937 rng(42);
    std::normal_distribution<double> nd(0.0, 0.025 * static_cast<double>(R));
    std::vector<gaudi::vec3> noisy_pts = pts;
    for (gaudi::vec3 &p : noisy_pts) {
      p += gaudi::vec3(nd(rng), nd(rng), nd(rng));
    }
    gaudi::real avg_cos = 0, mean_r_err = 0;
    eval_helix(noisy_pts, 0,
               {radial_kernel::gaussian, gaudi::real(0.80), gaudi::real(2.0)},
               true, avg_cos, mean_r_err);
    GAUDI_EXPECT(avg_cos > gaudi::real(0.95));
    GAUDI_EXPECT(mean_r_err < gaudi::real(0.35));
  }

  // Distractor-strand immunity: nearby second loop (0.14 outside cylinder) causes zero pollution
  {
    std::vector<gaudi::vec3> dist_pts = pts;
    const int n0_dist = static_cast<int>(dist_pts.size());
    for (int k = 0; k < 80; ++k) {
      const gaudi::real a = gaudi::real(2) * gaudi::real(M_PI) * static_cast<gaudi::real>(k) / gaudi::real(80);
      dist_pts.emplace_back(R + gaudi::real(0.14) + gaudi::real(0.25) * (gaudi::real(1) - std::cos(a)),
                            gaudi::real(0.25) * std::sin(a),
                            gaudi::real(0.7) * std::sin(a));
    }
    gaudi::real avg_cos = 0, mean_r_err = 0;
    eval_helix(dist_pts, n0_dist,
               {radial_kernel::gaussian, gaudi::real(0.80), gaudi::real(2.0)},
               false, avg_cos, mean_r_err);
    GAUDI_EXPECT(avg_cos > gaudi::real(0.995));
    GAUDI_EXPECT(mean_r_err < gaudi::real(0.08));
  }

  // Explicit overall segment-length units: seg_reach * ref_seg_len
  {
    gaudi::albers::dupin_field df;
    df.mode = gaudi::albers::dupin_field_mode::darboux_sheet;
    df.farfield_shape = gaudi::albers::dupin_farfield_shape::none;
    df.farfield_v = gaudi::real(0);
    df.local_fit.seg_reach = gaudi::real(68.0);
    df.local_fit.ref_seg_len = gaudi::real(0.045);
    gaudi::albers::conformal_seifert_config cs;
    df.build(pts, cs, 0);

    gaudi::real avg_cos = 0, mean_r_err = 0;
    for (size_t e = 0; e < eval_idx.size(); ++e) {
      const size_t vi = eval_idx[e];
      avg_cos += df.n_in[vi].dot(true_n[e]);
      gaudi::mat2 S;
      S << df.kappa_n[vi], df.tau_g[vi], df.tau_g[vi], df.kappa_perp[vi];
      Eigen::SelfAdjointEigenSolver<gaudi::mat2> es(S);
      const gaudi::real k_tube =
          std::max(std::abs(es.eigenvalues()[0]), std::abs(es.eigenvalues()[1]));
      const gaudi::real r_est =
          (k_tube > gaudi::real(1e-8)) ? (gaudi::real(1) / k_tube) : gaudi::real(1e6);
      mean_r_err += std::abs(r_est - R) / R;
    }
    avg_cos /= static_cast<gaudi::real>(eval_idx.size());
    mean_r_err /= static_cast<gaudi::real>(eval_idx.size());
    GAUDI_EXPECT(avg_cos > gaudi::real(0.995));
    GAUDI_EXPECT(mean_r_err < gaudi::real(0.08));
  }

  // Decoupling check: changing rod_radius does not alter explicit remesh target or quadric ref_seg_len
  {
    gaudi::duchamp::braid_planar_demo_config c1 =
        gaudi::duchamp::k_braid_planar_demo_default;
    c1.knot.spec = {.name = "3_1"};
    c1.knot.wrap.frames = 0;
    c1.poly_substeps = 1;
    c1.rod_radius = gaudi::real(0.015);
    c1.remesh.target_len = gaudi::real(0.04);
    auto d1 = gaudi::duchamp::braid_planar_demo::create(c1);

    gaudi::duchamp::braid_planar_demo_config c2 = c1;
    c2.rod_radius = gaudi::real(0.030);
    auto d2 = gaudi::duchamp::braid_planar_demo::create(c2);

    GAUDI_EXPECT(std::abs(d1->remesh_target_len() - gaudi::real(0.04)) <
                 gaudi::real(1e-12));
    GAUDI_EXPECT(std::abs(d2->remesh_target_len() - gaudi::real(0.04)) <
                 gaudi::real(1e-12));
    GAUDI_EXPECT(std::abs(d1->config().tp.cyclide.local_fit.ref_seg_len -
                          gaudi::real(0.04)) < gaudi::real(1e-12));
    GAUDI_EXPECT(std::abs(d2->config().lightfield.darboux_local_fit.ref_seg_len -
                          gaudi::real(0.04)) < gaudi::real(1e-12));
  }
}

GAUDI_TEST(numeric_local_torus_fit_and_dupin_lift_test) {
  using gaudi::albers::conformal_seifert_config;
  using gaudi::albers::dupin_ball_radius_mode;
  using gaudi::albers::dupin_farfield_shape;
  using gaudi::albers::dupin_field;
  using gaudi::albers::dupin_field_mode;
  using gaudi::albers::dupin_local_coverage;
  using gaudi::albers::dupin_local_fit_shape;

  // Build closed cylindrical helix (R = 0.35, 6 turns + smooth cubic return)
  constexpr int n_helix = 360;
  constexpr int n_ret = 60;
  const gaudi::real R_cyl = gaudi::real(0.35);
  const gaudi::real turns = gaudi::real(6.0);
  const gaudi::real half_z = gaudi::real(1.2);
  const gaudi::real th_max = gaudi::real(2) * gaudi::real(M_PI) * turns;
  std::vector<gaudi::vec3> cyl_pts;
  std::vector<size_t> eval_idx;
  std::vector<gaudi::vec3> true_n;
  for (int i = 0; i < n_helix; ++i) {
    const gaudi::real s =
        static_cast<gaudi::real>(i) / static_cast<gaudi::real>(n_helix - 1);
    const gaudi::real th = th_max * s;
    const gaudi::real z = -half_z + gaudi::real(2) * half_z * s;
    cyl_pts.emplace_back(R_cyl * std::cos(th), R_cyl * std::sin(th), z);
    if (i >= n_helix / 6 && i < (5 * n_helix) / 6) {
      eval_idx.push_back(static_cast<size_t>(i));
      true_n.emplace_back(-std::cos(th), -std::sin(th), gaudi::real(0));
    }
  }
  const gaudi::vec3 p_end = cyl_pts.back();
  const gaudi::vec3 p_start = cyl_pts.front();
  const gaudi::vec3 dir_rad =
      gaudi::vec3(std::cos(gaudi::real(0.5) * th_max),
                  std::sin(gaudi::real(0.5) * th_max), gaudi::real(0))
          .normalized();
  const gaudi::vec3 p_mid1 = p_end + gaudi::real(3.5) * R_cyl * dir_rad +
                             gaudi::vec3(0, 0, gaudi::real(0.4) * half_z);
  const gaudi::vec3 p_mid2 = p_start + gaudi::real(3.5) * R_cyl * dir_rad -
                             gaudi::vec3(0, 0, gaudi::real(0.4) * half_z);
  for (int k = 1; k <= n_ret; ++k) {
    const gaudi::real t =
        static_cast<gaudi::real>(k) / static_cast<gaudi::real>(n_ret + 1);
    const gaudi::real u = gaudi::real(1) - t;
    cyl_pts.push_back((u * u * u) * p_end +
                      (gaudi::real(3) * u * u * t) * p_mid1 +
                      (gaudi::real(3) * u * t * t) * p_mid2 +
                      (t * t * t) * p_start);
  }

  auto eval_cyl_torus = [&](const std::vector<gaudi::vec3> &pts_in,
                            bool mid_only, dupin_field &df_out,
                            gaudi::real &avg_cos_out,
                            gaudi::real &mean_r_err_out) {
    df_out = dupin_field{};
    df_out.mode = dupin_field_mode::darboux_sheet;
    df_out.farfield_shape = dupin_farfield_shape::none;
    df_out.farfield_v = gaudi::real(0);
    df_out.local_fit.shape = dupin_local_fit_shape::torus;
    df_out.local_fit.coverage = dupin_local_coverage::along_strand;
    df_out.local_fit.seg_reach = gaudi::real(80.0);
    df_out.local_fit.min_seg_scale = gaudi::real(8.0);
    df_out.local_fit.torus.quadric_fallback = false;
    conformal_seifert_config cs;
    df_out.build(pts_in, cs, 0);

    avg_cos_out = 0;
    mean_r_err_out = 0;
    size_t count = 0;
    for (size_t e = 0; e < eval_idx.size(); ++e) {
      const size_t vi = eval_idx[e];
      if (mid_only && (vi < n_helix / 3 || vi >= (2 * n_helix) / 3))
        continue;
      avg_cos_out += df_out.n_in[vi].dot(true_n[e]);
      gaudi::mat2 S;
      S << df_out.kappa_n[vi], df_out.tau_g[vi], df_out.tau_g[vi],
          df_out.kappa_perp[vi];
      Eigen::SelfAdjointEigenSolver<gaudi::mat2> es(S);
      const gaudi::real k_tube =
          std::max(std::abs(es.eigenvalues()[0]), std::abs(es.eigenvalues()[1]));
      const gaudi::real r_est =
          (k_tube > gaudi::real(1e-8)) ? (gaudi::real(1) / k_tube) : gaudi::real(1e6);
      mean_r_err_out += std::abs(r_est - R_cyl) / R_cyl;
      ++count;
    }
    avg_cos_out /= static_cast<gaudi::real>(std::max<size_t>(1, count));
    mean_r_err_out /= static_cast<gaudi::real>(std::max<size_t>(1, count));
  };

  // 1) Clean cylindrical helix
  {
    dupin_field df;
    gaudi::real avg_cos = 0, mean_r_err = 0;
    eval_cyl_torus(cyl_pts, false, df, avg_cos, mean_r_err);
    GAUDI_EXPECT(df.last_torus_accepted >=
                 static_cast<int>(0.90 * static_cast<double>(eval_idx.size())));
    GAUDI_EXPECT(avg_cos > gaudi::real(0.999));
    GAUDI_EXPECT(mean_r_err < gaudi::real(0.02));
  }

  // 2) Noisy cylindrical helix (sigma = 0.025 R)
  {
    std::mt19937 rng(42);
    std::normal_distribution<double> nd(0.0, 0.025 * static_cast<double>(R_cyl));
    std::vector<gaudi::vec3> noisy_pts = cyl_pts;
    for (gaudi::vec3 &p : noisy_pts)
      p += gaudi::vec3(nd(rng), nd(rng), nd(rng));
    dupin_field df;
    gaudi::real avg_cos = 0, mean_r_err = 0;
    eval_cyl_torus(noisy_pts, true, df, avg_cos, mean_r_err);
    GAUDI_EXPECT(df.last_torus_accepted > 0);
    GAUDI_EXPECT(avg_cos > gaudi::real(0.975));
    GAUDI_EXPECT(mean_r_err < gaudi::real(0.08));
  }

  // 3) Toroidal (2, 9) helix (R_maj = 1.0, r_min = 0.28): inner & outer equator curvature check
  {
    constexpr int n_tor = 360;
    const gaudi::real R_maj = gaudi::real(1.0);
    const gaudi::real r_min = gaudi::real(0.28);
    std::vector<gaudi::vec3> tor_pts;
    std::vector<gaudi::vec3> tor_nin;
    std::vector<gaudi::real> tor_cosph;
    tor_pts.reserve(n_tor);
    tor_nin.reserve(n_tor);
    tor_cosph.reserve(n_tor);
    for (int i = 0; i < n_tor; ++i) {
      const gaudi::real t = gaudi::real(2) * gaudi::real(M_PI) *
                            static_cast<gaudi::real>(i) /
                            static_cast<gaudi::real>(n_tor);
      const gaudi::real phi = gaudi::real(2.0) * t;
      const gaudi::real th = gaudi::real(9.0) * t;
      const gaudi::real rad = R_maj + r_min * std::cos(th);
      tor_pts.emplace_back(rad * std::cos(phi), rad * std::sin(phi),
                           r_min * std::sin(th));
      tor_nin.emplace_back(-std::cos(th) * std::cos(phi),
                           -std::cos(th) * std::sin(phi), -std::sin(th));
      tor_cosph.push_back(std::cos(th));
    }
    dupin_field df;
    df.mode = dupin_field_mode::darboux_sheet;
    df.farfield_shape = dupin_farfield_shape::none;
    df.farfield_v = gaudi::real(0);
    df.local_fit.shape = dupin_local_fit_shape::torus;
    df.local_fit.coverage = dupin_local_coverage::along_strand;
    df.local_fit.seg_reach = gaudi::real(80.0);
    df.local_fit.min_seg_scale = gaudi::real(8.0);
    df.local_fit.torus.quadric_fallback = false;
    conformal_seifert_config cs;
    df.build(tor_pts, cs, 0);

    GAUDI_EXPECT(df.last_torus_accepted == n_tor);
    gaudi::real avg_cos = 0, mean_r_err = 0;
    gaudi::real outer_tr = 0, inner_tr = 0;
    int outer_n = 0, inner_n = 0;
    for (int i = 0; i < n_tor; ++i) {
      const size_t vi = static_cast<size_t>(i);
      avg_cos += df.n_in[vi].dot(tor_nin[vi]);
      const gaudi::real tr_s = df.kappa_n[vi] + df.kappa_perp[vi];
      const gaudi::real tr_exact =
          gaudi::real(1) / r_min +
          tor_cosph[vi] / (R_maj + r_min * tor_cosph[vi]);
      const gaudi::real k_phi_exact =
          tor_cosph[vi] / (R_maj + r_min * tor_cosph[vi]);
      const gaudi::real k_theta_est = tr_s - k_phi_exact;
      const gaudi::real r_est = (k_theta_est > gaudi::real(1e-8))
                                    ? (gaudi::real(1) / k_theta_est)
                                    : gaudi::real(1e6);
      mean_r_err += std::abs(r_est - r_min) / r_min;
      if (tor_cosph[vi] > gaudi::real(0.85)) {
        outer_tr += tr_s - tr_exact;
        ++outer_n;
      } else if (tor_cosph[vi] < -gaudi::real(0.85)) {
        inner_tr += tr_s - tr_exact;
        ++inner_n;
      }
    }
    avg_cos /= static_cast<gaudi::real>(n_tor);
    mean_r_err /= static_cast<gaudi::real>(n_tor);
    GAUDI_EXPECT(avg_cos > gaudi::real(0.999));
    GAUDI_EXPECT(mean_r_err < gaudi::real(0.02));
    GAUDI_EXPECT(outer_n > 0 && inner_n > 0);
    GAUDI_EXPECT(std::abs(outer_tr / static_cast<gaudi::real>(outer_n)) <
                 gaudi::real(0.25));
    GAUDI_EXPECT(std::abs(inner_tr / static_cast<gaudi::real>(inner_n)) <
                 gaudi::real(0.25));
  }

  // 4) Anti-osculating rejection on PlanarCircle across along_strand, ball, and ellipsoid coverages
  {
    constexpr int n_cir = 180;
    std::vector<gaudi::vec3> cir_pts;
    cir_pts.reserve(n_cir);
    for (int i = 0; i < n_cir; ++i) {
      const gaudi::real a = gaudi::real(2) * gaudi::real(M_PI) *
                            static_cast<gaudi::real>(i) /
                            static_cast<gaudi::real>(n_cir);
      cir_pts.emplace_back(std::cos(a), std::sin(a), gaudi::real(0));
    }
    for (dupin_local_coverage cov :
         {dupin_local_coverage::along_strand, dupin_local_coverage::ball,
          dupin_local_coverage::ellipsoid}) {
      dupin_field df;
      df.mode = dupin_field_mode::darboux_sheet;
      df.farfield_shape = dupin_farfield_shape::none;
      df.farfield_v = gaudi::real(0);
      df.local_fit.shape = dupin_local_fit_shape::torus;
      df.local_fit.coverage = cov;
      df.local_fit.seg_reach = gaudi::real(80.0);
      df.local_fit.min_seg_scale = gaudi::real(8.0);
      df.local_fit.torus.quadric_fallback = false;
      conformal_seifert_config cs;
      df.build(cir_pts, cs, 0);
      GAUDI_EXPECT(df.last_torus_accepted == 0);
      const auto s0 = df.eval(cir_pts[0], &df.T[0]);
      GAUDI_EXPECT(std::isfinite(s0.f) && s0.grad_f.allFinite() &&
                   s0.S.allFinite());
    }
  }

  // 4b) 2-strand helical braid (2.25 turns): orthogonal {ellipsoid, ball} × {torus, quadric}
  {
    constexpr int n_arm = 180;
    constexpr int n_b_ret = 30;
    const gaudi::real r_b = gaudi::real(0.15);
    const gaudi::real turns_b = gaudi::real(2.25);
    const gaudi::real half_z_b = gaudi::real(1.8);
    const gaudi::real th_max_b = gaudi::real(2) * gaudi::real(M_PI) * turns_b;

    std::vector<gaudi::vec3> braid_pts;
    std::vector<size_t> braid_eval_idx;
    std::vector<gaudi::vec3> braid_true_n;
    auto append_strand = [&](gaudi::real phase) {
      const size_t base = braid_pts.size();
      for (int i = 0; i < n_arm; ++i) {
        const gaudi::real s =
            static_cast<gaudi::real>(i) / static_cast<gaudi::real>(n_arm - 1);
        const gaudi::real th = th_max_b * s + phase;
        const gaudi::real z = -half_z_b + gaudi::real(2) * half_z_b * s;
        braid_pts.emplace_back(r_b * std::cos(th), r_b * std::sin(th), z);
        if (i >= n_arm / 3 && i < (2 * n_arm) / 3) {
          braid_eval_idx.push_back(base + static_cast<size_t>(i));
          braid_true_n.emplace_back(-std::cos(th), -std::sin(th), gaudi::real(0));
        }
      }
      const gaudi::vec3 pe = braid_pts.back();
      const gaudi::vec3 ps = braid_pts[base];
      const gaudi::vec3 radial =
          gaudi::vec3(std::cos(phase), std::sin(phase), gaudi::real(0));
      const gaudi::vec3 pm1 = pe + gaudi::real(4.5) * r_b * radial +
                              gaudi::vec3(0, 0, gaudi::real(0.35) * half_z_b);
      const gaudi::vec3 pm2 = ps + gaudi::real(4.5) * r_b * radial -
                              gaudi::vec3(0, 0, gaudi::real(0.35) * half_z_b);
      for (int k = 1; k <= n_b_ret; ++k) {
        const gaudi::real t =
            static_cast<gaudi::real>(k) / static_cast<gaudi::real>(n_b_ret + 1);
        const gaudi::real u = gaudi::real(1) - t;
        braid_pts.push_back((u * u * u) * pe +
                            (gaudi::real(3) * u * u * t) * pm1 +
                            (gaudi::real(3) * u * t * t) * pm2 +
                            (t * t * t) * ps);
      }
    };
    append_strand(gaudi::real(0));
    const int n0_braid = static_cast<int>(braid_pts.size());
    append_strand(gaudi::real(M_PI));

    auto eval_braid_metrics = [&](const dupin_field &df, gaudi::real &avg_cos,
                                  gaudi::real &mean_r_err) {
      avg_cos = 0;
      mean_r_err = 0;
      for (size_t e = 0; e < braid_eval_idx.size(); ++e) {
        const size_t vi = braid_eval_idx[e];
        avg_cos += df.n_in[vi].dot(braid_true_n[e]);
        gaudi::mat2 S;
        S << df.kappa_n[vi], df.tau_g[vi], df.tau_g[vi], df.kappa_perp[vi];
        Eigen::SelfAdjointEigenSolver<gaudi::mat2> es(S);
        const gaudi::real k_tube =
            std::max(std::abs(es.eigenvalues()[0]), std::abs(es.eigenvalues()[1]));
        const gaudi::real r_est =
            (k_tube > gaudi::real(1e-8)) ? (gaudi::real(1) / k_tube) : gaudi::real(1e6);
        mean_r_err += std::abs(r_est - r_b) / r_b;
      }
      avg_cos /= static_cast<gaudi::real>(braid_eval_idx.size());
      mean_r_err /= static_cast<gaudi::real>(braid_eval_idx.size());
    };

    // ellipsoid + torus + global_curv + Gauss linking
    {
      dupin_field df;
      df.mode = dupin_field_mode::darboux_sheet;
      df.farfield_shape = dupin_farfield_shape::none;
      df.farfield_v = gaudi::real(0);
      df.local_fit.shape = dupin_local_fit_shape::torus;
      df.local_fit.coverage = dupin_local_coverage::ellipsoid;
      df.local_fit.seg_reach = gaudi::real(80.0);
      df.local_fit.min_seg_scale = gaudi::real(8.0);
      df.local_fit.ball.radius_mode = dupin_ball_radius_mode::global_curv;
      df.local_fit.ball.radius_scale = gaudi::real(2.2);
      df.local_fit.ball.axial_aspect = gaudi::real(2.5);
      df.local_fit.ball.linking_w = gaudi::real(1.0);
      df.local_fit.torus.quadric_fallback = false;
      conformal_seifert_config cs;
      df.build(braid_pts, cs, n0_braid);
      GAUDI_EXPECT(df.last_torus_accepted >=
                   static_cast<int>(0.85 * static_cast<double>(braid_eval_idx.size())));
      gaudi::real avg_cos = 0, mean_r_err = 0;
      eval_braid_metrics(df, avg_cos, mean_r_err);
      GAUDI_EXPECT(avg_cos > gaudi::real(0.99));
      GAUDI_EXPECT(mean_r_err < gaudi::real(0.05));
    }

    // ball + torus + global_curv
    {
      dupin_field df;
      df.mode = dupin_field_mode::darboux_sheet;
      df.farfield_shape = dupin_farfield_shape::none;
      df.farfield_v = gaudi::real(0);
      df.local_fit.shape = dupin_local_fit_shape::torus;
      df.local_fit.coverage = dupin_local_coverage::ball;
      df.local_fit.seg_reach = gaudi::real(80.0);
      df.local_fit.min_seg_scale = gaudi::real(8.0);
      df.local_fit.ball.radius_mode = dupin_ball_radius_mode::global_curv;
      df.local_fit.ball.radius_scale = gaudi::real(2.2);
      df.local_fit.torus.quadric_fallback = false;
      conformal_seifert_config cs;
      df.build(braid_pts, cs, n0_braid);
      GAUDI_EXPECT(df.last_torus_accepted >=
                   static_cast<int>(0.85 * static_cast<double>(braid_eval_idx.size())));
      gaudi::real avg_cos = 0, mean_r_err = 0;
      eval_braid_metrics(df, avg_cos, mean_r_err);
      GAUDI_EXPECT(avg_cos > gaudi::real(0.99));
      GAUDI_EXPECT(mean_r_err < gaudi::real(0.05));
    }

    // ball + quadric + global_curv: exact normals on 2-strand braid & full radius on cylindrical helix
    {
      dupin_field df;
      df.mode = dupin_field_mode::darboux_sheet;
      df.farfield_shape = dupin_farfield_shape::none;
      df.farfield_v = gaudi::real(0);
      df.local_fit.shape = dupin_local_fit_shape::quadric;
      df.local_fit.coverage = dupin_local_coverage::ball;
      df.local_fit.seg_reach = gaudi::real(80.0);
      df.local_fit.min_seg_scale = gaudi::real(8.0);
      df.local_fit.ball.radius_mode = dupin_ball_radius_mode::global_curv;
      df.local_fit.ball.radius_scale = gaudi::real(2.6);
      conformal_seifert_config cs;
      df.build(braid_pts, cs, n0_braid);
      gaudi::real avg_cos = 0, mean_r_err = 0;
      eval_braid_metrics(df, avg_cos, mean_r_err);
      GAUDI_EXPECT(avg_cos > gaudi::real(0.98));

      dupin_field df_cyl;
      df_cyl.mode = dupin_field_mode::darboux_sheet;
      df_cyl.farfield_shape = dupin_farfield_shape::none;
      df_cyl.farfield_v = gaudi::real(0);
      df_cyl.local_fit.shape = dupin_local_fit_shape::quadric;
      df_cyl.local_fit.coverage = dupin_local_coverage::ball;
      df_cyl.local_fit.seg_reach = gaudi::real(80.0);
      df_cyl.local_fit.min_seg_scale = gaudi::real(8.0);
      df_cyl.local_fit.ball.radius_mode = dupin_ball_radius_mode::global_curv;
      df_cyl.local_fit.ball.radius_scale = gaudi::real(2.6);
      df_cyl.build(cyl_pts, cs, 0);
      gaudi::real cyl_cos = 0, cyl_r_err = 0;
      size_t cyl_cnt = 0;
      for (size_t e = 0; e < eval_idx.size(); ++e) {
        const size_t vi = eval_idx[e];
        if (vi < n_helix / 3 || vi >= (2 * n_helix) / 3)
          continue;
        cyl_cos += df_cyl.n_in[vi].dot(true_n[e]);
        gaudi::mat2 S;
        S << df_cyl.kappa_n[vi], df_cyl.tau_g[vi], df_cyl.tau_g[vi],
            df_cyl.kappa_perp[vi];
        Eigen::SelfAdjointEigenSolver<gaudi::mat2> es(S);
        const gaudi::real k_tube =
            std::max(std::abs(es.eigenvalues()[0]), std::abs(es.eigenvalues()[1]));
        const gaudi::real r_est =
            (k_tube > gaudi::real(1e-8)) ? (gaudi::real(1) / k_tube) : gaudi::real(1e6);
        cyl_r_err += std::abs(r_est - R_cyl) / R_cyl;
        ++cyl_cnt;
      }
      cyl_cos /= static_cast<gaudi::real>(std::max<size_t>(1, cyl_cnt));
      cyl_r_err /= static_cast<gaudi::real>(std::max<size_t>(1, cyl_cnt));
      GAUDI_EXPECT(cyl_cos > gaudi::real(0.99));
      GAUDI_EXPECT(cyl_r_err < gaudi::real(0.08));
    }
  }

  // 5) End-to-end darboux_biharmonic lift & demo plumbing on real knots (3_1 & P(-2, 7, -3, 13)) with ellipsoid × torus
  for (const std::pair<const char *, std::vector<int>> &spec :
       {std::pair<const char *, std::vector<int>>{"3_1", {}},
        std::pair<const char *, std::vector<int>>{"pretzel", {-2, 7, -3, 13}}}) {
    gaudi::duchamp::braid_planar_demo_config bcfg =
        gaudi::duchamp::k_braid_planar_demo_default;
    bcfg.knot.spec = {.name = spec.first, .twists = spec.second};
    bcfg.knot.wrap.frames = 0;
    bcfg.poly_substeps = 1;
    bcfg.ccd_verbose = false;
    bcfg.tp.cyclide.local_fit.shape = dupin_local_fit_shape::torus;
    bcfg.tp.cyclide.local_fit.coverage = dupin_local_coverage::ellipsoid;
    bcfg.lightfield.darboux_local_fit.shape = dupin_local_fit_shape::torus;
    bcfg.lightfield.darboux_local_fit.coverage = dupin_local_coverage::ellipsoid;
    auto demo = gaudi::duchamp::braid_planar_demo::create(bcfg);
    GAUDI_EXPECT(demo->config().tp.cyclide.local_fit.shape ==
                 dupin_local_fit_shape::torus);
    GAUDI_EXPECT(demo->config().tp.cyclide.local_fit.coverage ==
                 dupin_local_coverage::ellipsoid);
    GAUDI_EXPECT(demo->config().lightfield.darboux_local_fit.shape ==
                 dupin_local_fit_shape::torus);
    GAUDI_EXPECT(demo->config().lightfield.darboux_local_fit.coverage ==
                 dupin_local_coverage::ellipsoid);

    auto loops = demo->extract_loops_from_pose(demo->rod_ptr()->x());
    GAUDI_EXPECT(!loops.empty() && loops[0].size() >= 32u);
    std::vector<gaudi::vec3> flat_x;
    for (const auto &lp : loops)
      flat_x.insert(flat_x.end(), lp.begin(), lp.end());
    const int n0 =
        (loops.size() == 2) ? static_cast<int>(loops[0].size()) : 0;

    dupin_field df;
    df.mode = dupin_field_mode::darboux_biharmonic;
    df.farfield_shape = dupin_farfield_shape::rolling;
    df.farfield_v = gaudi::real(0.1);
    df.local_fit = demo->config().lightfield.darboux_local_fit;
    conformal_seifert_config cs;
    df.build(flat_x, cs, n0);

    GAUDI_EXPECT(df.last_torus_accepted > 0);
    for (size_t i = 0; i < flat_x.size(); i += 16) {
      const auto smp = df.eval(flat_x[i], &df.T[i]);
      GAUDI_EXPECT(std::isfinite(smp.f) && smp.grad_f.allFinite() &&
                   smp.S.allFinite());
      GAUDI_EXPECT(std::abs(smp.f) < gaudi::real(5e-2));
    }
  }
}

GAUDI_TEST(dupin_decoupled_willmore_relaxation_test) {
  using namespace gaudi::albers;

  // 1) CSS-like extend_config sanity check (base remains immutable; overrides apply)
  {
    const dupin_local_fit_config base = gaudi::duchamp::k_braid_base_local_fit;
    const auto child = gaudi::duchamp::extend_config(base, [](auto &c) {
      c.seg_reach = gaudi::real(18.0);
      c.grad_smooth_w = gaudi::real(3.5);
    });
    GAUDI_EXPECT(std::abs(base.seg_reach - gaudi::real(32.0)) < gaudi::real(1e-9));
    GAUDI_EXPECT(std::abs(base.grad_smooth_w - gaudi::real(0.80)) < gaudi::real(1e-9));
    GAUDI_EXPECT(std::abs(child.seg_reach - gaudi::real(18.0)) < gaudi::real(1e-9));
    GAUDI_EXPECT(std::abs(child.grad_smooth_w - gaudi::real(3.5)) < gaudi::real(1e-9));
    GAUDI_EXPECT(child.shape == base.shape);
    GAUDI_EXPECT(child.coverage == base.coverage);
  }

  // 2) Coiled (p=1, q=8) helical tube with localized poloidal ripple:
  //    decoupled_slope=true must increase surface shift monotonically with
  //    curve_compliance while keeping ||∇f*|| ~ 1 and tube interior negative.
  constexpr int N = 160;
  constexpr gaudi::real R = gaudi::real(1.0);
  constexpr gaudi::real r = gaudi::real(0.18);
  std::vector<gaudi::vec3> pts(N);
  for (int i = 0; i < N; ++i) {
    const gaudi::real phi =
        gaudi::real(2) * gaudi::real(M_PI) * static_cast<gaudi::real>(i) /
        static_cast<gaudi::real>(N);
    const gaudi::real theta = gaudi::real(8) * phi;
    const gaudi::real ripple =
        gaudi::real(1.0) +
        gaudi::real(0.28) * std::sin(gaudi::real(5) * phi) *
            std::exp(-gaudi::real(2.0) * std::pow(phi - gaudi::real(1.2), 2));
    const gaudi::real rho = R + (r * ripple) * std::cos(theta);
    pts[static_cast<size_t>(i)] = gaudi::vec3(
        rho * std::cos(phi), rho * std::sin(phi), (r * ripple) * std::sin(theta));
  }

  auto build_decoupled = [&](gaudi::real cc, int gmres_thresh,
                             gaudi::real ff_v) -> dupin_field {
    dupin_field df;
    df.mode = dupin_field_mode::darboux_biharmonic;
    df.local_fit.shape = dupin_local_fit_shape::torus;
    df.local_fit.coverage = dupin_local_coverage::ellipsoid;
    df.local_fit.min_seg_scale = gaudi::real(6.0);
    df.willmore.decoupled_slope = true;
    df.willmore.curve_compliance = cc;
    df.willmore.slope_compliance = gaudi::real(0.02);
    df.willmore.hull_compliance = gaudi::real(0.25);
    df.willmore.surf_energy_w = gaudi::real(200.0);
    df.probes.farfield_shape = dupin_farfield_shape::rolling;
    df.probes.farfield_v = ff_v;
    df.bh_gmres_threshold = gmres_thresh;
    conformal_seifert_config cs;
    df.build(pts, cs);
    return df;
  };

  std::vector<gaudi::real> shift_rms_list;
  const std::array<gaudi::real, 3> cc_vals = {
      gaudi::real(0.0), gaudi::real(0.5), gaudi::real(2.0)};
  for (gaudi::real cc : cc_vals) {
    const dupin_field df = build_decoupled(cc, 9999, gaudi::real(0.1));
    GAUDI_EXPECT(df.last_torus_accepted >= N / 2);

    gaudi::real sum_gn = 0;
    gaudi::real sum_sd2 = 0;
    for (int i = 0; i < N; ++i) {
      const auto smp = df.eval(pts[static_cast<size_t>(i)], &df.T[static_cast<size_t>(i)]);
      const gaudi::real gn = smp.grad_f.norm();
      GAUDI_EXPECT(std::isfinite(smp.f) && std::isfinite(gn));
      sum_gn += gn;
      const gaudi::real sd = std::abs(smp.f) / std::max(gn, gaudi::real(1e-6));
      sum_sd2 += sd * sd;
    }
    const gaudi::real mean_gn = sum_gn / static_cast<gaudi::real>(N);
    const gaudi::real shift_rms = std::sqrt(sum_sd2 / static_cast<gaudi::real>(N));
    GAUDI_EXPECT(mean_gn > gaudi::real(0.7) && mean_gn < gaudi::real(1.5));
    shift_rms_list.push_back(shift_rms);

    // Spine centerline inside tube must remain negative
    int neg_spine = 0;
    for (int k = 0; k < 16; ++k) {
      const gaudi::real phi =
          gaudi::real(2) * gaudi::real(M_PI) * static_cast<gaudi::real>(k) /
          gaudi::real(16);
      const gaudi::vec3 spine_pt(R * std::cos(phi), R * std::sin(phi), gaudi::real(0));
      if (df.eval_f(spine_pt) < gaudi::real(0))
        ++neg_spine;
    }
    GAUDI_EXPECT(neg_spine >= 14);

    if (cc > gaudi::real(0)) {
      const auto wg = df.eval_willmore_gradient(
          pts, df.willmore.surf_energy_w, gaudi::real(0), &df.T);
      GAUDI_EXPECT(std::isfinite(wg.surf_energy) && wg.surf_energy > gaudi::real(0));
      GAUDI_EXPECT(wg.grad_surf.size() == static_cast<size_t>(N));
      gaudi::real max_g = 0;
      for (const auto &g : wg.grad_surf) {
        GAUDI_EXPECT(g.allFinite());
        max_g = std::max(max_g, g.norm());
      }
      GAUDI_EXPECT(max_g > gaudi::real(1e-3));
    }
  }

  // Surface relaxation shift must grow strictly with curve_compliance
  GAUDI_EXPECT(shift_rms_list[0] < gaudi::real(1e-3));
  GAUDI_EXPECT(shift_rms_list[1] > shift_rms_list[0] + gaudi::real(2e-3));
  GAUDI_EXPECT(shift_rms_list[2] > shift_rms_list[1] + gaudi::real(2e-3));

  // 3) Equilibrated matrix-free BH-GMRES matches dense LU solution
  const dupin_field df_dense =
      build_decoupled(gaudi::real(1.0), 9999, gaudi::real(0.1));
  const dupin_field df_gmres =
      build_decoupled(gaudi::real(1.0), 10, gaudi::real(0.1));
  GAUDI_EXPECT(df_gmres.last_gmres_iters > 0);
  GAUDI_EXPECT(df_gmres.last_gmres_rel_res < gaudi::real(1e-5));
  gaudi::real max_diff = 0;
  for (int k = 0; k < 16; ++k) {
    const gaudi::vec3 &p = pts[static_cast<size_t>(k * 10)];
    const gaudi::vec3 spine(R * std::cos(gaudi::real(0.39) * static_cast<gaudi::real>(k)),
                            R * std::sin(gaudi::real(0.39) * static_cast<gaudi::real>(k)),
                            gaudi::real(0));
    max_diff = std::max(max_diff, std::abs(df_dense.eval_f(p) - df_gmres.eval_f(p)));
    max_diff = std::max(max_diff, std::abs(df_dense.eval_f(spine) - df_gmres.eval_f(spine)));
  }
  GAUDI_EXPECT(max_diff < gaudi::real(5e-3));
}

GAUDI_TEST(dupin_willmore_normal_inflation_test) {
  using namespace gaudi::albers;
  constexpr int N = 160;
  constexpr gaudi::real R = gaudi::real(1.0);
  constexpr gaudi::real r = gaudi::real(0.12);
  std::vector<gaudi::vec3> pts(N);
  for (int i = 0; i < N; ++i) {
    const gaudi::real phi =
        gaudi::real(2) * gaudi::real(M_PI) * static_cast<gaudi::real>(i) /
        static_cast<gaudi::real>(N);
    const gaudi::real theta = gaudi::real(8) * phi;
    const gaudi::real rho = R + r * std::cos(theta);
    pts[static_cast<size_t>(i)] =
        gaudi::vec3(rho * std::cos(phi), rho * std::sin(phi), r * std::sin(theta));
  }

  dupin_field df;
  df.mode = dupin_field_mode::darboux_biharmonic;
  df.local_fit.shape = dupin_local_fit_shape::torus;
  df.local_fit.coverage = dupin_local_coverage::ellipsoid;
  df.local_fit.min_seg_scale = gaudi::real(6.0);
  df.willmore.decoupled_slope = true;
  df.willmore.curve_compliance = gaudi::real(1.0);
  df.willmore.slope_compliance = gaudi::real(0.02);
  df.willmore.hull_compliance = gaudi::real(0.25);
  df.willmore.surf_energy_w = gaudi::real(0.0);
  df.willmore.curvature_flow_w = gaudi::real(0.0);
  df.willmore.normal_inflate_w = gaudi::real(1.0);
  df.probes.farfield_shape = dupin_farfield_shape::rolling;
  df.probes.farfield_v = gaudi::real(0.1);
  df.bh_gmres_threshold = 9999;
  conformal_seifert_config cs;
  df.build(pts, cs);

  GAUDI_EXPECT(df.willmore_p.size() == static_cast<size_t>(N));
  int n_pos_p = 0;
  for (gaudi::real p : df.willmore_p) {
    GAUDI_EXPECT(std::isfinite(p));
    if (p > gaudi::real(1.0))
      ++n_pos_p;
  }
  GAUDI_EXPECT(n_pos_p >= N / 2);

  const auto wg = df.eval_willmore_gradient(
      pts, gaudi::real(0), gaudi::real(0), &df.T, df.willmore.normal_inflate_w);
  GAUDI_EXPECT(wg.grad_inflate.size() == static_cast<size_t>(N));
  GAUDI_EXPECT(std::isfinite(wg.inflate_energy));

  // Finite-difference consistency between inflate_energy and grad_inflate.
  std::vector<gaudi::vec3> dir(N);
  for (int i = 0; i < N; ++i) {
    const gaudi::real a = static_cast<gaudi::real>(i) * gaudi::real(0.37);
    dir[static_cast<size_t>(i)] =
        gaudi::vec3(std::sin(a), std::cos(gaudi::real(1.3) * a), std::sin(gaudi::real(2.1) * a));
  }
  constexpr gaudi::real eps = gaudi::real(1e-5);
  std::vector<gaudi::vec3> pts_p = pts, pts_m = pts;
  for (int i = 0; i < N; ++i) {
    pts_p[static_cast<size_t>(i)] += eps * dir[static_cast<size_t>(i)];
    pts_m[static_cast<size_t>(i)] -= eps * dir[static_cast<size_t>(i)];
  }
  const auto wgp = df.eval_willmore_gradient(
      pts_p, gaudi::real(0), gaudi::real(0), &df.T, df.willmore.normal_inflate_w);
  const auto wgm = df.eval_willmore_gradient(
      pts_m, gaudi::real(0), gaudi::real(0), &df.T, df.willmore.normal_inflate_w);
  const gaudi::real fd = (wgp.inflate_energy - wgm.inflate_energy) / (gaudi::real(2) * eps);
  gaudi::real analytic = 0;
  for (int i = 0; i < N; ++i)
    analytic += wg.grad_inflate[static_cast<size_t>(i)].dot(dir[static_cast<size_t>(i)]);
  GAUDI_EXPECT(std::abs(fd - analytic) <
               gaudi::real(1e-5) * (gaudi::real(1) + std::abs(analytic)));

  // Descent direction (-grad_inflate) must push radially outward from torus core circle.
  int outward_hits = 0;
  int active_hits = 0;
  for (int i = 0; i < N; ++i) {
    if (wg.grad_inflate[static_cast<size_t>(i)].norm() <= gaudi::real(1e-6))
      continue;
    ++active_hits;
    const gaudi::vec3 &p = pts[static_cast<size_t>(i)];
    const gaudi::real rho_xy = std::hypot(p[0], p[1]);
    const gaudi::vec3 core(
        R * p[0] / std::max(rho_xy, gaudi::real(1e-8)),
        R * p[1] / std::max(rho_xy, gaudi::real(1e-8)),
        gaudi::real(0));
    const gaudi::vec3 r_out = (p - core).normalized();
    if ((-wg.grad_inflate[static_cast<size_t>(i)]).dot(r_out) > gaudi::real(0))
      ++outward_hits;
  }
  GAUDI_EXPECT(active_hits >= N / 2);
  GAUDI_EXPECT(outward_hits * 10 >= active_hits * 8);
}

GAUDI_TEST(braid_pretzel_no_shock_or_stall_test) {
  gaudi::duchamp::braid_planar_demo_config cfg =
      gaudi::duchamp::k_braid_planar_demo_default;
  cfg.knot.spec = {.name = "pretzel", .twists = {-2, 7, -5, 11}};
  cfg.knot.wrap.frames = 0;
  cfg.poly_substeps = 1;
  cfg.ccd_verbose = false;
  cfg.tp.line_search.verbose = false;

  auto demo = gaudi::duchamp::braid_planar_demo::create(cfg);
  auto rod_ptr = demo->rod_ptr();
  auto rd = gaudi::asawa::rod::dynamic::create(
      rod_ptr, gaudi::real(2) * rod_ptr->lavg(),
      gaudi::real(4) * rod_ptr->lavg(), gaudi::real(0.5) * rod_ptr->lavg());

  const gaudi::real E0 =
      gaudi::duchamp::tp_energy(*rod_ptr, *rd, cfg.tp, &demo->tp_constraints());
  GAUDI_EXPECT(std::isfinite(E0) && E0 > gaudi::real(0));

  for (int f = 0; f < 6; ++f) {
    demo->step(f);
    for (const gaudi::vec3 &p : rod_ptr->x()) {
      GAUDI_EXPECT(p.allFinite());
    }
    const gaudi::real viol = demo->tp_constraints().project_positions(
        *rod_ptr, gaudi::duchamp::effective_sobolev_cfg(cfg.tp),
        cfg.tp.sobolev.l0 * rd->_Cc, false);
    GAUDI_EXPECT(std::isfinite(viol));
    GAUDI_EXPECT(viol < gaudi::real(1e-3));
  }

  const gaudi::real E_end =
      gaudi::duchamp::tp_energy(*rod_ptr, *rd, cfg.tp, &demo->tp_constraints());
  GAUDI_EXPECT(std::isfinite(E_end));
  GAUDI_EXPECT(E_end < E0);
}

GAUDI_TEST(dupin_lie_dipole_primitive_circle_helix_and_bh_test) {
  using namespace gaudi::albers;

  // 1) Unit circle (R = 1.0, N = 64): exact inward normal, k_n ≈ k_perp ≈ 1.0,
  //    and smooth decoupled biharmonic surface.
  {
    constexpr int N = 64;
    std::vector<gaudi::vec3> pts(N);
    for (int i = 0; i < N; ++i) {
      const gaudi::real th =
          gaudi::real(2) * gaudi::real(M_PI) * static_cast<gaudi::real>(i) /
          static_cast<gaudi::real>(N);
      pts[static_cast<size_t>(i)] =
          gaudi::vec3(std::cos(th), std::sin(th), gaudi::real(0));
    }

    dupin_field df;
    df.mode = dupin_field_mode::darboux_biharmonic;
    df.local_fit.shape = dupin_local_fit_shape::lie_dipole;
    df.local_fit.lie_dipole.bh_eps = gaudi::real(0);
    df.willmore.decoupled_slope = true;
    df.willmore.curve_compliance = gaudi::real(0);
    df.willmore.slope_compliance = gaudi::real(0.01);
    conformal_seifert_config cs;
    df.build(pts, cs, 0);

    GAUDI_EXPECT(df.last_dipole_accepted == N);
    gaudi::real cos_sum = 0;
    gaudi::real kn_err_sum = 0;
    gaudi::real kp_err_sum = 0;
    for (int i = 0; i < N; ++i) {
      const size_t si = static_cast<size_t>(i);
      const gaudi::vec3 n_true = (-pts[si]).normalized();
      cos_sum += df.n_in[si].dot(n_true);
      kn_err_sum += std::abs(df.kappa_n[si] - gaudi::real(1));
      kp_err_sum += std::abs(df.kappa_perp[si] - gaudi::real(1));
      const auto smp = df.eval(pts[si], &df.T[si]);
      GAUDI_EXPECT(std::isfinite(smp.f) && smp.grad_f.allFinite());
      GAUDI_EXPECT(std::abs(smp.f) < gaudi::real(5e-2));
      GAUDI_EXPECT((-smp.grad_f).dot(df.n_in[si]) > gaudi::real(0.5));
    }
    const gaudi::real mean_cos = cos_sum / static_cast<gaudi::real>(N);
    const gaudi::real mean_kn_err = kn_err_sum / static_cast<gaudi::real>(N);
    const gaudi::real mean_kp_err = kp_err_sum / static_cast<gaudi::real>(N);
    std::cout << "[lie_dipole circle] accepted=" << df.last_dipole_accepted
              << " mean_cos=" << mean_cos << " mean_kn_err=" << mean_kn_err
              << " mean_kp_err=" << mean_kp_err << std::endl;
    GAUDI_EXPECT(mean_cos > gaudi::real(0.999));
    GAUDI_EXPECT(mean_kn_err < gaudi::real(0.05));
    GAUDI_EXPECT(mean_kp_err < gaudi::real(0.05));
  }

  // 2) Closed cylindrical helix (r = 0.25, 6 turns + smooth cubic return):
  //    interior turns recover radial cylinder inward normal and 1/r tube curvature.
  {
    constexpr int n_helix = 360;
    constexpr int n_ret = 60;
    const gaudi::real R_cyl = gaudi::real(0.25);
    const gaudi::real turns = gaudi::real(6.0);
    const gaudi::real half_z = gaudi::real(0.9);
    const gaudi::real th_max = gaudi::real(2) * gaudi::real(M_PI) * turns;
    std::vector<gaudi::vec3> cyl_pts;
    std::vector<size_t> eval_idx;
    std::vector<gaudi::vec3> true_n;
    for (int i = 0; i < n_helix; ++i) {
      const gaudi::real s =
          static_cast<gaudi::real>(i) / static_cast<gaudi::real>(n_helix - 1);
      const gaudi::real th = th_max * s;
      const gaudi::real z = -half_z + gaudi::real(2) * half_z * s;
      cyl_pts.emplace_back(R_cyl * std::cos(th), R_cyl * std::sin(th), z);
      if (i >= n_helix / 4 && i < (3 * n_helix) / 4) {
        eval_idx.push_back(static_cast<size_t>(i));
        true_n.emplace_back(-std::cos(th), -std::sin(th), gaudi::real(0));
      }
    }
    const gaudi::vec3 p_end = cyl_pts.back();
    const gaudi::vec3 p_start = cyl_pts.front();
    const gaudi::vec3 dir_rad =
        gaudi::vec3(std::cos(gaudi::real(0.5) * th_max),
                    std::sin(gaudi::real(0.5) * th_max), gaudi::real(0))
            .normalized();
    const gaudi::vec3 p_mid1 = p_end + gaudi::real(3.5) * R_cyl * dir_rad +
                               gaudi::vec3(0, 0, gaudi::real(0.4) * half_z);
    const gaudi::vec3 p_mid2 = p_start + gaudi::real(3.5) * R_cyl * dir_rad -
                               gaudi::vec3(0, 0, gaudi::real(0.4) * half_z);
    for (int k = 1; k <= n_ret; ++k) {
      const gaudi::real t =
          static_cast<gaudi::real>(k) / static_cast<gaudi::real>(n_ret + 1);
      const gaudi::real u = gaudi::real(1) - t;
      cyl_pts.push_back((u * u * u) * p_end +
                        (gaudi::real(3) * u * u * t) * p_mid1 +
                        (gaudi::real(3) * u * t * t) * p_mid2 +
                        (t * t * t) * p_start);
    }

    dupin_field df;
    df.mode = dupin_field_mode::darboux_biharmonic;
    df.local_fit.shape = dupin_local_fit_shape::lie_dipole;
    df.local_fit.grad_smooth_w = gaudi::real(0.8);
    df.local_fit.shape_smooth_w = gaudi::real(0.8);
    df.willmore.decoupled_slope = true;
    df.willmore.curve_compliance = gaudi::real(1.0);
    df.willmore.slope_compliance = gaudi::real(0.0);
    df.probes.farfield_shape = dupin_farfield_shape::rolling;
    df.probes.farfield_v = gaudi::real(0.1);
    conformal_seifert_config cs;
    df.build(cyl_pts, cs, 0);

    const int n_tot = static_cast<int>(cyl_pts.size());
    GAUDI_EXPECT(df.last_dipole_accepted * 10 > n_tot * 8);

    gaudi::real cos_sum = 0;
    gaudi::real kp_sum = 0;
    for (size_t e = 0; e < eval_idx.size(); ++e) {
      const size_t vi = eval_idx[e];
      cos_sum += df.n_in[vi].dot(true_n[e]);
      kp_sum += df.kappa_perp[vi];
    }
    const gaudi::real mean_cos = cos_sum / static_cast<gaudi::real>(eval_idx.size());
    const gaudi::real mean_kp = kp_sum / static_cast<gaudi::real>(eval_idx.size());
    const gaudi::real k_true = gaudi::real(1) / R_cyl;
    const gaudi::real rel_kp_err = std::abs(mean_kp - k_true) / k_true;
    std::cout << "[lie_dipole helix] accepted=" << df.last_dipole_accepted << "/"
              << n_tot << " mean_cos=" << mean_cos << " mean_kp=" << mean_kp
              << " (true=" << k_true << ", rel_err=" << rel_kp_err << ")"
              << std::endl;
    GAUDI_EXPECT(mean_cos > gaudi::real(0.90));
    GAUDI_EXPECT(rel_kp_err < gaudi::real(0.35));
  }

  // 3) 3-loop pretzel BH vs dense consistency + biharmonic finiteness.
  {
    gaudi::duchamp::braid_planar_demo_config bcfg =
        gaudi::duchamp::k_braid_planar_demo_default;
    bcfg.knot.spec = {.name = "pretzel", .twists = {-1, -5, 2, 13, 1, -2, -6}};
    bcfg.knot.wrap.frames = 0;
    bcfg.poly_substeps = 1;
    bcfg.ccd_verbose = false;
    bcfg.lightfield.enable = false;
    auto demo = gaudi::duchamp::braid_planar_demo::create(bcfg);
    auto rod_ptr = demo->rod_ptr();
    const auto pack = gaudi::duchamp::rod_loop_detail::extract_closed_loops(*rod_ptr);
    GAUDI_EXPECT(pack.loops.size() >= 2u);

    std::vector<gaudi::vec3> flat_x;
    std::vector<int> sizes;
    const auto &rx = rod_ptr->x();
    for (const auto &lp : pack.loops) {
      sizes.push_back(static_cast<int>(lp.size()));
      for (int cid : lp)
        flat_x.push_back(rx[static_cast<size_t>(cid)]);
    }
    const curve_components comps = curve_components::from_sizes(sizes);
    GAUDI_EXPECT(flat_x.size() > 160u);

    auto build_knot = [&](gaudi::real bh_eps_val) {
      dupin_field df;
      df.mode = dupin_field_mode::darboux_biharmonic;
      df.local_fit = bcfg.lightfield.darboux_local_fit;
      df.local_fit.shape = dupin_local_fit_shape::lie_dipole;
      df.local_fit.lie_dipole.bh_eps = bh_eps_val;
      df.willmore.decoupled_slope = true;
      df.willmore.curve_compliance = gaudi::real(1.0);
      df.willmore.slope_compliance = gaudi::real(0.0);
      df.probes.farfield_shape = dupin_farfield_shape::rolling;
      df.probes.farfield_v = gaudi::real(0.1);
      conformal_seifert_config cs;
      df.build(flat_x, cs, 0, nullptr, nullptr, &comps);
      return df;
    };

    const dupin_field df_dense = build_knot(gaudi::real(0));
    const dupin_field df_exact = build_knot(gaudi::real(1e-9));
    const dupin_field df_hi = build_knot(gaudi::real(0.10));
    const dupin_field df_bh = build_knot(gaudi::real(0.25));
    GAUDI_EXPECT(df_dense.last_dipole_accepted > 0);
    GAUDI_EXPECT(df_exact.last_dipole_accepted > 0);
    GAUDI_EXPECT(df_hi.last_dipole_accepted > 0);
    GAUDI_EXPECT(df_bh.last_dipole_accepted > 0);

    auto mean_cos_vs_dense = [&](const dupin_field &cand) {
      gaudi::real s = 0;
      for (size_t i = 0; i < flat_x.size(); ++i)
        s += df_dense.n_in[i].dot(cand.n_in[i]);
      return s / static_cast<gaudi::real>(flat_x.size());
    };
    const gaudi::real cos_exact = mean_cos_vs_dense(df_exact);
    const gaudi::real cos_hi = mean_cos_vs_dense(df_hi);
    const gaudi::real cos_bh = mean_cos_vs_dense(df_bh);
    std::cout << "[lie_dipole pretzel BH vs dense] n=" << flat_x.size()
              << " accepted=" << df_bh.last_dipole_accepted
              << " cos(1e-9)=" << cos_exact << " cos(0.10)=" << cos_hi
              << " cos(0.25)=" << cos_bh << std::endl;
    GAUDI_EXPECT(cos_exact > gaudi::real(0.999999));
    GAUDI_EXPECT(cos_hi > gaudi::real(0.99));
    GAUDI_EXPECT(cos_bh > gaudi::real(0.94));

    for (size_t i = 0; i < flat_x.size(); i += 16) {
      const auto smp = df_bh.eval(flat_x[i], &df_bh.T[i]);
      GAUDI_EXPECT(std::isfinite(smp.f) && smp.grad_f.allFinite() &&
                   smp.S.allFinite());
    }
  }
}

#endif // GAUDI_TEST_NUMERIC_SOLVER_TESTS_HPP
