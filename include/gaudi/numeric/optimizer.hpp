#ifndef GAUDI_NUMERIC_OPTIMIZER_HPP
#define GAUDI_NUMERIC_OPTIMIZER_HPP

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <deque>
#include <functional>
#include <limits>
#include <stdexcept>
#include <vector>

#include "gaudi/common.h"
#include "gaudi/numeric/line_search.hpp"

#if __has_include(<LBFGS.h>) && __has_include(<LBFGSB.h>)
#define GAUDI_HAS_LBFGSPP 1
#include <LBFGS.h>
#include <LBFGSB.h>
#else
#define GAUDI_HAS_LBFGSPP 0
#endif

namespace gaudi {
namespace numeric {

enum class optimizer_method {
  steepest = 0,
  lbfgs,
  nlcg,
  lbfgspp,
  lbfgspp_box
};

struct optimizer_config {
  optimizer_method method = optimizer_method::steepest;
  int lbfgs_m = 10;
  real curvature_eps = real(1e-12);
  bool powell_damping = true;
  bool use_precond_as_H0 = true;
  line_search_config line_search{};
  int max_iters = 100;
  real grad_tol = real(1e-6);
};

inline vecX pack_vec3(const std::vector<vec3> &v) {
  vecX out(static_cast<Eigen::Index>(v.size()) * 3);
  for (size_t i = 0; i < v.size(); ++i) {
    const Eigen::Index base = static_cast<Eigen::Index>(i) * 3;
    out[base + 0] = v[i][0];
    out[base + 1] = v[i][1];
    out[base + 2] = v[i][2];
  }
  return out;
}

inline std::vector<vec3> unpack_vec3(const vecX &v) {
  const size_t n = static_cast<size_t>(std::max<Eigen::Index>(0, v.size()) / 3);
  std::vector<vec3> out(n, vec3::Zero());
  for (size_t i = 0; i < n; ++i) {
    const Eigen::Index base = static_cast<Eigen::Index>(i) * 3;
    out[i] = vec3(v[base + 0], v[base + 1], v[base + 2]);
  }
  return out;
}

/// Stateful per-frame first-order & quasi-Newton search direction generator.
/// Supports Sobolev-preconditioned L-BFGS (H0^{-1} in two-loop recursion),
/// metric Polak-Ribiere+ NLCG, and automatic history reset on topology changes.
struct first_order_stepper {
  std::deque<vecX> s_;
  std::deque<vecX> y_;
  std::deque<real> rho_;

  vecX d_prev_;
  vecX g_prev_nlcg_;
  real gHg_prev_ = real(0);

  vecX x_prev_;
  vecX g_prev_;
  bool has_prev_ = false;
  uint64_t topo_hash_ = 0;

  void reset() {
    s_.clear();
    y_.clear();
    rho_.clear();
    d_prev_.resize(0);
    g_prev_nlcg_.resize(0);
    gHg_prev_ = real(0);
    x_prev_.resize(0);
    g_prev_.resize(0);
    has_prev_ = false;
    topo_hash_ = 0;
  }

  vecX propose_direction(
      const vecX &x, const vecX &g_raw,
      const std::function<vecX(const vecX &)> &apply_H0_inv = {},
      uint64_t topo_hash = 0, const optimizer_config &cfg = {}) {
    if (x.size() == 0 || g_raw.size() != x.size())
      return vecX::Zero(x.size());

    if (has_prev_ &&
        (x.size() != x_prev_.size() || topo_hash != topo_hash_)) {
      reset();
    }

    auto precond = [&](const vecX &v) -> vecX {
      if (apply_H0_inv) {
        vecX Pv = apply_H0_inv(v);
        if (Pv.size() == v.size() && Pv.allFinite())
          return Pv;
      }
      return v;
    };

    if (cfg.method == optimizer_method::steepest ||
        cfg.method == optimizer_method::lbfgspp ||
        cfg.method == optimizer_method::lbfgspp_box) {
      vecX d = -precond(g_raw);
      if (!d.allFinite() || g_raw.dot(d) >= real(0))
        d = -g_raw;
      x_prev_ = x;
      g_prev_ = g_raw;
      has_prev_ = true;
      topo_hash_ = topo_hash;
      return d;
    }

    if (cfg.method == optimizer_method::nlcg) {
      const vecX Hg = precond(g_raw);
      const real gHg = g_raw.dot(Hg);
      vecX d = -Hg;
      if (has_prev_ && g_prev_nlcg_.size() == g_raw.size() &&
          d_prev_.size() == g_raw.size() && gHg_prev_ > real(1e-30)) {
        const real beta = std::max(
            real(0), (g_raw - g_prev_nlcg_).dot(Hg) / gHg_prev_);
        d = -Hg + beta * d_prev_;
      }
      if (!d.allFinite() || g_raw.dot(d) >= real(0))
        d = -Hg;
      if (!d.allFinite() || g_raw.dot(d) >= real(0))
        d = -g_raw;
      x_prev_ = x;
      g_prev_ = g_raw;
      g_prev_nlcg_ = g_raw;
      d_prev_ = d;
      gHg_prev_ = std::max(gHg, real(0));
      has_prev_ = true;
      topo_hash_ = topo_hash;
      return d;
    }

    // L-BFGS with optional Sobolev/inverse-metric H0^{-1}
    if (has_prev_) {
      vecX s = x - x_prev_;
      const vecX y = g_raw - g_prev_;
      const real s_norm = s.norm();
      const real y_norm = y.norm();
      if (s_norm > real(1e-15) && y_norm > real(1e-15)) {
        real sy = s.dot(y);
        const real thresh = cfg.curvature_eps * s_norm * y_norm;
        if (cfg.powell_damping && cfg.use_precond_as_H0 && apply_H0_inv) {
          const vecX Hy = precond(y);
          const real yHy = y.dot(Hy);
          if (yHy > real(1e-30) && sy < real(0.2) * yHy) {
            const real theta = (real(0.8) * yHy) / std::max(yHy - sy, real(1e-30));
            s = theta * s + (real(1) - theta) * Hy;
            sy = s.dot(y);
          }
        }
        if (sy > thresh && std::isfinite(sy)) {
          s_.push_back(std::move(s));
          y_.push_back(y);
          rho_.push_back(real(1) / sy);
          const size_t max_m = static_cast<size_t>(std::max(1, cfg.lbfgs_m));
          while (s_.size() > max_m) {
            s_.pop_front();
            y_.pop_front();
            rho_.pop_front();
          }
        }
      }
    }

    const size_t k = s_.size();
    vecX q = g_raw;
    std::vector<real> alpha(k, real(0));
    for (size_t idx = k; idx-- > 0;) {
      alpha[idx] = rho_[idx] * s_[idx].dot(q);
      q -= alpha[idx] * y_[idx];
    }

    vecX r;
    if (cfg.use_precond_as_H0 && apply_H0_inv) {
      r = precond(q);
    } else if (!s_.empty()) {
      const real yy = y_.back().squaredNorm();
      const real gamma =
          (yy > real(1e-30)) ? (s_.back().dot(y_.back()) / yy) : real(1);
      r = std::max(gamma, real(1e-12)) * q;
    } else {
      r = q;
    }

    for (size_t i = 0; i < k; ++i) {
      const real beta = rho_[i] * y_[i].dot(r);
      r += (alpha[i] - beta) * s_[i];
    }

    vecX d = -r;
    if (!d.allFinite() || !(g_raw.dot(d) < real(0))) {
      s_.clear();
      y_.clear();
      rho_.clear();
      d = -precond(g_raw);
      if (!d.allFinite() || !(g_raw.dot(d) < real(0)))
        d = -g_raw;
    }

    x_prev_ = x;
    g_prev_ = g_raw;
    has_prev_ = true;
    topo_hash_ = topo_hash;
    return d;
  }
};

struct first_order_problem {
  std::function<real(const vecX &x)> value;
  std::function<real(const vecX &x, vecX &g)> value_and_grad;
  std::function<vecX(const vecX &x, const vecX &v)> apply_H0_inv;
  std::function<real(const vecX &x, const vecX &d)> max_step;
  std::function<void(const vecX &x, const vecX &delta, vecX &x_out)> retract;
  std::function<uint64_t()> topology_epoch;
};

struct minimize_result {
  real E0 = real(0);
  real E = real(0);
  real grad_norm = real(0);
  int iters = 0;
  int evals = 0;
  bool converged = false;
};

inline minimize_result
minimize_first_order(const first_order_problem &prob, vecX &x,
                     const optimizer_config &cfg = {},
                     const vecX *lb = nullptr, const vecX *ub = nullptr) {
  minimize_result res;
  if (!prob.value_and_grad || x.size() == 0)
    return res;

  if (cfg.method == optimizer_method::lbfgspp) {
#if GAUDI_HAS_LBFGSPP
    vecX best_x = x;
    vecX best_g = vecX::Zero(x.size());
    real best_E = std::numeric_limits<real>::infinity();
    bool have_best = false;
    int n_eval = 0;

    auto wrap = [&](const vecX &xi, vecX &gi) -> real {
      const real E = prob.value_and_grad(xi, gi);
      ++n_eval;
      if (!have_best) {
        res.E0 = E;
        best_x = xi;
        best_g = gi;
        best_E = E;
        have_best = true;
      } else if (std::isfinite(E) && E < best_E) {
        best_x = xi;
        best_g = gi;
        best_E = E;
      }
      return E;
    };

    LBFGSpp::LBFGSParam<real> param;
    param.m = std::max(3, cfg.lbfgs_m);
    param.epsilon = cfg.grad_tol;
    param.epsilon_rel = real(0);
    param.past = 0;
    param.max_iterations = std::max(1, cfg.max_iters);
    param.max_linesearch = std::max(20, cfg.line_search.max_backtracks);
    param.ftol = cfg.line_search.c1;
    param.wolfe = cfg.line_search.c2;

    try {
      LBFGSpp::LBFGSSolver<real> solver(param);
      real fx = real(0);
      res.iters = solver.minimize(wrap, x, fx);
      res.E = fx;
      vecX g_end(x.size());
      res.E = prob.value_and_grad(x, g_end);
      res.grad_norm = g_end.norm();
    } catch (const std::exception &) {
      if (have_best) {
        x = best_x;
        res.E = best_E;
        res.grad_norm = best_g.norm();
      }
    }
    res.evals = n_eval;
    res.converged = (res.grad_norm <= cfg.grad_tol);
    return res;
#endif
  }

  if (cfg.method == optimizer_method::lbfgspp_box && lb != nullptr &&
      ub != nullptr && lb->size() == x.size() && ub->size() == x.size()) {
#if GAUDI_HAS_LBFGSPP
    vecX best_x = x.cwiseMax(*lb).cwiseMin(*ub);
    x = best_x;
    vecX best_g = vecX::Zero(x.size());
    real best_E = std::numeric_limits<real>::infinity();
    bool have_best = false;
    int n_eval = 0;

    auto wrap = [&](const vecX &xi, vecX &gi) -> real {
      const real E = prob.value_and_grad(xi, gi);
      ++n_eval;
      if (!have_best) {
        res.E0 = E;
        best_x = xi;
        best_g = gi;
        best_E = E;
        have_best = true;
      } else if (std::isfinite(E) && E < best_E) {
        best_x = xi;
        best_g = gi;
        best_E = E;
      }
      return E;
    };

    LBFGSpp::LBFGSBParam<real> param;
    param.m = std::max(3, cfg.lbfgs_m);
    param.epsilon = cfg.grad_tol;
    param.epsilon_rel = real(0);
    param.past = 0;
    param.max_iterations = std::max(1, cfg.max_iters);
    param.max_linesearch = std::max(20, cfg.line_search.max_backtracks);
    param.ftol = cfg.line_search.c1;
    param.wolfe = cfg.line_search.c2;

    try {
      LBFGSpp::LBFGSBSolver<real> solver(param);
      real fx = real(0);
      res.iters = solver.minimize(wrap, x, fx, *lb, *ub);
      vecX g_end(x.size());
      res.E = prob.value_and_grad(x, g_end);
      res.grad_norm =
          ((x - g_end).cwiseMax(*lb).cwiseMin(*ub) - x).cwiseAbs().maxCoeff();
    } catch (const std::exception &) {
      if (have_best) {
        x = best_x;
        res.E = best_E;
        res.grad_norm =
            ((x - best_g).cwiseMax(*lb).cwiseMin(*ub) - x)
                .cwiseAbs()
                .maxCoeff();
      }
    }
    res.evals = n_eval;
    res.converged = (res.grad_norm <= cfg.grad_tol);
    return res;
#endif
  }

  vecX g(x.size());
  real E = prob.value_and_grad(x, g);
  res.E0 = E;
  res.E = E;
  res.grad_norm = g.norm();
  res.evals = 1;
  if (!g.allFinite())
    return res;
  if (res.grad_norm <= cfg.grad_tol) {
    res.converged = true;
    return res;
  }

  first_order_stepper stepper;
  const int max_it = std::max(1, cfg.max_iters);
  for (int it = 0; it < max_it; ++it) {
    std::function<vecX(const vecX &)> precond_fn;
    if (prob.apply_H0_inv) {
      precond_fn = [&](const vecX &v) { return prob.apply_H0_inv(x, v); };
    }
    const uint64_t epoch = prob.topology_epoch ? prob.topology_epoch() : 0;
    vecX d = stepper.propose_direction(x, g, precond_fn, epoch, cfg);

    auto run_ls = [&](const vecX &dir) -> line_search_result {
      const real gd = g.dot(dir);
      const real amax = prob.max_step ? prob.max_step(x, dir)
                                      : std::numeric_limits<real>::infinity();
      auto make_trial = [&](real alpha) -> vecX {
        vecX xt;
        if (prob.retract)
          prob.retract(x, alpha * dir, xt);
        else
          xt = x + alpha * dir;
        return xt;
      };
      if (cfg.line_search.method == line_search_method::strong_wolfe) {
        vecX g_tmp(x.size());
        return strong_wolfe_search(
            E, gd, amax,
            [&](real alpha) -> std::pair<real, real> {
              const vecX xt = make_trial(alpha);
              const real Et = prob.value_and_grad(xt, g_tmp);
              return {Et, g_tmp.dot(dir)};
            },
            cfg.line_search);
      }
      auto eval_E = [&](real alpha) -> real {
        const vecX xt = make_trial(alpha);
        if (prob.value)
          return prob.value(xt);
        vecX g_tmp(x.size());
        return prob.value_and_grad(xt, g_tmp);
      };
      if (cfg.line_search.method == line_search_method::armijo) {
        const real a_start = std::isfinite(amax) ? amax : real(1);
        return armijo_backtrack_search(E, gd, a_start, eval_E, cfg.line_search);
      }
      const real a_start = std::isfinite(amax) ? amax : real(1);
      return bracket_bisect_search(E, a_start, eval_E, cfg.line_search);
    };

    line_search_result ls = run_ls(d);
    res.evals += ls.n_evals;
    if (!ls.accepted && cfg.method != optimizer_method::steepest) {
      stepper.reset();
      d = -g;
      ls = run_ls(d);
      res.evals += ls.n_evals;
    }
    if (!ls.accepted)
      break;

    vecX x_next;
    if (prob.retract)
      prob.retract(x, ls.alpha * d, x_next);
    else
      x_next = x + ls.alpha * d;
    x = std::move(x_next);
    E = prob.value_and_grad(x, g);
    ++res.evals;
    res.iters = it + 1;
    res.E = E;
    res.grad_norm = g.norm();
    if (!g.allFinite())
      break;
    if (res.grad_norm <= cfg.grad_tol) {
      res.converged = true;
      break;
    }
  }
  return res;
}

} // namespace numeric
} // namespace gaudi

#endif // GAUDI_NUMERIC_OPTIMIZER_HPP
