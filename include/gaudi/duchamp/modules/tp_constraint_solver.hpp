#ifndef GAUDI_DUCHAMP_TP_CONSTRAINT_SOLVER_HPP
#define GAUDI_DUCHAMP_TP_CONSTRAINT_SOLVER_HPP

#include <Eigen/QR>
#include <Eigen/SparseCholesky>
#include <Eigen/SparseCore>
#include <Eigen/SparseLU>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <utility>
#include <vector>

#include "gaudi/albers/position_bvh.hpp"
#include "gaudi/asawa/rod/rod.hpp"
#include "gaudi/common.h"
#include "gaudi/duchamp/demo_log.hpp"
#include "gaudi/duchamp/modules/rod_edge_ccd.hpp"
#include "gaudi/duchamp/modules/tp_config.hpp"
#include "gaudi/duchamp/modules/tp_sobolev_jacobi.hpp"

namespace gaudi {
namespace duchamp {

/// One entry of a constraint row: vertex index and the 3-vector coefficient.
struct sobolev_constraint_term {
  int i = -1;
  vec3 c = vec3::Zero();
};

/// One scalar row of C. `slack` is 1/w (0 = hard) for rows that stay
/// out of the projector. `null_ridge` is the diagonal added to BBᵀ for a
/// row that stays in the projector. 0 there is an exact nullspace row.
struct sobolev_constraint_row {
  std::vector<sobolev_constraint_term> terms;
  real slack = 0.0;
  real null_ridge = 0.0;
};

/// Object the saddle calls, in the same spirit as a Hepworth constraint.
/// `residual` and `jacobian` append the same number of rows, in the same order.
class sobolev_constraint {
public:
  using ptr = std::shared_ptr<sobolev_constraint>;
  virtual ~sobolev_constraint() = default;
  virtual void init_rest(const asawa::rod::rod &) {}
  /// Optional per-step hook (called once per physics propose step before gradient
  /// & line search so frame-dependent projective constraints freeze their local frame).
  virtual void prepare_step(const asawa::rod::rod &) {}
  /// Projective scale. The Gram stores w · row and w · residual.
  virtual real weight() const { return 0; }
  virtual bool prefer_sparse_backproj() const { return false; }
  /// Optional smooth particular correction z_add satisfying C_this z_add = -phi_this
  /// (used by total_length, loop_length, and barycenter to avoid backward-heat kink
  /// amplification in Newton backprojection). Returns false to use standard C^dagger.
  virtual bool accumulate_smooth_particular(const asawa::rod::rod &,
                                            std::vector<vec3> &) const {
    return false;
  }
  virtual void residual(const asawa::rod::rod &rod,
                        std::vector<real> &phi) const = 0;
  virtual void jacobian(const asawa::rod::rod &rod,
                        std::vector<sobolev_constraint_row> &rows) const = 0;
};

/// Hard edge length. Rest lives on the rod (rest_l) and follows split/collapse.
/// init_rest writes it once. Each call rebuilds rows from the current edges.
class sobolev_edge_length_constraint : public sobolev_constraint {
public:
  explicit sobolev_edge_length_constraint(real slack = 0,
                                          bool sparse_backproj = false)
      : slack_(std::max(slack, real(0))), sparse_backproj_(sparse_backproj) {}

  static ptr create(real slack = 0, bool sparse_backproj = false) {
    return std::make_shared<sobolev_edge_length_constraint>(slack,
                                                            sparse_backproj);
  }

  bool prefer_sparse_backproj() const override { return sparse_backproj_; }

  void init_rest(const asawa::rod::rod &rod) override {
    asawa::rod::rod &R = const_cast<asawa::rod::rod &>(rod);
    auto &L = R.rest_l();
    if (L.size() < R.corner_count())
      L.resize(R.corner_count(), real(0));
    const auto E = sobolev_detail::build_edges(R);
    for (size_t e = 0; e < E.n; ++e) {
      const int i0 = E.ep0[e];
      if (i0 < 0 || static_cast<size_t>(i0) >= L.size())
        continue;
      L[static_cast<size_t>(i0)] = E.ell[e];
    }
    have_rest_ = true;
  }

  void residual(const asawa::rod::rod &rod,
                std::vector<real> &phi) const override {
    if (!have_rest_)
      return;
    asawa::rod::rod &R = const_cast<asawa::rod::rod &>(rod);
    const auto &L = R.rest_l();
    const auto E = sobolev_detail::build_edges(R);
    for (size_t e = 0; e < E.n; ++e) {
      const int i0 = E.ep0[e];
      if (i0 < 0 || static_cast<size_t>(i0) >= L.size())
        continue;
      phi.push_back(E.ell[e] - L[static_cast<size_t>(i0)]);
    }
  }

  void jacobian(const asawa::rod::rod &rod,
                std::vector<sobolev_constraint_row> &rows) const override {
    if (!have_rest_)
      return;
    asawa::rod::rod &R = const_cast<asawa::rod::rod &>(rod);
    const auto &L = R.rest_l();
    const auto E = sobolev_detail::build_edges(R);
    for (size_t e = 0; e < E.n; ++e) {
      const int i0 = E.ep0[e];
      if (i0 < 0 || static_cast<size_t>(i0) >= L.size())
        continue;
      sobolev_constraint_row row;
      row.null_ridge = slack_;
      row.terms.push_back({i0, -E.T[e]});
      row.terms.push_back({E.ep1[e], E.T[e]});
      rows.push_back(std::move(row));
    }
  }

private:
  bool have_rest_ = false;
  real slack_ = 0.0;
  bool sparse_backproj_ = false;
};

/// Global total arc-length constraint: sum_e l_e = L_0 (one scalar row).
/// Allows free local slack redistribution and inter-loop length exchange while
/// preventing global expansion or collapse.
class sobolev_total_length_constraint : public sobolev_constraint {
public:
  explicit sobolev_total_length_constraint(real slack = 0, real proj_w = 0)
      : slack_(std::max(slack, real(0))), proj_w_(std::max(proj_w, real(0))) {}

  static ptr create(real slack = 0, real proj_w = 0) {
    return std::make_shared<sobolev_total_length_constraint>(slack, proj_w);
  }

  real weight() const override { return proj_w_; }

  void init_rest(const asawa::rod::rod &rod) override {
    asawa::rod::rod &R = const_cast<asawa::rod::rod &>(rod);
    const auto E = sobolev_detail::build_edges(R);
    real L = real(0);
    for (size_t e = 0; e < E.n; ++e)
      L += E.ell[e];
    rest_L_ = L;
    have_rest_ = true;
  }

  void residual(const asawa::rod::rod &rod,
                std::vector<real> &phi) const override {
    if (!have_rest_)
      return;
    asawa::rod::rod &R = const_cast<asawa::rod::rod &>(rod);
    const auto E = sobolev_detail::build_edges(R);
    real L = real(0);
    for (size_t e = 0; e < E.n; ++e)
      L += E.ell[e];
    phi.push_back(L - rest_L_);
  }

  void jacobian(const asawa::rod::rod &rod,
                std::vector<sobolev_constraint_row> &rows) const override {
    if (!have_rest_)
      return;
    asawa::rod::rod &R = const_cast<asawa::rod::rod &>(rod);
    const auto E = sobolev_detail::build_edges(R);
    const size_t nv = R.x().size();
    std::vector<vec3> g(nv, vec3::Zero());
    for (size_t e = 0; e < E.n; ++e) {
      const int i0 = E.ep0[e];
      const int i1 = E.ep1[e];
      if (i0 >= 0 && static_cast<size_t>(i0) < nv)
        g[static_cast<size_t>(i0)] -= E.T[e];
      if (i1 >= 0 && static_cast<size_t>(i1) < nv)
        g[static_cast<size_t>(i1)] += E.T[e];
    }
    real g_norm2 = real(0);
    for (const vec3 &gi : g)
      g_norm2 += gi.squaredNorm();
    if (!(g_norm2 > real(1e-24)))
      return;
    sobolev_constraint_row row;
    row.slack = slack_;
    for (size_t i = 0; i < nv; ++i) {
      if (g[i].squaredNorm() > real(1e-30))
        row.terms.push_back({static_cast<int>(i), g[i]});
    }
    if (!row.terms.empty())
      rows.push_back(std::move(row));
  }

  bool accumulate_smooth_particular(const asawa::rod::rod &rod,
                                    std::vector<vec3> &z_acc) const override {
    if (!have_rest_ || slack_ != real(0))
      return false;
    asawa::rod::rod &R = const_cast<asawa::rod::rod &>(rod);
    const auto E = sobolev_detail::build_edges(R);
    real L = real(0);
    for (size_t e = 0; e < E.n; ++e)
      L += E.ell[e];
    if (!(L > real(1e-12)))
      return false;
    const auto &rx = rod.x();
    const size_t nv = rx.size();
    if (nv == 0 || z_acc.size() != nv)
      return false;
    vec3 m = vec3::Zero();
    for (const vec3 &p : rx)
      m += p;
    m /= real(nv);
    const real phi = L - rest_L_;
    const real scale = -phi / L;
    for (size_t i = 0; i < nv; ++i)
      z_acc[i] += scale * (rx[i] - m);
    return true;
  }

private:
  real rest_L_ = real(0);
  bool have_rest_ = false;
  real slack_ = 0.0;
  real proj_w_ = 0.0;
};

/// Per-component closed-loop total arc-length constraint: sum_{e in C_k} l_e = L_{0,k}.
/// Frees intra-loop arc-length redistribution while keeping each component's
/// total perimeter fixed (works across edge split/collapse).
class sobolev_loop_length_constraint : public sobolev_constraint {
public:
  explicit sobolev_loop_length_constraint(real slack = 0, real proj_w = 0)
      : slack_(std::max(slack, real(0))), proj_w_(std::max(proj_w, real(0))) {}

  static ptr create(real slack = 0, real proj_w = 0) {
    return std::make_shared<sobolev_loop_length_constraint>(slack, proj_w);
  }

  real weight() const override { return proj_w_; }

  void init_rest(const asawa::rod::rod &rod) override {
    asawa::rod::rod &R = const_cast<asawa::rod::rod &>(rod);
    auto &L = R.rest_l();
    if (L.size() < R.corner_count())
      L.resize(R.corner_count(), real(0));
    const auto E = sobolev_detail::build_edges(R);
    for (size_t e = 0; e < E.n; ++e) {
      const int i0 = E.ep0[e];
      if (i0 < 0 || static_cast<size_t>(i0) >= L.size())
        continue;
      L[static_cast<size_t>(i0)] = E.ell[e];
    }
    have_rest_ = true;
  }

  void residual(const asawa::rod::rod &rod,
                std::vector<real> &phi) const override {
    if (!have_rest_)
      return;
    asawa::rod::rod &R = const_cast<asawa::rod::rod &>(rod);
    const auto &L = R.rest_l();
    const auto &rx = rod.x();
    const size_t nv = rx.size();
    const auto loops = extract_loops(rod);
    for (const auto &lp : loops) {
      const size_t m = lp.size();
      std::vector<vec3> g(nv, vec3::Zero());
      real Lk = real(0);
      real Lk_rest = real(0);
      for (size_t k = 0; k < m; ++k) {
        const int i0 = lp[k];
        const int i1 = lp[(k + 1) % m];
        const vec3 d = rx[static_cast<size_t>(i1)] - rx[static_cast<size_t>(i0)];
        const real len = d.norm();
        Lk += len;
        Lk_rest += (i0 >= 0 && static_cast<size_t>(i0) < L.size())
                       ? L[static_cast<size_t>(i0)]
                       : len;
        if (len > real(1e-12)) {
          const vec3 T = d / len;
          g[static_cast<size_t>(i0)] -= T;
          g[static_cast<size_t>(i1)] += T;
        }
      }
      real g_norm2 = real(0);
      for (int c : lp)
        g_norm2 += g[static_cast<size_t>(c)].squaredNorm();
      if (!(g_norm2 > real(1e-24)))
        continue;
      phi.push_back(Lk - Lk_rest);
    }
  }

  void jacobian(const asawa::rod::rod &rod,
                std::vector<sobolev_constraint_row> &rows) const override {
    if (!have_rest_)
      return;
    const auto &rx = rod.x();
    const size_t nv = rx.size();
    const auto loops = extract_loops(rod);
    for (const auto &lp : loops) {
      const size_t m = lp.size();
      std::vector<vec3> g(nv, vec3::Zero());
      for (size_t k = 0; k < m; ++k) {
        const int i0 = lp[k];
        const int i1 = lp[(k + 1) % m];
        const vec3 d = rx[static_cast<size_t>(i1)] - rx[static_cast<size_t>(i0)];
        const real len = d.norm();
        if (len > real(1e-12)) {
          const vec3 T = d / len;
          g[static_cast<size_t>(i0)] -= T;
          g[static_cast<size_t>(i1)] += T;
        }
      }
      real g_norm2 = real(0);
      for (int c : lp)
        g_norm2 += g[static_cast<size_t>(c)].squaredNorm();
      if (!(g_norm2 > real(1e-24)))
        continue;
      sobolev_constraint_row row;
      row.slack = slack_;
      for (int c : lp) {
        if (g[static_cast<size_t>(c)].squaredNorm() > real(1e-30))
          row.terms.push_back({c, g[static_cast<size_t>(c)]});
      }
      if (!row.terms.empty())
        rows.push_back(std::move(row));
    }
  }

  bool accumulate_smooth_particular(const asawa::rod::rod &rod,
                                    std::vector<vec3> &z_acc) const override {
    if (!have_rest_ || slack_ != real(0))
      return false;
    asawa::rod::rod &R = const_cast<asawa::rod::rod &>(rod);
    const auto &L_rest = R.rest_l();
    const auto &rx = rod.x();
    const size_t nv = rx.size();
    if (nv == 0 || z_acc.size() != nv)
      return false;
    const auto loops = extract_loops(rod);
    for (const auto &lp : loops) {
      const size_t m = lp.size();
      if (m < 3)
        continue;
      real Lk = real(0);
      real Lk_rest = real(0);
      vec3 mk = vec3::Zero();
      for (size_t k = 0; k < m; ++k) {
        const int i0 = lp[k];
        const int i1 = lp[(k + 1) % m];
        const vec3 d = rx[static_cast<size_t>(i1)] - rx[static_cast<size_t>(i0)];
        const real len = d.norm();
        Lk += len;
        Lk_rest += (i0 >= 0 && static_cast<size_t>(i0) < L_rest.size())
                       ? L_rest[static_cast<size_t>(i0)]
                       : len;
        mk += rx[static_cast<size_t>(i0)];
      }
      if (!(Lk > real(1e-12)))
        continue;
      mk /= real(m);
      const real phi_k = Lk - Lk_rest;
      const real scale = -phi_k / Lk;
      for (int c : lp)
        z_acc[static_cast<size_t>(c)] += scale * (rx[static_cast<size_t>(c)] - mk);
    }
    return true;
  }

private:
  static std::vector<std::vector<int>> extract_loops(const asawa::rod::rod &rod) {
    std::vector<std::vector<int>> loops;
    const int nc = static_cast<int>(rod.corner_count());
    if (nc <= 0)
      return loops;
    std::vector<uint8_t> visited(static_cast<size_t>(nc), 0);
    for (int start = 0; start < nc; ++start) {
      if (visited[static_cast<size_t>(start)])
        continue;
      std::vector<int> chain;
      int cur = start;
      bool closed = false;
      for (int step = 0; step < nc + 1; ++step) {
        if (cur < 0 || cur >= nc)
          break;
        if (visited[static_cast<size_t>(cur)]) {
          closed = (cur == start && chain.size() >= 3);
          break;
        }
        visited[static_cast<size_t>(cur)] = 1;
        chain.push_back(cur);
        cur = static_cast<int>(rod.next(asawa::rod::corner_id(cur)));
      }
      if (closed)
        loops.push_back(std::move(chain));
    }
    return loops;
  }

  bool have_rest_ = false;
  real slack_ = 0.0;
  real proj_w_ = 0.0;
};

/// Barycenter. slack 0 is hard. The mean position is captured once in init_rest.
class sobolev_barycenter_constraint : public sobolev_constraint {
public:
  explicit sobolev_barycenter_constraint(real slack = 0)
      : slack_(std::max(slack, real(0))) {}

  static ptr create(real slack = 0) {
    return std::make_shared<sobolev_barycenter_constraint>(slack);
  }

  void init_rest(const asawa::rod::rod &rod) override {
    rest_ = mean_of(rod);
    have_rest_ = true;
  }

  void residual(const asawa::rod::rod &rod,
                std::vector<real> &phi) const override {
    if (!have_rest_ || rod.x().empty())
      return;
    const vec3 d = mean_of(rod) - rest_;
    phi.push_back(d[0]);
    phi.push_back(d[1]);
    phi.push_back(d[2]);
  }

  void jacobian(const asawa::rod::rod &rod,
                std::vector<sobolev_constraint_row> &rows) const override {
    const auto &x = rod.x();
    if (!have_rest_ || x.empty())
      return;
    const real w = real(1) / real(x.size());
    for (int ax = 0; ax < 3; ++ax) {
      sobolev_constraint_row row;
      row.slack = slack_;
      vec3 e = vec3::Zero();
      e[ax] = w;
      row.terms.reserve(x.size());
      for (size_t i = 0; i < x.size(); ++i)
        row.terms.push_back({static_cast<int>(i), e});
      rows.push_back(std::move(row));
    }
  }

  bool accumulate_smooth_particular(const asawa::rod::rod &rod,
                                    std::vector<vec3> &z_acc) const override {
    if (!have_rest_ || slack_ != real(0))
      return false;
    const auto &rx = rod.x();
    if (rx.empty() || z_acc.size() != rx.size())
      return false;
    const vec3 corr = rest_ - mean_of(rod);
    for (vec3 &zi : z_acc)
      zi += corr;
    return true;
  }

private:
  static vec3 mean_of(const asawa::rod::rod &rod) {
    const auto &x = rod.x();
    vec3 m = vec3::Zero();
    if (x.empty())
      return m;
    for (const vec3 &p : x)
      m += p;
    return m / real(x.size());
  }

  vec3 rest_ = vec3::Zero();
  bool have_rest_ = false;
  real slack_ = 0.0;
};

/// 2D horizontal barycenter orthogonal to floor normal n̂ (leaves height free under gravity).
class sobolev_barycenter_xy_constraint : public sobolev_constraint {
public:
  explicit sobolev_barycenter_xy_constraint(vec3 n_hat, real slack = 0)
      : slack_(std::max(slack, real(0))) {
    set_normal(n_hat);
  }

  static ptr create(const vec3 &n_hat, real slack = 0) {
    return std::make_shared<sobolev_barycenter_xy_constraint>(n_hat, slack);
  }

  void set_normal(const vec3 &n_hat) {
    const vec3 n =
        (n_hat.norm() > real(1e-12)) ? n_hat.normalized() : vec3::UnitZ();
    vec3 ref = std::abs(n[2]) < real(0.9) ? vec3(0, 0, 1) : vec3(1, 0, 0);
    t1_ = (ref - ref.dot(n) * n).normalized();
    t2_ = n.cross(t1_).normalized();
  }

  void init_rest(const asawa::rod::rod &rod) override {
    const vec3 m = mean_of(rod);
    rest_t_ = vec2(m.dot(t1_), m.dot(t2_));
    have_rest_ = true;
  }

  void residual(const asawa::rod::rod &rod,
                std::vector<real> &phi) const override {
    if (!have_rest_ || rod.x().empty())
      return;
    const vec3 m = mean_of(rod);
    phi.push_back(m.dot(t1_) - rest_t_[0]);
    phi.push_back(m.dot(t2_) - rest_t_[1]);
  }

  void jacobian(const asawa::rod::rod &rod,
                std::vector<sobolev_constraint_row> &rows) const override {
    const auto &x = rod.x();
    if (!have_rest_ || x.empty())
      return;
    const real w = real(1) / real(x.size());
    const vec3 dirs[2] = {w * t1_, w * t2_};
    for (int ax = 0; ax < 2; ++ax) {
      sobolev_constraint_row row;
      row.slack = slack_;
      row.terms.reserve(x.size());
      for (size_t i = 0; i < x.size(); ++i)
        row.terms.push_back({static_cast<int>(i), dirs[ax]});
      rows.push_back(std::move(row));
    }
  }

  bool accumulate_smooth_particular(const asawa::rod::rod &rod,
                                    std::vector<vec3> &z_acc) const override {
    if (!have_rest_ || slack_ != real(0))
      return false;
    const auto &rx = rod.x();
    if (rx.empty() || z_acc.size() != rx.size())
      return false;
    const vec3 m = mean_of(rod);
    const vec3 corr = -((m.dot(t1_) - rest_t_[0]) * t1_ +
                        (m.dot(t2_) - rest_t_[1]) * t2_);
    for (vec3 &zi : z_acc)
      zi += corr;
    return true;
  }

private:
  static vec3 mean_of(const asawa::rod::rod &rod) {
    const auto &x = rod.x();
    vec3 m = vec3::Zero();
    if (x.empty())
      return m;
    for (const vec3 &p : x)
      m += p;
    return m / real(x.size());
  }

  vec3 t1_ = vec3::UnitX();
  vec3 t2_ = vec3::UnitY();
  vec2 rest_t_ = vec2::Zero();
  bool have_rest_ = false;
  real slack_ = 0.0;
};

/// Unilateral quasi-rigid floor plane contact: active only where φ_i = n̂·x_i - floor_d < 0.
/// Works either as a projective elastic foundation (stiffness k -> weight = √k, weighted by √w_i)
/// or as a hard active-set projection when added to `hard_constraints`.
class sobolev_floor_constraint : public sobolev_constraint {
public:
  sobolev_floor_constraint(vec3 n_hat, bool auto_d, real floor_d,
                           real clearance, real w, real slack = 0)
      : n_((n_hat.norm() > real(1e-12)) ? n_hat.normalized() : vec3::UnitZ()),
        auto_d_(auto_d), floor_d_(floor_d), clearance_(clearance),
        w_(std::max(w, real(0))), slack_(std::max(slack, real(0))) {}

  static ptr create(const vec3 &n_hat, bool auto_d, real floor_d,
                    real clearance, real w, real slack = 0) {
    return std::make_shared<sobolev_floor_constraint>(
        n_hat, auto_d, floor_d, clearance, w, slack);
  }

  real weight() const override { return w_; }
  real resolved_floor_d() const { return floor_d_; }
  const vec3 &normal() const { return n_; }

  void init_rest(const asawa::rod::rod &rod) override {
    if (auto_d_ && !rod.x().empty()) {
      real min_proj = std::numeric_limits<real>::infinity();
      for (size_t i = 0; i < rod.x().size(); ++i) {
        if (rod.next(asawa::rod::corner_id(static_cast<int>(i))) ==
            asawa::rod::corner_id(-1))
          continue;
        min_proj = std::min(min_proj, rod.x()[i].dot(n_));
      }
      if (std::isfinite(min_proj))
        floor_d_ = min_proj - clearance_;
    }
    initialized_ = true;
  }

  void residual(const asawa::rod::rod &rod,
                std::vector<real> &phi) const override {
    if (!initialized_)
      return;
    const auto w_v = vertex_weights(rod);
    const auto &x = rod.x();
    for (size_t i = 0; i < x.size(); ++i) {
      if (rod.next(asawa::rod::corner_id(static_cast<int>(i))) ==
          asawa::rod::corner_id(-1))
        continue;
      const real d = x[i].dot(n_) - floor_d_;
      if (d < real(0)) {
        const real sw = (w_ > real(0)) ? std::sqrt(std::max(w_v[i], real(1e-12)))
                                       : real(1);
        phi.push_back(sw * d);
      }
    }
  }

  void jacobian(const asawa::rod::rod &rod,
                std::vector<sobolev_constraint_row> &rows) const override {
    if (!initialized_)
      return;
    const auto w_v = vertex_weights(rod);
    const auto &x = rod.x();
    for (size_t i = 0; i < x.size(); ++i) {
      if (rod.next(asawa::rod::corner_id(static_cast<int>(i))) ==
          asawa::rod::corner_id(-1))
        continue;
      const real d = x[i].dot(n_) - floor_d_;
      if (d < real(0)) {
        const real sw = (w_ > real(0)) ? std::sqrt(std::max(w_v[i], real(1e-12)))
                                       : real(1);
        sobolev_constraint_row row;
        row.slack = slack_;
        row.terms.push_back({static_cast<int>(i), sw * n_});
        rows.push_back(std::move(row));
      }
    }
  }

private:
  static std::vector<real> vertex_weights(const asawa::rod::rod &rod) {
    asawa::rod::rod &R = const_cast<asawa::rod::rod &>(rod);
    const size_t n = R.x().size();
    std::vector<real> wv(n, real(0));
    const auto E = sobolev_detail::build_edges(R);
    for (size_t e = 0; e < E.n; ++e) {
      const real h = real(0.5) * E.ell[e];
      if (E.ep0[e] >= 0 && static_cast<size_t>(E.ep0[e]) < n)
        wv[static_cast<size_t>(E.ep0[e])] += h;
      if (E.ep1[e] >= 0 && static_cast<size_t>(E.ep1[e]) < n)
        wv[static_cast<size_t>(E.ep1[e])] += h;
    }
    return wv;
  }

  vec3 n_ = vec3::UnitZ();
  bool auto_d_ = true;
  real floor_d_ = 0.0;
  real clearance_ = 0.0;
  real w_ = 0.0;
  real slack_ = 0.0;
  bool initialized_ = false;
};

/// Elastic edge length. Row is ±T, residual is ℓ − ℓ_rest. The scale is w.
/// This is a projective row: the saddle adds w² CᵀC, and the load adds
/// w² (ℓ − ℓ_rest) Cᵀ.
class sobolev_elastic_constraint : public sobolev_constraint {
public:
  explicit sobolev_elastic_constraint(real w) : w_(std::max(w, real(0))) {}

  static ptr create(real w) {
    return std::make_shared<sobolev_elastic_constraint>(w);
  }

  real weight() const override { return w_; }

  void init_rest(const asawa::rod::rod &rod) override {
    asawa::rod::rod &R = const_cast<asawa::rod::rod &>(rod);
    auto &L = R.rest_l();
    if (L.size() < R.corner_count())
      L.resize(R.corner_count(), real(0));
    const auto E = sobolev_detail::build_edges(R);
    for (size_t e = 0; e < E.n; ++e) {
      const int i0 = E.ep0[e];
      if (i0 < 0 || static_cast<size_t>(i0) >= L.size())
        continue;
      L[static_cast<size_t>(i0)] = E.ell[e];
    }
    have_rest_ = true;
  }

  void residual(const asawa::rod::rod &rod,
                std::vector<real> &phi) const override {
    if (!(w_ > real(0)) || !have_rest_)
      return;
    asawa::rod::rod &R = const_cast<asawa::rod::rod &>(rod);
    const auto &L = R.rest_l();
    const auto E = sobolev_detail::build_edges(R);
    for (size_t e = 0; e < E.n; ++e) {
      const int i0 = E.ep0[e];
      if (i0 < 0 || static_cast<size_t>(i0) >= L.size())
        continue;
      phi.push_back(E.ell[e] - L[static_cast<size_t>(i0)]);
    }
  }

  void jacobian(const asawa::rod::rod &rod,
                std::vector<sobolev_constraint_row> &rows) const override {
    if (!(w_ > real(0)))
      return;
    asawa::rod::rod &R = const_cast<asawa::rod::rod &>(rod);
    const auto E = sobolev_detail::build_edges(R);
    for (size_t e = 0; e < E.n; ++e) {
      sobolev_constraint_row row;
      row.terms.push_back({E.ep0[e], -E.T[e]});
      row.terms.push_back({E.ep1[e], E.T[e]});
      rows.push_back(std::move(row));
    }
  }

private:
  bool have_rest_ = false;
  real w_ = 0;
};

namespace continuity_constraint_detail {

inline uint64_t rod_topo_hash(const asawa::rod::rod &rod) {
  uint64_t h = 14695981039346656037ULL;
  auto mix = [&](uint64_t v) {
    h ^= v;
    h *= 1099511628211ULL;
  };
  const int nc = static_cast<int>(rod.corner_count());
  mix(static_cast<uint64_t>(nc));
  for (int i = 0; i < nc; ++i) {
    const auto ci = asawa::rod::corner_id(i);
    mix(static_cast<uint64_t>(
        static_cast<uint32_t>(static_cast<int>(rod.prev(ci)))));
    mix(static_cast<uint64_t>(
        static_cast<uint32_t>(static_cast<int>(rod.next(ci)))));
  }
  return h;
}

inline void compute_vertex_spacing_and_tangents(
    const asawa::rod::rod &rod, std::vector<real> &h_out,
    std::vector<vec3> *T_out = nullptr) {
  const auto &x = rod.x();
  const size_t n = x.size();
  h_out.assign(n, real(1));
  if (T_out)
    T_out->assign(n, vec3::Zero());
  if (n == 0)
    return;

  real l_sum = real(0);
  size_t edge_cnt = 0;
  for (size_t i = 0; i < n; ++i) {
    const auto ci = asawa::rod::corner_id(static_cast<int>(i));
    const auto cn = rod.next(ci);
    if (cn < asawa::rod::corner_id(0))
      continue;
    const size_t in = static_cast<size_t>(static_cast<int>(cn));
    if (in >= n)
      continue;
    l_sum += (x[in] - x[i]).norm();
    ++edge_cnt;
  }
  const real l_avg =
      (edge_cnt > 0) ? (l_sum / static_cast<real>(edge_cnt)) : real(1);
  const real h_min = std::max(real(1e-3) * l_avg, real(1e-6));

  for (size_t i = 0; i < n; ++i) {
    const auto ci = asawa::rod::corner_id(static_cast<int>(i));
    const auto cp = rod.prev(ci);
    const auto cn = rod.next(ci);
    const bool has_p =
        (cp >= asawa::rod::corner_id(0)) &&
        (static_cast<size_t>(static_cast<int>(cp)) < n);
    const bool has_n =
        (cn >= asawa::rod::corner_id(0)) &&
        (static_cast<size_t>(static_cast<int>(cn)) < n);

    real lm = real(0);
    real lp = real(0);
    vec3 tvec = vec3::Zero();
    if (has_p && has_n) {
      const size_t ip = static_cast<size_t>(static_cast<int>(cp));
      const size_t in = static_cast<size_t>(static_cast<int>(cn));
      lm = (x[i] - x[ip]).norm();
      lp = (x[in] - x[i]).norm();
      tvec = x[in] - x[ip];
      h_out[i] = std::max(real(0.5) * (lm + lp), h_min);
    } else if (has_p) {
      const size_t ip = static_cast<size_t>(static_cast<int>(cp));
      lm = (x[i] - x[ip]).norm();
      tvec = x[i] - x[ip];
      h_out[i] = std::max(lm, h_min);
    } else if (has_n) {
      const size_t in = static_cast<size_t>(static_cast<int>(cn));
      lp = (x[in] - x[i]).norm();
      tvec = x[in] - x[i];
      h_out[i] = std::max(lp, h_min);
    } else {
      h_out[i] = h_min;
    }

    if (T_out) {
      const real tn = tvec.norm();
      if (tn > real(1e-12))
        (*T_out)[i] = tvec / tn;
    }
  }
}

inline void tangent_ortho_basis(const vec3 &T, vec3 &u, vec3 &v) {
  const vec3 ref =
      (std::abs(T[2]) < real(0.9)) ? vec3(0, 0, 1) : vec3(1, 0, 0);
  u = ref - ref.dot(T) * T;
  const real un = u.norm();
  if (un > real(1e-12)) {
    u /= un;
  } else {
    u = vec3::UnitX();
  }
  v = T.cross(u);
  const real vn = v.norm();
  if (vn > real(1e-12)) {
    v /= vn;
  } else {
    v = vec3::UnitY();
  }
}

struct vertex_spacing_cache {
  std::vector<real> h;
  std::vector<vec3> T;
  size_t n = 0;
  uint64_t hash = 0;

  void prepare(const asawa::rod::rod &rod, bool need_T) {
    compute_vertex_spacing_and_tangents(rod, h, need_T ? &T : nullptr);
    n = rod.x().size();
    hash = rod_topo_hash(rod);
  }

  void resolve(const asawa::rod::rod &rod, bool need_T,
               const std::vector<real> *&h_ptr,
               const std::vector<vec3> *&T_ptr,
               std::vector<real> &h_scratch,
               std::vector<vec3> &T_scratch) const {
    if (rod.x().size() == n && h.size() == n && (!need_T || T.size() == n) &&
        rod_topo_hash(rod) == hash) {
      h_ptr = &h;
      T_ptr = need_T ? &T : nullptr;
      return;
    }
    compute_vertex_spacing_and_tangents(rod, h_scratch,
                                        need_T ? &T_scratch : nullptr);
    h_ptr = &h_scratch;
    T_ptr = need_T ? &T_scratch : nullptr;
  }
};

} // namespace continuity_constraint_detail

/// Weighted C1 bending: s_i (x_prev - 2 x + x_next) with s_i = h_i^{-3/2}
/// so 0.5 ||phi||^2 integrates 0.5 int ||gamma''||^2 ds consistently across
/// mesh resolutions and MG coarse levels. Slack on each scalar row is 1/w.
class sobolev_c1_constraint : public sobolev_constraint {
public:
  explicit sobolev_c1_constraint(real w) : w_(w) {}

  static ptr create(real w) {
    return std::make_shared<sobolev_c1_constraint>(w);
  }

  real weight() const override { return w_; }

  void prepare_step(const asawa::rod::rod &rod) override {
    cache_.prepare(rod, false);
  }

  void residual(const asawa::rod::rod &rod,
                std::vector<real> &phi) const override {
    if (!(w_ > real(0)))
      return;
    const auto &x = rod.x();
    const size_t n = x.size();
    const std::vector<real> *h_ptr = nullptr;
    const std::vector<vec3> *T_unused = nullptr;
    std::vector<real> h_scratch;
    std::vector<vec3> T_scratch;
    cache_.resolve(rod, false, h_ptr, T_unused, h_scratch, T_scratch);
    const auto &h = *h_ptr;

    for (size_t i = 0; i < n; ++i) {
      const auto ci = asawa::rod::corner_id(static_cast<int>(i));
      const auto cp = rod.prev(ci);
      const auto cn = rod.next(ci);
      if (cp < asawa::rod::corner_id(0) || cn < asawa::rod::corner_id(0))
        continue;
      const size_t ip = static_cast<size_t>(static_cast<int>(cp));
      const size_t in = static_cast<size_t>(static_cast<int>(cn));
      if (ip >= n || in >= n)
        continue;
      const real hi = h[i];
      const real s = real(1) / (hi * std::sqrt(hi));
      const vec3 d = s * (x[ip] - real(2) * x[i] + x[in]);
      phi.push_back(d[0]);
      phi.push_back(d[1]);
      phi.push_back(d[2]);
    }
  }

  void jacobian(const asawa::rod::rod &rod,
                std::vector<sobolev_constraint_row> &rows) const override {
    if (!(w_ > real(0)))
      return;
    const auto &x = rod.x();
    const size_t n = x.size();
    const std::vector<real> *h_ptr = nullptr;
    const std::vector<vec3> *T_unused = nullptr;
    std::vector<real> h_scratch;
    std::vector<vec3> T_scratch;
    cache_.resolve(rod, false, h_ptr, T_unused, h_scratch, T_scratch);
    const auto &h = *h_ptr;

    const real slack = real(1) / w_;
    for (size_t i = 0; i < n; ++i) {
      const auto ci = asawa::rod::corner_id(static_cast<int>(i));
      const auto cp = rod.prev(ci);
      const auto cn = rod.next(ci);
      if (cp < asawa::rod::corner_id(0) || cn < asawa::rod::corner_id(0))
        continue;
      const int ip = static_cast<int>(cp);
      const int in = static_cast<int>(cn);
      if (ip < 0 || in < 0 || static_cast<size_t>(ip) >= n ||
          static_cast<size_t>(in) >= n)
        continue;
      const real hi = h[i];
      const real s = real(1) / (hi * std::sqrt(hi));
      for (int ax = 0; ax < 3; ++ax) {
        vec3 ep = vec3::Zero();
        vec3 ec = vec3::Zero();
        vec3 en = vec3::Zero();
        ep[ax] = s;
        ec[ax] = real(-2) * s;
        en[ax] = s;
        sobolev_constraint_row row;
        row.slack = slack;
        row.terms.push_back({ip, ep});
        row.terms.push_back({static_cast<int>(i), ec});
        row.terms.push_back({in, en});
        rows.push_back(std::move(row));
      }
    }
  }

private:
  real w_ = 1.0;
  continuity_constraint_detail::vertex_spacing_cache cache_;
};

/// Weighted C2 circularity / min-jerk: normal projection perpendicular to T_i
/// of s_i (-x_{i-2} + 2 x_{i-1} - 2 x_{i+1} + x_{i+2}) with
/// s_i = (2 h_i^{5/2})^{-1}, so 0.5 ||phi||^2 integrates
/// 0.5 int ||(I - T T^T) gamma'''||^2 ds = 0.5 int (kappa'^2 + kappa^2 tau^2) ds
/// and vanishes identically on every circle. Slack on each scalar row is 1/w.
class sobolev_c2_constraint : public sobolev_constraint {
public:
  explicit sobolev_c2_constraint(real w) : w_(w) {}

  static ptr create(real w) {
    return std::make_shared<sobolev_c2_constraint>(w);
  }

  real weight() const override { return w_; }

  void prepare_step(const asawa::rod::rod &rod) override {
    cache_.prepare(rod, true);
  }

  void residual(const asawa::rod::rod &rod,
                std::vector<real> &phi) const override {
    if (!(w_ > real(0)))
      return;
    const auto &x = rod.x();
    const std::vector<real> *h_ptr = nullptr;
    const std::vector<vec3> *T_ptr = nullptr;
    std::vector<real> h_scratch;
    std::vector<vec3> T_scratch;
    cache_.resolve(rod, true, h_ptr, T_ptr, h_scratch, T_scratch);
    const auto &h = *h_ptr;
    const auto &T = *T_ptr;

    int im2 = 0, im1 = 0, ip1 = 0, ip2 = 0;
    for (size_t i = 0; i < x.size(); ++i) {
      if (!(T[i].squaredNorm() > real(0.5)))
        continue;
      if (!stencil(rod, static_cast<int>(i), im2, im1, ip1, ip2))
        continue;
      const real hi = h[i];
      const real s = real(1) / (real(2) * hi * hi * std::sqrt(hi));
      const vec3 d = s * (-x[static_cast<size_t>(im2)] +
                          real(2) * x[static_cast<size_t>(im1)] -
                          real(2) * x[static_cast<size_t>(ip1)] +
                          x[static_cast<size_t>(ip2)]);
      vec3 u, v;
      continuity_constraint_detail::tangent_ortho_basis(T[i], u, v);
      phi.push_back(u.dot(d));
      phi.push_back(v.dot(d));
    }
  }

  void jacobian(const asawa::rod::rod &rod,
                std::vector<sobolev_constraint_row> &rows) const override {
    if (!(w_ > real(0)))
      return;
    const std::vector<real> *h_ptr = nullptr;
    const std::vector<vec3> *T_ptr = nullptr;
    std::vector<real> h_scratch;
    std::vector<vec3> T_scratch;
    cache_.resolve(rod, true, h_ptr, T_ptr, h_scratch, T_scratch);
    const auto &h = *h_ptr;
    const auto &T = *T_ptr;

    const real slack = real(1) / w_;
    int im2 = 0, im1 = 0, ip1 = 0, ip2 = 0;
    for (size_t i = 0; i < rod.x().size(); ++i) {
      if (!(T[i].squaredNorm() > real(0.5)))
        continue;
      if (!stencil(rod, static_cast<int>(i), im2, im1, ip1, ip2))
        continue;
      const real hi = h[i];
      const real s = real(1) / (real(2) * hi * hi * std::sqrt(hi));
      const int id[4] = {im2, im1, ip1, ip2};
      const real coeff[4] = {-s, real(2) * s, real(-2) * s, s};
      vec3 basis[2];
      continuity_constraint_detail::tangent_ortho_basis(T[i], basis[0],
                                                        basis[1]);
      for (int ax = 0; ax < 2; ++ax) {
        sobolev_constraint_row row;
        row.slack = slack;
        for (int k = 0; k < 4; ++k)
          row.terms.push_back({id[k], coeff[k] * basis[ax]});
        rows.push_back(std::move(row));
      }
    }
  }

private:
  static bool stencil(const asawa::rod::rod &rod, int i, int &im2, int &im1,
                      int &ip1, int &ip2) {
    const size_t n = rod.x().size();
    const auto ci = asawa::rod::corner_id(i);
    const auto cim1 = rod.prev(ci);
    const auto cip1 = rod.next(ci);
    if (cim1 < asawa::rod::corner_id(0) || cip1 < asawa::rod::corner_id(0))
      return false;
    const auto cim2 = rod.prev(cim1);
    const auto cip2 = rod.next(cip1);
    if (cim2 < asawa::rod::corner_id(0) || cip2 < asawa::rod::corner_id(0))
      return false;
    im2 = static_cast<int>(cim2);
    im1 = static_cast<int>(cim1);
    ip1 = static_cast<int>(cip1);
    ip2 = static_cast<int>(cip2);
    if (im2 < 0 || im1 < 0 || ip1 < 0 || ip2 < 0)
      return false;
    if (static_cast<size_t>(im2) >= n || static_cast<size_t>(im1) >= n ||
        static_cast<size_t>(ip1) >= n || static_cast<size_t>(ip2) >= n)
      return false;
    return true;
  }

  real w_ = 1.0;
  continuity_constraint_detail::vertex_spacing_cache cache_;
};

/// Wider second difference, four edges across: s_i (x_{i-2} - 2 x_i + x_{i+2})
/// with s_i = (4 h_i^{3/2})^{-1}. w <= 0 adds no rows.
class sobolev_c4_constraint : public sobolev_constraint {
public:
  explicit sobolev_c4_constraint(real w) : w_(w) {}

  static ptr create(real w) {
    return std::make_shared<sobolev_c4_constraint>(w);
  }

  real weight() const override { return w_; }

  void prepare_step(const asawa::rod::rod &rod) override {
    cache_.prepare(rod, false);
  }

  void residual(const asawa::rod::rod &rod,
                std::vector<real> &phi) const override {
    if (!(w_ > real(0)))
      return;
    const auto &x = rod.x();
    const std::vector<real> *h_ptr = nullptr;
    const std::vector<vec3> *T_unused = nullptr;
    std::vector<real> h_scratch;
    std::vector<vec3> T_scratch;
    cache_.resolve(rod, false, h_ptr, T_unused, h_scratch, T_scratch);
    const auto &h = *h_ptr;

    int im2 = 0, ip2 = 0;
    for (size_t i = 0; i < x.size(); ++i) {
      if (!ends(rod, static_cast<int>(i), im2, ip2))
        continue;
      const real hi = h[i];
      const real s = real(1) / (real(4) * hi * std::sqrt(hi));
      const vec3 d = s * (x[static_cast<size_t>(im2)] - real(2) * x[i] +
                          x[static_cast<size_t>(ip2)]);
      phi.push_back(d[0]);
      phi.push_back(d[1]);
      phi.push_back(d[2]);
    }
  }

  void jacobian(const asawa::rod::rod &rod,
                std::vector<sobolev_constraint_row> &rows) const override {
    if (!(w_ > real(0)))
      return;
    const std::vector<real> *h_ptr = nullptr;
    const std::vector<vec3> *T_unused = nullptr;
    std::vector<real> h_scratch;
    std::vector<vec3> T_scratch;
    cache_.resolve(rod, false, h_ptr, T_unused, h_scratch, T_scratch);
    const auto &h = *h_ptr;

    const real slack = real(1) / w_;
    int im2 = 0, ip2 = 0;
    for (size_t i = 0; i < rod.x().size(); ++i) {
      if (!ends(rod, static_cast<int>(i), im2, ip2))
        continue;
      const real hi = h[i];
      const real s = real(1) / (real(4) * hi * std::sqrt(hi));
      for (int ax = 0; ax < 3; ++ax) {
        vec3 em = vec3::Zero();
        vec3 ec = vec3::Zero();
        vec3 ep = vec3::Zero();
        em[ax] = s;
        ec[ax] = real(-2) * s;
        ep[ax] = s;
        sobolev_constraint_row row;
        row.slack = slack;
        row.terms.push_back({im2, em});
        row.terms.push_back({static_cast<int>(i), ec});
        row.terms.push_back({ip2, ep});
        rows.push_back(std::move(row));
      }
    }
  }

private:
  static bool ends(const asawa::rod::rod &rod, int i, int &im2, int &ip2) {
    const size_t n = rod.x().size();
    const auto ci = asawa::rod::corner_id(i);
    const auto cim1 = rod.prev(ci);
    const auto cip1 = rod.next(ci);
    if (cim1 < asawa::rod::corner_id(0) || cip1 < asawa::rod::corner_id(0))
      return false;
    const auto cim2 = rod.prev(cim1);
    const auto cip2 = rod.next(cip1);
    if (cim2 < asawa::rod::corner_id(0) || cip2 < asawa::rod::corner_id(0))
      return false;
    im2 = static_cast<int>(cim2);
    ip2 = static_cast<int>(cip2);
    if (im2 < 0 || ip2 < 0)
      return false;
    if (static_cast<size_t>(im2) >= n || static_cast<size_t>(ip2) >= n)
      return false;
    return true;
  }

  real w_ = 1.0;
  continuity_constraint_detail::vertex_spacing_cache cache_;
};

namespace dupin_constraint_detail {

using continuity_constraint_detail::rod_topo_hash;

inline std::vector<std::vector<int>> extract_closed_loops(const asawa::rod::rod &rod) {
  std::vector<std::vector<int>> loops;
  const int nc = static_cast<int>(rod.corner_count());
  if (nc <= 0)
    return loops;
  std::vector<uint8_t> visited(static_cast<size_t>(nc), 0);
  for (int start = 0; start < nc; ++start) {
    if (visited[static_cast<size_t>(start)])
      continue;
    std::vector<int> chain;
    int cur = start;
    bool closed = false;
    for (int step = 0; step < nc + 1; ++step) {
      if (cur < 0 || cur >= nc)
        break;
      if (visited[static_cast<size_t>(cur)]) {
        closed = (cur == start && chain.size() >= 3);
        break;
      }
      visited[static_cast<size_t>(cur)] = 1;
      chain.push_back(cur);
      cur = static_cast<int>(rod.next(asawa::rod::corner_id(cur)));
    }
    if (closed)
      loops.push_back(std::move(chain));
  }
  return loops;
}

inline void compute_dupin_binormals(const asawa::rod::rod &rod,
                                    std::vector<vec3> &b_out) {
  const auto &rx = rod.x();
  const size_t nv = rx.size();
  b_out.assign(nv, vec3::Zero());
  if (nv < 3)
    return;

  const auto loops = extract_closed_loops(rod);
  if (loops.empty())
    return;

  std::vector<int> active_v;
  std::vector<int> comp_id;
  std::vector<int> comp_start;
  std::vector<int> comp_size;
  std::vector<int> prv_k;
  std::vector<int> nxt_k;
  active_v.reserve(nv);
  comp_id.reserve(nv);
  prv_k.reserve(nv);
  nxt_k.reserve(nv);

  for (size_t c = 0; c < loops.size(); ++c) {
    const auto &lp = loops[c];
    const int mc = static_cast<int>(lp.size());
    const int c0 = static_cast<int>(active_v.size());
    comp_start.push_back(c0);
    comp_size.push_back(mc);
    for (int j = 0; j < mc; ++j) {
      active_v.push_back(lp[static_cast<size_t>(j)]);
      comp_id.push_back(static_cast<int>(c));
      prv_k.push_back(c0 + (j + mc - 1) % mc);
      nxt_k.push_back(c0 + (j + 1) % mc);
    }
  }

  const size_t M = active_v.size();
  if (M < 3)
    return;

  std::vector<vec3> pts(M);
  std::vector<vec3> T(M, vec3::UnitX());
  std::vector<real> w_seg(M, real(0));
  vec3 mean = vec3::Zero();
  real l_sum = real(0);

  for (size_t k = 0; k < M; ++k) {
    pts[k] = rx[static_cast<size_t>(active_v[k])];
    mean += pts[k];
  }
  mean /= static_cast<real>(M);

  real r2_sum = real(0);
  for (size_t k = 0; k < M; ++k) {
    r2_sum += (pts[k] - mean).squaredNorm();
    const vec3 &pm = pts[static_cast<size_t>(prv_k[k])];
    const vec3 &pc = pts[k];
    const vec3 &pp = pts[static_cast<size_t>(nxt_k[k])];
    const real lm = (pc - pm).norm();
    const real lp_len = (pp - pc).norm();
    w_seg[k] = real(0.5) * (lm + lp_len);
    l_sum += lp_len;
    const vec3 dt = pp - pm;
    const real dtn = dt.norm();
    if (dtn > real(1e-12))
      T[k] = dt / dtn;
  }

  const real r_rms = std::max(std::sqrt(r2_sum / static_cast<real>(M)), real(1e-4));
  const real l_ref = std::max(l_sum / static_cast<real>(M), real(1e-5));
  const real eps_d = std::max(real(0.25) * l_ref, real(1e-5) * r_rms);
  const real eps2 = eps_d * eps_d;
  const real q_pow = real(2.5); // p = 3.5 -> exponent p - 1 = 2.5

  albers::position_bvh bvh;
  const bool use_bh = (M > 128);
  if (use_bh)
    bvh.build(pts, w_seg);

  std::vector<vec3> n_dip(M, vec3::Zero());
  std::vector<uint8_t> accepted(M, 0);

  for (size_t k = 0; k < M; ++k) {
    const int cid_k = comp_id[k];
    const int mc = comp_size[static_cast<size_t>(cid_k)];
    const int skip_eff = std::min(4, std::max(0, (mc - 3) / 2));

    auto is_skipped = [&](size_t j) -> bool {
      if (comp_id[j] != cid_k)
        return false;
      const int diff = std::abs(static_cast<int>(j) - static_cast<int>(k));
      return std::min(diff, mc - diff) <= skip_eff;
    };

    vec3 d_sum = vec3::Zero();
    real k_abs_sum = real(0);
    auto accum_sample = [&](const vec3 &pj, real wj) {
      if (!(wj > real(1e-12)))
        return;
      const vec3 r = pj - pts[k];
      const real s = r.squaredNorm() + eps2;
      const vec3 r_perp = r - r.dot(T[k]) * T[k];
      const vec3 c = (real(2) / s) * r_perp;
      const real kmag = c.norm();
      const real W = wj * std::pow(kmag + real(1e-12), q_pow);
      d_sum += W * c;
      k_abs_sum += W * kmag;
    };

    if (use_bh && !bvh.internal_nodes_.empty()) {
      vec3 skip_min = pts[k];
      vec3 skip_max = pts[k];
      int cur_b = static_cast<int>(k);
      int cur_f = static_cast<int>(k);
      for (int h = 0; h < skip_eff; ++h) {
        cur_b = prv_k[static_cast<size_t>(cur_b)];
        skip_min = skip_min.cwiseMin(pts[static_cast<size_t>(cur_b)]);
        skip_max = skip_max.cwiseMax(pts[static_cast<size_t>(cur_b)]);
        cur_f = nxt_k[static_cast<size_t>(cur_f)];
        skip_min = skip_min.cwiseMin(pts[static_cast<size_t>(cur_f)]);
        skip_max = skip_max.cwiseMax(pts[static_cast<size_t>(cur_f)]);
      }
      bvh.traverse_safe(
          pts[k], real(0.25),
          [&](index_t nid) {
            return albers::position_bvh::aabb_dist2(
                       skip_min, skip_max, bvh.xyz_min(nid),
                       bvh.xyz_max(nid)) > real(0);
          },
          [&](index_t nid) {
            accum_sample(bvh.center(nid), bvh.mass(nid));
          },
          [&](index_t /*lid*/, index_t prim) {
            const size_t sj = static_cast<size_t>(prim);
            if (!is_skipped(sj))
              accum_sample(pts[sj], w_seg[sj]);
          });
    } else {
      for (size_t j = 0; j < M; ++j) {
        if (!is_skipped(j))
          accum_sample(pts[j], w_seg[j]);
      }
    }

    if (k_abs_sum > real(1e-24)) {
      const real coh = d_sum.norm() / k_abs_sum;
      if (coh >= real(0.15)) {
        vec3 n_cand = d_sum - d_sum.dot(T[k]) * T[k];
        const real nrm = n_cand.norm();
        if (nrm > real(1e-12)) {
          n_dip[k] = n_cand / nrm;
          accepted[k] = 1;
        }
      }
    }
  }

  auto fallback_perp = [](const vec3 &Tk) -> vec3 {
    const vec3 ref =
        (std::abs(Tk[2]) < real(0.9)) ? vec3(0, 0, 1) : vec3(1, 0, 0);
    vec3 u = ref - ref.dot(Tk) * Tk;
    const real un = u.norm();
    return (un > real(1e-12)) ? vec3(u / un) : vec3::UnitY();
  };

  for (size_t c = 0; c < loops.size(); ++c) {
    const int c0 = comp_start[c];
    const int mc = comp_size[c];
    for (int off = 0; off < mc; ++off) {
      const size_t k = static_cast<size_t>(c0 + off);
      if (accepted[k])
        continue;
      vec3 bridged = vec3::Zero();
      for (int step = 1; step <= mc / 2; ++step) {
        const size_t kp = static_cast<size_t>(c0 + (off + mc - (step % mc)) % mc);
        const size_t kn = static_cast<size_t>(c0 + (off + step) % mc);
        if (accepted[kp])
          bridged += n_dip[kp];
        if (accepted[kn])
          bridged += n_dip[kn];
        bridged -= bridged.dot(T[k]) * T[k];
        if (bridged.norm() > real(1e-8))
          break;
      }
      if (bridged.norm() <= real(1e-8)) {
        const vec3 curv = pts[static_cast<size_t>(nxt_k[k])] -
                          real(2) * pts[k] +
                          pts[static_cast<size_t>(prv_k[k])];
        bridged = curv - curv.dot(T[k]) * T[k];
      }
      const real bn = bridged.norm();
      n_dip[k] = (bn > real(1e-12)) ? vec3(bridged / bn) : fallback_perp(T[k]);
    }
  }

  std::vector<vec3> n_tmp(M, vec3::Zero());
  for (int pass = 0; pass < 2; ++pass) {
    for (size_t k = 0; k < M; ++k) {
      vec3 avg = n_dip[static_cast<size_t>(prv_k[k])] + real(2) * n_dip[k] +
                 n_dip[static_cast<size_t>(nxt_k[k])];
      avg -= avg.dot(T[k]) * T[k];
      const real an = avg.norm();
      n_tmp[k] = (an > real(1e-12)) ? vec3(avg / an) : n_dip[k];
    }
    n_dip.swap(n_tmp);
  }

  for (size_t k = 0; k < M; ++k) {
    vec3 bk = T[k].cross(n_dip[k]);
    const real bn = bk.norm();
    if (bn > real(1e-12)) {
      b_out[static_cast<size_t>(active_v[k])] = bk / bn;
    }
  }
}

} // namespace dupin_constraint_detail

/// Dupin-binormal C1 / geodesic curvature: s_i b_i . (x_prev - 2 x_i + x_next),
/// where s_i = h_i^{-3/2} and b_i = T_i x n_in is tangent to the local Dupin
/// surface and normal to the curve.
class sobolev_dupin_c1_constraint : public sobolev_constraint {
public:
  explicit sobolev_dupin_c1_constraint(real w) : w_(w) {}

  static ptr create(real w) {
    return std::make_shared<sobolev_dupin_c1_constraint>(w);
  }

  real weight() const override { return w_; }

  void prepare_step(const asawa::rod::rod &rod) override {
    dupin_constraint_detail::compute_dupin_binormals(rod, cached_b_);
    cache_.prepare(rod, false);
  }

  void residual(const asawa::rod::rod &rod,
                std::vector<real> &phi) const override {
    if (!(w_ > real(0)))
      return;
    std::vector<vec3> b_scratch;
    std::vector<real> h_scratch;
    const std::vector<vec3> *b_ptr = nullptr;
    const std::vector<real> *h_ptr = nullptr;
    resolve_b_h(rod, b_ptr, h_ptr, b_scratch, h_scratch);
    const auto &b = *b_ptr;
    const auto &h = *h_ptr;

    const auto &x = rod.x();
    const size_t n = x.size();
    for (size_t i = 0; i < n; ++i) {
      if (i >= b.size() || !(b[i].squaredNorm() > real(0.5)))
        continue;
      const auto ci = asawa::rod::corner_id(static_cast<int>(i));
      const auto cp = rod.prev(ci);
      const auto cn = rod.next(ci);
      if (cp < asawa::rod::corner_id(0) || cn < asawa::rod::corner_id(0))
        continue;
      const size_t ip = static_cast<size_t>(static_cast<int>(cp));
      const size_t in = static_cast<size_t>(static_cast<int>(cn));
      if (ip >= n || in >= n)
        continue;
      const real hi = h[i];
      const real s = real(1) / (hi * std::sqrt(hi));
      const vec3 d = s * (x[ip] - real(2) * x[i] + x[in]);
      phi.push_back(b[i].dot(d));
    }
  }

  void jacobian(const asawa::rod::rod &rod,
                std::vector<sobolev_constraint_row> &rows) const override {
    if (!(w_ > real(0)))
      return;
    std::vector<vec3> b_scratch;
    std::vector<real> h_scratch;
    const std::vector<vec3> *b_ptr = nullptr;
    const std::vector<real> *h_ptr = nullptr;
    resolve_b_h(rod, b_ptr, h_ptr, b_scratch, h_scratch);
    const auto &b = *b_ptr;
    const auto &h = *h_ptr;

    const auto &x = rod.x();
    const size_t n = x.size();
    const real slack = real(1) / w_;
    for (size_t i = 0; i < n; ++i) {
      if (i >= b.size() || !(b[i].squaredNorm() > real(0.5)))
        continue;
      const auto ci = asawa::rod::corner_id(static_cast<int>(i));
      const auto cp = rod.prev(ci);
      const auto cn = rod.next(ci);
      if (cp < asawa::rod::corner_id(0) || cn < asawa::rod::corner_id(0))
        continue;
      const int ip = static_cast<int>(cp);
      const int in = static_cast<int>(cn);
      if (ip < 0 || in < 0 || static_cast<size_t>(ip) >= n ||
          static_cast<size_t>(in) >= n)
        continue;
      const real hi = h[i];
      const real s = real(1) / (hi * std::sqrt(hi));
      const vec3 sb = s * b[i];
      sobolev_constraint_row row;
      row.slack = slack;
      row.terms.push_back({ip, sb});
      row.terms.push_back({static_cast<int>(i), real(-2) * sb});
      row.terms.push_back({in, sb});
      rows.push_back(std::move(row));
    }
  }

private:
  void resolve_b_h(const asawa::rod::rod &rod,
                   const std::vector<vec3> *&b_ptr,
                   const std::vector<real> *&h_ptr,
                   std::vector<vec3> &b_scratch,
                   std::vector<real> &h_scratch) const {
    if (rod.x().size() == cache_.n && cached_b_.size() == cache_.n &&
        cache_.h.size() == cache_.n &&
        dupin_constraint_detail::rod_topo_hash(rod) == cache_.hash) {
      b_ptr = &cached_b_;
      h_ptr = &cache_.h;
      return;
    }
    dupin_constraint_detail::compute_dupin_binormals(rod, b_scratch);
    continuity_constraint_detail::compute_vertex_spacing_and_tangents(
        rod, h_scratch, nullptr);
    b_ptr = &b_scratch;
    h_ptr = &h_scratch;
  }

  real w_ = 1.0;
  std::vector<vec3> cached_b_;
  continuity_constraint_detail::vertex_spacing_cache cache_;
};

/// Dupin-binormal C2 / geodesic min-jerk:
/// s_i b_i . (-x_{i-2} + 2 x_{i-1} - 2 x_{i+1} + x_{i+2}), with
/// s_i = (2 h_i^{5/2})^{-1}, projected into the local Dupin surface nullspace.
class sobolev_dupin_c2_constraint : public sobolev_constraint {
public:
  explicit sobolev_dupin_c2_constraint(real w) : w_(w) {}

  static ptr create(real w) {
    return std::make_shared<sobolev_dupin_c2_constraint>(w);
  }

  real weight() const override { return w_; }

  void prepare_step(const asawa::rod::rod &rod) override {
    dupin_constraint_detail::compute_dupin_binormals(rod, cached_b_);
    cache_.prepare(rod, false);
  }

  void residual(const asawa::rod::rod &rod,
                std::vector<real> &phi) const override {
    if (!(w_ > real(0)))
      return;
    std::vector<vec3> b_scratch;
    std::vector<real> h_scratch;
    const std::vector<vec3> *b_ptr = nullptr;
    const std::vector<real> *h_ptr = nullptr;
    resolve_b_h(rod, b_ptr, h_ptr, b_scratch, h_scratch);
    const auto &b = *b_ptr;
    const auto &h = *h_ptr;

    const auto &x = rod.x();
    int im2 = 0, im1 = 0, ip1 = 0, ip2 = 0;
    for (size_t i = 0; i < x.size(); ++i) {
      if (i >= b.size() || !(b[i].squaredNorm() > real(0.5)))
        continue;
      if (!stencil(rod, static_cast<int>(i), im2, im1, ip1, ip2))
        continue;
      const real hi = h[i];
      const real s = real(1) / (real(2) * hi * hi * std::sqrt(hi));
      const vec3 d = s * (-x[static_cast<size_t>(im2)] +
                          real(2) * x[static_cast<size_t>(im1)] -
                          real(2) * x[static_cast<size_t>(ip1)] +
                          x[static_cast<size_t>(ip2)]);
      phi.push_back(b[i].dot(d));
    }
  }

  void jacobian(const asawa::rod::rod &rod,
                std::vector<sobolev_constraint_row> &rows) const override {
    if (!(w_ > real(0)))
      return;
    std::vector<vec3> b_scratch;
    std::vector<real> h_scratch;
    const std::vector<vec3> *b_ptr = nullptr;
    const std::vector<real> *h_ptr = nullptr;
    resolve_b_h(rod, b_ptr, h_ptr, b_scratch, h_scratch);
    const auto &b = *b_ptr;
    const auto &h = *h_ptr;

    const real slack = real(1) / w_;
    int im2 = 0, im1 = 0, ip1 = 0, ip2 = 0;
    for (size_t i = 0; i < rod.x().size(); ++i) {
      if (i >= b.size() || !(b[i].squaredNorm() > real(0.5)))
        continue;
      if (!stencil(rod, static_cast<int>(i), im2, im1, ip1, ip2))
        continue;
      const real hi = h[i];
      const real s = real(1) / (real(2) * hi * hi * std::sqrt(hi));
      const vec3 sb = s * b[i];
      sobolev_constraint_row row;
      row.slack = slack;
      row.terms.push_back({im2, -sb});
      row.terms.push_back({im1, real(2) * sb});
      row.terms.push_back({ip1, real(-2) * sb});
      row.terms.push_back({ip2, sb});
      rows.push_back(std::move(row));
    }
  }

private:
  void resolve_b_h(const asawa::rod::rod &rod,
                   const std::vector<vec3> *&b_ptr,
                   const std::vector<real> *&h_ptr,
                   std::vector<vec3> &b_scratch,
                   std::vector<real> &h_scratch) const {
    if (rod.x().size() == cache_.n && cached_b_.size() == cache_.n &&
        cache_.h.size() == cache_.n &&
        dupin_constraint_detail::rod_topo_hash(rod) == cache_.hash) {
      b_ptr = &cached_b_;
      h_ptr = &cache_.h;
      return;
    }
    dupin_constraint_detail::compute_dupin_binormals(rod, b_scratch);
    continuity_constraint_detail::compute_vertex_spacing_and_tangents(
        rod, h_scratch, nullptr);
    b_ptr = &b_scratch;
    h_ptr = &h_scratch;
  }

  static bool stencil(const asawa::rod::rod &rod, int i, int &im2, int &im1,
                      int &ip1, int &ip2) {
    const size_t n = rod.x().size();
    const auto ci = asawa::rod::corner_id(i);
    const auto cim1 = rod.prev(ci);
    const auto cip1 = rod.next(ci);
    if (cim1 < asawa::rod::corner_id(0) || cip1 < asawa::rod::corner_id(0))
      return false;
    const auto cim2 = rod.prev(cim1);
    const auto cip2 = rod.next(cip1);
    if (cim2 < asawa::rod::corner_id(0) || cip2 < asawa::rod::corner_id(0))
      return false;
    im2 = static_cast<int>(cim2);
    im1 = static_cast<int>(cim1);
    ip1 = static_cast<int>(cip1);
    ip2 = static_cast<int>(cip2);
    if (im2 < 0 || im1 < 0 || ip1 < 0 || ip2 < 0)
      return false;
    if (static_cast<size_t>(im2) >= n || static_cast<size_t>(im1) >= n ||
        static_cast<size_t>(ip1) >= n || static_cast<size_t>(ip2) >= n)
      return false;
    return true;
  }

  real w_ = 1.0;
  std::vector<vec3> cached_b_;
  continuity_constraint_detail::vertex_spacing_cache cache_;
};

/// Unilateral edge-edge contact nullspace constraint.
/// Never emits bilateral residual/jacobian rows (so it stays out of
/// Newton backprojection and bilateral nullspace P). Instead, during
/// project_gradient(), pairs closer than d_act = d_act_scale * diameter
/// whose current descent velocity (-g) is closing (C_AB(g) > 0) enter a
/// primal-dual active set in the Sobolev A-metric, killing normal closing
/// while leaving 2D tangential/binormal/rolling motion completely free.
class sobolev_contact_constraint : public sobolev_constraint {
public:
  explicit sobolev_contact_constraint(real d_act_diam_scale = real(1.25),
                                      real ridge = real(1e-6))
      : d_act_scale_(std::max(d_act_diam_scale, real(0))),
        ridge_((ridge > real(0)) ? ridge : real(1e-6)) {}

  static ptr create(real d_act_diam_scale = real(1.25),
                    real ridge = real(1e-6)) {
    return std::make_shared<sobolev_contact_constraint>(d_act_diam_scale, ridge);
  }

  real weight() const override { return d_act_scale_; }

  void residual(const asawa::rod::rod &, std::vector<real> &) const override {}

  void jacobian(const asawa::rod::rod &,
                std::vector<sobolev_constraint_row> &) const override {}

  bool accumulate_smooth_particular(const asawa::rod::rod &,
                                    std::vector<vec3> &) const override {
    return true;
  }

  void collect_closing_rows(const asawa::rod::rod &rod,
                            const std::vector<vec3> &g_ref,
                            std::vector<sobolev_constraint_row> &rows,
                            size_t max_rows = 256) const {
    if (!(d_act_scale_ > real(0)) || g_ref.size() < rod.x().size())
      return;
    const real base_diam =
        (rod._r > real(0))
            ? real(2) * rod._r
            : real(0.2) *
                  std::max(const_cast<asawa::rod::rod &>(rod).lavg(),
                           real(1e-3));
    const real d_act = d_act_scale_ * base_diam;
    if (!(d_act > real(1e-12)))
      return;

    const std::vector<rod_contact_pair> pairs =
        rod_near_contact_edge_pairs(rod, d_act);
    const size_t n = g_ref.size();
    size_t added = 0;
    for (const rod_contact_pair &cp : pairs) {
      if (added >= max_rows)
        break;
      if (cp.a0 < 0 || cp.a1 < 0 || cp.b0 < 0 || cp.b1 < 0)
        continue;
      if (static_cast<size_t>(cp.a0) >= n || static_cast<size_t>(cp.a1) >= n ||
          static_cast<size_t>(cp.b0) >= n || static_cast<size_t>(cp.b1) >= n)
        continue;

      const real wa0 = real(1) - cp.s;
      const real wa1 = cp.s;
      const real wb0 = -(real(1) - cp.u);
      const real wb1 = -cp.u;
      const vec3 &nh = cp.n_hat;
      // C_AB(v) = n_hat . (p_A(v) - p_B(v)); closing means C_AB(-g) < 0 <=> C_AB(g) > 0.
      const real cg = nh.dot(wa0 * g_ref[static_cast<size_t>(cp.a0)] +
                             wa1 * g_ref[static_cast<size_t>(cp.a1)] +
                             wb0 * g_ref[static_cast<size_t>(cp.b0)] +
                             wb1 * g_ref[static_cast<size_t>(cp.b1)]);
      if (!(cg > real(0)))
        continue;

      sobolev_constraint_row row;
      row.slack = ridge_;
      row.null_ridge = ridge_;
      row.terms.push_back({cp.a0, wa0 * nh});
      row.terms.push_back({cp.a1, wa1 * nh});
      row.terms.push_back({cp.b0, wb0 * nh});
      row.terms.push_back({cp.b1, wb1 * nh});
      rows.push_back(std::move(row));
      ++added;
    }
  }

private:
  real d_act_scale_ = real(1.25);
  real ridge_ = real(1e-6);
};

/// Stacks constraint objects and solves the saddle with the fractional metric.
/// Repulsive Curves §5.3. The V-cycle is A^{-1}. The solver does not name
/// the constraints it holds.
class sobolev_constraint_solver {
public:
  int max_cg = 8;

  void add(sobolev_constraint::ptr c) {
    if (c)
      constraints_.push_back(std::move(c));
  }

  void add_proj(sobolev_constraint::ptr c) {
    if (c)
      proj_.push_back(std::move(c));
  }

  real resolved_floor_d(real fallback = real(0)) const {
    for (const auto &c : proj_) {
      if (auto *fc = dynamic_cast<const sobolev_floor_constraint *>(c.get()))
        return fc->resolved_floor_d();
    }
    for (const auto &c : constraints_) {
      if (auto *fc = dynamic_cast<const sobolev_floor_constraint *>(c.get()))
        return fc->resolved_floor_d();
    }
    return fallback;
  }

  bool empty() const { return constraints_.empty() && proj_.empty(); }

  void init_rest(const asawa::rod::rod &rod) {
    for (const auto &c : constraints_)
      c->init_rest(rod);
    for (const auto &c : proj_)
      c->init_rest(rod);
  }

  void prepare_step(const asawa::rod::rod &rod) {
    for (const auto &c : constraints_)
      c->prepare_step(rod);
    for (const auto &c : proj_)
      c->prepare_step(rod);
  }

  real proj_energy(const asawa::rod::rod &rod) const {
    real E = real(0);
    std::vector<real> phi;
    for (const auto &c : proj_) {
      const real w = c ? c->weight() : real(0);
      if (!(w > real(0)))
        continue;
      phi.clear();
      c->residual(rod, phi);
      real p2 = real(0);
      for (real v : phi)
        p2 += v * v;
      E += real(0.5) * w * w * p2;
    }
    return E;
  }

  /// g solves (A + C_pᵀ W C_p) g + C_hᵀ λ = f + C_pᵀ W Φ.
  std::vector<vec3>
  project_gradient(asawa::rod::rod &rod, const std::vector<vec3> &f,
                   const sobolev_tangent_point_force_config &cfg,
                   real l0_abs,
                   const sobolev_mg_hook *extra_hook = nullptr) const {
    if (f.empty())
      return {};
    if (empty()) {
      return extra_hook
                 ? sobolev_mg_solve(rod, f, cfg, l0_abs, {}, *extra_hook)
                 : sobolev_mg_solve(rod, f, cfg, l0_abs);
    }

    std::vector<vec3> load = f;
    sobolev_gram Gg;
    fill_gram(rod, Gg);
    Gg.add_force(load);

    std::vector<sobolev_constraint_row> rows;
    stack_jacobian(rod, rows);
    bool has_contact = false;
    for (const auto &c : constraints_) {
      if (dynamic_cast<const sobolev_contact_constraint *>(c.get())) {
        has_contact = true;
        break;
      }
    }
    if (rows.empty() && !has_contact)
      return apply_A_proj(rod, load, cfg, l0_abs, extra_hook);

    std::vector<sobolev_constraint_row> soft;
    for (const auto &row : rows) {
      if (row.slack != real(0))
        soft.push_back(row);
    }
    auto ctx = build_sobolev_mg_context(rod, cfg, l0_abs, {},
                                        proj_hook(extra_hook));
    const std::vector<vec3> g0 = sobolev_mg_solve_with_context(ctx, load);
    std::vector<vec3> g = g0;
    if (!soft.empty()) {
      std::vector<real> rhs;
      apply_C(soft, g0, rhs);
      std::vector<real> lambda(soft.size(), real(0));
      schur_proj_with_context(rod, soft, rhs, ctx, lambda);

      std::vector<vec3> ct;
      apply_CT(soft, lambda, f.size(), ct);
      const std::vector<vec3> corr = sobolev_mg_solve_with_context(ctx, ct);
      for (size_t i = 0; i < g.size() && i < corr.size(); ++i)
        g[i] -= corr[i];
    }

    if (has_contact) {
      std::vector<sobolev_constraint_row> active_c;
      for (const auto &c : constraints_) {
        if (auto *cc = dynamic_cast<const sobolev_contact_constraint *>(c.get()))
          cc->collect_closing_rows(rod, g, active_c);
      }
      if (!active_c.empty()) {
        if (!ctx.use_fallback && !ctx.ops.empty()) {
          auto &P0 = ctx.ops[0].P;
          P0.rows.reserve(P0.rows.size() + active_c.size());
          P0.ridge.reserve(P0.ridge.size() + active_c.size());
          for (const auto &row : active_c) {
            std::vector<sobolev_projector::term> terms;
            terms.reserve(row.terms.size());
            for (const auto &t : row.terms)
              terms.push_back({t.i, t.c});
            if (terms.empty())
              continue;
            P0.rows.push_back(std::move(terms));
            P0.ridge.push_back(std::max(row.null_ridge, real(1e-6)));
          }
          P0.factor();
          const std::vector<vec3> gc0 = sobolev_mg_solve_with_context(ctx, load);
          g = gc0;
          if (!soft.empty()) {
            std::vector<real> rhs;
            apply_C(soft, gc0, rhs);
            std::vector<real> lambda(soft.size(), real(0));
            schur_proj_with_context(rod, soft, rhs, ctx, lambda);

            std::vector<vec3> ct;
            apply_CT(soft, lambda, f.size(), ct);
            const std::vector<vec3> corr =
                sobolev_mg_solve_with_context(ctx, ct);
            for (size_t i = 0; i < g.size() && i < corr.size(); ++i)
              g[i] -= corr[i];
          }
        } else {
          // Small fallback rod (< dense_cg_threshold): fast single Schur pass.
          std::vector<sobolev_constraint_row> comb = soft;
          comb.insert(comb.end(), active_c.begin(), active_c.end());
          std::vector<real> rhs;
          apply_C(comb, g0, rhs);
          std::vector<real> lambda(comb.size(), real(0));
          schur_proj_with_context(rod, comb, rhs, ctx, lambda);
          std::vector<vec3> ct;
          apply_CT(comb, lambda, f.size(), ct);
          const std::vector<vec3> corr = sobolev_mg_solve_with_context(ctx, ct);
          g = g0;
          for (size_t i = 0; i < g.size() && i < corr.size(); ++i)
            g[i] -= corr[i];
        }
      }
    }
    return g;
  }

  /// Paper §5.3.2: repeat the Newton correction until max |Φ| < 10^{-4}.
  /// Returns that max. Eight steps is the cap; the paper rarely needs three.
  static constexpr real backproj_tol = real(1e-4);
  static constexpr int backproj_newton = 8;

  real project_positions(asawa::rod::rod &rod,
                         const sobolev_tangent_point_force_config &cfg,
                         real l0_abs, bool log = false) const {
    if (empty() || rod.x().empty())
      return real(0);
    real viol = real(0);
    int used = 0;
    for (int it = 0; it < backproj_newton; ++it) {
      std::vector<sobolev_constraint_row> rows;
      std::vector<real> phi;
      stack(rod, rows, phi);
      viol = phi_abs_max(phi);
      if (rows.empty() || phi.size() != rows.size() || !(viol >= backproj_tol))
        break;
      const real before = viol;
      const std::vector<vec3> x_pre = rod.x();
      if (!newton_backproject_once(rod, cfg, l0_abs, rows, phi, log && used == 0))
        break;
      const rod_edge_ccd_result ccd_hit =
          rod_edge_edge_toi(rod, x_pre, rod.x());
      if (ccd_hit.hit) {
        if (log) {
          demo_log() << "[sobolev proj] ccd_hit it=" << it
                     << " toi=" << ccd_hit.toi << std::endl;
        }
        rod.x() = x_pre;
        rod._update_frames();
        viol = before;
        break;
      }
      std::vector<real> after_phi;
      std::vector<sobolev_constraint_row> after_rows;
      stack(rod, after_rows, after_phi);
      const real after = phi_abs_max(after_phi);
      if (!(after < before)) {
        rod.x() = x_pre;
        rod._update_frames();
        viol = before;
        break;
      }
      ++used;
      viol = after;
    }
    if (log) {
      demo_log() << "[sobolev proj] newton=" << used
                << " |Phi|_max=" << viol << std::endl;
    }
    return viol;
  }

private:
  static real phi_abs_max(const std::vector<real> &phi) {
    real m = 0.0;
    for (real a : phi) {
      const real b = std::abs(a);
      if (std::isfinite(b))
        m = std::max(m, b);
    }
    return m;
  }

  /// One step of Eq. 23. z = C†(−Φ) is a particular solution. y solves
  /// P A P y = P A z, so x += z − y is the A-smallest correction.
  bool newton_backproject_once(asawa::rod::rod &rod,
                               const sobolev_tangent_point_force_config &cfg,
                               real l0_abs,
                               const std::vector<sobolev_constraint_row> &rows,
                               const std::vector<real> &phi, bool log) const {
    const int m = static_cast<int>(rows.size());
    if (m == 0 || static_cast<int>(phi.size()) != m)
      return false;
    const int nvert = static_cast<int>(rod.x().size());

    std::vector<vec3> z;
    bool has_smooth_length = false;
    for (const auto &c : constraints_) {
      if (dynamic_cast<const sobolev_total_length_constraint *>(c.get()) ||
          dynamic_cast<const sobolev_loop_length_constraint *>(c.get())) {
        has_smooth_length = true;
        break;
      }
    }
    bool use_smooth_particular = false;
    if (has_smooth_length) {
      std::vector<vec3> z_smooth(static_cast<size_t>(std::max(nvert, 0)),
                                 vec3::Zero());
      bool all_ok = true;
      for (const auto &c : constraints_) {
        if (!c || !c->accumulate_smooth_particular(rod, z_smooth)) {
          all_ok = false;
          break;
        }
      }
      if (all_ok) {
        z = std::move(z_smooth);
        use_smooth_particular = true;
      }
    }

    if (!use_smooth_particular) {
      bool use_sparse = false;
      for (const auto &c : constraints_) {
        if (c && c->prefer_sparse_backproj()) {
          use_sparse = true;
          break;
        }
      }

      vecX lambda(m);
      bool solved_sparse = false;
      if (use_sparse) {
        std::vector<Eigen::Triplet<double>> c_trips;
        c_trips.reserve(static_cast<size_t>(m) * 4u);
        for (int a = 0; a < m; ++a) {
          for (const auto &t : rows[static_cast<size_t>(a)].terms) {
            if (t.i < 0 || t.i >= nvert)
              continue;
            for (int k = 0; k < 3; ++k) {
              const double val = static_cast<double>(t.c[k]);
              if (val != 0.0)
                c_trips.emplace_back(a, 3 * t.i + k, val);
            }
          }
        }
        Eigen::SparseMatrix<double> C_sp(m, std::max(3 * nvert, 1));
        C_sp.setFromTriplets(c_trips.begin(), c_trips.end());
        Eigen::SparseMatrix<double> G_sp = (C_sp * C_sp.transpose()).pruned();

        std::vector<Eigen::Triplet<double>> d_trips;
        d_trips.reserve(static_cast<size_t>(m));
        for (int a = 0; a < m; ++a) {
          const double diag =
              std::max(static_cast<double>(rows[static_cast<size_t>(a)].slack),
                       0.0) +
              1e-10;
          d_trips.emplace_back(a, a, diag);
        }
        Eigen::SparseMatrix<double> D_sp(m, m);
        D_sp.setFromTriplets(d_trips.begin(), d_trips.end());
        G_sp = (G_sp + D_sp).pruned();
        G_sp.makeCompressed();

        Eigen::Matrix<double, Eigen::Dynamic, 1> rhs_d(m);
        for (int a = 0; a < m; ++a)
          rhs_d(a) = -static_cast<double>(phi[static_cast<size_t>(a)]);

        Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> ldlt;
        ldlt.compute(G_sp);
        if (ldlt.info() == Eigen::Success) {
          const Eigen::Matrix<double, Eigen::Dynamic, 1> lam_d = ldlt.solve(rhs_d);
          if (ldlt.info() == Eigen::Success && lam_d.allFinite()) {
            for (int a = 0; a < m; ++a)
              lambda(a) = static_cast<real>(lam_d(a));
            solved_sparse = true;
          }
        }
        if (!solved_sparse) {
          std::vector<Eigen::Triplet<double>> d_reg;
          d_reg.reserve(static_cast<size_t>(m));
          for (int a = 0; a < m; ++a)
            d_reg.emplace_back(a, a, 1e-8);
          Eigen::SparseMatrix<double> D_reg(m, m);
          D_reg.setFromTriplets(d_reg.begin(), d_reg.end());
          Eigen::SparseMatrix<double> G_reg = (G_sp + D_reg).pruned();
          G_reg.makeCompressed();
          Eigen::SparseLU<Eigen::SparseMatrix<double>, Eigen::COLAMDOrdering<int>>
              lu;
          lu.compute(G_reg);
          if (lu.info() == Eigen::Success) {
            const Eigen::Matrix<double, Eigen::Dynamic, 1> lam_d = lu.solve(rhs_d);
            if (lu.info() == Eigen::Success && lam_d.allFinite()) {
              for (int a = 0; a < m; ++a)
                lambda(a) = static_cast<real>(lam_d(a));
              solved_sparse = true;
            }
          }
        }
      }

      if (!solved_sparse) {
        matX G = matX::Zero(m, m);
        std::vector<std::vector<std::pair<int, vec3>>> at(
            static_cast<size_t>(std::max(nvert, 0)));
        for (int a = 0; a < m; ++a) {
          for (const auto &t : rows[static_cast<size_t>(a)].terms) {
            if (t.i < 0 || t.i >= nvert)
              continue;
            at[static_cast<size_t>(t.i)].push_back({a, t.c});
          }
          G(a, a) += rows[static_cast<size_t>(a)].slack;
        }
        for (const auto &touch : at)
          for (const auto &ta : touch)
            for (const auto &tb : touch)
              G(ta.first, tb.first) += ta.second.dot(tb.second);
        vecX rhs(m);
        for (int a = 0; a < m; ++a)
          rhs(a) = -phi[static_cast<size_t>(a)];
        Eigen::CompleteOrthogonalDecomposition<matX> cod(G);
        lambda = cod.solve(rhs);
      }
      std::vector<real> lam(static_cast<size_t>(m));
      for (int a = 0; a < m; ++a)
        lam[static_cast<size_t>(a)] = lambda(a);
      apply_CT(rows, lam, rod.x().size(), z);
    }
    std::vector<vec3> Az;
    sobolev_detail::matvec_A(rod, cfg.alpha_B, cfg.alpha_0, cfg.p1, l0_abs,
                             cfg.bh_eps, z, Az, nullptr, -1, nullptr, nullptr,
                             true, nullptr, nullptr, nullptr, nullptr,
                             cfg.alpha_M);
    sobolev_gram Gram;
    fill_gram(rod, Gram);
    Gram.apply(z, Az);
    std::vector<vec3> y = apply_A_proj(rod, Az, cfg, l0_abs);
    if (!y.empty()) {
      std::vector<vec3> Ay;
      sobolev_detail::matvec_A(rod, cfg.alpha_B, cfg.alpha_0, cfg.p1, l0_abs,
                               cfg.bh_eps, y, Ay, nullptr, -1, nullptr, nullptr,
                               true, nullptr, nullptr, nullptr, nullptr,
                               cfg.alpha_M);
      Gram.apply(y, Ay);
      real num = real(0);
      real den = real(0);
      const size_t ny = std::min({y.size(), Az.size(), Ay.size()});
      for (size_t i = 0; i < ny; ++i) {
        num += y[i].dot(Az[i]);
        den += y[i].dot(Ay[i]);
      }
      real t_y = (den > real(1e-24) && num > real(0) && std::isfinite(num / den))
                     ? std::clamp(num / den, real(0), real(1))
                     : real(0);
      const real z_pk = vec_peak(z);
      const real y_pk = vec_peak(y);
      if (y_pk > real(1e-12) && t_y * y_pk > real(8) * std::max(z_pk, real(1e-6)))
        t_y = (real(8) * std::max(z_pk, real(1e-6))) / y_pk;
      if (t_y != real(1)) {
        for (vec3 &yi : y)
          yi *= t_y;
      }
    }
    if (log)
      log_position_projection(rod, cfg, l0_abs, phi, z, Az, y);
    auto &x = rod.x();
    for (size_t i = 0; i < x.size() && i < z.size(); ++i) {
      const vec3 yi = (i < y.size()) ? y[i] : vec3::Zero();
      x[i] += z[i] - yi;
    }
    rod._update_frames();
    return true;
  }

  static real vec_l2(const std::vector<vec3> &v) {
    real s = 0.0;
    for (const vec3 &a : v)
      s += a.squaredNorm();
    return std::sqrt(s);
  }

  static real vec_peak(const std::vector<vec3> &v) {
    real p = 0.0;
    for (const vec3 &a : v) {
      const real n = a.norm();
      if (std::isfinite(n))
        p = std::max(p, n);
    }
    return p;
  }

  /// |P A P z - P A P y| against the load actually solved, before x += z - y.
  void log_position_projection(asawa::rod::rod &rod,
                               const sobolev_tangent_point_force_config &cfg,
                               real l0_abs, const std::vector<real> &phi,
                               const std::vector<vec3> &z,
                               const std::vector<vec3> &Az,
                               const std::vector<vec3> &y) const {
    real phi2 = 0.0;
    for (real a : phi)
      phi2 += a * a;
    std::vector<vec3> dxy(z.size(), vec3::Zero());
    for (size_t i = 0; i < z.size(); ++i) {
      const vec3 yi = (i < y.size()) ? y[i] : vec3::Zero();
      dxy[i] = z[i] - yi;
    }

    sobolev_projector P;
    sobolev_gram Gunused;
    build_level(rod, P, Gunused,
                const_cast<sobolev_constraint_solver *>(this));
    std::vector<vec3> Paz = Az;
    P.apply(Paz);
    std::vector<vec3> Py = y;
    P.apply(Py);
    std::vector<vec3> APy;
    sobolev_detail::matvec_A(rod, cfg.alpha_B, cfg.alpha_0, cfg.p1, l0_abs,
                             cfg.bh_eps, Py, APy, nullptr, -1, nullptr, nullptr,
                             true, nullptr, nullptr, nullptr, nullptr,
                             cfg.alpha_M);
    P.apply(APy);
    real r2 = 0.0;
    const size_t n = std::min(Paz.size(), APy.size());
    for (size_t i = 0; i < n; ++i)
      r2 += (Paz[i] - APy[i]).squaredNorm();

    std::vector<vec3> Bz, B0z, By, B0y;
    sobolev_detail::matvec_B(rod, z, cfg.p1, l0_abs, cfg.bh_eps, Bz);
    sobolev_detail::matvec_B0(rod, z, cfg.p1, l0_abs, cfg.bh_eps, B0z);
    sobolev_detail::matvec_B(rod, y, cfg.p1, l0_abs, cfg.bh_eps, By);
    sobolev_detail::matvec_B0(rod, y, cfg.p1, l0_abs, cfg.bh_eps, B0y);
    const real ymax = vec_peak(y);
    demo_log() << "[sobolev proj] |Phi|=" << std::sqrt(phi2)
              << " |z|_max=" << vec_peak(z) << " |y|_max=" << ymax
              << " |z-y|_max=" << vec_peak(dxy) << " |Az|=" << vec_l2(Az)
              << " |Bz|=" << vec_l2(Bz) << " |B0z|=" << vec_l2(B0z)
              << " |PAz|=" << vec_l2(Paz) << " |By|=" << vec_l2(By)
              << " |B0y|=" << vec_l2(B0y) << " |r|=" << std::sqrt(r2)
              << std::endl;
    if (ymax > real(10))
      dump_projection_fields(rod.x(), y, z);
  }

  static void write_field(std::ostream &out, const char *name,
                          const std::vector<vec3> &v, size_t n) {
    out << "# " << name << " " << n << "\n";
    for (size_t i = 0; i < n; ++i) {
      const vec3 a = (i < v.size()) ? v[i] : vec3::Zero();
      out << a[0] << " " << a[1] << " " << a[2] << "\n";
    }
  }

  /// Pose before x += z - y, plus the fields that produced the jump.
  static void dump_projection_fields(const std::vector<vec3> &x,
                                     const std::vector<vec3> &y,
                                     const std::vector<vec3> &z) {
    std::error_code ec;
    std::filesystem::create_directories("dump", ec);
    const std::filesystem::path path = "dump/sobolev_blowup.txt";
    std::ofstream out(path);
    if (!out) {
      demo_log() << "[sobolev proj] dump failed " << path << std::endl;
      return;
    }
    const size_t n = x.size();
    write_field(out, "x", x, n);
    write_field(out, "y", y, n);
    write_field(out, "z", z, n);
    demo_log() << "[sobolev proj] dump " << std::filesystem::absolute(path)
              << " n=" << n << std::endl;
  }

  void stack_jacobian(const asawa::rod::rod &rod,
                      std::vector<sobolev_constraint_row> &rows) const {
    for (const auto &c : constraints_)
      c->jacobian(rod, rows);
  }

  void stack(const asawa::rod::rod &rod,
             std::vector<sobolev_constraint_row> &rows,
             std::vector<real> &phi) const {
    for (const auto &c : constraints_) {
      const size_t n0 = rows.size();
      const size_t p0 = phi.size();
      c->residual(rod, phi);
      c->jacobian(rod, rows);
      if (rows.size() - n0 != phi.size() - p0) {
        rows.resize(n0);
        phi.resize(p0);
      }
    }
  }

  static void apply_CT(const std::vector<sobolev_constraint_row> &rows,
                       const std::vector<real> &lambda, size_t n,
                       std::vector<vec3> &out) {
    out.assign(n, vec3::Zero());
    for (size_t k = 0; k < rows.size() && k < lambda.size(); ++k) {
      for (const auto &t : rows[k].terms) {
        if (t.i < 0 || static_cast<size_t>(t.i) >= n)
          continue;
        out[static_cast<size_t>(t.i)] += lambda[k] * t.c;
      }
    }
  }

  static void apply_C(const std::vector<sobolev_constraint_row> &rows,
                      const std::vector<vec3> &y, std::vector<real> &out) {
    out.assign(rows.size(), real(0));
    for (size_t k = 0; k < rows.size(); ++k) {
      real s = 0.0;
      for (const auto &t : rows[k].terms) {
        if (t.i < 0 || static_cast<size_t>(t.i) >= y.size())
          continue;
        s += t.c.dot(y[static_cast<size_t>(t.i)]);
      }
      out[k] = s;
    }
  }

  static void build_level(asawa::rod::rod &rod, sobolev_projector &P,
                          sobolev_gram &G, void *ctx) {
    auto *self = static_cast<sobolev_constraint_solver *>(ctx);
    self->prepare_level_rod(rod);
    std::vector<sobolev_constraint_row> rows;
    self->stack_jacobian(rod, rows);
    P.clear();
    P.ridge.reserve(rows.size());
    for (const auto &row : rows) {
      if (row.slack != real(0))
        continue;
      std::vector<sobolev_projector::term> terms;
      terms.reserve(row.terms.size());
      for (const auto &t : row.terms)
        terms.push_back({t.i, t.c});
      if (terms.empty())
        continue;
      P.rows.push_back(std::move(terms));
      P.ridge.push_back(std::max(row.null_ridge, real(0)));
    }
    P.factor();
    self->fill_gram(rod, G);
  }

  void prepare_level_rod(asawa::rod::rod &rod) const {
    bool edges = false;
    for (const auto &c : constraints_) {
      if (dynamic_cast<const sobolev_edge_length_constraint *>(c.get()) ||
          dynamic_cast<const sobolev_loop_length_constraint *>(c.get()))
        edges = true;
    }
    if (!edges)
      return;
    auto &L = rod.rest_l();
    if (L.size() >= rod.corner_count())
      return;
    L.assign(rod.corner_count(), real(0));
    const auto E = sobolev_detail::build_edges(rod);
    for (size_t e = 0; e < E.n; ++e) {
      const int i0 = E.ep0[e];
      if (i0 < 0 || static_cast<size_t>(i0) >= L.size())
        continue;
      L[static_cast<size_t>(i0)] = E.ell[e];
    }
  }

  void fill_gram(const asawa::rod::rod &rod, sobolev_gram &G) const {
    G.clear();
    for (const auto &c : proj_) {
      std::vector<sobolev_constraint_row> rows;
      std::vector<real> phi;
      c->residual(rod, phi);
      c->jacobian(rod, rows);
      const real w = c->weight();
      if (!(w > real(0)) || rows.empty())
        continue;
      const bool have_phi = phi.size() == rows.size();
      for (size_t k = 0; k < rows.size(); ++k) {
        sobolev_gram::row gr;
        gr.phi = have_phi ? w * phi[k] : real(0);
        gr.terms.reserve(rows[k].terms.size());
        for (const auto &t : rows[k].terms)
          gr.terms.push_back({t.i, w * t.c});
        if (!gr.terms.empty())
          G.rows.push_back(std::move(gr));
      }
    }
  }

  sobolev_mg_hook proj_hook(const sobolev_mg_hook *extra_hook = nullptr) const {
    sobolev_mg_hook hook;
    hook.build = &sobolev_constraint_solver::build_level;
    hook.ctx = const_cast<sobolev_constraint_solver *>(this);
    if (extra_hook) {
      hook.build_edge_metric = extra_hook->build_edge_metric;
      hook.build_level_state = extra_hook->build_level_state;
      hook.metric_ctx = extra_hook->metric_ctx;
      hook.max_metric_level = extra_hook->max_metric_level;
    }
    return hook;
  }

  std::vector<vec3>
  apply_A_proj(asawa::rod::rod &rod, const std::vector<vec3> &b,
               const sobolev_tangent_point_force_config &cfg,
               real l0_abs,
               const sobolev_mg_hook *extra_hook = nullptr) const {
    return sobolev_mg_solve(rod, b, cfg, l0_abs, {}, proj_hook(extra_hook));
  }

  static std::vector<vec3>
  apply_A_inv(asawa::rod::rod &rod, const std::vector<vec3> &b,
              const sobolev_tangent_point_force_config &cfg, real l0_abs) {
    return sobolev_mg_solve(rod, b, cfg, l0_abs);
  }

  /// (C A^{-1} Cᵀ + diag(slack)) λ = rhs reusing built MG hierarchy.
  void schur_proj_with_context(const asawa::rod::rod &rod,
                               const std::vector<sobolev_constraint_row> &rows,
                               const std::vector<real> &rhs,
                               sobolev_mg_context &ctx,
                               std::vector<real> &lambda) const {
    const size_t m = rows.size();
    if (m == 0 || rhs.size() != m)
      return;
    lambda.assign(m, real(0));

    auto apply_S = [&](const std::vector<real> &v, std::vector<real> &out) {
      std::vector<vec3> ct;
      apply_CT(rows, v, rod.x().size(), ct);
      const std::vector<vec3> y = sobolev_mg_solve_with_context(ctx, ct);
      apply_C(rows, y, out);
      for (size_t k = 0; k < m; ++k)
        out[k] += rows[k].slack * v[k];
    };

    std::vector<real> r = rhs;
    std::vector<real> p = r;
    real rr = 0.0;
    for (real a : r)
      rr += a * a;
    const real rr0 = rr;
    const real tol = real(1e-10) * std::max(rr0, real(1));
    const int niter = std::max(1, max_cg);
    for (int it = 0; it < niter; ++it) {
      if (!(rr > tol))
        break;
      std::vector<real> Sp;
      apply_S(p, Sp);
      real pSp = 0.0;
      for (size_t k = 0; k < m; ++k)
        pSp += p[k] * Sp[k];
      if (!(std::abs(pSp) > real(1e-30)))
        break;
      const real alpha = rr / pSp;
      real rr_new = 0.0;
      for (size_t k = 0; k < m; ++k) {
        lambda[k] += alpha * p[k];
        r[k] -= alpha * Sp[k];
        rr_new += r[k] * r[k];
      }
      if (!(rr_new > tol))
        break;
      const real beta = rr_new / rr;
      for (size_t k = 0; k < m; ++k)
        p[k] = r[k] + beta * p[k];
      rr = rr_new;
    }
  }

  /// (C A^{-1} Cᵀ + diag(slack)) λ = rhs.
  void schur_proj(asawa::rod::rod &rod,
                const std::vector<sobolev_constraint_row> &rows,
                const std::vector<real> &rhs,
                const sobolev_tangent_point_force_config &cfg, real l0_abs,
                std::vector<real> &lambda,
                const sobolev_mg_hook *extra_hook = nullptr) const {
    auto ctx =
        build_sobolev_mg_context(rod, cfg, l0_abs, {}, proj_hook(extra_hook));
    schur_proj_with_context(rod, rows, rhs, ctx, lambda);
  }

  std::vector<sobolev_constraint::ptr> constraints_;
  std::vector<sobolev_constraint::ptr> proj_;
};

inline sobolev_constraint_solver
make_sobolev_constraint_solver(const tangent_point_solver_config &cfg) {
  sobolev_constraint_solver solver;
  solver.max_cg = std::max(1, cfg.constraint_cg);
  auto add_hard = [&](const sobolev_constraint_spec &spec) {
    if (spec.w == real(0))
      return;
    switch (spec.type) {
    case sobolev_constraint_type::edge_length:
      solver.add(sobolev_edge_length_constraint::create(spec.slack, false));
      break;
    case sobolev_constraint_type::edge_length_sparse:
      solver.add(sobolev_edge_length_constraint::create(spec.slack, true));
      break;
    case sobolev_constraint_type::total_length:
      solver.add(sobolev_total_length_constraint::create(spec.slack, real(0)));
      break;
    case sobolev_constraint_type::loop_length:
      solver.add(sobolev_loop_length_constraint::create(spec.slack, real(0)));
      break;
    case sobolev_constraint_type::barycenter:
      solver.add(sobolev_barycenter_constraint::create(spec.slack));
      break;
    case sobolev_constraint_type::barycenter_xy:
      solver.add(sobolev_barycenter_xy_constraint::create(
          cfg.load.floor_normal, spec.slack));
      break;
    case sobolev_constraint_type::floor:
      solver.add(sobolev_floor_constraint::create(
          cfg.load.floor_normal, cfg.load.floor_auto, cfg.load.floor_d,
          cfg.load.floor_clearance, real(0), spec.slack));
      break;
    case sobolev_constraint_type::contact:
      solver.add(sobolev_contact_constraint::create(spec.w, spec.slack));
      break;
    case sobolev_constraint_type::c1:
      solver.add(sobolev_c1_constraint::create(spec.w));
      break;
    case sobolev_constraint_type::c2:
      solver.add(sobolev_c2_constraint::create(spec.w));
      break;
    case sobolev_constraint_type::c4:
      solver.add(sobolev_c4_constraint::create(spec.w));
      break;
    case sobolev_constraint_type::dupin_c1:
      solver.add(sobolev_dupin_c1_constraint::create(spec.w));
      break;
    case sobolev_constraint_type::dupin_c2:
      solver.add(sobolev_dupin_c2_constraint::create(spec.w));
      break;
    case sobolev_constraint_type::elastic:
      break;
    }
  };
  auto add_proj = [&](const sobolev_constraint_spec &spec) {
    if (spec.w == real(0))
      return;
    switch (spec.type) {
    case sobolev_constraint_type::c1:
      solver.add_proj(sobolev_c1_constraint::create(spec.w));
      break;
    case sobolev_constraint_type::c2:
      solver.add_proj(sobolev_c2_constraint::create(spec.w));
      break;
    case sobolev_constraint_type::c4:
      solver.add_proj(sobolev_c4_constraint::create(spec.w));
      break;
    case sobolev_constraint_type::dupin_c1:
      solver.add_proj(sobolev_dupin_c1_constraint::create(spec.w));
      break;
    case sobolev_constraint_type::dupin_c2:
      solver.add_proj(sobolev_dupin_c2_constraint::create(spec.w));
      break;
    case sobolev_constraint_type::elastic:
    case sobolev_constraint_type::edge_length:
    case sobolev_constraint_type::edge_length_sparse:
      solver.add_proj(sobolev_elastic_constraint::create(spec.w));
      break;
    case sobolev_constraint_type::total_length:
      solver.add_proj(sobolev_total_length_constraint::create(real(0), spec.w));
      break;
    case sobolev_constraint_type::loop_length:
      solver.add_proj(sobolev_loop_length_constraint::create(real(0), spec.w));
      break;
    case sobolev_constraint_type::barycenter:
    case sobolev_constraint_type::barycenter_xy:
    case sobolev_constraint_type::contact:
      break;
    case sobolev_constraint_type::floor:
      solver.add_proj(sobolev_floor_constraint::create(
          cfg.load.floor_normal, cfg.load.floor_auto, cfg.load.floor_d,
          cfg.load.floor_clearance, spec.w));
      break;
    }
  };
  for (const sobolev_constraint_spec &spec : cfg.hard_constraints)
    add_hard(spec);
  for (const sobolev_constraint_spec &spec : cfg.proj_constraints)
    add_proj(spec);
  if (cfg.load.floor_enable && cfg.load.floor_stiffness > real(0)) {
    solver.add_proj(sobolev_floor_constraint::create(
        cfg.load.floor_normal, cfg.load.floor_auto, cfg.load.floor_d,
        cfg.load.floor_clearance, std::sqrt(cfg.load.floor_stiffness)));
  }
  return solver;
}

} // namespace duchamp
} // namespace gaudi

#endif
