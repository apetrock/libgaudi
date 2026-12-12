#ifndef GAUDI_HEPWORTH_CONFORMAL_SHEAR_HPP
#define GAUDI_HEPWORTH_CONFORMAL_SHEAR_HPP

/// Two position projections that compose only through their weights.
///
/// `cross_ratio_edge` pulls one interior edge's length cross ratio toward a
/// goal `c★` (`log c★` from the config). The local step keeps each triangle
/// at its bake-time area and pays `(w/2) (log c - log c★)^2` in the rest
/// cotangent metric (Springborn, Pinkall, Schröder 2008: a vertex scale
/// leaves `c` unchanged, which is why the area has to be its own constraint).
/// `w` 0 is the projection onto the two rest areas. Default `c★ = 1` is
/// conformal; stretch/shear warp `log c★` along the curvature axis.
///
/// `triangle_shear` keeps `det F = 1` and pays `(w/2) |F - R U|^2`, `U` the
/// area-preserving stretch along a given tangent and `R` its polar. `w` 0 is
/// the closest area-preserving map. The existing `triangle_conformal` row is
/// the resistance: it pulls that stretch back toward a similarity.

#include <array>
#include <cmath>
#include <vector>

#include "gaudi/asawa/shell/shell.hpp"
#include "gaudi/hepworth/block/shell_constraints.hpp"

#include <Eigen/Dense>

namespace gaudi {
namespace hepworth {
namespace block {

class cross_ratio_edge : public block_constraint {
public:
  DEFINE_CREATE_FUNC(cross_ratio_edge)

  /// `x` bakes the hard rest areas / cotangent metric. `c_star` is the
  /// absolute cross-ratio goal (`1` = conformal).
  cross_ratio_edge(const std::vector<index_t> &ids, const std::vector<vec3> &x, real w,
                   std::vector<sim_block::ptr> blocks, real c_star = 1)
      : block_constraint(ids, w, blocks) {
    for (int a = 0; a < 4; ++a)
      _rest[a] = x[static_cast<size_t>(ids[static_cast<size_t>(a)])];
    const real cs = (c_star > real(0) && std::isfinite(c_star)) ? c_star : real(1);
    _log_star = std::log(cs);
    _A0 = triangle_area(_rest[0], _rest[1], _rest[2]);
    _A1 = triangle_area(_rest[0], _rest[3], _rest[1]);
    bake_metric();
    _rest_initialized = true;
  }

  std::string name() override { return "cross_ratio"; }
  bool gauss_newton() const override { return false; }

  /// Closest positions to `cur` in the rest cotangent metric with both
  /// triangles at their rest area. The cross ratio is the soft term. `cur`
  /// is returned when the diamond is degenerate. True when both areas land
  /// within 1e-8.
  bool project_positions(const std::array<vec3, 4> &cur, std::array<vec3, 4> &out) const {
    out = cur;
    if (!_ok)
      return false;
    Eigen::Matrix<real, 12, 12> M = Eigen::Matrix<real, 12, 12>::Zero();
    for (int a = 0; a < 4; ++a)
      for (int b = 0; b < 4; ++b)
        for (int c = 0; c < 3; ++c)
          M(3 * a + c, 3 * b + c) = _H(a, b);
    for (int it = 0; it < 12; ++it) {
      const real cr = ratio_of(out);
      if (!(cr > real(1e-8)) || !std::isfinite(cr))
        break;
      const real e = std::log(cr) - _log_star;
      Eigen::Matrix<real, 12, 1> glog, dlt, g1, g2;
      grad_log(out, glog);
      for (int a = 0; a < 4; ++a)
        dlt.template segment<3>(3 * a) = out[a] - cur[a];
      const Eigen::Matrix<real, 12, 1> grad = M * dlt + _w * e * glog;
      area_grad(out, 0, 1, 2, g1);
      area_grad(out, 0, 3, 1, g2);
      const real c1 = triangle_area(out[0], out[1], out[2]) - _A0;
      const real c2 = triangle_area(out[0], out[3], out[1]) - _A1;
      Eigen::Matrix<real, 14, 14> K = Eigen::Matrix<real, 14, 14>::Zero();
      K.topLeftCorner<12, 12>() = M + _w * (glog * glog.transpose());
      K.block<12, 1>(0, 12) = g1;
      K.block<12, 1>(0, 13) = g2;
      K.block<1, 12>(12, 0) = g1.transpose();
      K.block<1, 12>(13, 0) = g2.transpose();
      Eigen::Matrix<real, 14, 1> rhs = Eigen::Matrix<real, 14, 1>::Zero();
      rhs.head<12>() = -grad;
      rhs(12) = -c1;
      rhs(13) = -c2;
      const Eigen::Matrix<real, 14, 1> step = K.fullPivLu().solve(rhs);
      if (!step.allFinite())
        break;
      // Full steps. Halve only when the step leaves the reals: the first
      // step leaves the area set along its tangent and the later steps
      // bring the area back.
      real alpha = 1;
      bool moved = false;
      for (int bt = 0; bt < 12; ++bt) {
        std::array<vec3, 4> trial = out;
        for (int a = 0; a < 4; ++a)
          trial[a] += alpha * step.template segment<3>(3 * a);
        bool finite = true;
        for (int a = 0; a < 4; ++a)
          finite = finite && trial[a].allFinite();
        const real rn = ratio_of(trial);
        if (finite && std::isfinite(rn) && rn > real(1e-8)) {
          out = trial;
          moved = true;
          break;
        }
        alpha *= real(0.5);
      }
      if (!moved)
        break;
      const real ae = std::abs(triangle_area(out[0], out[1], out[2]) - _A0) +
                      std::abs(triangle_area(out[0], out[3], out[1]) - _A1);
      if (ae < real(1e-12) && step.head<12>().norm() < real(1e-12))
        break;
    }
    const real ae = std::abs(triangle_area(out[0], out[1], out[2]) - _A0) +
                    std::abs(triangle_area(out[0], out[3], out[1]) - _A1);
    return ae < real(1e-8);
  }

  void project(const vecX &q, vecX &p) override {
    std::array<vec3, 4> cur, landed;
    for (int a = 0; a < 4; ++a)
      cur[a] = _blocks[0]->get_vec3(_ids[static_cast<size_t>(a)], q);
    project_positions(cur, landed);
    bool finite = true;
    for (int a = 0; a < 4; ++a)
      finite = finite && landed[a].allFinite();
    if (!finite)
      landed = cur;
    // p is the solver's vector for every row. Do not resize it.
    int row = 0;
    for (const edge_w &e : _edges) {
      const vec3 d = landed[e.b] - landed[e.a];
      for (int ax = 0; ax < 3; ++ax)
        p[_id0 + row + ax] = e.s * d[ax];
      row += 3;
    }
  }

  void fill_A(index_t &id0, std::vector<trip> &triplets) override {
    _id0 = id0;
    int row = 0;
    for (const edge_w &e : _edges) {
      const index_t ia = _blocks[0]->get_offset_idx(_ids[static_cast<size_t>(e.a)]);
      const index_t ib = _blocks[0]->get_offset_idx(_ids[static_cast<size_t>(e.b)]);
      for (int ax = 0; ax < 3; ++ax) {
        triplets.push_back(trip(_id0 + row + ax, ia + ax, -e.s));
        triplets.push_back(trip(_id0 + row + ax, ib + ax, e.s));
      }
      row += 3;
    }
    id0 += 15;
  }

  real residual_sq(const vecX &q) override {
    std::array<vec3, 4> cur;
    for (int a = 0; a < 4; ++a)
      cur[a] = _blocks[0]->get_vec3(_ids[static_cast<size_t>(a)], q);
    const real r = ratio_of(cur);
    if (!(r > real(0)) || !std::isfinite(r))
      return real(0);
    const real e = std::log(r) - _log_star;
    return _w * e * e;
  }

  static real ratio_of(const std::array<vec3, 4> &X) {
    const real num = (X[3] - X[0]).norm() * (X[2] - X[1]).norm();
    const real den = (X[3] - X[1]).norm() * (X[2] - X[0]).norm();
    return num / den;
  }

private:
  struct edge_w {
    int a, b;
    real s;
  };

  static real cot_at(const vec3 &a, const vec3 &b, const vec3 &c) {
    const vec3 u = b - a, v = c - a;
    const real area2 = u.cross(v).norm();
    if (!(area2 > real(1e-16)))
      return real(0);
    return u.dot(v) / area2;
  }

  void bake_metric() {
    _H.setZero();
    auto add = [&](int a, int b, int c) {
      const real cot = cot_at(_rest[a], _rest[b], _rest[c]);
      _H(b, b) += cot;
      _H(c, c) += cot;
      _H(b, c) -= cot;
      _H(c, b) -= cot;
    };
    add(2, 0, 1);
    add(0, 1, 2);
    add(1, 2, 0);
    add(3, 0, 1);
    add(0, 1, 3);
    add(1, 3, 0);
    _H += real(1e-6) * Eigen::Matrix<real, 4, 4>::Identity();
    const real cot_ij = cot_at(_rest[2], _rest[0], _rest[1]) + cot_at(_rest[3], _rest[0], _rest[1]);
    const real cot_jk = cot_at(_rest[0], _rest[1], _rest[2]);
    const real cot_ki = cot_at(_rest[1], _rest[2], _rest[0]);
    const real cot_jl = cot_at(_rest[0], _rest[1], _rest[3]);
    const real cot_li = cot_at(_rest[1], _rest[3], _rest[0]);
    const real cots[5] = {cot_ij, cot_jk, cot_ki, cot_jl, cot_li};
    const int ends[5][2] = {{0, 1}, {1, 2}, {2, 0}, {1, 3}, {3, 0}};
    for (int e = 0; e < 5; ++e) {
      const real cot = cots[e] > real(1e-8) ? cots[e] : real(1e-8);
      _edges[e] = {ends[e][0], ends[e][1], std::sqrt(_w * cot)};
    }
    const real r0 = ratio_of(_rest);
    _ok = std::isfinite(_log_star) && r0 > real(1e-8) && _A0 > real(1e-12) && _A1 > real(1e-12);
  }

  static real triangle_area(const vec3 &a, const vec3 &b, const vec3 &c) {
    return real(0.5) * (b - a).cross(c - a).norm();
  }

  /// ∂area/∂x. sympy (`cross_ratio_prox.py`): ((c−a) × n̂)/2 on b,
  /// (n̂ × (b−a))/2 on c, and minus both on a.
  static void area_grad(const std::array<vec3, 4> &X, int a, int b, int c,
                        Eigen::Matrix<real, 12, 1> &G) {
    G.setZero();
    const vec3 ab = X[b] - X[a];
    const vec3 ac = X[c] - X[a];
    const vec3 n = ab.cross(ac);
    const real nn = n.norm();
    if (!(nn > real(1e-16)))
      return;
    const vec3 nh = n / nn;
    const vec3 gb = ac.cross(nh) * real(0.5);
    const vec3 gc = nh.cross(ab) * real(0.5);
    const vec3 ga = -(gb + gc);
    G.template segment<3>(3 * a) = ga;
    G.template segment<3>(3 * b) = gb;
    G.template segment<3>(3 * c) = gc;
  }

  /// ∂ log c / ∂X from sympy (`cross_ratio_prox.py`): each wing |b−a| contributes
  /// ±(b−a)/|b−a|², plus on |l−i| and |k−j|, minus on |l−j| and |k−i|.
  static void grad_log(const std::array<vec3, 4> &X, Eigen::Matrix<real, 12, 1> &G) {
    G.setZero();
    const int pairs[4][2] = {{0, 3}, {1, 2}, {1, 3}, {0, 2}};
    const real signs[4] = {1, 1, -1, -1};
    for (int p = 0; p < 4; ++p) {
      const int a = pairs[p][0], b = pairs[p][1];
      const vec3 d = X[b] - X[a];
      const real n2 = d.squaredNorm();
      if (!(n2 > real(1e-16)))
        continue;
      const vec3 g = signs[p] * d / n2;
      G.template segment<3>(3 * b) += g;
      G.template segment<3>(3 * a) -= g;
    }
  }

  std::array<vec3, 4> _rest;
  Eigen::Matrix<real, 4, 4> _H;
  std::array<edge_w, 5> _edges{};
  /// log(c★). The soft penalty pulls log c toward this.
  real _log_star = 0;
  /// Rest areas of triangles (i, j, k) and (i, l, j). Hard.
  real _A0 = 0;
  real _A1 = 0;
  bool _ok = false;
};

/// Goal cross-ratio rows. `c★ = exp(stretch cos 2θ + shear sin 2θ)` with
/// `θ` the shared-edge angle from the chart axis at `cfg.angle` (NaN → 0 =
/// k_hi). Without charts, or with stretch=shear=0, `c★ = 1` (conformal).
inline void init_cross_ratio(const asawa::shell::shell &shell,
                             std::vector<projection_constraint::ptr> &constraints,
                             const std::vector<vec3> &x, real w, const cross_ratio_config &cfg,
                             std::vector<sim_block::ptr> blocks,
                             const std::vector<vertex_chart> *charts = nullptr) {
  if (!(w > real(0)))
    return;
  const real drive =
      std::isfinite(cfg.angle) ? cfg.angle : real(0);
  const bool warp = charts && (cfg.stretch != real(0) || cfg.shear != real(0));
  for (asawa::shell::CornerId c : shell.get_edge_range()) {
    const asawa::shell::CornerId o = shell.other(c);
    if (shell.next(o) < 0 || shell.next(c) < 0)
      continue;
    if (shell.fsize(shell.face(c)) != 3 || shell.fsize(shell.face(o)) != 3)
      continue;
    const index_t i = shell.vert(c);
    const index_t j = shell.vert(shell.next(c));
    const index_t k = shell.vert(shell.next(shell.next(c)));
    const index_t l = shell.vert(shell.next(shell.next(o)));
    if (k == l)
      continue;
    real c_star = real(1);
    if (warp) {
      shape_w Wi, Wj;
      vec3 Ti, Bi, Ni, Tj, Bj, Nj;
      const bool ok_i = vertex_chart_at(charts, i, Wi, Ti, Bi, Ni);
      const bool ok_j = vertex_chart_at(charts, j, Wj, Tj, Bj, Nj);
      if (ok_i || ok_j) {
        const vec3 T = ok_i && ok_j ? (Ti + Tj).normalized()
                                    : (ok_i ? Ti.normalized() : Tj.normalized());
        const vec3 B = ok_i && ok_j ? (Bi + Bj).normalized()
                                    : (ok_i ? Bi.normalized() : Bj.normalized());
        const vec3 e = x[static_cast<size_t>(j)] - x[static_cast<size_t>(i)];
        const real ex = e.dot(T), ey = e.dot(B);
        if (ex * ex + ey * ey > real(1e-16)) {
          const real theta = std::atan2(ey, ex) - drive;
          const real c2 = std::cos(real(2) * theta);
          const real s2 = std::sin(real(2) * theta);
          c_star = std::exp(cfg.stretch * c2 + cfg.shear * s2);
          if (!(c_star > real(0)) || !std::isfinite(c_star))
            c_star = real(1);
        }
      }
    }
    constraints.push_back(
        cross_ratio_edge::create(std::vector<index_t>{i, j, k, l}, x, w, blocks, c_star));
  }
}

class triangle_shear : public block_constraint {
public:
  DEFINE_CREATE_FUNC(triangle_shear)

  /// `axis` is a world tangent. `sigma` is the stretch along it; the
  /// perpendicular stretch is `1 / sigma`, so the area is unchanged.
  triangle_shear(const std::vector<index_t> &ids, const std::vector<vec3> &x, const vec3 &axis,
                 real sigma, real w, std::vector<sim_block::ptr> blocks)
      : block_constraint(ids, w, blocks), _sigma(sigma) {
    mat32 edges, P;
    edges.col(0) = x[static_cast<size_t>(ids[1])] - x[static_cast<size_t>(ids[0])];
    edges.col(1) = x[static_cast<size_t>(ids[2])] - x[static_cast<size_t>(ids[0])];
    P.col(0) = edges.col(0).normalized();
    P.col(1) = (edges.col(1) - edges.col(1).dot(P.col(0)) * P.col(0)).normalized();
    _rest = (P.transpose() * edges).inverse();
    _wa = std::sqrt(std::abs((P.transpose() * edges).determinant()) / real(2));
    vec2 a(P.col(0).dot(axis), P.col(1).dot(axis));
    _a = a.norm() > real(1e-8) ? a.normalized() : vec2(1, 0);
    if (!(_sigma > real(1e-3)) || !std::isfinite(_sigma))
      _sigma = real(1);
    _rest_initialized = true;
  }

  std::string name() override { return "triangle_shear"; }
  bool gauss_newton() const override { return false; }

  /// Prox of `F0`: `det F = 1` hard, `(w/2) |F − R U|²` soft. `w` 0 is the
  /// closest area-preserving map.
  mat2 target_map(const mat2 &F0) const {
    const mat2 U = stretch();
    mat2 F = F0;
    const real w = _w;
    for (int it = 0; it < 16; ++it) {
      const mat2 R = polar_times(F * U.transpose(), U);
      const mat2 G = (F - F0) + w * (F - R);
      const mat2 C = det_gradient(F);
      Eigen::Matrix<real, 4, 1> c;
      c << C(0, 0), C(0, 1), C(1, 0), C(1, 1);
      Eigen::Matrix<real, 4, 1> g;
      g << G(0, 0), G(0, 1), G(1, 0), G(1, 1);
      Eigen::Matrix<real, 5, 5> K = Eigen::Matrix<real, 5, 5>::Zero();
      K.topLeftCorner<4, 4>() = (real(1) + w) * Eigen::Matrix<real, 4, 4>::Identity();
      K.block<4, 1>(0, 4) = c;
      K.block<1, 4>(4, 0) = c.transpose();
      Eigen::Matrix<real, 5, 1> rhs = Eigen::Matrix<real, 5, 1>::Zero();
      rhs.head<4>() = -g;
      rhs(4) = real(1) - F.determinant();
      const Eigen::Matrix<real, 5, 1> step = K.fullPivLu().solve(rhs);
      if (!step.allFinite())
        break;
      const auto phi = [&](const mat2 &M) {
        const mat2 S = polar_times(M * U.transpose(), U);
        return real(0.5) * (M - F0).squaredNorm() + real(0.5) * w * (M - S).squaredNorm() +
               real(1e3) * std::abs(M.determinant() - real(1));
      };
      const real base = phi(F);
      real alpha = 1;
      bool moved = false;
      for (int bt = 0; bt < 12; ++bt) {
        mat2 trial;
        trial << F(0, 0) + alpha * step(0), F(0, 1) + alpha * step(1), F(1, 0) + alpha * step(2),
            F(1, 1) + alpha * step(3);
        if (trial.allFinite() && phi(trial) < base) {
          F = trial;
          moved = true;
          break;
        }
        alpha *= real(0.5);
      }
      if (!moved)
        break;
      if (std::abs(F.determinant() - real(1)) < real(1e-12) && step.head<4>().norm() < real(1e-12))
        break;
    }
    return F;
  }

  void project(const vecX &q, vecX &p) override {
    mat32 edges, P;
    const vec3 q0 = _blocks[0]->get_vec3(_ids[0], q);
    const vec3 q1 = _blocks[0]->get_vec3(_ids[1], q);
    const vec3 q2 = _blocks[0]->get_vec3(_ids[2], q);
    edges.col(0) = q1 - q0;
    edges.col(1) = q2 - q0;
    P.col(0) = edges.col(0).normalized();
    P.col(1) = (edges.col(1) - edges.col(1).dot(P.col(0)) * P.col(0)).normalized();
    const mat2 F = P.transpose() * edges * _rest;
    const mat32 PF = P * target_map(F);
    // p is the solver's vector for every row. Do not resize it.
    p.block(_id0 + 0, 0, 3, 1) = _w * _wa * PF.col(0);
    p.block(_id0 + 3, 0, 3, 1) = _w * _wa * PF.col(1);
  }

  void fill_A(index_t &id0, std::vector<trip> &triplets) override {
    _id0 = id0;
    const index_t i0 = _blocks[0]->get_offset_idx(_ids[0]);
    const index_t i1 = _blocks[0]->get_offset_idx(_ids[1]);
    const index_t i2 = _blocks[0]->get_offset_idx(_ids[2]);
    for (int i = 0; i < 2; ++i) {
      for (int ax = 0; ax < 3; ++ax)
        triplets.push_back(trip(_id0 + 3 * i + ax, i0 + ax, -_w * _wa * (_rest(0, i) + _rest(1, i))));
      for (int ax = 0; ax < 3; ++ax)
        triplets.push_back(trip(_id0 + 3 * i + ax, i1 + ax, _w * _wa * _rest(0, i)));
      for (int ax = 0; ax < 3; ++ax)
        triplets.push_back(trip(_id0 + 3 * i + ax, i2 + ax, _w * _wa * _rest(1, i)));
    }
    id0 += 6;
  }

  real residual_sq(const vecX &q) override {
    mat32 edges, P;
    const vec3 q0 = _blocks[0]->get_vec3(_ids[0], q);
    const vec3 q1 = _blocks[0]->get_vec3(_ids[1], q);
    const vec3 q2 = _blocks[0]->get_vec3(_ids[2], q);
    edges.col(0) = q1 - q0;
    edges.col(1) = q2 - q0;
    P.col(0) = edges.col(0).normalized();
    P.col(1) = (edges.col(1) - edges.col(1).dot(P.col(0)) * P.col(0)).normalized();
    const mat2 F = P.transpose() * edges * _rest;
    const mat2 D = F - target_map(F);
    return _w * _wa * _wa * D.squaredNorm();
  }

private:
  mat2 stretch() const {
    const vec2 b(-_a[1], _a[0]);
    return _sigma * _a * _a.transpose() + (real(1) / _sigma) * b * b.transpose();
  }

  /// sympy (`triangle_shear_prox.py`): ∂ det / ∂F = [[F11, −F10], [−F01, F00]].
  static mat2 det_gradient(const mat2 &F) {
    mat2 C;
    C << F(1, 1), -F(1, 0), -F(0, 1), F(0, 0);
    return C;
  }

  /// `polar(M) * U`. The polar is the rotation critical point of `|F − R U|`.
  static mat2 polar_times(const mat2 &M, const mat2 &U) {
    Eigen::JacobiSVD<mat2> svd(M, Eigen::ComputeFullU | Eigen::ComputeFullV);
    mat2 Rm = svd.matrixU() * svd.matrixV().transpose();
    if (Rm.determinant() < real(0)) {
      mat2 flip = svd.matrixU();
      flip.col(1) *= real(-1);
      Rm = flip * svd.matrixV().transpose();
    }
    return Rm * U;
  }

  mat2 _rest;
  vec2 _a = vec2(1, 0);
  real _sigma = 1;
  real _wa = 1;
};

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
