#ifndef __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_SHAPE_PROJECTION_HPP__
#define __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_SHAPE_PROJECTION_HPP__

/// CMC and Armon as projections onto the one-ring shape operator.
/// The variation is `ring_dir`. The local step is the closest ring on
/// H = H★ (CMC) or (H, z) = (H0, z̄) (Armon). Armon's metric penalty stays
/// soft inside that step. `gauss_newton() == false`, so the row takes the
/// projection dual. Default in the demo stays the Gauss-Newton row.

#include "gaudi/hepworth/block/block_constraint.hpp"
#include "gaudi/hepworth/block/quaternionic_loxodrome.hpp"
#include "gaudi/hepworth/block/quaternionic_ring.hpp"

#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <complex>
#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

namespace shape_proj {

inline vec4 gauge_axis(const vec4 &Y0) { return vec4(-Y0[3], Y0[2], -Y0[1], Y0[0]); }

/// ∂N/∂Y for N = qrot(Y, e3), including normalization. Matches
/// `shape_projection.dN_dY`.
inline Eigen::Matrix<real, 3, 4> dN_dY(const vec4 &Y) {
  const real nrm = Y.norm();
  const vec4 q = nrm > real(0) ? vec4(Y / nrm) : vec4(1, 0, 0, 0);
  Eigen::Matrix<real, 4, 4> P = Eigen::Matrix<real, 4, 4>::Identity();
  P -= q * q.transpose();
  P /= std::max(nrm, real(1e-300));
  const real w = q[0], x = q[1], y = q[2], z = q[3];
  Eigen::Matrix<real, 3, 4> dNdq;
  dNdq << 2 * y, 2 * z, 2 * w, 2 * x, -2 * x, -2 * w, 2 * z, 2 * y, 0, -4 * x, -4 * y, 0;
  return dNdq * P;
}

struct ring_pack {
  vec3 xv = vec3::Zero();
  std::vector<vec3> xr;
  vec4 Yv = vec4(1, 0, 0, 0);
  std::vector<vec4> Yr;
};

inline int pack_n(int m) { return 7 * (1 + m); }

inline bool shape_jacobian(const ring_pack &s, const std::vector<vec2> &u, std::array<real, 6> &vals,
                           Eigen::MatrixXd &G) {
  const int m = static_cast<int>(s.xr.size());
  if (m < 3 || static_cast<int>(s.Yr.size()) != m || static_cast<int>(u.size()) != m)
    return false;
  const vec3 nv = loxodrome_detail::frame_N(s.Yv);
  std::vector<vec3> nr(static_cast<size_t>(m));
  for (int j = 0; j < m; ++j)
    nr[static_cast<size_t>(j)] = loxodrome_detail::frame_N(s.Yr[static_cast<size_t>(j)]);
  if (!ring_shape(s.xv, s.xr, nv, nr, u, vals))
    return false;
  const int npos = 3 * (1 + m);
  const int n = pack_n(m);
  G.setZero(6, n);
  const std::vector<vec3> zxr(static_cast<size_t>(m), vec3::Zero());
  const vec3 z3 = vec3::Zero();
  auto put = [&](int col, const vec3 &dxv, const std::vector<vec3> &dxr, const vec3 &dnv, const std::vector<vec3> &dnr) {
    std::array<real, 6> d{};
    if (!ring_dir(s.xv, s.xr, nv, nr, u, dxv, dxr, dnv, dnr, d))
      return;
    for (int i = 0; i < 6; ++i)
      G(i, col) = d[static_cast<size_t>(i)];
  };
  for (int a = 0; a < 3; ++a) {
    vec3 dxv = vec3::Zero();
    dxv[a] = 1;
    put(a, dxv, zxr, z3, zxr);
  }
  for (int j = 0; j < m; ++j) {
    for (int a = 0; a < 3; ++a) {
      std::vector<vec3> dxr = zxr;
      dxr[static_cast<size_t>(j)][a] = 1;
      put(3 + 3 * j + a, z3, dxr, z3, zxr);
    }
  }
  const Eigen::Matrix<real, 3, 4> dNv = dN_dY(s.Yv);
  for (int c = 0; c < 4; ++c)
    put(npos + c, z3, zxr, dNv.col(c), zxr);
  for (int j = 0; j < m; ++j) {
    const Eigen::Matrix<real, 3, 4> dN = dN_dY(s.Yr[static_cast<size_t>(j)]);
    for (int c = 0; c < 4; ++c) {
      std::vector<vec3> dnr = zxr;
      dnr[static_cast<size_t>(j)] = dN.col(c);
      put(npos + 4 + 4 * j + c, z3, zxr, z3, dnr);
    }
  }
  return true;
}

inline Eigen::VectorXd pack_ring(const ring_pack &s) {
  const int m = static_cast<int>(s.xr.size());
  Eigen::VectorXd z(pack_n(m));
  z.segment<3>(0) = s.xv;
  for (int j = 0; j < m; ++j)
    z.segment<3>(3 + 3 * j) = s.xr[static_cast<size_t>(j)];
  const int npos = 3 * (1 + m);
  z.segment<4>(npos) = s.Yv;
  for (int j = 0; j < m; ++j)
    z.segment<4>(npos + 4 + 4 * j) = s.Yr[static_cast<size_t>(j)];
  return z;
}

inline ring_pack unpack_ring(const Eigen::VectorXd &z, int m) {
  ring_pack s;
  const int npos = 3 * (1 + m);
  s.xv = z.segment<3>(0);
  s.xr.resize(static_cast<size_t>(m));
  s.Yr.resize(static_cast<size_t>(m));
  for (int j = 0; j < m; ++j)
    s.xr[static_cast<size_t>(j)] = z.segment<3>(3 + 3 * j);
  s.Yv = z.segment<4>(npos);
  for (int j = 0; j < m; ++j)
    s.Yr[static_cast<size_t>(j)] = z.segment<4>(npos + 4 + 4 * j);
  return s;
}

/// Closest ring on `hard` rows of (H, zr, zi, c00, c11, c01) equal to `target`.
/// `w_S > 0` adds the soft metric penalty and does not add a constraint.
inline bool project_ring(ring_pack &s, const std::vector<vec2> &u, const std::vector<int> &hard,
                         const Eigen::VectorXd &target, real w_S, real A0, int iters = 12) {
  const int m = static_cast<int>(s.xr.size());
  const int n = pack_n(m);
  const int npos = 3 * (1 + m);
  const int n_hard = static_cast<int>(hard.size());
  const Eigen::VectorXd z0 = pack_ring(s);
  Eigen::VectorXd z = z0;
  Eigen::VectorXd mass = Eigen::VectorXd::Ones(n);
  mass.segment(npos, 4 * (1 + m)).setConstant(4);
  const real sS = std::sqrt(std::max(w_S * std::max(A0, real(0)), real(0)));

  auto constraints = [&](const Eigen::VectorXd &zcur, Eigen::VectorXd &C, Eigen::MatrixXd &Gs, Eigen::VectorXd &rS,
                         Eigen::MatrixXd &Js, bool &soft) -> bool {
    ring_pack cur = unpack_ring(zcur, m);
    std::array<real, 6> vals{};
    Eigen::MatrixXd G;
    if (!shape_jacobian(cur, u, vals, G))
      return false;
    C.resize(n_hard);
    Gs.resize(n_hard, n);
    for (int i = 0; i < n_hard; ++i) {
      C[i] = vals[static_cast<size_t>(hard[static_cast<size_t>(i)])] - target[i];
      Gs.row(i) = G.row(hard[static_cast<size_t>(i)]);
    }
    for (int f = 0; f < 1 + m; ++f) {
      const int slot = f == 0 ? npos : npos + 4 + 4 * (f - 1);
      const vec4 Ycur = zcur.segment<4>(slot);
      const vec4 Ystart = z0.segment<4>(slot);
      const int row0 = static_cast<int>(C.size());
      C.conservativeResize(row0 + 2);
      Gs.conservativeResize(row0 + 2, n);
      C[row0] = Ycur.squaredNorm() - real(1);
      Gs.row(row0).setZero();
      Gs.block(row0, slot, 1, 4) = (real(2) * Ycur).transpose();
      const vec4 gax = gauge_axis(Ystart);
      C[row0 + 1] = gax.dot(Ycur - Ystart);
      Gs.row(row0 + 1).setZero();
      Gs.block(row0 + 1, slot, 1, 4) = gax.transpose();
    }
    soft = sS > real(0);
    if (soft) {
      rS.resize(3);
      rS[0] = sS * (vals[3] - real(1));
      rS[1] = sS * (vals[4] - real(1));
      rS[2] = sS * std::sqrt(real(2)) * vals[5];
      Js.resize(3, n);
      Js.row(0) = sS * G.row(3);
      Js.row(1) = sS * G.row(4);
      Js.row(2) = sS * std::sqrt(real(2)) * G.row(5);
    }
    return true;
  };

  for (int it = 0; it < iters; ++it) {
    Eigen::VectorXd C, rS;
    Eigen::MatrixXd Gs, Js;
    bool soft = false;
    if (!constraints(z, C, Gs, rS, Js, soft))
      break;
    const int ncon = static_cast<int>(C.size());
    Eigen::MatrixXd H = mass.asDiagonal();
    Eigen::VectorXd grad = mass.cwiseProduct(z - z0);
    if (soft) {
      H += Js.transpose() * Js;
      grad += Js.transpose() * rS;
    }
    Eigen::MatrixXd K(n + ncon, n + ncon);
    K.setZero();
    K.topLeftCorner(n, n) = H;
    K.topRightCorner(n, ncon) = Gs.transpose();
    K.bottomLeftCorner(ncon, n) = Gs;
    Eigen::VectorXd rhs(n + ncon);
    rhs.head(n) = -grad;
    rhs.tail(ncon) = -C;
    const Eigen::VectorXd sol = K.fullPivLu().solve(rhs);
    if (!sol.allFinite())
      break;
    Eigen::VectorXd step = sol.head(n);
    real alpha = 1;
    const real step_n = step.norm();
    if (step_n > real(1))
      alpha = real(1) / step_n;
    bool moved = false;
    for (int ls = 0; ls < 8; ++ls) {
      const Eigen::VectorXd trial = z + alpha * step;
      bool ok = trial.allFinite();
      const int npos_ = npos;
      if (ok && trial.segment<4>(npos_).norm() >= real(4))
        ok = false;
      for (int j = 0; ok && j < m; ++j)
        if (trial.segment<4>(npos_ + 4 + 4 * j).norm() >= real(4))
          ok = false;
      if (ok) {
        z = trial;
        moved = true;
        break;
      }
      alpha *= real(0.5);
    }
    if (!moved)
      break;
    if (C.head(n_hard).norm() < real(1e-10) && step.norm() < real(1e-10))
      break;
  }

  Eigen::VectorXd C, rS;
  Eigen::MatrixXd Gs, Js;
  bool soft = false;
  if (!constraints(z, C, Gs, rS, Js, soft) || C.head(n_hard).norm() > real(1e-6))
    return false;
  s = unpack_ring(z, m);
  return true;
}

} // namespace shape_proj

/// One ring, one projection. `hard` selects rows of the shape operator.
class shape_ring_projection : public block_constraint {
public:
  DEFINE_CREATE_FUNC(shape_ring_projection)

  shape_ring_projection(const std::vector<index_t> &ids, const std::vector<vec2> &u, const Eigen::VectorXd &target,
                        const std::vector<int> &hard, const Eigen::MatrixXd &G, real w_S, real A0, real w,
                        std::vector<sim_block::ptr> blocks, const std::string &row_name)
      : block_constraint(ids, w, std::move(blocks)), _u(u), _target(target), _hard(hard), _G(G), _w_S(w_S), _A0(A0),
        _name(row_name) {}

  std::string name() override { return _name; }
  bool gauss_newton() const override { return false; }

  void project(const vecX &q, vecX &p) override {
    shape_proj::ring_pack s = read(q);
    const shape_proj::ring_pack s0 = s;
    shape_proj::project_ring(s, _u, _hard, _target, _w_S, _A0);
    const Eigen::VectorXd z = shape_proj::pack_ring(s);
    const Eigen::VectorXd pz = _w * (_G * z);
    for (int r = 0; r < pz.size(); ++r)
      p[_id0 + r] = pz[r];
    (void)s0;
  }

  void fill_A(index_t &id0, std::vector<trip> &triplets) override {
    _id0 = id0;
    const int m = static_cast<int>(_ids.size()) - 1;
    const int n = shape_proj::pack_n(m);
    std::vector<index_t> cols(static_cast<size_t>(n));
    const index_t c0 = _blocks[0]->get_offset_idx(_ids[0]);
    const index_t y0 = _blocks[1]->get_offset_idx(_ids[0]);
    for (int a = 0; a < 3; ++a)
      cols[static_cast<size_t>(a)] = c0 + a;
    for (int j = 0; j < m; ++j) {
      const index_t cj = _blocks[0]->get_offset_idx(_ids[static_cast<size_t>(1 + j)]);
      for (int a = 0; a < 3; ++a)
        cols[static_cast<size_t>(3 + 3 * j + a)] = cj + a;
    }
    const int npos = 3 * (1 + m);
    for (int a = 0; a < 4; ++a)
      cols[static_cast<size_t>(npos + a)] = y0 + a;
    for (int j = 0; j < m; ++j) {
      const index_t yj = _blocks[1]->get_offset_idx(_ids[static_cast<size_t>(1 + j)]);
      for (int a = 0; a < 4; ++a)
        cols[static_cast<size_t>(npos + 4 + 4 * j + a)] = yj + a;
    }
    const int nr = static_cast<int>(_G.rows());
    for (int r = 0; r < nr; ++r)
      for (int c = 0; c < n; ++c)
        if (_G(r, c) != real(0))
          triplets.push_back(trip(_id0 + r, cols[static_cast<size_t>(c)], _w * _G(r, c)));
    id0 += nr;
  }

  real residual_sq(const vecX &q) override {
    shape_proj::ring_pack s = read(q);
    std::array<real, 6> vals{};
    Eigen::MatrixXd G;
    if (!shape_proj::shape_jacobian(s, _u, vals, G))
      return 0;
    real e = 0;
    for (size_t i = 0; i < _hard.size(); ++i) {
      const real d = vals[static_cast<size_t>(_hard[i])] - _target[static_cast<Eigen::Index>(i)];
      e += d * d;
    }
    return _w * e;
  }

private:
  shape_proj::ring_pack read(const vecX &q) const {
    shape_proj::ring_pack s;
    const sim_block &P = *_blocks[0];
    const sim_block &Yb = *_blocks[1];
    s.xv = P.get_vec3(_ids[0], q);
    s.Yv = get_elem<vec4>(_ids[0], q, Yb._offset);
    const int m = static_cast<int>(_ids.size()) - 1;
    s.xr.resize(static_cast<size_t>(m));
    s.Yr.resize(static_cast<size_t>(m));
    for (int j = 0; j < m; ++j) {
      const index_t id = _ids[static_cast<size_t>(1 + j)];
      s.xr[static_cast<size_t>(j)] = P.get_vec3(id, q);
      s.Yr[static_cast<size_t>(j)] = get_elem<vec4>(id, q, Yb._offset);
    }
    return s;
  }

  std::vector<vec2> _u;
  Eigen::VectorXd _target;
  std::vector<int> _hard;
  Eigen::MatrixXd _G;
  real _w_S = 0;
  real _A0 = 0;
  std::string _name;
};

/// One CMC row per closed ring, target `H_star` on the ring-operator H.
inline std::vector<block_constraint::ptr> make_cmc_projection(const kusama::stencil_table &table,
                                                             const std::vector<vec3> &x, const std::vector<vec4> &Y,
                                                             real H_star, real w, std::vector<sim_block::ptr> blocks) {
  std::vector<block_constraint::ptr> out;
  if (x.empty() || Y.size() != x.size() || !(w > real(0)))
    return out;
  std::vector<vec3> N(x.size());
  for (size_t i = 0; i < x.size(); ++i)
    N[i] = loxodrome_detail::frame_N(Y[i]);
  const std::vector<ring_ref> rings = build_rings(table, x, N, 0);
  const std::vector<int> hard{0};
  for (const ring_ref &rg : rings) {
    shape_proj::ring_pack s;
    s.xv = x[static_cast<size_t>(rg.v)];
    s.Yv = Y[static_cast<size_t>(rg.v)];
    for (int j : rg.idx) {
      s.xr.push_back(x[static_cast<size_t>(j)]);
      s.Yr.push_back(Y[static_cast<size_t>(j)]);
    }
    std::array<real, 6> vals{};
    Eigen::MatrixXd Gfull;
    if (!shape_proj::shape_jacobian(s, rg.u, vals, Gfull))
      continue;
    Eigen::MatrixXd G = Gfull.row(0);
    Eigen::VectorXd target(1);
    target[0] = H_star;
    std::vector<index_t> ids{static_cast<index_t>(rg.v)};
    for (int j : rg.idx)
      ids.push_back(static_cast<index_t>(j));
    const real scale = w * std::sqrt(std::max(rg.A0, real(1e-12)));
    out.push_back(shape_ring_projection::create(ids, rg.u, target, hard, G, 0, rg.A0, scale, blocks, "cmc_projection"));
  }
  return out;
}

/// One Armon row per closed ring. Targets come from the reference `(x0, N0)`.
/// The gradient is baked on the live `(x, Y)`. `w_S` is the soft metric weight.
inline std::vector<block_constraint::ptr>
make_armon_projection(const kusama::stencil_table &table, const std::vector<vec3> &x0, const std::vector<vec3> &N0,
                      const std::vector<vec3> &x, const std::vector<vec4> &Y, real k0, real angle, real w, real w_S,
                      std::vector<sim_block::ptr> blocks) {
  std::vector<block_constraint::ptr> out;
  if (x.empty() || Y.size() != x.size() || !(w > real(0)))
    return out;
  const std::vector<ring_ref> rings = build_rings(table, x0, N0, angle);
  const std::vector<int> hard{0, 1, 2};
  for (const ring_ref &rg : rings) {
    if (static_cast<size_t>(rg.v) >= x.size())
      continue;
    shape_proj::ring_pack s;
    s.xv = x[static_cast<size_t>(rg.v)];
    s.Yv = Y[static_cast<size_t>(rg.v)];
    bool ok = true;
    for (int j : rg.idx) {
      if (static_cast<size_t>(j) >= x.size())
        ok = false;
      s.xr.push_back(x[static_cast<size_t>(j)]);
      s.Yr.push_back(Y[static_cast<size_t>(j)]);
    }
    if (!ok)
      continue;
    std::array<real, 6> vals{};
    Eigen::MatrixXd Gfull;
    if (!shape_proj::shape_jacobian(s, rg.u, vals, Gfull))
      continue;
    const auto zt = z_target(std::complex<real>(rg.zr0, rg.zi0), k0, rg.axis);
    Eigen::VectorXd target(3);
    target << rg.H0, zt.real(), zt.imag();
    Eigen::MatrixXd G = Gfull.topRows(3);
    std::vector<index_t> ids{static_cast<index_t>(rg.v)};
    for (int j : rg.idx)
      ids.push_back(static_cast<index_t>(j));
    const real scale = w * std::sqrt(std::max(rg.A0, real(1e-12)));
    out.push_back(
        shape_ring_projection::create(ids, rg.u, target, hard, G, w_S, rg.A0, scale, blocks, "armon_projection"));
  }
  return out;
}

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
