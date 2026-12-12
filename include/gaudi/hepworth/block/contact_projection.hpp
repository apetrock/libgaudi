#ifndef GAUDI_HEPWORTH_BLOCK_CONTACT_PROJECTION_HPP
#define GAUDI_HEPWORTH_BLOCK_CONTACT_PROJECTION_HPP

/// Store-free contact rows as projections (MATH.md section 21).
///
/// The demo's contact net has no edge store, so the live residuals are the
/// directed tangency `T`, `|Y| - 1`, and the twist gauge. `T` is not one
/// hyperboloid: under unit normals the two directions of an edge are
/// independent (`T_ij - T_ji = (ni + nj) . d / |d|`). Each edge is its own
/// constraint so the dual lift stays the small dense one.
///
/// `contact_edge_tangency` projects `(xi, xj, Yi, Yj)` onto both tangency
/// levels, with `|Y| = 1` and the incoming twist held inside the local step
/// so the Newton cannot slide along the kernel of `n(Y)`. The global rows are
/// the two tangency gradients frozen at the bake, and `p = G z*`.
/// `frame_unit_gauge` is the closed-form projection onto `|Y| = 1` and
/// `(conj(Y0) Y)_z = 0`. Rodrigues rows are the store mode and are not here.

#include "gaudi/hepworth/block/contact_net_gn.hpp"
#include "gaudi/kusama/contact_net.hpp"

#include <Eigen/Dense>

#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

namespace contact_proj {

inline real tangency(const vec3 &d, const vec3 &ni, const vec3 &nj) {
  const vec3 nsum = ni + nj;
  const real nn = nsum.norm();
  const real leng = d.norm();
  if (!(nn > real(1e-14)) || !(leng > real(1e-14)))
    return real(0);
  const vec3 nb = nsum / nn;
  const vec3 dt = d - nb * d.dot(nb);
  const real L2 = dt.squaredNorm();
  if (!(L2 > real(1e-18)))
    return real(0);
  const real k = -(nj - ni).dot(dt) / L2;
  return ni.dot(d) / leng - real(0.5) * k * leng;
}

/// ∂T/∂(d, ni, nj). The same reduction as `contact_net_gn::free_tangency_dir`,
/// checked against sympy's Jacobian in `contact_projection.py`.
inline void tangency_grad(const vec3 &d, const vec3 &ni, const vec3 &nj, vec3 &gd, vec3 &gni, vec3 &gnj) {
  gd.setZero();
  gni.setZero();
  gnj.setZero();
  const vec3 nsum = ni + nj;
  const real nn = nsum.norm();
  const real leng = d.norm();
  if (!(nn > real(1e-14)) || !(leng > real(1e-14)))
    return;
  const vec3 uh = d / leng;
  const vec3 nb = nsum / nn;
  const real sproj = d.dot(nb);
  const vec3 dt = d - sproj * nb;
  const real L = dt.norm();
  if (!(L > real(1e-14)))
    return;
  const vec3 t = dt / L;
  const vec3 dn = nj - ni;
  const real k = -dn.dot(t) / L;
  auto dir_at = [&](const vec3 &dd, const vec3 &dni, const vec3 &dnj) {
    const real dlen = uh.dot(dd);
    const vec3 duh = (dd - uh * dlen) / leng;
    const vec3 dnsum = dni + dnj;
    const vec3 dnb = (dnsum - nb * nb.dot(dnsum)) / nn;
    const real dsproj = dd.dot(nb) + d.dot(dnb);
    const vec3 ddt = dd - dsproj * nb - sproj * dnb;
    const real dL = t.dot(ddt);
    const vec3 dtt = (ddt - t * dL) / L;
    const vec3 ddn = dnj - dni;
    const real dk = -(ddn.dot(t) + dn.dot(dtt)) / L - k * dL / L;
    return dni.dot(uh) + ni.dot(duh) - real(0.5) * (dk * leng + k * dlen);
  };
  for (int c = 0; c < 3; ++c) {
    vec3 e = vec3::Zero();
    e[c] = 1;
    gd[c] = dir_at(e, vec3::Zero(), vec3::Zero());
    gni[c] = dir_at(vec3::Zero(), e, vec3::Zero());
    gnj[c] = dir_at(vec3::Zero(), vec3::Zero(), e);
  }
}

inline vec4 gauge_axis(const vec4 &Y0) { return vec4(-Y0[3], Y0[2], -Y0[1], Y0[0]); }

inline vec4 project_unit_gauge(const vec4 &Y, const vec4 &Y0) {
  const vec4 g = gauge_axis(Y0);
  const real gg = g.squaredNorm();
  vec4 u = Y;
  if (gg > real(1e-18))
    u -= g * (g.dot(Y) / gg);
  const real n = u.norm();
  if (n > real(1e-14))
    return u / n;
  int axis = 0;
  real best = std::abs(g[0]);
  for (int c = 1; c < 4; ++c)
    if (std::abs(g[c]) < best) {
      best = std::abs(g[c]);
      axis = c;
    }
  vec4 e = vec4::Zero();
  e[axis] = 1;
  u = e - g * (g[axis] / std::max(gg, real(1e-18)));
  return u / u.norm();
}

using Stencil = Eigen::Matrix<real, 14, 1>;

/// Both tangency misses and their 2 x 14 gradient on `(xi, xj, Yi, Yj)`.
inline void tangency_rows(const Stencil &z, real ci, real cj, Eigen::Matrix<real, 2, 1> &C,
                          Eigen::Matrix<real, 2, 14> &G) {
  const vec3 a = z.segment<3>(0);
  const vec3 b = z.segment<3>(3);
  const vec4 Ya = z.segment<4>(6);
  const vec4 Yb = z.segment<4>(10);
  Eigen::Matrix<real, 3, 4> dna, dnb;
  const vec3 na = frame_normal(Ya, &dna);
  const vec3 nb = frame_normal(Yb, &dnb);
  const vec3 d = b - a;
  vec3 gd, gni, gnj, hd, hni, hnj;
  tangency_grad(d, na, nb, gd, gni, gnj);
  tangency_grad(-d, nb, na, hd, hnj, hni);
  C[0] = tangency(d, na, nb) - ci;
  C[1] = tangency(-d, nb, na) - cj;
  G.setZero();
  G.block<1, 3>(0, 0) = -gd.transpose();
  G.block<1, 3>(0, 3) = gd.transpose();
  G.block<1, 4>(0, 6) = gni.transpose() * dna;
  G.block<1, 4>(0, 10) = gnj.transpose() * dnb;
  G.block<1, 3>(1, 0) = hd.transpose();
  G.block<1, 3>(1, 3) = -hd.transpose();
  G.block<1, 4>(1, 6) = hni.transpose() * dna;
  G.block<1, 4>(1, 10) = hnj.transpose() * dnb;
}

/// Closest stencil on both tangency levels. Unit length and the incoming
/// twist are constraints of the local step only. Returns false when the
/// Newton does not land, and then `z` is unchanged.
inline bool land_edge(Stencil &z, real ci, real cj) {
  const Stencil z0 = z;
  constexpr int ncon = 6;
  for (int it = 0; it < 12; ++it) {
    Eigen::Matrix<real, 2, 1> Ct;
    Eigen::Matrix<real, 2, 14> Gt;
    tangency_rows(z, ci, cj, Ct, Gt);
    Eigen::Matrix<real, ncon, 1> C;
    Eigen::Matrix<real, ncon, 14> G;
    C.template head<2>() = Ct;
    G.template topRows<2>() = Gt;
    int row = 2;
    for (int slot : {6, 10}) {
      const vec4 Ycur = z.segment<4>(slot);
      const vec4 Ystart = z0.segment<4>(slot);
      C[row] = Ycur.squaredNorm() - real(1);
      G.row(row).setZero();
      G.block<1, 4>(row, slot) = real(2) * Ycur.transpose();
      ++row;
      const vec4 gax = gauge_axis(Ystart);
      C[row] = gax.dot(Ycur) - gax.dot(Ystart);
      G.row(row).setZero();
      G.block<1, 4>(row, slot) = gax.transpose();
      ++row;
    }
    if (C.norm() < real(1e-10))
      return true;
    Eigen::Matrix<real, 20, 20> K = Eigen::Matrix<real, 20, 20>::Zero();
    K.topLeftCorner<14, 14>().setIdentity();
    K.topRightCorner<14, ncon>() = G.transpose();
    K.bottomLeftCorner<ncon, 14>() = G;
    Eigen::Matrix<real, 20, 1> rhs = Eigen::Matrix<real, 20, 1>::Zero();
    rhs.head<14>() = z0 - z;
    rhs.tail<ncon>() = -C;
    const Eigen::FullPivLU<Eigen::Matrix<real, 20, 20>> lu(K);
    if (lu.rank() < 20)
      break;
    const Stencil step = lu.solve(rhs).head<14>();
    real alpha = step.norm() > real(1) ? real(1) / step.norm() : real(1);
    bool moved = false;
    const real d0 = (z0.segment<3>(3) - z0.segment<3>(0)).norm();
    for (int ls = 0; ls < 12; ++ls) {
      const Stencil trial = z + alpha * step;
      const real len = (trial.segment<3>(3) - trial.segment<3>(0)).norm();
      const real nYa = trial.segment<4>(6).norm();
      const real nYb = trial.segment<4>(10).norm();
      const bool near = nYa < real(4) && nYb < real(4) && len < real(10) * std::max(d0, real(1e-6));
      if (trial.allFinite() && near && len > real(1e-8) && nYa > real(1e-8) && nYb > real(1e-8)) {
        z = trial;
        moved = true;
        break;
      }
      alpha *= real(0.5);
    }
    if (!moved || (alpha * step).norm() < real(1e-14))
      break;
  }
  Eigen::Matrix<real, 2, 1> C;
  Eigen::Matrix<real, 2, 14> G;
  tangency_rows(z, ci, cj, C, G);
  const real unit = std::abs(z.segment<4>(6).squaredNorm() - real(1)) + std::abs(z.segment<4>(10).squaredNorm() - real(1));
  const real gauge = std::abs(gauge_axis(z0.segment<4>(6)).dot(z.segment<4>(6) - z0.segment<4>(6))) +
                     std::abs(gauge_axis(z0.segment<4>(10)).dot(z.segment<4>(10) - z0.segment<4>(10)));
  if (!C.allFinite() || C.norm() > real(1e-6) || unit > real(1e-6) || gauge > real(1e-6)) {
    z = z0;
    return false;
  }
  return true;
}

} // namespace contact_proj

class contact_edge_tangency : public block_constraint {
public:
  DEFINE_CREATE_FUNC(contact_edge_tangency)

  contact_edge_tangency(const std::vector<index_t> &ids, const vec3 &xi, const vec3 &xj, const vec4 &Yi,
                        const vec4 &Yj, real w, std::vector<sim_block::ptr> blocks)
      : block_constraint(ids, w, std::move(blocks)) {
    contact_proj::Stencil z;
    z << xi, xj, Yi, Yj;
    const vec3 ni = frame_normal(Yi, nullptr);
    const vec3 nj = frame_normal(Yj, nullptr);
    const vec3 d = xj - xi;
    _ci = contact_proj::tangency(d, ni, nj);
    _cj = contact_proj::tangency(-d, nj, ni);
    Eigen::Matrix<real, 2, 1> C;
    contact_proj::tangency_rows(z, _ci, _cj, C, _G);
  }

  std::string name() override { return "contact_edge_tangency"; }
  bool gauss_newton() const override { return false; }

  void project(const vecX &q, vecX &p) override {
    contact_proj::Stencil z;
    z << _blocks[0]->get_vec3(_ids[0], q), _blocks[0]->get_vec3(_ids[1], q), frame_at(0, q), frame_at(1, q);
    contact_proj::land_edge(z, _ci, _cj);
    const Eigen::Matrix<real, 2, 1> pr = _w * _G * z;
    // p is the solver's vector for every row. Do not resize it.
    p[_id0] = pr[0];
    p[_id0 + 1] = pr[1];
  }

  void fill_A(index_t &id0, std::vector<trip> &triplets) override {
    _id0 = id0;
    const index_t c0 = _blocks[0]->get_offset_idx(_ids[0]);
    const index_t c1 = _blocks[0]->get_offset_idx(_ids[1]);
    const index_t y0 = _blocks[1]->get_offset_idx(_ids[0]);
    const index_t y1 = _blocks[1]->get_offset_idx(_ids[1]);
    index_t cols[14];
    for (int a = 0; a < 3; ++a) {
      cols[a] = c0 + a;
      cols[3 + a] = c1 + a;
    }
    for (int a = 0; a < 4; ++a) {
      cols[6 + a] = y0 + a;
      cols[10 + a] = y1 + a;
    }
    for (int r = 0; r < 2; ++r)
      for (int c = 0; c < 14; ++c)
        if (_G(r, c) != real(0))
          triplets.push_back(trip(_id0 + r, cols[c], _w * _G(r, c)));
    id0 += 2;
  }

  real residual_sq(const vecX &q) override {
    contact_proj::Stencil z;
    z << _blocks[0]->get_vec3(_ids[0], q), _blocks[0]->get_vec3(_ids[1], q), frame_at(0, q), frame_at(1, q);
    Eigen::Matrix<real, 2, 1> C;
    Eigen::Matrix<real, 2, 14> G;
    contact_proj::tangency_rows(z, _ci, _cj, C, G);
    return _w * C.squaredNorm();
  }

private:
  vec4 frame_at(int end, const vecX &q) const {
    return get_elem<vec4>(_ids[static_cast<size_t>(end)], q, _blocks[1]->_offset);
  }

  real _ci = 0, _cj = 0;
  Eigen::Matrix<real, 2, 14> _G = Eigen::Matrix<real, 2, 14>::Zero();
};

class frame_unit_gauge : public block_constraint {
public:
  DEFINE_CREATE_FUNC(frame_unit_gauge)

  frame_unit_gauge(const std::vector<index_t> &ids, const vec4 &Y0, real w, std::vector<sim_block::ptr> blocks)
      : block_constraint(ids, w, std::move(blocks)), _Y0(Y0) {}

  std::string name() override { return "frame_unit_gauge"; }
  bool gauss_newton() const override { return false; }

  void project(const vecX &q, vecX &p) override {
    const vec4 Y = get_elem<vec4>(_ids[0], q, _blocks[1]->_offset);
    const vec4 Yu = contact_proj::project_unit_gauge(Y, _Y0);
    for (int a = 0; a < 4; ++a)
      p[_id0 + a] = _w * Yu[a];
  }

  void fill_A(index_t &id0, std::vector<trip> &triplets) override {
    _id0 = id0;
    const index_t y0 = _blocks[1]->get_offset_idx(_ids[0]);
    for (int a = 0; a < 4; ++a)
      triplets.push_back(trip(_id0 + a, y0 + a, _w));
    id0 += 4;
  }

  real residual_sq(const vecX &q) override {
    const vec4 Y = get_elem<vec4>(_ids[0], q, _blocks[1]->_offset);
    const real n = Y.norm();
    const real g = contact_proj::gauge_axis(_Y0).dot(Y);
    const real e = (n - real(1)) * (n - real(1)) + g * g;
    return _w * e;
  }

private:
  vec4 _Y0 = vec4(1, 0, 0, 0);
};

/// One tangency constraint per edge and one frame constraint per vertex.
/// `w` is the demo's `w_coupling`; each row is scaled by `k_contact_gn A_e/|e|`
/// the way `contact_net_gn` scales its Gauss-Newton rows.
inline std::vector<block_constraint::ptr> make_contact_projection(const kusama::stencil_table *table,
                                                                  const std::vector<vec3> &x, const std::vector<vec4> &Y,
                                                                  real w, std::vector<sim_block::ptr> blocks) {
  std::vector<block_constraint::ptr> out;
  if (!table || x.empty() || Y.size() != x.size())
    return out;
  const auto tp = kusama::contact_net::build_topology(*table);
  const size_t nE = tp.edges.size();
  std::vector<real> area(nE, 0);
  for (int f = 0; f < table->n_faces; ++f) {
    const auto &id = table->ids[static_cast<size_t>(f)];
    const real a = real(0.5) * (x[static_cast<size_t>(id[1])] - x[static_cast<size_t>(id[0])])
                                   .cross(x[static_cast<size_t>(id[2])] - x[static_cast<size_t>(id[0])])
                                   .norm();
    for (int i = 0; i < 3; ++i) {
      const int e = table->face_edges[static_cast<size_t>(f)][static_cast<size_t>(i)];
      if (e >= 0)
        area[static_cast<size_t>(e)] += a / real(3);
    }
  }
  real mean = 0;
  int nmean = 0;
  for (size_t e = 0; e < nE; ++e) {
    const int i = tp.edges[e][0], j = tp.edges[e][1];
    if (i < 0 || j < 0)
      continue;
    const real len = (x[static_cast<size_t>(j)] - x[static_cast<size_t>(i)]).norm();
    const real s = len > real(0) ? k_contact_gn * area[e] / len : real(0);
    if (!(s > real(0)))
      continue;
    mean += s;
    ++nmean;
    const std::vector<index_t> ids{static_cast<index_t>(i), static_cast<index_t>(j)};
    out.push_back(contact_edge_tangency::create(ids, x[static_cast<size_t>(i)], x[static_cast<size_t>(j)],
                                                Y[static_cast<size_t>(i)], Y[static_cast<size_t>(j)], w * s, blocks));
  }
  const real s_unit = nmean > 0 ? mean / static_cast<real>(nmean) : real(1);
  for (size_t v = 0; v < Y.size(); ++v) {
    const std::vector<index_t> id{static_cast<index_t>(v)};
    out.push_back(frame_unit_gauge::create(id, Y[v], w * s_unit, blocks));
  }
  return out;
}

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
