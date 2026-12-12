#ifndef __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_GRADTL_HPP__
#define __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_GRADTL_HPP__

/// Soft traceless Dirichlet (gradtl) on E3 frames (MATH.md 19.24).
/// Continuum: E_z = (1/2) ∫ |∇z|² dA, z = ½(s11−s22)+i s12 from
/// fit_vertex_tensor. Discrete per mesh edge i–j:
///   r = √(w Ā_ij) ℓ_hl (z_i − e^{2iφ} z_j),  φ = relative_turn (frozen in J).
/// Analytic GN Jacobian (no runtime FD): freeze spoke (t,b,L,nb); chain
/// d(T,B,N)/dY → dM, drhs → dS → dz (sympy/numpy CoV in quaternionic_gradtl.py).
/// Weight on quaternionic_config::w_gradtl. Probe: wgradtl=

#include "gaudi/hepworth/block/block_constraint.hpp"
#include "gaudi/hepworth/block/frame_rows.hpp"
#include "gaudi/hepworth/block/quat_util.hpp"
#include "gaudi/hepworth/block/quaternionic_loxodrome.hpp"
#include "gaudi/hepworth/block/shape_objectives.hpp"
#include "gaudi/kusama/contact_net.hpp"
#include "gaudi/kusama/stencil_table.hpp"

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <complex>
#include <string>
#include <utility>
#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

/// Gradtl geometry nest (energy weight on `w_gradtl`).
struct gradtl_target {
  stretch_winding winding{};
};

namespace gradtl_detail {

inline void dframe_dY(const vec4 &Y, Eigen::Matrix<real, 3, 4> &dT, Eigen::Matrix<real, 3, 4> &dB,
                      Eigen::Matrix<real, 3, 4> &dN) {
  const real n = Y.norm();
  const vec4 q = n > real(0) ? vec4(Y / n) : vec4(1, 0, 0, 0);
  Eigen::Matrix<real, 4, 4> P = Eigen::Matrix<real, 4, 4>::Identity();
  P -= q * q.transpose();
  P /= std::max(n, real(1e-300));
  const real w = q[0], x = q[1], y = q[2], z = q[3];
  Eigen::Matrix<real, 3, 4> dTdq, dBdq, dNdq;
  dTdq.col(0) << 0, 2 * z, -2 * y;
  dTdq.col(1) << 0, 2 * y, 2 * z;
  dTdq.col(2) << -4 * y, 2 * x, -2 * w;
  dTdq.col(3) << -4 * z, 2 * w, 2 * x;
  dBdq.col(0) << -2 * z, 0, 2 * x;
  dBdq.col(1) << 2 * y, -4 * x, 2 * w;
  dBdq.col(2) << 2 * x, 0, 2 * z;
  dBdq.col(3) << -2 * w, -4 * z, 2 * y;
  dNdq.col(0) << 2 * y, -2 * x, 0;
  dNdq.col(1) << 2 * z, -2 * w, -4 * x;
  dNdq.col(2) << 2 * w, 2 * z, -4 * y;
  dNdq.col(3) << 2 * x, 2 * y, 0;
  dT = dTdq * P;
  dB = dBdq * P;
  dN = dNdq * P;
}

struct SpokeG {
  vec3 t = vec3::Zero(), b = vec3::Zero();
  real L = 0;
  int j = -1; // spoke foot
};

inline void build_spokes(const kusama::contact_net::topology &tp, int v, const std::vector<vec3> &X,
                         const std::vector<frame_detail::frame3> &F, std::vector<SpokeG> &out) {
  namespace fd = frame_detail;
  out.clear();
  const size_t vi = static_cast<size_t>(v);
  for (int s = tp.spoke_begin[vi]; s < tp.spoke_begin[vi + 1]; ++s) {
    const int j = tp.spokes[static_cast<size_t>(s)][1];
    const size_t jj = static_cast<size_t>(j);
    const vec3 dx = X[jj] - X[vi];
    const vec3 nb = (F[vi].N + F[jj].N).normalized();
    const vec3 dxt = dx - nb * dx.dot(nb);
    const real L = dxt.norm();
    if (!(L > real(0)))
      continue;
    SpokeG g;
    g.t = dxt / L;
    g.b = nb.cross(g.t);
    g.L = L;
    g.j = j;
    out.push_back(g);
  }
}

inline void fit_frozen(const frame_detail::frame3 &Fv, const std::vector<SpokeG> &spokes,
                       const std::vector<frame_detail::frame3> &F, vec3 &S,
                       Eigen::Matrix<real, 3, 3> &M) {
  M = Eigen::Matrix<real, 3, 3>::Identity() * real(1e-12);
  vec3 rhs = vec3::Zero();
  for (const SpokeG &g : spokes) {
    const vec3 dn = F[static_cast<size_t>(g.j)].N - Fv.N;
    const real k = -dn.dot(g.t) / g.L, tau = -dn.dot(g.b) / g.L;
    real a = g.t.dot(Fv.T), c = g.t.dot(Fv.B);
    const real r = std::sqrt(a * a + c * c);
    if (!(r > real(0)))
      continue;
    a /= r;
    c /= r;
    const vec3 r1(a * a, 2 * a * c, c * c), r2(-a * c, a * a - c * c, a * c);
    M += r1 * r1.transpose() + r2 * r2.transpose();
    rhs += r1 * k + r2 * tau;
  }
  S = M.ldlt().solve(rhs);
}

/// ∂(s11, s12, s22)/∂Y (3×4). `self_mode`: Y is the fit vertex; else Y is foot `foot` only.
inline Eigen::Matrix<real, 3, 4> dS_dY(const frame_detail::frame3 &Fv, const vec3 &S,
                                       const Eigen::Matrix<real, 3, 3> &M,
                                       const std::vector<SpokeG> &spokes,
                                       const std::vector<frame_detail::frame3> &F,
                                       const Eigen::Matrix<real, 3, 4> &dT,
                                       const Eigen::Matrix<real, 3, 4> &dB,
                                       const Eigen::Matrix<real, 3, 4> &dN, bool self_mode,
                                       int foot = -1) {
  const Eigen::Matrix<real, 3, 3> Minv = M.inverse();
  Eigen::Matrix<real, 3, 4> dS = Eigen::Matrix<real, 3, 4>::Zero();
  for (const SpokeG &g : spokes) {
    if (!self_mode && g.j != foot)
      continue;
    const vec3 Nj = F[static_cast<size_t>(g.j)].N;
    const vec3 dn = Nj - Fv.N;
    const real k = -dn.dot(g.t) / g.L, tau = -dn.dot(g.b) / g.L;
    real a_raw = g.t.dot(Fv.T), c_raw = g.t.dot(Fv.B);
    const real rr = std::sqrt(a_raw * a_raw + c_raw * c_raw);
    if (!(rr > real(0)))
      continue;
    const real a = a_raw / rr, c = c_raw / rr;
    const vec3 r1(a * a, 2 * a * c, c * c), r2(-a * c, a * a - c * c, a * c);
    Eigen::Matrix<real, 3, 4> dr1 = Eigen::Matrix<real, 3, 4>::Zero();
    Eigen::Matrix<real, 3, 4> dr2 = Eigen::Matrix<real, 3, 4>::Zero();
    Eigen::Matrix<real, 1, 4> dk, dtau;
    if (self_mode) {
      Eigen::Matrix<real, 2, 4> dac_raw;
      dac_raw.row(0) = g.t.transpose() * dT;
      dac_raw.row(1) = g.t.transpose() * dB;
      Eigen::Matrix<real, 2, 2> P2 = Eigen::Matrix<real, 2, 2>::Identity();
      Eigen::Matrix<real, 2, 1> u;
      u << a, c;
      P2 -= u * u.transpose();
      P2 /= rr;
      const Eigen::Matrix<real, 2, 4> dac = P2 * dac_raw;
      const Eigen::Matrix<real, 1, 4> da = dac.row(0), dc = dac.row(1);
      dr1 = vec3(2 * a, 2 * c, 0) * da + vec3(0, 2 * a, 2 * c) * dc;
      dr2 = vec3(-c, 2 * a, c) * da + vec3(-a, -2 * c, a) * dc;
      dk = (g.t / g.L).transpose() * dN;
      dtau = (g.b / g.L).transpose() * dN;
    } else {
      dk = -(g.t / g.L).transpose() * dN;
      dtau = -(g.b / g.L).transpose() * dN;
    }
    Eigen::Matrix<real, 3, 4> drhs = dr1 * k + r1 * dk + dr2 * tau + r2 * dtau;
    const real r1S = r1.dot(S), r2S = r2.dot(S);
    Eigen::Matrix<real, 3, 4> dMS =
        dr1 * r1S + r1 * (dr1.transpose() * S).transpose() + dr2 * r2S + r2 * (dr2.transpose() * S).transpose();
    dS += Minv * (drhs - dMS);
  }
  return dS;
}

/// ∂z/∂Y (2×4), the deviator of `dS_dY`.
inline Eigen::Matrix<real, 2, 4> dz_dY(const frame_detail::frame3 &Fv, const vec3 &S,
                                       const Eigen::Matrix<real, 3, 3> &M,
                                       const std::vector<SpokeG> &spokes,
                                       const std::vector<frame_detail::frame3> &F,
                                       const Eigen::Matrix<real, 3, 4> &dT,
                                       const Eigen::Matrix<real, 3, 4> &dB,
                                       const Eigen::Matrix<real, 3, 4> &dN, bool self_mode,
                                       int foot = -1) {
  const Eigen::Matrix<real, 3, 4> dS = dS_dY(Fv, S, M, spokes, F, dT, dB, dN, self_mode, foot);
  Eigen::Matrix<real, 2, 4> dz;
  dz.row(0) = real(0.5) * (dS.row(0) - dS.row(2));
  dz.row(1) = dS.row(1);
  return dz;
}

/// One vertex fit, with the spoke geometry kept so a direction is one pass.
struct TensorMap {
  vec3 S = vec3::Zero();
  Eigen::Matrix<real, 3, 3> Minv = Eigen::Matrix<real, 3, 3>::Identity();
  frame_detail::frame3 Fv{};
  struct Sp {
    int j = -1;
    vec3 nb, t, b, dx, dn, r1, r2;
    real L = 0, nn = 1, k = 0, tau = 0, a = 0, c = 0, rr = 1;
  };
  std::vector<Sp> sp;
};

inline bool tensor_map(const kusama::contact_net::topology &tp, int v, const std::vector<vec3> &X,
                       const std::vector<frame_detail::frame3> &F, TensorMap &o) {
  namespace fd = frame_detail;
  const size_t vi = static_cast<size_t>(v);
  o.Fv = F[vi];
  o.sp.clear();
  Eigen::Matrix<real, 3, 3> M = Eigen::Matrix<real, 3, 3>::Identity() * real(1e-12);
  vec3 rhs = vec3::Zero();
  for (int s = tp.spoke_begin[vi]; s < tp.spoke_begin[vi + 1]; ++s) {
    const int j = tp.spokes[static_cast<size_t>(s)][1];
    const size_t jj = static_cast<size_t>(j);
    const vec3 dx = X[jj] - X[vi];
    const vec3 nsum = F[vi].N + F[jj].N;
    const real nn = nsum.norm();
    if (!(nn > real(0)))
      continue;
    const vec3 nb = nsum / nn;
    const vec3 dxt = dx - nb * dx.dot(nb);
    const real L = dxt.norm();
    if (!(L > real(0)))
      continue;
    const vec3 t = dxt / L;
    const vec3 b = nb.cross(t);
    const vec3 dn = F[jj].N - F[vi].N;
    const real k = -dn.dot(t) / L;
    const real tau = -dn.dot(b) / L;
    const real a_raw = t.dot(F[vi].T), c_raw = t.dot(F[vi].B);
    const real rr = std::sqrt(a_raw * a_raw + c_raw * c_raw);
    if (!(rr > real(0)))
      continue;
    const real a = a_raw / rr, c = c_raw / rr;
    TensorMap::Sp g;
    g.j = j;
    g.nb = nb;
    g.t = t;
    g.b = b;
    g.dx = dx;
    g.dn = dn;
    g.L = L;
    g.nn = nn;
    g.k = k;
    g.tau = tau;
    g.a = a;
    g.c = c;
    g.rr = rr;
    g.r1 = vec3(a * a, real(2) * a * c, c * c);
    g.r2 = vec3(-a * c, a * a - c * c, a * c);
    M += g.r1 * g.r1.transpose() + g.r2 * g.r2.transpose();
    rhs += g.r1 * k + g.r2 * tau;
    o.sp.push_back(g);
  }
  o.Minv = M.inverse();
  o.S = o.Minv * rhs;
  return !o.sp.empty() && o.S.allFinite();
}

/// ∂S in one direction. `foot < 0` moves the center (dX, dN, dT, dB);
/// otherwise that spoke foot (dX, dN only).
inline vec3 tensor_dir(const TensorMap &m, int foot, const vec3 &dX, const vec3 &dN, const vec3 &dT, const vec3 &dB) {
  vec3 dS = vec3::Zero();
  const bool self = foot < 0;
  for (const TensorMap::Sp &g : m.sp) {
    if (!self && g.j != foot)
      continue;
    const vec3 dnv = self ? dN : vec3::Zero();
    const vec3 dnj = self ? vec3::Zero() : dN;
    const vec3 ddx = self ? -dX : dX;
    const vec3 dnsum = dnv + dnj;
    const vec3 dnb = (dnsum - g.nb * g.nb.dot(dnsum)) / std::max(g.nn, real(1e-300));
    const real sproj = g.dx.dot(g.nb);
    const real dsproj = ddx.dot(g.nb) + g.dx.dot(dnb);
    const vec3 ddxt = ddx - dsproj * g.nb - sproj * dnb;
    const real dL = g.t.dot(ddxt);
    const vec3 dt = (ddxt - g.t * dL) / g.L;
    const vec3 db = dnb.cross(g.t) + g.nb.cross(dt);
    const vec3 ddn = dnj - dnv;
    const real dk = -(ddn.dot(g.t) + g.dn.dot(dt)) / g.L - g.k * dL / g.L;
    const real dtau = -(ddn.dot(g.b) + g.dn.dot(db)) / g.L - g.tau * dL / g.L;
    const vec3 dTc = self ? dT : vec3::Zero();
    const vec3 dBc = self ? dB : vec3::Zero();
    const real da_raw = dt.dot(m.Fv.T) + g.t.dot(dTc);
    const real dc_raw = dt.dot(m.Fv.B) + g.t.dot(dBc);
    const real along = g.a * da_raw + g.c * dc_raw;
    const real da = (da_raw - g.a * along) / g.rr;
    const real dc = (dc_raw - g.c * along) / g.rr;
    const vec3 dr1(real(2) * g.a * da, real(2) * (g.c * da + g.a * dc), real(2) * g.c * dc);
    const vec3 dr2(-g.c * da - g.a * dc, real(2) * g.a * da - real(2) * g.c * dc, g.c * da + g.a * dc);
    const vec3 drhs = dr1 * g.k + g.r1 * dk + dr2 * g.tau + g.r2 * dtau;
    const real r1S = g.r1.dot(m.S), r2S = g.r2.dot(m.S);
    const vec3 dMS = dr1 * r1S + g.r1 * dr1.dot(m.S) + dr2 * r2S + g.r2 * dr2.dot(m.S);
    dS += m.Minv * (drhs - dMS);
  }
  return dS;
}

/// ∂κ, ∂τ of `along` for a frozen world direction.
inline void along_dir(const vec3 &s, const frame_detail::frame3 &f, const vec3 &w, const vec3 &ds, const vec3 &dT,
                      const vec3 &dB, real &dk, real &dtau) {
  real a = w.dot(f.T), b = w.dot(f.B);
  const real r = std::sqrt(a * a + b * b);
  if (!(r > real(0))) {
    dk = dtau = 0;
    return;
  }
  const real an = a / r, bn = b / r;
  const real da_raw = w.dot(dT), db_raw = w.dot(dB);
  const real along = an * da_raw + bn * db_raw;
  const real da = (da_raw - an * along) / r;
  const real db = (db_raw - bn * along) / r;
  dk = real(2) * an * da * s[0] + an * an * ds[0] + real(2) * (da * bn + an * db) * s[1] +
       real(2) * an * bn * ds[1] + real(2) * bn * db * s[2] + bn * bn * ds[2];
  dtau = -(da * bn + an * db) * s[0] - an * bn * ds[0] + (real(2) * an * da - real(2) * bn * db) * s[1] +
         (an * an - bn * bn) * ds[1] + (da * bn + an * db) * s[2] + an * bn * ds[2];
}

} // namespace gradtl_detail

/// Soft traceless Dirichlet on positions + frames.
class gradtl_quat : public block_constraint {
public:
  DEFINE_CREATE_FUNC(gradtl_quat)

  gradtl_quat(const kusama::stencil_table *table, const std::vector<vec3> &x0, gradtl_target spec, real w,
              std::vector<sim_block::ptr> blocks)
      : block_constraint({}, w, std::move(blocks)), _table(table), _spec(spec) {
    _tp = kusama::contact_net::build_topology(*_table);
    const int n = _tp.n;
    const size_t nv = static_cast<size_t>(n);
    _A.assign(nv, 0);
    real len = 0;
    int nl = 0;
    for (const auto &tr : _tp.tris) {
      const vec3 &a = x0[static_cast<size_t>(tr[0])];
      const vec3 &b = x0[static_cast<size_t>(tr[1])];
      const vec3 &c = x0[static_cast<size_t>(tr[2])];
      const real At = real(0.5) * (b - a).cross(c - a).norm();
      if (!(At > real(0)))
        continue;
      for (int k = 0; k < 3; ++k)
        _A[static_cast<size_t>(tr[static_cast<size_t>(k)])] += At / real(3);
    }
    for (const auto &e : _tp.edges)
      if (e[0] >= 0) {
        len += (x0[static_cast<size_t>(e[1])] - x0[static_cast<size_t>(e[0])]).norm();
        ++nl;
      }
    _hl = nl > 0 ? len / real(nl) : real(1);
    _rest_initialized = true;
  }

  std::string name() override { return "gradtl_quat"; }

  bool gauss_newton() const override { return true; }

  void fill_J(const vecX &q, index_t &id0, std::vector<trip> &triplets) override {
    vecX r;
    linearize(q, r, &triplets, id0);
    id0 += static_cast<index_t>(r.size());
  }

  void add_gradient(const vecX &q, vecX &g) override {
    vecX r;
    std::vector<trip> jt;
    linearize(q, r, &jt, 0);
    for (const trip &t : jt)
      g[t.col()] += t.value() * r[t.row()];
  }

  real residual_sq(const vecX &q) override {
    vecX r;
    linearize(q, r, nullptr, 0);
    return r.squaredNorm();
  }

private:
  void linearize(const vecX &q, vecX &r, std::vector<trip> *jt, index_t id0) const {
    namespace fd = frame_detail;
    namespace gd = gradtl_detail;
    const int n = _tp.n;
    const size_t nv = static_cast<size_t>(n);
    size_t nE = 0;
    for (const auto &e : _tp.edges)
      if (e[0] >= 0)
        ++nE;
    r = vecX::Zero(static_cast<index_t>(2 * nE));
    if (!(_w > real(0)) || _blocks.size() < 2 || !_table)
      return;
    const sim_block &P = *_blocks[0];
    const sim_block &Yb = *_blocks[1];

    std::vector<vec3> X(nv);
    std::vector<fd::frame3> F(nv);
    std::vector<vec4> Y(nv);
    for (int v = 0; v < n; ++v) {
      const size_t vi = static_cast<size_t>(v);
      X[vi] = P.get_vec3(v, q);
      Y[vi] = get_elem<vec4>(v, q, Yb._offset);
      F[vi] = fd::frame_of(Y[vi]);
    }

    std::vector<std::vector<gd::SpokeG>> spokes(nv);
    std::vector<vec3> S(nv);
    std::vector<Eigen::Matrix<real, 3, 3>> M(nv);
    for (int v = 0; v < n; ++v) {
      const size_t vi = static_cast<size_t>(v);
      gd::build_spokes(_tp, v, X, F, spokes[vi]);
      gd::fit_frozen(F[vi], spokes[vi], F, S[vi], M[vi]);
    }

    auto col_Y = [&](int v, int c) -> index_t {
      return Yb.get_offset_idx(static_cast<index_t>(v)) + c;
    };

    size_t eidx = 0;
    for (const auto &e : _tp.edges) {
      if (e[0] < 0)
        continue;
      const int i = e[0], j = e[1];
      const size_t ii = static_cast<size_t>(i), jj = static_cast<size_t>(j);
      const real Aij = real(0.5) * (_A[ii] + _A[jj]);
      const real sv = std::sqrt(std::max(_w * Aij, real(0))) * _hl;
      const index_t row0 = static_cast<index_t>(2 * eidx);
      ++eidx;
      if (!(sv > real(0)))
        continue;
      const real phi = fd::relative_turn(F[ii], F[jj]);
      const std::complex<real> zi = fd::z_of(S[ii]), zj = fd::z_of(S[jj]);
      const std::complex<real> d = zi - zj * std::polar(real(1), real(2) * phi);
      r[row0] = sv * d.real();
      r[row0 + 1] = sv * d.imag();
      if (!jt)
        continue;

      Eigen::Matrix<real, 3, 4> dTi, dBi, dNi, dTj, dBj, dNj;
      gd::dframe_dY(Y[ii], dTi, dBi, dNi);
      gd::dframe_dY(Y[jj], dTj, dBj, dNj);
      const std::complex<real> rot = std::polar(real(1), real(2) * phi);
      Eigen::Matrix<real, 2, 2> R;
      R << rot.real(), -rot.imag(), rot.imag(), rot.real();

      const Eigen::Matrix<real, 2, 4> dzi_i =
          gd::dz_dY(F[ii], S[ii], M[ii], spokes[ii], F, dTi, dBi, dNi, true);
      const Eigen::Matrix<real, 2, 4> dzi_j =
          gd::dz_dY(F[ii], S[ii], M[ii], spokes[ii], F, dTj, dBj, dNj, false, j);
      const Eigen::Matrix<real, 2, 4> dzj_j =
          gd::dz_dY(F[jj], S[jj], M[jj], spokes[jj], F, dTj, dBj, dNj, true);
      const Eigen::Matrix<real, 2, 4> dzj_i =
          gd::dz_dY(F[jj], S[jj], M[jj], spokes[jj], F, dTi, dBi, dNi, false, i);

      const Eigen::Matrix<real, 2, 4> Jr_i = sv * (dzi_i - R * dzj_i);
      const Eigen::Matrix<real, 2, 4> Jr_j = sv * (dzi_j - R * dzj_j);

      // Also need ∂zi/∂Y_foot for other ring feet of i (and j).
      for (const gd::SpokeG &g : spokes[ii]) {
        if (g.j == j)
          continue;
        Eigen::Matrix<real, 3, 4> dTf, dBf, dNf;
        gd::dframe_dY(Y[static_cast<size_t>(g.j)], dTf, dBf, dNf);
        const Eigen::Matrix<real, 2, 4> dzi_f =
            gd::dz_dY(F[ii], S[ii], M[ii], spokes[ii], F, dTf, dBf, dNf, false, g.j);
        const Eigen::Matrix<real, 2, 4> Jr_f = sv * dzi_f;
        for (int c = 0; c < 4; ++c) {
          if (Jr_f(0, c) != real(0))
            jt->push_back(trip(id0 + row0, col_Y(g.j, c), Jr_f(0, c)));
          if (Jr_f(1, c) != real(0))
            jt->push_back(trip(id0 + row0 + 1, col_Y(g.j, c), Jr_f(1, c)));
        }
      }
      for (const gd::SpokeG &g : spokes[jj]) {
        if (g.j == i)
          continue;
        Eigen::Matrix<real, 3, 4> dTf, dBf, dNf;
        gd::dframe_dY(Y[static_cast<size_t>(g.j)], dTf, dBf, dNf);
        const Eigen::Matrix<real, 2, 4> dzj_f =
            gd::dz_dY(F[jj], S[jj], M[jj], spokes[jj], F, dTf, dBf, dNf, false, g.j);
        const Eigen::Matrix<real, 2, 4> Jr_f = sv * (-(R * dzj_f));
        for (int c = 0; c < 4; ++c) {
          if (Jr_f(0, c) != real(0))
            jt->push_back(trip(id0 + row0, col_Y(g.j, c), Jr_f(0, c)));
          if (Jr_f(1, c) != real(0))
            jt->push_back(trip(id0 + row0 + 1, col_Y(g.j, c), Jr_f(1, c)));
        }
      }

      for (int c = 0; c < 4; ++c) {
        if (Jr_i(0, c) != real(0))
          jt->push_back(trip(id0 + row0, col_Y(i, c), Jr_i(0, c)));
        if (Jr_i(1, c) != real(0))
          jt->push_back(trip(id0 + row0 + 1, col_Y(i, c), Jr_i(1, c)));
        if (Jr_j(0, c) != real(0))
          jt->push_back(trip(id0 + row0, col_Y(j, c), Jr_j(0, c)));
        if (Jr_j(1, c) != real(0))
          jt->push_back(trip(id0 + row0 + 1, col_Y(j, c), Jr_j(1, c)));
      }
    }
  }

  const kusama::stencil_table *_table = nullptr;
  kusama::contact_net::topology _tp{};
  gradtl_target _spec{};
  std::vector<real> _A;
  real _hl = 1;
};

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
