#ifndef __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_FRANK_HPP__
#define __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_FRANK_HPP__

/// Frank energy of the curvature-line direction (the phase of z).
/// z = ½(s11−s22) + i s12. Per edge
///   r = √(w Ā α_i α_j) ℓ_hl  wrap(arg z_i − arg z_j − 2φ)
/// φ = relative_turn, frozen in the Jacobian the same way gradtl freezes it.
/// α = disc² / (disc² + ε²) is frozen from the frame-start tensor, so the
/// row goes quiet at an umbilic and does not reward shrinking the anisotropy.
/// This is the angular piece of |∇z|². gradtl keeps the magnitude piece too.
/// Weight on quaternionic_config::w_frank. Probe: wfrank= fumbilic=

#include "gaudi/hepworth/block/block_constraint.hpp"
#include "gaudi/hepworth/block/frame_rows.hpp"
#include "gaudi/hepworth/block/quat_util.hpp"
#include "gaudi/hepworth/block/quaternionic_gradtl.hpp"
#include "gaudi/kusama/contact_net.hpp"
#include "gaudi/kusama/stencil_table.hpp"

#include <Eigen/Dense>
#include <cmath>
#include <complex>
#include <string>
#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

/// Frank geometry (energy weight on `w_frank`).
struct frank_target {
  /// Umbilic width in curvature. 0 leaves α = 1; the phase derivative is
  /// still clamped so a true umbilic does not divide by zero.
  real umbilic = 0;
};

/// Soft Frank energy on the principal direction. Positions + frames.
class frank_quat : public block_constraint {
public:
  DEFINE_CREATE_FUNC(frank_quat)

  frank_quat(const kusama::stencil_table *table, const std::vector<vec3> &x0, const std::vector<vec4> &Y0,
             frank_target spec, real w, std::vector<sim_block::ptr> blocks)
      : block_constraint({}, w, std::move(blocks)), _table(table), _spec(spec) {
    namespace fd = frame_detail;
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
    _fade.assign(nv, real(1));
    std::vector<fd::frame3> F(nv);
    for (size_t v = 0; v < nv; ++v)
      F[v] = fd::frame_of(Y0[v]);
    for (int v = 0; v < n; ++v) {
      const vec3 s = fd::fit_vertex_tensor(_tp, v, x0, F);
      const real dev = real(0.5) * (s[0] - s[2]);
      _fade[static_cast<size_t>(v)] = fd::umbilic_scale(std::sqrt(dev * dev + s[1] * s[1]), _spec.umbilic);
    }
    _rest_initialized = true;
  }

  std::string name() override { return "frank_quat"; }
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
  static real dtheta(const std::complex<real> &z, const Eigen::Matrix<real, 2, 4> &dz, int c) {
    const real n2 = z.real() * z.real() + z.imag() * z.imag();
    if (!(n2 > real(1e-12)))
      return real(0);
    return (-z.imag() * dz(0, c) + z.real() * dz(1, c)) / n2;
  }

  void linearize(const vecX &q, vecX &r, std::vector<trip> *jt, index_t id0) const {
    namespace fd = frame_detail;
    namespace gd = gradtl_detail;
    const int n = _tp.n;
    const size_t nv = static_cast<size_t>(n);
    size_t nE = 0;
    for (const auto &e : _tp.edges)
      if (e[0] >= 0)
        ++nE;
    r = vecX::Zero(static_cast<index_t>(nE));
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
    auto emit = [&](index_t row, int v, const std::complex<real> &z, const Eigen::Matrix<real, 2, 4> &dz, real sgn) {
      if (!jt)
        return;
      for (int c = 0; c < 4; ++c) {
        const real d = sgn * dtheta(z, dz, c);
        if (d != real(0))
          jt->push_back(trip(row, col_Y(v, c), d));
      }
    };

    size_t eidx = 0;
    for (const auto &e : _tp.edges) {
      if (e[0] < 0)
        continue;
      const int i = e[0], j = e[1];
      const size_t ii = static_cast<size_t>(i), jj = static_cast<size_t>(j);
      const index_t row = static_cast<index_t>(eidx);
      ++eidx;
      const real fade = _fade[ii] * _fade[jj];
      const real Aij = real(0.5) * (_A[ii] + _A[jj]);
      const real sv = std::sqrt(std::max(_w * Aij, real(0))) * _hl * fade;
      if (!(sv > real(0)))
        continue;
      const real phi = fd::relative_turn(F[ii], F[jj]);
      const std::complex<real> zi = fd::z_of(S[ii]), zj = fd::z_of(S[jj]);
      const real psi = std::remainder(std::arg(zi) - std::arg(zj) - real(2) * phi, real(2) * M_PI);
      r[row] = sv * psi;
      if (!jt)
        continue;

      Eigen::Matrix<real, 3, 4> dTi, dBi, dNi, dTj, dBj, dNj;
      gd::dframe_dY(Y[ii], dTi, dBi, dNi);
      gd::dframe_dY(Y[jj], dTj, dBj, dNj);
      const Eigen::Matrix<real, 2, 4> dzi_i = gd::dz_dY(F[ii], S[ii], M[ii], spokes[ii], F, dTi, dBi, dNi, true);
      const Eigen::Matrix<real, 2, 4> dzi_j = gd::dz_dY(F[ii], S[ii], M[ii], spokes[ii], F, dTj, dBj, dNj, false, j);
      const Eigen::Matrix<real, 2, 4> dzj_j = gd::dz_dY(F[jj], S[jj], M[jj], spokes[jj], F, dTj, dBj, dNj, true);
      const Eigen::Matrix<real, 2, 4> dzj_i = gd::dz_dY(F[jj], S[jj], M[jj], spokes[jj], F, dTi, dBi, dNi, false, i);
      emit(id0 + row, i, zi, sv * dzi_i, real(1));
      emit(id0 + row, j, zi, sv * dzi_j, real(1));
      emit(id0 + row, j, zj, sv * dzj_j, real(-1));
      emit(id0 + row, i, zj, sv * dzj_i, real(-1));
      for (const gd::SpokeG &g : spokes[ii]) {
        if (g.j == j)
          continue;
        Eigen::Matrix<real, 3, 4> dTf, dBf, dNf;
        gd::dframe_dY(Y[static_cast<size_t>(g.j)], dTf, dBf, dNf);
        emit(id0 + row, g.j, zi, sv * gd::dz_dY(F[ii], S[ii], M[ii], spokes[ii], F, dTf, dBf, dNf, false, g.j), real(1));
      }
      for (const gd::SpokeG &g : spokes[jj]) {
        if (g.j == i)
          continue;
        Eigen::Matrix<real, 3, 4> dTf, dBf, dNf;
        gd::dframe_dY(Y[static_cast<size_t>(g.j)], dTf, dBf, dNf);
        emit(id0 + row, g.j, zj, sv * gd::dz_dY(F[jj], S[jj], M[jj], spokes[jj], F, dTf, dBf, dNf, false, g.j), real(-1));
      }
    }
  }

  const kusama::stencil_table *_table = nullptr;
  kusama::contact_net::topology _tp{};
  frank_target _spec{};
  std::vector<real> _A, _fade;
  real _hl = 1;
};

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
