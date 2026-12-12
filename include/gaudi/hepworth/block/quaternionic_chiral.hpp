#ifndef __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_CHIRAL_HPP__
#define __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_CHIRAL_HPP__

/// Armon on the one-ring shape operator (MATH.md 19.24).
///   H̄ = H0,  z̄ = z0 + i k0 z0/|z0|   (flat: z̄ = i k0 exp(2 i axis))
///   E_S from FᵀF − I,  t_eff = ℓ √(w_B / w_S)
/// The reference is the (x0, N0) passed at construction, not the live mesh.
/// Spin about the normal is a null direction: the energy reads only N(Y).

#include "gaudi/hepworth/block/block_constraint.hpp"
#include "gaudi/hepworth/block/quaternionic_loxodrome.hpp"
#include "gaudi/hepworth/block/quaternionic_ring.hpp"
#include "gaudi/hepworth/block/shape_objectives.hpp"

#include <Eigen/Cholesky>
#include <cmath>
#include <string>
#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

struct chiral_armon_target {
  real k0 = 0;
  real angle = 0;
  real opening = real(0.25 * M_PI);
  /// t_eff = ℓ √(w_B / w_S). 0 is bend-only.
  real t_eff = real(0.04);
  /// Visco rates, per step, in [0, 1]. Applied by the demo to the carried rest.
  real r_g = real(0.02);
  real r_c = real(0);
  stretch_winding winding{};
};

class chiral_armon : public block_constraint {
public:
  DEFINE_CREATE_FUNC(chiral_armon)

  chiral_armon(const kusama::stencil_table *table, const std::vector<vec3> &x0, const std::vector<vec3> &N0,
               chiral_armon_target spec, real w, std::vector<sim_block::ptr> blocks)
      : block_constraint({}, w, std::move(blocks)), _table(table), _spec(spec) {
    _rings = build_rings(*table, x0, N0, spec.angle);
    real len = 0;
    int nl = 0;
    for (int e = 0; e < table->n_edges; ++e) {
      int a = -1, b = -1;
      for (int f = 0; f < table->n_faces && a < 0; ++f) {
        for (int i = 0; i < 3; ++i) {
          if (table->face_edges[static_cast<size_t>(f)][static_cast<size_t>(i)] == e) {
            a = table->ids[static_cast<size_t>(f)][static_cast<size_t>(i)];
            b = table->ids[static_cast<size_t>(f)][static_cast<size_t>((i + 1) % 3)];
          }
        }
      }
      if (a < 0)
        continue;
      const real L = (x0[static_cast<size_t>(b)] - x0[static_cast<size_t>(a)]).norm();
      if (L > real(0)) {
        len += L;
        ++nl;
      }
    }
    _hl = nl > 0 ? len / real(nl) : real(1);
    if (_spec.t_eff > real(0) && _w > real(0)) {
      const real te = std::max(_spec.t_eff, real(1e-12));
      _w_S = _w * (_hl / te) * (_hl / te);
    }
  }

  std::string name() override { return "chiral_armon"; }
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
    using namespace loxodrome_detail;
    const index_t n = static_cast<index_t>(_rings.size());
    const bool bend = _w > real(0) && std::abs(_spec.k0) > real(0);
    const bool stretch = _w_S > real(0);
    const index_t rows_per = (bend ? 3 : 0) + (stretch ? 3 : 0);
    r = vecX::Zero(rows_per * n);
    if (!rows_per || _blocks.size() < 2)
      return;
    const sim_block &P = *_blocks[0];
    const sim_block &Yb = *_blocks[1];
    std::vector<vec3> z3;

    for (index_t k = 0; k < n; ++k) {
      const ring_ref &rg = _rings[static_cast<size_t>(k)];
      const int m = static_cast<int>(rg.idx.size());
      const vec3 xv = P.get_vec3(rg.v, q);
      const vec4 Yv = get_elem<vec4>(rg.v, q, Yb._offset);
      std::vector<vec3> xr(static_cast<size_t>(m)), nr(static_cast<size_t>(m));
      std::vector<vec4> Yr(static_cast<size_t>(m));
      for (int j = 0; j < m; ++j) {
        xr[static_cast<size_t>(j)] = P.get_vec3(rg.idx[static_cast<size_t>(j)], q);
        Yr[static_cast<size_t>(j)] = get_elem<vec4>(rg.idx[static_cast<size_t>(j)], q, Yb._offset);
        nr[static_cast<size_t>(j)] = frame_N(Yr[static_cast<size_t>(j)]);
      }
      const vec3 nv = frame_N(Yv);
      std::array<real, 6> sh{};
      if (!ring_shape(xv, xr, nv, nr, rg.u, sh))
        continue;
      const auto zt = z_target(std::complex<real>(rg.zr0, rg.zi0), _spec.k0, rg.axis);
      const real sB = std::sqrt(std::max((bend ? _w : real(0)) * rg.A0, real(0)) * real(2));
      const real sS = std::sqrt(std::max((stretch ? _w_S : real(0)) * rg.A0, real(0)));
      const index_t row = rows_per * k;
      int rr = 0;
      auto put = [&](real value) {
        r[row + rr] = value;
        ++rr;
      };
      if (bend) {
        put(sB * (sh[0] - rg.H0));
        put(sB * (sh[1] - zt.real()));
        put(sB * (sh[2] - zt.imag()));
      }
      if (stretch) {
        put(sS * (sh[3] - real(1)));
        put(sS * (sh[4] - real(1)));
        put(sS * std::sqrt(real(2)) * sh[5]);
      }
      if (!jt)
        continue;
      z3.assign(static_cast<size_t>(m), vec3::Zero());
      auto pack = [&](const std::array<real, 6> &d) {
        std::vector<real> c;
        if (bend) {
          c.push_back(sB * d[0]);
          c.push_back(sB * d[1]);
          c.push_back(sB * d[2]);
        }
        if (stretch) {
          c.push_back(sS * d[3]);
          c.push_back(sS * d[4]);
          c.push_back(sS * std::sqrt(real(2)) * d[5]);
        }
        return c;
      };
      auto emit_x = [&](int vi, const vec3 &dir_at, bool center) {
        for (int a = 0; a < 3; ++a) {
          vec3 dxv = vec3::Zero();
          std::vector<vec3> dxr = z3, dnr = z3;
          if (center)
            dxv[a] = 1;
          else {
            for (int j = 0; j < m; ++j)
              if (rg.idx[static_cast<size_t>(j)] == vi)
                dxr[static_cast<size_t>(j)][a] = 1;
          }
          std::array<real, 6> d{};
          if (!ring_dir(xv, xr, nv, nr, rg.u, dxv, dxr, vec3::Zero(), dnr, d))
            continue;
          const auto c = pack(d);
          for (int t = 0; t < rows_per; ++t)
            if (c[static_cast<size_t>(t)] != real(0))
              jt->emplace_back(id0 + row + t, P.get_offset_idx(vi) + a, c[static_cast<size_t>(t)]);
        }
      };
      emit_x(rg.v, vec3::Zero(), true);
      for (int j = 0; j < m; ++j)
        emit_x(rg.idx[static_cast<size_t>(j)], vec3::Zero(), false);
      auto emit_Y = [&](int vi, const vec4 &Y, bool center) {
        const auto dN = std::array<vec3, 3>{frame_B(Y), -frame_T(Y), vec3::Zero()};
        Eigen::Matrix<real, Eigen::Dynamic, 3> Jxi(rows_per, 3);
        for (int a = 0; a < 3; ++a) {
          vec3 dnv = vec3::Zero();
          std::vector<vec3> dxr = z3, dnr = z3;
          if (center)
            dnv = dN[static_cast<size_t>(a)];
          else {
            for (int j = 0; j < m; ++j)
              if (rg.idx[static_cast<size_t>(j)] == vi)
                dnr[static_cast<size_t>(j)] = dN[static_cast<size_t>(a)];
          }
          std::array<real, 6> d{};
          if (!ring_dir(xv, xr, nv, nr, rg.u, vec3::Zero(), dxr, dnv, dnr, d))
            continue;
          const auto c = pack(d);
          for (int t = 0; t < rows_per; ++t)
            Jxi(t, a) = c[static_cast<size_t>(t)];
        }
        const auto BY = center ? dY_dxi_left(Y) : dY_dxi_left(Y);
        const mat3 BtB = BY.transpose() * BY;
        Eigen::LDLT<mat3> ldlt(BtB);
        if (ldlt.info() != Eigen::Success)
          return;
        const Eigen::Matrix<real, Eigen::Dynamic, 4> JY = Jxi * ldlt.solve(BY.transpose());
        for (int t = 0; t < rows_per; ++t)
          for (int c = 0; c < 4; ++c)
            if (JY(t, c) != real(0))
              jt->emplace_back(id0 + row + t, Yb.get_offset_idx(vi) + c, JY(t, c));
      };
      emit_Y(rg.v, Yv, true);
      for (int j = 0; j < m; ++j)
        emit_Y(rg.idx[static_cast<size_t>(j)], Yr[static_cast<size_t>(j)], false);
    }
  }

  const kusama::stencil_table *_table = nullptr;
  chiral_armon_target _spec{};
  std::vector<ring_ref> _rings;
  real _hl = 1;
  real _w_S = 0;
};

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
