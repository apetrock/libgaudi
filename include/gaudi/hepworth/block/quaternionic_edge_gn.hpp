#ifndef __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_EDGE_GN_HPP__
#define __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_EDGE_GN_HPP__

/// Shared edge-loop Gauss–Newton shell for quaternionic catalog energies on
/// E3 frames: Darboux (t,b,L), world omega = log(Yj Yi^{-1}) = R(Yi) omega_body,
/// analytic emit_Y with frozen-R Jl/Jr on omega_body. Subclasses supply
/// residual_geom / dr_domega / residual_scale.

#include "gaudi/hepworth/block/block_constraint.hpp"
#include "gaudi/hepworth/block/quat_util.hpp"
#include "gaudi/hepworth/block/quaternionic_immersion.hpp"
#include "gaudi/hepworth/block/quaternionic_loxodrome.hpp"
#include "gaudi/kusama/stencil_table.hpp"

#include <Eigen/Cholesky>
#include <array>
#include <cmath>
#include <string>
#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

struct EdgeFrame {
  int i = -1, j = -1;
  int e = -1; ///< index into the constraint's edge list (`_ends`)
  vec3 t = vec3::Zero(), b = vec3::Zero(), n = vec3::Zero();
  real L = 0;
  real alpha = 0;
};

/// Soft GN residual on mesh edges / frame quaternions.
/// `blocks[0]` positions, `blocks[1]` quaternions (`vec4_block`).
class quaternionic_edge_gn : public block_constraint {
public:
  quaternionic_edge_gn(const kusama::stencil_table *table, const std::vector<real> &guide_angle, real w,
                       std::vector<sim_block::ptr> blocks)
      : block_constraint({}, w, std::move(blocks)), _table(table), _guide(guide_angle) {
    const size_t nE = static_cast<size_t>(table->n_edges);
    _ends.assign(nE, {-1, -1});
    for (int f = 0; f < table->n_faces; ++f) {
      const auto &id = table->ids[static_cast<size_t>(f)];
      for (int i = 0; i < 3; ++i) {
        const int e = table->face_edges[static_cast<size_t>(f)][static_cast<size_t>(i)];
        if (e < 0 || e >= static_cast<int>(nE))
          continue;
        _ends[static_cast<size_t>(e)] = {id[static_cast<size_t>(i)], id[static_cast<size_t>((i + 1) % 3)]};
      }
    }
    _rest_initialized = true;
  }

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

protected:
  virtual bool energy_active() const = 0;
  virtual vec3 residual_geom(const EdgeFrame &ef, const vec3 &omega) const = 0;
  virtual mat3 dr_domega(const EdgeFrame &ef, const vec3 &omega) const = 0;
  /// ∂r/∂α on top of dr_domega (chart angle in the target). Default: frozen.
  virtual vec3 dr_dalpha(const EdgeFrame &ef, const vec3 &omega) const {
    (void)ef;
    (void)omega;
    return vec3::Zero();
  }
  virtual real residual_scale(real L) const = 0;
  /// Read (κ, τ) from their frame-start values instead of absolutely: the
  /// target is then the current state plus the drive (elastic, no pinned size).
  virtual bool relative_reading() const { return false; }

  const kusama::stencil_table *_table = nullptr;
  mutable std::vector<real> _k_start, _t_start;
  std::vector<real> _guide;
  std::vector<std::array<int, 2>> _ends;
  mutable std::vector<real> _L0;
  mutable bool _L0_baked = false;

private:
  void linearize(const vecX &q, vecX &r, std::vector<trip> *jt, index_t id0) const {
    using namespace loxodrome_detail;
    const size_t nE = _ends.size();
    r = vecX::Zero(static_cast<index_t>(3 * nE));
    if (!energy_active() || _blocks.size() < 2)
      return;
    const sim_block &P = *_blocks[0];
    const sim_block &Yb = *_blocks[1];
    for (size_t e = 0; e < nE; ++e) {
      const auto [i, j] = _ends[e];
      if (i < 0)
        continue;
      const size_t ii = static_cast<size_t>(i);
      const vec3 xi = P.get_vec3(i, q), xj = P.get_vec3(j, q);
      const vec4 Yi = get_elem<vec4>(i, q, Yb._offset), Yj = get_elem<vec4>(j, q, Yb._offset);
      if (_L0.size() != nE)
        _L0.assign(nE, 0);
      const real ga = ii < _guide.size() ? _guide[ii] : real(0);
      immersion_edge ie;
      if (!make_immersion(xi, xj, Yi, Yj, real(1), ga, ie))
        continue;
      if (!_L0_baked)
        _L0[e] = ie.L;
      if (!make_immersion(xi, xj, Yi, Yj, std::max(_L0[e], real(1e-300)), ga, ie))
        continue;
      if (_k_start.size() != nE) {
        _k_start.assign(nE, 0);
        _t_start.assign(nE, 0);
      }
      if (!_L0_baked) {
        _k_start[e] = ie.kappa;
        _t_start[e] = ie.tau;
      }
      const bool rel = relative_reading();
      const real dk = rel ? ie.kappa - _k_start[e] : ie.kappa;
      const real dtau = rel ? ie.tau - _t_start[e] : ie.tau;
      // ω standing in for the immersion reading at the reference length, so
      // existing ∂r/∂ω chains recover ∂r/∂(κ,τ).
      const vec3 w = ie.L0 * (dtau * ie.t - dk * ie.b);
      EdgeFrame ef;
      ef.i = i;
      ef.j = j;
      ef.e = static_cast<int>(e);
      ef.t = ie.t;
      ef.b = ie.b;
      ef.n = ie.n;
      ef.L = ie.L0;
      ef.alpha = ie.alpha;
      const vec3 geom = residual_geom(ef, w);
      const real s = residual_scale(ie.L0);
      const index_t row = static_cast<index_t>(3 * e);
      r.segment<3>(row) = s * geom;
      if (!jt || !(s > real(0)))
        continue;
      const mat3 Jr = dr_domega(ef, w);
      const vec3 dr_dk = Jr * (-ie.L0 * ie.b);
      const vec3 dr_dt = Jr * (ie.L0 * ie.t);
      const vec3 dr_da = dr_dalpha(ef, w);
      vec3 gk, gt, ga_dx, gkl, gtl, gal, gke, gte, gae;
      d_state_ddx(ie, gk, gt, ga_dx);
      d_state_dxi(ie, gkl, gtl, gal);
      d_state_deta(ie, frame_T(Yj), frame_B(Yj), gke, gte, gae);
      auto lie_J = [&](const vec3 &dk, const vec3 &dtau, const vec3 &dal) {
        Eigen::Matrix<real, 3, 3> J = Eigen::Matrix<real, 3, 3>::Zero();
        for (int a = 0; a < 3; ++a)
          J.col(a) = s * (dr_dk * dk[a] + dr_dt * dtau[a] + dr_da * dal[a]);
        return J;
      };
      const auto Jxj = lie_J(gk, gt, ga_dx);
      auto emit_x = [&](index_t off, const Eigen::Matrix<real, 3, 3> &J) {
        for (int a = 0; a < 3; ++a)
          for (int c = 0; c < 3; ++c)
            if (J(a, c) != real(0))
              jt->emplace_back(id0 + row + a, off + c, J(a, c));
      };
      emit_x(P.get_offset_idx(i), -Jxj);
      emit_x(P.get_offset_idx(j), Jxj);
      auto emit_Y = [&](index_t yoff, const Eigen::Matrix<real, 3, 3> &Jlie,
                        const Eigen::Matrix<real, 4, 3> &BY) {
        const mat3 BtB = BY.transpose() * BY;
        Eigen::LDLT<mat3> ldlt(BtB);
        if (ldlt.info() != Eigen::Success)
          return;
        const Eigen::Matrix<real, 3, 4> JY = Jlie * ldlt.solve(BY.transpose());
        for (int a = 0; a < 3; ++a)
          for (int c = 0; c < 4; ++c)
            if (JY(a, c) != real(0))
              jt->emplace_back(id0 + row + a, yoff + c, JY(a, c));
      };
      emit_Y(Yb.get_offset_idx(i), lie_J(gkl, gtl, gal), dY_dxi_left(Yi));
      emit_Y(Yb.get_offset_idx(j), lie_J(gke, gte, gae), dY_deta_right(Yj));
    }
    _L0_baked = true;
  }
};

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
