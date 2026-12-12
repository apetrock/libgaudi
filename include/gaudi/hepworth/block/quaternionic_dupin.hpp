#ifndef __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_DUPIN_HPP__
#define __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_DUPIN_HPP__

/// Soft Dupin energy on E3 frames (MATH.md 19.24, catalog item 8).
/// Continuum: E_D = (1/2) ∫ ((D_{e1} κ1)² + (D_{e2} κ2)²) dA.
/// Discrete per directed spoke v→w with frozen frame-start principals (e1,e2):
///   D_{e_i} κ_i ≈ g_i (κ_i(w) − κ_i(v)) / L,  g_i = û · e_i, û = (x_w−x_v)/L
/// Residual r = √(w A_v) ℓ_hl ( g1 Δκ1, g2 Δκ2 ) so Dupin shares the
/// √A·ℓ chart with gradtl / e3_native (sa * hk). κ_i from fit_vertex_tensor
/// + along; Jacobian is the analytic differential of that fit. Weight on
/// quaternionic_config::w_dupin. Probe: wdupin=

#include "gaudi/hepworth/block/block_constraint.hpp"
#include "gaudi/hepworth/block/frame_rows.hpp"
#include "gaudi/hepworth/block/quat_util.hpp"
#include "gaudi/hepworth/block/quaternionic_gradtl.hpp"
#include "gaudi/hepworth/block/quaternionic_loxodrome.hpp"
#include "gaudi/hepworth/block/shape_objectives.hpp"
#include "gaudi/kusama/contact_net.hpp"
#include "gaudi/kusama/stencil_table.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

/// Which characteristic curvature the row holds constant along its own line.
/// `k0`: the larger-magnitude principal (the hoop on a convex tube).
/// `k1`: the smaller. `both`: each principal on its own line (the cyclide).
enum class characteristic_channel {
  k0 = 0,
  k1 = 1,
  both = 2,
};

/// Characteristic-line target (energy weight on `w_dupin`).
struct characteristic_target {
  characteristic_channel channel = characteristic_channel::both;
  /// Width of the umbilic fade, in curvature. The row is scaled by
  /// √(disc² / (disc² + umbilic²)), frozen with the characteristic. 0 leaves
  /// the row at full strength through the umbilic.
  real umbilic = 0;
};

/// Soft Dupin on positions + frames.
class dupin_quat : public block_constraint {
public:
  DEFINE_CREATE_FUNC(dupin_quat)

  dupin_quat(const kusama::stencil_table *table, const std::vector<vec3> &x0, const std::vector<vec4> &Y0,
             characteristic_target spec, real w, std::vector<sim_block::ptr> blocks)
      : block_constraint({}, w, std::move(blocks)), _table(table), _spec(spec) {
    namespace fd = frame_detail;
    _tp = kusama::contact_net::build_topology(*_table);
    const int n = _tp.n;
    const size_t nv = static_cast<size_t>(n);
    _A.assign(nv, 0);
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
    real len = 0;
    int nl = 0;
    for (const auto &e : _tp.edges)
      if (e[0] >= 0) {
        len += (x0[static_cast<size_t>(e[1])] - x0[static_cast<size_t>(e[0])]).norm();
        ++nl;
      }
    _hl = nl > 0 ? len / real(nl) : real(1);
    _e1.assign(nv, vec3::Zero());
    _e2.assign(nv, vec3::Zero());
    _fade.assign(nv, real(1));
    std::vector<fd::frame3> F(nv);
    for (size_t v = 0; v < nv; ++v)
      F[v] = fd::frame_of(Y0[v]);
    for (int v = 0; v < n; ++v) {
      const size_t vi = static_cast<size_t>(v);
      const vec3 s = fd::fit_vertex_tensor(_tp, v, x0, F);
      const real th = real(0.5) * std::atan2(2 * s[1], s[0] - s[2]);
      vec3 e1 = std::cos(th) * F[vi].T + std::sin(th) * F[vi].B;
      vec3 e2 = F[vi].N.cross(e1);
      real k1, k2, t;
      fd::along(s, F[vi], e1, k1, t);
      fd::along(s, F[vi], e2, k2, t);
      if (std::abs(k2) > std::abs(k1)) {
        const vec3 tmp = e1;
        e1 = e2;
        e2 = -tmp;
      }
      _e1[vi] = e1;
      _e2[vi] = e2;
      const real dev = real(0.5) * (s[0] - s[2]);
      _fade[vi] = fd::umbilic_scale(std::sqrt(dev * dev + s[1] * s[1]), _spec.umbilic);
    }
    _rest_initialized = true;
  }

  std::string name() override { return "dupin_quat"; }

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
  void principals(const std::vector<vec3> &S, const std::vector<frame_detail::frame3> &F, int v, vec3 &e1,
                  vec3 &e2, real &k1, real &k2) const {
    namespace fd = frame_detail;
    const size_t vi = static_cast<size_t>(v);
    // Live κ along the *frozen* frame-start principal directions.
    e1 = _e1[vi];
    e2 = _e2[vi];
    real t;
    fd::along(S[vi], F[vi], e1, k1, t);
    fd::along(S[vi], F[vi], e2, k2, t);
  }

  void linearize(const vecX &q, vecX &r, std::vector<trip> *jt, index_t id0) const {
    namespace fd = frame_detail;
    const int n = _tp.n;
    const size_t nv = static_cast<size_t>(n);
    const size_t nS = _tp.spokes.size();
    r = vecX::Zero(static_cast<index_t>(2 * nS));
    if (!(_w > real(0)) || _blocks.size() < 2 || !_table)
      return;
    const sim_block &P = *_blocks[0];
    const sim_block &Yb = *_blocks[1];

    std::vector<vec3> X(nv);
    std::vector<fd::frame3> F(nv);
    for (int v = 0; v < n; ++v) {
      const size_t vi = static_cast<size_t>(v);
      X[vi] = P.get_vec3(v, q);
      F[vi] = fd::frame_of(get_elem<vec4>(v, q, Yb._offset));
    }
    std::vector<vec3> S(nv);
    std::vector<gradtl_detail::TensorMap> maps(jt ? nv : 0);
    for (int v = 0; v < n; ++v) {
      const size_t vi = static_cast<size_t>(v);
      if (jt && gradtl_detail::tensor_map(_tp, v, X, F, maps[vi]))
        S[vi] = maps[vi].S;
      else
        S[vi] = fd::fit_vertex_tensor(_tp, v, X, F);
    }

    auto col_Y = [&](int v, int c) -> index_t {
      return Yb.get_offset_idx(static_cast<index_t>(v)) + c;
    };

    for (size_t sp = 0; sp < nS; ++sp) {
      const int v = _tp.spokes[sp][0], w = _tp.spokes[sp][1];
      const size_t vi = static_cast<size_t>(v), wi = static_cast<size_t>(w);
      const real sv = std::sqrt(std::max(_w * _A[vi], real(0))) * _hl * _fade[vi];
      if (!(sv > real(0)))
        continue;
      // A filtered channel keeps its row at zero so the row count stays fixed.
      const real m1 = _spec.channel == characteristic_channel::k1 ? real(0) : real(1);
      const real m2 = _spec.channel == characteristic_channel::k0 ? real(0) : real(1);
      const vec3 dx = X[wi] - X[vi];
      const real L = dx.norm();
      if (!(L > real(0)))
        continue;
      const vec3 dh = dx / L;
      vec3 e1, e2;
      real k1v, k2v, k1w, k2w;
      principals(S, F, v, e1, e2, k1v, k2v);
      {
        real t;
        fd::along(S[wi], F[wi], e1, k1w, t);
        fd::along(S[wi], F[wi], e2, k2w, t);
      }
      const real g1 = dh.dot(e1), g2 = dh.dot(e2);
      const index_t row0 = static_cast<index_t>(2 * sp);
      r[row0] = m1 * sv * g1 * (k1w - k1v);
      r[row0 + 1] = m2 * sv * g2 * (k2w - k2v);
      if (!jt)
        continue;

      auto touches = [&](int who, int u) {
        if (who == u)
          return true;
        const auto &spw = maps[static_cast<size_t>(who)].sp;
        for (const auto &g : spw)
          if (g.j == u)
            return true;
        return false;
      };
      auto dk_pair = [&](int who, const vec3 &dS, const vec3 &dT, const vec3 &dB, real &dk1, real &dk2) {
        real t1, t2;
        gradtl_detail::along_dir(S[static_cast<size_t>(who)], F[static_cast<size_t>(who)], e1, dS, dT, dB, dk1, t1);
        gradtl_detail::along_dir(S[static_cast<size_t>(who)], F[static_cast<size_t>(who)], e2, dS, dT, dB, dk2, t2);
      };
      auto emit_u = [&](int u, int c, bool frame, const vec3 &dTu, const vec3 &dBu, const vec3 &dNu, const vec3 &dXu) {
        real dk1v = 0, dk2v = 0, dk1w = 0, dk2w = 0;
        if (touches(v, u)) {
          const vec3 dT = u == v ? dTu : vec3::Zero();
          const vec3 dB = u == v ? dBu : vec3::Zero();
          const vec3 dN = u == v ? dNu : dNu;
          const int foot = u == v ? -1 : u;
          const vec3 dS = gradtl_detail::tensor_dir(maps[vi], foot, dXu, dN, dT, dB);
          dk_pair(v, dS, dT, dB, dk1v, dk2v);
        }
        if (touches(w, u)) {
          const vec3 dT = u == w ? dTu : vec3::Zero();
          const vec3 dB = u == w ? dBu : vec3::Zero();
          const vec3 dN = dNu;
          const int foot = u == w ? -1 : u;
          const vec3 dS = gradtl_detail::tensor_dir(maps[wi], foot, dXu, dN, dT, dB);
          dk_pair(w, dS, dT, dB, dk1w, dk2w);
        }
        vec3 ddh = vec3::Zero();
        if (!frame) {
          vec3 ddx = vec3::Zero();
          if (u == w)
            ddx[c] = 1;
          if (u == v)
            ddx[c] -= 1;
          const real dL = dh.dot(ddx);
          ddh = (ddx - dh * dL) / L;
        }
        const real dg1 = ddh.dot(e1), dg2 = ddh.dot(e2);
        const real d1 = m1 * sv * (dg1 * (k1w - k1v) + g1 * (dk1w - dk1v));
        const real d2 = m2 * sv * (dg2 * (k2w - k2v) + g2 * (dk2w - dk2v));
        const index_t col = frame ? col_Y(u, c) : P.get_offset_idx(u) + c;
        if (d1 != real(0))
          jt->push_back(trip(id0 + row0, col, d1));
        if (d2 != real(0))
          jt->push_back(trip(id0 + row0 + 1, col, d2));
      };
      std::vector<int> deps{v, w};
      for (const auto &g : maps[vi].sp)
        deps.push_back(g.j);
      for (const auto &g : maps[wi].sp)
        deps.push_back(g.j);
      std::sort(deps.begin(), deps.end());
      deps.erase(std::unique(deps.begin(), deps.end()), deps.end());
      for (int u : deps) {
        Eigen::Matrix<real, 3, 4> dT, dB, dN;
        gradtl_detail::dframe_dY(get_elem<vec4>(u, q, Yb._offset), dT, dB, dN);
        for (int c = 0; c < 4; ++c)
          emit_u(u, c, true, dT.col(c), dB.col(c), dN.col(c), vec3::Zero());
        for (int c = 0; c < 3; ++c) {
          vec3 e = vec3::Zero();
          e[c] = 1;
          emit_u(u, c, false, vec3::Zero(), vec3::Zero(), vec3::Zero(), e);
        }
      }
    }
  }

  const kusama::stencil_table *_table = nullptr;
  kusama::contact_net::topology _tp{};
  characteristic_target _spec{};
  std::vector<real> _A;
  std::vector<vec3> _e1, _e2;
  /// Frozen √α, α = disc² / (disc² + ε²) at the frame start.
  std::vector<real> _fade;
  real _hl = 1;
};

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
