#ifndef GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_KAPPA_MAX_HPP
#define GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_KAPPA_MAX_HPP

/// Softplus barrier on max curvature with a spoke stencil (MATH.md 19.24).
/// Per directed spoke v→w, excess on the neighborhood mean:
///   e = ½(|κ|_max(v) + |κ|_max(w)) − κ★,   |κ|_max = |H| + disc
///   r = √(w A_v) ℓ_hl · softplus(β e) / β
/// Baked: weight `w`, κ★, sharpness β. Softplus is live each linearize so a
/// GN refresh on high energy can walk back into the valley; the spoke average
/// gives under-ceiling neighbors a gradient when a neck heats up.
/// Jacobian: √(w A) ℓ · σ(β e) · ½(∂k_v + ∂k_w) through `tensor_dir` on
/// both ends (X and Y). Probe `wkmax=` `kmrmin=` / `kmkmax=` `kmbeta=`.

#include "gaudi/hepworth/block/block_constraint.hpp"
#include "gaudi/hepworth/block/frame_rows.hpp"
#include "gaudi/hepworth/block/quat_util.hpp"
#include "gaudi/hepworth/block/quaternionic_gradtl.hpp"
#include "gaudi/kusama/contact_net.hpp"
#include "gaudi/kusama/stencil_table.hpp"

#include <cmath>
#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

struct kappa_max_target {
  /// κ★ = 1/r_min when > 0.
  real r_min = 0;
  /// Explicit κ★ when r_min ≤ 0. 0 leaves the ceiling off.
  real kappa_max = 0;
  /// Softplus sharpness. Large → hard hinge; small → soft early warning.
  real beta = 10;
};

inline real kappa_star_of(const kappa_max_target &spec) {
  if (spec.r_min > real(0) && std::isfinite(spec.r_min))
    return real(1) / spec.r_min;
  if (spec.kappa_max > real(0) && std::isfinite(spec.kappa_max))
    return spec.kappa_max;
  return real(0);
}

inline real kappa_max_of(const vec3 &S) {
  namespace fd = frame_detail;
  return std::abs(fd::H_of(S)) + std::abs(fd::z_of(S));
}

/// ∂(|H| + |z|) / ∂S in one chart direction `dS`.
inline real d_kappa_max(const vec3 &S, const vec3 &dS) {
  namespace fd = frame_detail;
  const real H = fd::H_of(S);
  const auto z = fd::z_of(S);
  const real disc = std::abs(z);
  const real dH = real(0.5) * (dS[0] + dS[2]);
  real out = real(0);
  if (H > real(0))
    out += dH;
  else if (H < real(0))
    out -= dH;
  if (disc > real(1e-14)) {
    const real dz_re = real(0.5) * (dS[0] - dS[2]);
    const real dz_im = dS[1];
    out += (z.real() * dz_re + z.imag() * dz_im) / disc;
  }
  return out;
}

inline real softplus(real x) {
  if (x > real(20))
    return x;
  if (x < real(-20))
    return std::exp(x);
  return std::log1p(std::exp(x));
}

inline real sigmoid(real x) {
  if (x > real(20))
    return real(1);
  if (x < real(-20))
    return real(0);
  return real(1) / (real(1) + std::exp(-x));
}

class kappa_max_quat : public block_constraint {
public:
  DEFINE_CREATE_FUNC(kappa_max_quat)

  kappa_max_quat(const kusama::stencil_table *table, real kstar, real beta, std::vector<real> A, real hl, real w,
                 std::vector<sim_block::ptr> blocks)
      : block_constraint({}, w, std::move(blocks)), _table(table), _kstar(kstar), _beta(beta), _A(std::move(A)),
        _hl(hl) {
    _tp = kusama::contact_net::build_topology(*_table);
    _rest_initialized = true;
  }

  std::string name() override { return "kappa_max"; }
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
  void emit_dk(std::vector<trip> *jt, index_t row, real scale, const gradtl_detail::TensorMap &map, const vec3 &S,
               const std::vector<vec4> &Y, const sim_block &P, const sim_block &Yb, int center) const {
    namespace gd = gradtl_detail;
    if (!(scale > real(0)) || map.sp.empty())
      return;
    auto emit = [&](index_t col, real dk) {
      const real jv = scale * dk;
      if (jv != real(0))
        jt->push_back(trip(row, col, jv));
    };
    Eigen::Matrix<real, 3, 4> dT, dB, dN;
    gd::dframe_dY(Y[static_cast<size_t>(center)], dT, dB, dN);
    for (int c = 0; c < 4; ++c)
      emit(Yb.get_offset_idx(center) + c,
           d_kappa_max(S, gd::tensor_dir(map, -1, vec3::Zero(), dN.col(c), dT.col(c), dB.col(c))));
    for (int c = 0; c < 3; ++c) {
      vec3 e = vec3::Zero();
      e[c] = 1;
      emit(P.get_offset_idx(center) + c,
           d_kappa_max(S, gd::tensor_dir(map, -1, e, vec3::Zero(), vec3::Zero(), vec3::Zero())));
    }
    for (const gd::TensorMap::Sp &g : map.sp) {
      Eigen::Matrix<real, 3, 4> fT, fB, fN;
      gd::dframe_dY(Y[static_cast<size_t>(g.j)], fT, fB, fN);
      for (int c = 0; c < 4; ++c)
        emit(Yb.get_offset_idx(g.j) + c,
             d_kappa_max(S, gd::tensor_dir(map, g.j, vec3::Zero(), fN.col(c), vec3::Zero(), vec3::Zero())));
      for (int c = 0; c < 3; ++c) {
        vec3 e = vec3::Zero();
        e[c] = 1;
        emit(P.get_offset_idx(g.j) + c,
             d_kappa_max(S, gd::tensor_dir(map, g.j, e, vec3::Zero(), vec3::Zero(), vec3::Zero())));
      }
    }
  }

  void linearize(const vecX &q, vecX &r, std::vector<trip> *jt, index_t id0) const {
    namespace fd = frame_detail;
    namespace gd = gradtl_detail;
    const int n = _tp.n;
    const size_t nv = static_cast<size_t>(n);
    const size_t nS = _tp.spokes.size();
    r = vecX::Zero(static_cast<index_t>(nS));
    if (!(_w > real(0)) || !(_kstar > real(0)) || !(_beta > real(0)) || _blocks.size() < 2 || !_table || n <= 0)
      return;
    const sim_block &P = *_blocks[0];
    const sim_block &Yb = *_blocks[1];

    std::vector<vec3> X(nv);
    std::vector<vec4> Y(nv);
    std::vector<fd::frame3> F(nv);
    for (int v = 0; v < n; ++v) {
      const size_t vi = static_cast<size_t>(v);
      X[vi] = P.get_vec3(v, q);
      Y[vi] = get_elem<vec4>(v, q, Yb._offset);
      F[vi] = fd::frame_of(Y[vi]);
    }

    std::vector<gd::TensorMap> maps(nv);
    std::vector<vec3> S(nv, vec3::Zero());
    std::vector<real> kmax(nv, 0);
    std::vector<char> ok(nv, 0);
    for (int v = 0; v < n; ++v) {
      const size_t vi = static_cast<size_t>(v);
      if (!gd::tensor_map(_tp, v, X, F, maps[vi]))
        continue;
      S[vi] = maps[vi].S;
      if (!S[vi].allFinite())
        continue;
      kmax[vi] = kappa_max_of(S[vi]);
      ok[vi] = 1;
    }

    for (size_t sp = 0; sp < nS; ++sp) {
      const int v = _tp.spokes[sp][0], w = _tp.spokes[sp][1];
      const size_t vi = static_cast<size_t>(v), wi = static_cast<size_t>(w);
      if (!ok[vi] || !ok[wi])
        continue;
      const real Av = vi < _A.size() ? _A[vi] : real(0);
      const real sv = std::sqrt(std::max(_w * Av, real(0))) * _hl;
      if (!(sv > real(0)))
        continue;
      const real kbar = real(0.5) * (kmax[vi] + kmax[wi]);
      const real t = _beta * (kbar - _kstar);
      const real phi = softplus(t) / _beta;
      if (!(phi > real(1e-16)))
        continue;
      r[static_cast<index_t>(sp)] = sv * phi;
      if (!jt)
        continue;
      const real gate = sigmoid(t);
      if (!(gate > real(1e-16)))
        continue;
      const real scale = sv * gate * real(0.5);
      const index_t row = id0 + static_cast<index_t>(sp);
      emit_dk(jt, row, scale, maps[vi], S[vi], Y, P, Yb, v);
      emit_dk(jt, row, scale, maps[wi], S[wi], Y, P, Yb, w);
    }
  }

  const kusama::stencil_table *_table = nullptr;
  kusama::contact_net::topology _tp{};
  real _kstar = 0;
  real _beta = 10;
  std::vector<real> _A;
  real _hl = 1;
};

/// Bake √(w A) ℓ, κ★, and β; spoke softplus is live each linearize.
inline void init_kappa_max(const kusama::stencil_table &table, const std::vector<vec3> &x,
                           const std::vector<vec4> &Y, std::vector<projection_constraint::ptr> &constraints,
                           std::vector<sim_block::ptr> blocks, const kappa_max_target &spec, real w) {
  const real kstar = kappa_star_of(spec);
  const real beta = std::isfinite(spec.beta) ? spec.beta : real(0);
  if (!(w > real(0)) || !(kstar > real(0)) || !(beta > real(0)) || x.size() < 4 || Y.size() != x.size() ||
      blocks.size() < 2)
    return;
  const auto tp = kusama::contact_net::build_topology(table);
  if (tp.n <= 0 || static_cast<size_t>(tp.n) > x.size())
    return;
  const int n = tp.n;
  const size_t nv = static_cast<size_t>(n);
  std::vector<real> A(nv, 0);
  for (const auto &tr : tp.tris) {
    const vec3 &a = x[static_cast<size_t>(tr[0])];
    const vec3 &b = x[static_cast<size_t>(tr[1])];
    const vec3 &c = x[static_cast<size_t>(tr[2])];
    const real At = real(0.5) * (b - a).cross(c - a).norm();
    if (!(At > real(0)))
      continue;
    for (int k = 0; k < 3; ++k)
      A[static_cast<size_t>(tr[static_cast<size_t>(k)])] += At / real(3);
  }
  real len = 0;
  int nl = 0;
  for (const auto &e : tp.edges)
    if (e[0] >= 0) {
      len += (x[static_cast<size_t>(e[1])] - x[static_cast<size_t>(e[0])]).norm();
      ++nl;
    }
  const real hl = nl > 0 ? len / real(nl) : real(1);
  constraints.push_back(
      kappa_max_quat::create(&table, kstar, beta, std::move(A), hl, w, std::move(blocks)));
}

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
