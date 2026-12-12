#ifndef __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_CMC_HPP__
#define __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_CMC_HPP__

/// Soft CMC / surface tension on E3 frames (MATH.md 19.24).
/// Vertex curvature from H_of(fit_vertex_tensor from Y/x spokes).
/// Jacobian is the analytic differential of that fit (gradtl_detail::tensor_dir).
/// E = (1/2) Σ A_v (κ_v − κ★)².
///   isotropic:   κ = H
///   anisotropic: κ = H + (1 − 2b) cos(2θ) s disc
/// Principals are magnitude-sorted like Dupin / the red–green draw: k0 is the
/// larger-|κ| axis (s = sign(H) picks H ± disc), k1 the other. θ is radians
/// off that k0 (0 along it, π/2 across). A winding replaces θ with the torus
/// loxodrome angle from the tube circle. b is the share across θ: 0 along it,
/// 0.5 the mean, 1 across it. Equal shares, or θ = π/4, drop the angle and
/// recover H. Modes: constant (H0) or mean (the area-weighted mean of that
/// same κ). Residual r = √(w A) (κ − κ★).
/// Weight on quaternionic_config::w_cmc.
/// Pair with position.w_length / w_volume — volume is not owned by CMC.

#include "gaudi/hepworth/block/block_constraint.hpp"
#include "gaudi/hepworth/block/frame_rows.hpp"
#include "gaudi/hepworth/block/quat_util.hpp"
#include "gaudi/hepworth/block/quaternionic_gradtl.hpp"
#include "gaudi/hepworth/block/quaternionic_loxodrome.hpp"
#include "gaudi/hepworth/block/shape_objectives.hpp"
#include "gaudi/kusama/contact_net.hpp"
#include "gaudi/kusama/stencil_table.hpp"

#include <cmath>
#include <string>
#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

enum class cmc_mode {
  constant = 0, // κ★ = H0
  mean = 1,     // κ★ = area-weighted mesh-mean of the chosen curvature (baked each push)
};

/// `isotropic` reads H. `anisotropic` reads a direction off the larger-|κ|
/// principal (Dupin `k0`, red / tight).
enum class cmc_axis {
  isotropic = 0,
  anisotropic = 1,
};

/// Direction for `cmc_axis::anisotropic`. `angle` is radians off the live
/// larger-|κ| principal (k0). A nonzero `winding` replaces it with the torus
/// loxodrome angle from the tube circle. `binormal` is the share of the
/// direction across that angle: 0 along k0, 0.5 the mean, 1 across (k1).
struct cmc_aniso {
  real angle = 0;
  stretch_winding winding{};
  real binormal = 0;
};

/// Share of the across-axis, clamped to [0, 1].
inline real cmc_binormal(real binormal) {
  if (!std::isfinite(binormal))
    return real(0.5);
  if (binormal < real(0))
    return real(0);
  if (binormal > real(1))
    return real(1);
  return binormal;
}

/// Coefficient of the discriminant. Zero recovers H: equal shares, θ = π/4,
/// or the isotropic axis.
inline real cmc_skew(cmc_axis axis, const cmc_aniso &aniso) {
  if (axis != cmc_axis::anisotropic)
    return real(0);
  const real skew = (real(1) - real(2) * cmc_binormal(aniso.binormal)) * std::cos(real(2) * aniso.angle);
  return std::isfinite(skew) ? skew : real(0);
}

/// Sign that picks the larger-|κ| principal: H + s disc. For H ≥ 0 that is
/// H + disc; for H < 0 it is H − disc. Matches Dupin's magnitude sort.
inline real cmc_k0_sign(real H) { return H >= real(0) ? real(1) : real(-1); }

/// Curvature the CMC row reads from a shape tensor `(s11, s12, s22)`.
/// Anisotropic: κ = H + (1 − 2b) cos(2θ) s disc, s = cmc_k0_sign(H),
/// θ off the larger-|κ| principal. Isotropic: κ = H.
inline real axis_curvature(const vec3 &s, cmc_axis axis, const cmc_aniso &aniso) {
  const real H = frame_detail::H_of(s);
  const real skew = cmc_skew(axis, aniso);
  if (!(std::abs(skew) > real(1e-8)))
    return H;
  const real d = real(0.5) * (s[0] - s[2]);
  const real disc = std::sqrt(std::max(d * d + s[1] * s[1], real(0)));
  return H + skew * cmc_k0_sign(H) * disc;
}

/// ∂κ/∂(s11, s12, s22). At an umbilic, or when H ≈ 0 (the two |κ| tie), the
/// derivative is ∂H. θ is an offset from the live principal frame, so it
/// does not add a derivative of its own. s is treated as locally constant.
inline vec3 d_axis_curvature(const vec3 &s, cmc_axis axis, const cmc_aniso &aniso) {
  const vec3 dH(real(0.5), real(0), real(0.5));
  const real skew = cmc_skew(axis, aniso);
  if (!(std::abs(skew) > real(1e-8)))
    return dH;
  const real a = s[0], b = s[1], c = s[2];
  const real H = real(0.5) * (a + c);
  const real d = real(0.5) * (a - c);
  const real disc = std::sqrt(std::max(d * d + b * b, real(0)));
  if (!(disc > real(1e-8)) || !(std::abs(H) > real(1e-8)))
    return dH;
  const vec3 ddisc((H - c) / (real(2) * disc), b / disc, (H - a) / (real(2) * disc));
  return dH + skew * cmc_k0_sign(H) * ddisc;
}

struct cmc_target {
  cmc_mode mode = cmc_mode::mean;
  /// Target curvature for `constant`, in the sense of `axis`.
  real H0 = 0;
  /// Baked κ★ for `mean` (set by push_cmc).
  real H_star = 0;
  cmc_axis axis = cmc_axis::isotropic;
  cmc_aniso aniso{};
};

/// Soft vertex CMC on positions + frames.
class cmc : public block_constraint {
public:
  DEFINE_CREATE_FUNC(cmc)

  cmc(const kusama::stencil_table *table, cmc_target spec, real w, std::vector<sim_block::ptr> blocks)
      : block_constraint({}, w, std::move(blocks)), _table(table), _spec(spec) {
    _tp = kusama::contact_net::build_topology(*_table);
    _rest_initialized = true;
  }

  std::string name() override {
    const char *axis = _spec.axis == cmc_axis::anisotropic ? "aniso" : "h";
    const char *mode = _spec.mode == cmc_mode::constant ? "constant" : "mean";
    return std::string("cmc_") + axis + "_" + mode;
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

  real tension_target() const { return _Ht; }

private:
  real H_star_now(real Hm) const {
    if (_spec.mode == cmc_mode::constant)
      return _spec.H0;
    return std::isfinite(_spec.H_star) ? _spec.H_star : Hm;
  }

  void linearize(const vecX &q, vecX &r, std::vector<trip> *jt, index_t id0) const {
    namespace fd = frame_detail;
    const int n = _tp.n;
    const size_t nv = static_cast<size_t>(n);
    r = vecX::Zero(static_cast<index_t>(nv));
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

    std::vector<real> A(nv, 0);
    for (const auto &tr : _tp.tris) {
      const vec3 &a = X[static_cast<size_t>(tr[0])];
      const vec3 &b = X[static_cast<size_t>(tr[1])];
      const vec3 &c = X[static_cast<size_t>(tr[2])];
      const real At = real(0.5) * (b - a).cross(c - a).norm();
      if (!(At > real(0)))
        continue;
      for (int k = 0; k < 3; ++k)
        A[static_cast<size_t>(tr[static_cast<size_t>(k)])] += At / real(3);
    }

    std::vector<vec3> S(nv);
    std::vector<gradtl_detail::TensorMap> maps(nv);
    real Hm = 0, Atot = 0;
    for (int v = 0; v < n; ++v) {
      const size_t vi = static_cast<size_t>(v);
      if (gradtl_detail::tensor_map(_tp, v, X, F, maps[vi]))
        S[vi] = maps[vi].S;
      else
        S[vi] = fd::fit_vertex_tensor(_tp, v, X, F);
      const real Hv = axis_curvature(S[vi], _spec.axis, _spec.aniso);
      Hm += A[vi] * Hv;
      Atot += A[vi];
    }
    Hm /= std::max(Atot, real(1e-30));
    const real Ht = H_star_now(Hm);
    _Ht = Ht;

    auto col_Y = [&](int v, int c) -> index_t {
      return Yb.get_offset_idx(static_cast<index_t>(v)) + c;
    };
    std::vector<std::vector<int>> faces_of(nv);
    if (jt)
      for (int f = 0; f < static_cast<int>(_tp.tris.size()); ++f)
        for (int k = 0; k < 3; ++k)
          faces_of[static_cast<size_t>(_tp.tris[static_cast<size_t>(f)][static_cast<size_t>(k)])].push_back(f);

    for (int v = 0; v < n; ++v) {
      const size_t vi = static_cast<size_t>(v);
      const real sv = std::sqrt(std::max(_w * A[vi], real(0)));
      if (!(sv > real(0)))
        continue;
      const real Hv = axis_curvature(S[vi], _spec.axis, _spec.aniso);
      r[static_cast<index_t>(v)] = sv * (Hv - Ht);
      if (!jt)
        continue;
      namespace gd = gradtl_detail;
      const gd::TensorMap &map = maps[vi];
      if (map.sp.empty())
        continue;
      const vec3 dk = d_axis_curvature(S[vi], _spec.axis, _spec.aniso);
      auto dH_of = [&](const vec3 &dS) { return dk.dot(dS); };
      auto emit = [&](index_t col, real dH) {
        if (dH != real(0))
          jt->push_back(trip(id0 + static_cast<index_t>(v), col, sv * dH));
      };
      Eigen::Matrix<real, 3, 4> dT, dB, dNv;
      gd::dframe_dY(get_elem<vec4>(v, q, Yb._offset), dT, dB, dNv);
      for (int c = 0; c < 4; ++c)
        emit(col_Y(v, c), dH_of(gd::tensor_dir(map, -1, vec3::Zero(), dNv.col(c), dT.col(c), dB.col(c))));
      for (int c = 0; c < 3; ++c) {
        vec3 e = vec3::Zero();
        e[c] = 1;
        emit(P.get_offset_idx(v) + c, dH_of(gd::tensor_dir(map, -1, e, vec3::Zero(), vec3::Zero(), vec3::Zero())));
      }
      for (const gd::TensorMap::Sp &g : map.sp) {
        Eigen::Matrix<real, 3, 4> fT, fB, fN;
        gd::dframe_dY(get_elem<vec4>(g.j, q, Yb._offset), fT, fB, fN);
        for (int c = 0; c < 4; ++c)
          emit(col_Y(g.j, c), dH_of(gd::tensor_dir(map, g.j, vec3::Zero(), fN.col(c), vec3::Zero(), vec3::Zero())));
        for (int c = 0; c < 3; ++c) {
          vec3 e = vec3::Zero();
          e[c] = 1;
          emit(P.get_offset_idx(g.j) + c, dH_of(gd::tensor_dir(map, g.j, e, vec3::Zero(), vec3::Zero(), vec3::Zero())));
        }
      }
      // √(w A) depends on the vertex area. Moving a corner of an incident face changes it.
      if (!(A[vi] > real(0)))
        continue;
      for (int f : faces_of[vi]) {
        const auto &tr = _tp.tris[static_cast<size_t>(f)];
        const int ia = tr[0], ib = tr[1], ic = tr[2];
        const vec3 a = X[static_cast<size_t>(ia)], b = X[static_cast<size_t>(ib)], c = X[static_cast<size_t>(ic)];
        const vec3 n = (b - a).cross(c - a);
        const real ln = n.norm();
        if (!(ln > real(0)))
          continue;
        const vec3 nh = n / ln;
        const int ids[3] = {ia, ib, ic};
        for (int k = 0; k < 3; ++k) {
          for (int comp = 0; comp < 3; ++comp) {
            vec3 e = vec3::Zero();
            e[comp] = 1;
            vec3 dn = vec3::Zero();
            if (k == 0)
              dn = (c - b).cross(e);
            else if (k == 1)
              dn = e.cross(c - a);
            else
              dn = (b - a).cross(e);
            const real dA = real(0.5) * nh.dot(dn) / real(3);
            const real dsv = sv * dA / (real(2) * A[vi]);
            if (dsv != real(0))
              jt->push_back(trip(id0 + static_cast<index_t>(v), P.get_offset_idx(ids[k]) + comp, dsv * (Hv - Ht)));
          }
        }
      }
    }
  }

  const kusama::stencil_table *_table = nullptr;
  kusama::contact_net::topology _tp{};
  cmc_target _spec{};
  mutable real _Ht = 0;
};

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
