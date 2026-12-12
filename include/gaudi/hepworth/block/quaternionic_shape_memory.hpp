#ifndef GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_SHAPE_MEMORY_HPP
#define GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_SHAPE_MEMORY_HPP

/// Visco-elastic shape memory on E3 frames (MATH.md 19.24).
/// A per-vertex rest chart tensor S★ creeps toward the live fit each frame:
///   S★ ← S★_aligned + creep (S_live − S★_aligned)
/// with the rest Hopf differential turned into the live chart (AMAP phase)
/// before the match. Modes:
///   full — (s11,s12,s22)
///   anisotropy — z
///   mean — H
/// Columns on the vertex and spoke-foot frames only. Weight on
/// quaternionic_config::w_shape_memory. Probe `wsmem=` `smode=` `screep=`.

#include "gaudi/hepworth/block/block_constraint.hpp"
#include "gaudi/hepworth/block/frame_rows.hpp"
#include "gaudi/hepworth/block/quat_util.hpp"
#include "gaudi/hepworth/block/quaternionic_gradtl.hpp"
#include "gaudi/kusama/contact_net.hpp"
#include "gaudi/kusama/stencil_table.hpp"

#include <cmath>
#include <complex>
#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

enum class shape_memory_mode {
  full = 0,        ///< (s11, s12, s22)
  anisotropy = 1,  ///< z = ½(s11−s22) + i s12
  mean = 2,        ///< H
};

struct shape_memory_target {
  shape_memory_mode mode = shape_memory_mode::full;
  /// 0 keeps the rest; 1 forgets each frame.
  real creep = 0;
};

inline vec3 tensor_from_Hz(real H, const std::complex<real> &z) {
  return vec3(H + z.real(), z.imag(), H - z.real());
}

/// Turn the rest Hopf differential into the live chart; H is unchanged.
inline vec3 align_rest_tensor(const vec3 &S_rest, const vec3 &S_live) {
  namespace fd = frame_detail;
  const real H = fd::H_of(S_rest);
  const std::complex<real> zr = fd::z_of(S_rest);
  const std::complex<real> zl = fd::z_of(S_live);
  if (!(std::abs(zr) > real(1e-14)) || !(std::abs(zl) > real(1e-14)))
    return tensor_from_Hz(H, zr);
  const real phi = real(0.5) * std::remainder(std::arg(zl) - std::arg(zr), real(2) * real(M_PI));
  const std::complex<real> rot = std::exp(std::complex<real>(0, real(2) * phi));
  return tensor_from_Hz(H, rot * zr);
}

class shape_memory_quat : public block_constraint {
public:
  DEFINE_CREATE_FUNC(shape_memory_quat)

  struct ring {
    int i = -1;
    vec3 target = vec3::Zero();
    std::vector<int> feet;
  };

  shape_memory_quat(const kusama::stencil_table *table, std::vector<ring> rings, shape_memory_mode mode,
                    real hl, real w, std::vector<sim_block::ptr> blocks)
      : block_constraint({}, w, std::move(blocks)), _table(table), _rings(std::move(rings)), _mode(mode),
        _hl(hl) {
    _tp = kusama::contact_net::build_topology(*_table);
    _rest_initialized = true;
  }

  std::string name() override {
    if (_mode == shape_memory_mode::anisotropy)
      return "shape_memory_aniso";
    if (_mode == shape_memory_mode::mean)
      return "shape_memory_mean";
    return "shape_memory_full";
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

private:
  int row_width() const {
    if (_mode == shape_memory_mode::anisotropy)
      return 2;
    if (_mode == shape_memory_mode::mean)
      return 1;
    return 3;
  }

  void linearize(const vecX &q, vecX &r, std::vector<trip> *jt, index_t id0) const {
    namespace fd = frame_detail;
    namespace gd = gradtl_detail;
    const int rw = row_width();
    const index_t nR = static_cast<index_t>(_rings.size());
    r = vecX::Zero(rw * nR);
    if (!(_w > real(0)) || _rings.empty() || _blocks.size() < 2 || !_table)
      return;
    const sim_block &P = *_blocks[0];
    const sim_block &Yb = *_blocks[1];
    int nmax = 0;
    for (const ring &rg : _rings) {
      nmax = std::max(nmax, rg.i);
      for (int j : rg.feet)
        nmax = std::max(nmax, j);
    }
    std::vector<vec3> X(static_cast<size_t>(nmax + 1));
    std::vector<vec4> Y(static_cast<size_t>(nmax + 1));
    std::vector<fd::frame3> F(static_cast<size_t>(nmax + 1));
    std::vector<char> got(static_cast<size_t>(nmax + 1), 0);
    auto load = [&](int v) {
      if (got[static_cast<size_t>(v)])
        return;
      X[static_cast<size_t>(v)] = P.get_vec3(v, q);
      Y[static_cast<size_t>(v)] = get_elem<vec4>(v, q, Yb._offset);
      F[static_cast<size_t>(v)] = fd::frame_of(Y[static_cast<size_t>(v)]);
      got[static_cast<size_t>(v)] = 1;
    };
    const real sv0 = std::sqrt(std::max(_w, real(0))) * _hl;
    for (index_t row = 0; row < nR; ++row) {
      const ring &rg = _rings[static_cast<size_t>(row)];
      load(rg.i);
      for (int j : rg.feet)
        load(j);
      std::vector<gd::SpokeG> spokes;
      gd::build_spokes(_tp, rg.i, X, F, spokes);
      if (spokes.empty())
        continue;
      vec3 S;
      Eigen::Matrix<real, 3, 3> M;
      gd::fit_frozen(F[static_cast<size_t>(rg.i)], spokes, F, S, M);
      if (!S.allFinite())
        continue;
      auto pack_miss = [&](const vec3 &live, const vec3 &tgt, real *out) {
        if (_mode == shape_memory_mode::mean) {
          out[0] = fd::H_of(live) - fd::H_of(tgt);
        } else if (_mode == shape_memory_mode::anisotropy) {
          const auto zl = fd::z_of(live), zt = fd::z_of(tgt);
          out[0] = zl.real() - zt.real();
          out[1] = zl.imag() - zt.imag();
        } else {
          for (int k = 0; k < 3; ++k)
            out[k] = live[k] - tgt[k];
        }
      };
      real miss[3] = {};
      pack_miss(S, rg.target, miss);
      for (int k = 0; k < rw; ++k)
        r[rw * row + k] = sv0 * miss[k];
      if (!jt)
        continue;
      auto emit = [&](int v, bool self) {
        Eigen::Matrix<real, 3, 4> dT, dB, dN;
        gd::dframe_dY(Y[static_cast<size_t>(v)], dT, dB, dN);
        const Eigen::Matrix<real, 3, 4> dS =
            gd::dS_dY(F[static_cast<size_t>(rg.i)], S, M, spokes, F, dT, dB, dN, self, v);
        const index_t col0 = Yb.get_offset_idx(v);
        for (int c = 0; c < 4; ++c) {
          real dmiss[3] = {};
          if (_mode == shape_memory_mode::mean) {
            dmiss[0] = real(0.5) * (dS(0, c) + dS(2, c));
          } else if (_mode == shape_memory_mode::anisotropy) {
            dmiss[0] = real(0.5) * (dS(0, c) - dS(2, c));
            dmiss[1] = dS(1, c);
          } else {
            for (int k = 0; k < 3; ++k)
              dmiss[k] = dS(k, c);
          }
          for (int k = 0; k < rw; ++k)
            if (dmiss[k] != real(0))
              jt->push_back(trip(id0 + rw * row + k, col0 + c, sv0 * dmiss[k]));
        }
      };
      emit(rg.i, true);
      for (const gd::SpokeG &g : spokes)
        emit(g.j, false);
    }
  }

  const kusama::stencil_table *_table = nullptr;
  kusama::contact_net::topology _tp{};
  std::vector<ring> _rings;
  shape_memory_mode _mode = shape_memory_mode::full;
  real _hl = 1;
};

/// Creep `S_rest` toward the live fit (in the live chart after AMAP align),
/// then build the memory row against the aligned rest. `S_rest` is a per-vertex
/// chart tensor; entries that are still zero after a size change are baked
/// from the live fit.
inline void init_shape_memory(const kusama::stencil_table &table, const std::vector<vec3> &x,
                              const std::vector<vec4> &Y, std::vector<vec3> &S_rest,
                              std::vector<projection_constraint::ptr> &constraints,
                              std::vector<sim_block::ptr> blocks, const shape_memory_target &spec, real w) {
  namespace fd = frame_detail;
  namespace gd = gradtl_detail;
  if (!(w > real(0)) || x.size() < 4 || Y.size() != x.size() || blocks.size() < 2)
    return;
  const auto tp = kusama::contact_net::build_topology(table);
  if (tp.n <= 0 || static_cast<size_t>(tp.n) > x.size())
    return;
  const int n = tp.n;
  if (static_cast<int>(S_rest.size()) < n)
    S_rest.resize(static_cast<size_t>(n), vec3::Zero());
  std::vector<fd::frame3> F(static_cast<size_t>(n));
  for (int v = 0; v < n; ++v)
    F[static_cast<size_t>(v)] = fd::frame_of(Y[static_cast<size_t>(v)]);
  real mean_len = 0;
  int nl = 0;
  std::vector<shape_memory_quat::ring> rings;
  const real creep = std::isfinite(spec.creep) ? std::min(std::max(spec.creep, real(0)), real(1)) : real(0);
  for (int v = 0; v < n; ++v) {
    std::vector<gd::SpokeG> spokes;
    gd::build_spokes(tp, v, x, F, spokes);
    if (spokes.empty())
      continue;
    vec3 S;
    Eigen::Matrix<real, 3, 3> M;
    gd::fit_frozen(F[static_cast<size_t>(v)], spokes, F, S, M);
    if (!S.allFinite())
      continue;
    for (const gd::SpokeG &g : spokes) {
      mean_len += g.L;
      ++nl;
    }
    vec3 &rest = S_rest[static_cast<size_t>(v)];
    if (!rest.allFinite() || rest.isZero(real(0)))
      rest = S;
    const vec3 aligned = align_rest_tensor(rest, S);
    shape_memory_quat::ring rg;
    rg.i = v;
    rg.target = aligned;
    for (const gd::SpokeG &g : spokes)
      rg.feet.push_back(g.j);
    rings.push_back(std::move(rg));
    rest = aligned + creep * (S - aligned);
  }
  if (rings.empty())
    return;
  const real hl = nl > 0 ? mean_len / real(nl) : real(1);
  constraints.push_back(
      shape_memory_quat::create(&table, std::move(rings), spec.mode, hl, w, std::move(blocks)));
}

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
