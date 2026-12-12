#ifndef GAUDI_HEPWORTH_BLOCK_SECTOR_SHAPE_HPP
#define GAUDI_HEPWORTH_BLOCK_SECTOR_SHAPE_HPP

/// n-fold shape follow about the inertia axis. The same landing as the sector
/// stretch row: the image under 2π/n falls on a triangle, and the target is
/// the barycentric blend of that triangle's world shape tensors, turned back
/// and dropped onto the follower's tangent plane. The landing, the blend, the
/// turn, and the plane are frozen at the frame start.
///
/// The live tensor is the one-ring fit `(s11, s12, s22)` lifted by the
/// follower's frame, `II = s11 T T^T + s12 (T B^T + B T^T) + s22 B B^T`.
/// Columns are the follower's frame and its spoke-foot frames. Positions are
/// not columns, and the leader triangle is not columns, so a row stays inside
/// one ring. Weight on `quaternionic_config::shape_sector`. Probe `wshape=` `shorder=`.

#include "gaudi/hepworth/block/quaternionic_gradtl.hpp"
#include "gaudi/hepworth/block/sector_arap.hpp"
#include "gaudi/kusama/contact_net.hpp"
#include "gaudi/kusama/stencil_table.hpp"

#include <cmath>
#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

struct sector_shape_config {
  /// 0 leaves the row off.
  real w = 0;
  /// Sectors around the axis. Below 2 the row is off.
  int order = 3;
};

inline mat3 shape_world(const vec3 &S, const vec3 &T, const vec3 &B) {
  return S[0] * T * T.transpose() + S[1] * (T * B.transpose() + B * T.transpose()) + S[2] * B * B.transpose();
}

inline mat3 d_shape_world(const vec3 &S, const vec3 &T, const vec3 &B, const vec3 &dS, const vec3 &dT, const vec3 &dB) {
  return dS[0] * T * T.transpose() + S[0] * (dT * T.transpose() + T * dT.transpose()) +
         dS[1] * (T * B.transpose() + B * T.transpose()) +
         S[1] * (dT * B.transpose() + T * dB.transpose() + dB * T.transpose() + B * dT.transpose()) +
         dS[2] * B * B.transpose() + S[2] * (dB * B.transpose() + B * dB.transpose());
}

class sector_shape : public block_constraint {
public:
  DEFINE_CREATE_FUNC(sector_shape)

  struct ring {
    int i = -1;
    std::vector<int> feet;
    mat3 proj = mat3::Identity();
    mat3 target = mat3::Zero();
  };

  sector_shape(std::vector<ring> rings, real hl, real w, std::vector<sim_block::ptr> blocks)
      : block_constraint({}, w, std::move(blocks)), _rings(std::move(rings)), _hl(hl) {
    _rest_initialized = true;
  }

  std::string name() override { return "sector_shape"; }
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
  static void pack(const mat3 &S, real o[6]) {
    const real s2 = std::sqrt(real(2));
    o[0] = S(0, 0);
    o[1] = S(1, 1);
    o[2] = S(2, 2);
    o[3] = s2 * S(0, 1);
    o[4] = s2 * S(0, 2);
    o[5] = s2 * S(1, 2);
  }

  static void spokes_of(int i, const std::vector<int> &feet, const std::vector<vec3> &X,
                        const std::vector<frame_detail::frame3> &F, std::vector<gradtl_detail::SpokeG> &out) {
    out.clear();
    const vec3 &Ni = F[static_cast<size_t>(i)].N;
    for (int j : feet) {
      const vec3 dx = X[static_cast<size_t>(j)] - X[static_cast<size_t>(i)];
      const vec3 nsum = Ni + F[static_cast<size_t>(j)].N;
      const real nn = nsum.norm();
      if (!(nn > real(0)))
        continue;
      const vec3 nb = nsum / nn;
      const vec3 dxt = dx - nb * dx.dot(nb);
      const real L = dxt.norm();
      if (!(L > real(0)))
        continue;
      gradtl_detail::SpokeG g;
      g.t = dxt / L;
      g.b = nb.cross(g.t);
      g.L = L;
      g.j = j;
      out.push_back(g);
    }
  }

  void linearize(const vecX &q, vecX &r, std::vector<trip> *jt, index_t id0) const {
    namespace fd = frame_detail;
    namespace gd = gradtl_detail;
    const index_t nR = static_cast<index_t>(_rings.size());
    r = vecX::Zero(6 * nR);
    if (!(_w > real(0)) || _blocks.size() < 2 || !_blocks[0] || !_blocks[1])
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
    const real sv = std::sqrt(std::max(_w, real(0))) * _hl;
    for (index_t row = 0; row < nR; ++row) {
      const ring &rg = _rings[static_cast<size_t>(row)];
      load(rg.i);
      for (int j : rg.feet)
        load(j);
      std::vector<gd::SpokeG> spokes;
      spokes_of(rg.i, rg.feet, X, F, spokes);
      if (spokes.empty())
        continue;
      vec3 S;
      Eigen::Matrix<real, 3, 3> M;
      gd::fit_frozen(F[static_cast<size_t>(rg.i)], spokes, F, S, M);
      if (!S.allFinite())
        continue;
      const fd::frame3 &Fv = F[static_cast<size_t>(rg.i)];
      const mat3 D = rg.proj * shape_world(S, Fv.T, Fv.B) * rg.proj - rg.target;
      real pk[6];
      pack(D, pk);
      for (int k = 0; k < 6; ++k)
        r[6 * row + k] = sv * pk[k];
      if (!jt)
        continue;
      auto emit = [&](int v, bool self) {
        Eigen::Matrix<real, 3, 4> dT, dB, dN;
        gd::dframe_dY(Y[static_cast<size_t>(v)], dT, dB, dN);
        const Eigen::Matrix<real, 3, 4> dS = gd::dS_dY(Fv, S, M, spokes, F, dT, dB, dN, self, v);
        const index_t col0 = Yb.get_offset_idx(v);
        const vec3 zT = vec3::Zero(), zB = vec3::Zero();
        for (int c = 0; c < 4; ++c) {
          const mat3 dII = d_shape_world(S, Fv.T, Fv.B, vec3(dS.col(c)), self ? vec3(dT.col(c)) : zT,
                                        self ? vec3(dB.col(c)) : zB);
          real packed[6];
          pack(rg.proj * dII * rg.proj, packed);
          for (int k = 0; k < 6; ++k)
            if (packed[k] != real(0))
              jt->push_back(trip(id0 + 6 * row + k, col0 + c, sv * packed[k]));
        }
      };
      emit(rg.i, true);
      for (const gd::SpokeG &g : spokes)
        emit(g.j, false);
    }
  }

  std::vector<ring> _rings;
  real _hl = 1;
};

/// One shape row per vertex whose turned image lands within a few spoke
/// lengths. `w` 0 or `order` below 2 adds nothing. The shell is read here and
/// not kept.
inline void init_sector_shape(const asawa::shell::shell &shell, const kusama::stencil_table &table,
                              const std::vector<vec3> &x, const std::vector<vec4> &Y,
                              std::vector<projection_constraint::ptr> &constraints,
                              std::vector<sim_block::ptr> blocks, const sector_shape_config &cfg) {
  namespace fd = frame_detail;
  namespace gd = gradtl_detail;
  if (!(cfg.w > real(0)) || cfg.order < 2 || x.size() < 8 || Y.size() != x.size() || blocks.size() < 2)
    return;
  const auto tp = kusama::contact_net::build_topology(table);
  if (tp.n <= 0 || static_cast<size_t>(tp.n) > x.size())
    return;
  const int n = tp.n;
  std::vector<fd::frame3> F(static_cast<size_t>(n));
  for (int v = 0; v < n; ++v)
    F[static_cast<size_t>(v)] = fd::frame_of(Y[static_cast<size_t>(v)]);

  std::vector<mat3> shape(static_cast<size_t>(n), mat3::Zero());
  std::vector<std::vector<int>> feet(static_cast<size_t>(n));
  std::vector<char> usable(x.size(), 0);
  real mean_len = 0;
  int nl = 0;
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
    const fd::frame3 &Fv = F[static_cast<size_t>(v)];
    shape[static_cast<size_t>(v)] = shape_world(S, Fv.T, Fv.B);
    usable[static_cast<size_t>(v)] = 1;
    for (const gd::SpokeG &g : spokes) {
      feet[static_cast<size_t>(v)].push_back(g.j);
      mean_len += g.L;
      ++nl;
    }
  }
  mean_len = nl > 0 ? mean_len / real(nl) : real(1);
  vec3 center = vec3::Zero();
  const mat3 R = sector_rotation(x, cfg.order, center);
  std::vector<sector_shape::ring> rings;
  for (const sector_landing &hit : sector_landings(shell, x, R, center, real(4) * mean_len, usable)) {
    mat3 blended = mat3::Zero();
    real wsum = 0;
    for (int k = 0; k < 3; ++k) {
      const int v = hit.v[k];
      if (v < 0 || v >= n || !usable[static_cast<size_t>(v)])
        continue;
      blended += hit.b[k] * shape[static_cast<size_t>(v)];
      wsum += hit.b[k];
    }
    if (!(wsum > real(1e-8)))
      continue;
    blended /= wsum;
    sector_shape::ring rg;
    rg.i = hit.i;
    rg.feet = feet[static_cast<size_t>(hit.i)];
    rg.proj = hit.proj;
    const mat3 turned = R.transpose() * blended * R;
    rg.target = rg.proj * turned * rg.proj;
    rings.push_back(std::move(rg));
  }
  if (rings.empty())
    return;
  constraints.push_back(sector_shape::create(std::move(rings), mean_len, cfg.w, std::move(blocks)));
}

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
