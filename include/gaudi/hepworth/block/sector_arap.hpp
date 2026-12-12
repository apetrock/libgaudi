#ifndef GAUDI_HEPWORTH_BLOCK_SECTOR_ARAP_HPP
#define GAUDI_HEPWORTH_BLOCK_SECTOR_ARAP_HPP

/// n-fold ARAP symmetry about the inertia axis. Each vertex follows the point
/// where its image under a turn of 2π/n lands on the mesh. That point is
/// barycentric in a triangle, and the target is the blend of the three
/// vertices' spoke stretches, turned back by the same rotation and dropped
/// onto this vertex's tangent plane. The landing, the blend, the turn, and
/// the plane are frozen at the frame start. A ring's row is its own spoke map
/// M = Σ w (x_j − x_i) d0^T against that target:
///   P S P − target,   S = (M + M^T) / 2,   C = Σ w d0 d0^T.
/// Only the follower's own vertices carry columns, so rows do not couple, and
/// a shrink of the follower is paid for. Positions are not pinned. Weight on
/// `sector_arap_config::w`. Probe `wsector=` `sorder=`.

#include "gaudi/hepworth/block/block_constraint.hpp"
#include "gaudi/hepworth/block/shell_constraints.hpp"
#include "gaudi/hepworth/block/shell_constraints_init.hpp"
#include "gaudi/vec_addendum.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

struct sector_arap_config {
  /// 0 leaves the row off.
  real w = 0;
  /// Sectors around the axis. Below 2 the row is off.
  int order = 4;
};

class sector_arap : public block_constraint {
public:
  DEFINE_CREATE_FUNC(sector_arap)

  struct spoke {
    int j = -1;
    real wk = 0;
    vec3 d0 = vec3::Zero();
  };
  struct ring {
    int i = -1;
    real scale = 1;
    /// Drops the normal part against the frame-start vertex normal.
    mat3 proj = mat3::Identity();
    /// Blended leader stretch, turned back and projected. Fixed at construction.
    mat3 target = mat3::Zero();
    std::vector<spoke> spokes;
  };

  sector_arap(std::vector<ring> rings, real w, std::vector<sim_block::ptr> blocks)
      : block_constraint({}, w, std::move(blocks)), _rings(std::move(rings)) {
    _rest_initialized = true;
  }

  std::string name() override { return "sector_arap"; }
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
  static mat3 spoke_map(const ring &rg, int i, const std::vector<vec3> &X) {
    mat3 M = mat3::Zero();
    const vec3 &xi = X[static_cast<size_t>(i)];
    for (const spoke &s : rg.spokes) {
      const vec3 d = X[static_cast<size_t>(s.j)] - xi;
      M += s.wk * d * s.d0.transpose();
    }
    return real(0.5) * (M + M.transpose());
  }

  static void pack(const mat3 &S, real o[6]) {
    const real s2 = std::sqrt(real(2));
    o[0] = S(0, 0);
    o[1] = S(1, 1);
    o[2] = S(2, 2);
    o[3] = s2 * S(0, 1);
    o[4] = s2 * S(0, 2);
    o[5] = s2 * S(1, 2);
  }

  static mat3 unpack(const real o[6]) {
    const real s2 = std::sqrt(real(2));
    mat3 S;
    S << o[0], o[3] / s2, o[4] / s2, o[3] / s2, o[1], o[5] / s2, o[4] / s2, o[5] / s2, o[2];
    return S;
  }

  /// ∂S/∂x_v,a added into `acc` (6), for the symmetric spoke map of `rg`.
  static void accum_dS(const ring &rg, int center, int v, int a, real acc[6]) {
    vec3 e = vec3::Zero();
    e[a] = 1;
    mat3 dM = mat3::Zero();
    if (v == center) {
      vec3 sum = vec3::Zero();
      for (const spoke &s : rg.spokes)
        sum += s.wk * s.d0;
      dM = -e * sum.transpose();
    } else {
      for (const spoke &s : rg.spokes)
        if (s.j == v)
          dM += s.wk * e * s.d0.transpose();
    }
    const mat3 dS = real(0.5) * (dM + dM.transpose());
    real p[6];
    pack(dS, p);
    for (int k = 0; k < 6; ++k)
      acc[k] += p[k];
  }

  void linearize(const vecX &q, vecX &r, std::vector<trip> *jt, index_t id0) const {
    const index_t nR = static_cast<index_t>(_rings.size());
    r = vecX::Zero(6 * nR);
    if (!(_w > real(0)) || _blocks.empty() || !_blocks[0])
      return;
    const sim_block &P = *_blocks[0];
    int nmax = 0;
    for (const ring &rg : _rings) {
      nmax = std::max(nmax, rg.i);
      for (const spoke &s : rg.spokes)
        nmax = std::max(nmax, s.j);
    }
    std::vector<vec3> X(static_cast<size_t>(nmax + 1));
    std::vector<char> got(static_cast<size_t>(nmax + 1), 0);
    auto at = [&](int v) -> const vec3 & {
      if (!got[static_cast<size_t>(v)]) {
        X[static_cast<size_t>(v)] = P.get_vec3(v, q);
        got[static_cast<size_t>(v)] = 1;
      }
      return X[static_cast<size_t>(v)];
    };
    for (index_t row = 0; row < nR; ++row) {
      const ring &rg = _rings[static_cast<size_t>(row)];
      at(rg.i);
      for (const spoke &s : rg.spokes)
        at(s.j);
      const mat3 D = rg.proj * spoke_map(rg, rg.i, X) * rg.proj - rg.target;
      real pk[6];
      pack(D, pk);
      const real sv = std::sqrt(std::max(_w, real(0))) * rg.scale;
      for (int k = 0; k < 6; ++k)
        r[6 * row + k] = sv * pk[k];
      if (!jt)
        continue;
      std::vector<int> vs{rg.i};
      for (const spoke &s : rg.spokes)
        vs.push_back(s.j);
      std::sort(vs.begin(), vs.end());
      vs.erase(std::unique(vs.begin(), vs.end()), vs.end());
      for (int v : vs) {
        for (int a = 0; a < 3; ++a) {
          real raw[6] = {};
          accum_dS(rg, rg.i, v, a, raw);
          real dS[6];
          pack(rg.proj * unpack(raw) * rg.proj, dS);
          const index_t col = P.get_offset_idx(v) + a;
          for (int k = 0; k < 6; ++k)
            if (dS[k] != real(0))
              jt->push_back(trip(id0 + 6 * row + k, col, sv * dS[k]));
        }
      }
    }
  }

  std::vector<ring> _rings;
};

inline mat3 sector_turn(const vec3 &axis, real angle) {
  const vec3 a = axis.normalized();
  const real c = std::cos(angle), s = std::sin(angle);
  mat3 K;
  K << 0, -a[2], a[1], a[2], 0, -a[0], -a[1], a[0], 0;
  return mat3::Identity() + s * K + (real(1) - c) * (K * K);
}

/// Where a vertex's image under `R` lands: barycentric weights on one triangle,
/// and the projector onto that vertex's frame-start tangent plane. `usable`
/// marks vertices that may follow and that can contribute a tensor.
struct sector_landing {
  int i = -1;
  int v[3] = {-1, -1, -1};
  real b[3] = {0, 0, 0};
  mat3 proj = mat3::Identity();
};

inline mat3 sector_rotation(const std::vector<vec3> &x, int order, vec3 &center) {
  center = vec3::Zero();
  for (const vec3 &p : x)
    center += p;
  center /= real(x.size());
  mat3 C = mat3::Zero();
  for (const vec3 &p : x)
    C += (p - center) * (p - center).transpose();
  Eigen::SelfAdjointEigenSolver<mat3> es(C);
  const vec3 axis = es.eigenvectors().col(0).normalized();
  return sector_turn(axis, real(2) * real(M_PI) / real(order));
}

inline std::vector<sector_landing> sector_landings(const asawa::shell::shell &shell, const std::vector<vec3> &x,
                                                   const mat3 &R, const vec3 &center, real gate,
                                                   const std::vector<char> &usable) {
  struct face_ref {
    int v[3];
  };
  std::vector<face_ref> faces;
  faces.reserve(static_cast<size_t>(shell.face_count()));
  for (const asawa::shell::FaceId fi : shell.get_face_range()) {
    const auto t = shell.get_tri(fi);
    face_ref f;
    bool ok = true;
    for (int k = 0; k < 3; ++k) {
      f.v[k] = static_cast<int>(t[static_cast<size_t>(k)]);
      if (f.v[k] < 0 || static_cast<size_t>(f.v[k]) >= x.size())
        ok = false;
    }
    if (!ok)
      continue;
    const vec3 e1 = x[static_cast<size_t>(f.v[1])] - x[static_cast<size_t>(f.v[0])];
    const vec3 e2 = x[static_cast<size_t>(f.v[2])] - x[static_cast<size_t>(f.v[0])];
    if (!(e1.cross(e2).squaredNorm() > real(1e-24)))
      continue;
    faces.push_back(f);
  }

  std::vector<sector_landing> hits;
  for (size_t ii = 0; ii < x.size(); ++ii) {
    if (ii >= usable.size() || !usable[ii])
      continue;
    const vec3 image = center + R * (x[ii] - center);
    const face_ref *hit = nullptr;
    real bary[3] = {};
    real bd = gate;
    for (const face_ref &f : faces) {
      if (f.v[0] == static_cast<int>(ii) || f.v[1] == static_cast<int>(ii) || f.v[2] == static_cast<int>(ii))
        continue;
      const std::array<real, 4> cp = va::closest_point(
          {x[static_cast<size_t>(f.v[0])], x[static_cast<size_t>(f.v[1])], x[static_cast<size_t>(f.v[2])]}, image);
      if (!(cp[0] < bd))
        continue;
      bd = cp[0];
      hit = &f;
      bary[0] = cp[1];
      bary[1] = cp[2];
      bary[2] = cp[3];
    }
    if (!hit)
      continue;
    sector_landing L;
    L.i = static_cast<int>(ii);
    for (int k = 0; k < 3; ++k) {
      L.v[k] = hit->v[k];
      L.b[k] = bary[k];
    }
    const vec3 n = asawa::shell::vert_normal(shell, asawa::shell::vert_id(L.i), x);
    if (n.squaredNorm() > real(0))
      L.proj -= n * n.transpose();
    hits.push_back(L);
  }
  return hits;
}

/// One row per vertex whose turned image lands within a few spoke lengths of
/// the mesh. `w` 0 or `order` below 2 adds nothing. The axis is the
/// least-spread direction about the centroid. The target is the barycentric
/// blend of the landing triangle's vertex stretches.
inline void init_sector_arap(const asawa::shell::shell &shell,
                             std::vector<projection_constraint::ptr> &constraints,
                             const std::vector<vec3> &x, const std::vector<char> &valid,
                             std::vector<sim_block::ptr> blocks, const sector_arap_config &cfg) {
  if (!(cfg.w > real(0)) || cfg.order < 2 || x.size() < 8 || blocks.empty())
    return;
  std::vector<sector_arap::ring> built(x.size());
  for (const fair_ring &ring : build_frame_rings(shell, x, valid)) {
    if (ring.i < 0 || ring.spokes.empty())
      continue;
    const int i = static_cast<int>(ring.i);
    if (i >= static_cast<int>(x.size()))
      continue;
    sector_arap::ring rg;
    rg.i = i;
    const vec3 xi = x[static_cast<size_t>(i)];
    real tr = 0;
    for (const fair_spoke &sp : ring.spokes) {
      if (!(sp.K > real(0)) || !sp.ok || sp.j < 0)
        continue;
      sector_arap::spoke s;
      s.j = static_cast<int>(sp.j);
      s.wk = sp.K;
      s.d0 = x[static_cast<size_t>(s.j)] - xi;
      tr += s.wk * s.d0.squaredNorm();
      rg.spokes.push_back(s);
    }
    if (rg.spokes.empty())
      continue;
    rg.scale = real(1) / std::max(tr, real(1e-12));
    built[static_cast<size_t>(i)] = std::move(rg);
  }

  vec3 c = vec3::Zero();
  const mat3 R = sector_rotation(x, cfg.order, c);

  real mean_len = 0;
  int nl = 0;
  for (const sector_arap::ring &rg : built)
    for (const sector_arap::spoke &s : rg.spokes) {
      mean_len += s.d0.norm();
      ++nl;
    }
  mean_len = nl > 0 ? mean_len / real(nl) : real(1);
  const real gate = real(4) * mean_len;

  std::vector<mat3> stretch(x.size(), mat3::Zero());
  for (const sector_arap::ring &rg : built) {
    if (rg.spokes.empty())
      continue;
    mat3 C = mat3::Zero();
    for (const sector_arap::spoke &s : rg.spokes)
      C += s.wk * s.d0 * s.d0.transpose();
    stretch[static_cast<size_t>(rg.i)] = C;
  }

  std::vector<char> usable(x.size(), 0);
  for (const sector_arap::ring &rg : built)
    if (!rg.spokes.empty() && rg.i >= 0)
      usable[static_cast<size_t>(rg.i)] = 1;

  std::vector<size_t> followers;
  for (const sector_landing &hit : sector_landings(shell, x, R, c, gate, usable)) {
    sector_arap::ring &rg = built[static_cast<size_t>(hit.i)];
    mat3 blended = mat3::Zero();
    real wsum = 0;
    for (int k = 0; k < 3; ++k) {
      if (hit.v[k] < 0 || built[static_cast<size_t>(hit.v[k])].spokes.empty())
        continue;
      blended += hit.b[k] * stretch[static_cast<size_t>(hit.v[k])];
      wsum += hit.b[k];
    }
    if (!(wsum > real(1e-8)))
      continue;
    blended /= wsum;
    rg.proj = hit.proj;
    const mat3 turned = R.transpose() * blended * R;
    rg.target = rg.proj * turned * rg.proj;
    followers.push_back(static_cast<size_t>(hit.i));
  }
  std::vector<sector_arap::ring> paired;
  for (size_t f : followers)
    paired.push_back(std::move(built[f]));
  if (paired.empty())
    return;
  constraints.push_back(sector_arap::create(std::move(paired), cfg.w, std::move(blocks)));
}

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
