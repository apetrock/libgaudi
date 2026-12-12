#ifndef __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_WRITHE_HPP__
#define __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_WRITHE_HPP__

/// Writhe cross: the angle of ∇κ₂ off the tight principal direction.
/// β = 0 is a surface of revolution. The residual is n · (∇κ₂ × ê(β)).
/// Weight `quaternionic_config::w_writhe`. Probe `wbeta=` `beta=`.

#include "gaudi/hepworth/block/block_constraint.hpp"
#include "gaudi/hepworth/block/quaternionic_loxodrome.hpp"
#include "gaudi/hepworth/block/quaternionic_ring.hpp"

#include <Eigen/Cholesky>
#include <algorithm>
#include <string>
#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

struct writhe_target {
  real beta = 0;
};

class writhe_cross : public block_constraint {
public:
  DEFINE_CREATE_FUNC(writhe_cross)

  writhe_cross(const kusama::stencil_table *table, const std::vector<vec3> &x0, const std::vector<vec3> &N0,
               writhe_target spec, real w, std::vector<sim_block::ptr> blocks)
      : block_constraint({}, w, std::move(blocks)), _spec(spec) {
    _rings = build_rings(*table, x0, N0, 0);
    _slot.assign(static_cast<size_t>(table->n_verts), -1);
    for (size_t k = 0; k < _rings.size(); ++k)
      _slot[static_cast<size_t>(_rings[k].v)] = static_cast<int>(k);
  }

  std::string name() override { return "writhe_cross"; }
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
  struct live {
    vec3 xv, n, e1;
    std::vector<vec3> xr, nr;
    real k = 0;
    bool ok = false;
  };

  bool gather(const ring_ref &rg, const sim_block &P, const sim_block &Yb, const vecX &q, live &L) const {
    using namespace loxodrome_detail;
    L.xv = P.get_vec3(rg.v, q);
    const vec4 Yv = get_elem<vec4>(rg.v, q, Yb._offset);
    const vec3 nv = frame_N(Yv);
    L.xr.resize(rg.idx.size());
    L.nr.resize(rg.idx.size());
    for (size_t j = 0; j < rg.idx.size(); ++j) {
      L.xr[j] = P.get_vec3(rg.idx[j], q);
      L.nr[j] = frame_N(get_elem<vec4>(rg.idx[j], q, Yb._offset));
    }
    L.ok = ring_principals(L.xv, L.xr, nv, L.nr, rg.u, L.k, L.e1, L.n);
    return L.ok;
  }

  void linearize(const vecX &q, vecX &r, std::vector<trip> *jt, index_t id0) const {
    using namespace loxodrome_detail;
    const index_t n = static_cast<index_t>(_rings.size());
    r = vecX::Zero(n);
    if (!(_w > real(0)) || _blocks.size() < 2)
      return;
    const sim_block &P = *_blocks[0];
    const sim_block &Yb = *_blocks[1];
    std::vector<live> Ls(_rings.size());
    for (size_t k = 0; k < _rings.size(); ++k)
      gather(_rings[k], P, Yb, q, Ls[k]);

    for (size_t k = 0; k < _rings.size(); ++k) {
      const ring_ref &rg = _rings[k];
      const live &Lv = Ls[k];
      if (!Lv.ok)
        continue;
      bool nbr_ok = true;
      std::vector<real> kn;
      for (int w : rg.idx) {
        const int s = _slot[static_cast<size_t>(w)];
        if (s < 0 || !Ls[static_cast<size_t>(s)].ok) {
          nbr_ok = false;
          break;
        }
        kn.push_back(Ls[static_cast<size_t>(s)].k);
      }
      if (!nbr_ok)
        continue;
      const mat3 Pn = mat3::Identity() - Lv.n * Lv.n.transpose();
      Eigen::Matrix<real, Eigen::Dynamic, 3> S(rg.idx.size(), 3);
      for (size_t j = 0; j < rg.idx.size(); ++j)
        S.row(static_cast<int>(j)) = (Pn * (Lv.xr[j] - Lv.xv)).transpose();
      const mat3 M = S.transpose() * S + Lv.n * Lv.n.transpose();
      const Eigen::Map<const Eigen::Matrix<real, Eigen::Dynamic, 1>> kval(kn.data(), static_cast<int>(kn.size()));
      const vec3 g = Pn * M.ldlt().solve(S.transpose() * kval);
      const vec3 e2 = Lv.n.cross(Lv.e1);
      const vec3 ehat = std::cos(_spec.beta) * Lv.e1 + std::sin(_spec.beta) * e2;
      const real cross = Lv.n.dot(g.cross(ehat));
      const real scale = std::sqrt(std::max(_w * rg.A0, real(0)));
      r[static_cast<index_t>(k)] = scale * cross;
      if (!jt)
        continue;
      // Stencil: this vertex and every vertex of each neighbor ring.
      std::vector<int> stencil = {rg.v};
      stencil.insert(stencil.end(), rg.idx.begin(), rg.idx.end());
      for (int w : rg.idx) {
        const int s = _slot[static_cast<size_t>(w)];
        if (s < 0)
          continue;
        stencil.insert(stencil.end(), _rings[static_cast<size_t>(s)].idx.begin(), _rings[static_cast<size_t>(s)].idx.end());
      }
      std::sort(stencil.begin(), stencil.end());
      stencil.erase(std::unique(stencil.begin(), stencil.end()), stencil.end());

      auto dcross = [&](int p, const vec3 &dx, const vec3 &dN) {
        real dk0 = 0;
        vec3 de1 = vec3::Zero(), dn = vec3::Zero();
        {
          std::vector<vec3> dxr(rg.idx.size(), vec3::Zero()), dnr(rg.idx.size(), vec3::Zero());
          vec3 dxv = vec3::Zero(), dnv = vec3::Zero();
          if (rg.v == p) {
            dxv = dx;
            dnv = dN;
          }
          for (size_t j = 0; j < rg.idx.size(); ++j)
            if (rg.idx[j] == p) {
              dxr[j] = dx;
              dnr[j] = dN;
            }
          if (!loose_dir(Lv.xv, Lv.xr, Lv.n, Lv.nr, rg.u, dxv, dxr, dnv, dnr, dk0, de1, dn))
            return real(0);
        }
        std::vector<real> dkn(rg.idx.size(), 0);
        for (size_t j = 0; j < rg.idx.size(); ++j) {
          const int s = _slot[static_cast<size_t>(rg.idx[j])];
          const ring_ref &sw = _rings[static_cast<size_t>(s)];
          const live &Lw = Ls[static_cast<size_t>(s)];
          std::vector<vec3> dxr(sw.idx.size(), vec3::Zero()), dnr(sw.idx.size(), vec3::Zero());
          vec3 dxv = vec3::Zero(), dnv = vec3::Zero();
          if (sw.v == p) {
            dxv = dx;
            dnv = dN;
          }
          for (size_t t = 0; t < sw.idx.size(); ++t)
            if (sw.idx[t] == p) {
              dxr[t] = dx;
              dnr[t] = dN;
            }
          real dk = 0;
          vec3 de, dnw;
          if (!loose_dir(Lw.xv, Lw.xr, Lw.n, Lw.nr, sw.u, dxv, dxr, dnv, dnr, dk, de, dnw))
            return real(0);
          dkn[j] = dk;
        }
        Eigen::Matrix<real, Eigen::Dynamic, 3> dS(rg.idx.size(), 3);
        Eigen::Matrix<real, Eigen::Dynamic, 1> dkvec(rg.idx.size());
        for (size_t j = 0; j < rg.idx.size(); ++j) {
          const vec3 ds = Pn * ((rg.idx[j] == p ? dx : vec3::Zero()) - (rg.v == p ? dx : vec3::Zero())) +
                          (-dn * Lv.n.transpose() - Lv.n * dn.transpose()) * (Lv.xr[j] - Lv.xv);
          dS.row(static_cast<int>(j)) = ds.transpose();
          dkvec[static_cast<int>(j)] = dkn[j] - dk0;
        }
        const mat3 dM = dS.transpose() * S + S.transpose() * dS + dn * Lv.n.transpose() + Lv.n * dn.transpose();
        const vec3 drhs = dS.transpose() * kval + S.transpose() * dkvec;
        const vec3 dg = Pn * M.ldlt().solve(drhs - dM * g) + (-dn * Lv.n.transpose() - Lv.n * dn.transpose()) * g;
        const vec3 de2 = dn.cross(Lv.e1) + Lv.n.cross(de1);
        const vec3 dehat = std::cos(_spec.beta) * de1 + std::sin(_spec.beta) * de2;
        return dn.dot(g.cross(ehat)) + Lv.n.dot(dg.cross(ehat) + g.cross(dehat));
      };

      for (int p : stencil) {
        const vec4 Y = get_elem<vec4>(p, q, Yb._offset);
        const vec3 dNc[3] = {frame_B(Y), -frame_T(Y), vec3::Zero()};
        Eigen::Matrix<real, 1, 3> Jx, Jn;
        for (int a = 0; a < 3; ++a) {
          vec3 e = vec3::Zero();
          e[a] = 1;
          Jx[a] = scale * dcross(p, e, vec3::Zero());
          Jn[a] = scale * dcross(p, vec3::Zero(), dNc[a]);
        }
        for (int a = 0; a < 3; ++a)
          if (Jx[a] != real(0))
            jt->emplace_back(id0 + static_cast<index_t>(k), P.get_offset_idx(p) + a, Jx[a]);
        const auto BY = dY_dxi_left(Y);
        const mat3 BtB = BY.transpose() * BY;
        Eigen::LDLT<mat3> ldlt(BtB);
        if (ldlt.info() != Eigen::Success)
          continue;
        const Eigen::Matrix<real, 1, 4> JY = Jn * ldlt.solve(BY.transpose());
        for (int c = 0; c < 4; ++c)
          if (JY[c] != real(0))
            jt->emplace_back(id0 + static_cast<index_t>(k), Yb.get_offset_idx(p) + c, JY[c]);
      }
    }
  }

  writhe_target _spec{};
  std::vector<ring_ref> _rings;
  std::vector<int> _slot;
};

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
