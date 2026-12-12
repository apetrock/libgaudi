#ifndef __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_RING_HPP__
#define __GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_RING_HPP__

/// One-ring shape operator (MATH.md 19.24). Boundary integral of dN,
/// pulled back to a baked spoke metric. The differential is the exact
/// linearization, the same one `quaternionic_common.ring_dir` checks by FD.

#include "gaudi/hepworth/block/quaternionic_immersion.hpp"
#include "gaudi/kusama/stencil_table.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <unordered_set>
#include <vector>

namespace gaudi {
namespace hepworth {
namespace block {

struct ring_ref {
  int v = -1;
  std::vector<int> idx;
  std::vector<vec2> u;
  real H0 = 0, zr0 = 0, zi0 = 0, A0 = 0, axis = 0;
};

inline bool ring_shape(const vec3 &xv, const std::vector<vec3> &xr, const vec3 &nv, const std::vector<vec3> &nr,
                       const std::vector<vec2> &u, std::array<real, 6> &o);

inline void ring_tangent_basis(const vec3 &n, vec3 &t1, vec3 &t2) {
  const vec3 a = std::abs(n[0]) < real(0.9) ? vec3(1, 0, 0) : vec3(0, 1, 0);
  t1 = n.cross(a).normalized();
  t2 = n.cross(t1);
}

/// Interior one-rings, angular order, link closed. `axis` is `angle` plus the
/// flat-patch fallback (world +x in the rest tangent plane) used only when z0 vanishes.
inline std::vector<ring_ref> build_rings(const kusama::stencil_table &table, const std::vector<vec3> &x0,
                                         const std::vector<vec3> &N0, real angle) {
  const int n = table.n_verts;
  std::vector<std::vector<int>> nb(static_cast<size_t>(n));
  std::unordered_set<long long> edges;
  auto key = [](int a, int b) {
    if (a > b)
      std::swap(a, b);
    return (static_cast<long long>(a) << 32) | static_cast<unsigned int>(b);
  };
  for (int f = 0; f < table.n_faces; ++f) {
    const auto &id = table.ids[static_cast<size_t>(f)];
    for (int i = 0; i < 3; ++i) {
      const int a = id[static_cast<size_t>(i)], b = id[static_cast<size_t>((i + 1) % 3)];
      if (a < 0 || b < 0)
        continue;
      nb[static_cast<size_t>(a)].push_back(b);
      nb[static_cast<size_t>(b)].push_back(a);
      edges.insert(key(a, b));
    }
  }
  for (auto &row : nb) {
    std::sort(row.begin(), row.end());
    row.erase(std::unique(row.begin(), row.end()), row.end());
  }
  std::vector<ring_ref> out;
  for (int v = 0; v < n; ++v) {
    auto &row = nb[static_cast<size_t>(v)];
    if (row.size() < 3 || static_cast<size_t>(v) >= N0.size())
      continue;
    vec3 n = N0[static_cast<size_t>(v)];
    if (!(n.norm() > real(0)))
      continue;
    n.normalize();
    vec3 t1, t2;
    ring_tangent_basis(n, t1, t2);
    std::vector<std::pair<real, int>> ang;
    ang.reserve(row.size());
    for (int j : row)
      ang.push_back({std::atan2((x0[static_cast<size_t>(j)] - x0[static_cast<size_t>(v)]).dot(t2),
                                 (x0[static_cast<size_t>(j)] - x0[static_cast<size_t>(v)]).dot(t1)),
                     j});
    std::sort(ang.begin(), ang.end(), [](auto &p, auto &q) { return p.first < q.first; });
    bool closed = true;
    for (size_t k = 0; k < ang.size(); ++k) {
      const int a = ang[k].second, b = ang[(k + 1) % ang.size()].second;
      if (!edges.count(key(a, b))) {
        closed = false;
        break;
      }
    }
    if (!closed)
      continue;
    ring_ref r;
    r.v = v;
    r.idx.resize(ang.size());
    r.u.resize(ang.size());
    const mat3 P = mat3::Identity() - n * n.transpose();
    real A = 0;
    for (size_t k = 0; k < ang.size(); ++k) {
      r.idx[k] = ang[k].second;
      const vec3 s = P * (x0[static_cast<size_t>(r.idx[k])] - x0[static_cast<size_t>(v)]);
      r.u[k] = vec2(s.dot(t1), s.dot(t2));
      const vec3 s1 = x0[static_cast<size_t>(ang[(k + 1) % ang.size()].second)] - x0[static_cast<size_t>(v)];
      A += real(0.5) * n.dot((x0[static_cast<size_t>(r.idx[k])] - x0[static_cast<size_t>(v)]).cross(s1));
    }
    // Shape at rest, so (H0, z0) is this same operator.
    std::vector<vec3> xr(r.idx.size()), nr(r.idx.size());
    for (size_t k = 0; k < r.idx.size(); ++k) {
      xr[k] = x0[static_cast<size_t>(r.idx[k])];
      nr[k] = N0[static_cast<size_t>(r.idx[k])];
    }
    std::array<real, 6> sh{};
    if (!ring_shape(x0[static_cast<size_t>(v)], xr, n, nr, r.u, sh))
      continue;
    r.H0 = sh[0];
    r.zr0 = sh[1];
    r.zi0 = sh[2];
    r.A0 = std::abs(A);
    const vec3 ax = vec3(1, 0, 0) - n * n.dot(vec3(1, 0, 0));
    const real geo = ax.norm() > real(1e-8) ? std::atan2(ax.dot(t2), ax.dot(t1)) : real(0);
    // A curved rest uses its own principal direction. The geometric angle is only the flat fallback.
    r.axis = angle + (std::hypot(r.zr0, r.zi0) < real(1e-8) ? geo : real(0));
    out.push_back(std::move(r));
  }
  return out;
}

struct ring_prep {
  vec3 n = vec3::Zero();
  real nn = 1;
  mat3 P = mat3::Identity();
  real A = 0;
  mat3 W = mat3::Zero();
  std::vector<vec3> e, c, Mj, xr, nr;
  vec3 xv = vec3::Zero();
};

inline bool prepare_ring(const vec3 &xv, const std::vector<vec3> &xr, const vec3 &nv, const std::vector<vec3> &nr,
                         ring_prep &g) {
  g.nn = nv.norm();
  if (!(g.nn > real(0)) || xr.size() < 3 || xr.size() != nr.size())
    return false;
  g.n = nv / g.nn;
  g.P = mat3::Identity() - g.n * g.n.transpose();
  g.xv = xv;
  g.xr = xr;
  g.nr = nr;
  const size_t m = xr.size();
  g.e.assign(m, vec3::Zero());
  g.c.assign(m, vec3::Zero());
  g.Mj.assign(m, vec3::Zero());
  g.W.setZero();
  g.A = 0;
  for (size_t j = 0; j < m; ++j) {
    const size_t j1 = (j + 1) % m;
    g.e[j] = xr[j1] - xr[j];
    g.c[j] = g.e[j].cross(g.n);
    g.Mj[j] = real(0.5) * (nr[j] + nr[j1]);
    g.W += g.Mj[j] * g.c[j].transpose();
    g.A += real(0.5) * g.n.dot((xr[j] - xv).cross(xr[j1] - xv));
  }
  return std::abs(g.A) > real(1e-16);
}

inline bool ring_shape(const vec3 &xv, const std::vector<vec3> &xr, const vec3 &nv, const std::vector<vec3> &nr,
                       const std::vector<vec2> &u, std::array<real, 6> &o) {
  ring_prep g;
  if (!prepare_ring(xv, xr, nv, nr, g))
    return false;
  const mat3 Sraw = g.P * g.W * g.P;
  const mat3 S3 = -real(0.5) * (Sraw + Sraw.transpose()) / g.A;
  mat3 G = mat3::Zero();
  mat2 U = mat2::Zero();
  // G is 3x2, accumulated in the first two columns of a 3x3 then trimmed.
  Eigen::Matrix<real, 3, 2> Gs = Eigen::Matrix<real, 3, 2>::Zero();
  for (size_t j = 0; j < xr.size(); ++j) {
    const vec3 s = g.P * (xr[j] - xv);
    Gs += s * u[j].transpose();
    U += u[j] * u[j].transpose();
  }
  const Eigen::Matrix<real, 3, 2> F = Gs * U.inverse();
  const mat2 b = F.transpose() * S3 * F;
  const mat2 C = F.transpose() * F;
  o = {real(0.5) * (b(0, 0) + b(1, 1)), real(0.5) * (b(0, 0) - b(1, 1)), b(0, 1), C(0, 0), C(1, 1), C(0, 1)};
  return true;
}

/// Exact differential of ring_shape. Returns false when the ring is degenerate.
/// Tight principal direction and the other principal curvature.
inline bool ring_principals(const vec3 &xv, const std::vector<vec3> &xr, const vec3 &nv, const std::vector<vec3> &nr,
                            const std::vector<vec2> &u, real &k_loose, vec3 &e1, vec3 &n) {
  ring_prep g;
  if (!prepare_ring(xv, xr, nv, nr, g))
    return false;
  const mat3 Sraw = g.P * g.W * g.P;
  const mat3 S3 = -real(0.5) * (Sraw + Sraw.transpose()) / g.A;
  Eigen::Matrix<real, 3, 2> Gs = Eigen::Matrix<real, 3, 2>::Zero();
  mat2 U = mat2::Zero();
  for (size_t j = 0; j < xr.size(); ++j) {
    Gs += (g.P * (xr[j] - xv)) * u[j].transpose();
    U += u[j] * u[j].transpose();
  }
  const Eigen::Matrix<real, 3, 2> F = Gs * U.inverse();
  const mat2 b = F.transpose() * S3 * F;
  const real H = real(0.5) * (b(0, 0) + b(1, 1));
  const real zr = real(0.5) * (b(0, 0) - b(1, 1));
  const real zi = b(0, 1);
  const real zabs = std::hypot(zr, zi);
  const real theta = real(0.5) * std::atan2(zi, zr);
  const real kp = H + zabs, km = H - zabs;
  const real th = std::abs(kp) >= std::abs(km) ? theta : theta + real(0.5 * M_PI);
  k_loose = std::abs(kp) >= std::abs(km) ? km : kp;
  e1 = F * vec2(std::cos(th), std::sin(th));
  const real ln = e1.norm();
  if (!(ln > real(0)))
    return false;
  e1 /= ln;
  n = g.n;
  return true;
}

inline bool ring_dir(const vec3 &xv, const std::vector<vec3> &xr, const vec3 &nv, const std::vector<vec3> &nr,
                     const std::vector<vec2> &u, const vec3 &dxv, const std::vector<vec3> &dxr, const vec3 &dnv,
                     const std::vector<vec3> &dnr, std::array<real, 6> &d) {
  ring_prep g;
  if (!prepare_ring(xv, xr, nv, nr, g))
    return false;
  const vec3 dn = (dnv - g.n * g.n.dot(dnv)) / g.nn;
  const mat3 dP = -dn * g.n.transpose() - g.n * dn.transpose();
  mat3 dW = mat3::Zero();
  real dA = 0;
  const size_t m = xr.size();
  for (size_t j = 0; j < m; ++j) {
    const size_t j1 = (j + 1) % m;
    const vec3 dej = dxr[j1] - dxr[j];
    const vec3 dc = dej.cross(g.n) + g.e[j].cross(dn);
    const vec3 dMj = real(0.5) * (dnr[j] + dnr[j1]);
    dW += dMj * g.c[j].transpose() + g.Mj[j] * dc.transpose();
    const vec3 rj = xr[j] - xv, rj1 = xr[j1] - xv;
    const vec3 drj = dxr[j] - dxv, drj1 = dxr[j1] - dxv;
    dA += real(0.5) * (dn.dot(rj.cross(rj1)) + g.n.dot(drj.cross(rj1) + rj.cross(drj1)));
  }
  const mat3 Sraw = g.P * g.W * g.P;
  const mat3 dSraw = dP * g.W * g.P + g.P * dW * g.P + g.P * g.W * dP;
  const mat3 Ssym = real(0.5) * (Sraw + Sraw.transpose());
  const mat3 dSsym = real(0.5) * (dSraw + dSraw.transpose());
  const mat3 S3 = -Ssym / g.A;
  const mat3 dS3 = -dSsym / g.A + Ssym * (dA / (g.A * g.A));
  Eigen::Matrix<real, 3, 2> Gs = Eigen::Matrix<real, 3, 2>::Zero();
  Eigen::Matrix<real, 3, 2> dGs = Eigen::Matrix<real, 3, 2>::Zero();
  mat2 U = mat2::Zero();
  for (size_t j = 0; j < m; ++j) {
    const vec3 s = g.P * (xr[j] - xv);
    const vec3 ds = g.P * (dxr[j] - dxv) + dP * (xr[j] - xv);
    Gs += s * u[j].transpose();
    dGs += ds * u[j].transpose();
    U += u[j] * u[j].transpose();
  }
  const mat2 Uinv = U.inverse();
  const Eigen::Matrix<real, 3, 2> F = Gs * Uinv;
  const Eigen::Matrix<real, 3, 2> dF = dGs * Uinv;
  const mat2 dC = dF.transpose() * F + F.transpose() * dF;
  const mat2 db = dF.transpose() * S3 * F + F.transpose() * dS3 * F + F.transpose() * S3 * dF;
  d = {real(0.5) * (db(0, 0) + db(1, 1)), real(0.5) * (db(0, 0) - db(1, 1)), db(0, 1),
       dC(0, 0), dC(1, 1), dC(0, 1)};
  return true;
}

/// Differential of the loose curvature and the tight principal direction.
inline bool loose_dir(const vec3 &xv, const std::vector<vec3> &xr, const vec3 &nv, const std::vector<vec3> &nr,
                      const std::vector<vec2> &u, const vec3 &dxv, const std::vector<vec3> &dxr, const vec3 &dnv,
                      const std::vector<vec3> &dnr, real &dk, vec3 &de1_out, vec3 &dn) {
  std::array<real, 6> sh{}, d{};
  if (!ring_shape(xv, xr, nv, nr, u, sh) || !ring_dir(xv, xr, nv, nr, u, dxv, dxr, dnv, dnr, d))
    return false;
  const real H = sh[0], zr = sh[1], zi = sh[2];
  const real zabs = std::hypot(zr, zi);
  const real dz = zabs > real(1e-12) ? (zr * d[1] + zi * d[2]) / zabs : real(0);
  const bool plus = std::abs(H + zabs) >= std::abs(H - zabs);
  dk = plus ? d[0] - dz : d[0] + dz;
  const real z2 = zr * zr + zi * zi;
  const real dth = z2 > real(1e-16) ? real(0.5) * (zr * d[2] - zi * d[1]) / z2 : real(0);
  const real theta = real(0.5) * std::atan2(zi, zr);
  const real th = plus ? theta : theta + real(0.5 * M_PI);
  // de1 from dF. Rebuild F, dF as ring_dir does.
  ring_prep g;
  if (!prepare_ring(xv, xr, nv, nr, g))
    return false;
  dn = (dnv - g.n * g.n.dot(dnv)) / g.nn;
  const mat3 dP = -dn * g.n.transpose() - g.n * dn.transpose();
  Eigen::Matrix<real, 3, 2> Gs = Eigen::Matrix<real, 3, 2>::Zero();
  Eigen::Matrix<real, 3, 2> dGs = Eigen::Matrix<real, 3, 2>::Zero();
  mat2 U = mat2::Zero();
  for (size_t j = 0; j < xr.size(); ++j) {
    const vec3 s = g.P * (xr[j] - xv);
    const vec3 ds = g.P * (dxr[j] - dxv) + dP * (xr[j] - xv);
    Gs += s * u[j].transpose();
    dGs += ds * u[j].transpose();
    U += u[j] * u[j].transpose();
  }
  const mat2 Uinv = U.inverse();
  const Eigen::Matrix<real, 3, 2> F = Gs * Uinv;
  const Eigen::Matrix<real, 3, 2> dF = dGs * Uinv;
  const vec2 e_rest(std::cos(th), std::sin(th));
  const vec2 de_rest = dth * vec2(-std::sin(th), std::cos(th));
  const vec3 raw = F * e_rest;
  const vec3 draw = dF * e_rest + F * de_rest;
  const vec3 e1 = raw / raw.norm();
  de1_out = (draw - e1 * e1.dot(draw)) / raw.norm();
  return true;
}

inline std::complex<real> z_target(std::complex<real> z0, real k0, real axis) {
  if (std::abs(z0) > real(1e-8)) {
    const std::complex<real> ehat = z0 / std::abs(z0) * std::exp(std::complex<real>(0, 2 * axis));
    return z0 + std::complex<real>(0, 1) * k0 * ehat;
  }
  return std::complex<real>(0, 1) * k0 * std::exp(std::complex<real>(0, 2 * axis));
}

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
