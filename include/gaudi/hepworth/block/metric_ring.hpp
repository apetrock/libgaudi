#ifndef GAUDI_HEPWORTH_BLOCK_METRIC_RING_HPP
#define GAUDI_HEPWORTH_BLOCK_METRIC_RING_HPP

/// One projection per ring onto a grown rest.
///
/// Material spokes come from the metric carrier. A rest map per vertex,
/// `ln G = d_g I + a_g σz + s_g σx` in the tight/loose frame, is applied as
/// `G^{1/2}` (lengths see the square root). `G` accumulates once per frame:
/// a stretch of `1 + tangent` along a direction `angle` from the tight
/// tangent and `1 + bitangent` along its bitangent, the same pair as
/// `directed_stretch`, plus `skew`. The skew is added only to the σx
/// coordinate, so it does not change the axis ratio. The stretch's own
/// aspect is the difference of the two fractions times `cos 2θ`; at 45°
/// that part is zero and the growth lies along the skew axes.
///
/// The local step is the Procrustes rotation of those grown spokes. One
/// target, so area, aspect and skew are not three rows. `shear` and
/// `axis_ratio` are untouched. Python accept:
/// scripts/sympy/cr_poisson/check_metric_ring.py.

#include "gaudi/hepworth/block/shape_objectives.hpp"
#include "gaudi/hepworth/block/shell_constraints.hpp"

#include <string>

namespace gaudi {
namespace hepworth {
namespace block {

using mat2 = Eigen::Matrix<real, 2, 2>;
using vec2 = Eigen::Matrix<real, 2, 1>;

/// One row (`w`) and the per-frame drive accumulated into `G`. `w` 0 leaves
/// the row off.
struct metric_ring_config {
  real w = 0;
  /// Radians from the tight tangent (k_hi) toward the loose one. 0 stretches
  /// `tangent` along the tight direction and `bitangent` along the loose.
  /// A winding on the torus replaces this (`loxodrome_angle`).
  real angle = 0;
  stretch_winding winding{};
  /// Extra length fraction per frame along the tangent. 0.1 means 1.1 times.
  real tangent = 0;
  /// Extra length fraction per frame along the bitangent.
  real bitangent = 0;
  /// Hencky skew added to the applied stretch per frame. Area and the axis
  /// ratio are unchanged by this term.
  real skew = 0;
  /// `G` moves toward the growth the mesh realized, then the drive is added.
  /// 0 keeps `G` and the drive stacks. 1 drops any drive the ring did not
  /// follow, so the row asks for exactly one frame of growth.
  real creep = 0;
  /// Cap on the backlog, how far `G` leads the metric the ring has realized,
  /// measured as `|(d, a, s)|`, before this frame's drive is added.
  /// 0 leaves the backlog unbounded.
  real lag = 0;
};

inline mat2 metric_hencky_exp(real d, real a, real s) {
  const real r = std::hypot(a, s);
  mat2 dev;
  dev << a, s, s, -a;
  mat2 series;
  if (!(r > real(1e-12)))
    series = mat2::Identity() + dev + real(0.5) * (dev * dev);
  else
    series = std::cosh(r) * mat2::Identity() + (std::sinh(r) / r) * dev;
  return std::exp(d) * series;
}

inline bool metric_hencky_log(const mat2 &S, real &d, real &a, real &s) {
  const mat2 H = real(0.5) * (S + S.transpose());
  const real det = H.determinant();
  if (!(det > real(0)))
    return false;
  d = real(0.5) * std::log(det);
  const mat2 S0 = H / std::exp(d);
  const mat2 dev = S0 - (real(0.5) * S0.trace()) * mat2::Identity();
  const real nrm = dev.norm();
  const real sh = nrm / std::sqrt(real(2));
  const real r = std::asinh(std::max(sh, real(0)));
  const real scale = r > real(1e-12) ? r / std::sinh(r) : real(1);
  a = scale * dev(0, 0);
  s = scale * dev(0, 1);
  return std::isfinite(d) && std::isfinite(a) && std::isfinite(s);
}

/// Amount added to stored `ln G` for one frame. Lengths are multiplied by
/// `1 + tangent` and `1 + bitangent`, so the stored log (the metric) takes
/// twice the Hencky strain of that stretch. `skew` is in the same Hencky
/// units and is written only into the σx slot.
inline vec3 metric_ring_step(real tangent, real bitangent, real angle, real skew) {
  const real lam = real(1) + tangent;
  const real mu = real(1) + bitangent;
  if (!(lam > real(1e-8)) || !(mu > real(1e-8)) || !std::isfinite(angle) || !std::isfinite(skew))
    return vec3::Zero();
  const real log_l = std::log(lam);
  const real log_m = std::log(mu);
  const real diff = log_l - log_m;
  const real c = std::cos(real(2) * angle);
  const real s = std::sin(real(2) * angle);
  return vec3(log_l + log_m, diff * c, diff * s + real(2) * skew);
}

inline bool metric_lyapunov(const mat2 &M, const mat2 &C, mat2 &S) {
  Eigen::Matrix<real, 3, 3> A;
  A << real(2) * M(0, 0), real(2) * M(0, 1), real(0), real(0), real(2) * M(0, 1), real(2) * M(1, 1),
      M(0, 1), M(0, 0) + M(1, 1), M(0, 1);
  Eigen::Matrix<real, 3, 1> rhs;
  rhs << C(0, 0), C(1, 1), C(0, 1);
  const Eigen::Matrix<real, 3, 1> x = A.fullPivLu().solve(rhs);
  if (!x.allFinite())
    return false;
  S << x[0], x[1], x[1], x[2];
  return true;
}

/// Spoke ARAP onto `R G^{1/2}` applied to the carrier spokes. Rotation is
/// the only free variable.
class metric_ring_row : public block_constraint {
public:
  DEFINE_CREATE_FUNC(metric_ring_row)

  metric_ring_row(std::vector<index_t> ids, std::vector<real> edge_weights, const std::vector<vec3> &x_rest,
                  vec3 g, real w, std::vector<sim_block::ptr> blocks, const std::vector<vertex_chart> *charts)
      : block_constraint(std::move(ids), w, std::move(blocks)), _edge_weights(std::move(edge_weights)),
        _charts(charts), _g(g) {
    _d0.resize(_edge_weights.size());
    if (!_ids.empty())
      for (size_t k = 0; k < _edge_weights.size(); ++k)
        _d0[k] = x_rest[static_cast<size_t>(_ids[k + 1])] - x_rest[static_cast<size_t>(_ids[0])];
    _rest_initialized = true;
  }

  std::string name() override { return "metric_ring"; }

  void project(const vecX &q, vecX &p) override {
    const size_t n = std::min(_edge_weights.size(), _d0.size());
    if (_blocks.empty() || !_blocks[0] || _ids.empty() || !n)
      return;
    const vec3 q0 = _blocks[0]->get_vec3(_ids[0], q);
    std::vector<vec3> live(n);
    for (size_t k = 0; k < n; ++k)
      live[k] = _blocks[0]->get_vec3(_ids[k + 1], q) - q0;
    std::vector<vec3> goal(n);
    if (!grown_spokes(goal)) {
      for (size_t k = 0; k < n; ++k)
        p.block(_id0 + static_cast<index_t>(3 * k), 0, 3, 1) = _w * _edge_weights[k] * live[k];
      return;
    }
    mat3 M = mat3::Zero();
    for (size_t k = 0; k < n; ++k)
      M += (_edge_weights[k] * _edge_weights[k]) * live[k] * goal[k].transpose();
    const mat3 R = polar_rotation(M);
    for (size_t k = 0; k < n; ++k)
      p.block(_id0 + static_cast<index_t>(3 * k), 0, 3, 1) = _w * _edge_weights[k] * (R * goal[k]);
  }

  void fill_A(index_t &id0, std::vector<trip> &triplets) override {
    _id0 = id0;
    if (_blocks.empty() || !_blocks[0] || _ids.empty())
      return;
    const index_t ii = _blocks[0]->get_offset_idx(_ids[0]);
    for (size_t k = 0; k < _edge_weights.size(); ++k) {
      const real wk = _edge_weights[k];
      const index_t jj = _blocks[0]->get_offset_idx(_ids[k + 1]);
      for (int ax = 0; ax < 3; ++ax) {
        triplets.push_back(trip(id0 + ax, ii + ax, -_w * wk));
        triplets.push_back(trip(id0 + ax, jj + ax, _w * wk));
      }
      id0 += 3;
    }
  }

  /// `ln U_e` of `live` against this ring's grown rest. Twice this is the
  /// metric the ring realized on top of `G`.
  bool elastic(const std::vector<vec3> &live, real &d, real &a, real &s) const {
    std::vector<vec3> grown;
    vec3 u, v;
    std::vector<vec2> tang;
    if (!grown_frame(grown, u, v, tang))
      return false;
    const size_t n = live.size();
    mat2 moment = mat2::Zero();
    mat2 cross = mat2::Zero();
    for (size_t k = 0; k < n; ++k) {
      const real wk = _edge_weights[k] * _edge_weights[k];
      const vec2 r2(live[k].dot(u), live[k].dot(v));
      moment += wk * (tang[k] * tang[k].transpose());
      cross += wk * (r2 * tang[k].transpose());
    }
    mat2 S;
    if (!metric_lyapunov(moment, cross + cross.transpose(), S))
      return false;
    S = real(0.5) * (S + S.transpose());
    Eigen::SelfAdjointEigenSolver<mat2> es(S);
    if (es.info() != Eigen::Success)
      return false;
    const vec2 ev = es.eigenvalues().cwiseMax(real(1e-8));
    S = es.eigenvectors() * ev.asDiagonal() * es.eigenvectors().transpose();
    return metric_hencky_log(S, d, a, s);
  }

private:
  bool frame(vec3 &u, vec3 &v) const {
    shape_w W;
    vec3 T, B, N;
    if (!vertex_chart_at(_charts, _ids[0], W, T, B, N))
      return false;
    const shape_w axes = shape_with_axes(W);
    if (!axes.ok)
      return false;
    const monge_axes ax = monge_axes_of(axes);
    u = ax.hx * T + ax.hy * B;
    v = ax.lx * T + ax.ly * B;
    N.normalize();
    u -= N * u.dot(N);
    v -= N * v.dot(N);
    if (!(u.squaredNorm() > real(1e-16)) || !(v.squaredNorm() > real(1e-16)))
      return false;
    u.normalize();
    v = v - u * v.dot(u);
    if (!(v.squaredNorm() > real(1e-16)))
      return false;
    v.normalize();
    return true;
  }

  bool grown_frame(std::vector<vec3> &grown, vec3 &u, vec3 &v, std::vector<vec2> &tang) const {
    const size_t n = _d0.size();
    grown.assign(n, vec3::Zero());
    tang.resize(n);
    if (!frame(u, v))
      return false;
    const mat2 G = metric_hencky_exp(real(0.5) * _g[0], real(0.5) * _g[1], real(0.5) * _g[2]);
    for (size_t k = 0; k < n; ++k) {
      const vec2 uv(_d0[k].dot(u), _d0[k].dot(v));
      const vec3 normal = _d0[k] - uv[0] * u - uv[1] * v;
      tang[k] = G * uv;
      grown[k] = tang[k][0] * u + tang[k][1] * v + normal;
    }
    return true;
  }

  bool grown_spokes(std::vector<vec3> &grown) const {
    vec3 u, v;
    std::vector<vec2> tang;
    return grown_frame(grown, u, v, tang);
  }

  std::vector<real> _edge_weights;
  std::vector<vec3> _d0;
  const std::vector<vertex_chart> *_charts = nullptr;
  vec3 _g = vec3::Zero();
};

} // namespace block
} // namespace hepworth
} // namespace gaudi

#endif
