#ifndef GAUDI_DUCHAMP_ROD_EDGE_CCD_HPP
#define GAUDI_DUCHAMP_ROD_EDGE_CCD_HPP

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <tuple>
#include <vector>

#include "gaudi/asawa/rod/isotopy_guard.hpp"
#include "gaudi/asawa/rod/rod.hpp"
#include "gaudi/common.h"

namespace gaudi {
namespace duchamp {

using asawa::rod::segment_closest_result;
using asawa::rod::segment_segment_closest;
using asawa::rod::segment_intersects_triangle;
using asawa::rod::rod_triangle_pierces_any_edge;

struct rod_edge_item {
  int i0 = -1;
  int i1 = -1;
};

inline std::vector<rod_edge_item>
rod_extract_active_edges(const asawa::rod::rod &rod) {
  std::vector<rod_edge_item> edges;
  const int n = static_cast<int>(rod.x().size());
  edges.reserve(static_cast<size_t>(std::max(n, 0)));
  for (int i0 = 0; i0 < n; ++i0) {
    const int i1 = static_cast<int>(rod.next(asawa::rod::corner_id(i0)));
    if (i1 < 0 || i1 >= n || i1 == i0)
      continue;
    edges.push_back({i0, i1});
  }
  return edges;
}

inline bool rod_edges_share_vertex(const rod_edge_item &a,
                                   const rod_edge_item &b) {
  return a.i0 == b.i0 || a.i0 == b.i1 || a.i1 == b.i0 || a.i1 == b.i1;
}

struct rod_aabb {
  vec3 lo = vec3::Constant(std::numeric_limits<real>::infinity());
  vec3 hi = vec3::Constant(-std::numeric_limits<real>::infinity());

  void expand(const vec3 &p) {
    lo = lo.cwiseMin(p);
    hi = hi.cwiseMax(p);
  }

  void inflate(real pad) {
    lo.array() -= pad;
    hi.array() += pad;
  }

  bool overlaps(const rod_aabb &o) const {
    return (lo[0] <= o.hi[0] && hi[0] >= o.lo[0]) &&
           (lo[1] <= o.hi[1] && hi[1] >= o.lo[1]) &&
           (lo[2] <= o.hi[2] && hi[2] >= o.lo[2]);
  }
};

class rod_edge_bvh {
public:
  struct node {
    rod_aabb box;
    int left = -1;
    int right = -1;
    int start = 0;
    int count = 0;
  };

  void build(const std::vector<rod_aabb> &boxes) {
    nodes_.clear();
    indices_.clear();
    boxes_ = &boxes;
    const int n = static_cast<int>(boxes.size());
    if (n == 0)
      return;
    indices_.resize(static_cast<size_t>(n));
    std::iota(indices_.begin(), indices_.end(), 0);
    nodes_.reserve(static_cast<size_t>(2 * n));
    build_node(0, n);
  }

  template <typename Fn>
  void query(const rod_aabb &qbox, Fn &&fn) const {
    if (nodes_.empty())
      return;
    int stack[128];
    int sp = 0;
    stack[sp++] = 0;
    while (sp > 0) {
      const node &nd = nodes_[static_cast<size_t>(stack[--sp])];
      if (!nd.box.overlaps(qbox))
        continue;
      if (nd.count > 0) {
        for (int k = 0; k < nd.count; ++k) {
          const int id = indices_[static_cast<size_t>(nd.start + k)];
          if ((*boxes_)[static_cast<size_t>(id)].overlaps(qbox))
            fn(id);
        }
      } else {
        if (nd.left >= 0)
          stack[sp++] = nd.left;
        if (nd.right >= 0)
          stack[sp++] = nd.right;
      }
    }
  }

private:
  int build_node(int start, int end) {
    const int node_id = static_cast<int>(nodes_.size());
    nodes_.emplace_back();
    rod_aabb box;
    rod_aabb cbox;
    for (int i = start; i < end; ++i) {
      const rod_aabb &b = (*boxes_)[static_cast<size_t>(indices_[static_cast<size_t>(i)])];
      box.lo = box.lo.cwiseMin(b.lo);
      box.hi = box.hi.cwiseMax(b.hi);
      const vec3 c = real(0.5) * (b.lo + b.hi);
      cbox.expand(c);
    }
    nodes_[static_cast<size_t>(node_id)].box = box;

    const int count = end - start;
    if (count <= 4) {
      nodes_[static_cast<size_t>(node_id)].start = start;
      nodes_[static_cast<size_t>(node_id)].count = count;
      return node_id;
    }

    const vec3 extent = cbox.hi - cbox.lo;
    int axis = 0;
    if (extent[1] > extent[axis])
      axis = 1;
    if (extent[2] > extent[axis])
      axis = 2;

    const int mid = start + count / 2;
    if (extent[axis] > real(1e-18)) {
      std::nth_element(
          indices_.begin() + start, indices_.begin() + mid,
          indices_.begin() + end, [&](int ia, int ib) {
            const rod_aabb &ba = (*boxes_)[static_cast<size_t>(ia)];
            const rod_aabb &bb = (*boxes_)[static_cast<size_t>(ib)];
            return (ba.lo[axis] + ba.hi[axis]) < (bb.lo[axis] + bb.hi[axis]);
          });
    }

    const int l = build_node(start, mid);
    const int r = build_node(mid, end);
    nodes_[static_cast<size_t>(node_id)].left = l;
    nodes_[static_cast<size_t>(node_id)].right = r;
    return node_id;
  }

  const std::vector<rod_aabb> *boxes_ = nullptr;
  std::vector<node> nodes_;
  std::vector<int> indices_;
};

/// Certified continuous swept edge-edge TOI via separating-plane conservative
/// advancement over t in [0, t_cap]. Returns earliest t <= t_cap where
/// dist(A(t), B(t)) <= eps_tol (or conservative lower bound if stalling), or
/// +inf if strictly collision-free on [0, t_cap].
inline real edge_edge_ccd_toi(const vec3 &a0, const vec3 &a1, const vec3 &da0,
                              const vec3 &da1, const vec3 &b0, const vec3 &b1,
                              const vec3 &db0, const vec3 &db1,
                              real t_cap = real(1), real eps_tol = real(1e-9),
                              int max_iters = 256) {
  constexpr real inf = std::numeric_limits<real>::infinity();
  if (!(t_cap > real(0)))
    return inf;

  real t = real(0);
  for (int iter = 0; iter < max_iters; ++iter) {
    if (t >= t_cap)
      return inf;

    const vec3 A0 = a0 + t * da0;
    const vec3 A1 = a1 + t * da1;
    const vec3 B0 = b0 + t * db0;
    const vec3 B1 = b1 + t * db1;

    const segment_closest_result res = segment_segment_closest(A0, A1, B0, B1);
    if (res.dist <= eps_tol) {
      if (t == real(0) && res.dist > real(1e-14)) {
        const vec3 n = res.dP / res.dist;
        const real min_rel = std::min({n.dot(da0 - db0), n.dot(da0 - db1),
                                       n.dot(da1 - db0), n.dot(da1 - db1)});
        if (min_rel >= real(0))
          return inf;
      }
      return t;
    }

    const vec3 n = res.dP / res.dist;
    const real min_rel = std::min({n.dot(da0 - db0), n.dot(da0 - db1),
                                   n.dot(da1 - db0), n.dot(da1 - db1)});
    if (min_rel >= real(0))
      return inf;

    const real v_close = -min_rel;
    const real dt = ((res.dist - eps_tol) / (v_close + real(1e-15))) *
                    (real(1) - real(1e-6));
    if (t + dt >= t_cap)
      return inf;
    if (dt <= real(1e-8))
      return t;
    t += dt;
  }
  return t;
}

struct rod_edge_ccd_result {
  bool hit = false;
  real toi = std::numeric_limits<real>::infinity();
  int edge_a = -1;
  int edge_b = -1;
  int a0 = -1;
  int a1 = -1;
  int b0 = -1;
  int b1 = -1;
};

/// Exact whole-rod swept edge-edge CCD between positions x0 and x1 (t in [0, 1]).
/// Skips ONLY pairs sharing a vertex (zero chain_skip_hops, zero gate_frac).
inline rod_edge_ccd_result
rod_edge_edge_toi(const asawa::rod::rod &rod, const std::vector<vec3> &x0,
                  const std::vector<vec3> &x1, real eps_tol = real(1e-9)) {
  rod_edge_ccd_result best;
  const std::vector<rod_edge_item> edges = rod_extract_active_edges(rod);
  const int ne = static_cast<int>(edges.size());
  if (ne < 2 || x0.size() < rod.x().size() || x1.size() < rod.x().size())
    return best;

  const real pad = std::max(eps_tol, real(1e-9)) + real(1e-9);
  std::vector<rod_aabb> boxes(static_cast<size_t>(ne));
  for (int e = 0; e < ne; ++e) {
    const int i0 = edges[static_cast<size_t>(e)].i0;
    const int i1 = edges[static_cast<size_t>(e)].i1;
    rod_aabb box;
    box.expand(x0[static_cast<size_t>(i0)]);
    box.expand(x0[static_cast<size_t>(i1)]);
    box.expand(x1[static_cast<size_t>(i0)]);
    box.expand(x1[static_cast<size_t>(i1)]);
    box.inflate(pad);
    boxes[static_cast<size_t>(e)] = box;
  }

  rod_edge_bvh bvh;
  bvh.build(boxes);

  real t_cap = real(1);
  for (int ea = 0; ea < ne; ++ea) {
    const rod_edge_item &A = edges[static_cast<size_t>(ea)];
    const vec3 &a0 = x0[static_cast<size_t>(A.i0)];
    const vec3 &a1 = x0[static_cast<size_t>(A.i1)];
    const vec3 da0 = x1[static_cast<size_t>(A.i0)] - a0;
    const vec3 da1 = x1[static_cast<size_t>(A.i1)] - a1;

    bvh.query(boxes[static_cast<size_t>(ea)], [&](int eb) {
      if (eb <= ea)
        return;
      const rod_edge_item &B = edges[static_cast<size_t>(eb)];
      if (rod_edges_share_vertex(A, B))
        return;

      const vec3 &b0 = x0[static_cast<size_t>(B.i0)];
      const vec3 &b1 = x0[static_cast<size_t>(B.i1)];
      const vec3 db0 = x1[static_cast<size_t>(B.i0)] - b0;
      const vec3 db1 = x1[static_cast<size_t>(B.i1)] - b1;

      const real t = edge_edge_ccd_toi(a0, a1, da0, da1, b0, b1, db0, db1,
                                       t_cap, eps_tol);
      if (t <= t_cap && t < best.toi) {
        best.hit = true;
        best.toi = t;
        best.edge_a = ea;
        best.edge_b = eb;
        best.a0 = A.i0;
        best.a1 = A.i1;
        best.b0 = B.i0;
        best.b1 = B.i1;
        t_cap = std::min(t_cap, t);
      }
    });
  }
  return best;
}

/// Ray TOI along x(alpha) = rod.x() + alpha * dir for alpha in [0, alpha_max].
/// Returned `toi` is in `alpha` units (+inf if collision-free on [0, alpha_max]).
inline rod_edge_ccd_result
rod_edge_edge_ray_toi(const asawa::rod::rod &rod, const std::vector<vec3> &dir,
                      real alpha_max, real eps_tol = real(1e-9)) {
  rod_edge_ccd_result out;
  if (!(alpha_max > real(0)) || dir.size() < rod.x().size())
    return out;
  const std::vector<vec3> &x0 = rod.x();
  std::vector<vec3> x1(x0.size());
  for (size_t i = 0; i < x0.size(); ++i)
    x1[i] = x0[i] + alpha_max * dir[i];

  out = rod_edge_edge_toi(rod, x0, x1, eps_tol);
  if (out.hit && std::isfinite(out.toi)) {
    out.toi *= alpha_max;
  } else {
    out.hit = false;
    out.toi = std::numeric_limits<real>::infinity();
  }
  return out;
}

struct rod_contact_pair {
  int a0 = -1;
  int a1 = -1;
  int b0 = -1;
  int b1 = -1;
  real s = real(0);
  real u = real(0);
  real dist = real(0);
  vec3 n_hat = vec3::Zero(); ///< Unit normal from B toward A: (p_A - p_B) / dist
};

/// Collects all non-adjacent edge pairs with segment-segment distance < d_act.
/// Sorted deterministically by (dist, a0, b0).
inline std::vector<rod_contact_pair>
rod_near_contact_edge_pairs(const asawa::rod::rod &rod, real d_act,
                            real min_dist_eps = real(1e-12)) {
  std::vector<rod_contact_pair> out;
  if (!(d_act > min_dist_eps))
    return out;

  const std::vector<rod_edge_item> edges = rod_extract_active_edges(rod);
  const int ne = static_cast<int>(edges.size());
  if (ne < 2)
    return out;

  const auto &x = rod.x();
  const real pad = real(0.5) * d_act + real(1e-9);
  std::vector<rod_aabb> boxes(static_cast<size_t>(ne));
  for (int e = 0; e < ne; ++e) {
    const int i0 = edges[static_cast<size_t>(e)].i0;
    const int i1 = edges[static_cast<size_t>(e)].i1;
    rod_aabb box;
    box.expand(x[static_cast<size_t>(i0)]);
    box.expand(x[static_cast<size_t>(i1)]);
    box.inflate(pad);
    boxes[static_cast<size_t>(e)] = box;
  }

  rod_edge_bvh bvh;
  bvh.build(boxes);

  for (int ea = 0; ea < ne; ++ea) {
    const rod_edge_item &A = edges[static_cast<size_t>(ea)];
    const vec3 &a0 = x[static_cast<size_t>(A.i0)];
    const vec3 &a1 = x[static_cast<size_t>(A.i1)];

    bvh.query(boxes[static_cast<size_t>(ea)], [&](int eb) {
      if (eb <= ea)
        return;
      const rod_edge_item &B = edges[static_cast<size_t>(eb)];
      if (rod_edges_share_vertex(A, B))
        return;

      const segment_closest_result res = segment_segment_closest(
          a0, a1, x[static_cast<size_t>(B.i0)], x[static_cast<size_t>(B.i1)]);
      if (res.dist < d_act && res.dist > min_dist_eps) {
        rod_contact_pair cp;
        cp.a0 = A.i0;
        cp.a1 = A.i1;
        cp.b0 = B.i0;
        cp.b1 = B.i1;
        cp.s = res.s;
        cp.u = res.u;
        cp.dist = res.dist;
        cp.n_hat = res.dP / res.dist;
        out.push_back(cp);
      }
    });
  }

  std::sort(out.begin(), out.end(),
            [](const rod_contact_pair &p, const rod_contact_pair &q) {
              return std::tie(p.dist, p.a0, p.b0, p.a1, p.b1) <
                     std::tie(q.dist, q.a0, q.b0, q.a1, q.b1);
            });
  return out;
}

} // namespace duchamp
} // namespace gaudi

#endif // GAUDI_DUCHAMP_ROD_EDGE_CCD_HPP
