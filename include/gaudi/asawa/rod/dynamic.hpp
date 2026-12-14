#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

#include "gaudi/common.h"
#include "gaudi/vec_addendum.h"

#include "rod.hpp"
#include "isotopy_guard.hpp"

// #include "subdivide.hpp"

#include "gaudi/asawa/spatial_index.hpp"
#include "gaudi/geometry_logger.hpp"
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <limits>
#include <memory>
#include <optional>
#include <set>
#include <type_traits>
#include <utility>
#include <vector>

#ifndef __ASAWA_DYNAMIC_ROD__
#define __ASAWA_DYNAMIC_ROD__

namespace gaudi {
namespace asawa {
namespace rod {
// this is ugly, but we have to do it this way, with two lists because
// the callback on the data
real vert_line(const index_t &idT, //
               const std::vector<index_t> &t_inds,
               const vector<vec3> &t_x, //
               const index_t &idS,      //
               const std::vector<index_t> &s_inds, const vector<vec3> &s_x) {

  const vec3 &xA = t_x[t_inds[idT]];

  const vec3 &xB0 = s_x[s_inds[2 * idS + 0]];
  const vec3 &xB1 = s_x[s_inds[2 * idS + 1]];
  real d = va::distance_from_line(xB0, xB1, xA);
  return d;
};

// this is ugly, but we have to do it this way, with two lists because
// the callback on the data
real line_line(const index_t &idT, //
               const std::vector<index_t> &t_inds,
               const vector<vec3> &t_x, //
               const index_t &idS,      //
               const std::vector<index_t> &s_inds, const vector<vec3> &s_x) {

  if (t_inds[2 * idT + 0] == s_inds[2 * idS + 0])
    return std::numeric_limits<real>::max();
  if (t_inds[2 * idT + 1] == s_inds[2 * idS + 1])
    return std::numeric_limits<real>::max();

  if (t_inds[2 * idT + 1] == s_inds[2 * idS + 0])
    return std::numeric_limits<real>::max();
  if (t_inds[2 * idT + 0] == s_inds[2 * idS + 1])
    return std::numeric_limits<real>::max();
  //  std::cout << t_inds[2 * idT + 0] << " " << t_inds[2 * idT + 1] << "-"
  //            << t_inds[2 * idS + 0] << " " << t_inds[2 * idS + 1] <<
  //            std::endl;
  const vec3 &xA0 = t_x[t_inds[2 * idT + 0]];
  const vec3 &xA1 = t_x[t_inds[2 * idT + 1]];

  const vec3 &xB0 = s_x[s_inds[2 * idS + 0]];
  const vec3 &xB1 = s_x[s_inds[2 * idS + 1]];

  std::array<real, 3> d = va::distance_Segment_Segment(xA0, xA1, xB0, xB1);
  real s = d[1];
  real t = d[2];

  vec3 xA = va::mix(s, xA0, xA1);
  vec3 xB = va::mix(t, xB0, xB1);
  vec3 dA = (xA1 - xA0).normalized();
  vec3 dB = (xB1 - xB0).normalized();

  vec3 xAB = (xB - xA).normalized();
  // geometry_logger::line(xA, xB, vec4(1.0, 1.0, 1.0, 1.0));
  /*
    real s = d[1];
    real t = d[2];
    vec3 xA = (1.0 - s) * xA0 + s * xA1;
    vec3 xB = (1.0 - t) * xB0 + t * xB1;

    vec3 dAB = (xA - xB).normalized();
  */
  /*
  if (abs(dA.dot(xAB)) > 0.95)
    return std::numeric_limits<real>::infinity();
  if (abs(dB.dot(xAB)) > 0.95)
    return std::numeric_limits<real>::infinity();
   */
  if (abs(dA.dot(xAB)) > 0.35)
    return std::numeric_limits<real>::max();
  if (abs(dB.dot(xAB)) > 0.35)
    return std::numeric_limits<real>::max();
  return d[0];
};

class dynamic {
public:
  typedef std::shared_ptr<dynamic> ptr;

  using data_type = std::vector<vec3>;
  using edge_index_type = std::vector<index_t>;
  using permutation_index_type = std::vector<index_t>;
  using edge_view_type = adjacency_view<data_type, edge_index_type>;
  // Use permuted_simplex_view for tuple-based access
  using permuted_edge_view_type =
      permuted_simplex_view<2, data_type, edge_index_type>;

  template <typename A> using edge_slice = slice<2, A>;
  template <typename A> using point_slice = slice<1, A>;

  static ptr create(rod::ptr R, real Cc, real Cs, real Cm,
                    proximity_index::ptr edge_index = nullptr) {
    ptr Rd = std::make_shared<dynamic>(R, Cc, Cs, Cm, std::move(edge_index));
    return Rd;
  }

  dynamic(rod::ptr R, real Cc, real Cs, real Cm,
          proximity_index::ptr edge_index = nullptr)
      : __R(R), edge_index_(std::move(edge_index)), _Cc(Cc), _Cs(Cs), _Cm(Cm) {
    update_tree();
  }

  void set_spatial_index(proximity_index::ptr edge_index) {
    edge_index_ = std::move(edge_index);
    update_tree();
  }

  void set_collapse_threshold(real Cc) { _Cc = Cc; }
  void set_stretch_threshold(real Cs) { _Cs = Cs; }
  void set_bridge_threshold(real Cm) { _Cm = Cm; }

  void split_edge(CornerId c00) {
    CornerId c10 = __R->next(c00);
    CornerId c11 = __R->next(c10);
    CornerId c01 = __R->prev(c00);
    CornerId cnew = __R->insert_edge();
    __R->link(c00, cnew);
    __R->link(cnew, c10);

    for (auto &d : __R->get_data()) {
      d->rod_split(*__R, c01, c00, c10, c11, cnew);
    }
  }

  void collapse_edge(CornerId c00) {
    CornerId c10 = __R->next(c00);
    CornerId c11 = __R->next(c10);
    CornerId c01 = __R->prev(c00);
    if (c10 < -1)
      return;
    __R->link(c01, c10);
    __R->set_next(c00, corner_id(-1));
    __R->set_prev(c00, corner_id(-1));

    for (auto &d : __R->get_data()) {
      d->rod_collapse(*__R, c01, c00, c10, c11);
    }
  }

#if 1
  template <Vec3View PTYPE>
  vector<std::array<index_t, 2>> get_collisions(PTYPE edges_B, real tol) {
    int num_edges = edges_B.size() / 2;
    std::vector<std::vector<std::array<index_t, 2>>> per_edge(num_edges);

#pragma omp parallel for
    for (int k = 0; k < num_edges; k++) {
      const edge_slice<PTYPE> edge(edges_B, k);
      int kk = edges_B.get_index(k);
      std::vector<index_t> neighbors =
          edge_index_->find_edge_neighbors(edge[0], edge[1], tol);
      if (neighbors.empty()) {
        // Emit a sentinel so every query edge has at least one result slot;
        // downstream wrappers filter on negative ids.
        per_edge[k].push_back({-1, -1});
      } else {
        for (index_t neighbor : neighbors) {
          per_edge[k].push_back({kk, neighbor});
        }
      }
    }

    std::vector<std::array<index_t, 2>> collected;
    for (auto &pairs : per_edge) {
      collected.insert(collected.end(), pairs.begin(), pairs.end());
    }
    return collected;
  }

  vector<std::array<index_t, 4>>
  get_collisions(const std::vector<index_t> &edge_verts_B,
                 const std::vector<vec3> &x_B, real tol) {
    edge_view_type edge_view(const_cast<std::vector<vec3> &>(x_B),
                             const_cast<std::vector<index_t> &>(edge_verts_B));
    std::vector<std::array<index_t, 2>> raw = get_collisions(edge_view, tol);
    std::vector<std::array<index_t, 4>> out;
    out.reserve(raw.size());
    for (const auto &collision : raw) {
      if (collision[0] < 0 || collision[1] < 0)
        continue;
      std::array<index_t, 2> rod_ids = get_edge_ids(collision[1]);
      out.push_back({edge_verts_B[2 * collision[0] + 0],
                     edge_verts_B[2 * collision[0] + 1], rod_ids[0],
                     rod_ids[1]});
    }
    return out;
  }
#endif

#if 1
  template <Vec3View PTYPE>
  vector<std::array<index_t, 2>> get_vert_collisions(PTYPE points_B, real tol) {
    int num_points = points_B.size();
    std::vector<std::vector<std::array<index_t, 2>>> per_point(num_points);

#pragma omp parallel for
    for (int k = 0; k < num_points; k++) {
      const point_slice<PTYPE> point(points_B, k);
      std::vector<index_t> neighbors =
          edge_index_->find_point_neighbors(point[0], tol);
      if (neighbors.empty()) {
        // Emit a sentinel so every query point has at least one result slot;
        // downstream wrappers filter on negative ids.
        per_point[k].push_back({-1, -1});
      } else {
        for (index_t neighbor : neighbors) {
          per_point[k].push_back({k, neighbor});
        }
      }
    }

    std::vector<std::array<index_t, 2>> collected;
    for (auto &pairs : per_point) {
      collected.insert(collected.end(), pairs.begin(), pairs.end());
    }
    return collected;
  }

  vector<std::array<index_t, 3>>
  get_vert_collisions(const std::vector<index_t> &point_ids,
                      const std::vector<vec3> &x_B, real tol) {
    adjacency_view<std::vector<vec3>, std::vector<index_t>> point_view(
        const_cast<std::vector<vec3> &>(x_B),
        const_cast<std::vector<index_t> &>(point_ids));
    std::vector<std::array<index_t, 2>> raw =
        get_vert_collisions(point_view, tol);
    std::vector<std::array<index_t, 3>> out;
    out.reserve(raw.size());
    for (const auto &collision : raw) {
      if (collision[0] < 0 || collision[1] < 0)
        continue;
      std::array<index_t, 2> rod_ids = get_edge_ids(collision[1]);
      out.push_back({point_ids[collision[0]], rod_ids[0], rod_ids[1]});
    }
    return out;
  }
#endif

  std::array<vec3, 2> get_edge_verts(index_t edge_id) {
    rod &R = *__R;
    if (edge_verts_.empty()) {
      edge_verts_ = R.get_edge_vert_ids();
    }
    return {R.x()[edge_verts_[2 * edge_id + 0]],
            R.x()[edge_verts_[2 * edge_id + 1]]};
  }

  std::array<index_t, 2> get_edge_ids(const index_t &i) {
    if (edge_verts_.empty()) {
      edge_verts_ = __R->get_edge_vert_ids();
    }
    return {edge_verts_[static_cast<size_t>(2 * i + 0)],
            edge_verts_[static_cast<size_t>(2 * i + 1)]};
  }

  std::array<index_t, 4> get_collision_ids(const std::array<index_t, 2> &edge_ids) {
    if (edge_ids[0] < 0 || edge_ids[1] < 0) {
      return {-1, -1, -1, -1};
    }
    const std::array<index_t, 2> &id0 = get_edge_ids(edge_ids[0]);
    const std::array<index_t, 2> &id1 = get_edge_ids(edge_ids[1]);
    return {id0[0], id0[1], id1[0], id1[1]};
  }

#if 1
  vector<std::array<index_t, 2>>
  get_internal_collisions(const real &offset = 1.0) {
    rod &R = *__R;
    std::vector<vec3> &x = R.x();
    const std::vector<index_t> &edge_verts = R.get_edge_vert_ids();
    edge_view_type edges(x, edge_verts);
    // Search out to the rest gap `offset * R._r`. Half of that misses pairs
    // that are already inside the separation the constraint is supposed to hold.
    std::vector<std::array<index_t, 2>> raw =
        get_collisions(edges, offset * R._r);

    std::vector<std::array<index_t, 2>> collisions;
    collisions.reserve(raw.size());
    for (auto &c : raw) {
      if (c[0] == c[1])
        continue;
      if (c[0] > c[1])
        continue;
      collisions.push_back(c);
    }
    return collisions;
  }
#endif


  void step() {

    for (int i = 0; i < __R->corner_count(); i++) {
      CornerId ci = corner_id(i);
      CornerId jn = __R->next(ci);
      CornerId jp = __R->prev(ci);
      if (jn < 0 || jp < 0)
        continue;
      vec3 q0 = __R->x()[i];
      vec3 q1 = __R->x()[jn];
      real l = (q1 - q0).norm();
      if (l > _Cs) {
        split_edge(ci);
        const CornerId cnew = __R->next(ci);
        if (cnew >= 0 && jn >= 0 && cnew != ci && cnew != jn) {
          const int excl[3] = {static_cast<int>(ci), static_cast<int>(cnew),
                               static_cast<int>(jn)};
          if (rod_triangle_pierces_any_edge(*__R, __R->x()[ci], __R->x()[cnew],
                                            __R->x()[jn], excl, 3)) {
            __R->x()[cnew] = real(0.5) * (__R->x()[ci] + __R->x()[jn]);
          }
        }
      }
      //std::cout << l << " " << _Cc << std::endl;
      if (l < _Cc && jp > -1) {
        const CornerId jnn = __R->next(jn);
        const CornerId jpp = __R->prev(jp);
        const bool loop_ok =
            (jnn >= 0 && jpp >= 0 && jnn != jp && jnn != ci && jpp != jn);
        bool safe_collapse = loop_ok;
        if (safe_collapse) {
          const vec3 &xp = __R->x()[jp];
          const vec3 &xc = __R->x()[ci];
          const vec3 &xn = __R->x()[jn];
          const vec3 x_mid = real(0.5) * (xp + xn);
          const int excl1[3] = {static_cast<int>(jp), static_cast<int>(ci),
                                static_cast<int>(jn)};
          if (rod_triangle_pierces_any_edge(*__R, xp, xc, xn, excl1, 3)) {
            safe_collapse = false;
          } else {
            const int excl2[4] = {static_cast<int>(jp), static_cast<int>(ci),
                                  static_cast<int>(jn), static_cast<int>(jnn)};
            if (rod_triangle_pierces_any_edge(*__R, xn, x_mid, __R->x()[jnn],
                                              excl2, 4)) {
              safe_collapse = false;
            } else {
              const real min_clear =
                  std::max(real(0.75) * __R->_r, real(0.25) * l);
              if (!rod_collapse_preserves_clearance(*__R, xp, xc, xn,
                                                    __R->x()[jnn], x_mid, excl2,
                                                    4, min_clear)) {
                safe_collapse = false;
              }
            }
          }
        }
        if (safe_collapse) {
          collapse_edge(ci);
        }
      }
    }
    __R->pack();
    __R->update_mass();
    __R->update_lengths();
    update_tree();
  }

  void update_tree() {
    edge_verts_ = __R->get_edge_vert_ids();
    if (!edge_index_)
      edge_index_ = make_default_edge_index();
    edge_index_->update(__R->x(), edge_verts_);
  }

  rod::ptr __R;
  std::vector<index_t> edge_verts_;
  proximity_index::ptr edge_index_;
  real _Cc, _Cs, _Cm; // collapse, stretch, bridge
};
} // namespace rod
} // namespace asawa
} // namespace gaudi

#endif
