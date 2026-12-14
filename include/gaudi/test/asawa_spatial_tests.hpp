#ifndef GAUDI_TEST_ASAWA_SPATIAL_TESTS_HPP
#define GAUDI_TEST_ASAWA_SPATIAL_TESTS_HPP

#include "gaudi/asawa/rod/dynamic.hpp"
#include "gaudi/asawa/shell/asset_loader.hpp"
#include "gaudi/asawa/shell/dynamic.hpp"
#include "gaudi/calder/integrators.hpp"
#include "gaudi/glue/asawa_arp_spatial.hpp"
#include "gaudi/glue/calder_arp_tree.hpp"
#include "gaudi/glue/hepworth_arp_ray.hpp"
#include "gaudi/hepworth/constraints/slab/slab_pierce_stencil.hpp"
#include "gaudi/test/test.hpp"
#include "gaudi/vec_addendum.h"

#include <algorithm>
#include <atomic>
#include <vector>

namespace gaudi {
namespace test {

namespace asawa_spatial_test_detail {

/// Pure header-only custom `asawa::proximity_index` backend with zero `arp`
/// dependency. Proves consumers can swap in arbitrary backends (e.g. a future
/// Rust FFI crate or mock) at runtime.
class header_only_edge_scan final : public asawa::proximity_index {
public:
  void update(const std::vector<vec3> &vertices,
              const std::vector<index_t> &adjacency) override {
    verts_ = vertices;
    adj_ = adjacency;
    ++update_calls;
  }

  std::vector<index_t> find_point_neighbors(const vec3 &p,
                                            real tol) const override {
    ++point_queries;
    std::vector<index_t> out;
    const size_t n = adj_.size() / 2;
    for (size_t i = 0; i < n; ++i) {
      const vec3 &x0 = verts_[static_cast<size_t>(adj_[2 * i + 0])];
      const vec3 &x1 = verts_[static_cast<size_t>(adj_[2 * i + 1])];
      const vec3 e = x1 - x0;
      const real e2 = e.squaredNorm();
      const real t =
          (e2 > real(1e-24)) ? std::clamp((p - x0).dot(e) / e2, real(0), real(1)) : real(0);
      const real d = (p - (x0 + t * e)).norm();
      if (d < tol)
        out.push_back(static_cast<index_t>(i));
    }
    return out;
  }

  std::vector<index_t> find_edge_neighbors(const vec3 &a, const vec3 &b,
                                           real tol) const override {
    ++edge_queries;
    std::vector<index_t> out;
    const size_t n = adj_.size() / 2;
    for (size_t i = 0; i < n; ++i) {
      const vec3 &x0 = verts_[static_cast<size_t>(adj_[2 * i + 0])];
      const vec3 &x1 = verts_[static_cast<size_t>(adj_[2 * i + 1])];
      const auto dist = va::distance_Segment_Segment(a, b, x0, x1);
      if (dist[0] < tol)
        out.push_back(static_cast<index_t>(i));
    }
    return out;
  }

  mutable std::atomic<int> update_calls{0};
  mutable std::atomic<int> point_queries{0};
  mutable std::atomic<int> edge_queries{0};

private:
  std::vector<vec3> verts_;
  std::vector<index_t> adj_;
};

inline std::vector<std::array<index_t, 2>>
sorted_pairs(std::vector<std::array<index_t, 2>> pairs) {
  std::sort(pairs.begin(), pairs.end());
  return pairs;
}

} // namespace asawa_spatial_test_detail

GAUDI_TEST(asawa_shell_dynamic_swappable_backends) {
  auto M = asawa::shell::load_tet();
  GAUDI_ASSERT(M != nullptr);

  auto x_datum = static_pointer_cast<asawa::vec3_datum>(M->get_datum(0));
  const std::vector<vec3> x_mesh = x_datum->data();
  const std::vector<index_t> face_verts_m = M->get_face_vert_ids(true);

  const vec3 v0 = x_mesh[face_verts_m[0]];
  const vec3 v1 = x_mesh[face_verts_m[1]];
  const vec3 v2 = x_mesh[face_verts_m[2]];
  const vec3 c = (v0 + v1 + v2) / real(3.0);
  const vec3 n = (v1 - v0).cross(v2 - v0).normalized();

  std::vector<vec3> x_t = x_mesh;
  const index_t q_vert = 0;
  x_t[q_vert] = c + real(0.05) * n;

  const std::vector<index_t> verts_t = {q_vert};
  const std::vector<index_t> verts_map_t = {q_vert};
  const real tol = real(1.0);

  auto dyn_default = asawa::shell::dynamic::create(M, 0.25, 2.0, 0.05);
  const auto ref_hits =
      dyn_default->get_pnt_tri_collisions(verts_t, verts_map_t, x_t, *M, tol);
  GAUDI_ASSERT(ref_hits.size() == 1);
  GAUDI_EXPECT(ref_hits[0][1] >= 0);

  for (glue::asawa_arp_backend backend :
       {glue::asawa_arp_backend::morton_bvh, glue::asawa_arp_backend::aabb_tree,
        glue::asawa_arp_backend::brute_force}) {
    auto dyn = asawa::shell::dynamic::create(
        M, 0.25, 2.0, 0.05, glue::make_asawa_arp_edge_index(backend),
        glue::make_asawa_arp_face_index(backend));
    const auto hits =
        dyn->get_pnt_tri_collisions(verts_t, verts_map_t, x_t, *M, tol);
    GAUDI_ASSERT(hits.size() == 1);
    GAUDI_EXPECT(hits[0][0] == ref_hits[0][0]);
    GAUDI_EXPECT(hits[0][1] == ref_hits[0][1]);
  }
}

GAUDI_TEST(asawa_rod_dynamic_swappable_backends_and_custom_mock) {
  auto make_rod = []() {
    auto rod = asawa::rod::rod::create();
    rod->insert_strand({vec3(0.0, 0.0, 0.0), vec3(1.0, 0.0, 0.0)}, false);
    rod->insert_strand({vec3(0.5, 0.1, -0.2), vec3(0.5, 0.1, 0.2)}, false);
    rod->set_radius(0.4);
    return rod;
  };

  auto rod_ref = make_rod();
  auto dyn_ref = asawa::rod::dynamic::create(rod_ref, 0.25, 2.0, 0.0);
  const auto ref_pairs =
      asawa_spatial_test_detail::sorted_pairs(dyn_ref->get_internal_collisions(1.0));
  GAUDI_ASSERT(!ref_pairs.empty());

  for (glue::asawa_arp_backend backend :
       {glue::asawa_arp_backend::morton_bvh, glue::asawa_arp_backend::aabb_tree,
        glue::asawa_arp_backend::brute_force}) {
    auto rod = make_rod();
    auto dyn = asawa::rod::dynamic::create(
        rod, 0.25, 2.0, 0.0, glue::make_asawa_arp_edge_index(backend));
    const auto pairs =
        asawa_spatial_test_detail::sorted_pairs(dyn->get_internal_collisions(1.0));
    GAUDI_EXPECT(pairs == ref_pairs);
  }

  // Inject pure header-only custom backend (zero arp usage) and verify both
  // exact result parity and invocation counts.
  auto custom = std::make_shared<asawa_spatial_test_detail::header_only_edge_scan>();
  auto rod_custom = make_rod();
  auto dyn_custom =
      asawa::rod::dynamic::create(rod_custom, 0.25, 2.0, 0.0, custom);
  GAUDI_EXPECT(custom->update_calls.load() == 1);

  const auto custom_pairs =
      asawa_spatial_test_detail::sorted_pairs(dyn_custom->get_internal_collisions(1.0));
  GAUDI_EXPECT(custom_pairs == ref_pairs);
  GAUDI_EXPECT(custom->edge_queries.load() > 0);

  const std::vector<vec3> pts = {vec3(0.5, 0.05, 0.0)};
  const std::vector<index_t> pids = {0};
  const auto pt_hits = dyn_custom->get_vert_collisions(pids, pts, 0.25);
  GAUDI_EXPECT(!pt_hits.empty());
  GAUDI_EXPECT(custom->point_queries.load() == 1);
}

GAUDI_TEST(hepworth_ray_index_swappable_backends) {
  auto M = asawa::shell::load_sphere();
  GAUDI_ASSERT(M != nullptr);
  const std::vector<vec3> &x = asawa::const_get_vec_data(*M, 0);
  const std::vector<index_t> face_map = M->get_face_map(true);
  const real avg = asawa::shell::avg_length(*M, x);
  const hepworth::block::slab_pierce_config cfg;

  auto ref_tree = hepworth::block::make_shell_face_bvh(*M, x);
  GAUDI_ASSERT(ref_tree != nullptr);
  const auto ref_res = hepworth::block::build_slab_pierce_stencil(
      *M, asawa::shell::vert_id(0), x, *ref_tree, face_map, cfg, avg);
  GAUDI_ASSERT(ref_res.stencil.has_slab);

  for (glue::hepworth_arp_ray_backend backend :
       {glue::hepworth_arp_ray_backend::morton_bvh,
        glue::hepworth_arp_ray_backend::aabb_tree,
        glue::hepworth_arp_ray_backend::brute_force}) {
    auto tree = hepworth::block::make_shell_face_bvh(
        *M, x, glue::make_hepworth_arp_triangle_ray_index(backend));
    const auto res = hepworth::block::build_slab_pierce_stencil(
        *M, asawa::shell::vert_id(0), x, *tree, face_map, cfg, avg);
    GAUDI_EXPECT(res.stencil.has_slab);
    GAUDI_EXPECT(res.hit_face >= 0);
    GAUDI_EXPECT(res.stencil.pierce_foot == ref_res.stencil.pierce_foot);
    GAUDI_EXPECT(std::abs(res.ray_t - ref_res.ray_t) < real(1e-9));
  }
}

GAUDI_TEST(calder_bvh_swappable_backends_fast_winding) {
  auto M = asawa::shell::load_sphere();
  GAUDI_ASSERT(M != nullptr);
  const std::vector<vec3> &x = asawa::const_get_vec_data(*M, 0);
  const std::vector<index_t> face_verts = M->get_face_vert_ids(true);

  const std::vector<vec3> pov = {
      vec3(0.0, 0.0, 0.0),
      vec3(0.2, -0.1, 0.15),
      vec3(3.0, 0.0, 0.0),
  };

  auto ref_tree = calder::T3::create(face_verts, x, 16);
  // bh_eps <= 0 evaluates exact leaves-only solid angle across every backend.
  const auto w_ref = calder::fast_winding(ref_tree, pov, real(1), real(0));
  GAUDI_ASSERT(w_ref.size() == pov.size());
  GAUDI_EXPECT(std::abs(w_ref[0] - real(1.0)) < real(1e-2));
  GAUDI_EXPECT(std::abs(w_ref[2]) < real(1e-2));

  for (glue::calder_arp_bvh_backend backend :
       {glue::calder_arp_bvh_backend::morton_bvh,
        glue::calder_arp_bvh_backend::aabb_tree}) {
    auto tree = glue::make_calder_arp_tree<3>(face_verts, x, backend);
    const auto w_exact = calder::fast_winding(tree, pov, real(1), real(0));
    const auto w_bh = calder::fast_winding(tree, pov, real(1), real(0.25));
    for (size_t i = 0; i < pov.size(); ++i) {
      GAUDI_EXPECT(std::abs(w_exact[i] - w_ref[i]) < real(1e-10));
      GAUDI_EXPECT(std::abs(w_bh[i] - w_ref[i]) < real(5e-2));
    }
  }
}

} // namespace test
} // namespace gaudi

#endif // GAUDI_TEST_ASAWA_SPATIAL_TESTS_HPP
