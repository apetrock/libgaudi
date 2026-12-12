#ifndef __GAUDI_TEST_ROD_FORCE_GRAPH_TESTS_HPP__
#define __GAUDI_TEST_ROD_FORCE_GRAPH_TESTS_HPP__

#include <memory>
#include <vector>

#include "gaudi/asawa/rod/rod.hpp"
#include "gaudi/hepworth/block/solver_composition.hpp"
#include "gaudi/hepworth/blocks/rod_position_block.hpp"
#include "gaudi/hepworth/blocks/rod_quaternion_block.hpp"
#include "gaudi/hepworth/constraints/bundles.hpp"
#include "gaudi/hepworth/nodes/solver_builder.hpp"
#include "gaudi/test/test.hpp"

namespace gaudi {
namespace test {

namespace {

inline std::vector<vec3> make_force_loop_points() {
  std::vector<vec3> points;
  const int N = 32;
  for (int i = 0; i < N; ++i) {
    const real t = 2.0 * M_PI * real(i) / real(N);
    points.emplace_back(cos(t), sin(t), 0.0);
  }
  return points;
}

} // namespace

GAUDI_TEST(rod_with_force_solver_step) {
  auto R = asawa::rod::rod::create(make_force_loop_points());
  const real lavg = R->lavg();
  auto Rd = asawa::rod::dynamic::create(R, 0.25 * lavg, 2.5 * lavg, 0.25 * lavg);
  auto rod_pos = std::make_shared<hepworth::block::rod_position_block>(R, Rd);
  auto rod_quat = std::make_shared<hepworth::block::rod_quaternion_block>(R, Rd);

  rod_pos->with_force([&]() {
    std::vector<vec3> f(R->v().size(), vec3(0.01, 0.02, 0.0));
    return f;
  });

  auto config =
      hepworth::block::block_solver_builder<hepworth::block::rod_position_block,
                                           hepworth::block::rod_quaternion_block>::create()
          .with_blocks(rod_pos, rod_quat)
          .with_bundle(hepworth::block::make_rod_physics_bundle<0, 1>(R, Rd, 1e-1, 1e-1, 1.0))
          .dt(0.05)
          .damping(1.0)
          .iterations(2)
          .build();

  hepworth::block::projection_solver solver;
  const vec3 x0 = R->x()[0];
  hepworth::block::run_solver_step(config, solver);
  GAUDI_ASSERT((R->x()[0] - x0).norm() > 1e-12 || R->v()[0].norm() > 1e-12);
}

GAUDI_TEST(rod_with_force_external_force_drives_motion) {
  auto R = asawa::rod::rod::create(make_force_loop_points());
  const real lavg = R->lavg();
  auto Rd = asawa::rod::dynamic::create(R, 0.25 * lavg, 2.5 * lavg, 0.25 * lavg);
  auto rod_pos = std::make_shared<hepworth::block::rod_position_block>(R, Rd);
  auto rod_quat = std::make_shared<hepworth::block::rod_quaternion_block>(R, Rd);

  const vec3 force(1.0, 0.0, 0.0);
  rod_pos->with_force([&]() {
    return std::vector<vec3>(R->v().size(), force);
  });

  auto config =
      hepworth::block::block_solver_builder<hepworth::block::rod_position_block,
                                           hepworth::block::rod_quaternion_block>::create()
          .with_blocks(rod_pos, rod_quat)
          .dt(0.05)
          .damping(1.0)
          .iterations(1)
          .build();

  hepworth::block::projection_solver solver;
  const vec3 x0 = R->x()[0];
  hepworth::block::run_solver_step(config, solver);
  const vec3 delta = R->x()[0] - x0;
  GAUDI_ASSERT(delta.dot(force) > 1e-6);
}

GAUDI_TEST(rod_torque_world_drives_frame) {
  auto R = asawa::rod::rod::create(make_force_loop_points());
  const real lavg = R->lavg();
  auto Rd = asawa::rod::dynamic::create(R, 0.25 * lavg, 2.5 * lavg, 0.25 * lavg);
  auto rod_pos = std::make_shared<hepworth::block::rod_position_block>(R, Rd);
  auto rod_quat = std::make_shared<hepworth::block::rod_quaternion_block>(R, Rd);

  rod_quat->with_torque_world([&]() {
    std::vector<vec3> tau(R->u().size(), vec3::Zero());
    tau[0] = R->N2c()[0] * 50.0;
    return tau;
  });

  auto config =
      hepworth::block::block_solver_builder<hepworth::block::rod_position_block,
                                           hepworth::block::rod_quaternion_block>::create()
          .with_blocks(rod_pos, rod_quat)
          .dt(0.05)
          .damping(0.0)
          .iterations(1)
          .build();

  hepworth::block::projection_solver solver;
  const quat u0 = R->u()[0];
  hepworth::block::run_solver_step(config, solver);
  GAUDI_ASSERT(u0.angularDistance(R->u()[0]) > 1e-6);
}

GAUDI_TEST(rod_torque_local_axial_drives_frame) {
  auto R = asawa::rod::rod::create(make_force_loop_points());
  const real lavg = R->lavg();
  auto Rd = asawa::rod::dynamic::create(R, 0.25 * lavg, 2.5 * lavg, 0.25 * lavg);
  auto rod_pos = std::make_shared<hepworth::block::rod_position_block>(R, Rd);
  auto rod_quat = std::make_shared<hepworth::block::rod_quaternion_block>(R, Rd);

  // Local API: (M0, M1, M2) about (N0, N1, N2); M2 = axial.
  rod_quat->with_torque_local([&]() {
    std::vector<vec3> tau(R->u().size(), vec3::Zero());
    tau[0] = vec3(0.0, 0.0, 50.0);
    return tau;
  });

  auto config =
      hepworth::block::block_solver_builder<hepworth::block::rod_position_block,
                                           hepworth::block::rod_quaternion_block>::create()
          .with_blocks(rod_pos, rod_quat)
          .dt(0.05)
          .damping(0.0)
          .iterations(1)
          .build();

  hepworth::block::projection_solver solver;
  const quat u0 = R->u()[0];
  hepworth::block::run_solver_step(config, solver);
  GAUDI_ASSERT(u0.angularDistance(R->u()[0]) > 1e-6);
}

} // namespace test
} // namespace gaudi

#endif
