#pragma once

#include <atomic>
#include <chrono>
#include <memory>
#include <thread>
#include <utility>

#include "gaudi/duchamp/demo_trait.hpp"
#include "gaudi/geometry_logger.hpp"
#include "gaudi/vermeer/debug_line_utils.hpp"
#include "gaudi/vermeer/duchamp_playback.hpp"
#include "gaudi/vermeer/scene_frame.hpp"
#include "lewitt/geometry_logger.h"

namespace gaudi {
namespace vermeer {

// Owns the sim worker thread. demo_trait is touched only on that thread after
// start(); the render thread consumes SceneFrameChannel only.
class duchamp_sim_runtime {
public:
  duchamp_sim_runtime(duchamp::demo_trait::ptr demo,
                      std::shared_ptr<duchamp_playback> playback)
      : _demo(std::move(demo)), _playback(std::move(playback)) {}

  ~duchamp_sim_runtime() { stop(); }

  duchamp_sim_runtime(const duchamp_sim_runtime &) = delete;
  duchamp_sim_runtime &operator=(const duchamp_sim_runtime &) = delete;

  SceneFrameChannel &channel() { return _channel; }
  const SceneFrameChannel &channel() const { return _channel; }

  duchamp::demo_trait::ptr demo() const { return _demo; }

  // Call once on the main thread before start() (e.g. after GPU init).
  void reset_demo() {
    geometry_logger::reset_running_bbox();
    if (_demo)
      _demo->reset();
  }

  void start() {
    if (_running.exchange(true))
      return;
    _worker = std::thread([this] { worker_loop(); });
  }

  void stop() {
    if (!_running.exchange(false))
      return;
    _channel.shutdown();
    if (_worker.joinable())
      _worker.join();
  }

private:
  static scene_debug_line to_scene_line(
      const lewitt::doables::lineable::exported_line &line) {
    scene_debug_line out;
    out.p0 = glm::vec3(line.p0.x, line.p0.y, line.p0.z);
    out.p1 = glm::vec3(line.p1.x, line.p1.y, line.p1.z);
    out.color = glm::vec3(line.color.x, line.color.y, line.color.z);
    out.radius = line.radius;
    return out;
  }

  std::shared_ptr<const SceneFrame> capture_frame(int frame) {
    auto frame_ptr = std::make_shared<SceneFrame>();
    frame_ptr->sim_frame = frame;
    if (_demo) {
      frame_ptr->shell = _demo->shell_mesh();
      frame_ptr->rod = _demo->rod_mesh();
      frame_ptr->rod_polyline = _demo->rod_polyline();
    }

    auto exported = lewitt::logger::geometry::steal_lines();
    frame_ptr->debug_lines.reserve(exported.size());
    for (const auto &line : exported)
      frame_ptr->debug_lines.push_back(to_scene_line(line));

    auto spheres = lewitt::logger::geometry::steal_spheres();
    frame_ptr->debug_spheres.reserve(spheres.size());
    for (const auto &s : spheres) {
      frame_ptr->debug_spheres.push_back(
          {glm::vec3(s.center.x, s.center.y, s.center.z), s.radius,
           glm::vec3(s.color.x, s.color.y, s.color.z)});
    }

    auto tori = lewitt::logger::geometry::steal_tori();
    frame_ptr->debug_tori.reserve(tori.size());
    for (const auto &t : tori) {
      frame_ptr->debug_tori.push_back(
          {glm::vec3(t.center.x, t.center.y, t.center.z),
           glm::vec3(t.axis.x, t.axis.y, t.axis.z), t.major_radius,
           t.minor_radius, glm::vec3(t.color.x, t.color.y, t.color.z)});
    }

    auto tris = geometry_logger::steal_tris();
    frame_ptr->debug_tris.reserve(tris.size());
    for (const auto &t : tris) {
      frame_ptr->debug_tris.push_back(
          {glm::vec3(static_cast<float>(t.p0.x()), static_cast<float>(t.p0.y()),
                     static_cast<float>(t.p0.z())),
           glm::vec3(static_cast<float>(t.p1.x()), static_cast<float>(t.p1.y()),
                     static_cast<float>(t.p1.z())),
           glm::vec3(static_cast<float>(t.p2.x()), static_cast<float>(t.p2.y()),
                     static_cast<float>(t.p2.z())),
           glm::vec4(static_cast<float>(t.c0[0]), static_cast<float>(t.c0[1]),
                     static_cast<float>(t.c0[2]), static_cast<float>(t.c0[3])),
           glm::vec4(static_cast<float>(t.c1[0]), static_cast<float>(t.c1[1]),
                     static_cast<float>(t.c1[2]), static_cast<float>(t.c1[3])),
           glm::vec4(static_cast<float>(t.c2[0]), static_cast<float>(t.c2[1]),
                     static_cast<float>(t.c2[2]), static_cast<float>(t.c2[3])),
           glm::vec3(static_cast<float>(t.n0.x()), static_cast<float>(t.n0.y()),
                     static_cast<float>(t.n0.z())),
           glm::vec3(static_cast<float>(t.n1.x()), static_cast<float>(t.n1.y()),
                     static_cast<float>(t.n1.z())),
           glm::vec3(static_cast<float>(t.n2.x()), static_cast<float>(t.n2.y()),
                     static_cast<float>(t.n2.z())),
           t.has_normals});
    }

    // Rod polyline is display data; bake into debug lines so render stays dump.
    if (frame_ptr->rod_polyline) {
      auto poly = lines_from_rod_snapshot(*frame_ptr->rod_polyline);
      for (const auto &line : poly) {
        frame_ptr->debug_lines.push_back(
            {line.p0, line.p1, line.color, line.radius});
      }
    }

    // Snapshot per-frame and running logger bounds (also fold in stolen
    // lewitt primitives and baked rod_polyline in case anything bypassed
    // gaudi::geometry_logger).
    frame_ptr->logger_bbox = geometry_logger::steal_bbox();
    for (const auto &line : frame_ptr->debug_lines) {
      frame_ptr->logger_bbox.expand_sphere(
          vec3(line.p0.x, line.p0.y, line.p0.z), static_cast<real>(line.radius));
      frame_ptr->logger_bbox.expand_sphere(
          vec3(line.p1.x, line.p1.y, line.p1.z), static_cast<real>(line.radius));
    }
    for (const auto &s : frame_ptr->debug_spheres) {
      frame_ptr->logger_bbox.expand_sphere(
          vec3(s.center.x, s.center.y, s.center.z), static_cast<real>(s.radius));
    }
    for (const auto &t : frame_ptr->debug_tori) {
      frame_ptr->logger_bbox.expand_torus(
          vec3(t.center.x, t.center.y, t.center.z),
          vec3(t.axis.x, t.axis.y, t.axis.z),
          static_cast<real>(t.major_radius),
          static_cast<real>(t.minor_radius));
    }
    for (const auto &tri : frame_ptr->debug_tris) {
      frame_ptr->logger_bbox.expand_point(vec3(tri.p0.x, tri.p0.y, tri.p0.z));
      frame_ptr->logger_bbox.expand_point(vec3(tri.p1.x, tri.p1.y, tri.p1.z));
      frame_ptr->logger_bbox.expand_point(vec3(tri.p2.x, tri.p2.y, tri.p2.z));
    }
    frame_ptr->logger_running_bbox = geometry_logger::get_running_bbox();
    frame_ptr->logger_running_bbox.merge(frame_ptr->logger_bbox);
    return frame_ptr;
  }

  // Drain playback overlay pulses on the worker thread (demo_trait touch site).
  void drain_overlay_toggles() {
    if (!_playback || !_demo)
      return;
    if (_playback->toggle_section_spheres.exchange(false))
      _demo->toggle_section_spheres();
  }

  /// Publish mesh + debug overlay. `clear_logger` must be false after `step()`
  /// so lines logged during the step (e.g. monge frames) are not wiped.
  void publish_frame(int frame, bool clear_logger) {
    if (clear_logger)
      geometry_logger::clear();
    drain_overlay_toggles();
    if (_demo)
      _demo->debug_draw();
    _channel.publish(capture_frame(frame));
  }

  void worker_loop() {
    using namespace std::chrono_literals;

    // Publish post-reset geometry before any step so init / first present see
    // the starting scene without waiting on (or skipping past) step 0.
    if (_running.load(std::memory_order_acquire)) {
      const int frame0 =
          _playback ? _playback->sim_frame.load(std::memory_order_relaxed)
                    : _fallback_frame;
      publish_frame(frame0, /*clear_logger=*/true);
    }

    while (_running.load(std::memory_order_acquire)) {
      if (!_channel.wait_to_produce())
        break;
      if (!_running.load(std::memory_order_acquire))
        break;

      const int frame =
          _playback ? _playback->sim_frame.load(std::memory_order_relaxed)
                    : _fallback_frame;

      const bool paused = _playback && _playback->paused;
      const bool step_once = _playback && _playback->step_once;
      if (paused && !step_once) {
        // Still honor 'S' while paused — otherwise the last published frame
        // keeps stale spheres until the next step.
        if (_playback && _playback->toggle_section_spheres.load()) {
          publish_frame(frame, /*clear_logger=*/true);
        } else {
          std::this_thread::sleep_for(2ms);
        }
        continue;
      }

      publish_frame(frame, /*clear_logger=*/true);

      if (!_channel.wait_to_produce())
        break;
      if (!_running.load(std::memory_order_acquire))
        break;

      if (_demo)
        _demo->step(frame);

      // Lines logged during the step stay. debug_draw adds overlay after.
      publish_frame(frame, /*clear_logger=*/false);

      if (_playback) {
        _playback->sim_frame.fetch_add(1, std::memory_order_relaxed);
        if (step_once)
          _playback->step_once = false;
      } else {
        ++_fallback_frame;
      }
    }
  }

  duchamp::demo_trait::ptr _demo;
  std::shared_ptr<duchamp_playback> _playback;
  SceneFrameChannel _channel;
  std::atomic<bool> _running{false};
  std::thread _worker;
  int _fallback_frame = 0;
};

} // namespace vermeer
} // namespace gaudi
