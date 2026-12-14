#ifndef GAUDI_WINDYCHIEN_KNOT_CONFIG_HPP
#define GAUDI_WINDYCHIEN_KNOT_CONFIG_HPP

#include "gaudi/windychien/braid.hpp"
#include "gaudi/windychien/catalog.hpp"
#include "gaudi/windychien/layout.hpp"
#include "gaudi/windychien/planar_rod.hpp"
#include "gaudi/windychien/wrap.hpp"

#include <string>

namespace gaudi {
namespace windychien {

struct knot_config {
  knot_spec spec{};
  layout_params layout{};
  wrap_config wrap{};
};

inline braid make_knot(const knot_config &cfg,
                       const std::string &path_name =
                           "assets/knots/braids.json") {
  return make_knot(cfg.spec, path_name);
}

inline asawa::rod::rod::ptr to_layout_rod(const knot_config &cfg,
                                          planar_params planar = {}) {
  return to_layout_rod(make_knot(cfg.spec), planar, cfg.layout,
                       cfg.wrap.half_twists);
}

inline wrap_state make_wrap_state(const knot_config &cfg,
                                  planar_params planar,
                                  real rod_radius) {
  return make_wrap_state(make_knot(cfg.spec), planar, cfg.layout,
                         cfg.wrap.style, rod_radius, cfg.wrap.half_twists);
}

} // namespace windychien
} // namespace gaudi

#endif
