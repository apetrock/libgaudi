#ifndef GAUDI_DUCHAMP_BRAID_WRAP_TWEEN_HPP
#define GAUDI_DUCHAMP_BRAID_WRAP_TWEEN_HPP

#include "gaudi/duchamp/braid_sphere_rod.hpp"
#include "gaudi/windychien/wrap.hpp"

namespace gaudi {
namespace duchamp {

using braid_wrap_style = windychien::wrap_style;
using braid_wrap_ease = windychien::wrap_ease;
using braid_wrap_config = windychien::wrap_config;
using braid_wrap_state = windychien::wrap_state;

inline real eval_braid_wrap_ease(real s, braid_wrap_ease mode) {
  return windychien::eval_wrap_ease(s, mode);
}

inline vec3 eval_braid_wrap_point(real u, real lat, real z_off, real R,
                                  real tau, braid_wrap_style style) {
  return windychien::eval_wrap_point(u, lat, z_off, R, tau, style);
}

inline vec3 eval_braid_wrap_point(real u, real v, real z_off,
                                  const braid_layout_params &layout, real tau,
                                  braid_wrap_style style) {
  return windychien::eval_wrap_point(u, v, z_off, layout, tau, style);
}

inline braid_wrap_state
make_braid_wrap_state(const windychien::braid &b, braid_planar_params planar,
                      const braid_layout_params &layout,
                      braid_wrap_style style, real rod_radius) {
  return windychien::make_wrap_state(b, planar, layout, style, rod_radius);
}

inline braid_wrap_state
make_braid_wrap_state(const windychien::braid &b, braid_planar_params planar,
                      const braid_sphere_params &sphere,
                      braid_wrap_style style, real rod_radius) {
  return windychien::make_wrap_state(b, planar, sphere, style, rod_radius);
}

} // namespace duchamp
} // namespace gaudi

#endif
