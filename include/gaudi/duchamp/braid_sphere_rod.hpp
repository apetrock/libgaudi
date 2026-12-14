#ifndef GAUDI_DUCHAMP_BRAID_SPHERE_ROD_HPP
#define GAUDI_DUCHAMP_BRAID_SPHERE_ROD_HPP

#include "gaudi/duchamp/braid_planar_rod.hpp"
#include "gaudi/windychien/layout.hpp"

namespace gaudi {
namespace duchamp {

using braid_sphere_params = windychien::sphere_params;
using braid_layout_type = windychien::layout_type;
using braid_layout_params = windychien::layout_params;
using arc_grid_diagram = windychien::arc_grid_diagram;

using windychien::braid_to_arc_grid_diagram;
using windychien::project_rod_to_layout;
using windychien::project_rod_to_sphere;
using windychien::subdivide_rod_to_length;

inline asawa::rod::rod::ptr
braid_to_sphere_rod(const windychien::braid &b,
                    braid_planar_params planar = {},
                    const braid_sphere_params &sphere = {}) {
  return windychien::to_sphere_rod(b, planar, sphere);
}

inline asawa::rod::rod::ptr
load_braid_sphere_rod(const std::string &knot_name,
                      const braid_planar_params &planar = {},
                      const braid_sphere_params &sphere = {}) {
  return windychien::load_sphere_rod(knot_name, planar, sphere);
}

inline vec3 eval_braid_layout_homotopy(real u, real v, real z_off,
                                       const braid_layout_params &layout,
                                       real alpha) {
  return windychien::eval_layout_homotopy(u, v, z_off, layout, alpha);
}

inline vec3 eval_braid_layout_point(real u, real v, real z_off,
                                    const braid_layout_params &layout) {
  return windychien::eval_layout_point(u, v, z_off, layout);
}

inline asawa::rod::rod::ptr
braid_to_layout_rod(const windychien::braid &b,
                    braid_planar_params planar = {},
                    const braid_layout_params &layout = {}) {
  return windychien::to_layout_rod(b, planar, layout);
}

} // namespace duchamp
} // namespace gaudi

#endif
