#ifndef GAUDI_DUCHAMP_BRAID_PLANAR_ROD_HPP
#define GAUDI_DUCHAMP_BRAID_PLANAR_ROD_HPP

#include "gaudi/windychien/planar_rod.hpp"

namespace gaudi {
namespace duchamp {

using braid_planar_params = windychien::planar_params;

namespace detail {
using windychien::planar_detail::collect_strand_paths;
} // namespace detail

inline asawa::rod::rod::ptr
braid_to_planar_rod(const windychien::braid &b,
                    const braid_planar_params &p = {}) {
  return windychien::to_planar_rod(b, p);
}

inline asawa::rod::rod::ptr
load_braid_planar_rod(const std::string &knot_name,
                      const braid_planar_params &p = {}) {
  return windychien::load_planar_rod(knot_name, p);
}

} // namespace duchamp
} // namespace gaudi

#endif
