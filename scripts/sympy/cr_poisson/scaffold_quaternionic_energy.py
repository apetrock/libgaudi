#!/usr/bin/env python3
"""Emit stub files for a new TODO #1 quaternionic catalog energy.

Usage:
  python scaffold_quaternionic_energy.py twist_bifurcation

Writes (if missing):
  quaternionic_<name>.py
  e3_<name>_admm.py
  ../../include/gaudi/hepworth/block/quaternionic_<name>.hpp  (path relative to repo)

Stubs import quaternionic_common / quaternionic_edge_gn; fill residual next.
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
HPP_DIR = REPO / "include" / "gaudi" / "hepworth" / "block"


def py_stub(name: str) -> str:
    return f'''"""Quaternionic {name} energy on E3 edge Darboux omega (MATH.md 19.24).

Fill continuum E, residual, and FD checks. Shared helpers: quaternionic_common.

Run: `python quaternionic_{name}.py`
"""

from __future__ import annotations

import numpy as np

from quaternionic_common import (
    Jl_inv,
    fd_check_energy,
    fd_check_residual_J,
    omega_from_YiYj,
    qnormalize,
    tau_g_from_omega,
)


def continuum():
    print("1. continuum {name}: document E(omega) here")


def main():
    continuum()
    print("TODO: residual + FD checks")
    # Yi = qnormalize(np.array([0.9, 0.2, -0.1, 0.3]))
    # Yj = qnormalize(np.array([0.8, -0.25, 0.15, 0.4]))
    # fd_check_energy(...)
    # fd_check_residual_J(...)


if __name__ == "__main__":
    main()
'''


def admm_stub(name: str) -> str:
    return f'''"""E3 soft {name} + ADMM hard tangency/unit (MATH.md 19.24).

Run: `python3 e3_{name}_admm.py [idle|drive|unreal|all]`
"""

from __future__ import annotations

import numpy as np

import cr_ops as ops
import e3_native as e3
from quaternionic_common import omega_from_YiYj
from e3_loxodrome_admm import edge_darboux  # or quaternionic_common.edge_darboux


# TODO: subclass e3.E3, soft residual from quaternionic_{name}, ADMM duals.


def main():
    print("TODO: wire ADMM cases for {name}")


if __name__ == "__main__":
    main()
'''


def hpp_stub(name: str) -> str:
    guard = f"__GAUDI_HEPWORTH_BLOCK_QUATERNIONIC_{name.upper()}_HPP__"
    cls = name  # keep snake for class? use name as-is; C++ prefers no spaces
    return f'''#ifndef {guard}
#define {guard}

/// Soft {name} GN residual on E3 frames (MATH.md 19.24).
/// Fill residual_geom / dr_domega; shared edge loop in quaternionic_edge_gn.hpp.

#include "gaudi/hepworth/block/quaternionic_edge_gn.hpp"
#include "gaudi/hepworth/block/shape_objectives.hpp"

#include <cmath>
#include <string>
#include <vector>

namespace gaudi {{
namespace hepworth {{
namespace block {{

struct {name}_target {{
  // TODO: geometry knobs
  stretch_winding winding{{}};
  real rest = 0;
}};

class {name} : public quaternionic_edge_gn {{
public:
  DEFINE_CREATE_FUNC({name})

  {name}(const kusama::stencil_table *table, const std::vector<real> &guide_angle,
         {name}_target spec, real w, std::vector<sim_block::ptr> blocks)
      : quaternionic_edge_gn(table, guide_angle, w, std::move(blocks)), _spec(spec) {{}}

  std::string name() override {{ return "{name}"; }}

protected:
  bool energy_active() const override {{ return _w > real(0); }}

  vec3 residual_geom(const EdgeFrame &ef, const vec3 &omega) const override {{
    (void)ef;
    (void)omega;
    return vec3::Zero(); // TODO
  }}

  mat3 dr_domega(const EdgeFrame &ef, const vec3 &omega) const override {{
    (void)ef;
    (void)omega;
    return mat3::Zero(); // TODO
  }}

  real residual_scale(real L) const override {{
    return std::sqrt(_w / std::max(L, real(1e-300)));
  }}

private:
  {name}_target _spec{{}};
}};

}} // namespace block
}} // namespace hepworth
}} // namespace gaudi

#endif
'''


def main():
    if len(sys.argv) < 2:
        print("usage: scaffold_quaternionic_energy.py <name>", file=sys.stderr)
        sys.exit(1)
    name = sys.argv[1].strip().replace("-", "_")
    files = [
        (HERE / f"quaternionic_{name}.py", py_stub(name)),
        (HERE / f"e3_{name}_admm.py", admm_stub(name)),
        (HPP_DIR / f"quaternionic_{name}.hpp", hpp_stub(name)),
    ]
    for path, text in files:
        if path.exists():
            print(f"skip exists {path}")
            continue
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
