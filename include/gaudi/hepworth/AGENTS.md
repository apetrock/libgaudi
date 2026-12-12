# `include/gaudi/hepworth/` — Block Projective Dynamics & Quaternionic Solvers

Parent context: [`../AGENTS.md`](../AGENTS.md) | [`../../../AGENTS.md`](../../../AGENTS.md).

Hepworth is the constraint-based physics and geometry optimization module (~120 headers). It contains both the **active block solver** (`block/`, `blocks/`) and older standalone/legacy solvers.

## Subdirectory Triage (Active vs Legacy)

| Directory | Role | Status |
| :--- | :--- | :--- |
| `block/` | Core `projection_solver`, `block_constraint`, Gauss-Newton rows, E3 contact net, quaternionic energies, shell/rod constraints | **Active (primary)** |
| `blocks/` | DOF block wrappers (`shell_e3_block`, `shell_block`, `rod_block`, `shell_position_block`, `rod_quaternion_block`, …) | **Active (primary)** |
| `constraints/slab/` | Slab-prism bending / incompressible `φ` / RBF / pierce stencil constraints (`vermeer_slab_prism_demo`) | **Active (specialized)** |
| `nodes/` | `solver_builder.hpp` (fluent builder; `block_solver_node.hpp` removed as Lombardi graph wrappers are phased out, TODO #9) | **Transitional** |
| `legacy/` | Original monolithic objective/optimizer/solver | **Legacy** (reference only) |
| `rod/`, `shell/` | Pre-block standalone rod/shell solvers | **Legacy** |

## Active Architecture (`block/` + `blocks/`)

- **Solver core**:
  - `block/solver.hpp`: `projection_solver` — unified local-global projective dynamics + frozen-factor Gauss-Newton (with `gn_refresh_every`, `gn_backtracks`, optional `modal_corrector.hpp`, optional Anderson/Chebyshev acceleration, variational audit in `variational_audit.hpp`).
  - `block/block_constraint.hpp`, `block/sim_block.hpp`, `block/solver_composition.hpp`, `block/cache_compute.hpp`: Base interfaces for DOF blocks (`vec3_block`, `vec4_block`, etc.) and constraints (`project`/`fill_A` for PD; `gauss_newton()`/`fill_J`/`add_gradient`/`residual_sq` for GN).
- **DOF wrappers (`blocks/`)**:
  - `shell_e3_block.hpp`: **Active curvature solver block** — store-free E3 contact net with positions + per-vertex quaternion frames `Y` (`vec4_block`), frame-start charts, and carried tangent gauge.
  - `shell_cr_block.hpp`, `shell_shape_block.hpp`, `shell_frame_block.hpp`: Earlier CR edge-store / shape-block paths (mostly superseded in demos by `shell_e3_block`, still covered by `weingarten_tests`).
  - `rod_block.hpp`, `rod_position_block.hpp`, `rod_quaternion_block.hpp`, `rod_velocity_block.hpp`: Cosserat rod DOF wrappers.
- **Position, shell & rod constraints (`block/`)**:
  - `shell_constraints.hpp`, `shell_constraints_init.hpp`, `shell_collision_constraint.hpp`: Area, edge length, bending, volume, strain, collision.
  - `rod_constraints.hpp`, `rod_constraints_init.hpp`, `rod_collision_constraint.hpp`, `coupling_collisions_init.hpp`: Rod stretch/bend/twist, rod-rod & rod-shell coupling.
  - `metric_ring.hpp`, `sector_arap.hpp`, `sector_shape.hpp`, `conformal_shear.hpp`, `shape_match.hpp`, `amap_gn.hpp`, `osculating_torus_ring.hpp`, `albers_fairing.hpp`, `hopf_sweep.hpp`: Position-space & ring-level geometry constraints.
- **Contact net & Quaternionic catalog energies (`block/quaternionic_*.hpp`, `contact_net_gn.hpp`, `contact_projection.hpp`)**:
  - Active TODO #1 work on `shell_e3_block` vertex quaternions `Y` and edge Darboux twists `ω_world = log(Y_j Y_i^{-1})`.
  - Shared machinery: `quat_util.hpp`, `quaternionic_immersion.hpp`, `quaternionic_ring.hpp`, `quaternionic_edge_gn.hpp`, `quaternionic_shape_projection.hpp`.
  - Catalog constraints: `quaternionic_loxodrome.hpp`, `quaternionic_chiral.hpp`, `quaternionic_hopf.hpp`, `quaternionic_twist_bifurcation.hpp`, `quaternionic_willmore.hpp`, `quaternionic_cmc.hpp`, `quaternionic_dupin.hpp`, `quaternionic_gradtl.hpp`, `quaternionic_frank.hpp`, `quaternionic_writhe.hpp`, `quaternionic_kappa_max.hpp`, `quaternionic_shape_memory.hpp`.

## Mandatory Rules When Editing Here

1. **Quaternionic energy pipeline**: Every TODO #1 catalog energy MUST follow `docs/quaternionic_energy_pipeline.md` (SymPy CoV/FD in `scripts/sympy/cr_poisson/quaternionic_<name>.py` → Python ADMM PASS in `e3_<name>_admm.py` → C++ `block_constraint` → headless `principal_curvature_probe` verification → update `scripts/sympy/cr_poisson/MATH.md` §19.24 and `docs/TODO.md` #1).
2. **Never use `frame_rows::set_spoke_targets`** (or absolute curvature posing) to deliver catalog energies.
3. **Full config initializers**: Spell out every field in any target/config struct initializer (including nested structs and zeros).

## Verification Targets

- `principal_curvature_probe` (headless probe for `monge_fairing_demo` / E3 contact net / quaternionic catalog)
- `contact_net_tests`, `amap_tests`, `weingarten_tests`, `principal_curvature_tests`, `slab_prism_smoke`, `monge_fairing_smoke`, `gaudi_tests`
