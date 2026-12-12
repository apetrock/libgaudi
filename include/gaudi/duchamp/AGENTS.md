# `include/gaudi/duchamp/` — Demos, Adapters & Simulation Modules

Parent context: [`../AGENTS.md`](../AGENTS.md) | [`../../../AGENTS.md`](../../../AGENTS.md).

Duchamp holds end-to-end simulation setups ("demos"), Vermeer viewer adapters, and reusable step modules (~100 headers).

## Active Vermeer Demos vs Legacy GL Demos

Active demos implement or adapt to `demo_trait` (`demo_trait.hpp` — `step(frame)`, `reset()`, `debug_draw()`, `shell_mesh()`, `rod_mesh()`, `rod_polyline()`) and are launched by `projects/vermeer_<name>/main.cpp` via `include/gaudi/vermeer/duchamp_project.hpp`.

### Active Vermeer-Backed Demos
- **Curvature / Quaternionic fairing**: `monge_fairing_demo.hpp` (+ `monge_fairing_demo_adapter.hpp`) — primary sandbox for E3 contact net and TODO #1 quaternionic catalog energies; also driven headlessly by `tests/principal_curvature_probe.cpp` and `tests/monge_fairing_smoke.cpp`.
- **Lie sphere / knot contact lift**: `lie_contact_lift_demo.hpp` (`projects/vermeer_lie_contact_lift_demo`, TODO #23).
- **Braids & Rods**: `braid_guided_deformation.hpp` (+ adapter), `braid_planar_demo.hpp`, `rod_guided_deformation.hpp` (+ adapter), `rod_constraints_solver.hpp` (`projects/vermeer_rod_constraints_demo`), `torque_loop.hpp`, `dipole_tunneling_demo.hpp` (+ adapter).
- **Slab / Medial / Growth / Stylization / Fast Summation**: `slab_prism_bending.hpp` (+ adapter), `medial_axis_estimation_demo.hpp` (+ adapter), `growth_study.hpp` (+ adapter), `cubic_stylization.hpp` (+ adapter), `fast_summation_test.hpp` (+ adapter).

### Legacy GL Demos
Older headers without a `projects/vermeer_*` executable (`gravitys_rainbow.hpp`, `dynamic_shell_test.hpp`, `heat_geodesics_test.hpp`, `mighty_morphin_test.hpp`, `reaction_diffusion_test.hpp`, `shell_constraints*_test.hpp`, `shell_walk_test.hpp`, `tangent_point_test.hpp`, `vortex_test.hpp`, etc.) target the legacy OpenGL/NanoGUI viewer (`-DGAUDI_WITH_GL=ON`).

## Subdirectories & Support Headers

- **`modules/`**: Reusable simulation building blocks:
  - Rod & shell helpers: `rod_forces.hpp`, `rod_savitzky_golay.hpp`, `knotted_surface.hpp`, `mighty_morphin.hpp`, `tunnel.hpp`, `cross.hpp`, `vortex.hpp`.
  - Collision / CFL: `ccd.hpp`, `ccd_step.hpp`, `cfl_neighborhood.hpp`, `cfl_step.hpp`.
  - Tangent-point repulsive solver: `tangent_point.hpp`, `mg_tangent_point.hpp`, `tp_config.hpp`, `tp_energies.hpp`, `tp_constraint_solver.hpp`, `tp_line_search.hpp`, `tp_sobolev_jacobi.hpp`.
  - Reaction-diffusion (`modules/rx/`): `rx_pipeline.hpp`, `grey_scott.hpp`, `swift_hohenberg.hpp`, `ginzburg_landau.hpp`, `detail/`.
- **Graph / Field nodes (transitional, TODO #9)**: `field_graph_nodes.hpp`, `calder_graph_nodes.hpp`, `medial_graph_nodes.hpp`, `field_nodes.hpp`, `fields.hpp`. Note: rod demos (`braid_planar`, `torque_loop`, `rod_constraints_solver`) and `rod_forces` have been migrated **off** Lombardi `GraphContext` onto plain forces + `run_solver_step`; prefer plain config structs over adding new Lombardi graph wrappers.
- **Utilities**: `demo_log.hpp`, `demo_snapshots.hpp`, `obj_export.hpp`, `utils/{colors,point_things,sdf,string_things}.hpp`.

## Conventions

- **Config headers are where knobs are tuned**: Always write out **every** field (including nested structs and zeros) in designated initializers when editing demo configs (e.g. in `monge_fairing_demo.hpp`). Keep existing tuned numbers unless explicitly asked to change them.
- Build & run a Vermeer demo with `python3 gaudi.py run vermeer_<name> --no-record`.
