# `docs/` — Living Specs, Active Plans & Historical TDDs

Parent context: [`../AGENTS.md`](../AGENTS.md).

`docs/` mixes living operational documents with active architecture plans and historical/superseded TDDs. Check the status below before relying on a doc.

## Living Operational Docs (Read These First)

- **`TODO.md`**: Master living backlog (items 1–30+). Always consult before choosing work and update in the same turn when items change.
- **`quaternionic_energy_pipeline.md`**: Mandatory SymPy → Python ADMM → C++ → Probe checklist & catalog table for TODO #1.
- **`TESTING.md`**: Custom `GAUDI_TEST` macro framework overview and test conventions.

## Active Architecture & Research Plans

- **`dynamic_mesh_correctness_plan.md`**: `asawa::shell` combinatorial map model, invariants I1–I9, Euler ops, quality/parallelism tracks (TODO #10).
- **`knot_project_descend.md`**: Project-then-descend knot/rod fairing notes (TODO #23 / Lie & Möbius knot energies).
- **`slab_incompressible_phi_material.md`** & **`slab_pierce_known_issues.md`**: Active slab-prism incompressible `φ` material design and pierce contact status.
- **`convex_medial_axis_energy.md`**: Convex-weighted medial axis energy notes.
- **`svd_neighborhood_cfl_plan.md`**: Statistical-element SVD neighborhood CFL design (`duchamp/modules/cfl_*.hpp`).
- **`sobolev_B_tangent_filter.md`**: Sobolev `B` matvec reference for repulsive curves (`duchamp/modules/tp_sobolev_jacobi.hpp`).

## Implemented TDDs (Useful Architecture Reference)

- **`rod_dataless_storage_tdd.md`**: Complete — `asawa::rod` dataless datum storage.
- **`rod_residual_forest_tdd.md`**: Phase 1 implemented — rod Procrustes residual forest (`asawa/rod/residual_forest.hpp`).
- **`procrustes_pyramid_tdd.md`**: Phase B implemented — `arp/procrustes_pyramid.hpp`.
- **`solver_node_composition_tdd.md`**: Fluent builder (`hepworth/nodes/solver_builder.hpp`; note: Lombardi `block_solver_node` is being retired per TODO #9).
- **`construct_init_split_migration.md`**: Phases 0–4 complete — construct vs init split.

## Archived / Superseded / Draft Plans (`docs/archive/`)

Moved under `docs/archive/` so they aren't mistaken for current architecture:

- **`archive/cr_poisson_shape_roadmap.md`**, **`archive/cr_curvature_hepworth_plan.md`**, **`archive/kkt_admm_curvature_solver_plan.md`**, **`archive/twist_and_tension_constraints.md`**: Pre-E3 curvature solver / CR edge-store / KKT-Engman era plans. Engman was removed (TODO #19) and demos pivoted to store-free E3 contact net (`shell_e3_block`) + quaternionic catalog energies (`docs/quaternionic_energy_pipeline.md`, `scripts/sympy/cr_poisson/MATH.md` §19–§22).
- **`archive/liblombardi_migration_plan.md`**, **`archive/liblombardi_node_system.md`**, **`archive/port_definition_system.md`**, **`archive/field_graph_system_plan*.md`**, **`archive/field_wrappers_tdd.md`**, **`archive/radix_sort_workflow_design*.md`**: Lombardi data-flow graph design docs (graph wrappers are now being removed from Hepworth/rod demos per TODO #9).
- **`archive/rbf-mode-basis-redesign.md`** & **`archive/rbf-mode-basis-redesign-plan.md`**: Superseded for slab bending by `slab_incompressible_phi_material.md`.
- **`archive/dipole_rod_tunneling_projection_tdd.md`**, **`archive/divergence_shape_field_bending_tdd.md`**: Early draft TDDs.
