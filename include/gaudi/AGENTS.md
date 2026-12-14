# `include/gaudi/` — Core C++20 Library Architecture

Parent context: [`../../AGENTS.md`](../../AGENTS.md).
Deeper subsystem guides: [`hepworth/AGENTS.md`](hepworth/AGENTS.md) | [`duchamp/AGENTS.md`](duchamp/AGENTS.md).

## Dependency Layering (Bottom → Top)

1. **Foundation (`include/gaudi/`)**: `common.h` (Eigen `real`/`vec3`/`mat3`/`quat`/`matS` typedefs, C++20 concepts `ViewType`/`Vec3View`/`SimplexView`, zero-copy `permuted`/`spread`/`slice`/`simplex_view` adapters), `strong_id.hpp`, `smallvec.hpp`, `vec_addendum.h`, `sparse_solver.h`, `paths.hpp`, `logger.hpp`.
2. **Geometry, Topology & Spatial (`asawa`, `arp`, `albers`, `windychien`)**:
   - `asawa`: Pointerless, dataless topology + attached typed datums.
   - `arp`: Spatial trees and geometric queries over `SimplexView`s.
   - `albers`: Local geometric fitting, Lie sphere geometry, cyclide & contact energies.
   - `windychien`: Knot/braid catalog & weave generators.
3. **Operators & Integrators (`calder`, `kusama`)**:
   - `calder`: Barnes-Hut / tree-code integrals over `arp` + `asawa`.
   - `kusama`: Discrete differential operators & PDEs on `asawa::shell`.
4. **Solvers (`hepworth`)**: Block projective dynamics / Gauss-Newton / quaternionic frame constraints on `asawa` DOFs.
5. **Demos & Visualization (`duchamp`, `vermeer`)**:
   - `duchamp`: Simulation orchestrators, configs, and reusable step modules.
   - `vermeer`: Native WebGPU viewer host binding `duchamp::demo_trait` to `ext/libvermeer`.

## Module Quick Reference

### `asawa/` — Pointerless Dynamic Topology (25 headers)
- **Design**: Topology is stored purely as integer index arrays (no pointers, no baked coordinates). Vertex/edge/face/corner attributes live in external typed `datum` channels (`datums.hpp`, `geometry_channels.hpp`) with split/collapse/flip/merge hooks.
- **`shell/`**: Half-edge / corner mesh (`shell.hpp`), topology surgery (`operations.hpp`), adaptive remeshing (`dynamic.hpp`), element quality repair (`element_qc.hpp`, `face_quality.hpp`), non-aborting invariant checker (`shell_invariants.hpp`), geodesic surface walks (`walk.hpp`), triangle stencil walker (`stencil_walker.hpp`), asset/OBJ loaders (`asset_loader.hpp`, `../objloader_refactor.hpp`).
  - *Invariants & verification*: See `docs/dynamic_mesh_correctness_plan.md` and run `shell_qc_tests` after modifying topology or remeshing.
- **`rod/`**: Cosserat rod (`rod.hpp`), dynamic split/collapse (`dynamic.hpp`), dataless datums (`rod_datums.hpp`), Procrustes residual forest (`residual_forest.hpp`).
- **`graph/`**: Generic graph container (`graph.hpp`).

### `arp/` — Spatial Acceleration & Queries (15 headers, isolated behind `gaudi::arp_glue`)
- `aabb.hpp`, `morton.hpp`, `hash_tree.hpp`, `simplex_set.hpp`, `tree_view.hpp`, `brute_force*.hpp`: BVH / Morton-sorted trees over `SimplexView` concepts.
- `ray_simplex.hpp`, `ray_traversal.hpp`, `disk_triangle_hit.hpp`, `pairwise_tests.hpp`, `edge_cov_tree.hpp`: Intersection, nearest-neighbor, and covariance tree queries.
- `procrustes_pyramid.hpp`: Hierarchical Procrustes pyramid (`docs/procrustes_pyramid_tdd.md`).
- **Port/Glue Boundary (`include/gaudi/glue/`, `src/glue/`, `cmake/gaudi_arp_glue.cmake`)**: Domain crates (`asawa`, `hepworth`, `calder`, `albers`, `kusama`, `windychien`, `vermeer`) stay header-only with **zero `arp` includes**, talking to crate-owned non-templated ports (`asawa/spatial_index.hpp`, `hepworth/constraints/slab/ray_index.hpp`, `calder/tree_port.hpp` + `calder/datums.hpp`, `albers/radix_tree_pod.hpp`). Concrete `arp` adapters compile once in `gaudi::arp_glue` (and serve as the FFI seam for a future Rust `gaudi-arp` crate).
- *Build note*: Explicit instantiations live in `src/gaudi_arp_instantiations.cpp`.

### `albers/` — Geometric Fitting & Lie-Sphere / Contact Energies (22 headers)
- **Analytic/implicit fits**: `sphere.hpp`, `circle.hpp`, `line_cylinder.hpp`, `quadric.hpp`, `darboux_cyclide.hpp`, `darboux_medial_geometry.hpp`, `osculating_torus.hpp`, `symmetric_bezier.hpp`, `least_squares.hpp`, `ncls.hpp`, `shape_operator_constrained_fit.hpp`, `medial_shape_search.hpp`.
- **Lie sphere & knot/contact energies** (active research, TODO #23): `lie_sphere.hpp`, `lie_dupin.hpp`, `lie_sphere_tree.hpp`, `lie_sphere_contact_energy.hpp`, `lie_contact_lift_energy.hpp`, `lie_soft_sigma_energy.hpp`, `lie_tp_chord_energy.hpp`, `lie_tp_joint_ls.hpp`, `chord_contact_energy.hpp`, `mobius_knot_energy.hpp`.
  - Many kernels have SymPy counterparts in `scripts/sympy/` and generated headers in `scripts/sympy/generated/`.
  - Test target: `lie_sphere_tests`.

### `calder/` — Hierarchical Integrators & Repulsive Energies (14 headers)
- `tree_code.hpp`, `integrators.hpp`, `shell_integrators.hpp`, `rod_integrators.hpp`: Barnes-Hut multipole evaluation (fast winding numbers, boundary/Poisson integrals).
- `tangent_point_integrators.hpp`, `point_tangent_point.hpp`: Repulsive curves / surfaces tangent-point kernels.
- `mls_jet_bootstrap.hpp`, `least_squares_fit.hpp`, `shape_operator_weights.hpp`, `weight_functions.hpp`: Local MLS / jet fitting over neighborhoods.

### `kusama/` — Discrete Differential Geometry & PDEs (23 headers)
- **Laplacians & spectral**: `laplacian.hpp`, `laplacian_anisotropic.hpp`, `complex_laplacian.hpp`, `twisted_laplacian.hpp`, `diffusion.hpp`, `laplace_spectrum.hpp`, `spectrum.hpp`, `vector_dirichlet*.hpp`, `stripes.hpp`.
- **Curvature & shape operators**: `stencil_table.hpp`, `contact_net.hpp` (active E3 contact net helper), `shape_operator.hpp`, `weingarten.hpp`, `principal_curvature*.hpp`, `cyclide_jet_smooth.hpp`, `material_direction.hpp`.
- **Reaction-diffusion (`rx/`)**: `grey_scott.hpp`, `swift_hohenberg.hpp`, `ginzburg_landau.hpp`.

### `vermeer/` — WebGPU Viewer Integration (23 headers)
- `duchamp_project.hpp`, `duchamp_host.hpp`, `duchamp_sim_runtime.hpp`, `duchamp_playback.hpp`, `duchamp_mesh_scene.hpp`, `duchamp_render_helpers.hpp`: Standard host driving any `duchamp::demo_trait` in `ext/libvermeer`.
- `medial_axis_project.hpp`, `medial_axis_scene.hpp`, `medial_duchamp_host.hpp`: Specialized viewer for medial-axis estimation.
- `vermeer_config.hpp`, `scene_frame.hpp`, `scene_obb.hpp`, `bbox_framing.hpp`, `obj_dump.hpp`, `se3.hpp`, `dual_quat.hpp`, `transition.hpp`: Camera framing, snapshots, OBJ dumps, and recording hooks.

### `windychien/` — Knots & Braids (6 headers)
- `windychien/braid.hpp`, `windychien/catalog.hpp`: Loads knots/braids from `assets/knots/` (`braids.json`, `ht_braids.json`, `stoimenov_braid.out`), builds procedural knots/weaves (`"plain_weave"`, `"triangles"`, `"random"`, `"torus"`, `"rational"`, `"pretzel"`), and constructs Cromwell `arc_grid_diagram`s.
- `windychien/planar_rod.hpp`, `windychien/layout.hpp`, `windychien/wrap.hpp`, `windychien/knot_config.hpp`: Converts `windychien::braid` into planar rods, zero-twist 3D/arc layouts (`sphere_circle`, `baseball_seam`, `saddle`, `torus_sleeve`, `stadium`, `planar_annulus`, `arc_grid`, `arc_book`), intro wrap animations, and the bundled `knot_config`.

### Legacy Siblings Outside `include/gaudi/`
- `include/GaudiGraphics/` and `include/GaudiMath/`: Legacy OpenGL/NanoGUI viewer and old math typedefs (only used by legacy GL projects or WASM). New code uses `include/gaudi/common.h` and `include/gaudi/vermeer/`.
