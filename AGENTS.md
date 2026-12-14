# libGaudi — Repository Map & Agent Context

C++20, header-mostly topological dynamic mesh, Cosserat rod, differential geometry, and projective-dynamics / Gauss-Newton / quaternionic shape solver library, paired with WebGPU (`libvermeer`) visual demos and a SymPy/Python prototyping & codegen pipeline.

## Working Rules (always apply)

Mirrors `.cursor/rules/*.mdc` so all agents follow the same repo conventions:

1. **Backlog (`docs/TODO.md`)**: Read `docs/TODO.md` before choosing work. When the user adds, finishes, or reorders an item, update `docs/TODO.md` in the same turn. Never silently drop unrelated items.
2. **Reference papers (`reference/MANIFEST.md`)**: Before proposing or re-deriving a geometry/simulation method, skim `reference/MANIFEST.md` by tags/keywords, read `summary` and `maps_to`, and only open/extract PDFs (`python3 reference/pdf_text.py chunk reference/<file>.pdf`) when implementing details. Cite by title + filename.
3. **Config initializers**: When writing or editing a config or target aggregate in C++, spell out **every** field in the designated initializer (including nested structs and zero/default values). Never omit knobs or silently change the user's tuned values.
4. **Quaternionic catalog energies (TODO #1)**: Mandatory end-to-end gate in `docs/quaternionic_energy_pipeline.md`: continuous `E` → discrete residual → SymPy CoV + FD check → Python ADMM PASS → C++ `block_constraint` → headless probe → update `scripts/sympy/cr_poisson/MATH.md` §19.24 and `docs/TODO.md` #1. Do **not** route catalog energies through `frame_rows::set_spoke_targets`.
5. **Reading queue (`reference/reading_lists/INDEX.md`)**: Periodically check `last_refreshed` (> 30 days) and remaining `queued` count (< 2). When stale/low, prompt the user to refresh with a new 4-paper monthly pack of non-SIGGRAPH geometry/physics/topology papers mapped to `libgaudi` (`reference/reading_lists/YYYY-MM.md`, with plain-English math guides and prototype hooks, avoiding duplicates in `reference/MANIFEST.md` and `INDEX.md`). Update paper statuses (`queued` / `reading` / `done` / `skipped`) when the user reads or finishes one.

## Directory Map & Breadcrumbs

| Path | Role | Status | Deeper context |
| :--- | :--- | :--- | :--- |
| `include/gaudi/` | Core header-only C++20 library (artist-named namespaces) | **Active** | [`include/gaudi/AGENTS.md`](include/gaudi/AGENTS.md) |
| `include/gaudi/hepworth/` | Block projective dynamics, Gauss-Newton, E3 contact net, quaternionic energies | **Active** (mixed with legacy) | [`include/gaudi/hepworth/AGENTS.md`](include/gaudi/hepworth/AGENTS.md) |
| `include/gaudi/duchamp/` | Simulation demos, Vermeer adapters, force/PDE modules | **Active** (mixed with legacy) | [`include/gaudi/duchamp/AGENTS.md`](include/gaudi/duchamp/AGENTS.md) |
| `scripts/sympy/` | SymPy derivations, C++ Eigen codegen (`generated/`), `cr_poisson/` ADMM + `MATH.md` | **Active** | [`scripts/sympy/AGENTS.md`](scripts/sympy/AGENTS.md) |
| `tests/` | Headless test runners, smoke tests, and numeric probes (`include/gaudi/test/` holds suites) | **Active** | [`tests/AGENTS.md`](tests/AGENTS.md) |
| `docs/` | Living `TODO.md`, `TESTING.md`, pipeline spec, plus design plans & TDDs | **Mixed** | [`docs/AGENTS.md`](docs/AGENTS.md) |
| `projects/vermeer_*` | Native WebGPU viewer executables (enabled via `-DGAUDI_WITH_VERMEER=ON`) | **Active** | `cmake/gaudi_vermeer.cmake` |
| `projects/<other>` | Legacy OpenGL / NanoGUI executables (`-DGAUDI_WITH_GL=ON`) | **Legacy** | `cmake/gaudi_gl.cmake` |
| `src/` | Minimal `.cpp` files: explicit ARP instantiations + per-backend logger impls | **Active** | `cmake/gaudi_headless.cmake` |
| `cmake/` | Modular CMake targets (`gaudi::core`, `gaudi::headless`, `gaudi::vermeer`, `gaudi::gl`) | **Active** | `CMakeLists.txt` |
| `assets/` | Test `.obj` meshes (`models/obj/`) and knot/braid catalogs (`knots/`) | **Active** | `assets/README.md` |
| `reference/` | Local geometry/physics paper PDFs + searchable index + reading queue + `pdf_text.py` | **Active** | `reference/MANIFEST.md`, `reference/reading_lists/INDEX.md` |
| `ext/` | Submodules: `eigen`, `spectra`, `libvermeer`, `liblombardi`, `nanogui`, `nlohmann`, `SuiteSparse` | **Vendor** | `.gitmodules` |
| `js/` | React Three Fiber + Emscripten WASM frontend (`@gaudi/physics-components`) | **Secondary** | `js/README.md`, `js/WASM_WORKFLOW.md` |
| `notebooks/` | Exploratory Jupyter notebooks | **Scratch** | — |
| `dump/` | Runtime logs, `.obj` dumps, and Vermeer `.mp4` captures (gitignored) | **Generated** | — |

> **Build convention**: Use `gaudi.py` so out-of-source builds consistently land in `build_test`, `build_vermeer`, `build_gl_viewers`, and `*_asan` (all ignored by `.gitignore`).

## Artist-Namespace Decoder (`include/gaudi/`)

- **`asawa`** (Ruth Asawa): Pointerless, dataless half-edge `shell`, Cosserat `rod`, `graph`, dynamic topology ops & QC.
- **`arp`** (Jean Arp): Spatial acceleration — BVH, AABB, Morton codes, ray/simplex queries, Procrustes pyramid.
- **`albers`** (Josef/Anni Albers): Implicit/analytic geometry fitting & Lie-sphere / Darboux / Dupin / Möbius contact energies.
- **`calder`** (Alexander Calder): Hierarchical Barnes-Hut integrators, fast winding numbers, tangent-point repulsion, MLS jet bootstrap.
- **`kusama`** (Yayoi Kusama): Mesh PDE & differential operators — Laplacians, diffusion, reaction-diffusion (`rx/`), principal curvature, Weingarten, contact net.
- **`hepworth`** (Barbara Hepworth): Block projective dynamics / Gauss-Newton / quaternionic constraint solver.
- **`duchamp`** (Marcel Duchamp): End-to-end demos, simulation configs/adapters, reusable modules.
- **`vermeer`** (Johannes Vermeer): WebGPU viewer host/runtime/playback bridging `duchamp::demo_trait` to `ext/libvermeer`.
- **`windychien`** (Windy Chien): Knot & braid catalog loader and generator (`assets/knots/`).

## Build, Test & Run (`gaudi.py`)

Prefer `python3 gaudi.py` over manual CMake invocations:

```bash
python3 gaudi.py list                       # Show all enabled/disabled targets & profiles
python3 gaudi.py test                       # Configure + build + run headless gaudi_tests (build_test/)
python3 gaudi.py test --asan                # Same with ASan+UBSan (build_test_asan/)
python3 gaudi.py build <target>             # Build a Vermeer, GL, or test target
python3 gaudi.py run <vermeer_target> --no-record   # Run WebGPU demo without FFmpeg capture
```

For standalone CTest targets or headless probes (e.g. `principal_curvature_probe`, `contact_net_tests`, `shell_qc_tests`), build and run inside `build_test/`:

```bash
cmake --build build_test --target principal_curvature_probe -j
./build_test/tests/principal_curvature_probe --help
ctest --test-dir build_test --output-on-failure
```

## Key Architectural Invariants

- **Header-mostly with `scripts/sympy/generated/` on include path**: `gaudi::core` exposes `include/`, `ext/`, `ext/eigen`, `ext/spectra/include`, and `scripts/sympy/generated/`.
- **Backend-swappable loggers**: Same headers (`gaudi/logger.hpp`, `gaudi/geometry_logger.hpp`), different `.cpp` backends linked per build mode (`gaudi::headless` → `src/geometry_logger.cpp` + `src/terminal_logger_impl.cpp`; `gaudi::vermeer` → `src/vermeer/geometry_logger_impl.cpp`; WASM → `js/wasm/`).
- **Explicit template instantiations**: `GAUDI_USE_EXPLICIT_INSTANTIATIONS=ON` compiles `src/gaudi_arp_instantiations.cpp` into `gaudi_library` to cut rebuild times.
- **Asset resolution**: CMake defines `GAUDI_REPO_ROOT`; loaders resolve `assets/...` relative to repo root (`include/gaudi/paths.hpp`, `asawa/shell/asset_loader.hpp`).
