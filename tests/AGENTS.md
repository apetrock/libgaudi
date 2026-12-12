# `tests/` — Headless Tests, Smoke Checks & Numeric Probes

Parent context: [`../AGENTS.md`](../AGENTS.md).
Framework reference: [`../docs/TESTING.md`](../docs/TESTING.md).

All targets in `tests/CMakeLists.txt` link only `gaudi::core` and `gaudi::headless` (no OpenGL, no WebGPU).

## Where Tests Live (Two-Location Layout)

1. **Test suites (header-only)**: `include/gaudi/test/*.hpp` (~58 headers) using the custom `GAUDI_TEST(name)` / `GAUDI_ASSERT` / `GAUDI_EXPECT` macros from `include/gaudi/test/test.hpp`.
2. **Executable drivers**: `tests/*.cpp`, registered in `tests/CMakeLists.txt`.

## Targets in `tests/CMakeLists.txt`

### CTest-Registered Test Executables
- **`gaudi_tests`** (`gaudi_tests.cpp` + `liblombardi_tests.cpp`): Main aggregate runner including ~35 `include/gaudi/test/*_tests.hpp` suites (BVH, Morton, Calder winding, Darboux/cyclide, rod & shell dynamics, slab prism, fields, dipole tunneling, braids, Procrustes pyramid, tangent-point, etc.).
- **Focused unit/regression suites**:
  - `contact_net_tests` — E3 contact net, frame rows, quaternionic energies (`test/contact_net_tests.hpp`, `test/chiral_tests.hpp`).
  - `lie_sphere_tests` — Lie sphere geometry & contact energies (`test/lie_sphere_tests.hpp`).
  - `amap_tests` — AMAP / Möbius energy tests (`test/amap_tests.hpp`).
  - `shell_qc_tests` — `asawa::shell` invariants & remeshing element QC (`test/shell_qc_tests.hpp`, `test/shell_traversal_tests.hpp`).
  - `weingarten_tests` — CR Weingarten solver & edge shape fairing (`test/weingarten_tests.hpp`).
  - `principal_curvature_tests` — Kusama principal curvature solver (`test/principal_curvature_tests.hpp`).
- **Smoke tests**: `monge_fairing_smoke`, `slab_prism_smoke`, `vector_dirichlet_smoke`, `spectral_smoke`, `anisotropic_cotan_smoke`.

### Headless Diagnostic Probes (built in `build_test/tests/`, not CTest)
- **`principal_curvature_probe`**: Primary headless CLI driver for `monge_fairing_demo` / E3 contact net / quaternionic catalog energies (supports flags like `wlox=`, `warmon=`, `whopf=`, `wbifur=`, `wwill=`, `wcmc=`, `wdupin=`, `wgradtl=`, `wfrank=`, `wkmax=`, `wsmem=`, `cnetproj=`, `cmcproj=`, `armonproj=`, etc.).
- **`osculating_torus_probe`**: Osculating torus fitting & landing probe.
- **`pierce_audit`** (`pierce_audit_main.cpp`): Slab pierce failure audit driver.

## Common Commands

```bash
# Run main gaudi_tests via CLI helper
python3 gaudi.py test
python3 gaudi.py test --asan

# Run all CTest targets
ctest --test-dir build_test --output-on-failure

# Build & run a specific test or probe
cmake --build build_test --target contact_net_tests principal_curvature_probe -j
./build_test/tests/contact_net_tests
./build_test/tests/principal_curvature_probe
```
