# `scripts/sympy/` — Symbolic Derivations, C++ Codegen & `cr_poisson/` Prototypes

Parent context: [`../../AGENTS.md`](../../AGENTS.md).
Related docs: [`../../docs/quaternionic_energy_pipeline.md`](../../docs/quaternionic_energy_pipeline.md) | [`README.md`](README.md).

This directory hosts two closely connected Python/SymPy workflows that feed directly into C++ (`include/gaudi/albers/` and `include/gaudi/hepworth/block/`).

## Environment

```bash
cd scripts/sympy
source .venv/bin/activate   # or scripts/sympy/.venv/bin/python3
```

Symbolic pickle caches live in `scripts/sympy/.cache/` (delete `.cache/` if changing `compose.py` or `shape_fcn.py`).

## 1. Symbolic Codegen & Geometry Prototyping (`scripts/sympy/*.py`)

- **C++ Eigen codegen (`generate.py` → `generated/*.hpp`)**:
  - `scripts/sympy/generated/` is directly on `gaudi::core`'s CMake include path (`cmake/gaudi_core.cmake`).
  - Core generator modules: `generate.py`, `compose.py`, `eigen_printer.py`, `albers_printer.py`, `darboux.py`, `quadric.py`, `shape_fcn.py`, `slab_field_energy.py`, `slab_cap_solid_angle.py`, `cyclide_smooth.py`, `shape_operator_fit.py`.
  - Verify with `python3 -m pytest test.py -v` or script-specific `--fd-check` flags. See [`README.md`](README.md) for CLI flags.
- **Lie-sphere / contact / knot / tangent-point / Dupin prototypes**:
  - `lie_*.py` (`lie_contact_lift_energy.py`, `lie_dipole_fit_energy.py`, `lie_knoppel_rolling.py`, `lie_rolling_*.py`, `lie_tp_*.py`, `lie_soft_sigma_pipeline.py`), `mobius_knot_energy.py`, `darboux_joint_*.py`, `dupin_*_energy.py`, `ellipse_chord_energy.py`, `ellipsoid_*.py`, `tangent_point_*.py`, `tp_*.py`, `hopf_*.py`, `torus_knot_galerkin_dg.py`.

## 2. E3 Contact Net & Quaternionic Energy Pipeline (`scripts/sympy/cr_poisson/`)

This is the mathematical lab and mandatory gate for TODO #1 (`docs/quaternionic_energy_pipeline.md`):

- **`MATH.md`**: The living mathematical ledger for the CR shape operator, exponent solver, Lie/Dupin Poisson work, E3 contact net (§19), cross-ratio/triangle shear projections (§20), store-free contact projections (§21), and CMC/Armon projections (§22). Always record derivations and probe numbers in §19.24 when adding/updating a quaternionic catalog energy.
- **Scaffolding & shared utilities**: `quaternionic_common.py`, `scaffold_quaternionic_energy.py`, `check_quat_injection.py`, `check_metric_ring.py`, `quat_store.py`, `metric_ring.py`, `contact_projection.py`, `shape_projection.py`.
- **Per-energy pairs** (SymPy CoV + FD check, then Python ADMM acceptance):
  - `quaternionic_<name>.py` — continuous/discrete residual, SymPy CoV, finite-difference check (`dω_world/dξ = R Jr_inv(ω_body)`).
  - `e3_<name>_admm.py` — E3 ADMM prototype on torus/strip/sphere (idle hold, drive keeps ≥65% area, bounded duals).
  - Existing catalog modules: `loxodrome`, `chiral`, `hopf`, `twist_bifurcation`, `willmore`, `cmc`, `dupin`, `gradtl`, `writhe`, `contact_projection`, `shape_projection`.
