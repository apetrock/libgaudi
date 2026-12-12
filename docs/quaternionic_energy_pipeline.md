# Quaternionic energy → ADMM constraint pipeline

Mandatory for every TODO #1 catalog energy. Exemplars: soft loxodrome
([`quaternionic_loxodrome.py`](../scripts/sympy/cr_poisson/quaternionic_loxodrome.py),
[`e3_loxodrome_admm.py`](../scripts/sympy/cr_poisson/e3_loxodrome_admm.py),
[`quaternionic_loxodrome.hpp`](../include/gaudi/hepworth/block/quaternionic_loxodrome.hpp));
Armon chiral
([`quaternionic_chiral.py`](../scripts/sympy/cr_poisson/quaternionic_chiral.py),
[`e3_chiral_admm.py`](../scripts/sympy/cr_poisson/e3_chiral_admm.py),
[`quaternionic_chiral.hpp`](../include/gaudi/hepworth/block/quaternionic_chiral.hpp)).
MATH.md §19.24.

## Catalog status

| Energy | Sympy/FD | Python ADMM | C++ GN | Probe |
|--------|----------|-------------|--------|-------|
| loxodrome | yes | yes | yes | `wlox=` `loxo=` (+ shared `wrest=` `wvol=`) |
| Armon chiral | yes, ring (H, z) | strip yes | yes, position+frame J | `warmon=` `ak0=` `teff=` |
| writhe cross | yes, ∇κ₂ × e1 | torus yes | yes, position+frame J | `wbeta=` `beta=` |
| loxodrome / Hopf / twist | immersion residual in ADMM | retargeted | edge_gn / loxodrome position columns | same probes |
| twist bifurcation | yes (4 kinds) | torus yes | yes | `wbifur=` `bifur=` `bdrive=` `mgamma=` (+ `wlength=`) |
| Hopf torus | yes | torus yes | yes | `whopf=` `H0=` `zabs=` `hpsi=` (+ `wrest=`) |
| Willmore proxy | yes | torus+sphere yes | yes | `wwill=` `wpinch=huber|cross` `rmin=` (+ `wlength=` `wvol=`) |
| CMC / tension | yes | torus yes | yes | `wcmc=` `cmcmode=constant|mean` `cmch0=` `cmcaxis=isotropic\|anisotropic\|k0\|k1` `cmcb=` `cmcangle=` `cmwind=` (+ `wlength=` `wvol=`); k0 = larger \|κ\| |
| Dupin (characteristic lines) | yes | torus yes | yes | `wdupin=` (alias `dupin=`) `dchan=k0\|k1\|both` `dumbilic=` (+ `wlength=`) |
| gradtl (traceless Dirichlet) | yes | torus yes; edge projection lands | yes | `wgradtl=` (+ `wlength=`) |
| Frank (phase of z) | no | no | yes | `wfrank=` `fumbilic=` |
| max curvature (softplus spoke) | no | no | yes | `wkmax=` `kmrmin=` `kmkmax=` `kmbeta=` |
| shape memory (visco-elastic) | no | no | yes | `wsmem=` `smode=full\|aniso\|mean` `screep=` |

Projection rows (2026-11-18), off by default. CMC and Armon use `ring_dir`
as the variation and a local prox (`shape_projection.py`,
`e3_shape_projection_admm.py`, `quaternionic_shape_projection.hpp`).
Probe `cmcproj=1` `armonproj=1`. Gradtl's edge projection lands in
`quaternionic_gradtl.py`; it is not a C++ row yet. Willmore's edge map
`ω^tan ← 0` lands, and a refreshed mesh step takes the twist from 1.87 to
0.054; a frozen Jacobian climbs, so `willmore_quat` stays Gauss-Newton.
Dupin, writhe, loxodrome, Hopf, and twist stay Gauss-Newton.

Metric hold is **not** nested under quat targets: per-metric
`position.length|area|bend|volume` each with `.rest` + sibling `w_*`
(probe `wlength=` `warea=` `wbend=` `wvol=`; old `wrest=` / `*rest=` /
`qvol=` aliases map to length / volume). Osculating-torus landing (+ fan
volume) is also under `position` (`wotorus=`); demo `shape_distortion` is
gone — catalog energies replace it.

Armon and the writhe cross are shape-space energies on the one-ring `(H, z)` (`quaternionic_ring.hpp`). `N = Y e3 Ȳ` is the only frame reading, so the spin column of `dN/dξ` is identically zero. A frame-only gradient is a failed check. Loxodrome, Hopf, and twist still use the edge immersion and are the next ring rewrites.

Scaffold: [`scaffold_quaternionic_energy.py`](../scripts/sympy/cr_poisson/scaffold_quaternionic_energy.py) + shared
[`quaternionic_common.py`](../scripts/sympy/cr_poisson/quaternionic_common.py) /
[`quaternionic_edge_gn.hpp`](../include/gaudi/hepworth/block/quaternionic_edge_gn.hpp).

## Stages (do not skip)

1. **Continuous `E`** on edge Darboux twists. Geometric readings use world
   `ω_world = log(Y_j Y_i^{-1}) = R(Y_i) ω_body` against world `(t,b)`.
   Willmore-proxy and CMC/tension are concrete `E(κ_n,τ_g)` on those readings
   (shape-space tension through this pathway — not spoke posing).
2. **Discrete residual** `r` with `E = ½ Σ |r|^2` (document weight / length scaling).
3. **Sympy CoV + FD** on live `dω_world/dξ = R Jr_inv(ω_body)` (Yi left).
   C++ GN freezes `R` and uses `R Jl_inv(wb)` / `R Jr_inv(wb)`. Rel err ≲ 1e-5.
4. **Local proximal** when closed-form exists (loxodrome: `ω^tan ← ω̄`); else keep GN `J` from CoV.
5. **Python ADMM** accept: idle hold; drive keeps ≥65% area; unrealizable keeps finite `|C|`, bounded `λ`.
6. **C++ `block_constraint`** on frame DOFs — GN residual (`fill_J` / `add_gradient` / `residual_sq`) or PD `project`/`fill_A` when a true local projector exists. Nest geometry in `*_target` under `quaternionic_config`; weight on the config.
7. **Probe** idle + drive: tube/area do not vanish. Record numbers in MATH §19.24.

## Forbidden

- Delivering a catalog energy via `frame_rows::set_spoke_targets` / chiral-style curvature posing.
- Marking TODO #1 items done on packaging alone (config nest without the constraint).
- Shipping C++ before Python ADMM PASS.

## File naming

| Layer | Path |
|-------|------|
| Sympy / FD | `scripts/sympy/cr_poisson/quaternionic_<name>.py` |
| Python ADMM | `scripts/sympy/cr_poisson/e3_<name>_admm.py` |
| C++ constraint | `include/gaudi/hepworth/block/quaternionic_<name>.hpp` |
| Demo wire | `quaternionic_config` + `push_<name>` in `monge_fairing_demo.hpp` |
| Probe flags | document next to MATH §19.24 |

## Cursor rule

See [`.cursor/rules/quaternionic-energy-pipeline.mdc`](../.cursor/rules/quaternionic-energy-pipeline.mdc).
