#!/usr/bin/env python3
"""Global rolling twist as a Lie Gagliardo / Douglas H^{1/2} seminorm.

MATH.md §18.9.3 + rolling connection. Contact elements Y_i = (x_i, F_i) with
Frenet F=[T|B|N]. Bilocal rolling distance from g_{ij}∈SE(3)⊂O(4,2):

  (ω,u) = se3_log(R,t),   R F_i = F_j,  t = x_j − R x_i

  d_twist(Y_i,Y_j) = |ω · T̂|          # global rolling twist
  d_roll(Y_i,Y_j)  = |ω|               # full rotational rolling

Gagliardo (s=1/2, p=2) / Douglas slot:

  E_gag = Σ_{i<j} d(Y_i,Y_j)² μ_ij

with Lie point-sphere measure (≡ Euclidean Douglas up to 2×)

  μ_ij = w_i w_j / (|⟨p_i,p_j⟩| + ε) ,   ⟨p(x),p(y)⟩ = −½|x−y|²

Repulsion = Doyle–Schramm on the congruence (sized canal Σ), not point-
leaf KS Möbius:
  E_DS = Σ_{i<j} w_i w_j / (|⟨Σ_i,Σ_j⟩|+ε)^p
TP-cousin in Lie coords; BH target on `lie_sphere_tree`. Point-leaf
Möbius (`w_mob`) remains optional / ablation only.

Adjacent-only μ recovers local connection twist². Full bilocal is the
nonlocal object Wr² was approximating in the wrong space.

Run:
  python3 scripts/sympy/lie_rolling_gagliardo.py --probes
  python3 scripts/sympy/lie_rolling_gagliardo.py --stadium
  python3 scripts/sympy/lie_rolling_gagliardo.py --sheet
  python3 scripts/sympy/lie_rolling_gagliardo.py --sheet --ds
  python3 scripts/sympy/lie_rolling_gagliardo.py --sheet --ds --roll 4
  python3 scripts/sympy/lie_rolling_gagliardo.py --sheet --fair
  python3 scripts/sympy/lie_rolling_gagliardo.py --knot 5_2 --fair
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import numpy as np

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from lie_channel_ds_roll import (  # noqa: E402
    DEFAULT_THETA,
    energy_ds_size,
    energy_elastic,
    energy_kappa_var,
    energy_planarity_beta,
    energy_roll,
    osculating_section,
)
from lie_contact_lift_energy import lie_dot, lie_point  # noqa: E402
from lie_rolling_connection import (  # noqa: E402
    center_and_scale,
    energy_grad_fd,
    frenet_frames,
    rolling_map,
    rms_radius,
    sobolev_precond,
)
from lie_rolling_willmore import helix_stadium, min_self_distance  # noqa: E402
from mobius_knot_energy import (  # noqa: E402
    discrete_circle,
    edge_weights,
    energy_mobius_ks,
    grad_mobius_ks,
    two_near_circles,
)

EPS = 1e-14


def _ring(i: int, j: int, n: int) -> int:
    return min((i - j) % n, (j - i) % n)


def pair_measure_lie_points(
    x: np.ndarray, *, skip: int = 1, eps: float = 1e-10
) -> np.ndarray:
    """μ_ij = w_i w_j / (|⟨p_i,p_j⟩|+ε)  (Douglas / Lie point-sphere)."""
    n = len(x)
    w = edge_weights(x)
    P = np.stack([lie_point(x[i]) for i in range(n)])
    mu = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            if _ring(i, j, n) <= skip:
                continue
            g = abs(float(lie_dot(P[i], P[j]))) + eps
            m = float(w[i] * w[j] / g)
            mu[i, j] = mu[j, i] = m
    return mu


def pair_measure_euclid(
    x: np.ndarray, *, skip: int = 1, eps: float = 1e-10
) -> np.ndarray:
    """μ_ij = w_i w_j / (|x_i−x_j|² + ε) — classical Douglas."""
    n = len(x)
    w = edge_weights(x)
    mu = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            if _ring(i, j, n) <= skip:
                continue
            r2 = float(np.sum((x[i] - x[j]) ** 2)) + eps
            m = float(w[i] * w[j] / r2)
            mu[i, j] = mu[j, i] = m
    return mu


def rolling_pair_data(
    x: np.ndarray, *, n0: int = 0
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Per-pair (i<j unused; full n×n) twist and |ω| from rolling maps.

    Returns (twist, omega_norm, T) with twist[i,j] = ω·T̂ for the map i→j.
    """
    T, B, N, _ = frenet_frames(x, n0=n0)
    n = len(x)
    twist = np.zeros((n, n))
    onorm = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            _, om, _ = rolling_map(x, T, B, N, i, j)
            t_hat = T[i] + T[j]
            tn = float(np.linalg.norm(t_hat))
            t_hat = t_hat / tn if tn > EPS else T[i]
            twist[i, j] = float(np.dot(om, t_hat))
            onorm[i, j] = float(np.linalg.norm(om))
    return twist, onorm, T


def energy_gagliardo_rolling(
    x: np.ndarray,
    *,
    n0: int = 0,
    skip: int = 1,
    mode: str = "twist",
    measure: str = "lie",
) -> float:
    """Σ_{i<j} d(Y_i,Y_j)² μ_ij — global rolling Gagliardo.

    mode: 'twist' → (ω·T)² ; 'roll' → |ω|²
    measure: 'lie' point-sphere ; 'euclid' Douglas chord
    """
    mu = (
        pair_measure_lie_points(x, skip=skip)
        if measure == "lie"
        else pair_measure_euclid(x, skip=skip)
    )
    twist, onorm, _ = rolling_pair_data(x, n0=n0)
    n = len(x)
    E = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            if mu[i, j] <= 0.0:
                continue
            d2 = twist[i, j] ** 2 if mode == "twist" else onorm[i, j] ** 2
            # symmetrize i→j and j→i (logs need not match under sampling)
            d2 = 0.5 * (d2 + (twist[j, i] ** 2 if mode == "twist" else onorm[j, i] ** 2))
            E += mu[i, j] * d2
    return float(E)


def energy_ds_congruence(
    x: np.ndarray,
    *,
    n0: int = 0,
    theta: float = DEFAULT_THETA,
    skip: int = 2,
    eps: float = 1e-4,
    p: float = 2.0,
    kind: str = "sized",
) -> float:
    """Doyle–Schramm / soft contact on the Lie congruence Σ.

    kind='sized': Σ = θπ + κP (canal; default θ=0.1)
    kind='osculating': curvature spheres κP+π
    """
    if kind == "osculating":
        # Same soft kernel as energy_ds_size but on osculating Σ.
        n = len(x)
        S = osculating_section(x, n0=n0)
        w = edge_weights(x, n0)
        E = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                if _ring(i, j, n) <= skip:
                    continue
                G = abs(float(lie_dot(S[i], S[j])))
                E += float(w[i] * w[j] / (G + eps) ** p)
        return float(E)
    return float(
        energy_ds_size(
            x, theta, n0=n0, skip_adjacent=skip, eps=eps, p=p
        )
    )


def energy_total(
    x: np.ndarray,
    *,
    n0: int = 0,
    w_gag: float = 1.0,
    w_mob: float = 0.0,
    w_ds: float = 0.0,
    w_roll: float = 0.0,
    w_beta: float = 0.0,
    w_elast: float = 0.0,
    w_kvar: float = 0.0,
    mode: str = "twist",
    measure: str = "lie",
    skip: int = 1,
    ds_kind: str = "sized",
    theta: float = DEFAULT_THETA,
) -> float:
    """Gagliardo + congruence DS + optional elastic; Möbius only if w_mob>0."""
    E = w_gag * energy_gagliardo_rolling(
        x, n0=n0, skip=skip, mode=mode, measure=measure
    )
    if w_ds != 0.0:
        E += w_ds * energy_ds_congruence(
            x, n0=n0, theta=theta, skip=max(skip + 1, 2), kind=ds_kind
        )
    if w_mob != 0.0:
        E += w_mob * float(energy_mobius_ks(x, n0=n0))
    if w_roll != 0.0:
        E += w_roll * float(energy_roll(x, n0=n0))
    if w_beta != 0.0:
        E += w_beta * float(energy_planarity_beta(x, n0=n0))
    if w_elast != 0.0:
        E += w_elast * float(energy_elastic(x, n0=n0))
    if w_kvar != 0.0:
        E += w_kvar * float(energy_kappa_var(x, n0=n0))
    return float(E)


def energy_total_grad(
    x: np.ndarray,
    *,
    n0: int = 0,
    w_gag: float = 1.0,
    w_mob: float = 0.0,
    w_ds: float = 0.0,
    w_roll: float = 0.0,
    w_beta: float = 0.0,
    w_elast: float = 0.0,
    w_kvar: float = 0.0,
    mode: str = "twist",
    measure: str = "lie",
    skip: int = 1,
    ds_kind: str = "sized",
    theta: float = DEFAULT_THETA,
) -> np.ndarray:
    """FD on Gagliardo/DS/fairing; analytic ∇Möbius only if w_mob>0."""
    g = np.zeros_like(x)
    if w_gag != 0.0:
        g = g + w_gag * energy_grad_fd(
            x,
            energy_gagliardo_rolling,
            n0=n0,
            skip=skip,
            mode=mode,
            measure=measure,
        )
    if w_ds != 0.0:
        g = g + w_ds * energy_grad_fd(
            x,
            energy_ds_congruence,
            n0=n0,
            theta=theta,
            skip=max(skip + 1, 2),
            kind=ds_kind,
        )
    if w_mob != 0.0:
        g = g + w_mob * grad_mobius_ks(x, n0=n0)
    if w_roll != 0.0:
        g = g + w_roll * energy_grad_fd(x, energy_roll, n0=n0)
    if w_beta != 0.0:
        g = g + w_beta * energy_grad_fd(x, energy_planarity_beta, n0=n0)
    if w_elast != 0.0:
        g = g + w_elast * energy_grad_fd(x, energy_elastic, n0=n0)
    if w_kvar != 0.0:
        g = g + w_kvar * energy_grad_fd(x, energy_kappa_var, n0=n0)
    return g


def flow_step(
    x: np.ndarray,
    *,
    dt: float = 0.15,
    sobolev_lam: float = 4.0,
    pin_scale: bool = True,
    max_bt: int = 12,
    **ekw,
) -> tuple[np.ndarray, float, float, bool]:
    rms0 = rms_radius(x)
    E0 = energy_total(x, **ekw)
    g = energy_total_grad(x, **ekw)
    num = float(np.sum(g * x))
    den = float(np.sum(x * x))
    if den > 1e-30:
        g = g - (num / den) * x
    if sobolev_lam > 0.0:
        g = sobolev_precond(g, lam=sobolev_lam)
    dmax = float(np.max(np.linalg.norm(g, axis=1)))
    if dmax < 1e-15:
        return x, E0, E0, False
    delta = g / dmax
    step = dt
    best, E1, ok = x, E0, False
    for _ in range(max_bt):
        trial = x - step * delta
        if pin_scale:
            trial = center_and_scale(trial, rms0)
        else:
            trial = trial - trial.mean(axis=0)
        Et = energy_total(trial, **ekw)
        if Et < E1 - 1e-14:
            best, E1, ok = trial, Et, True
            break
        step *= 0.5
    return best, E0, E1, ok


# ---------------------------------------------------------------------------
# Probes
# ---------------------------------------------------------------------------


def probe_measures_match() -> None:
    """Point-sphere Lie μ = 2 · Euclid μ (⟨p,p⟩=−½r²)."""
    x = discrete_circle(24, 1.0)
    ml = pair_measure_lie_points(x, skip=1)
    me = pair_measure_euclid(x, skip=1)
    # compare upper triangle ratios where both > 0
    ratios = []
    n = len(x)
    for i in range(n):
        for j in range(i + 1, n):
            if me[i, j] > 0 and ml[i, j] > 0:
                ratios.append(ml[i, j] / me[i, j])
    r = float(np.mean(ratios))
    print(f"  μ_lie / μ_euclid mean={r:.4f} (expect ~2)")
    assert abs(r - 2.0) < 0.05


def probe_circle_gag_flat() -> None:
    x = discrete_circle(28, 1.0)
    Et = energy_gagliardo_rolling(x, mode="twist")
    Er = energy_gagliardo_rolling(x, mode="roll")
    print(f"  circle: E_gag_twist={Et:.3e} E_gag_roll={Er:.3e}")
    assert Et < 1e-4


def probe_stadium_raises() -> None:
    circ = discrete_circle(36, 1.0)
    stad = helix_stadium(n_helix=16, n_cap=6, turns=3.0, length=2.0, r=0.26)
    stad = center_and_scale(stad, rms_radius(circ))
    tc = energy_gagliardo_rolling(circ, mode="twist")
    ts = energy_gagliardo_rolling(stad, mode="twist")
    print(f"  gag_twist circle vs stadium: {tc:.3e} vs {ts:.3e}")
    assert ts > tc * 10


def probe_ds_raises_near() -> None:
    """Congruence DS rises as two components approach (far-pair soft contact)."""
    gaps = [1.0, 0.35, 0.12]
    Es = []
    for g in gaps:
        x, n0 = two_near_circles(10, 1.0, g)
        Es.append(energy_ds_congruence(x, n0=n0, kind="sized"))
    print(f"  DS sized gap raise: {gaps} → {[f'{e:.3e}' for e in Es]}")
    assert Es[0] < Es[1] < Es[2]


def probe_stadium_flow(*, with_ds: bool = False) -> None:
    """Kill: global rolling Gagliardo (+ congruence DS) moves."""
    seed = helix_stadium(n_helix=14, n_cap=6, turns=3.0, length=2.0, r=0.26)
    kw = dict(
        w_gag=1.0,
        w_mob=0.0,
        w_ds=0.35 if with_ds else 0.0,
        mode="twist",
        measure="lie",
        ds_kind="sized",
    )
    tag = "gag+DS" if with_ds else "gag"
    E0 = energy_total(seed, **kw)
    g0 = energy_gagliardo_rolling(seed, mode="twist", measure="lie")
    d0 = energy_ds_congruence(seed, kind="sized") if with_ds else 0.0
    self0 = min_self_distance(seed)
    x = seed.copy()
    accepts = 0
    for _ in range(20):
        x, _, _, ok = flow_step(x, dt=0.18, sobolev_lam=5.0, **kw)
        accepts += int(ok)
    E1 = energy_total(x, **kw)
    g1 = energy_gagliardo_rolling(x, mode="twist", measure="lie")
    d1 = energy_ds_congruence(x, kind="sized") if with_ds else 0.0
    self1 = min_self_distance(x)
    dx = float(np.max(np.linalg.norm(x - seed, axis=1)))
    extra = f" DS {d0:.3e}→{d1:.3e}" if with_ds else ""
    print(
        f"  stadium [{tag}]: gag {g0:.3e}→{g1:.3e}{extra} E {E0:.3e}→{E1:.3e} "
        f"self {self0:.4f}→{self1:.4f} dx={dx:.3f} accepts={accepts}"
    )
    assert accepts >= 4
    assert g1 < g0 * 0.95
    assert dx > 0.05
    if with_ds:
        assert self1 > self0 * 0.9  # DS should not collapse strands


def repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def load_windychien_xyz(name: str, *, root: Path | None = None) -> np.ndarray:
    """Closed polyline from `build/dump_braid <name>` → `windychien_<name>_comp0.xyz`."""
    root = root or repo_root()
    path = root / "build" / f"windychien_{name}_comp0.xyz"
    if not path.is_file():
        raise FileNotFoundError(
            f"{path} missing — run `./build/dump_braid {name}` first"
        )
    return np.loadtxt(path)


def arc_resample_closed(x: np.ndarray, n_out: int, *, phase: float = 0.37) -> np.ndarray:
    """Arc-length resample; phase offset breaks 4_1 midpoint coincidences."""
    x = np.asarray(x, dtype=float)
    keep = [0]
    for i in range(1, len(x)):
        if np.linalg.norm(x[i] - x[keep[-1]]) > 1e-14:
            keep.append(i)
    x = x[keep]
    e = np.roll(x, -1, axis=0) - x
    d = np.linalg.norm(e, axis=1)
    s = np.concatenate([[0.0], np.cumsum(d)])
    L = float(s[-1])
    s = s[:-1]
    targets = (np.linspace(0.0, L, n_out, endpoint=False) + phase * L / n_out) % L
    out = np.zeros((n_out, 3))
    for i, t in enumerate(targets):
        j = int(np.searchsorted(s, t, side="right") - 1)
        j = max(0, min(j, len(x) - 1))
        j2 = (j + 1) % len(x)
        seg = d[j]
        u = 0.0 if seg < 1e-15 else (t - s[j]) / seg
        out[i] = (1.0 - u) * x[j] + u * x[j2]
    return out


def break_coincidences(
    x: np.ndarray, min_dist: float, *, skip: int = 2
) -> np.ndarray:
    """Push apart non-adjacent near-hits (figure-eight densify midpoints)."""
    x = x.copy()
    n = len(x)
    for _ in range(8):
        moved = False
        for i in range(n):
            for j in range(i + 1, n):
                if _ring(i, j, n) <= skip:
                    continue
                d = float(np.linalg.norm(x[i] - x[j]))
                if d >= min_dist:
                    continue
                mid = 0.5 * (x[i] + x[j])
                direction = x[i] - x[j]
                nn = float(np.linalg.norm(direction))
                if nn < 1e-15:
                    direction = np.array(
                        [
                            np.sin(2.1 * i + 0.3),
                            np.cos(1.7 * i + 0.1),
                            0.4 * ((i % 2) * 2 - 1),
                        ]
                    )
                    direction /= np.linalg.norm(direction)
                else:
                    direction /= nn
                push = 0.5 * max(min_dist, 1e-3)
                nudge = 1e-3 * np.array([np.sin(i + 0.5), np.cos(2 * i), 0.2])
                x[i] = mid + push * direction + nudge
                x[j] = mid - push * direction - 1.3 * nudge
                moved = True
        if not moved:
            break
    return x


def prepare_windychien(
    name: str, *, n_out: int = 40, root: Path | None = None
) -> np.ndarray:
    """Dump braid → arc resample → coincidence break → unit RMS."""
    raw = load_windychien_xyz(name, root=root)
    x = arc_resample_closed(raw, n_out)
    x = center_and_scale(x, 1.0)
    skip = max(2, len(x) // 20)
    self0 = min_self_distance(x, skip=skip)
    floor = max(0.05, 0.35 * self0) if self0 > 1e-8 else 0.08
    x = break_coincidences(x, floor, skip=skip)
    x = center_and_scale(x, 1.0)
    x = break_coincidences(x, 0.06, skip=skip)
    x = center_and_scale(x, 1.0)
    self1 = min_self_distance(x, skip=skip)
    print(
        f"  {name}: raw n={len(raw)} → {len(x)} self={self1:.4f} "
        f"gag={energy_gagliardo_rolling(x, mode='twist'):.3e}"
    )
    if self1 < 1e-4:
        raise RuntimeError(f"{name}: still coincident after break (self={self1})")
    return x


def circ_rms(x: np.ndarray) -> float:
    y = x - x.mean(axis=0)
    r = np.linalg.norm(y, axis=1)
    R = float(r.mean())
    return float(np.sqrt(np.mean((r - R) ** 2)) / max(R, 1e-12))


def write_sheet(
    out_dir: str,
    *,
    seed: np.ndarray | None = None,
    steps: int = 28,
    every: int = 7,
    with_ds: bool = False,
    w_roll: float = 0.0,
    w_beta: float = 0.0,
    w_elast: float = 0.0,
    w_kvar: float = 0.0,
    w_gag: float = 1.0,
    w_mob: float = 0.0,
    w_ds: float = 0.35,
    title: str | None = None,
    dt: float = 0.18,
) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if seed is None:
        seed = helix_stadium(n_helix=14, n_cap=6, turns=3.0, length=2.0, r=0.26)
    kw = dict(
        w_gag=w_gag,
        w_mob=w_mob,
        w_ds=w_ds if with_ds else 0.0,
        w_roll=w_roll,
        w_beta=w_beta,
        w_elast=w_elast,
        w_kvar=w_kvar,
        mode="twist",
        measure="lie",
        ds_kind="sized",
    )
    os.makedirs(out_dir, exist_ok=True)
    x = seed.copy()
    frames = [(0, x.copy())]
    fair_on = w_beta != 0.0 or w_elast != 0.0 or w_kvar != 0.0 or w_roll != 0.0

    def st(xi):
        skip = max(2, len(xi) // 20)
        return {
            "gag": energy_gagliardo_rolling(xi, mode="twist", measure="lie"),
            "self": min_self_distance(xi, skip=skip),
            "E": energy_total(xi, **kw),
            "ds": energy_ds_congruence(xi, kind="sized") if with_ds else 0.0,
            "roll": float(energy_roll(xi)) if w_roll != 0.0 else 0.0,
            "beta": float(energy_planarity_beta(xi)) if w_beta != 0.0 else 0.0,
            "elast": float(energy_elastic(xi)) if w_elast != 0.0 else 0.0,
            "circ": circ_rms(xi),
            "z": float(xi[:, 2].ptp()),
        }

    stats = [st(x)]
    print(
        f"  s=0 gag={stats[0]['gag']:.3e} beta={stats[0]['beta']:.3e} "
        f"elast={stats[0]['elast']:.3e} circ={stats[0]['circ']:.3f} "
        f"z={stats[0]['z']:.3f} self={stats[0]['self']:.4f}"
    )
    accepts = 0
    for s in range(1, steps + 1):
        x, _, _, ok = flow_step(x, dt=dt, sobolev_lam=5.0, **kw)
        accepts += int(ok)
        if s % every == 0 or s == steps:
            frames.append((s, x.copy()))
            stats.append(st(x))
            print(
                f"  s={s} gag={stats[-1]['gag']:.3e} beta={stats[-1]['beta']:.3e} "
                f"elast={stats[-1]['elast']:.3e} circ={stats[-1]['circ']:.3f} "
                f"z={stats[-1]['z']:.3f} self={stats[-1]['self']:.4f}"
            )

    n = len(frames)
    cols = min(n, 5)
    rows = (n + cols - 1) // cols
    fig = plt.figure(figsize=(3.2 * cols, 3.5 * rows))
    for k, ((step, xi), stv) in enumerate(zip(frames, stats)):
        ax = fig.add_subplot(rows, cols, k + 1, projection="3d")
        xx = np.vstack([xi, xi[:1]])
        ax.plot(xx[:, 0], xx[:, 1], xx[:, 2], "k-", lw=1.2)
        cell = f"s={step}\ncirc={stv['circ']:.2f} z={stv['z']:.2f}"
        if w_beta != 0.0:
            cell += f"\nβ={stv['beta']:.2f}"
        if w_elast != 0.0:
            cell += f" κ²={stv['elast']:.1f}"
        if with_ds:
            cell += f" self={stv['self']:.2f}"
        ax.set_title(cell, fontsize=8)
        m = 1.2 * max(1e-3, float(np.max(np.abs(xi))))
        ax.set_xlim(-m, m)
        ax.set_ylim(-m, m)
        ax.set_zlim(-m, m)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])
    ttl = title or "rolling-twist Gagliardo"
    if title is None:
        if with_ds:
            ttl += " + congruence DS"
        if w_elast != 0.0:
            ttl += f" + elast×{w_elast:g}"
        if w_beta != 0.0:
            ttl += f" + β×{w_beta:g}"
        if w_roll != 0.0:
            ttl += f" + E_roll×{w_roll:g}"
        if w_mob != 0.0:
            ttl += f" + Möbius×{w_mob:g}"
    fig.suptitle(ttl, fontsize=11)
    sheet = os.path.join(out_dir, "contact_sheet.png")
    fig.savefig(sheet, dpi=120, bbox_inches="tight")
    plt.close(fig)
    open(os.path.join(out_dir, "README.md"), "w").write(
        f"# {Path(out_dir).name}\n\n{ttl}\n\naccepts={accepts}/{steps}\n"
        f"fair_on={fair_on}\n"
    )
    print(f"  wrote {sheet} (accepts={accepts}/{steps})")
    return sheet


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--stadium", action="store_true")
    ap.add_argument("--sheet", action="store_true")
    ap.add_argument(
        "--knot",
        default="",
        help="windychien catalog name (needs build/windychien_<name>_comp0.xyz)",
    )
    ap.add_argument(
        "--ds",
        action="store_true",
        help="include Lie congruence Doyle–Schramm (sized Σ)",
    )
    ap.add_argument(
        "--roll",
        type=float,
        default=0.0,
        help="weight for demoted E_roll proxy (prefer --fair)",
    )
    ap.add_argument(
        "--fair",
        action="store_true",
        help="circularize: gag unwind + elastic κ² + congruence DS; no Möbius/β",
    )
    ap.add_argument(
        "--beta",
        type=float,
        default=0.0,
        help="planarity β weight (default 0 — flattens, does not unwind)",
    )
    ap.add_argument("--elast", type=float, default=-1.0, help="override w_elast")
    ap.add_argument("--n", type=int, default=40, help="resample count for --knot")
    ap.add_argument("--steps", type=int, default=0, help="flow steps (0=default)")
    ap.add_argument(
        "--out",
        default="",
    )
    args = ap.parse_args()
    root = repo_root()
    # --fair = circularize: gag unwind + elastic + congruence DS. No Möbius/β.
    w_beta = float(args.beta)
    w_elast = args.elast if args.elast >= 0.0 else (2.0 if args.fair else 0.0)
    use_ds = args.ds or args.fair  # fair implies congruence DS repulsion
    if args.knot:
        name = args.knot
        seed = prepare_windychien(name, n_out=args.n, root=root)
        out = args.out or (
            f"build/windychien_{name}_circularize_frames"
            if args.fair
            else f"build/windychien_{name}_gagliardo_ds_roll_frames"
            if args.roll
            else f"build/windychien_{name}_gagliardo_ds_frames"
        )
        if not os.path.isabs(out):
            out = str(root / out)
        steps = args.steps or 24
        tag = "gag + congruence DS"
        if args.fair:
            tag = f"circularize gag + DS + elast×{w_elast:g}"
        elif args.roll:
            tag += f" + E_roll×{args.roll:g}"
        write_sheet(
            out,
            seed=seed,
            steps=steps,
            every=max(1, steps // 4),
            with_ds=use_ds,
            w_roll=args.roll,
            w_beta=w_beta,
            w_elast=w_elast,
            w_gag=1.0,
            w_mob=0.0,
            title=f"windychien {name} — {tag}",
            dt=0.16,
        )
        return
    if args.sheet:
        out = args.out or (
            "build/rolling_circularize_frames"
            if args.fair
            else "build/rolling_gagliardo_ds_roll_frames"
            if args.ds and args.roll
            else "build/rolling_gagliardo_ds_frames"
            if args.ds
            else "build/rolling_gagliardo_frames"
        )
        if not os.path.isabs(out):
            out = str(root / out)
        write_sheet(
            out,
            with_ds=use_ds,
            w_roll=args.roll,
            w_beta=w_beta,
            w_elast=w_elast,
            w_gag=1.0,
            w_mob=0.0,
            steps=args.steps or (32 if args.fair else 28),
            dt=0.2 if args.fair else 0.18,
            title=(
                f"stadium — circularize gag + congruence DS + elast×{w_elast:g}"
                if args.fair
                else None
            ),
        )
        return
    if args.stadium:
        probe_measures_match()
        probe_circle_gag_flat()
        probe_stadium_raises()
        probe_ds_raises_near()
        probe_stadium_flow(with_ds=args.ds)
        print("OK")
        return
    print("lie_rolling_gagliardo probes:")
    probe_measures_match()
    probe_circle_gag_flat()
    probe_stadium_raises()
    probe_ds_raises_near()
    print(
        "OK (static). Kill: --stadium / --sheet [--ds] [--roll W] / --knot NAME"
    )


if __name__ == "__main__":
    main()
