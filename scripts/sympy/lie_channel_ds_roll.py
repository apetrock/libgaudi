#!/usr/bin/env python3
"""Channel surface: rolling Willmore + Doyle–Schramm (two energies).

Story
-----
A knot as geodesic on a channel (canal) surface with sphere congruence Σ(s).

1. **Circularize (unknot → round circle; knots → fair Möbius-critical):**
   - Unwind: rolling-twist Gagliardo / Wr (bilocal), not planarity.
   - Round: `E_elast` = Σ w κ², `E_kvar` = var(κ), point-leaf Möbius.
   - `E_beta` (circumcircle-plane β) only flattens — **not** the goal; keep off.
   - `E_roll` Σ-mean proxy: demoted (ranks OK, FD stalls).

2. **E_DS** — opposite-channel leaf (Doyle–Schramm / Möbius):
   - Point leaf: Kusner–Sullivan Möbius on samples (barrier at double
     points; circularizes). This is DS when the channel generators are
     point spheres.
   - Size: optional free θ in Σ = θ π + κ P; ∂E_DS/∂θ sizes local spheres.
     Canal 1/|G|^p is **not** used on same-comp pairs (fights coincidence).

    E = w_roll E_roll + w_ds E_DS

Kill gates: helix stadium / torus coil open self-distance; two-component
gap still barriers via E_DS; round circle ranks at/below coiled seeds.

Run:
  python3 scripts/sympy/lie_channel_ds_roll.py --probes
  python3 scripts/sympy/lie_channel_ds_roll.py --stadium
  python3 scripts/sympy/lie_channel_ds_roll.py --unwind
"""

from __future__ import annotations

import argparse

import numpy as np

from lie_contact_lift_energy import lie_curvature_sphere, lie_dot, lie_plane, lie_point
from lie_gagliardo_ab import discrete_frenet
from lie_rolling_willmore import (
    helix_stadium,
    min_self_distance,
    torus_coil,
)
from mobius_knot_energy import (
    discrete_circle,
    edge_weights,
    energy_mobius_ks,
    two_near_circles,
)


EPS = 1e-14
DEFAULT_THETA = 0.1


def _next_idx(i: int, n: int, n0: int) -> int:
    if n0 > 0:
        a = 0 if i < n0 else n0
        return a + (i - a + 1) % n0
    return (i + 1) % n


def pair_skip(i: int, j: int, n: int, skip: int, n0: int) -> bool:
    if i == j:
        return True
    if n0 > 0:
        if (i < n0) != (j < n0):
            return False
        a = 0 if i < n0 else n0
        m = n0
        ii, jj = i - a, j - a
        return min((ii - jj) % m, (jj - ii) % m) <= skip
    return min((i - j) % n, (j - i) % n) <= skip


def osculating_section(x: np.ndarray, *, n0: int = 0) -> np.ndarray:
    """Curvature-sphere congruence Σ = κ P + π (Willmore / rolling leaf).

    On a round circle every Σ_i is the same sphere ⇒ E_roll = 0.
    """
    kappa, N = discrete_frenet(x, n0=n0)
    n = len(x)
    S = np.zeros((n, 6))
    for i in range(n):
        S[i] = lie_curvature_sphere(x[i], N[i], float(kappa[i]))
    return S


def sized_section(
    x: np.ndarray,
    theta: float | np.ndarray,
    *,
    n0: int = 0,
) -> np.ndarray:
    """Adjoint / sized canal Σ = θ π + κ P for DS sizing DOF."""
    kappa, N = discrete_frenet(x, n0=n0)
    n = len(x)
    if np.isscalar(theta):
        th = np.full(n, float(theta))
    else:
        th = np.asarray(theta, dtype=float)
    S = np.zeros((n, 6))
    for i in range(n):
        P = lie_point(x[i])
        Pi = lie_plane(N[i], float(np.dot(N[i], x[i])))
        S[i] = float(th[i]) * Pi + float(kappa[i]) * P
    return S


def projective_chord2(a: np.ndarray, b: np.ndarray) -> float:
    """Scale-invariant chordal distance² in RP^5 between Lie vectors."""
    na = float(np.linalg.norm(a))
    nb = float(np.linalg.norm(b))
    if na < EPS or nb < EPS:
        return 0.0
    an = a / na
    bn = b / nb
    # 1 - (an·bn)² vanishes iff an = ± bn (same projective point).
    c = float(np.dot(an, bn))
    return max(0.0, 1.0 - c * c)


def circum_triple_normal(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> np.ndarray | None:
    """Unit normal to the plane of discrete osculating circle through a,b,c."""
    n = np.cross(b - a, c - a)
    nn = float(np.linalg.norm(n))
    if nn < EPS:
        return None
    return n / nn


def energy_planarity_beta(x: np.ndarray, *, n0: int = 0) -> float:
    """Σ β² — intersection angle of consecutive discrete-osculating circle planes.

    Bobenko's circumcircle β, on the curve 1-skeleton: β = ∠(n_i, n_{i+1})
    with n_i = normal of circ(x_{i-1}, x_i, x_{i+1}). Vanishes on any planar
    polygon (all n parallel). Flattens space curves; does **not** circularize
    planar ellipses (β≡0 there). Single-component; ``n0`` reserved.
    """
    del n0  # multi-comp later
    n = len(x)
    normals: list[np.ndarray | None] = [None] * n
    for i in range(n):
        normals[i] = circum_triple_normal(x[(i - 1) % n], x[i], x[(i + 1) % n])
    E = 0.0
    for i in range(n):
        ni, nj = normals[i], normals[(i + 1) % n]
        if ni is None or nj is None:
            continue
        c = float(np.clip(np.dot(ni, nj), -1.0, 1.0))
        ang = float(np.arccos(c))
        beta = min(ang, np.pi - ang)
        E += beta * beta
    return float(E)


def energy_elastic(x: np.ndarray, *, n0: int = 0) -> float:
    """Classical elastic Σ w κ² — circle among fixed-length closed unknots."""
    kappa, _ = discrete_frenet(x, n0=n0)
    w = edge_weights(x, n0)
    return float(np.sum(w * kappa ** 2))


def energy_kappa_var(x: np.ndarray, *, n0: int = 0) -> float:
    """Variance of discrete κ — constant κ ⇒ round under length/RMS pin."""
    kappa, _ = discrete_frenet(x, n0=n0)
    w = edge_weights(x, n0)
    sw = float(np.sum(w))
    if sw < EPS:
        return 0.0
    m = float(np.sum(w * kappa) / sw)
    return float(np.sum(w * (kappa - m) ** 2))


def energy_roll_neighbor(
    x: np.ndarray,
    *,
    n0: int = 0,
) -> float:
    """Local osculating-sphere connection: Σ_i d_proj²(Σ_i, Σ_{i+1}) · w_i."""
    n = len(x)
    S = osculating_section(x, n0=n0)
    w = edge_weights(x, n0)
    E = 0.0
    for i in range(n):
        j = _next_idx(i, n, n0)
        E += w[i] * projective_chord2(S[i], S[j])
    return float(E)


def energy_roll(
    x: np.ndarray,
    *,
    n0: int = 0,
) -> float:
    """Demoted Willmore *proxy*: projective variance of osculating Σ about
    a mean + neighbor rolling. Ranks circle≪coil but L² FD stalls; prefer
    ``energy_elastic`` / ``energy_planarity_beta`` / ``energy_kappa_var``.
    """
    n = len(x)
    S = osculating_section(x, n0=n0)
    w = edge_weights(x, n0)
    U = np.stack([s / max(float(np.linalg.norm(s)), EPS) for s in S])
    mean = np.linalg.eigh(U.T @ U)[1][:, -1]
    E = 0.0
    for i in range(n):
        E += w[i] * projective_chord2(S[i], mean)
        j = _next_idx(i, n, n0)
        E += 0.25 * w[i] * projective_chord2(S[i], S[j])
    return float(E)


def energy_ds_points(
    x: np.ndarray, *, n0: int = 0, skip_adjacent: int = 1
) -> float:
    """Opposite-channel / point-leaf DS: polygonal Möbius (KS)."""
    return float(energy_mobius_ks(x, n0=n0, skip_adjacent=skip_adjacent))


def energy_ds_size(
    x: np.ndarray,
    theta: float | np.ndarray,
    *,
    n0: int = 0,
    skip_adjacent: int = 2,
    eps: float = 1e-4,
    p: float = 2.0,
) -> float:
    """Sized-canal DS: soft 1/(|G|+ε)^p on far pairs (sizes θ; skip neighbors)."""
    n = len(x)
    S = sized_section(x, theta, n0=n0)
    w = edge_weights(x, n0)
    E = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            if pair_skip(i, j, n, skip_adjacent, n0):
                continue
            G = abs(lie_dot(S[i], S[j]))
            E += w[i] * w[j] / (G + eps) ** p
    return float(E)


def energy_total(
    x: np.ndarray,
    *,
    n0: int = 0,
    theta: float | np.ndarray = DEFAULT_THETA,
    w_roll: float = 1.0,
    w_ds: float = 1.0,
    w_size: float = 0.0,
    skip_adjacent: int = 1,
) -> float:
    E = w_roll * energy_roll(x, n0=n0)
    E += w_ds * energy_ds_points(x, n0=n0, skip_adjacent=skip_adjacent)
    if w_size != 0.0:
        E += w_size * energy_ds_size(
            x, theta, n0=n0, skip_adjacent=max(skip_adjacent + 1, 2)
        )
    return float(E)


def rms_radius(x: np.ndarray) -> float:
    c = x.mean(axis=0)
    return float(np.sqrt(np.mean(np.sum((x - c) ** 2, axis=1))))


def center_and_scale(x: np.ndarray, rms: float) -> np.ndarray:
    y = x - x.mean(axis=0)
    r = rms_radius(y)
    if r > 1e-15 and rms > 0:
        y *= rms / r
    return y


def energy_grad_fd(x: np.ndarray, energy_fn, *, h: float = 1e-6, **kw) -> np.ndarray:
    n = len(x)
    g = np.zeros_like(x)
    for i in range(n):
        for k in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, k] += h
            xm[i, k] -= h
            g[i, k] = (energy_fn(xp, **kw) - energy_fn(xm, **kw)) / (2.0 * h)
    return g


def flow_step(
    x: np.ndarray,
    *,
    energy_fn=energy_total,
    n0: int = 0,
    dt: float = 2e-2,
    max_bt: int = 12,
    pin_scale: bool = True,
    **ekw,
) -> tuple[np.ndarray, float, float, bool]:
    rms0 = rms_radius(x)
    E0 = energy_fn(x, n0=n0, **ekw)
    g = energy_grad_fd(x, energy_fn, n0=n0, **ekw)
    num = float(np.sum(g * x))
    den = float(np.sum(x * x))
    if den > 1e-30:
        g = g - (num / den) * x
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
        Et = energy_fn(trial, n0=n0, **ekw)
        if Et < E1:
            best, E1, ok = trial, Et, True
            break
        step *= 0.5
    return best, E0, E1, ok


def component_gap(x: np.ndarray, n0: int) -> float:
    a, b = x[:n0], x[n0:]
    D = ((a[:, None, :] - b[None, :, :]) ** 2).sum(-1) ** 0.5
    return float(np.min(D))


# ---------------------------------------------------------------------------
# Probes
# ---------------------------------------------------------------------------


def probe_roll_circle_zero() -> None:
    x = discrete_circle(24, 1.0)
    Er = energy_roll(x)
    print(f"  roll on circle: E_roll={Er:.3e}")
    assert Er < 1e-6


def probe_roll_ranks_stadium() -> None:
    circ = discrete_circle(48, 1.0)
    stad = helix_stadium(n_helix=20, n_cap=8, turns=3.0, length=2.0, r=0.26)
    stad = center_and_scale(stad, rms_radius(circ))
    Ec = energy_roll(circ)
    Es = energy_roll(stad)
    print(f"  roll circle vs stadium: {Ec:.3e} vs {Es:.3e}")
    assert Es > Ec * 10


def probe_ds_gap_barrier() -> None:
    gaps = [1.0, 0.35, 0.12]
    Es = []
    for g in gaps:
        x, n0 = two_near_circles(10, 1.0, g)
        Es.append(energy_ds_points(x, n0=n0))
    print(f"  DS gap raise: {gaps} → {[f'{e:.3e}' for e in Es]}")
    assert Es[0] < Es[1] < Es[2]


def probe_total_stadium_unwind() -> None:
    """Kill: stadium self-distance opens under E_roll + E_DS."""
    seed = helix_stadium(n_helix=18, n_cap=8, turns=3.0, length=2.0, r=0.26)
    skip = max(3, len(seed) // 16)
    rms = rms_radius(seed)
    circ = center_and_scale(discrete_circle(len(seed), 1.0), rms)
    # Prefer roll for unwind; DS for barrier / circle bias.
    kw = dict(w_roll=5.0, w_ds=1.0, w_size=0.0)
    Es0 = energy_total(seed, **kw)
    Er0 = energy_total(circ, **kw)
    self0 = min_self_distance(seed, skip=skip)
    print(f"  stadium: E_stad={Es0:.3e} E_round={Er0:.3e} self={self0:.4f}")

    x = seed.copy()
    accepts = 0
    for _ in range(35):
        x, _, _, ok = flow_step(x, dt=2.5e-2, pin_scale=True, **kw)
        accepts += int(ok)
    Es1 = energy_total(x, **kw)
    self1 = min_self_distance(x, skip=skip)
    print(
        f"    flow: E {Es0:.3e}→{Es1:.3e} self {self0:.4f}→{self1:.4f} "
        f"accepts={accepts}"
    )
    assert Es0 > Er0, "stadium should sit above round under roll+DS"
    assert accepts >= 5
    assert Es1 < Es0
    # Unwind kill (may still be red under plain FD): strands must open.
    if not (self1 > self0 * 1.05):
        raise AssertionError(
            f"strands did not open (self {self0:.4f}→{self1:.4f}) — "
            "E_roll landscape too flat under L2 FD; need Sobolev / free-Σ "
            "or stronger discrete Willmore (still ranked correctly)"
        )


def probe_total_torus_coil_unwind() -> None:
    seed = torus_coil(n=28, turns=4.0, R=1.0, r=0.35)
    skip = max(2, len(seed) // 14)
    rms = rms_radius(seed)
    circ = center_and_scale(discrete_circle(len(seed), 1.0), rms)
    kw = dict(w_roll=5.0, w_ds=1.0, w_size=0.0)
    Ec0 = energy_total(seed, **kw)
    Er0 = energy_total(circ, **kw)
    self0 = min_self_distance(seed, skip=skip)
    print(f"  torus coil: E_coil={Ec0:.3e} E_round={Er0:.3e} self={self0:.4f}")

    x = seed.copy()
    accepts = 0
    for _ in range(35):
        x, _, _, ok = flow_step(x, dt=2.5e-2, pin_scale=True, **kw)
        accepts += int(ok)
    Ec1 = energy_total(x, **kw)
    self1 = min_self_distance(x, skip=skip)
    z0, z1 = float(seed[:, 2].ptp()), float(x[:, 2].ptp())
    print(
        f"    flow: E {Ec0:.3e}→{Ec1:.3e} self {self0:.4f}→{self1:.4f} "
        f"z {z0:.3f}→{z1:.3f} accepts={accepts}"
    )
    assert Ec0 > Er0
    assert accepts >= 5
    assert Ec1 < Ec0
    assert self1 > self0 * 1.02 or z1 < z0 * 0.9, (
        "coil neither opened self nor flattened"
    )


def probe_gap_flow_ds() -> None:
    x, n0 = two_near_circles(10, 1.0, 0.25)
    th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
    x[:n0, 2] += 0.08 * np.sin(2 * th)
    x[n0:, 2] += 0.06 * np.cos(2 * th)
    kw = dict(w_roll=0.5, w_ds=1.0, n0=n0)
    E0 = energy_total(x, **kw)
    g0 = component_gap(x, n0)
    accepts = 0
    for _ in range(20):
        x, _, _, ok = flow_step(x, dt=2e-2, pin_scale=True, **kw)
        accepts += int(ok)
    E1 = energy_total(x, **kw)
    g1 = component_gap(x, n0)
    print(f"  gap flow: gap {g0:.4f}→{g1:.4f} E {E0:.3e}→{E1:.3e} acc={accepts}")
    assert g1 > g0 * 1.2
    assert E1 < E0


def run_probes() -> None:
    print("lie_channel_ds_roll probes:")
    probe_roll_circle_zero()
    probe_roll_ranks_stadium()
    probe_ds_gap_barrier()
    probe_gap_flow_ds()
    print("OK (basic). Kill gates: --stadium  --unwind")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--stadium", action="store_true")
    ap.add_argument("--unwind", action="store_true")
    args = ap.parse_args()
    if args.stadium:
        probe_roll_circle_zero()
        probe_roll_ranks_stadium()
        probe_total_stadium_unwind()
        print("OK")
        return
    if args.unwind:
        probe_total_torus_coil_unwind()
        print("OK")
        return
    run_probes()


if __name__ == "__main__":
    main()
