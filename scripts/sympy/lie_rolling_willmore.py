#!/usr/bin/env python3
"""Geometry seeds + legacy E_G experiments for the channel story.

Active two-energy cut (rolling Willmore + DS Möbius) lives in
`lie_channel_ds_roll.py`. This file keeps `torus_coil` / `helix_stadium`
seeds and the demoted adjoint `E_G` probes (gap opens; single-component
unwind fails because 1/|G| fights coincident spheres).

Run (legacy):
  python3 scripts/sympy/lie_rolling_willmore.py --probes
  python3 scripts/sympy/lie_rolling_willmore.py --stadium

Preferred:
  python3 scripts/sympy/lie_channel_ds_roll.py --probes
  python3 scripts/sympy/lie_channel_ds_roll.py --stadium
"""

from __future__ import annotations

import argparse

import numpy as np

from lie_contact_lift_energy import lie_dot, lie_rotation, lie_translation
from lie_gagliardo_ab import adjoint_spheres, min_lie_abs
from mobius_knot_energy import discrete_circle, edge_weights, two_near_circles


EPS = 1e-14
DEFAULT_THETA = 0.1
DEFAULT_P = 2.0
DEFAULT_G_EPS = 1e-4


def lie_cross_ratio_parts(
    s1: np.ndarray, s2: np.ndarray, s3: np.ndarray, s4: np.ndarray
) -> tuple[float, float]:
    num = lie_dot(s1, s2) * lie_dot(s3, s4)
    den = lie_dot(s1, s3) * lie_dot(s2, s4)
    return float(num), float(den)


def cross_ratio_defect(num: float, den: float, eps: float = 1e-18) -> float:
    d = num - den
    return (d * d) / (num * num + den * den + eps)


def log_cross_ratio_defect(num: float, den: float, eps: float = 1e-12) -> float:
    return (np.log(abs(num) + eps) - np.log(abs(den) + eps)) ** 2


def section_spheres(
    x: np.ndarray, *, n0: int = 0, theta: float = DEFAULT_THETA
) -> np.ndarray:
    S, _, _ = adjoint_spheres(x, n0=n0, theta=theta)
    return S


def pair_skip(i: int, j: int, n: int, skip: int, n0: int) -> bool:
    if i == j:
        return True
    if n0 > 0:
        if (i < n0) != (j < n0):
            return False
        a = 0 if i < n0 else n0
        m = n0
        ii, jj = i - a, j - a
        ring = min((ii - jj) % m, (jj - ii) % m)
        return ring <= skip
    ring = min((i - j) % n, (j - i) % n)
    return ring <= skip


def _next_idx(i: int, n: int, n0: int) -> int:
    if n0 > 0:
        a = 0 if i < n0 else n0
        return a + (i - a + 1) % n0
    return (i + 1) % n


def energy_G(
    x: np.ndarray,
    *,
    n0: int = 0,
    theta: float = DEFAULT_THETA,
    p: float = DEFAULT_P,
    eps: float = DEFAULT_G_EPS,
    skip_adjacent: int = 1,
) -> float:
    """Distant DS leaf: Σ w_i w_j / (|⟨Σ_i,Σ_j⟩|+ε)^p."""
    n = len(x)
    S = section_spheres(x, n0=n0, theta=theta)
    w = edge_weights(x, n0)
    E = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            if pair_skip(i, j, n, skip_adjacent, n0):
                continue
            G = abs(lie_dot(S[i], S[j]))
            E += w[i] * w[j] / (G + eps) ** p
    return float(E)


def energy_chain(
    x: np.ndarray,
    *,
    n0: int = 0,
    theta: float = DEFAULT_THETA,
    skip_adjacent: int = 1,
    eps: float = 1e-18,
    kind: str = "defect",
) -> float:
    """Rolling / ∂∂log G leaf: Σ w_i w_j δ(X(Σ_i,Σ_{i+1}; Σ_j,Σ_{j+1})).

    Not a barrier by itself (X→1 under oriented contact).
    """
    n = len(x)
    S = section_spheres(x, n0=n0, theta=theta)
    w = edge_weights(x, n0)
    E = 0.0
    for i in range(n):
        ip = _next_idx(i, n, n0)
        for j in range(i + 1, n):
            if pair_skip(i, j, n, skip_adjacent, n0):
                continue
            jp = _next_idx(j, n, n0)
            if ip == j or jp == i or ip == jp:
                continue
            num, den = lie_cross_ratio_parts(S[i], S[ip], S[j], S[jp])
            if kind == "log":
                d = log_cross_ratio_defect(num, den)
            else:
                d = cross_ratio_defect(num, den, eps=eps)
            E += w[i] * w[j] * d
    return float(E)


def energy_unified(
    x: np.ndarray,
    *,
    n0: int = 0,
    theta: float = DEFAULT_THETA,
    p: float = DEFAULT_P,
    eps: float = DEFAULT_G_EPS,
    lam_roll: float = 0.0,
    skip_adjacent: int = 1,
) -> float:
    """E_G + λ E_chain on the same adjoint section."""
    E = energy_G(
        x, n0=n0, theta=theta, p=p, eps=eps, skip_adjacent=skip_adjacent
    )
    if lam_roll != 0.0:
        E += lam_roll * energy_chain(
            x, n0=n0, theta=theta, skip_adjacent=skip_adjacent
        )
    return float(E)


def component_gap(x: np.ndarray, n0: int) -> float:
    a, b = x[:n0], x[n0:]
    D = ((a[:, None, :] - b[None, :, :]) ** 2).sum(-1) ** 0.5
    return float(np.min(D))


def torus_coil(
    n: int = 48,
    turns: float = 4.0,
    R: float = 1.0,
    r: float = 0.35,
) -> np.ndarray:
    """(1, turns) curve on a torus — coiled unknot around the tube.

    Standard torus params (R, r); the curve is an unknot that winds
    `turns` times around the minor circle while once around the major.
    Unwind signal: open min self-distance and collapse toward the
    major circle (r→0 limit).
    """
    th = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    phase = turns * th
    return np.stack(
        [
            (R + r * np.cos(phase)) * np.cos(th),
            (R + r * np.cos(phase)) * np.sin(th),
            r * np.sin(phase),
        ],
        axis=1,
    )


def pinched_helix_circle(
    n: int = 24, turns: float = 2.5, R: float = 0.45, r: float = 0.16
) -> np.ndarray:
    """Alias of `torus_coil` with tighter defaults (legacy name)."""
    return torus_coil(n=n, turns=turns, R=R, r=r)


def helix_stadium(
    n_helix: int = 28,
    n_cap: int = 12,
    turns: float = 3.0,
    length: float = 2.0,
    r: float = 0.26,
) -> np.ndarray:
    """Two opposite helices welded by circular end caps (stadium unknot).

    Path: helix A (−L/2→+L/2) → end semicircle (+z bulge) → helix B
    (+L/2→−L/2) → end semicircle (−z bulge).
    """
    z0, z1 = -0.5 * length, 0.5 * length
    ta = np.linspace(0.0, 1.0, n_helix, endpoint=False)
    za = z0 + (z1 - z0) * ta
    pha = 2.0 * np.pi * turns * ta
    A = np.stack([r * np.cos(pha), r * np.sin(pha), za], axis=1)

    pha_end = 2.0 * np.pi * turns
    phb_z1 = pha_end + np.pi
    phb_z0 = np.pi
    tb = np.linspace(0.0, 1.0, n_helix, endpoint=False)
    zb = z1 + (z0 - z1) * tb
    phb = phb_z1 + (phb_z0 - phb_z1) * tb
    B = np.stack([r * np.cos(phb), r * np.sin(phb), zb], axis=1)

    def end_cap(z: float, phase_from: float, phase_to: float, outward: float):
        a = np.array([r * np.cos(phase_from), r * np.sin(phase_from), z])
        b = np.array([r * np.cos(phase_to), r * np.sin(phase_to), z])
        mid = 0.5 * (a + b)
        rad = 0.5 * float(np.linalg.norm(a - b))
        e1 = a - mid
        e1 = e1 / max(float(np.linalg.norm(e1)), 1e-15)
        e2 = np.array([0.0, 0.0, outward])
        thetas = np.linspace(0.0, np.pi, n_cap + 1, endpoint=True)[1:-1]
        return np.array(
            [mid + rad * np.cos(th) * e1 + rad * np.sin(th) * e2 for th in thetas]
        )

    cap_p = end_cap(z1, pha_end, phb_z1, +1.0)
    cap_m = end_cap(z0, phb_z0, 0.0, -1.0)
    return np.vstack([A, cap_p, B, cap_m])


def min_self_distance(x: np.ndarray, skip: int = 2) -> float:
    """Min Euclidean distance over non-adjacent sample pairs (one component)."""
    n = len(x)
    m = np.inf
    for i in range(n):
        for j in range(i + 1, n):
            ring = min((i - j) % n, (j - i) % n)
            if ring <= skip:
                continue
            m = min(m, float(np.linalg.norm(x[i] - x[j])))
    return float(m)


def rms_radius(x: np.ndarray) -> float:
    c = x.mean(axis=0)
    return float(np.sqrt(np.mean(np.sum((x - c) ** 2, axis=1))))


def center_and_scale(x: np.ndarray, rms: float) -> np.ndarray:
    y = x - x.mean(axis=0)
    r = rms_radius(y)
    if r > 1e-15 and rms > 0:
        y *= rms / r
    return y


def energy_grad_fd(
    x: np.ndarray,
    energy_fn,
    *,
    h: float = 1e-6,
    **kw,
) -> np.ndarray:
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
    energy_fn=energy_unified,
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


# ---------------------------------------------------------------------------
# Probes
# ---------------------------------------------------------------------------


def probe_section_admissible() -> None:
    x = discrete_circle(24, 1.0)
    S = section_spheres(x)
    gmin = min_lie_abs(S)
    print(f"  adjoint θ={DEFAULT_THETA}: min|⟨Σ,Σ⟩|={gmin:.3e}")
    assert gmin > 1e-8


def probe_lie_invariance_G() -> None:
    th = np.linspace(0, 2 * np.pi, 16, endpoint=False)
    x = np.stack([1.4 * np.cos(th), 0.6 * np.sin(th), np.zeros(16)], axis=1)
    S = section_spheres(x)
    R = np.array(
        [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]], dtype=float
    )
    A = lie_translation(np.array([0.3, -0.2, 0.1])) @ lie_rotation(R)
    Sm = (A @ S.T).T
    i, j = 0, 5
    assert abs(lie_dot(S[i], S[j]) - lie_dot(Sm[i], Sm[j])) < 1e-10
    print(f"  Lie map preserves G: ⟨Σ0,Σ5⟩={lie_dot(S[i], S[j]):.6f}")


def probe_circle_vs_ellipse() -> None:
    circ = discrete_circle(20, 1.0)
    th = np.linspace(0, 2 * np.pi, 20, endpoint=False)
    ell = np.stack([1.6 * np.cos(th), 0.5 * np.sin(th), np.zeros(20)], axis=1)
    Ec = energy_unified(circ)
    Ee = energy_unified(ell)
    print(f"  circle vs ellipse E_G: {Ec:.3e} vs {Ee:.3e}")
    assert Ee > Ec * 10


def probe_chain_not_barrier() -> None:
    """Document: bare chain defect ranks closer gaps *lower* (X→1)."""
    gaps = [1.0, 0.35, 0.12]
    Es = []
    for g in gaps:
        x, n0 = two_near_circles(10, 1.0, g)
        Es.append(energy_chain(x, n0=n0))
    print(
        f"  chain-only gap (expect inverted): {gaps} → "
        f"{[f'{e:.3e}' for e in Es]}"
    )
    assert Es[0] > Es[-1], "chain defect should invert at contact"


def probe_gap_raises() -> None:
    gaps = [1.0, 0.35, 0.12]
    Es = []
    for g in gaps:
        x, n0 = two_near_circles(10, 1.0, g)
        Es.append(energy_unified(x, n0=n0))
    print(f"  E_G gap raise: {gaps} → {[f'{e:.3e}' for e in Es]}")
    assert Es[0] < Es[1] < Es[2]


def probe_ellipse_flow() -> None:
    th = np.linspace(0, 2 * np.pi, 16, endpoint=False)
    x = np.stack([1.5 * np.cos(th), 0.5 * np.sin(th), np.zeros(16)], axis=1)
    E0 = energy_unified(x)
    aspect0 = x[:, 0].ptp() / max(x[:, 1].ptp(), 1e-15)
    accepts = 0
    for _ in range(30):
        x, _, _, ok = flow_step(x, dt=2e-2, pin_scale=True)
        accepts += int(ok)
    E1 = energy_unified(x)
    aspect1 = x[:, 0].ptp() / max(x[:, 1].ptp(), 1e-15)
    print(
        f"  ellipse flow: E {E0:.3e}→{E1:.3e} aspect {aspect0:.2f}→{aspect1:.2f} "
        f"accepts={accepts}"
    )
    assert accepts >= 5
    assert E1 < E0


def probe_gap_flow() -> None:
    """Kill gate: open cross-component gap while lowering E_G."""
    x, n0 = two_near_circles(10, 1.0, 0.25)
    th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
    x[:n0, 2] += 0.08 * np.sin(2 * th)
    x[n0:, 2] += 0.06 * np.cos(2 * th)
    E0 = energy_unified(x, n0=n0)
    g0 = component_gap(x, n0)
    accepts = 0
    for _ in range(25):
        x, _, _, ok = flow_step(x, n0=n0, dt=2e-2, pin_scale=True)
        accepts += int(ok)
    E1 = energy_unified(x, n0=n0)
    g1 = component_gap(x, n0)
    print(
        f"  gap flow: gap {g0:.4f}→{g1:.4f}  E {E0:.3e}→{E1:.3e}  "
        f"accepts={accepts}"
    )
    assert accepts >= 5
    assert E1 < E0
    assert g1 > g0 * 1.5, "gap must open (kill gate)"


def probe_gap_force_sign() -> None:
    x, n0 = two_near_circles(10, 1.0, 0.2)
    g = energy_grad_fd(x, energy_unified, n0=n0)
    a, b = x[:n0], x[n0:]
    D = ((a[:, None, :] - b[None, :, :]) ** 2).sum(-1) ** 0.5
    i, j = np.unravel_index(int(np.argmin(D)), D.shape)
    nsep = a[i] - b[j]
    nsep = nsep / max(float(np.linalg.norm(nsep)), 1e-15)
    push = float(np.dot(g[i] - g[n0 + j], nsep))
    print(f"  gap force ⟨∇E_a−∇E_b,n⟩={push:.3e} (descent opens if <0)")
    assert push < 0.0


def probe_pinched_helix_unwind() -> None:
    """Single-component signal: torus coil should open toward a round circle.

    Reports coil-vs-round ranking and FD flow. Currently E_G *prefers* the
    coil (lower than round at same RMS) and flow *tightens* the pinch —
    so this assert fails until the residual is fixed.
    """
    coil = torus_coil(n=24, turns=2.5, R=0.45, r=0.16)
    rms = rms_radius(coil)
    circ = center_and_scale(discrete_circle(24, 1.0), rms)
    Ec = energy_unified(coil)
    Er = energy_unified(circ)
    self0 = min_self_distance(coil)
    z0 = float(coil[:, 2].ptp())
    print(f"  torus coil: E_coil={Ec:.3e} E_round={Er:.3e} (same RMS)")
    print(f"    start self={self0:.4f} zspan={z0:.4f}")

    x = coil.copy()
    accepts = 0
    for _ in range(40):
        x, _, _, ok = flow_step(x, dt=2e-2, pin_scale=True)
        accepts += int(ok)
    E1 = energy_unified(x)
    self1 = min_self_distance(x)
    z1 = float(x[:, 2].ptp())
    print(
        f"    flow: E {Ec:.3e}→{E1:.3e} self {self0:.4f}→{self1:.4f} "
        f"z {z0:.4f}→{z1:.4f} accepts={accepts}"
    )
    assert Ec > Er, (
        f"coil preferred over round (E_coil={Ec:.3e} < E_round={Er:.3e}) — "
        "E_G ranks coiled unknot below circle"
    )
    assert self1 > self0 * 1.1, (
        f"pinch tightened (self {self0:.4f}→{self1:.4f}) — no unwind signal"
    )


def probe_helix_stadium_unwind() -> None:
    """Single-component signal: double helix + end caps should untwist / open.

    Kill: flow raises min self-distance (strand separation) while lowering E,
    and a round circle at same RMS should not sit above the stadium in E.
    """
    seed = helix_stadium(n_helix=20, n_cap=8, turns=3.0, length=2.0, r=0.26)
    skip = max(3, len(seed) // 16)
    rms = rms_radius(seed)
    circ = center_and_scale(discrete_circle(len(seed), 1.0), rms)
    Es = energy_unified(seed)
    Er = energy_unified(circ)
    self0 = min_self_distance(seed, skip=skip)
    z0 = float(seed[:, 2].ptp())
    print(f"  helix stadium: E_stad={Es:.3e} E_round={Er:.3e} (same RMS)")
    print(f"    start self={self0:.4f} zspan={z0:.4f} n={len(seed)}")

    x = seed.copy()
    accepts = 0
    for _ in range(30):
        x, _, _, ok = flow_step(x, dt=2e-2, pin_scale=True)
        accepts += int(ok)
    E1 = energy_unified(x)
    self1 = min_self_distance(x, skip=skip)
    z1 = float(x[:, 2].ptp())
    print(
        f"    flow: E {Es:.3e}→{E1:.3e} self {self0:.4f}→{self1:.4f} "
        f"z {z0:.4f}→{z1:.4f} accepts={accepts}"
    )
    assert Es > Er * 0.5, (
        f"stadium far below round (E_stad={Es:.3e}, E_round={Er:.3e})"
    )
    assert self1 > self0 * 1.1, (
        f"strands did not open (self {self0:.4f}→{self1:.4f}) — no unwind signal"
    )


def run_probes() -> None:
    print("lie_rolling_willmore probes:")
    probe_section_admissible()
    probe_lie_invariance_G()
    probe_circle_vs_ellipse()
    probe_chain_not_barrier()
    probe_gap_raises()
    probe_gap_force_sign()
    probe_ellipse_flow()
    probe_gap_flow()
    print("OK (two-component / ellipse). Kill gates: --unwind  --stadium")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--gap-flow", action="store_true")
    ap.add_argument(
        "--unwind",
        action="store_true",
        help="torus-coil unwind kill gate (currently expected to fail)",
    )
    ap.add_argument(
        "--stadium",
        action="store_true",
        help="helix-stadium unwind kill gate (currently expected to fail)",
    )
    args = ap.parse_args()
    if args.unwind:
        probe_pinched_helix_unwind()
        print("OK")
        return
    if args.stadium:
        probe_helix_stadium_unwind()
        print("OK")
        return
    if args.gap_flow:
        probe_gap_force_sign()
        probe_gap_flow()
        return
    run_probes()


if __name__ == "__main__":
    main()
