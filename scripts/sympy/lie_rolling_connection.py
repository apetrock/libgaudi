#!/usr/bin/env python3
"""Rolling connection of framed contact elements (Lie group → Lie algebra).

A lone Lie sphere Σ holds no twist. The rolling map

    g_i ∈ SE(3) ⊂ O(4,2) :  (x_i, F_i) → (x_{i+1}, F_{i+1})

does. Here F = [T | B | N] is the discrete Frenet frame (contact plane from N).
We read the body twist (ω, u) = se3_log(R, t) and split

    twist = ω · T      (local Frenet torsion density)
    bend  = ω − twist T  (turning of the normal)

E_conn = Σ w_i ( α_twist twist² + α_bend |bend|² + α_trans |u_⊥|² )

Diagnosis (2026-11-25): Euclidean L² descent on E_conn drops the local
twist² metric (~30%) while the helix phase span stays ~3 and max|Δx|≲0.03
— Frenet noise, not unwind. Signed Σ twist → 0 the same way (cancels without
dropping turns). The geometric winding of a closed unknot is the writhe
(Călugăreanu: Lk = Tw_ribbon + Wr; Frenet Σ twist ≠ ribbon Tw).

Unwind channel: E_wr = Wr² with a Sobolev (I − λΔ)⁻¹ step so the low-frequency
untwist mode moves; E_DS on the point leaf as the opposite-channel barrier.
Local E_conn stays as light fairing only.

Gradient: analytic midpoint-Gauss ∇Wr (pair kernel on (e_i, e_j, m_i, m_j) —
the BH leaf for later Lie-sphere trees) plus existing analytic ∇E_DS; connection
fairing stays FD (O(N), tiny weight).

Run:
  python3 scripts/sympy/lie_rolling_connection.py --probes
  python3 scripts/sympy/lie_rolling_connection.py --stadium
  python3 scripts/sympy/lie_rolling_connection.py --sheet
"""

from __future__ import annotations

import argparse
import os

import numpy as np

from lie_contact_lift_energy import lie_rigid, se3_log
from lie_gagliardo_ab import discrete_frenet
from lie_rolling_willmore import helix_stadium, min_self_distance, torus_coil
from mobius_knot_energy import (
    discrete_circle,
    edge_weights,
    energy_mobius_ks,
    grad_mobius_ks,
    tangents,
)


EPS = 1e-14


def _next_idx(i: int, n: int, n0: int) -> int:
    if n0 > 0:
        a = 0 if i < n0 else n0
        return a + (i - a + 1) % n0
    return (i + 1) % n


def frenet_frames(
    x: np.ndarray, *, n0: int = 0
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Orthonormal frames F_i = [T | B | N] and curvature κ.

    N from discrete circumcircle (principal normal); B = T × N.
    """
    kappa, N = discrete_frenet(x, n0=n0)
    T = tangents(x, n0)
    n = len(x)
    B = np.zeros_like(x)
    # Re-orthonormalize: project N ⊥ T, then B = T × N.
    for i in range(n):
        ti = T[i]
        ni = N[i] - np.dot(N[i], ti) * ti
        nn = float(np.linalg.norm(ni))
        if nn < 1e-14:
            # Fallback: any normal ⊥ T.
            helper = np.array([0.0, 0.0, 1.0])
            if abs(float(np.dot(ti, helper))) > 0.9:
                helper = np.array([0.0, 1.0, 0.0])
            ni = np.cross(ti, helper)
            nn = float(np.linalg.norm(ni))
        ni = ni / max(nn, EPS)
        N[i] = ni
        bi = np.cross(ti, ni)
        bn = float(np.linalg.norm(bi))
        B[i] = bi / max(bn, EPS)
    return T, B, N, kappa


def frame_matrix(T: np.ndarray, B: np.ndarray, N: np.ndarray, i: int) -> np.ndarray:
    """Columns = (T, B, N)."""
    return np.column_stack([T[i], B[i], N[i]])


def rolling_map(
    x: np.ndarray,
    T: np.ndarray,
    B: np.ndarray,
    N: np.ndarray,
    i: int,
    j: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """g = lie_rigid(R,t) with R F_i = F_j, t = x_j − R x_i.

    Returns (g, ω, u).
    """
    Fi = frame_matrix(T, B, N, i)
    Fj = frame_matrix(T, B, N, j)
    # R maps body frame i to j: R @ Fi = Fj ⇒ R = Fj @ Fi.T
    R = Fj @ Fi.T
    # Polar-reproject in case of numerical drift.
    U, _, Vt = np.linalg.svd(R)
    R = U @ Vt
    if np.linalg.det(R) < 0:
        U[:, -1] *= -1
        R = U @ Vt
    t = x[j] - R @ x[i]
    om, u, _ = se3_log(R, t)
    g = lie_rigid(R, t)
    return g, om, u


def connection_edges(
    x: np.ndarray, *, n0: int = 0
) -> list[dict]:
    """Per-edge rolling connection diagnostics."""
    T, B, N, kappa = frenet_frames(x, n0=n0)
    n = len(x)
    w = edge_weights(x, n0)
    out: list[dict] = []
    for i in range(n):
        j = _next_idx(i, n, n0)
        g, om, u = rolling_map(x, T, B, N, i, j)
        # Twist about the edge tangent (average of endpoints).
        t_edge = T[i] + T[j]
        tn = float(np.linalg.norm(t_edge))
        t_hat = t_edge / tn if tn > EPS else T[i]
        twist = float(np.dot(om, t_hat))
        bend = om - twist * t_hat
        # Tangential translation (advance along the curve) vs lateral.
        u_par = float(np.dot(u, t_hat)) * t_hat
        u_lat = u - u_par
        out.append(
            {
                "i": i,
                "j": j,
                "g": g,
                "omega": om,
                "u": u,
                "twist": twist,
                "bend": bend,
                "bend_norm": float(np.linalg.norm(bend)),
                "u_lat": float(np.linalg.norm(u_lat)),
                "w": float(w[i]),
                "kappa": float(kappa[i]),
            }
        )
    return out


def energy_connection(
    x: np.ndarray,
    *,
    n0: int = 0,
    a_twist: float = 1.0,
    a_bend: float = 0.25,
    a_lat: float = 0.0,
) -> float:
    """Σ w (a_twist twist² + a_bend |bend|² + a_lat |u_lat|²)."""
    E = 0.0
    for e in connection_edges(x, n0=n0):
        E += e["w"] * (
            a_twist * e["twist"] ** 2
            + a_bend * e["bend_norm"] ** 2
            + a_lat * e["u_lat"] ** 2
        )
    return float(E)


def energy_twist(x: np.ndarray, *, n0: int = 0) -> float:
    return energy_connection(x, n0=n0, a_twist=1.0, a_bend=0.0, a_lat=0.0)


def discrete_writhe(x: np.ndarray, *, skip: int = 1) -> float:
    """Midpoint Gauss writhe of a closed polygon (scales with stadium turns)."""
    return discrete_writhe_grad(x, skip=skip)[0]


def discrete_writhe_grad(
    x: np.ndarray, *, skip: int = 1
) -> tuple[float, np.ndarray]:
    """Writhe and analytic ∇_x Wr.

    Pair kernel: c_ij = (e_i × e_j) · r_ij / |r_ij|³ with e_i = x_{i+1}−x_i,
    m_i = (x_i+x_{i+1})/2, r_ij = m_i−m_j. Sum over ordered pairs with
    ring distance > skip; Wr = Σ c_ij / (4π). Same 1/r² Biot–Savart-style
    kernel BH will cluster for Lie-sphere contact later.
    """
    n = len(x)
    e = np.roll(x, -1, axis=0) - x
    mid = x + 0.5 * e
    g = np.zeros_like(x)
    Wr = 0.0
    for i in range(n):
        ip = (i + 1) % n
        ei = e[i]
        mi = mid[i]
        for j in range(n):
            if i == j:
                continue
            ring = min((i - j) % n, (j - i) % n)
            if ring <= skip:
                continue
            jp = (j + 1) % n
            ej = e[j]
            rvec = mi - mid[j]
            r = float(np.linalg.norm(rvec))
            if r < EPS:
                continue
            r2 = r * r
            r3 = r2 * r
            r5 = r3 * r2
            u = np.cross(ei, ej)
            udr = float(np.dot(u, rvec))
            Wr += udr / r3
            gei = np.cross(ej, rvec) / r3
            gej = np.cross(rvec, ei) / r3
            gr = u / r3 - (3.0 * udr / r5) * rvec
            g[i] += -gei + 0.5 * gr
            g[ip] += gei + 0.5 * gr
            g[j] += -gej - 0.5 * gr
            g[jp] += gej - 0.5 * gr
    inv4pi = 1.0 / (4.0 * np.pi)
    return float(Wr * inv4pi), g * inv4pi


def integrated_twist(x: np.ndarray, *, n0: int = 0) -> float:
    """(1/2π) Σ (ω·T) — Frenet holonomy, not ribbon Tw / geometric turns."""
    return sum(e["twist"] for e in connection_edges(x, n0=n0)) / (2.0 * np.pi)


def helix_phase_spans(
    x: np.ndarray, *, n_helix: int, n_cap: int
) -> tuple[float, float]:
    """Azimuthal turn count of stadium strands A and B (visual winding)."""
    n_cap_int = n_cap - 1  # end_cap drops endpoints
    b0 = n_helix + n_cap_int

    def _span(seg: np.ndarray) -> float:
        ph = np.unwrap(np.arctan2(seg[:, 1], seg[:, 0]))
        return float((ph[-1] - ph[0]) / (2.0 * np.pi))

    return _span(x[:n_helix]), _span(x[b0 : b0 + n_helix])


def energy_total(
    x: np.ndarray,
    *,
    n0: int = 0,
    a_twist: float = 0.05,
    a_bend: float = 0.05,
    a_lat: float = 0.0,
    w_wr: float = 1.0,
    w_ds: float = 0.1,
) -> float:
    """Writhe² unwind + light connection fairing + DS barrier."""
    E = w_wr * discrete_writhe(x) ** 2
    if a_twist != 0.0 or a_bend != 0.0 or a_lat != 0.0:
        E += energy_connection(
            x, n0=n0, a_twist=a_twist, a_bend=a_bend, a_lat=a_lat
        )
    if w_ds != 0.0:
        E += w_ds * float(energy_mobius_ks(x, n0=n0))
    return float(E)


def energy_total_grad(
    x: np.ndarray,
    *,
    n0: int = 0,
    a_twist: float = 0.05,
    a_bend: float = 0.05,
    a_lat: float = 0.0,
    w_wr: float = 1.0,
    w_ds: float = 0.1,
) -> np.ndarray:
    """Analytic ∇(w_wr Wr² + w_ds E_DS) + FD on light E_conn fairing."""
    Wr, g_wr = discrete_writhe_grad(x)
    g = (2.0 * w_wr * Wr) * g_wr
    if w_ds != 0.0:
        g = g + w_ds * grad_mobius_ks(x, n0=n0)
    if a_twist != 0.0 or a_bend != 0.0 or a_lat != 0.0:
        g = g + energy_grad_fd(
            x,
            energy_connection,
            n0=n0,
            a_twist=a_twist,
            a_bend=a_bend,
            a_lat=a_lat,
        )
    return g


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


def sobolev_precond(g: np.ndarray, *, lam: float = 4.0) -> np.ndarray:
    """v = (I − λ Δ)⁻¹ g on the closed polygon (FFT, prefers low-frequency modes)."""
    n = len(g)
    kk = np.arange(n)
    eig = 1.0 + 4.0 * lam * np.sin(np.pi * kk / n) ** 2
    v = np.zeros_like(g)
    for c in range(3):
        v[:, c] = np.real(np.fft.ifft(np.fft.fft(g[:, c]) / eig))
    return v


def flow_step(
    x: np.ndarray,
    *,
    energy_fn=energy_total,
    grad_fn=None,
    n0: int = 0,
    dt: float = 2e-1,
    max_bt: int = 12,
    pin_scale: bool = True,
    sobolev_lam: float = 4.0,
    **ekw,
) -> tuple[np.ndarray, float, float, bool]:
    rms0 = rms_radius(x)
    E0 = energy_fn(x, n0=n0, **ekw)
    if grad_fn is None and energy_fn is energy_total:
        g = energy_total_grad(x, n0=n0, **ekw)
    elif grad_fn is not None:
        g = grad_fn(x, n0=n0, **ekw)
    else:
        g = energy_grad_fd(x, energy_fn, n0=n0, **ekw)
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
        Et = energy_fn(trial, n0=n0, **ekw)
        if Et < E1 - 1e-14:
            best, E1, ok = trial, Et, True
            break
        step *= 0.5
    return best, E0, E1, ok


# ---------------------------------------------------------------------------
# Probes
# ---------------------------------------------------------------------------


def probe_circle_twist_flat() -> None:
    x = discrete_circle(32, 1.0)
    Et = energy_twist(x)
    Wr = discrete_writhe(x)
    print(f"  circle: E_twist={Et:.3e} Wr={Wr:.3e}")
    assert Et < 1e-6
    assert abs(Wr) < 1e-6


def probe_stadium_twist_raises() -> None:
    circ = discrete_circle(48, 1.0)
    stad = helix_stadium(n_helix=20, n_cap=8, turns=3.0, length=2.0, r=0.26)
    stad = center_and_scale(stad, rms_radius(circ))
    tc = energy_twist(circ)
    ts = energy_twist(stad)
    print(f"  twist circle vs stadium: {tc:.3e} vs {ts:.3e}")
    assert ts > tc * 100


def probe_writhe_scales_with_turns() -> None:
    """More helical turns ⇒ larger |Wr| (midpoint Gauss)."""

    def stad(turns: float) -> np.ndarray:
        return helix_stadium(
            n_helix=24, n_cap=8, turns=turns, length=2.2, r=0.28
        )

    w2 = abs(discrete_writhe(stad(2.0)))
    w4 = abs(discrete_writhe(stad(4.0)))
    print(f"  |Wr| turns 2 vs 4: {w2:.3e} vs {w4:.3e}")
    assert w4 > w2 * 1.2


def probe_writhe_grad_matches_fd() -> None:
    """Analytic ∇Wr matches central differences."""
    x = helix_stadium(n_helix=14, n_cap=6, turns=2.5, length=1.8, r=0.24)
    Wr, g_an = discrete_writhe_grad(x)
    g_fd = energy_grad_fd(x, lambda y, **k: discrete_writhe(y), h=1e-6)
    err = float(np.linalg.norm(g_an - g_fd))
    scale = max(1e-12, float(np.linalg.norm(g_fd)))
    print(f"  ∇Wr analytic vs FD: rel={err / scale:.3e} Wr={Wr:+.3f}")
    assert err / scale < 2e-5, "analytic ∇Wr should match FD"

    # Wr² term alone (DS analytic is separately tested in mobius_knot_energy).
    kw = dict(a_twist=0.0, a_bend=0.0, a_lat=0.0, w_wr=1.0, w_ds=0.0)
    gE = energy_total_grad(x, **kw)
    gE_fd = energy_grad_fd(x, energy_total, h=1e-6, **kw)
    errE = float(np.linalg.norm(gE - gE_fd))
    scaleE = max(1e-12, float(np.linalg.norm(gE_fd)))
    print(f"  ∇(Wr²) analytic vs FD: rel={errE / scaleE:.3e}")
    assert errE / scaleE < 2e-5


def probe_stadium_flow_untwists() -> None:
    """Kill: geometric phase span and |Wr| drop; visible motion."""
    n_helix, n_cap = 16, 6
    seed = helix_stadium(
        n_helix=n_helix, n_cap=n_cap, turns=3.0, length=2.0, r=0.26
    )
    skip = max(3, len(seed) // 16)
    # Fully analytic path (Wr² + DS); skip FD fairing for the kill timing.
    kw = dict(
        a_twist=0.0,
        a_bend=0.0,
        a_lat=0.0,
        w_wr=1.0,
        w_ds=0.12,
    )
    ph0, _ = helix_phase_spans(seed, n_helix=n_helix, n_cap=n_cap)
    wr0 = discrete_writhe(seed)
    self0 = min_self_distance(seed, skip=skip)
    E0 = energy_total(seed, **kw)
    print(
        f"  stadium start: phase={ph0:+.3f} Wr={wr0:+.3f} "
        f"self={self0:.4f} E={E0:.3e}"
    )

    x = seed.copy()
    accepts = 0
    for _ in range(35):
        x, _, _, ok = flow_step(
            x, dt=0.22, pin_scale=True, sobolev_lam=5.0, **kw
        )
        accepts += int(ok)
    ph1, _ = helix_phase_spans(x, n_helix=n_helix, n_cap=n_cap)
    wr1 = discrete_writhe(x)
    self1 = min_self_distance(x, skip=skip)
    E1 = energy_total(x, **kw)
    dx = float(np.max(np.linalg.norm(x - seed, axis=1)))
    print(
        f"    flow: phase {ph0:+.3f}→{ph1:+.3f} Wr {wr0:+.3f}→{wr1:+.3f} "
        f"self {self0:.4f}→{self1:.4f} E {E0:.3e}→{E1:.3e} "
        f"dx={dx:.3f} accepts={accepts}"
    )
    assert accepts >= 8
    assert abs(ph1) < abs(ph0) * 0.7, "helix phase should drop"
    assert abs(wr1) < abs(wr0) * 0.85, "|Wr| should drop"
    assert dx > 0.15, "geometry should move visibly"


def probe_torus_coil_twist() -> None:
    coil = torus_coil(n=28, turns=4.0, R=1.0, r=0.35)
    circ = center_and_scale(discrete_circle(28, 1.0), rms_radius(coil))
    print(
        f"  torus coil twist={energy_twist(coil):.3e} "
        f"circle={energy_twist(circ):.3e} "
        f"|Wr|={abs(discrete_writhe(coil)):.3e}"
    )
    assert energy_twist(coil) > energy_twist(circ) * 10


def write_contact_sheet(
    out_dir: str = "build/rolling_connection_frames",
    *,
    steps: int = 40,
    snapshot_every: int = 8,
) -> str:
    """Stadium Wr²+Sobolev flow → PNGs + contact_sheet.png."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

    n_helix, n_cap = 16, 6
    seed = helix_stadium(
        n_helix=n_helix, n_cap=n_cap, turns=3.0, length=2.0, r=0.26
    )
    kw = dict(a_twist=0.0, a_bend=0.0, a_lat=0.0, w_wr=1.0, w_ds=0.12)
    os.makedirs(out_dir, exist_ok=True)
    x = seed.copy()
    frames: list[tuple[int, np.ndarray, dict]] = []

    def _stats(xi: np.ndarray) -> dict:
        pa, pb = helix_phase_spans(xi, n_helix=n_helix, n_cap=n_cap)
        return {
            "phase": pa,
            "phase_b": pb,
            "Wr": discrete_writhe(xi),
            "E_twist": energy_twist(xi),
            "self": min_self_distance(xi),
            "R": float(np.mean(np.linalg.norm(xi[:, :2], axis=1))),
            "E": energy_total(xi, **kw),
        }

    frames.append((0, x.copy(), _stats(x)))
    for s in range(1, steps + 1):
        x, _, _, _ = flow_step(
            x, dt=0.22, pin_scale=True, sobolev_lam=5.0, **kw
        )
        if s % snapshot_every == 0 or s == steps:
            frames.append((s, x.copy(), _stats(x)))

    paths = []
    for step, xi, st in frames:
        fig = plt.figure(figsize=(5, 5))
        ax = fig.add_subplot(111, projection="3d")
        xx = np.vstack([xi, xi[:1]])
        ax.plot(xx[:, 0], xx[:, 1], xx[:, 2], "k-", lw=1.5)
        ax.scatter(xi[:, 0], xi[:, 1], xi[:, 2], c="C0", s=8)
        ax.set_title(
            f"s={step}  phase={st['phase']:+.2f}  Wr={st['Wr']:+.2f}  "
            f"self={st['self']:.3f}  R={st['R']:.3f}"
        )
        m = 1.2 * max(1e-3, float(np.max(np.abs(xi))))
        ax.set_xlim(-m, m)
        ax.set_ylim(-m, m)
        ax.set_zlim(-m, m)
        ax.set_box_aspect((1, 1, 1))
        p = os.path.join(out_dir, f"frame_{step:04d}.png")
        fig.savefig(p, dpi=110, bbox_inches="tight")
        plt.close(fig)
        paths.append(p)
        print(
            f"  frame {step}: phase={st['phase']:+.3f} Wr={st['Wr']:+.3f} "
            f"self={st['self']:.4f} R={st['R']:.3f} E={st['E']:.3e}"
        )

    # Contact sheet
    n = len(frames)
    cols = min(n, 5)
    rows = (n + cols - 1) // cols
    fig = plt.figure(figsize=(3.2 * cols, 3.4 * rows))
    for k, (step, xi, st) in enumerate(frames):
        ax = fig.add_subplot(rows, cols, k + 1, projection="3d")
        xx = np.vstack([xi, xi[:1]])
        ax.plot(xx[:, 0], xx[:, 1], xx[:, 2], "k-", lw=1.2)
        ax.set_title(
            f"s={step}\nφ={st['phase']:+.2f} Wr={st['Wr']:+.2f}",
            fontsize=9,
        )
        m = 1.2 * max(1e-3, float(np.max(np.abs(xi))))
        ax.set_xlim(-m, m)
        ax.set_ylim(-m, m)
        ax.set_zlim(-m, m)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])
    fig.suptitle(
        "rolling connection: Wr² + Sobolev (not local twist²)", fontsize=11
    )
    sheet = os.path.join(out_dir, "contact_sheet.png")
    fig.savefig(sheet, dpi=120, bbox_inches="tight")
    plt.close(fig)
    with open(os.path.join(out_dir, "README.md"), "w") as f:
        f.write(
            "# rolling_connection_frames\n\n"
            "Stadium helix under **Wr² + Sobolev** (local Frenet twist² is "
            "fairing only — it does not drop geometric turns).\n"
            f"Labels: azimuthal phase φ, writhe Wr, tube R, self-distance.\n"
        )
    print(f"  wrote {sheet}")
    return sheet


def run_probes() -> None:
    print("lie_rolling_connection probes:")
    probe_circle_twist_flat()
    probe_stadium_twist_raises()
    probe_writhe_scales_with_turns()
    probe_writhe_grad_matches_fd()
    probe_torus_coil_twist()
    print("OK (static). Kill gate: --stadium")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--stadium", action="store_true")
    ap.add_argument("--sheet", action="store_true")
    ap.add_argument(
        "--out",
        default="build/rolling_connection_frames",
        help="output dir for --sheet",
    )
    args = ap.parse_args()
    if args.sheet:
        # Resolve relative to repo root when launched from scripts/sympy.
        out = args.out
        if not os.path.isabs(out):
            root = os.path.abspath(
                os.path.join(os.path.dirname(__file__), "..", "..")
            )
            out = os.path.join(root, out)
        write_contact_sheet(out)
        return
    if args.stadium:
        probe_stadium_flow_untwists()
        print("OK")
        return
    run_probes()


if __name__ == "__main__":
    main()
