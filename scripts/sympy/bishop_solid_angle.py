#!/usr/bin/env python3
"""Bishop / normal-plane solid-angle probe (not Frenet).

Solid-angle with a curve normal fills Wr₂'s anti-parallel blind spot
(det(Ts,Tt,Δx)→0 when T=-T, but ⟨n,Δx⟩~±d still sees the gap). Frenet N
fails at κ=0, pulls 4th derivatives, and misses binormal approaches.

Primary kernels (Bishop frame T,e1,e2 from parallel transport of T only):
  E_⊥  = Σ_{i≠j} ‖(x_j−x_i)_⊥‖² / (‖Δx‖^p + ε)   full normal-plane projection
  E_e1 = Σ_{i≠j} ⟨e1_i, Δx⟩² / (‖Δx‖^p + ε)      single smooth Bishop normal

Default p=6 and ring skip = max(2, n//12) so inter-turn contact leads.
Soft L≈L0 + soft C¹ bend ∫κ² + Kusner–Sullivan Möbius repulsion (E_⊥ alone
does not blow up at contact). Fractional H^s (s=1.5). Frenet Ω demoted.

Run:
  python3 scripts/sympy/bishop_solid_angle.py --probes
  python3 scripts/sympy/bishop_solid_angle.py --early --out build/bishop_solid_angle_frames
  python3 scripts/sympy/bishop_solid_angle.py --knots --out build/bishop_solid_angle_frames
  python3 scripts/sympy/bishop_solid_angle.py --hard --out build/bishop_solid_angle_frames
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

ROOT = Path(__file__).resolve().parents[2]

from lie_rolling_connection import (  # noqa: E402
    center_and_scale,
    discrete_writhe,
    discrete_writhe_grad,
)  # discrete_writhe_grad: analytic ∇Wr for writhe-hold
from lie_rolling_willmore import helix_stadium, min_self_distance  # noqa: E402
from mobius_knot_energy import energy_mobius_ks, grad_mobius_ks  # noqa: E402

DEFAULT_P = 6.0
DEFAULT_S = 1.5
DEFAULT_W_BEND = 1.0
DEFAULT_W_REP = 5.0
DEFAULT_TAU = 2.0
DEFAULT_W_THICK = 200.0
DEFAULT_W_WR = 20.0


def default_skip(n: int) -> int:
    """Exclude near-along-curve pairs so contact / turns dominate E."""
    return max(2, n // 12)


def resolve_skip(n: int, skip: int | None) -> int:
    return default_skip(n) if skip is None else int(skip)


def sobolev_precond_h(
    g: np.ndarray, *, lam: float = 8.0, s: float = DEFAULT_S
) -> np.ndarray:
    """Fractional FFT H^s: v̂ = ĝ / (1 + λ |2 sin(πk/n)|^{2s})."""
    n = len(g)
    kk = np.arange(n)
    xi = np.abs(2.0 * np.sin(np.pi * kk / n))
    eig = 1.0 + lam * np.power(xi + 1e-30, 2.0 * float(s))
    v = np.zeros_like(g)
    for c in range(3):
        v[:, c] = np.real(np.fft.ifft(np.fft.fft(g[:, c]) / eig))
    return v


# ---------------------------------------------------------------------------
# Frames
# ---------------------------------------------------------------------------


def _safe_normalize(v: np.ndarray, eps: float = 1e-15) -> np.ndarray:
    n = float(np.linalg.norm(v))
    if n < eps:
        return np.zeros_like(v)
    return v / n


def bishop_frame_closed(p: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Closed polyline → (T, e1, e2) Bishop / parallel-transport frame."""
    n = len(p)
    T = np.zeros_like(p)
    for i in range(n):
        T[i] = _safe_normalize(p[(i + 1) % n] - p[i])
    helper = np.array([0.0, 0.0, 1.0])
    if abs(float(np.dot(T[0], helper))) > 0.9:
        helper = np.array([0.0, 1.0, 0.0])
    e1 = np.zeros_like(p)
    e2 = np.zeros_like(p)
    e1[0] = _safe_normalize(np.cross(T[0], helper))
    e2[0] = np.cross(T[0], e1[0])
    for i in range(n - 1):
        a, b = T[i], T[i + 1]
        v = np.cross(a, b)
        c = float(np.dot(a, b))
        vx = np.array(
            [[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]]
        )
        if abs(c + 1.0) < 1e-8:
            e1[i + 1] = -e1[i]
        else:
            R = np.eye(3) + vx + vx @ vx * (1.0 / (1.0 + c))
            e1[i + 1] = _safe_normalize(R @ e1[i])
        e1[i + 1] = _safe_normalize(e1[i + 1] - np.dot(e1[i + 1], T[i + 1]) * T[i + 1])
        e2[i + 1] = np.cross(T[i + 1], e1[i + 1])
    return T, e1, e2


def frenet_frame_closed(
    p: np.ndarray, *, kappa_eps: float = 1e-8
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Discrete Frenet (T,N,B). N undefined / flipped where κ≈0 — demoted ablation."""
    n = len(p)
    T = np.zeros_like(p)
    N = np.zeros_like(p)
    B = np.zeros_like(p)
    for i in range(n):
        T[i] = _safe_normalize(p[(i + 1) % n] - p[(i - 1) % n])
    for i in range(n):
        dT = T[(i + 1) % n] - T[(i - 1) % n]
        kn = float(np.linalg.norm(dT))
        if kn < kappa_eps:
            if i > 0:
                N[i] = N[i - 1]
            else:
                N[i] = _safe_normalize(np.cross(T[i], np.array([0.0, 0.0, 1.0])))
                if float(np.linalg.norm(N[i])) < 1e-12:
                    N[i] = _safe_normalize(np.cross(T[i], np.array([0.0, 1.0, 0.0])))
        else:
            N[i] = dT / kn
        N[i] = _safe_normalize(N[i] - np.dot(N[i], T[i]) * T[i])
        B[i] = np.cross(T[i], N[i])
    return T, N, B


# ---------------------------------------------------------------------------
# Energies
# ---------------------------------------------------------------------------


def curve_length(x: np.ndarray) -> float:
    return float(np.sum(np.linalg.norm(np.roll(x, -1, axis=0) - x, axis=1)))


def restore_length(x: np.ndarray, L0: float) -> np.ndarray:
    L = curve_length(x)
    if L < 1e-15 or L0 < 1e-15:
        return x
    cen = x.mean(axis=0)
    return cen + (L0 / L) * (x - cen)


def energy_perp(
    x: np.ndarray,
    *,
    p: float = DEFAULT_P,
    eps: float = 1e-6,
    skip: int | None = None,
) -> float:
    """Full normal-plane solid-angle proxy: ‖Δx_⊥‖² / (‖Δx‖^p + ε)."""
    T, _e1, _e2 = bishop_frame_closed(x)
    n = len(x)
    sk = resolve_skip(n, skip)
    e = 0.0
    for i in range(n):
        for j in range(n):
            ring = min((i - j) % n, (j - i) % n)
            if ring <= sk:
                continue
            d = x[j] - x[i]
            r2 = float(np.dot(d, d))
            d_par = float(np.dot(d, T[i]))
            perp2 = max(r2 - d_par * d_par, 0.0)
            e += perp2 / (r2 ** (p * 0.5) + eps)
    return 0.5 * e


def energy_e1(
    x: np.ndarray,
    *,
    p: float = DEFAULT_P,
    eps: float = 1e-6,
    skip: int | None = None,
) -> float:
    """Bishop e1 solid-angle proxy: ⟨e1, Δx⟩² / (‖Δx‖^p + ε)."""
    _T, e1, _e2 = bishop_frame_closed(x)
    n = len(x)
    sk = resolve_skip(n, skip)
    e = 0.0
    for i in range(n):
        for j in range(n):
            ring = min((i - j) % n, (j - i) % n)
            if ring <= sk:
                continue
            d = x[j] - x[i]
            r2 = float(np.dot(d, d))
            c = float(np.dot(e1[i], d))
            e += (c * c) / (r2 ** (p * 0.5) + eps)
    return 0.5 * e


def energy_frenet_ablation(
    x: np.ndarray,
    *,
    p: float = DEFAULT_P,
    eps: float = 1e-6,
    skip: int | None = None,
) -> float:
    """Demoted: Frenet N in the same kernel (unstable at κ=0)."""
    _T, N, _B = frenet_frame_closed(x)
    n = len(x)
    sk = resolve_skip(n, skip)
    e = 0.0
    for i in range(n):
        for j in range(n):
            ring = min((i - j) % n, (j - i) % n)
            if ring <= sk:
                continue
            d = x[j] - x[i]
            r2 = float(np.dot(d, d))
            c = float(np.dot(N[i], d))
            e += (c * c) / (r2 ** (p * 0.5) + eps)
    return 0.5 * e


def wr_signed(x: np.ndarray) -> float:
    return float(discrete_writhe(x))


def wr2(x: np.ndarray) -> float:
    return float(discrete_writhe(x) ** 2)


def edge_tangents(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    e = np.roll(x, -1, axis=0) - x
    ell = np.linalg.norm(e, axis=1)
    T = e / np.maximum(ell[:, None], 1e-15)
    return T, ell


def discrete_kappa(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Vertex κ from adjacent unit edges; returns (kappa, ell)."""
    T, ell = edge_tangents(x)
    dT = T - np.roll(T, 1, axis=0)
    mean_ell = np.maximum(0.5 * (ell + np.roll(ell, 1)), 1e-15)
    kappa = np.linalg.norm(dT, axis=1) / mean_ell
    return kappa, ell


def energy_bend(x: np.ndarray) -> float:
    """Soft C¹: Σ ℓ̄ κ² ≈ ∫ κ² ds."""
    kappa, ell = discrete_kappa(x)
    mean_ell = 0.5 * (ell + np.roll(ell, 1))
    return float(np.sum(mean_ell * kappa * kappa))


def energy_c2(x: np.ndarray) -> float:
    """Soft C²: Σ (κ_{i+1} − κ_i)²."""
    kappa, _ = discrete_kappa(x)
    d = np.roll(kappa, -1) - kappa
    return float(np.sum(d * d))


def max_abs_kappa(x: np.ndarray) -> float:
    return float(np.max(discrete_kappa(x)[0]))


def mean_edge_length(x: np.ndarray) -> float:
    return float(np.mean(np.linalg.norm(np.roll(x, -1, axis=0) - x, axis=1)))


def _segment_distance(
    a0: np.ndarray, a1: np.ndarray, b0: np.ndarray, b1: np.ndarray
) -> float:
    """Closest distance between segments a0–a1 and b0–b1."""
    u = a1 - a0
    v = b1 - b0
    w = a0 - b0
    A = float(np.dot(u, u))
    B = float(np.dot(u, v))
    C = float(np.dot(v, v))
    D = float(np.dot(u, w))
    E = float(np.dot(v, w))
    den = A * C - B * B
    if abs(den) < 1e-15:
        sc = 0.0
        tc = (E / C) if C > 1e-15 else 0.0
    else:
        sc = (B * E - C * D) / den
        tc = (A * E - B * D) / den
    sc = float(np.clip(sc, 0.0, 1.0))
    tc = float(np.clip(tc, 0.0, 1.0))
    # One more clamp pass for endpoint cases
    d = (a0 + sc * u) - (b0 + tc * v)
    return float(np.linalg.norm(d))


def min_seg_distance(x: np.ndarray, *, skip: int = 2) -> float:
    """Min edge–edge distance on a closed polyline (skip near-ring neighbors)."""
    n = len(x)
    m = float("inf")
    for i in range(n):
        a0, a1 = x[i], x[(i + 1) % n]
        for j in range(i + 1, n):
            ring = min((i - j) % n, (j - i) % n)
            if ring <= skip:
                continue
            # shared-vertex edges already excluded by ring skip ≥ 2
            d = _segment_distance(a0, a1, x[j], x[(j + 1) % n])
            if d < m:
                m = d
    return float(m) if np.isfinite(m) else 0.0


def energy_thickness(
    x: np.ndarray, *, tau: float = DEFAULT_TAU, skip: int = 2
) -> float:
    """Soft tube: Σ max(0, τ·ē − d_seg)² over nonlocal edge pairs."""
    n = len(x)
    ebar = max(mean_edge_length(x), 1e-6)
    target = tau * ebar
    e = 0.0
    for i in range(n):
        a0, a1 = x[i], x[(i + 1) % n]
        for j in range(i + 1, n):
            ring = min((i - j) % n, (j - i) % n)
            if ring <= skip:
                continue
            d = _segment_distance(a0, a1, x[j], x[(j + 1) % n])
            gap = target - d
            if gap > 0.0:
                e += gap * gap
    return e


# ---------------------------------------------------------------------------
# Forces (FD) + descent
# ---------------------------------------------------------------------------


def grad_fd(x: np.ndarray, energy_fn, *, h: float = 1e-5, **kw) -> np.ndarray:
    g = np.zeros_like(x)
    for i in range(len(x)):
        for k in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, k] += h
            xm[i, k] -= h
            g[i, k] = (energy_fn(xp, **kw) - energy_fn(xm, **kw)) / (2.0 * h)
    return g


def force_scale(g: np.ndarray) -> float:
    return float(np.linalg.norm(g))


def barrel_radius(x: np.ndarray) -> float:
    """RMS of xy radius — rises as helix turns push apart."""
    xy = x[:, :2]
    return float(np.sqrt(np.mean(np.sum(xy * xy, axis=1))))


def descend(
    x0: np.ndarray,
    *,
    energy_fn=energy_perp,
    n_steps: int = 40,
    step: float = 0.35,
    p: float = DEFAULT_P,
    skip: int | None = None,
    length_w: float = 80.0,
    w_bend: float = DEFAULT_W_BEND,
    w_c2: float = 0.0,
    w_rep: float = DEFAULT_W_REP,
    w_thick: float = DEFAULT_W_THICK,
    w_wr: float = DEFAULT_W_WR,
    tau: float = DEFAULT_TAU,
    mobius_skip: int = 1,
    thick_skip: int = 2,
    sobolev_lam: float = 8.0,
    sobolev_s: float = DEFAULT_S,
) -> tuple[np.ndarray, list[dict]]:
    """Fractional H^s Armijo: E_⊥ + Möbius + thickness + bend + writhe hold.

    Analytic ∇ Möbius; FD for the rest. Armijo rejects clearance collapses.
    """
    x = np.asarray(x0, dtype=float).copy()
    x = x - x.mean(axis=0)
    L0 = curve_length(x)
    Wr0 = wr_signed(x)
    hist: list[dict] = []
    kw = dict(p=p, skip=skip)
    self_skip = resolve_skip(len(x), skip)

    def E_perp_y(y: np.ndarray) -> float:
        return float(energy_fn(y, **kw))

    def E_soft_fd(y: np.ndarray) -> float:
        """FD'd terms (no Möbius, no writhe — those use analytic grads)."""
        dL = curve_length(y) - L0
        return (
            E_perp_y(y)
            + w_bend * energy_bend(y)
            + w_c2 * energy_c2(y)
            + w_thick * energy_thickness(y, tau=tau, skip=thick_skip)
            + length_w * dL * dL
        )

    def E_wr(y: np.ndarray) -> float:
        dW = wr_signed(y) - Wr0
        return w_wr * dW * dW

    def E_aug(y: np.ndarray) -> float:
        return (
            E_soft_fd(y)
            + E_wr(y)
            + w_rep * float(energy_mobius_ks(y, skip_adjacent=mobius_skip))
        )

    def clearance_ok(curr_seg: float, trial: np.ndarray, ebar: float) -> bool:
        """Reject strand-passage steps; allow opening from near-coincident seeds."""
        tseg = min_seg_distance(trial, skip=thick_skip)
        # Never collapse existing clearance
        if curr_seg > 1e-8 and tseg < 0.85 * curr_seg:
            return False
        # Once already thick, enforce absolute floor (0.5 mean edge)
        if curr_seg >= 0.4 * ebar and tseg < 0.5 * ebar:
            return False
        return True

    for it in range(n_steps + 1):
        ep = E_perp_y(x)
        eb = energy_bend(x)
        er = float(energy_mobius_ks(x, skip_adjacent=mobius_skip))
        ebar = max(mean_edge_length(x), 1e-6)
        mseg = min_seg_distance(x, skip=thick_skip)
        Wr = wr_signed(x)
        hist.append(
            {
                "iter": float(it),
                "E": ep,
                "E_bend": eb,
                "E_rep": er,
                "E_thick": float(energy_thickness(x, tau=tau, skip=thick_skip)),
                "L": curve_length(x),
                "Wr": Wr,
                "Wr2": Wr * Wr,
                "barrel": barrel_radius(x),
                "kmax": max_abs_kappa(x),
                "min_self": min_self_distance(x, skip=self_skip),
                "min_seg": mseg,
                "seg_over_edge": mseg / ebar,
            }
        )
        if it == n_steps:
            break
        g = grad_fd(x, E_soft_fd, h=1e-5)
        if w_rep != 0.0:
            g = g + w_rep * grad_mobius_ks(x, skip_adjacent=mobius_skip)
        if w_wr != 0.0:
            Wr_now, g_wr = discrete_writhe_grad(x)
            g = g + (2.0 * w_wr * (float(Wr_now) - Wr0)) * g_wr
        g -= g.mean(axis=0)
        v = sobolev_precond_h(g, lam=sobolev_lam, s=sobolev_s)
        v -= v.mean(axis=0)
        dmax = float(np.max(np.linalg.norm(v, axis=1)))
        if dmax < 1e-14:
            break
        mean_edge = ebar
        dt = (step * mean_edge) / dmax
        e0 = E_aug(x)
        seg0 = mseg
        accepted = False
        for _ in range(16):
            trial = x - dt * v
            trial = trial - trial.mean(axis=0)
            if not clearance_ok(seg0, trial, mean_edge):
                dt *= 0.5
                continue
            if E_aug(trial) < e0 - 1e-14:
                x = trial
                accepted = True
                break
            dt *= 0.5
        if not accepted:
            break
    return x, hist


# ---------------------------------------------------------------------------
# Seeds
# ---------------------------------------------------------------------------


def _resample_closed(raw: np.ndarray, n_out: int) -> np.ndarray:
    ext = np.vstack([raw, raw[:1]])
    seg = np.linalg.norm(np.diff(ext, axis=0), axis=1)
    s = np.concatenate([[0.0], np.cumsum(seg)])
    L = float(s[-1])
    targets = np.linspace(0.0, L, n_out, endpoint=False)
    out = np.zeros((n_out, 3))
    for k, d in enumerate(targets):
        j = int(np.searchsorted(s, d, side="right") - 1)
        j = min(max(j, 0), len(s) - 2)
        t = (d - s[j]) / max(s[j + 1] - s[j], 1e-15)
        out[k] = (1.0 - t) * ext[j] + t * ext[j + 1]
    return out


def stadium_seed(n_out: int = 48) -> np.ndarray:
    raw = center_and_scale(
        helix_stadium(n_helix=16, n_cap=6, turns=2.5, length=1.8, r=0.28), 1.0
    )
    return _resample_closed(raw, n_out)


def circle_seed(n_out: int = 48, r: float = 1.0) -> np.ndarray:
    t = np.linspace(0.0, 2.0 * np.pi, n_out, endpoint=False)
    return np.stack([r * np.cos(t), r * np.sin(t), np.zeros(n_out)], 1)


def torus_knot_seed(
    n_out: int = 48, p: int = 2, q: int = 3, R: float = 1.0, r: float = 0.35
) -> np.ndarray:
    t = np.linspace(0.0, 2.0 * np.pi, n_out, endpoint=False)
    x = (R + r * np.cos(q * t)) * np.cos(p * t)
    y = (R + r * np.cos(q * t)) * np.sin(p * t)
    z = r * np.sin(q * t)
    return center_and_scale(np.stack([x, y, z], 1), 1.0)


def figure_eight_seed(n_out: int = 48) -> np.ndarray:
    """Parametric 4₁-style embedding (fallback if windychien dump missing)."""
    t = np.linspace(0.0, 2.0 * np.pi, n_out, endpoint=False)
    x = (2.0 + np.cos(2.0 * t)) * np.cos(3.0 * t)
    y = (2.0 + np.cos(2.0 * t)) * np.sin(3.0 * t)
    z = np.sin(4.0 * t)
    return center_and_scale(np.stack([x, y, z], 1), 1.0)


def ensure_windychien(name: str) -> None:
    path = ROOT / "build" / f"windychien_{name}_comp0.xyz"
    if path.is_file():
        return
    dump = ROOT / "build" / "dump_braid"
    if not dump.is_file():
        raise FileNotFoundError(f"missing {path} and {dump}")
    import subprocess

    subprocess.run([str(dump), name], cwd=str(ROOT), check=True)


def windychien_seed(name: str, n_out: int = 40) -> np.ndarray:
    try:
        ensure_windychien(name)
        from lie_rolling_gagliardo import prepare_windychien

        return prepare_windychien(name, n_out=n_out, root=ROOT)
    except (FileNotFoundError, RuntimeError, subprocess.CalledProcessError) as exc:
        print(f"  windychien {name} unavailable ({exc}); using parametric fallback")
        if name == "3_1":
            return torus_knot_seed(n_out, 2, 3)
        return figure_eight_seed(n_out)


# ---------------------------------------------------------------------------
# Probes
# ---------------------------------------------------------------------------


def probe_antiparallel() -> None:
    """Anti-parallel approach: Wr₂ force ~0, E_⊥ / E_e1 push apart."""
    gap = 0.15
    a = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    b = np.array([[1.0, gap, 0.0], [0.0, gap, 0.0]])  # anti-parallel

    def pack(g: float) -> np.ndarray:
        return np.vstack(
            [
                a[0],
                a[1],
                [1.5, 0.5 * g, 0.0],
                [b[0, 0], g, 0.0],
                [b[1, 0], g, 0.0],
                [-0.5, 0.5 * g, 0.0],
            ]
        )

    y = pack(gap)

    def mean_fy(energy_fn) -> float:
        # tiny 6-pt loop: keep skip=1 so the two strands still see each other
        g = grad_fd(y, energy_fn, skip=1, p=DEFAULT_P)
        return float(np.mean(g[3:5, 1]))

    _wr, g_wr = discrete_writhe_grad(y, skip=1)
    fy_wr = float(np.mean(2.0 * _wr * g_wr[3:5, 1]))
    fy_perp = mean_fy(energy_perp)
    fy_e1 = mean_fy(energy_e1)
    print(
        f"  antiparallel: fy(Wr²)={fy_wr:.3e}  fy(E_⊥)={fy_perp:.3e}  fy(E_e1)={fy_e1:.3e}"
    )
    # Wr² nearly blind vs E_perp magnitude, or wrong/weak sign
    assert abs(fy_perp) > 5.0 * max(abs(fy_wr), 1e-12) or fy_perp * fy_wr <= 0.0
    # -∇E should push upper strand away (+y) ⇒ fy_E < 0
    assert fy_perp < 0.0, "E_⊥ should decrease when gap increases (fy_upper < 0)"
    print("  probe_antiparallel: ok")


def s_curve_closed(n: int = 48) -> np.ndarray:
    """Closed loop containing a planar cubic S (κ sign change at the waist)."""
    # Open S: (t, t^3) for t∈[-1,1], then a far return arc to close.
    m = n // 2
    t = np.linspace(-1.0, 1.0, m)
    s = np.stack([t, t**3, np.zeros(m)], 1)
    # return from (1,1,0) to (-1,-1,0) via +z so the S itself carries the inflection
    alpha = np.linspace(0.0, 1.0, n - m, endpoint=False)
    p0 = np.array([1.0, 1.0, 0.0])
    p1 = np.array([-1.0, -1.0, 0.0])
    mid = np.array([0.0, 0.0, 1.2])
    ret = (
        (1 - alpha)[:, None] ** 2 * p0
        + 2 * (1 - alpha)[:, None] * alpha[:, None] * mid
        + alpha[:, None] ** 2 * p1
    )
    return center_and_scale(np.vstack([s, ret]), 1.0)


def frenet_N_raw(p: np.ndarray, *, kappa_eps: float = 1e-10) -> np.ndarray:
    """Frenet N without inheritance — zero where κ≈0 so flips are visible."""
    n = len(p)
    T = np.zeros_like(p)
    N = np.zeros_like(p)
    for i in range(n):
        T[i] = _safe_normalize(p[(i + 1) % n] - p[(i - 1) % n])
    for i in range(n):
        dT = T[(i + 1) % n] - T[(i - 1) % n]
        kn = float(np.linalg.norm(dT))
        if kn < kappa_eps:
            N[i] = 0.0
        else:
            N[i] = dT / kn
            N[i] = _safe_normalize(N[i] - np.dot(N[i], T[i]) * T[i])
    return N


def probe_inflection() -> None:
    """S-curve: Frenet N flips at κ sign change; Bishop e1 stays continuous."""
    x = s_curve_closed(48)
    _T, e1, _ = bishop_frame_closed(x)
    N = frenet_N_raw(x)

    def min_neighbor_dot(v: np.ndarray) -> float:
        # ignore near-zero rows (κ≈0)
        norms = np.linalg.norm(v, axis=1)
        dots = []
        for i in range(len(v)):
            j = (i + 1) % len(v)
            if norms[i] < 0.5 or norms[j] < 0.5:
                continue
            dots.append(float(np.dot(v[i], v[j])))
        return float(min(dots)) if dots else 1.0

    min_N = min_neighbor_dot(N)
    min_e1 = min_neighbor_dot(e1)
    # also: Bishop energy finite + smooth under FD; Frenet ablation jumps across waist
    Ee = energy_e1(x)
    Ef = energy_frenet_ablation(x)
    ge = force_scale(grad_fd(x, energy_e1))
    gf = force_scale(grad_fd(x, energy_frenet_ablation))
    print(
        f"  S-curve: min N·N_next={min_N:.3f}  min e1·e1_next={min_e1:.3f}  "
        f"E_e1={Ee:.3e}|g|={ge:.3e}  E_frenet={Ef:.3e}|g|={gf:.3e}"
    )
    assert min_N < -0.2, "Frenet N should reverse across the inflection"
    assert min_e1 > 0.5, "Bishop e1 should stay continuous across the inflection"
    assert np.isfinite(Ee) and np.isfinite(ge)
    print("  probe_inflection: ok")


def probe_binormal() -> None:
    """Stacked rings: E_e1 weak, E_⊥ still repels."""
    n = 24
    t = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    r = 1.0
    zgap = 0.25
    ring0 = np.stack([r * np.cos(t), r * np.sin(t), np.zeros(n)], 1)
    ring1 = ring0.copy()
    ring1[:, 2] = zgap
    x = np.vstack([ring0, [[r, 0.0, zgap]], ring1[::-1]])
    x = center_and_scale(x, 1.0)

    def mean_fz_upper(energy_fn) -> float:
        # stacked rings ~49 verts; auto skip still leaves inter-ring pairs
        g = grad_fd(x, energy_fn, p=DEFAULT_P)
        m = x[:, 2] > x[:, 2].mean()
        return float(np.mean(g[m, 2]))

    fz_perp = mean_fz_upper(energy_perp)
    fz_e1 = mean_fz_upper(energy_e1)
    print(f"  binormal: fz_upper(E_⊥)={fz_perp:.3e}  fz_upper(E_e1)={fz_e1:.3e}")
    assert fz_perp < 0.0, "E_⊥ should repel stacked rings along binormal"
    assert abs(fz_perp) >= abs(fz_e1) * 0.5 or fz_e1 >= 0.0
    print("  probe_binormal: ok")


def probe_rank_and_descend() -> None:
    c = circle_seed(36)
    s = stadium_seed(36)
    Ec, Es = energy_perp(c), energy_perp(s)
    print(
        f"  rank E_⊥: circle={Ec:.3e} stadium={Es:.3e}  skip={default_skip(36)}  "
        f"Möbius={energy_mobius_ks(s):.3e}  "
        f"min_seg/ē={min_seg_distance(s)/max(mean_edge_length(s),1e-6):.2f}"
    )
    assert Es > 1.2 * Ec

    def check_clearance(name: str, x0: np.ndarray, n_steps: int = 40) -> None:
        _x1, hist = descend(x0, n_steps=n_steps)
        h0, h1 = hist[0], hist[-1]
        print(
            f"  {name}: E_⊥ {h0['E']:.3e}→{h1['E']:.3e}  "
            f"min_seg/ē {h0['seg_over_edge']:.2f}→{h1['seg_over_edge']:.2f}  "
            f"barrel {h0['barrel']:.3f}→{h1['barrel']:.3f}"
        )
        assert h1["seg_over_edge"] >= 1.5, f"{name}: need min_seg ≥ 1.5 mean_edge"
        assert abs(h1["L"] - h0["L"]) / h0["L"] < 0.15

    check_clearance("stadium", s, 50)
    check_clearance("trefoil", torus_knot_seed(36, 2, 3), 40)
    check_clearance("4_1", windychien_seed("4_1", n_out=36), 50)
    print("  probe_rank_and_descend: ok")


# ---------------------------------------------------------------------------
# Sheets
# ---------------------------------------------------------------------------


def _plot_curve_3d(ax, y: np.ndarray, title: str) -> None:
    yy = np.vstack([y, y[:1]])
    ax.plot(yy[:, 0], yy[:, 1], yy[:, 2], "C3-", lw=1.6)
    _T, e1, _ = bishop_frame_closed(y)
    for i in range(0, len(y), max(1, len(y) // 10)):
        p = y[i]
        q = p + 0.22 * e1[i]
        ax.plot([p[0], q[0]], [p[1], q[1]], [p[2], q[2]], "C0-", lw=0.7, alpha=0.65)
    ax.set_title(title, fontsize=7)
    ax.set_box_aspect((1, 1, 1))
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_zticks([])


def write_sheet(
    out_dir: str,
    *,
    n_steps: int = 40,
    sobolev_s: float = DEFAULT_S,
    w_bend: float = DEFAULT_W_BEND,
    w_c2: float = 0.0,
    w_rep: float = DEFAULT_W_REP,
    w_thick: float = DEFAULT_W_THICK,
    tau: float = DEFAULT_TAU,
) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out_dir, exist_ok=True)
    x0 = stadium_seed(40)
    kw = dict(
        sobolev_s=sobolev_s,
        w_bend=w_bend,
        w_c2=w_c2,
        w_rep=w_rep,
        w_thick=w_thick,
        tau=tau,
    )
    # A/B: thickness+Möbius vs bare (no rep, no thick)
    _, hist_ab_rep = descend(x0, n_steps=20, **kw)
    _, hist_ab_bare = descend(
        x0, n_steps=20, sobolev_s=sobolev_s, w_bend=w_bend, w_c2=w_c2, w_rep=0.0, w_thick=0.0
    )
    x1, hist = descend(x0, n_steps=n_steps, **kw)

    fig = plt.figure(figsize=(11, 4.2))
    for col, (title, y) in enumerate([("before", x0), (f"after {n_steps}", x1)]):
        ax = fig.add_subplot(1, 3, col + 1, projection="3d")
        h = hist[0] if col == 0 else hist[-1]
        _plot_curve_3d(
            ax,
            y,
            f"{title}\nE_⊥={h['E']:.2e} Möb={h['E_rep']:.2e}\n"
            f"min_seg/ē={h['seg_over_edge']:.2f} barrel={h['barrel']:.2f}",
        )
    ax = fig.add_subplot(1, 3, 3)
    it = [h["iter"] for h in hist]
    ax.plot(it, [h["E"] for h in hist], "C0-o", ms=2, label="E_⊥")
    ax.plot(it, [h["E_rep"] for h in hist], "C1-o", ms=2, label="Möbius")
    ax2 = ax.twinx()
    ax2.plot(it, [h["seg_over_edge"] for h in hist], "C2-o", ms=2, label="min_seg/ē")
    ax.legend(loc="upper left", fontsize=7)
    ax2.legend(loc="upper right", fontsize=7)
    ax.set_title(
        f"H^{{{sobolev_s:g}}} w_rep={w_rep:g} τ={tau:g} w_th={w_thick:g}", fontsize=8
    )
    fig.suptitle("Stadium — E_⊥ + Möbius + thickness + C¹", fontsize=11)
    path = os.path.join(out_dir, "stadium_early_bishop_solid_angle_sheet.png")
    fig.tight_layout()
    fig.savefig(path, dpi=130, bbox_inches="tight")
    plt.close(fig)

    rows = [
        "# stadium_early: Bishop E_⊥ + Möbius + thickness + C¹",
        "",
        f"p={DEFAULT_P:g}, s={sobolev_s:g}, w_rep={w_rep:g}, "
        f"w_thick={w_thick:g}, τ={tau:g}, w_bend={w_bend:g}.",
        f"E_⊥ {hist[0]['E']:.4e}→{hist[-1]['E']:.4e}  "
        f"Möbius {hist[0]['E_rep']:.4e}→{hist[-1]['E_rep']:.4e}  "
        f"min_seg/ē {hist[0]['seg_over_edge']:.3f}→{hist[-1]['seg_over_edge']:.3f}  "
        f"barrel {hist[0]['barrel']:.3f}→{hist[-1]['barrel']:.3f}",
        "",
        "## A/B (20 steps)",
        f"- w_rep={w_rep:g}, w_thick={w_thick:g}: "
        f"min_seg/ē {hist_ab_rep[0]['seg_over_edge']:.3f}→{hist_ab_rep[-1]['seg_over_edge']:.3f}",
        f"- bare (w_rep=w_thick=0): "
        f"min_seg/ē {hist_ab_bare[0]['seg_over_edge']:.3f}→{hist_ab_bare[-1]['seg_over_edge']:.3f}",
        "",
        "| t | E_perp | E_rep | E_thick | Wr2 | min_seg/e | barrel |",
        "|---|---|---|---|---|---|---|",
    ]
    for h in hist[:: max(1, len(hist) // 12)]:
        rows.append(
            f"| {int(h['iter'])} | {h['E']:.3e} | {h['E_rep']:.3e} | {h['E_thick']:.3e} | "
            f"{h['Wr2']:.3e} | {h['seg_over_edge']:.3f} | {h['barrel']:.3f} |"
        )
    open(
        os.path.join(out_dir, "stadium_early_bishop_solid_angle_README.md"), "w"
    ).write("\n".join(rows) + "\n")
    np.savetxt(os.path.join(out_dir, "stadium_early_before.xyz"), x0)
    np.savetxt(os.path.join(out_dir, "stadium_early_after.xyz"), x1)
    print(f"  wrote {path}")
    return path


def write_knot_gallery(
    out_dir: str,
    seeds: list[tuple[str, np.ndarray]],
    *,
    subdir: str,
    title: str,
    n_steps: int = 40,
    sobolev_s: float = DEFAULT_S,
    w_bend: float = DEFAULT_W_BEND,
    w_c2: float = 0.0,
    w_rep: float = DEFAULT_W_REP,
    w_thick: float = DEFAULT_W_THICK,
    w_wr: float = DEFAULT_W_WR,
    tau: float = DEFAULT_TAU,
    clearance_floor: float = 1.5,
    wr_rel_tol: float = 0.35,
) -> str:
    """Descend each seed; write PNG + README. Soft-fail clearance / Wr hold."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    knot_dir = os.path.join(out_dir, subdir)
    os.makedirs(knot_dir, exist_ok=True)
    n = len(seeds[0][1]) if seeds else 0

    results: list[tuple[str, np.ndarray, np.ndarray, list[dict]]] = []
    for name, x0 in seeds:
        x1, hist = descend(
            x0,
            n_steps=n_steps,
            sobolev_s=sobolev_s,
            w_bend=w_bend,
            w_c2=w_c2,
            w_rep=w_rep,
            w_thick=w_thick,
            w_wr=w_wr,
            tau=tau,
        )
        results.append((name, x0, x1, hist))
        np.savetxt(os.path.join(knot_dir, f"{name}_before.xyz"), x0)
        np.savetxt(os.path.join(knot_dir, f"{name}_after.xyz"), x1)
        h0, h1 = hist[0], hist[-1]
        clear_ok = h1["seg_over_edge"] >= clearance_floor
        wr_den = max(abs(h0["Wr"]), 1.0)
        topo_ok = abs(h1["Wr"] - h0["Wr"]) / wr_den <= wr_rel_tol
        flags = []
        flags.append("clear" if clear_ok else f"CLEAR(<{clearance_floor:g})")
        flags.append("topo" if topo_ok else "TOPO")
        print(
            f"  {name}: E_⊥ {h0['E']:.3e}→{h1['E']:.3e}  "
            f"min_seg/ē {h0['seg_over_edge']:.2f}→{h1['seg_over_edge']:.2f}  "
            f"Wr {h0['Wr']:.2f}→{h1['Wr']:.2f}  [{','.join(flags)}]"
        )

    fig = plt.figure(figsize=(12, 2.6 * max(len(results), 1)))
    for row, (name, x0, x1, hist) in enumerate(results):
        h0, h1 = hist[0], hist[-1]
        ax0 = fig.add_subplot(len(results), 3, 3 * row + 1, projection="3d")
        _plot_curve_3d(
            ax0,
            x0,
            f"{name} before\nE={h0['E']:.2e} seg/ē={h0['seg_over_edge']:.2f}",
        )
        ax1 = fig.add_subplot(len(results), 3, 3 * row + 2, projection="3d")
        _plot_curve_3d(
            ax1,
            x1,
            f"{name} after {n_steps}\nE={h1['E']:.2e} seg/ē={h1['seg_over_edge']:.2f}",
        )
        ax = fig.add_subplot(len(results), 3, 3 * row + 3)
        it = [h["iter"] for h in hist]
        ax.plot(it, [h["E"] for h in hist], "C0-", label="E_⊥")
        ax.plot(it, [h["Wr"] for h in hist], "C3-", label="Wr")
        ax2 = ax.twinx()
        ax2.plot(it, [h["seg_over_edge"] for h in hist], "C2-", label="min_seg/ē")
        ax2.axhline(clearance_floor, color="C3", ls="--", lw=0.8, alpha=0.7)
        ax.legend(loc="upper left", fontsize=6)
        ax2.legend(loc="upper right", fontsize=6)
        ax.set_title(f"{name} metrics", fontsize=8)
    fig.suptitle(
        f"{title} — H^{{{sobolev_s:g}}} w_wr={w_wr:g} τ={tau:g} thick={w_thick:g}",
        fontsize=11,
    )
    path = os.path.join(knot_dir, f"{subdir}_bishop_solid_angle_sheet.png")
    fig.tight_layout()
    fig.savefig(path, dpi=120, bbox_inches="tight")
    plt.close(fig)

    rows = [
        f"# {subdir}: Bishop E_⊥ + Möbius + thickness + C¹ + writhe hold",
        "",
        f"s={sobolev_s:g}, w_rep={w_rep:g}, w_thick={w_thick:g}, τ={tau:g}, "
        f"w_wr={w_wr:g}, w_bend={w_bend:g}, steps={n_steps}, n={n}, "
        f"floor min_seg/ē≥{clearance_floor:g}, |ΔWr|/max(|Wr0|,1)≤{wr_rel_tol:g}",
        "",
        "| knot | E0 | E1 | Wr0 | Wr1 | seg/e0 | seg/e1 | barrel0 | barrel1 | clear | topo |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for name, _x0, _x1, hist in results:
        h0, h1 = hist[0], hist[-1]
        clear = "yes" if h1["seg_over_edge"] >= clearance_floor else "no"
        wr_den = max(abs(h0["Wr"]), 1.0)
        topo = "yes" if abs(h1["Wr"] - h0["Wr"]) / wr_den <= wr_rel_tol else "no"
        rows.append(
            f"| {name} | {h0['E']:.3e} | {h1['E']:.3e} | "
            f"{h0['Wr']:.3f} | {h1['Wr']:.3f} | "
            f"{h0['seg_over_edge']:.3f} | {h1['seg_over_edge']:.3f} | "
            f"{h0['barrel']:.3f} | {h1['barrel']:.3f} | {clear} | {topo} |"
        )
    open(os.path.join(knot_dir, "README.md"), "w").write("\n".join(rows) + "\n")
    print(f"  wrote {path}")
    return path


def write_knots_sheet(out_dir: str, *, n: int = 48, **kw) -> str:
    seeds = [
        ("circle", circle_seed(n)),
        ("trefoil_tq", torus_knot_seed(n, 2, 3)),
        ("3_1", windychien_seed("3_1", n_out=n)),
        ("4_1", windychien_seed("4_1", n_out=n)),
    ]
    return write_knot_gallery(
        out_dir, seeds, subdir="knots", title="Other knots", **kw
    )


def write_hard_sheet(out_dir: str, *, n: int = 48, **kw) -> str:
    """Harder windychien knots + 4_1 reference."""
    names = ("4_1", "5_2", "6_1", "7_1", "8_19")
    seeds: list[tuple[str, np.ndarray]] = []
    for name in names:
        seeds.append((name, windychien_seed(name, n_out=n)))
    return write_knot_gallery(
        out_dir, seeds, subdir="hard", title="Harder knots", **kw
    )


def main() -> None:
    ap = argparse.ArgumentParser(description="Bishop solid-angle / normal-plane probe")
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--early", action="store_true")
    ap.add_argument("--knots", action="store_true")
    ap.add_argument("--hard", action="store_true")
    ap.add_argument("--steps", type=int, default=40)
    ap.add_argument("--sobolev-s", type=float, default=DEFAULT_S)
    ap.add_argument("--w-bend", type=float, default=DEFAULT_W_BEND)
    ap.add_argument("--w-c2", type=float, default=0.0)
    ap.add_argument("--w-rep", type=float, default=DEFAULT_W_REP)
    ap.add_argument("--w-thick", type=float, default=DEFAULT_W_THICK)
    ap.add_argument("--w-wr", type=float, default=DEFAULT_W_WR)
    ap.add_argument("--tau", type=float, default=DEFAULT_TAU)
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    out = args.out or str(ROOT / "build/bishop_solid_angle_frames")

    sheet_kw = dict(
        n_steps=args.steps,
        sobolev_s=float(args.sobolev_s),
        w_bend=float(args.w_bend),
        w_c2=float(args.w_c2),
        w_rep=float(args.w_rep),
        w_thick=float(args.w_thick),
        w_wr=float(args.w_wr),
        tau=float(args.tau),
    )

    do_probes = args.probes or not (args.early or args.knots or args.hard)
    if do_probes:
        probe_antiparallel()
        probe_inflection()
        probe_binormal()
        probe_rank_and_descend()
    if args.early:
        write_sheet(out, **sheet_kw)
    if args.knots:
        write_knots_sheet(out, **sheet_kw)
    if args.hard:
        write_hard_sheet(out, **sheet_kw)


if __name__ == "__main__":
    main()
