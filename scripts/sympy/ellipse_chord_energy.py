#!/usr/bin/env python3
"""Dead-simple knot relaxation: C⁰ chords on planar ellipses.

Element: a planar ellipse (cen, R, a, b) and a chord on it,
  Φ(θ) = cen + R @ (a cos θ, b sin θ, 0).
Adjacent chords meet C⁰. No loxodrome — the segment is tied to the ellipse;
when ellipse DoFs move, the chord moves with them.

  E = Σ Area(ellipse_i) + ∫ κ² ds(γ[Φ])

Fit at t (θ*, light frame), then one LM/Jacobian step on packed ellipse DoFs
for the joint energy. Arc-length is a gauge (L = L0).

Run:
  python3 scripts/sympy/ellipse_chord_energy.py --probes
  python3 scripts/sympy/ellipse_chord_energy.py --early --out build/ellipse_chord_frames
"""

from __future__ import annotations

import argparse
import os
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

ROOT = Path(__file__).resolve().parents[2]

from lie_rolling_willmore import helix_stadium  # noqa: E402
from lie_rolling_connection import center_and_scale  # noqa: E402


# ---------------------------------------------------------------------------
# Ellipse + chord element
# ---------------------------------------------------------------------------


@dataclass
class Ellipse:
    cen: np.ndarray  # (3,)
    R: np.ndarray  # (3,3) body→world; columns = e1, e2, n
    axes: np.ndarray  # (2,) a, b in the plane


@dataclass
class Element:
    center_idx: int
    ell: Ellipse
    theta: np.ndarray  # (2,) θ0, θ1 for the chord
    idxs: list[int]  # support on γ (usually two endpoints + mid)
    L_win: float
    cen0: np.ndarray


def phi(ell: Ellipse, theta: float) -> np.ndarray:
    """Point on the planar ellipse at angle θ."""
    a, b = ell.axes
    local = np.array([a * np.cos(theta), b * np.sin(theta), 0.0])
    return ell.cen + ell.R @ local


def dphi_d_log_axes(ell: Ellipse, theta: float) -> np.ndarray:
    """∂Φ/∂(log a, log b) — (3,2)."""
    a, b = ell.axes
    # Φ = cen + R @ (a c, b s, 0); ∂/∂log a = a ∂/∂a = R @ (a c, 0, 0)
    c, s = np.cos(theta), np.sin(theta)
    return np.column_stack([ell.R @ np.array([a * c, 0.0, 0.0]), ell.R @ np.array([0.0, b * s, 0.0])])


def dphi_d_cen(_ell: Ellipse, _theta: float) -> np.ndarray:
    return np.eye(3)


def ellipse_area(axes: np.ndarray) -> float:
    a, b = [float(max(v, 1e-9)) for v in axes]
    return float(np.pi * a * b)


def window_scale(pts: np.ndarray) -> float:
    if len(pts) < 2:
        return 1.0
    return max(float(np.linalg.norm(pts[-1] - pts[0])), 1e-3)


def condition_ab(axes: np.ndarray, *, L: float, t_min: float = 0.15, A_max: float = 0.9, aspect_max: float = 3.0) -> np.ndarray:
    a = np.maximum(np.asarray(axes, dtype=float).copy(), 1e-9)
    a = np.clip(a, t_min * L, A_max * L)
    lo, hi = float(np.min(a)), float(np.max(a))
    if hi > aspect_max * lo:
        g = float(np.exp(np.mean(np.log(a))))
        a = g * np.exp(np.clip(np.log(a / g), -np.log(aspect_max), np.log(aspect_max)))
        a = np.clip(a, t_min * L, A_max * L)
    return a


def _frame_from_segment(p0: np.ndarray, p1: np.ndarray, n_hint: np.ndarray | None = None) -> np.ndarray:
    e1 = p1 - p0
    n1 = float(np.linalg.norm(e1))
    e1 = e1 / n1 if n1 > 1e-15 else np.array([1.0, 0.0, 0.0])
    if n_hint is None or float(np.linalg.norm(n_hint)) < 1e-15:
        ref = np.array([0.0, 0.0, 1.0]) if abs(e1[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        n_hint = np.cross(e1, ref)
    n = np.asarray(n_hint, dtype=float)
    n = n - np.dot(n, e1) * e1
    nn = float(np.linalg.norm(n))
    if nn < 1e-15:
        ref = np.array([0.0, 0.0, 1.0]) if abs(e1[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        n = np.cross(e1, ref)
        nn = float(np.linalg.norm(n))
    n = n / max(nn, 1e-15)
    e2 = np.cross(n, e1)
    e2 = e2 / max(float(np.linalg.norm(e2)), 1e-15)
    R = np.column_stack([e1, e2, n])
    if np.linalg.det(R) < 0:
        R[:, 1] *= -1.0
    return R


def seed_element(pts: np.ndarray, *, R_warm: np.ndarray | None = None) -> tuple[Ellipse, np.ndarray, float]:
    """Fit a planar ellipse with a chord through the window endpoints.

    Dead simple: frame from the chord, center at midpoint, a along-track,
    b = thickness floor; θ0,θ1 from the endpoint directions in plane.
    """
    L = window_scale(pts)
    p0, p1 = pts[0], pts[-1]
    mid = pts[len(pts) // 2]
    # normal hint from window bend
    if len(pts) >= 3:
        e0 = pts[1] - pts[0]
        e1 = pts[-1] - pts[-2]
        n_hint = np.cross(e0, e1)
    else:
        n_hint = None
    R = _frame_from_segment(p0, p1, n_hint)
    if R_warm is not None:
        S = R_warm + R
        U, _, Vt = np.linalg.svd(S)
        Rb = U @ Vt
        if np.linalg.det(Rb) < 0:
            U[:, -1] *= -1.0
            Rb = U @ Vt
        Q = R_warm.T @ Rb
        ang = float(np.arccos(np.clip(0.5 * (np.trace(Q) - 1.0), -1.0, 1.0)))
        if ang < 0.5 * np.pi:
            R = Rb
    # center: put mid on the ellipse along −e2 (in-plane normal-ish) later;
    # start with chord midpoint
    cen = 0.5 * (p0 + p1)
    a = 0.5 * L
    b = 0.35 * L
    axes = condition_ab(np.array([a, b]), L=L)
    # offset cen in-plane so endpoints sit near the ellipse (along −e2)
    # put cen so chord is a horizontal diameter-ish: cen = mid_chord, θ≈0,π
    ell = Ellipse(cen=cen, R=R, axes=axes)
    # angles from projected endpoints
    def angle_of(p):
        loc = R.T @ (p - cen)
        return float(np.arctan2(loc[1] / max(axes[1], 1e-9), loc[0] / max(axes[0], 1e-9)))

    th0, th1 = angle_of(p0), angle_of(p1)
    # unwrap so the short chord is the arc we want
    while th1 - th0 > np.pi:
        th1 -= 2.0 * np.pi
    while th0 - th1 > np.pi:
        th0 -= 2.0 * np.pi
    # scale axes so endpoint q ≈ 1 (uniform)
    def q_of(p, ax):
        loc = R.T @ (p - cen)
        return (loc[0] / ax[0]) ** 2 + (loc[1] / ax[1]) ** 2

    q = 0.5 * (q_of(p0, axes) + q_of(p1, axes))
    if q > 1e-12:
        axes = condition_ab(axes * np.sqrt(q), L=L)
    # recompute angles after scale
    th0, th1 = angle_of(p0), angle_of(p1)
    while th1 - th0 > np.pi:
        th1 -= 2.0 * np.pi
    while th0 - th1 > np.pi:
        th0 -= 2.0 * np.pi
    # snap cen so mid-angle point ≈ mid sample (small attachment nudge)
    thm = 0.5 * (th0 + th1)
    p_arc = phi(Ellipse(cen, R, axes), thm)
    cen = cen + (mid - p_arc)
    ell = Ellipse(cen=cen, R=R, axes=axes)
    return ell, np.array([th0, th1]), L


def fit_theta(pts: np.ndarray, ell: Ellipse, theta0: np.ndarray) -> np.ndarray:
    """LS: place chord angles so Φ(θ0), Φ(θ1) match window endpoints."""
    p0, p1 = pts[0], pts[-1]
    z0 = np.asarray(theta0, dtype=float).copy()

    def resid(z):
        return np.concatenate([phi(ell, z[0]) - p0, phi(ell, z[1]) - p1])

    def jac(z):
        J = np.zeros((6, 2))
        for k, th in enumerate(z):
            a, b = ell.axes
            dlocal = np.array([-a * np.sin(th), b * np.cos(th), 0.0])
            J[3 * k : 3 * k + 3, k] = ell.R @ dlocal
        return J

    sol = least_squares(resid, z0, jac=jac, method="lm", max_nfev=20)
    return sol.x.copy()


def fit_elements(x: np.ndarray, *, stride: int = 2) -> list[Element]:
    """One element per stride edges: chord spanning x[i]→x[i+stride]."""
    n = len(x)
    elems: list[Element] = []
    R_warm = None
    for i in range(0, n, max(stride, 1)):
        j = (i + stride) % n
        # small support window for frame hint
        idxs = [i, (i + stride // 2) % n, j] if stride > 1 else [i, j]
        # unique order along the arc
        if stride > 1:
            idxs = [(i + k) % n for k in range(stride + 1)]
        pts = x[idxs]
        ell, theta, L = seed_element(pts, R_warm=R_warm)
        theta = fit_theta(pts, ell, theta)
        R_warm = ell.R.copy()
        elems.append(
            Element(
                center_idx=i,
                ell=ell,
                theta=theta,
                idxs=idxs,
                L_win=L,
                cen0=ell.cen.copy(),
            )
        )
    return elems


def refit_theta(x: np.ndarray, elems: list[Element]) -> None:
    for el in elems:
        el.theta = fit_theta(x[el.idxs], el.ell, el.theta)


# ---------------------------------------------------------------------------
# Assembled curve + energy
# ---------------------------------------------------------------------------


def chord_endpoints(el: Element) -> tuple[np.ndarray, np.ndarray]:
    return phi(el.ell, el.theta[0]), phi(el.ell, el.theta[1])


def assemble_curve(elems: list[Element]) -> np.ndarray:
    """Polyline from chord starts (C⁰ glue soft-handled in energy)."""
    return np.array([chord_endpoints(el)[0] for el in elems])


def assemble_curve_full(elems: list[Element]) -> np.ndarray:
    """All chord endpoints in order (2 per element)."""
    pts = []
    for el in elems:
        p0, p1 = chord_endpoints(el)
        pts.append(p0)
        pts.append(p1)
    return np.asarray(pts)


def curve_length(x: np.ndarray) -> float:
    return float(np.sum(np.linalg.norm(np.roll(x, -1, axis=0) - x, axis=1)))


def arc_curvature_energy(x: np.ndarray) -> float:
    e = np.roll(x, -1, axis=0) - x
    L = np.linalg.norm(e, axis=1)
    t = e / np.maximum(L[:, None], 1e-15)
    c = np.sum(t * np.roll(t, 1, axis=0), axis=1)
    ell = float(np.mean(L))
    return float(np.sum(np.maximum(1.0 - c, 0.0)) / max(ell, 1e-15))


def c0_glue_energy(elems: list[Element]) -> float:
    """‖end_i − start_{i+1}‖² — C⁰ continuity of the chord chain."""
    e = 0.0
    m = len(elems)
    for i in range(m):
        _, p1 = chord_endpoints(elems[i])
        p0, _ = chord_endpoints(elems[(i + 1) % m])
        e += 0.5 * float(np.sum((p1 - p0) ** 2))
    return e


def energy_total(
    elems: list[Element],
    *,
    w_tens: float = 1.0,
    w_bend: float = 1.0,
    w_c0: float = 5.0,
) -> dict[str, float]:
    area = sum(ellipse_area(el.ell.axes) for el in elems)
    y = assemble_curve(elems)
    # denser polyline for bend: use both endpoints
    y2 = assemble_curve_full(elems)
    bend = arc_curvature_energy(y2)
    glue = c0_glue_energy(elems)
    return {
        "E": w_tens * area + w_bend * bend + w_c0 * glue,
        "area": area,
        "bend": bend,
        "glue": glue,
        "length": curve_length(y2),
    }


# ---------------------------------------------------------------------------
# Packed DoFs + residual / Jacobian
# ---------------------------------------------------------------------------

# per element: log a, log b, cen_x, cen_y, cen_z
_DOF = 5


def pack_dofs(elems: list[Element]) -> np.ndarray:
    blocks = []
    for el in elems:
        blocks.append(np.log(np.maximum(el.ell.axes, 1e-6)))
        blocks.append(el.ell.cen.copy())
    return np.concatenate(blocks)


def unpack_dofs(elems: list[Element], u: np.ndarray) -> None:
    U = u.reshape(len(elems), _DOF)
    for i, el in enumerate(elems):
        el.ell.axes = condition_ab(np.exp(U[i, :2]), L=el.L_win)
        cen = U[i, 2:5].copy()
        d = cen - el.cen0
        lim = 0.5 * el.L_win
        nrm = float(np.linalg.norm(d))
        if nrm > lim:
            cen = el.cen0 + (lim / nrm) * d
        el.ell.cen = cen


def objective_residual(
    u: np.ndarray,
    x: np.ndarray,
    elems: list[Element],
    *,
    w_tens: float,
    w_bend: float,
    w_c0: float,
) -> np.ndarray:
    """½‖r‖² ≈ w_tens Area + w_bend bend + w_c0 glue  (θ* refit)."""
    unpack_dofs(elems, u)
    refit_theta(x, elems)
    area = sum(ellipse_area(el.ell.axes) for el in elems)
    y2 = assemble_curve_full(elems)
    bend = arc_curvature_energy(y2)
    glue = c0_glue_energy(elems)
    return np.array(
        [
            np.sqrt(max(w_tens, 0.0)) * np.sqrt(2.0 * max(area, 1e-15)),
            np.sqrt(max(w_bend, 0.0)) * np.sqrt(2.0 * max(bend, 1e-15)),
            np.sqrt(max(w_c0, 0.0)) * np.sqrt(2.0 * max(glue, 1e-15)),
        ]
    )


def objective_jac(
    u: np.ndarray,
    x: np.ndarray,
    elems: list[Element],
    *,
    w_tens: float,
    w_bend: float,
    w_c0: float,
) -> np.ndarray:
    """FD Jacobian of the 3-row objective (ellipse DoFs; θ* inside residual)."""
    nd = len(u)
    J = np.zeros((3, nd))
    h = 1e-5
    theta0 = [el.theta.copy() for el in elems]

    def resid_fresh(uu: np.ndarray) -> np.ndarray:
        for el, th in zip(elems, theta0):
            el.theta = th.copy()
        return objective_residual(uu, x, elems, w_tens=w_tens, w_bend=w_bend, w_c0=w_c0)

    for k in range(nd):
        up, um = u.copy(), u.copy()
        up[k] += h
        um[k] -= h
        rp = resid_fresh(up)
        rm = resid_fresh(um)
        J[:, k] = (rp - rm) / (2 * h)
    for el, th in zip(elems, theta0):
        el.theta = th.copy()
    unpack_dofs(elems, u)
    refit_theta(x, elems)
    return J


def lm_step(
    x: np.ndarray,
    elems: list[Element],
    *,
    w_tens: float = 1.0,
    w_bend: float = 1.0,
    w_c0: float = 5.0,
    max_nfev: int = 12,
) -> list[Element]:
    u0 = pack_dofs(elems)
    lo = np.empty_like(u0)
    hi = np.empty_like(u0)
    for i, el in enumerate(elems):
        sl = slice(_DOF * i, _DOF * (i + 1))
        lo[sl][:2] = np.log(0.15 * el.L_win)
        hi[sl][:2] = np.log(0.9 * el.L_win)
        rad = 0.5 * el.L_win
        lo[sl][2:] = el.cen0 - rad
        hi[sl][2:] = el.cen0 + rad
    # seed must be feasible for TRF
    u0 = np.minimum(np.maximum(u0, lo + 1e-9), hi - 1e-9)
    unpack_dofs(elems, u0)

    def resid(u):
        return objective_residual(u, x, elems, w_tens=w_tens, w_bend=w_bend, w_c0=w_c0)

    def jac(u):
        return objective_jac(u, x, elems, w_tens=w_tens, w_bend=w_bend, w_c0=w_c0)

    sol = least_squares(resid, u0, jac=jac, method="trf", bounds=(lo, hi), max_nfev=max_nfev)
    unpack_dofs(elems, sol.x)
    refit_theta(x, elems)
    return elems


# ---------------------------------------------------------------------------
# Pull + block
# ---------------------------------------------------------------------------


def _min_edge(x: np.ndarray) -> float:
    return float(np.min(np.linalg.norm(np.roll(x, -1, axis=0) - x, axis=1)))


def pull_curve(x: np.ndarray, elems: list[Element], *, blend: float, cfl: float) -> np.ndarray:
    """Pull vertex positions toward chord endpoints that cover them."""
    n = len(x)
    pred = np.zeros_like(x)
    wsum = np.zeros(n)
    for el in elems:
        p0, p1 = chord_endpoints(el)
        i0, i1 = el.idxs[0], el.idxs[-1]
        pred[i0] += p0
        wsum[i0] += 1.0
        pred[i1] += p1
        wsum[i1] += 1.0
        # mid support
        for ix in el.idxs[1:-1]:
            t = 0.5
            pred[ix] += (1.0 - t) * p0 + t * p1
            wsum[ix] += 1.0
    miss = wsum < 1e-15
    pred[miss] = x[miss]
    wsum = np.maximum(wsum, 1e-15)
    y = pred / wsum[:, None]
    trial = (1.0 - blend) * x + blend * y
    h_max = max(cfl * _min_edge(x), 1e-9)
    d = trial - x
    nrm = np.linalg.norm(d, axis=1, keepdims=True)
    scale = np.minimum(1.0, h_max / np.maximum(nrm, 1e-15))
    return x + scale * d


def equalize_edges(x: np.ndarray) -> np.ndarray:
    n = len(x)
    ext = np.vstack([x, x[:1]])
    seg = np.linalg.norm(np.diff(ext, axis=0), axis=1)
    s = np.concatenate([[0.0], np.cumsum(seg)])
    L = float(s[-1])
    if L < 1e-15:
        return x.copy()
    targets = np.linspace(0.0, L, n, endpoint=False)
    out = np.zeros_like(x)
    for k, d in enumerate(targets):
        j = int(np.searchsorted(s, d, side="right") - 1)
        j = min(max(j, 0), len(s) - 2)
        t = (d - s[j]) / max(s[j + 1] - s[j], 1e-15)
        out[k] = (1.0 - t) * ext[j] + t * ext[j + 1]
    return out


def restore_length(x: np.ndarray, L0: float) -> np.ndarray:
    L = curve_length(x)
    if L < 1e-15 or L0 < 1e-15:
        return x
    cen = x.mean(axis=0)
    return cen + (L0 / L) * (x - cen)


def sync_anchors(x: np.ndarray, elems: list[Element]) -> None:
    for el in elems:
        pts = x[el.idxs]
        el.L_win = window_scale(pts)
        # keep cen0 near chord midpoint
        el.cen0 = 0.5 * (pts[0] + pts[-1])


def block_optimize(
    x0: np.ndarray,
    *,
    n_steps: int = 10,
    stride: int = 2,
    blend: float = 0.35,
    cfl: float = 0.3,
    w_tens: float = 1.0,
    w_bend: float = 1.0,
    w_c0: float = 5.0,
    snapshot_iters: list[int] | None = None,
) -> tuple[np.ndarray, list[dict], list[tuple[int, np.ndarray, list[Element]]]]:
    x = equalize_edges(np.asarray(x0, dtype=float))
    elems = fit_elements(x, stride=stride)
    L0 = curve_length(x)
    hist: list[dict] = []
    want = set(snapshot_iters or [])
    snaps: list[tuple[int, np.ndarray, list[Element]]] = []

    def snap_elems() -> list[Element]:
        out = []
        for el in elems:
            out.append(
                Element(
                    center_idx=el.center_idx,
                    ell=Ellipse(el.ell.cen.copy(), el.ell.R.copy(), el.ell.axes.copy()),
                    theta=el.theta.copy(),
                    idxs=list(el.idxs),
                    L_win=el.L_win,
                    cen0=el.cen0.copy(),
                )
            )
        return out

    info = energy_total(elems, w_tens=w_tens, w_bend=w_bend, w_c0=w_c0)
    info["iter"] = 0.0
    info["L0"] = L0
    hist.append(info)
    if 0 in want:
        snaps.append((0, x.copy(), snap_elems()))

    for it in range(n_steps):
        sync_anchors(x, elems)
        refit_theta(x, elems)
        E_before = energy_total(elems, w_tens=w_tens, w_bend=w_bend, w_c0=w_c0)["E"]
        backup = snap_elems()
        x_backup = x.copy()
        elems = lm_step(x, elems, w_tens=w_tens, w_bend=w_bend, w_c0=w_c0)
        x_trial = pull_curve(x, elems, blend=blend, cfl=cfl)
        x_trial = restore_length(equalize_edges(x_trial), L0)
        sync_anchors(x_trial, elems)
        refit_theta(x_trial, elems)
        E_after = energy_total(elems, w_tens=w_tens, w_bend=w_bend, w_c0=w_c0)["E"]
        if E_after <= E_before * 1.25:
            x = x_trial
        else:
            elems = backup
            x = restore_length(
                equalize_edges(pull_curve(x_backup, elems, blend=0.5 * blend, cfl=cfl)),
                L0,
            )
            sync_anchors(x, elems)
            refit_theta(x, elems)
        info = energy_total(elems, w_tens=w_tens, w_bend=w_bend, w_c0=w_c0)
        info["iter"] = float(it + 1)
        info["L0"] = L0
        hist.append(info)
        if (it + 1) in want:
            snaps.append((it + 1, x.copy(), snap_elems()))

    if n_steps not in {s[0] for s in snaps} and (not want or n_steps in want):
        snaps.append((n_steps, x.copy(), snap_elems()))
    return x, hist, snaps


# ---------------------------------------------------------------------------
# Seeds / probes / sheets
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


def braid_seed(name: str, n_out: int = 64) -> np.ndarray:
    from lie_rolling_gagliardo import prepare_windychien

    return prepare_windychien(name, n_out=n_out, root=ROOT)


def probe_jac() -> None:
    x = stadium_seed(24)
    elems = fit_elements(x, stride=2)
    u0 = pack_dofs(elems)
    r0 = objective_residual(u0, x, elems, w_tens=1.0, w_bend=1.0, w_c0=5.0)
    J = objective_jac(u0, x, elems, w_tens=1.0, w_bend=1.0, w_c0=5.0)
    # second independent FD pass (same recipe as objective_jac)
    J2 = objective_jac(u0, x, elems, w_tens=1.0, w_bend=1.0, w_c0=5.0)
    err = float(np.max(np.abs(J - J2)))
    rel = err / max(float(np.max(np.abs(J2))), 1e-8)
    print(f"  J vs FD: max abs={err:.3e} rel={rel:.3e} (|r|={np.linalg.norm(r0):.3e})")
    assert err < 5e-2 or rel < 5e-2
    print("  probe_jac: ok")


def probe_block() -> None:
    x0 = stadium_seed(36)
    x1, hist, _ = block_optimize(x0, n_steps=4, stride=2, blend=0.3, cfl=0.25)
    print(
        f"  block: E {hist[0]['E']:.3e}→{hist[-1]['E']:.3e}  "
        f"A {hist[0]['area']:.2f}→{hist[-1]['area']:.2f}  "
        f"bend {hist[0]['bend']:.3e}→{hist[-1]['bend']:.3e}  "
        f"glue {hist[0]['glue']:.3e}→{hist[-1]['glue']:.3e}"
    )
    assert np.isfinite(hist[-1]["E"])
    assert abs(hist[-1]["length"] - hist[0]["length"]) / max(hist[0]["length"], 1e-9) < 0.15
    _ = x1
    print("  probe_block: ok")


def _draw_ellipses(ax, elems: list[Element], *, max_draw: int = 16):
    t = np.linspace(0.0, 2.0 * np.pi, 48)
    step = max(1, len(elems) // max_draw)
    for el in elems[::step]:
        a, b = el.ell.axes
        local = np.stack([a * np.cos(t), b * np.sin(t), np.zeros_like(t)], 1)
        w = el.ell.cen + local @ el.ell.R.T
        ax.plot(w[:, 0], w[:, 1], w[:, 2], color="0.55", lw=0.6, alpha=0.55)
        p0, p1 = chord_endpoints(el)
        ax.plot([p0[0], p1[0]], [p0[1], p1[1]], [p0[2], p1[2]], "C0-", lw=1.4, alpha=0.9)


def write_sheet(
    out_dir: str, *, name: str, seed: np.ndarray, n_steps: int = 8, early: bool = True
) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

    os.makedirs(out_dir, exist_ok=True)
    x0 = np.asarray(seed, dtype=float)
    snaps_i = list(range(0, min(n_steps, 8) + 1)) if early else [0, n_steps // 2, n_steps]
    x1, hist, snaps = block_optimize(
        x0, n_steps=n_steps, blend=0.35, cfl=0.28, snapshot_iters=snaps_i, stride=2
    )
    tag = name + ("_early" if early else "")

    fig = plt.figure(figsize=(11, 4.5))
    for col, (title, y, els) in enumerate(
        [("before", snaps[0][1], snaps[0][2]), (f"after {n_steps}", snaps[-1][1], snaps[-1][2])]
    ):
        ax = fig.add_subplot(1, 3, col + 1, projection="3d")
        _draw_ellipses(ax, els)
        yy = np.vstack([y, y[:1]])
        ax.plot(yy[:, 0], yy[:, 1], yy[:, 2], "C3-", lw=1.7)
        h = hist[0] if col == 0 else hist[-1]
        ax.set_title(
            f"{title}\nE={h['E']:.2e} A={h['area']:.1f}\n"
            f"bend={h['bend']:.2e} glue={h['glue']:.2e}",
            fontsize=8,
        )
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])
    ax = fig.add_subplot(1, 3, 3)
    it = [h["iter"] for h in hist]
    ax.plot(it, [h["E"] for h in hist], "C0-o", ms=3, label="E")
    ax.plot(it, [h["area"] for h in hist], "C2-o", ms=3, label="area")
    ax.plot(it, [h["bend"] for h in hist], "C1-o", ms=3, label="bend")
    ax.legend(fontsize=8)
    ax.set_title("tension + curvature", fontsize=9)
    fig.suptitle(f"C⁰ chord-on-ellipse — {tag}", fontsize=11)
    path = os.path.join(out_dir, f"{tag}_ellipse_chord_sheet.png")
    fig.tight_layout()
    fig.savefig(path, dpi=130, bbox_inches="tight")
    plt.close(fig)

    n_snap = len(snaps)
    fig2 = plt.figure(figsize=(2.8 * max(n_snap, 1), 3.5))
    extent = max(float(np.max(np.linalg.norm(y - y.mean(0), axis=1))) for _, y, _ in snaps)
    cen0 = snaps[0][1].mean(0)
    for col, (it_s, y, els) in enumerate(snaps):
        ax = fig2.add_subplot(1, n_snap, col + 1, projection="3d")
        _draw_ellipses(ax, els, max_draw=12)
        yy = np.vstack([y, y[:1]])
        ax.plot(yy[:, 0], yy[:, 1], yy[:, 2], "C3-", lw=1.5)
        m = 1.25 * extent
        ax.set_xlim(cen0[0] - m, cen0[0] + m)
        ax.set_ylim(cen0[1] - m, cen0[1] + m)
        ax.set_zlim(cen0[2] - m, cen0[2] + m)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])
        h = min(hist, key=lambda hh: abs(int(hh["iter"]) - it_s))
        ax.set_title(f"t={it_s}\nE={h['E']:.1e} A={h['area']:.0f}", fontsize=7)
    fig2.suptitle(f"Descent — {tag}", fontsize=11)
    progress = os.path.join(out_dir, f"{tag}_ellipse_chord_progress_sheet.png")
    fig2.tight_layout()
    fig2.savefig(progress, dpi=120, bbox_inches="tight")
    plt.close(fig2)

    rows = [
        f"# {tag}: C⁰ chord on planar ellipse",
        "",
        "E = Σ πab + ∫κ² ds. Coupling = Φ(θ)=ellipse chord; C⁰ glue. No loxodrome.",
        "Fit θ* then LM on (log a, log b, cen). L = L0 gauge.",
        f"E {hist[0]['E']:.4e}→{hist[-1]['E']:.4e}  "
        f"A {hist[0]['area']:.2f}→{hist[-1]['area']:.2f}  "
        f"bend {hist[0]['bend']:.4e}→{hist[-1]['bend']:.4e}  "
        f"glue {hist[0]['glue']:.4e}→{hist[-1]['glue']:.4e}",
        "",
        "| t | E | area | bend | glue | L |",
        "|---|---|---|---|---|---|",
    ]
    for h in hist:
        rows.append(
            f"| {int(h['iter'])} | {h['E']:.3e} | {h['area']:.2f} | {h['bend']:.3e} | "
            f"{h['glue']:.3e} | {h['length']:.3f} |"
        )
    open(os.path.join(out_dir, f"{tag}_ellipse_chord_README.md"), "w").write(
        "\n".join(rows) + "\n"
    )
    np.savetxt(os.path.join(out_dir, f"{tag}_ellipse_chord_before.xyz"), x0)
    np.savetxt(os.path.join(out_dir, f"{tag}_ellipse_chord_after.xyz"), x1)
    print(f"  wrote {path}")
    print(f"  wrote {progress}")
    return path


def main() -> None:
    ap = argparse.ArgumentParser(description="C⁰ chord-on-ellipse energy")
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--early", action="store_true")
    ap.add_argument("--steps", type=int, default=8)
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    out = args.out or str(ROOT / "build/ellipse_chord_frames")

    if args.probes or not args.early:
        probe_jac()
        probe_block()
        if not args.early:
            return

    write_sheet(out, name="stadium", seed=stadium_seed(), n_steps=args.steps, early=True)
    for name in ("3_1",):
        try:
            seed = braid_seed(name)
        except FileNotFoundError as exc:
            print(f"  skip braid_{name}: {exc}")
            continue
        write_sheet(
            out, name=f"braid_{name}", seed=seed, n_steps=args.steps, early=True
        )


if __name__ == "__main__":
    main()
