#!/usr/bin/env python3
"""Clean knot relaxation: argmin(SurfaceTension + arc_curvature).

  E = Area(∂∪ E_i) + ∫ κ² ds

Coupling (not an energy): γ sits on M through loxodrome/ellipsoid elements
Φ_E(θ) with C¹ glue across adjacent charts. Element axes are the thickness.
Arc-length is a gauge (hold L = L0), volume a constraint on tension (Vol = V0).

Descent: θ* by window LS (+ C¹ warm glue); LM on packed (log-axes, cen) of the
patch network for tension + bend of the Φ-assembled curve; CFL pull of x onto
the charts; restore V0 and L0. No PCA-reset of the network each step.

Run:
  python3 scripts/sympy/ellipsoid_bishop_tension.py --probes
  python3 scripts/sympy/ellipsoid_bishop_tension.py --early --out build/bishop_tension_frames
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

from ellipsoid_loxodrome_jacobian import phi_lox_jac  # noqa: E402
from lie_rolling_willmore import helix_stadium  # noqa: E402
from lie_rolling_connection import center_and_scale  # noqa: E402


# ---------------------------------------------------------------------------
# Ellipsoid + loxodrome chart
# ---------------------------------------------------------------------------


@dataclass
class EllipsoidPatch:
    cen: np.ndarray
    R: np.ndarray
    axes: np.ndarray


@dataclass
class LoxChart:
    chart: str  # 'beta' | 'lam'
    z: np.ndarray  # (4,) p0, rate, m, q0


@dataclass
class Element:
    center_idx: int
    patch: EllipsoidPatch
    chart: LoxChart
    idxs: list[int]
    pred: np.ndarray
    rms: float
    L_win: float = 1.0
    cen0: np.ndarray | None = None  # window mean — keep patch on the data


def ellipsoid_area(axes: np.ndarray) -> float:
    a, b, c = [float(max(v, 1e-9)) for v in axes]
    p = 1.6075
    return float(
        4.0
        * np.pi
        * (((a * b) ** p + (b * c) ** p + (c * a) ** p) / 3.0) ** (1.0 / p)
    )


def ellipsoid_volume(axes: np.ndarray) -> float:
    a, b, c = [float(max(v, 1e-9)) for v in axes]
    return float(4.0 / 3.0 * np.pi * a * b * c)


def window_scale(pts: np.ndarray) -> float:
    """Characteristic length of a 1D support window (chord / polyline span)."""
    if len(pts) < 2:
        return 1.0
    chord = float(np.linalg.norm(pts[-1] - pts[0]))
    seg = float(np.sum(np.linalg.norm(np.diff(pts, axis=0), axis=1)))
    return max(0.5 * (chord + seg), 1e-3)


def condition_axes(
    axes: np.ndarray,
    *,
    L: float,
    t_min: float = 0.22,
    A_max: float = 0.85,
    aspect_max: float = 2.5,
) -> np.ndarray:
    """Keep elements mild: min thickness, max major, aspect cap (fractions of L)."""
    a = np.maximum(np.asarray(axes, dtype=float).copy(), 1e-9)
    amin = t_min * L
    amax = A_max * L
    a = np.clip(a, amin, amax)
    for _ in range(4):
        lo, hi = float(np.min(a)), float(np.max(a))
        if hi <= aspect_max * lo + 1e-15:
            break
        g = float(np.exp(np.mean(np.log(a))))
        a = g * np.exp(np.clip(np.log(a / g), -np.log(aspect_max), np.log(aspect_max)))
        a = np.clip(a, amin, amax)
    return a


def _discrete_frenet(pts: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """TNB at mid-window. N toward concavity when curvature is visible."""
    n = len(pts)
    mid = n // 2
    if mid == 0 or mid == n - 1:
        t = pts[-1] - pts[0]
    else:
        t = pts[min(mid + 1, n - 1)] - pts[max(mid - 1, 0)]
    tn = float(np.linalg.norm(t))
    t = t / tn if tn > 1e-15 else np.array([1.0, 0.0, 0.0])
    if 0 < mid < n - 1:
        e0 = pts[mid] - pts[mid - 1]
        e1 = pts[mid + 1] - pts[mid]
        nrm0 = float(np.linalg.norm(e0))
        nrm1 = float(np.linalg.norm(e1))
        u0 = e0 / nrm0 if nrm0 > 1e-15 else t
        u1 = e1 / nrm1 if nrm1 > 1e-15 else t
        dn = u1 - u0
        nn = float(np.linalg.norm(dn))
        if nn > 1e-8:
            nvec = dn / nn
        else:
            ref = np.array([0.0, 0.0, 1.0]) if abs(t[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
            nvec = np.cross(t, ref)
            nvec = nvec / max(float(np.linalg.norm(nvec)), 1e-15)
    else:
        ref = np.array([0.0, 0.0, 1.0]) if abs(t[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        nvec = np.cross(t, ref)
        nvec = nvec / max(float(np.linalg.norm(nvec)), 1e-15)
    nvec = nvec - np.dot(nvec, t) * t
    nvec = nvec / max(float(np.linalg.norm(nvec)), 1e-15)
    b = np.cross(t, nvec)
    b = b / max(float(np.linalg.norm(b)), 1e-15)
    nvec = np.cross(b, t)
    return t, nvec, b


def seed_patch(
    pts: np.ndarray, *, R_warm: np.ndarray | None = None
) -> EllipsoidPatch:
    """Frenet ellipsoid with the mid-window point on the surface.

    Center = p_mid − a_N N (one normal-axis offset) so the patch hugs γ —
    not the sample mean (pulls to the helix axis) and not a far curvature
    center (big detached ball). Axes from TNB extents, mild aspect cap;
    uniform scale so median q ≈ 1. R_warm: Procrustes blend.
    """
    L = window_scale(pts)
    mid = len(pts) // 2
    p_mid = pts[mid]
    t, nvec, b = _discrete_frenet(pts)
    R = np.column_stack([t, nvec, b])
    if np.linalg.det(R) < 0:
        R[:, -1] *= -1.0
    if R_warm is not None:
        S = R_warm + R
        U2, _, Vt2 = np.linalg.svd(S)
        Rb = U2 @ Vt2
        if np.linalg.det(Rb) < 0:
            U2[:, -1] *= -1.0
            Rb = U2 @ Vt2
        Q = R_warm.T @ Rb
        ang = float(np.arccos(np.clip(0.5 * (np.trace(Q) - 1.0), -1.0, 1.0)))
        if ang < 0.75 * np.pi:
            R = Rb
            nvec = R[:, 1]
    # extents about p_mid in TNB (before offset)
    Xb0 = (pts - p_mid) @ R
    rms = np.sqrt(np.mean(Xb0 * Xb0, axis=0))
    axes = np.array(
        [
            max(0.55 * L, 1.25 * float(rms[0])),
            max(0.28 * L, 1.25 * float(rms[1])),
            max(0.28 * L, 1.25 * float(rms[2])),
        ]
    )
    axes = condition_axes(axes, L=L)
    # mid-point on the surface along −N: cen = p_mid − a_N N
    cen = p_mid - axes[1] * nvec
    Xb = (pts - cen) @ R
    q = np.sum((Xb / axes) ** 2, axis=1)
    med = float(np.median(q))
    if med > 1e-12:
        s = float(np.sqrt(med))
        axes = condition_axes(axes * s, L=L)
        # keep mid on surface after scale: offset = new a_N
        cen = p_mid - axes[1] * nvec
    return EllipsoidPatch(cen=cen, R=R, axes=axes)


def normals_body(pts: np.ndarray, E: EllipsoidPatch) -> np.ndarray:
    xb = (pts - E.cen) @ E.R
    A, B, C = E.axes
    nb = np.stack(
        [xb[:, 0] / (A * A), xb[:, 1] / (B * B), xb[:, 2] / (C * C)], axis=1
    )
    nrm = np.linalg.norm(nb, axis=1, keepdims=True)
    return nb / np.maximum(nrm, 1e-15)


def _gd(mu: float) -> float:
    return float(np.arcsin(np.tanh(np.clip(mu, -20.0, 20.0))))


def _inv_gd(beta: float) -> float:
    return float(np.arctanh(np.clip(np.sin(beta), -1.0 + 1e-12, 1.0 - 1e-12)))


def fit_lox_on_patch(
    pts: np.ndarray,
    E: EllipsoidPatch,
    *,
    z_warm: np.ndarray | None = None,
    max_nfev: int = 30,
) -> tuple[LoxChart, np.ndarray, float]:
    nb = normals_body(pts, E)
    n = len(pts)
    betas = np.arcsin(np.clip(nb[:, 2], -1.0, 1.0))
    lams = np.unwrap(np.arctan2(nb[:, 1], nb[:, 0]))
    chart = (
        "lam"
        if abs(float(lams[-1] - lams[0])) > 0.75 * np.pi
        else ("lam" if float(np.median(np.abs(nb[:, 2]))) > 0.65 else "beta")
    )
    b0, b1 = float(betas[0]), float(betas[-1])
    l0, l1 = float(lams[0]), float(lams[-1])
    s = np.linspace(0.0, 1.0, n)
    u_log = np.log(np.maximum(E.axes, 1e-6))
    if z_warm is not None:
        z0 = np.asarray(z_warm, dtype=float).reshape(4).copy()
    elif chart == "beta":
        rate0 = b1 - b0
        mu0, mu1 = _inv_gd(b0), _inv_gd(b1)
        m0 = (l1 - l0) / max(mu1 - mu0, 1e-6) if abs(mu1 - mu0) > 1e-6 else 0.0
        z0 = np.array([b0, rate0 if abs(rate0) > 1e-6 else 0.2, m0, l0])
    else:
        rate0 = l1 - l0
        mu0 = _inv_gd(b0)
        m0 = (_inv_gd(b1) - mu0) / max(abs(rate0), 1e-6) if abs(rate0) > 1e-6 else 0.0
        z0 = np.array([l0, rate0 if abs(rate0) > 1e-6 else 0.2, m0, mu0])

    def residual(z):
        r = np.empty(3 * n)
        for i in range(n):
            pb, _ = phi_lox_jac(chart, z, float(s[i]), u_log)
            r[3 * i : 3 * i + 3] = (E.cen + E.R @ pb) - pts[i]
        return r

    def jac(z):
        J = np.zeros((3 * n, 4))
        for i in range(n):
            _pb, Jb = phi_lox_jac(chart, z, float(s[i]), u_log)
            J[3 * i : 3 * i + 3, :] = E.R @ Jb
        return J

    sol = least_squares(residual, z0, jac=jac, method="lm", max_nfev=max_nfev)
    pred = np.zeros_like(pts)
    for i in range(n):
        pb, _ = phi_lox_jac(chart, sol.x, float(s[i]), u_log)
        pred[i] = E.cen + E.R @ pb
    rms = float(np.sqrt(np.mean(np.sum((pred - pts) ** 2, axis=1))))
    return LoxChart(chart=chart, z=sol.x.copy()), pred, rms


def fit_elements(x: np.ndarray, *, N: int = 4, stride: int = 2) -> list[Element]:
    n = len(x)
    elems: list[Element] = []
    z_warm = None
    chart_warm: str | None = None
    R_warm: np.ndarray | None = None
    for c in range(0, n, max(stride, 1)):
        idxs = [(c + k) % n for k in range(-N, N + 1)]
        pts = x[idxs]
        L = window_scale(pts)
        E = seed_patch(pts, R_warm=R_warm)
        chart, pred, rms = fit_lox_on_patch(pts, E, z_warm=z_warm)
        if z_warm is not None and chart_warm == chart.chart:
            for j in (0, 3):
                while chart.z[j] - z_warm[j] > np.pi:
                    chart.z[j] -= 2.0 * np.pi
                while z_warm[j] - chart.z[j] > np.pi:
                    chart.z[j] += 2.0 * np.pi
        z_warm = chart.z.copy()
        chart_warm = chart.chart
        R_warm = E.R.copy()
        elems.append(
            Element(
                center_idx=c,
                patch=E,
                chart=chart,
                idxs=idxs,
                pred=pred,
                rms=rms,
                L_win=L,
                cen0=E.cen.copy(),
            )
        )
    return elems


def sync_centers_to_curve(x: np.ndarray, elems: list[Element]) -> None:
    """Re-anchor each patch so the live mid-window point sits on the surface."""
    for el in elems:
        pts = x[el.idxs]
        mid = len(pts) // 2
        p_mid = pts[mid]
        nvec = el.patch.R[:, 1]
        a_n = float(el.patch.axes[1])
        cen = p_mid - a_n * nvec
        el.cen0 = cen.copy()
        el.patch.cen = cen.copy()


def refit_theta(x: np.ndarray, elems: list[Element]) -> None:
    """Coupling step: θ* on fixed E_i, C¹-warm across the atlas."""
    z_warm = None
    chart_warm: str | None = None
    for el in elems:
        chart, pred, rms = fit_lox_on_patch(
            x[el.idxs], el.patch, z_warm=z_warm, max_nfev=24
        )
        if z_warm is not None and chart_warm == chart.chart:
            for j in (0, 3):
                while chart.z[j] - z_warm[j] > np.pi:
                    chart.z[j] -= 2.0 * np.pi
                while z_warm[j] - chart.z[j] > np.pi:
                    chart.z[j] += 2.0 * np.pi
        el.chart, el.pred, el.rms = chart, pred, rms
        z_warm = chart.z.copy()
        chart_warm = chart.chart


def c1_glue_energy(elems: list[Element]) -> float:
    """Soft C¹: adjacent chart endpoint tangents match (coupling continuity)."""
    if len(elems) < 2:
        return 0.0
    e = 0.0
    for i in range(len(elems)):
        a, b = elems[i], elems[(i + 1) % len(elems)]
        if len(a.pred) < 2 or len(b.pred) < 2:
            continue
        ta = a.pred[-1] - a.pred[-2]
        tb = b.pred[1] - b.pred[0]
        na = np.linalg.norm(ta)
        nb = np.linalg.norm(tb)
        if na < 1e-15 or nb < 1e-15:
            continue
        e += 0.5 * float(np.sum((ta / na - tb / nb) ** 2))
    return e


# ---------------------------------------------------------------------------
# Objective: SurfaceTension + arc_curvature
# ---------------------------------------------------------------------------


def _surface_sample_dirs(n_lat: int = 3, n_lon: int = 6) -> np.ndarray:
    dirs = []
    for i in range(n_lat):
        beta = np.pi * (i + 0.5) / n_lat - 0.5 * np.pi
        cb, sb = np.cos(beta), np.sin(beta)
        for j in range(n_lon):
            lam = 2.0 * np.pi * j / n_lon
            dirs.append([cb * np.cos(lam), cb * np.sin(lam), sb])
    return np.asarray(dirs, dtype=float)


_SURF_DIRS = _surface_sample_dirs()


def soft_free_surface_area(
    elems: list[Element], *, ring: int = 3, sharp: float = 8.0
) -> float:
    """Surface tension ≈ Area(∂∪ E_i): patch area × soft exposed fraction."""
    m = len(elems)
    if m == 0:
        return 0.0
    dirs = _SURF_DIRS
    total = 0.0
    for i, el in enumerate(elems):
        E = el.patch
        Ai = ellipsoid_area(E.axes)
        pts = E.cen + (dirs * E.axes) @ E.R.T
        exposed = np.ones(len(dirs))
        for k in range(1, ring + 1):
            for j in ((i - k) % m, (i + k) % m):
                Ej = elems[j].patch
                ax = np.maximum(Ej.axes, 1e-9)
                xb = (pts - Ej.cen) @ Ej.R
                q = np.sum((xb / ax) ** 2, axis=1)
                inside = 1.0 / (
                    1.0 + np.exp(np.clip(sharp * (q - 1.0), -40.0, 40.0))
                )
                exposed *= 1.0 - inside
        total += Ai * float(np.mean(exposed))
    return total


def curve_length(x: np.ndarray) -> float:
    return float(np.sum(np.linalg.norm(np.roll(x, -1, axis=0) - x, axis=1)))


def arc_curvature_energy(x: np.ndarray) -> float:
    """Discrete ∫ κ² ds via turning: Σ (1 − t_i·t_{i−1}) / ℓ̄  (L-gauge elsewhere)."""
    e = np.roll(x, -1, axis=0) - x
    L = np.linalg.norm(e, axis=1)
    t = e / np.maximum(L[:, None], 1e-15)
    c = np.sum(t * np.roll(t, 1, axis=0), axis=1)
    ell = float(np.mean(L))
    return float(np.sum(np.maximum(1.0 - c, 0.0)) / max(ell, 1e-15))


def assemble_phi_curve(x_shape: np.ndarray, elems: list[Element], *, N: int) -> np.ndarray:
    n = len(x_shape)
    pred = np.zeros((n, 3))
    wsum = np.zeros(n)
    for el in elems:
        for j, k in enumerate(range(-N, N + 1)):
            if j >= len(el.pred):
                break
            ix = el.idxs[j]
            w = max(0.0, 1.0 - abs(k) / max(N, 1))
            pred[ix] += w * el.pred[j]
            wsum[ix] += w
    miss = wsum < 1e-15
    pred[miss] = x_shape[miss]
    wsum = np.maximum(wsum, 1e-15)
    return pred / wsum[:, None]


def energy_total(
    x: np.ndarray,
    elems: list[Element],
    *,
    w_tens: float = 1.0,
    w_bend: float = 1.0,
    w_c1: float = 0.25,
) -> dict[str, float]:
    """E = w_tens Area(∂∪) + w_bend ∫κ² ds  (+ soft C¹ glue on the atlas)."""
    area = soft_free_surface_area(elems)
    bend = arc_curvature_energy(x)
    glue = c1_glue_energy(elems)
    vol = sum(ellipsoid_volume(el.patch.axes) for el in elems)
    return {
        "E": w_tens * area + w_bend * bend + w_c1 * glue,
        "area": area,
        "bend": bend,
        "glue": glue,
        "volume": vol,
        "length": curve_length(x),
        "rms_med": float(np.median([el.rms for el in elems])) if elems else float("nan"),
    }


# ---------------------------------------------------------------------------
# Gauges / constraints
# ---------------------------------------------------------------------------


def restore_volume(elems: list[Element], V0: float) -> None:
    V = sum(ellipsoid_volume(el.patch.axes) for el in elems)
    if V < 1e-15 or V0 < 1e-15:
        return
    fac = (V0 / V) ** (1.0 / 3.0)
    for el in elems:
        el.patch.axes = condition_axes(el.patch.axes * fac, L=el.L_win)


def restore_length(x: np.ndarray, L0: float) -> np.ndarray:
    """Arc-length gauge: uniform scale about centroid so Length = L0."""
    L = curve_length(x)
    if L < 1e-15 or L0 < 1e-15:
        return x
    cen = x.mean(axis=0)
    return cen + (L0 / L) * (x - cen)


def equalize_edges(x: np.ndarray) -> np.ndarray:
    """Re-sample to uniform arc-length parameter (closed)."""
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


# ---------------------------------------------------------------------------
# LM on patch DoFs: tension + bend through Φ
# ---------------------------------------------------------------------------

_DOF = 6  # log A,B,C + cen


def pack_dofs(elems: list[Element]) -> np.ndarray:
    blocks = []
    for el in elems:
        blocks.append(np.log(np.maximum(el.patch.axes, 1e-6)))
        blocks.append(el.patch.cen.copy())
    return np.concatenate(blocks)


def unpack_dofs(elems: list[Element], u: np.ndarray) -> None:
    U = u.reshape(len(elems), _DOF)
    for i, el in enumerate(elems):
        el.patch.axes = condition_axes(np.exp(U[i, :3]), L=el.L_win)
        cen = U[i, 3:6].copy()
        # keep center near the window mean so patches stay on the curve
        if el.cen0 is not None:
            d = cen - el.cen0
            lim = 0.35 * el.L_win
            nrm = float(np.linalg.norm(d))
            if nrm > lim:
                cen = el.cen0 + (lim / nrm) * d
        el.patch.cen = cen


def _refit_preds(elems: list[Element]) -> None:
    for el in elems:
        u_log = np.log(np.maximum(el.patch.axes, 1e-6))
        n = len(el.idxs)
        s = np.linspace(0.0, 1.0, n)
        pred = np.zeros((n, 3))
        for i in range(n):
            pb, _ = phi_lox_jac(el.chart.chart, el.chart.z, float(s[i]), u_log)
            pred[i] = el.patch.cen + el.patch.R @ pb
        el.pred = pred


def objective_residual(
    u: np.ndarray,
    x: np.ndarray,
    elems: list[Element],
    *,
    N: int,
    V0: float,
    w_tens: float,
    w_bend: float,
    w_c1: float,
    w_vol: float,
) -> np.ndarray:
    """Stacked residual: ½‖r‖² ≈ w_tens A + w_bend bend(Φ) + w_c1 glue + vol pin."""
    unpack_dofs(elems, u)
    _refit_preds(elems)
    y = assemble_phi_curve(x, elems, N=N)
    A = soft_free_surface_area(elems)
    bend = arc_curvature_energy(y)
    glue = c1_glue_energy(elems)
    vol = sum(ellipsoid_volume(el.patch.axes) for el in elems)
    r_A = np.sqrt(max(w_tens, 0.0)) * np.sqrt(2.0 * max(A, 1e-15))
    r_B = np.sqrt(max(w_bend, 0.0)) * np.sqrt(2.0 * max(bend, 1e-15))
    r_G = np.sqrt(max(w_c1, 0.0)) * np.sqrt(2.0 * max(glue, 1e-15))
    r_V = np.sqrt(max(w_vol, 0.0)) * (vol - V0) / max(V0, 1e-9)
    return np.array([r_A, r_B, r_G, r_V])


def objective_jac(
    u: np.ndarray,
    x: np.ndarray,
    elems: list[Element],
    *,
    N: int,
    V0: float,
    w_tens: float,
    w_bend: float,
    w_c1: float,
    w_vol: float,
) -> np.ndarray:
    """Central FD Jacobian of the 4-row objective residual (couples all patches)."""
    nd = len(u)
    J = np.zeros((4, nd))
    h = 1e-5
    for k in range(nd):
        up, um = u.copy(), u.copy()
        up[k] += h
        um[k] -= h
        rp = objective_residual(
            up, x, elems, N=N, V0=V0, w_tens=w_tens, w_bend=w_bend, w_c1=w_c1, w_vol=w_vol
        )
        rm = objective_residual(
            um, x, elems, N=N, V0=V0, w_tens=w_tens, w_bend=w_bend, w_c1=w_c1, w_vol=w_vol
        )
        J[:, k] = (rp - rm) / (2 * h)
    unpack_dofs(elems, u)
    _refit_preds(elems)
    return J


def lm_step_patches(
    x: np.ndarray,
    elems: list[Element],
    *,
    N: int,
    V0: float,
    w_tens: float = 1.0,
    w_bend: float = 1.0,
    w_c1: float = 0.25,
    w_vol: float = 64.0,
    max_nfev: int = 10,
) -> list[Element]:
    u0 = pack_dofs(elems)
    lo = np.empty_like(u0)
    hi = np.empty_like(u0)
    for i, el in enumerate(elems):
        sl = slice(_DOF * i, _DOF * (i + 1))
        lo[sl][:3] = np.log(0.22 * el.L_win)
        hi[sl][:3] = np.log(0.85 * el.L_win)
        # center stays near window mean
        rad = 0.35 * el.L_win
        c0 = el.cen0 if el.cen0 is not None else el.patch.cen
        lo[sl][3:] = c0 - rad
        hi[sl][3:] = c0 + rad

    def resid(u):
        return objective_residual(
            u, x, elems, N=N, V0=V0, w_tens=w_tens, w_bend=w_bend, w_c1=w_c1, w_vol=w_vol
        )

    def jac(u):
        return objective_jac(
            u, x, elems, N=N, V0=V0, w_tens=w_tens, w_bend=w_bend, w_c1=w_c1, w_vol=w_vol
        )

    sol = least_squares(
        resid, u0, jac=jac, method="trf", bounds=(lo, hi), max_nfev=max_nfev
    )
    unpack_dofs(elems, sol.x)
    restore_volume(elems, V0)
    refit_theta(x, elems)
    return elems


def _min_edge(x: np.ndarray) -> float:
    return float(np.min(np.linalg.norm(np.roll(x, -1, axis=0) - x, axis=1)))


def clamp_displacements(x_from: np.ndarray, x_to: np.ndarray, h_max: float) -> np.ndarray:
    d = x_to - x_from
    nrm = np.linalg.norm(d, axis=1, keepdims=True)
    scale = np.minimum(1.0, h_max / np.maximum(nrm, 1e-15))
    return x_from + scale * d


def pull_curve(
    x: np.ndarray, elems: list[Element], *, N: int, blend: float, cfl: float
) -> np.ndarray:
    h_max = max(cfl * _min_edge(x), 1e-9)
    y = assemble_phi_curve(x, elems, N=N)
    trial = (1.0 - blend) * x + blend * y
    return clamp_displacements(x, trial, h_max)


def block_optimize(
    x0: np.ndarray,
    *,
    n_steps: int = 12,
    N: int = 4,
    stride: int = 3,
    blend: float = 0.25,
    cfl: float = 0.3,
    w_tens: float = 1.0,
    w_bend: float = 1.0,
    w_c1: float = 0.25,
    w_vol: float = 64.0,
    snapshot_iters: list[int] | None = None,
) -> tuple[np.ndarray, list[dict], list[tuple[int, np.ndarray, list[Element]]]]:
    x = equalize_edges(np.asarray(x0, dtype=float))
    elems = fit_elements(x, N=N, stride=stride)
    V0 = sum(ellipsoid_volume(el.patch.axes) for el in elems)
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
                    patch=EllipsoidPatch(
                        el.patch.cen.copy(), el.patch.R.copy(), el.patch.axes.copy()
                    ),
                    chart=LoxChart(el.chart.chart, el.chart.z.copy()),
                    idxs=list(el.idxs),
                    pred=el.pred.copy(),
                    rms=el.rms,
                    L_win=el.L_win,
                    cen0=None if el.cen0 is None else el.cen0.copy(),
                )
            )
        return out

    info = energy_total(x, elems, w_tens=w_tens, w_bend=w_bend, w_c1=w_c1)
    info["iter"] = 0.0
    info["V0"] = V0
    info["L0"] = L0
    hist.append(info)
    if 0 in want:
        snaps.append((0, x.copy(), snap_elems()))

    for it in range(n_steps):
        sync_centers_to_curve(x, elems)
        refit_theta(x, elems)
        restore_volume(elems, V0)
        E_before = energy_total(x, elems, w_tens=w_tens, w_bend=w_bend, w_c1=w_c1)["E"]
        backup = snap_elems()
        x_backup = x.copy()
        elems = lm_step_patches(
            x,
            elems,
            N=N,
            V0=V0,
            w_tens=w_tens,
            w_bend=w_bend,
            w_c1=w_c1,
            w_vol=w_vol,
        )
        x_trial = pull_curve(x, elems, N=N, blend=blend, cfl=cfl)
        x_trial = restore_length(equalize_edges(x_trial), L0)
        sync_centers_to_curve(x_trial, elems)
        restore_volume(elems, V0)
        refit_theta(x_trial, elems)
        E_after = energy_total(
            x_trial, elems, w_tens=w_tens, w_bend=w_bend, w_c1=w_c1
        )["E"]
        if E_after <= E_before * 1.2:
            x = x_trial
        else:
            elems = backup
            x = restore_length(
                equalize_edges(pull_curve(x_backup, elems, N=N, blend=0.5 * blend, cfl=cfl)),
                L0,
            )
            sync_centers_to_curve(x, elems)
            refit_theta(x, elems)
        restore_volume(elems, V0)
        info = energy_total(x, elems, w_tens=w_tens, w_bend=w_bend, w_c1=w_c1)
        info["iter"] = float(it + 1)
        info["V0"] = V0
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
    elems = fit_elements(x, N=3, stride=4)
    V0 = sum(ellipsoid_volume(el.patch.axes) for el in elems)
    u0 = pack_dofs(elems)
    r0 = objective_residual(
        u0, x, elems, N=3, V0=V0, w_tens=1.0, w_bend=1.0, w_c1=0.25, w_vol=8.0
    )
    J = objective_jac(
        u0, x, elems, N=3, V0=V0, w_tens=1.0, w_bend=1.0, w_c1=0.25, w_vol=8.0
    )
    h = 1e-5
    Jfd = np.zeros_like(J)
    for k in range(len(u0)):
        up, um = u0.copy(), u0.copy()
        up[k] += h
        um[k] -= h
        rp = objective_residual(
            up, x, elems, N=3, V0=V0, w_tens=1.0, w_bend=1.0, w_c1=0.25, w_vol=8.0
        )
        rm = objective_residual(
            um, x, elems, N=3, V0=V0, w_tens=1.0, w_bend=1.0, w_c1=0.25, w_vol=8.0
        )
        Jfd[:, k] = (rp - rm) / (2 * h)
    unpack_dofs(elems, u0)
    err = float(np.max(np.abs(J - Jfd)))
    rel = err / max(float(np.max(np.abs(Jfd))), 1e-8)
    print(f"  joint J vs FD: max abs={err:.3e} rel={rel:.3e} (|r|={np.linalg.norm(r0):.3e})")
    assert err < 5e-2 or rel < 5e-2
    print("  probe_jac: ok")


def probe_block() -> None:
    x0 = stadium_seed(36)
    x1, hist, _ = block_optimize(
        x0, n_steps=4, N=3, stride=4, blend=0.2, cfl=0.25, w_tens=1.0, w_bend=1.0
    )
    print(
        f"  block: E {hist[0]['E']:.3e}→{hist[-1]['E']:.3e}  "
        f"A {hist[0]['area']:.2f}→{hist[-1]['area']:.2f}  "
        f"bend {hist[0]['bend']:.3e}→{hist[-1]['bend']:.3e}  "
        f"L {hist[0]['length']:.3f}→{hist[-1]['length']:.3f}  "
        f"V {hist[0]['volume']:.3f}→{hist[-1]['volume']:.3f}"
    )
    assert abs(hist[-1]["volume"] - hist[0]["V0"]) / max(hist[0]["V0"], 1e-9) < 0.08
    assert abs(hist[-1]["length"] - hist[0]["L0"]) / max(hist[0]["L0"], 1e-9) < 0.08
    assert np.isfinite(hist[-1]["E"])
    _ = x1
    print("  probe_block: ok")


def _draw_patches(ax, elems: list[Element], *, max_draw: int = 12):
    t = np.linspace(0.0, 2.0 * np.pi, 24)
    step = max(1, len(elems) // max_draw)
    for el in elems[::step]:
        A, B, C = el.patch.axes
        E = el.patch
        loops = [
            np.stack([A * np.cos(t), B * np.sin(t), np.zeros_like(t)], 1),
            np.stack([A * np.cos(t), np.zeros_like(t), C * np.sin(t)], 1),
            np.stack([np.zeros_like(t), B * np.cos(t), C * np.sin(t)], 1),
        ]
        for pb in loops:
            w = E.cen + pb @ E.R.T
            ax.plot(w[:, 0], w[:, 1], w[:, 2], color="0.55", lw=0.45, alpha=0.5)
        pr = np.vstack([el.pred, el.pred[:1]])
        ax.plot(pr[:, 0], pr[:, 1], pr[:, 2], "C0-", lw=1.0, alpha=0.8)


def write_sheet(
    out_dir: str, *, name: str, seed: np.ndarray, n_steps: int = 10, early: bool = True
) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

    os.makedirs(out_dir, exist_ok=True)
    x0 = np.asarray(seed, dtype=float)
    if early:
        snaps_i = list(range(0, min(n_steps, 8) + 1))
        if n_steps > 8:
            snaps_i.append(n_steps)
        blend, cfl = 0.2, 0.25
    else:
        snaps_i = [0, max(1, n_steps // 4), n_steps // 2, n_steps]
        blend, cfl = 0.3, 0.35
    x1, hist, snaps = block_optimize(
        x0,
        n_steps=n_steps,
        blend=blend,
        cfl=cfl,
        snapshot_iters=snaps_i,
        stride=3,
    )
    tag = name + ("_early" if early else "")

    fig = plt.figure(figsize=(11, 4.5))
    for col, (title, y, els) in enumerate(
        [
            ("before", snaps[0][1], snaps[0][2]),
            (f"after {n_steps}", snaps[-1][1], snaps[-1][2]),
        ]
    ):
        ax = fig.add_subplot(1, 3, col + 1, projection="3d")
        _draw_patches(ax, els)
        yy = np.vstack([y, y[:1]])
        ax.plot(yy[:, 0], yy[:, 1], yy[:, 2], "C3-", lw=1.7)
        h = hist[0] if col == 0 else hist[-1]
        ax.set_title(
            f"{title}\nE={h['E']:.2e} A={h['area']:.1f}\n"
            f"bend={h['bend']:.2e} L={h['length']:.2f}",
            fontsize=8,
        )
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])
    ax = fig.add_subplot(1, 3, 3)
    it = [h["iter"] for h in hist]
    ax.plot(it, [h["E"] for h in hist], "C0-o", ms=3, label="E")
    ax.plot(it, [h["area"] for h in hist], "C2-o", ms=3, label="A_free")
    ax.plot(it, [h["bend"] for h in hist], "C1-o", ms=3, label="bend")
    ax.legend(fontsize=8)
    ax.set_title("tension + curvature", fontsize=9)
    fig.suptitle(f"Area(M) + ∫κ² ds — {tag}", fontsize=11)
    path = os.path.join(out_dir, f"{tag}_bishop_tension_sheet.png")
    fig.tight_layout()
    fig.savefig(path, dpi=130, bbox_inches="tight")
    plt.close(fig)

    n_snap = len(snaps)
    fig2 = plt.figure(figsize=(2.8 * max(n_snap, 1), 3.5))
    extent = max(
        float(np.max(np.linalg.norm(y - y.mean(0), axis=1))) for _, y, _ in snaps
    )
    cen0 = snaps[0][1].mean(0)
    for col, (it_s, y, els) in enumerate(snaps):
        ax = fig2.add_subplot(1, n_snap, col + 1, projection="3d")
        _draw_patches(ax, els, max_draw=8)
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
    progress = os.path.join(out_dir, f"{tag}_bishop_tension_progress_sheet.png")
    fig2.tight_layout()
    fig2.savefig(progress, dpi=120, bbox_inches="tight")
    plt.close(fig2)

    rows = [
        f"# {tag}: Area(M) + ∫κ² ds via lox/ellipsoid coupling",
        "",
        "E = Area(∂∪ E_i) + ∫κ² ds. Coupling = Φ_E(θ) + C¹ glue; axes = thickness.",
        "L = L0 and Vol = V0 are gauges/constraints, not objective terms.",
        f"E {hist[0]['E']:.4e}→{hist[-1]['E']:.4e}  "
        f"A {hist[0]['area']:.2f}→{hist[-1]['area']:.2f}  "
        f"bend {hist[0]['bend']:.4e}→{hist[-1]['bend']:.4e}  "
        f"L {hist[0]['length']:.3f}→{hist[-1]['length']:.3f}  "
        f"V {hist[0]['volume']:.3f}→{hist[-1]['volume']:.3f}",
        "",
        "| t | E | A_free | bend | glue | vol | L | rms |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for h in hist:
        rows.append(
            f"| {int(h['iter'])} | {h['E']:.3e} | {h['area']:.2f} | {h['bend']:.3e} | "
            f"{h['glue']:.3e} | {h['volume']:.3f} | {h['length']:.3f} | "
            f"{h.get('rms_med', float('nan')):.3e} |"
        )
    open(os.path.join(out_dir, f"{tag}_bishop_tension_README.md"), "w").write(
        "\n".join(rows) + "\n"
    )
    np.savetxt(os.path.join(out_dir, f"{tag}_bishop_tension_before.xyz"), x0)
    np.savetxt(os.path.join(out_dir, f"{tag}_bishop_tension_after.xyz"), x1)
    print(f"  wrote {path}")
    print(f"  wrote {progress}")
    return path


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Area(M)+∫κ² ds with lox/ellipsoid coupling"
    )
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--early", action="store_true")
    ap.add_argument("--steps", type=int, default=8)
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    out = args.out or str(ROOT / "build/bishop_tension_frames")

    if args.probes or not args.early:
        probe_jac()
        probe_block()
        if not args.early:
            return

    write_sheet(out, name="stadium", seed=stadium_seed(), n_steps=args.steps, early=True)
    for name in ("3_1", "4_1", "5_2"):
        write_sheet(
            out,
            name=f"braid_{name}",
            seed=braid_seed(name),
            n_steps=args.steps,
            early=True,
        )


if __name__ == "__main__":
    main()
