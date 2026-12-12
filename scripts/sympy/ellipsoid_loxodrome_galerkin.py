#!/usr/bin/env python3
"""Two-tier Galerkin: PCA-framed diagonal ellipsoid + loxodromes on S².

Global parent M: support immersion of an oriented ellipsoid
  Φ(n) = (A² n_x, B² n_y, C² n_z) / h(n),  h = sqrt(A²n_x²+B²n_y²+C²n_z²)
in a PCA / Procrustes frame (axes fitted, not world-locked).
Roundness W = Σ (axis_i - mean)² / mean²  (0 iff sphere; scale-free).

Local charts: loxodromes on S² in that frame (constant dλ/dμ), mapped by Φ.
Block coordinate:
  Step A — freeze chart normals n_k; fit (A,B,C) + soft W (and refresh PCA frame).
  Step B — freeze ellipsoid; strided FE loxodrome elements (locked chart, warm-start,
            θ-smooth) with C¹ raised-cosine PoU; soft-pull x → Φ(n(s)).

Run:
  python3 scripts/sympy/ellipsoid_loxodrome_galerkin.py --probes
  python3 scripts/sympy/ellipsoid_loxodrome_galerkin.py --stadium --out build/ellipsoid_lox_frames
  python3 scripts/sympy/ellipsoid_loxodrome_galerkin.py --braids --steps 24 --out build/ellipsoid_lox_frames
  python3 scripts/sympy/ellipsoid_loxodrome_galerkin.py --early --out build/ellipsoid_lox_frames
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

from ellipsoid_loxodrome_jacobian import (  # noqa: E402
    phi_jac_axes,
    phi_lox_jac,
    probe_jac_fd,
)
from lie_rolling_willmore import helix_stadium  # noqa: E402
from lie_rolling_connection import center_and_scale  # noqa: E402


# ---------------------------------------------------------------------------
# PCA frame + diagonal ellipsoid support immersion
# ---------------------------------------------------------------------------


@dataclass
class EllipsoidParent:
    """Oriented ellipsoid: center, rotation R (columns = body axes), semi-axes A,B,C > 0."""

    cen: np.ndarray
    R: np.ndarray  # 3×3, body → world
    axes: np.ndarray  # (A, B, C)

    def world_from_body(self, v: np.ndarray) -> np.ndarray:
        v = np.asarray(v, dtype=float)
        if v.ndim == 1:
            return self.R @ v
        return v @ self.R.T

    def body_from_world(self, v: np.ndarray) -> np.ndarray:
        v = np.asarray(v, dtype=float)
        if v.ndim == 1:
            return self.R.T @ v
        return v @ self.R


def pca_frame(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Center + rotation from PCA (columns = principal axes, right-handed)."""
    cen = x.mean(axis=0)
    X = x - cen
    _, _, vt = np.linalg.svd(X, full_matrices=False)
    R = vt.T  # columns = right singular vectors
    if np.linalg.det(R) < 0:
        R[:, -1] *= -1.0
    return cen, R


def support_h_body(n_body: np.ndarray, axes: np.ndarray) -> float:
    A, B, C = axes
    nx, ny, nz = n_body
    return float(np.sqrt(max(A * A * nx * nx + B * B * ny * ny + C * C * nz * nz, 1e-30)))


def phi_body(n_body: np.ndarray, axes: np.ndarray) -> np.ndarray:
    """Φ(n) in body frame: point on ellipsoid with outward normal n_body."""
    A, B, C = axes
    n = np.asarray(n_body, dtype=float)
    n = n / max(float(np.linalg.norm(n)), 1e-15)
    h = support_h_body(n, axes)
    return np.array([A * A * n[0], B * B * n[1], C * C * n[2]], dtype=float) / h


def phi_world(n_world: np.ndarray, M: EllipsoidParent) -> np.ndarray:
    n_b = M.body_from_world(n_world)
    n_b = n_b / max(float(np.linalg.norm(n_b)), 1e-15)
    p_b = phi_body(n_b, M.axes)
    return M.cen + M.world_from_body(p_b)


def roundness_W(axes: np.ndarray) -> float:
    """Scale-free axis variance; 0 iff sphere."""
    a = np.asarray(axes, dtype=float)
    m = float(np.mean(a))
    if m < 1e-15:
        return 0.0
    return float(np.sum((a - m) ** 2) / (m * m))


def init_ellipsoid(x: np.ndarray) -> EllipsoidParent:
    cen, R = pca_frame(x)
    Xb = (x - cen) @ R  # body coords
    # RMS along each body axis as semi-axis seed (inflate slightly)
    rms = np.sqrt(np.mean(Xb * Xb, axis=0))
    axes = np.maximum(1.25 * rms, 1e-3)
    return EllipsoidParent(cen=cen, R=R, axes=axes)


# ---------------------------------------------------------------------------
# Loxodromes on S² (body frame) — pole-safe β / λ charts
# ---------------------------------------------------------------------------


def _gd(mu: float) -> float:
    """Gudermannian: gd(μ) = arcsin(tanh μ)."""
    return float(np.arcsin(np.tanh(np.clip(mu, -20.0, 20.0))))


def _inv_gd(beta: float) -> float:
    """μ = artanh(sin β)."""
    return float(np.arctanh(np.clip(np.sin(beta), -1.0 + 1e-12, 1.0 - 1e-12)))


@dataclass
class LoxParams:
    """4-DoF loxodrome on S² in body frame.

    chart='beta': β(s)=β0+βdot s, λ = λ0 + m (μ(β)-μ0)  (meridional)
    chart='lam':  λ(s)=λ0+λdot s, β = gd(μ0 + m λdot s)   (azimuthal)
    """

    chart: str  # 'beta' | 'lam'
    p0: float  # β0 or λ0
    rate: float  # βdot or λdot
    m: float  # climb slope dλ/dμ or dμ/dλ
    q0: float  # λ0 or μ0


def n_body_lox(theta: LoxParams, s: np.ndarray) -> np.ndarray:
    """Unit normals along the loxodrome at parameters s (body frame)."""
    s = np.atleast_1d(np.asarray(s, dtype=float))
    out = np.zeros((len(s), 3))
    if theta.chart == "beta":
        beta = theta.p0 + theta.rate * s
        mu0 = _inv_gd(theta.p0)
        mu = np.array([_inv_gd(float(b)) for b in beta])
        lam = theta.q0 + theta.m * (mu - mu0)
        cb, sb = np.cos(beta), np.sin(beta)
        cl, sl = np.cos(lam), np.sin(lam)
        out[:, 0] = cb * cl
        out[:, 1] = cb * sl
        out[:, 2] = sb
    else:
        lam = theta.p0 + theta.rate * s
        mu = theta.q0 + theta.m * theta.rate * s
        beta = np.array([_gd(float(u)) for u in mu])
        cb, sb = np.cos(beta), np.sin(beta)
        cl, sl = np.cos(lam), np.sin(lam)
        out[:, 0] = cb * cl
        out[:, 1] = cb * sl
        out[:, 2] = sb
    # renormalize
    nrm = np.linalg.norm(out, axis=1, keepdims=True)
    out = out / np.maximum(nrm, 1e-15)
    return out


def pick_chart(n_body: np.ndarray) -> str:
    """Prefer β-chart near equator motion; λ-chart near poles — use |n_z|."""
    # If samples hug poles (|z| large), azimuthal chart is safer
    z = np.abs(n_body[:, 2])
    return "lam" if float(np.median(z)) > 0.65 else "beta"


def estimate_normals_body(x: np.ndarray, M: EllipsoidParent) -> np.ndarray:
    """Outward normals: body direction of (x-cen), then project to ellipsoid Gauss map approx."""
    xb = (x - M.cen) @ M.R
    # For ellipsoid, n ∝ (x/A², y/B², z/C²)
    A, B, C = M.axes
    nb = np.stack(
        [xb[:, 0] / (A * A), xb[:, 1] / (B * B), xb[:, 2] / (C * C)], axis=1
    )
    nrm = np.linalg.norm(nb, axis=1, keepdims=True)
    return nb / np.maximum(nrm, 1e-15)


def fit_lox_window(
    x_win: np.ndarray,
    M: EllipsoidParent,
    *,
    n_body: np.ndarray | None = None,
    chart: str | None = None,
    z_warm: np.ndarray | None = None,
    w_cont: float = 2.0,
    w_end: float = 8.0,
    w_path: float = 4.0,
    max_nfev: int = 40,
) -> tuple[LoxParams, np.ndarray, float, np.ndarray]:
    """Fit 4-DoF loxodrome; residual + sympy ∂Φ/∂θ Jacobian.

    Returns (theta, pred, rms, z). Chart lock + warm-start + soft continuity
    on z keep neighbouring elements from disagreeing. Hard-ish endpoint pins
    and path-length match stop the L² fit from shortcutting the window
    (ambient chart pull was collapsing length / injecting κ spikes).
    """
    if n_body is None:
        n_body = estimate_normals_body(x_win, M)

    def sph(n):
        beta = float(np.arcsin(np.clip(n[2], -1.0, 1.0)))
        lam = float(np.arctan2(n[1], n[0]))
        return beta, lam

    n = len(x_win)
    betas = np.zeros(n)
    lams = np.zeros(n)
    for i in range(n):
        betas[i], lams[i] = sph(n_body[i])
    # cumulative unwrap — multi-turn helix windows need >±2π span
    lams = np.unwrap(lams)
    b0, b1 = float(betas[0]), float(betas[-1])
    l0, l1 = float(lams[0]), float(lams[-1])
    if chart is None:
        # helical / winding windows → azimuthal chart
        chart = "lam" if abs(l1 - l0) > 0.75 * np.pi else pick_chart(n_body)
    s = np.linspace(0.0, 1.0, n)
    u_log = np.log(np.maximum(M.axes, 1e-6))
    L_win = float(
        np.sum(np.linalg.norm(x_win[1:] - x_win[:-1], axis=1))
    )
    if z_warm is not None:
        z0 = np.asarray(z_warm, dtype=float).reshape(4).copy()
    elif chart == "beta":
        rate0 = b1 - b0
        mu0, mu1 = _inv_gd(b0), _inv_gd(b1)
        m0 = (l1 - l0) / max(mu1 - mu0, 1e-6) if abs(mu1 - mu0) > 1e-6 else 0.0
        z0 = np.array([b0, rate0 if abs(rate0) > 1e-6 else 0.2, m0, l0])
    else:
        rate0 = l1 - l0  # may be several turns
        mu0 = _inv_gd(b0)
        m0 = (_inv_gd(b1) - mu0) / max(abs(rate0), 1e-6) if abs(rate0) > 1e-6 else 0.0
        z0 = np.array([l0, rate0 if abs(rate0) > 1e-6 else 0.2, m0, mu0])

    def unpack(z) -> LoxParams:
        if chart == "beta":
            return LoxParams("beta", float(z[0]), float(z[1]), float(z[2]), float(z[3]))
        return LoxParams("lam", float(z[0]), float(z[1]), float(z[2]), float(z[3]))

    zw = np.asarray(z_warm, dtype=float).reshape(4) if z_warm is not None else None
    n_cont = 4 if zw is not None and w_cont > 0 else 0
    n_path = 1 if w_path > 0 else 0
    # endpoint pins reuse rows 0 and n-1 with extra weight via scaled residual

    def eval_pred(z):
        pred = np.zeros_like(x_win)
        for i in range(n):
            pb, _ = phi_lox_jac(chart, z, float(s[i]), u_log)
            pred[i] = M.cen + M.world_from_body(pb)
        return pred

    def residual(z):
        pred = eval_pred(z)
        r = []
        for i in range(n):
            w = 1.0
            if i == 0 or i == n - 1:
                w = np.sqrt(max(w_end, 1.0))
            r.extend(w * (pred[i] - x_win[i]))
        if n_path:
            Lp = float(np.sum(np.linalg.norm(pred[1:] - pred[:-1], axis=1)))
            r.append(np.sqrt(w_path) * (Lp - L_win) / max(L_win, 1e-6))
        if n_cont:
            r.extend(np.sqrt(w_cont) * (z - zw))
        return np.asarray(r, dtype=float)

    def jac(z):
        # FD on path length row; analytic Φ rows
        nrow = 3 * n + n_path + n_cont
        J = np.zeros((nrow, 4))
        for i in range(n):
            _pb, Jb = phi_lox_jac(chart, z, float(s[i]), u_log)
            w = np.sqrt(max(w_end, 1.0)) if i in (0, n - 1) else 1.0
            J[3 * i : 3 * i + 3, :] = w * (M.R @ Jb)
        if n_path:
            h = 1e-5
            base = residual(z)
            for k in range(4):
                zp = z.copy()
                zp[k] += h
                J[3 * n, k] = (residual(zp)[3 * n] - base[3 * n]) / h
        if n_cont:
            J[3 * n + n_path :, :] = np.sqrt(w_cont) * np.eye(4)
        return J

    sol = least_squares(residual, z0, jac=jac, method="lm", max_nfev=max_nfev)
    th = unpack(sol.x)
    pred = eval_pred(sol.x)
    rms = float(np.sqrt(np.mean(np.sum((pred - x_win) ** 2, axis=1))))
    return th, pred, rms, sol.x.copy()


# ---------------------------------------------------------------------------
# Step A / Step B
# ---------------------------------------------------------------------------


def step_A_ellipsoid(
    x: np.ndarray,
    n_body: np.ndarray,
    M: EllipsoidParent,
    *,
    w_W: float = 0.15,
    w_fit: float = 1.0,
    w_scale: float = 4.0,
    R0: float | None = None,
    axis_mix: float = 0.25,
    frame_mix: float = 0.35,
) -> tuple[EllipsoidParent, dict[str, float]]:
    """Freeze normals (body); refresh PCA frame; fit axes + soft W; pin R0.

    `axis_mix` / `frame_mix` ∈ (0,1] under-relax the LM / PCA update so M
    cannot jump to a sphere in one block step (w_W alone was doing that).
    """
    cen_fit, R_fit = pca_frame(x)
    am = float(np.clip(axis_mix, 1e-6, 1.0))
    fm = float(np.clip(frame_mix, 1e-6, 1.0))
    cen = (1.0 - fm) * M.cen + fm * cen_fit
    # linear blend in SO(3) via polar factor of (1-fm)M.R + fm R_fit
    R_blend = (1.0 - fm) * M.R + fm * R_fit
    U, _, Vt = np.linalg.svd(R_blend)
    R = U @ Vt
    if np.linalg.det(R) < 0:
        U[:, -1] *= -1.0
        R = U @ Vt

    n_old_world = (M.R @ n_body.T).T
    n_new = n_old_world @ R
    nrm = np.linalg.norm(n_new, axis=1, keepdims=True)
    n_new = n_new / np.maximum(nrm, 1e-15)

    d = np.linalg.norm(x - cen, axis=1)
    rho = max(float(np.median(d)), 1e-6)
    w = np.exp(-((d / (1.5 * rho)) ** 2))
    if R0 is None:
        R0 = float(np.mean(M.axes))

    def pack_axes(u):
        return np.exp(np.clip(u, -4.0, 4.0))

    u0 = np.log(np.maximum(M.axes, 1e-3))
    npts = len(x)

    def resid(u):
        axes = pack_axes(u)
        r = []
        for i in range(npts):
            pb, _ = phi_jac_axes(n_new[i], u)
            p = cen + R @ pb
            r.extend(np.sqrt(w[i] * w_fit) * (p - x[i]))
        m = float(np.mean(axes))
        sw = np.sqrt(max(w_W * float(np.sum(w)), 1e-12))
        r.extend([sw * (axes[j] - m) / max(m, 1e-6) for j in range(3)])
        ss = np.sqrt(max(w_scale * float(np.sum(w)), 1e-12))
        r.append(ss * (m - R0) / max(R0, 1e-6))
        return np.array(r, dtype=float)

    def jac_A(u):
        """Analytic J: fit rows via sympy ∂Φ/∂u; soft W/scale by FD-free chain."""
        axes = pack_axes(u)
        m = float(np.mean(axes))
        daxes = np.diag(axes)
        nrow = 3 * npts + 3 + 1
        J = np.zeros((nrow, 3))
        for i in range(npts):
            _pb, Ju = phi_jac_axes(n_new[i], u)
            sc = np.sqrt(w[i] * w_fit)
            J[3 * i : 3 * i + 3, :] = sc * (R @ Ju)
        sw = np.sqrt(max(w_W * float(np.sum(w)), 1e-12))
        for j in range(3):
            for k in range(3):
                da_j = 1.0 if j == k else 0.0
                dm = 1.0 / 3.0
                val = (da_j - dm) / max(m, 1e-6) - (axes[j] - m) * dm / max(
                    m * m, 1e-12
                )
                J[3 * npts + j, k] = sw * val * axes[k]
        ss = np.sqrt(max(w_scale * float(np.sum(w)), 1e-12))
        J[-1, :] = ss / max(R0, 1e-6) * (axes / 3.0)
        _ = daxes
        return J

    sol = least_squares(resid, u0, jac=jac_A, method="lm", max_nfev=50)
    axes_fit = pack_axes(sol.x)
    # under-relax in log-space so one step cannot erase elongation
    u_prev = np.log(np.maximum(M.axes, 1e-6))
    u_fit = np.log(np.maximum(axes_fit, 1e-6))
    axes = np.exp((1.0 - am) * u_prev + am * u_fit)
    M2 = EllipsoidParent(cen=cen, R=R, axes=axes)
    info = {
        "W": roundness_W(axes),
        "A": float(axes[0]),
        "B": float(axes[1]),
        "C": float(axes[2]),
        "mean_axis": float(np.mean(axes)),
        "R0": float(R0),
        "W_fit": roundness_W(axes_fit),
    }
    return M2, info


def _c1_bump(k: int, N: int) -> float:
    """Raised-cosine PoU weight on [-N, N]; value and derivative → 0 at ±N."""
    if N <= 0:
        return 1.0 if k == 0 else 0.0
    t = abs(k) / float(N)
    if t >= 1.0:
        return 0.0
    return float(0.5 * (1.0 + np.cos(np.pi * t)))


def _smooth_params_circle(Z: np.ndarray, *, passes: int = 2) -> np.ndarray:
    """Jacobi average of element DOFs on the circle (keeps chart continuous)."""
    Z = Z.copy()
    ne = len(Z)
    if ne < 3:
        return Z
    for _ in range(passes):
        Zp = Z.copy()
        for e in range(ne):
            Z[e] = 0.5 * Zp[e] + 0.25 * Zp[(e - 1) % ne] + 0.25 * Zp[(e + 1) % ne]
    return Z


def _fair_closed(x: np.ndarray, *, passes: int = 1, mix: float = 0.35) -> np.ndarray:
    """Light closed Laplacian fairing (does not change mean)."""
    y = x.copy()
    for _ in range(passes):
        sm = (np.roll(y, 1, axis=0) + np.roll(y, -1, axis=0)) * 0.5
        y = (1.0 - mix) * y + mix * sm
    return y - y.mean(axis=0) + x.mean(axis=0)


def project_to_ellipsoid(x: np.ndarray, M: EllipsoidParent) -> np.ndarray:
    """Normal / support projection: x ↦ Φ(n(x)) on the parent ellipsoid."""
    nb = estimate_normals_body(x, M)
    out = np.zeros_like(x)
    for i in range(len(x)):
        out[i] = M.cen + M.world_from_body(phi_body(nb[i], M.axes))
    return out


def _min_edge(x: np.ndarray) -> float:
    d = np.linalg.norm(np.roll(x, -1, axis=0) - x, axis=1)
    return float(np.min(d)) if len(d) else 0.0


def clamp_displacements(
    x_from: np.ndarray, x_to: np.ndarray, h_max: float
) -> np.ndarray:
    """Per-vertex CFL: ‖Δx_i‖ ≤ h_max (typically cfl · min edge)."""
    if h_max <= 0:
        return x_from.copy()
    d = x_to - x_from
    nrm = np.linalg.norm(d, axis=1, keepdims=True)
    scale = np.minimum(1.0, h_max / np.maximum(nrm, 1e-15))
    return x_from + scale * d


def soft_project_to_ellipsoid(
    x: np.ndarray, M: EllipsoidParent, *, h_max: float
) -> np.ndarray:
    """Move toward Φ(n(x)) but never more than h_max per vertex."""
    return clamp_displacements(x, project_to_ellipsoid(x, M), h_max)


def _tangents(x: np.ndarray) -> np.ndarray:
    d = np.roll(x, -1, axis=0) - np.roll(x, 1, axis=0)
    nrm = np.linalg.norm(d, axis=1, keepdims=True)
    return d / np.maximum(nrm, 1e-15)


def preserve_length(x: np.ndarray, L_target: float) -> np.ndarray:
    """Uniform scale about centroid so closed length matches L_target."""
    L = _length(x)
    if L < 1e-15 or L_target < 1e-15:
        return x
    c = x.mean(axis=0)
    return c + (L_target / L) * (x - c)


def resample_closed(x: np.ndarray, n_out: int | None = None) -> np.ndarray:
    """Equal-arc-length resample of a closed polyline (kills spacing κ spikes)."""
    n = len(x)
    if n_out is None:
        n_out = n
    ext = np.vstack([x, x[:1]])
    seg = np.linalg.norm(np.diff(ext, axis=0), axis=1)
    s = np.concatenate([[0.0], np.cumsum(seg)])
    L = float(s[-1])
    if L < 1e-15:
        return x.copy()
    targets = np.linspace(0.0, L, n_out, endpoint=False)
    out = np.zeros((n_out, 3))
    for k, d in enumerate(targets):
        j = int(np.searchsorted(s, d, side="right") - 1)
        j = min(max(j, 0), len(s) - 2)
        t = (d - s[j]) / max(s[j + 1] - s[j], 1e-15)
        out[k] = (1.0 - t) * ext[j] + t * ext[j + 1]
    return out


def match_length_on_M(
    x: np.ndarray,
    M: EllipsoidParent,
    L_target: float,
    *,
    iters: int = 4,
) -> np.ndarray:
    """Stretch/shrink in the tangent plane, re-project, equal-arc resample.

    Radial scale about the center is killed by projection onto a sphere, so we
    displace each vertex along ±T to hit mean edge length, then resample.
    """
    y = resample_closed(x)
    n = len(y)
    target = L_target / max(n, 1)
    for _ in range(iters):
        T = _tangents(y)
        for i in range(n):
            j = (i + 1) % n
            ell = float(np.linalg.norm(y[j] - y[i]))
            corr = 0.5 * (target - ell)
            y[i] = y[i] - corr * T[i]
            y[j] = y[j] + corr * T[j]
        y = project_to_ellipsoid(y, M)
        y = resample_closed(y)
        y = project_to_ellipsoid(y, M)
    return y


def step_B_pull(
    x: np.ndarray,
    M: EllipsoidParent,
    *,
    N: int = 6,
    stride: int | None = None,
    blend: float = 0.5,
    theta_smooth: int = 3,
    w_cont: float = 4.0,
    fair_passes: int = 1,
    L_target: float | None = None,
    cfl: float = 0.35,
) -> tuple[np.ndarray, list[LoxParams], dict[str, float], np.ndarray]:
    """Strided loxodrome FE + C¹ PoU, then *tangential* pull on M.

    Per-vertex motion is CFL-limited: ‖Δx_i‖ ≤ cfl · min_edge(x). Hard
    project-to-M was jumping farther than a mesh edge in one step.
      1) soft-project x → x_M (CFL-capped)
      2) fit / assemble chart prediction y on M
      3) tangential pull, CFL-capped
      4) mild length match (also CFL-capped) + soft re-project
    """
    n = len(x)
    if stride is None:
        stride = max(1, N // 2)
    if L_target is None:
        L_target = _length(x)
    h_min = _min_edge(x)
    h_max = max(cfl * h_min, 1e-9)

    x_M = soft_project_to_ellipsoid(x, M, h_max=h_max)
    nb_all = estimate_normals_body(x_M, M)
    chart = pick_chart(nb_all)
    u_log = np.log(np.maximum(M.axes, 1e-6))

    centers = list(range(0, n, stride))
    if len(centers) < 2:
        centers = [0]
    Z = np.zeros((len(centers), 4))
    thetas: list[LoxParams] = []
    rms_list: list[float] = []
    z_warm: np.ndarray | None = None
    for e, c in enumerate(centers):
        idxs = [(c + k) % n for k in range(-N, N + 1)]
        win = x_M[idxs]
        n_win = nb_all[idxs]
        th, _pr, rms, z = fit_lox_window(
            win,
            M,
            n_body=n_win,
            chart=chart,
            z_warm=z_warm,
            w_cont=w_cont,
            max_nfev=35,
        )
        if z_warm is not None:
            for j in (0, 3):
                while z[j] - Z[e - 1, j] > np.pi:
                    z[j] -= 2.0 * np.pi
                while Z[e - 1, j] - z[j] > np.pi:
                    z[j] += 2.0 * np.pi
        Z[e] = z
        z_warm = z.copy()
        thetas.append(th)
        rms_list.append(rms)

    if len(centers) >= 3 and w_cont > 0:
        idxs0 = [(centers[0] + k) % n for k in range(-N, N + 1)]
        th, _pr, rms, z = fit_lox_window(
            x_M[idxs0],
            M,
            n_body=nb_all[idxs0],
            chart=chart,
            z_warm=0.5 * (Z[0] + Z[-1]),
            w_cont=w_cont,
            max_nfev=25,
        )
        Z[0] = z
        thetas[0] = th
        rms_list[0] = rms

    Zs = _smooth_params_circle(Z, passes=theta_smooth)

    pred = np.zeros_like(x)
    wsum = np.zeros(n)
    s_local = np.linspace(0.0, 1.0, 2 * N + 1)
    for e, c in enumerate(centers):
        for j, k in enumerate(range(-N, N + 1)):
            w = _c1_bump(k, N)
            if w <= 0.0:
                continue
            ix = (c + k) % n
            pb, _ = phi_lox_jac(chart, Zs[e], float(s_local[j]), u_log)
            pred[ix] += w * (M.cen + M.world_from_body(pb))
            wsum[ix] += w
    miss = np.where(wsum < 1e-15)[0]
    for ix in miss:
        e = int(np.argmin([min((ix - c) % n, (c - ix) % n) for c in centers]))
        c = centers[e]
        k = ((ix - c + n // 2) % n) - n // 2
        k = int(np.clip(k, -N, N))
        j = k + N
        pb, _ = phi_lox_jac(chart, Zs[e], float(s_local[j]), u_log)
        pred[ix] = M.cen + M.world_from_body(pb)
        wsum[ix] = 1.0

    y = pred / wsum[:, None]
    if fair_passes > 0:
        y = _fair_closed(y, passes=fair_passes, mix=0.35)
        y = soft_project_to_ellipsoid(y, M, h_max=h_max)

    # Tangential pull only, then CFL-clamp the whole step from x
    n_world = (M.R @ nb_all.T).T
    n_world = n_world / np.maximum(
        np.linalg.norm(n_world, axis=1, keepdims=True), 1e-15
    )
    delta = y - x_M
    delta_t = delta - n_world * np.sum(delta * n_world, axis=1, keepdims=True)
    trial = x_M + blend * delta_t
    trial = soft_project_to_ellipsoid(trial, M, h_max=h_max)
    # one CFL envelope from the start-of-step positions
    out = clamp_displacements(x, trial, h_max)
    out = _fair_closed(out, passes=1, mix=0.15)
    out = clamp_displacements(x, out, h_max)
    # length match is optional and must not violate CFL
    stretched = match_length_on_M(out, M, L_target, iters=2)
    out = clamp_displacements(out, stretched, h_max)
    out = soft_project_to_ellipsoid(out, M, h_max=h_max)
    out = out - out.mean(axis=0) + x.mean(axis=0)

    info = {
        "rms_med": float(np.median(rms_list)) if rms_list else 0.0,
        "rms_max": float(np.max(rms_list)) if rms_list else 0.0,
        "climb_std": float(np.std([th.m for th in thetas])) if thetas else 0.0,
        "n_elem": float(len(centers)),
        "hf_y": _roughness(y),
        "gap_M": float(np.sqrt(np.mean(np.sum((x - x_M) ** 2, axis=1)))),
        "h_max": h_max,
        "chart": 0.0 if chart == "beta" else 1.0,
    }
    return out, thetas, info, y


def block_optimize(
    x0: np.ndarray,
    *,
    n_steps: int = 20,
    N: int = 6,
    stride: int | None = None,
    blend: float = 0.5,
    w_W: float = 0.15,
    axis_mix: float = 0.25,
    frame_mix: float = 0.35,
    shorten: float = 0.02,
    cfl: float = 0.35,
    snapshot_iters: list[int] | None = None,
) -> tuple[np.ndarray, EllipsoidParent, list[dict[str, float]], list[tuple[int, np.ndarray, EllipsoidParent]]]:
    """Block A/B. `blend` = tangential chart step; `cfl` caps ‖Δx‖ / min_edge;
    `shorten` ∈ [0,1] = fraction of (L − L_floor) removed per iter. Keep
    `w_W`/`axis_mix` modest so M cannot sphere-out in one Step A."""
    x = x0.copy()
    M = init_ellipsoid(x)
    R0 = float(np.mean(M.axes))  # freeze ℓ=0 gauge once
    shorten = float(np.clip(shorten, 0.0, 1.0))
    hist: list[dict[str, float]] = []
    want = set(snapshot_iters or [])
    snaps: list[tuple[int, np.ndarray, EllipsoidParent]] = []
    nb = estimate_normals_body(x, M)

    def row(it: float, **extra) -> dict[str, float]:
        d = {
            "iter": it,
            "W": roundness_W(M.axes),
            "A": float(M.axes[0]),
            "B": float(M.axes[1]),
            "C": float(M.axes[2]),
            "mean_axis": float(np.mean(M.axes)),
            "circ": _circularity(x),
            "length": _length(x),
            "hf": _roughness(x),
        }
        d.update(extra)
        return d

    hist.append(row(0.0))
    if 0 in want:
        snaps.append((0, x.copy(), EllipsoidParent(M.cen.copy(), M.R.copy(), M.axes.copy())))

    for it in range(n_steps):
        M, infoA = step_A_ellipsoid(
            x,
            nb,
            M,
            w_W=w_W,
            R0=R0,
            axis_mix=axis_mix,
            frame_mix=frame_mix,
        )
        L_floor = 2.0 * np.pi * float(np.mean(M.axes)) * 0.95
        L_now = _length(x)
        # allow shorten while unknotting; never push below circumference floor
        L_target = max(L_floor, (1.0 - shorten) * L_now + shorten * L_floor)
        x, thetas, infoB, _y = step_B_pull(
            x, M, N=N, stride=stride, blend=blend, L_target=L_target, cfl=cfl
        )
        nb = estimate_normals_body(x, M)
        hist.append(
            row(
                float(it + 1),
                W=infoA["W"],
                A=infoA["A"],
                B=infoA["B"],
                C=infoA["C"],
                mean_axis=infoA["mean_axis"],
                rms_med=infoB["rms_med"],
                climb_std=infoB["climb_std"],
                hf_y=infoB.get("hf_y", 0.0),
                gap_M=infoB.get("gap_M", 0.0),
            )
        )
        if (it + 1) in want:
            snaps.append(
                (it + 1, x.copy(), EllipsoidParent(M.cen.copy(), M.R.copy(), M.axes.copy()))
            )
        _ = thetas
    if n_steps not in {s[0] for s in snaps} and (not want or n_steps in want):
        snaps.append(
            (n_steps, x.copy(), EllipsoidParent(M.cen.copy(), M.R.copy(), M.axes.copy()))
        )
    return x, M, hist, snaps


def _circularity(x: np.ndarray) -> float:
    c = x.mean(axis=0)
    r = np.linalg.norm(x - c, axis=1)
    return float(np.std(r) / max(float(np.mean(r)), 1e-15))


def _length(x: np.ndarray) -> float:
    d = x - np.roll(x, -1, axis=0)
    return float(np.sum(np.sqrt(np.sum(d * d, axis=1))))


def _roughness(x: np.ndarray) -> float:
    """High-frequency content: RMS vs 3-point circular average (smooth → 0)."""
    sm = (np.roll(x, 1, axis=0) + x + np.roll(x, -1, axis=0)) / 3.0
    return float(np.sqrt(np.mean(np.sum((x - sm) ** 2, axis=1))))


# ---------------------------------------------------------------------------
# Probes / sheets
# ---------------------------------------------------------------------------


def stadium_seed(n_out: int = 48) -> np.ndarray:
    raw = center_and_scale(
        helix_stadium(n_helix=16, n_cap=6, turns=2.5, length=1.8, r=0.28), 1.0
    )
    # resample closed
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


def probe_phi_sphere() -> None:
    """On a sphere, Φ(n) = R n (up to center)."""
    R = 1.7
    axes = np.array([R, R, R])
    rng = np.random.default_rng(0)
    for _ in range(8):
        n = rng.normal(size=3)
        n /= np.linalg.norm(n)
        p = phi_body(n, axes)
        assert np.allclose(p, R * n, atol=1e-9)
    print("  phi_sphere: ok")


def probe_roundness() -> None:
    assert roundness_W(np.array([1.0, 1.0, 1.0])) < 1e-15
    assert roundness_W(np.array([2.0, 1.0, 1.0])) > 0.1
    print("  roundness_W: ok")


def probe_stadium_block() -> None:
    """Short smoke: W↓, R0 held, roughness does not explode."""
    x0 = stadium_seed(40)
    M0 = init_ellipsoid(x0)
    W0 = roundness_W(M0.axes)
    x0_M = project_to_ellipsoid(x0, M0)
    hf0 = _roughness(x0_M)
    L0 = _length(x0)
    x1, M1, hist, _snaps = block_optimize(
        x0, n_steps=8, w_W=0.15, axis_mix=0.25, blend=0.5, N=6
    )
    W1 = roundness_W(M1.axes)
    hf1 = _roughness(x1)
    L1 = _length(x1)
    L_circ = 2.0 * np.pi * float(np.mean(M1.axes))
    print(
        f"  stadium block: W {W0:.4f}→{W1:.4f}  "
        f"circ {_circularity(x0):.3f}→{_circularity(x1):.3f}  "
        f"hf {hf0:.4f}→{hf1:.4f}  "
        f"L {L0:.3f}→{L1:.3f} (floor~{L_circ:.3f})"
    )
    assert W1 < W0 * 0.98 or _circularity(x1) < _circularity(x0) * 0.98
    assert hist[-1]["W"] <= hist[0]["W"] * 1.05
    assert hist[-1]["mean_axis"] > 0.5 * hist[0]["mean_axis"]
    assert L1 > 0.85 * L_circ  # not collapsed through the sphere
    assert hf1 < max(1.5 * hf0, 4e-2)
    print("  stadium block: ok")


def _principal_ellipse_wires(M: EllipsoidParent, n: int = 64) -> list:
    """Three planar principal sections of the parent ellipsoid (not loxodromes)."""
    segs = []
    t = np.linspace(0.0, 2.0 * np.pi, n)
    A, B, C = M.axes
    planes = [
        (np.stack([A * np.cos(t), B * np.sin(t), np.zeros_like(t)], 1)),
        (np.stack([A * np.cos(t), np.zeros_like(t), C * np.sin(t)], 1)),
        (np.stack([np.zeros_like(t), B * np.cos(t), C * np.sin(t)], 1)),
    ]
    for pb in planes:
        segs.append(M.cen + (pb @ M.R.T))
    return segs


def _sample_local_lox_arcs(
    x: np.ndarray, M: EllipsoidParent, *, N: int = 4, stride: int = 6
) -> list:
    """A few local window predictions Φ(θ_i*) — the actual Galerkin charts."""
    arcs = []
    n = len(x)
    nb = estimate_normals_body(x, M)
    chart = pick_chart(nb)
    z_warm = None
    for i in range(0, n, max(stride, 1)):
        idxs = [(i + k) % n for k in range(-N, N + 1)]
        th, pr, _rms, z = fit_lox_window(
            x[idxs], M, n_body=nb[idxs], chart=chart, z_warm=z_warm
        )
        arcs.append(pr)
        z_warm = z
        _ = th
    return arcs


def _discrete_kappa(x: np.ndarray) -> np.ndarray:
    n = len(x)
    kap = np.zeros(n)
    for i in range(n):
        im, ip = (i - 1) % n, (i + 1) % n
        t0 = x[i] - x[im]
        t1 = x[ip] - x[i]
        l0 = float(np.linalg.norm(t0))
        l1 = float(np.linalg.norm(t1))
        if l0 < 1e-15 or l1 < 1e-15:
            continue
        u0, u1 = t0 / l0, t1 / l1
        kap[i] = float(np.linalg.norm(u1 - u0)) / max(0.5 * (l0 + l1), 1e-15)
    return kap


def braid_seed(name: str, n_out: int = 64) -> np.ndarray:
    """windychien catalog braid → arc-resampled closed seed on unit RMS."""
    from lie_rolling_gagliardo import prepare_windychien

    return prepare_windychien(name, n_out=n_out, root=ROOT)


def write_ellipsoid_lox_sheet(
    out_dir: str,
    *,
    name: str,
    seed: np.ndarray,
    n_steps: int = 20,
    blend: float = 0.5,
    shorten: float = 0.02,
    early: bool = False,
    n_out_hint: str = "",
) -> str:
    """Before/after + progression contact sheet for one closed seed.

    early=True: dense snapshots at the start, smaller blend/shorten.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

    os.makedirs(out_dir, exist_ok=True)
    x0 = np.asarray(seed, dtype=float)
    if early:
        blend = min(blend, 0.18)
        shorten = min(shorten, 0.008)
        w_W = 0.04
        axis_mix = 0.12
        frame_mix = 0.2
        cfl = 0.25
        # every step through the window, then a couple later marks
        snap_iters = list(range(0, min(n_steps, 8) + 1))
        if n_steps > 8:
            snap_iters += [min(n_steps, 12), n_steps]
        snap_iters = sorted(set(snap_iters))
        tag_suffix = "_early"
    else:
        w_W = 0.15
        axis_mix = 0.25
        frame_mix = 0.35
        cfl = 0.35
        snap_iters = [
            0,
            max(1, n_steps // 8),
            max(1, n_steps // 4),
            n_steps // 2,
            n_steps,
        ]
        tag_suffix = ""
    x1, M1, hist, snaps = block_optimize(
        x0,
        n_steps=n_steps,
        w_W=w_W,
        axis_mix=axis_mix,
        frame_mix=frame_mix,
        blend=blend,
        shorten=shorten,
        cfl=cfl,
        N=6,
        snapshot_iters=snap_iters,
    )
    M0 = init_ellipsoid(x0)
    tag = name + tag_suffix

    fig = plt.figure(figsize=(11, 4.5))
    for col, (title, x, M) in enumerate(
        [("before", x0, M0), (f"after {n_steps}", x1, M1)]
    ):
        ax = fig.add_subplot(1, 3, col + 1, projection="3d")
        for seg in _principal_ellipse_wires(M):
            ax.plot(
                seg[:, 0],
                seg[:, 1],
                seg[:, 2],
                color="0.55",
                lw=0.9,
                alpha=0.55,
            )
        for arc in _sample_local_lox_arcs(x, M, stride=max(6, len(x) // 8)):
            ax.plot(arc[:, 0], arc[:, 1], arc[:, 2], "C0-", lw=1.0, alpha=0.75)
        xx = np.vstack([x, x[:1]])
        ax.plot(xx[:, 0], xx[:, 1], xx[:, 2], "C3-", lw=1.8, label="curve")
        ax.set_title(
            f"{title}\nW={roundness_W(M.axes):.3f} circ={_circularity(x):.3f} "
            f"hf={_roughness(x):.3f}",
            fontsize=9,
        )
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])

    ax = fig.add_subplot(1, 3, 3)
    it = [h["iter"] for h in hist]
    ax.plot(it, [h["W"] for h in hist], "C0-o", ms=3, label="W(axes)")
    ax.plot(it, [h["circ"] for h in hist], "C3-o", ms=3, label="circ")
    ax.plot(it, [h.get("hf", 0) for h in hist], "C2-o", ms=3, label="hf")
    ax.set_xlabel("block iter")
    ax.legend(fontsize=8)
    ax.set_title("W / circ / roughness", fontsize=9)

    fig.suptitle(
        f"Local loxodromes on shared ellipsoid (PCA) — {tag}",
        fontsize=11,
    )
    path = os.path.join(out_dir, f"{tag}_ellipsoid_lox_sheet.png")
    fig.tight_layout()
    fig.savefig(path, dpi=130, bbox_inches="tight")
    plt.close(fig)

    n_snap = len(snaps)
    fig2 = plt.figure(figsize=(3.0 * max(n_snap, 1), 6.2))
    extent = max(
        float(np.max(np.linalg.norm(y - y.mean(0), axis=1))) for _, y, _ in snaps
    )
    kref = float(np.percentile(_discrete_kappa(snaps[0][1]), 95)) + 1e-9
    for col, (it_s, y, M) in enumerate(snaps):
        ax = fig2.add_subplot(2, n_snap, col + 1, projection="3d")
        for seg in _principal_ellipse_wires(M, n=48):
            ax.plot(seg[:, 0], seg[:, 1], seg[:, 2], color="0.7", lw=0.5, alpha=0.55)
        kap = _discrete_kappa(y)
        for i in range(len(y)):
            c = plt.cm.viridis(0.1 + 0.85 * min(kap[i] / kref, 1.0))
            ax.plot(
                [y[i, 0], y[(i + 1) % len(y), 0]],
                [y[i, 1], y[(i + 1) % len(y), 1]],
                [y[i, 2], y[(i + 1) % len(y), 2]],
                color=c,
                lw=2.0,
            )
        cen = snaps[0][1].mean(axis=0)
        m = 1.25 * extent
        ax.set_xlim(cen[0] - m, cen[0] + m)
        ax.set_ylim(cen[1] - m, cen[1] + m)
        ax.set_zlim(cen[2] - m, cen[2] + m)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])
        hrow = min(hist, key=lambda h: abs(int(h["iter"]) - it_s))
        ax.set_title(
            f"t={it_s}\nW={hrow['W']:.3f} circ={hrow['circ']:.3f}\n"
            f"hf={hrow.get('hf', 0):.3f} L={hrow['length']:.2f}",
            fontsize=8,
        )

        ax2 = fig2.add_subplot(2, n_snap, n_snap + col + 1)
        ax2.plot(kap, "C0-", lw=1.0)
        ax2.set_ylim(0, 1.05 * max(float(np.max(kap)), kref * 0.25, 1e-9))
        ax2.set_xlabel("vertex", fontsize=7)
        ax2.set_ylabel("κ", fontsize=7)
        ax2.tick_params(labelsize=7)
        ax2.set_title(f"κ @ t={it_s}", fontsize=8)

    fig2.suptitle(
        f"Ellipsoid + local loxodrome Galerkin — {tag} progression",
        fontsize=11,
    )
    progress = os.path.join(out_dir, f"{tag}_ellipsoid_lox_progress_sheet.png")
    fig2.tight_layout()
    fig2.savefig(progress, dpi=130, bbox_inches="tight")
    plt.close(fig2)

    rows = [
        f"# {tag}: shared ellipsoid + *local* loxodrome Galerkin",
        "",
        "Grey = parent principal ellipses. Blue = sample local charts.",
        "Step B: project to M, strided FE loxodromes (λ-unwrap, C¹ PoU),",
        "tangential pull, equal-arc resample; soft length floor ≈ 2πR.",
        "Step A: PCA frame + diagonal axes + W; normals frozen; R0 gauge held.",
        f"blend={blend:g} shorten={shorten:g} cfl={cfl:g} w_W={w_W:g} "
        f"axis_mix={axis_mix:g} steps={n_steps}"
        + (" (early window)" if early else ""),
        f"W {hist[0]['W']:.4f}→{hist[-1]['W']:.4f}  "
        f"circ {hist[0]['circ']:.4f}→{hist[-1]['circ']:.4f}  "
        f"hf {hist[0].get('hf', 0):.4f}→{hist[-1].get('hf', 0):.4f}  "
        f"L {hist[0]['length']:.3f}→{hist[-1]['length']:.3f}",
        "",
        "| t | W | A | B | C | circ | L | hf | rms |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for h in hist[:: max(1, len(hist) // 8)]:
        rows.append(
            f"| {int(h['iter'])} | {h['W']:.4f} | {h.get('A', 0):.3f} | "
            f"{h.get('B', 0):.3f} | {h.get('C', 0):.3f} | {h['circ']:.4f} | "
            f"{h['length']:.3f} | {h.get('hf', 0):.4f} | "
            f"{h.get('rms_med', float('nan')):.3e} |"
        )
    open(os.path.join(out_dir, f"{tag}_ellipsoid_lox_README.md"), "w").write(
        "\n".join(rows) + "\n"
    )
    np.savetxt(os.path.join(out_dir, f"{tag}_ellipsoid_lox_before.xyz"), x0)
    np.savetxt(os.path.join(out_dir, f"{tag}_ellipsoid_lox_after.xyz"), x1)
    print(
        f"  {tag}: W {hist[0]['W']:.4f}→{hist[-1]['W']:.4f}  "
        f"circ {hist[0]['circ']:.4f}→{hist[-1]['circ']:.4f}  "
        f"hf {hist[0].get('hf', 0):.4f}→{hist[-1].get('hf', 0):.4f}  "
        f"L {hist[0]['length']:.3f}→{hist[-1]['length']:.3f}"
    )
    print(f"  wrote {path}")
    print(f"  wrote {progress}")
    _ = n_out_hint
    return path


def write_stadium_sheet(
    out_dir: str, *, n_steps: int = 20, early: bool = False, blend: float = 0.5
) -> str:
    return write_ellipsoid_lox_sheet(
        out_dir,
        name="stadium",
        seed=stadium_seed(),
        n_steps=n_steps,
        early=early,
        blend=blend,
    )


def write_braid_sheets(
    out_dir: str,
    *,
    names: tuple[str, ...] = ("3_1", "4_1", "5_2"),
    n_steps: int = 24,
    n_out: int = 64,
    early: bool = False,
    blend: float = 0.5,
) -> list[str]:
    paths = []
    for name in names:
        seed = braid_seed(name, n_out=n_out)
        tag = f"braid_{name}"
        paths.append(
            write_ellipsoid_lox_sheet(
                out_dir,
                name=tag,
                seed=seed,
                n_steps=n_steps,
                early=early,
                blend=blend,
            )
        )
    return paths


def main() -> None:
    ap = argparse.ArgumentParser(
        description="PCA ellipsoid + local loxodrome Galerkin (primary unknot path)"
    )
    ap.add_argument("--probes", action="store_true", help="unit Jac/Φ + short stadium smoke")
    ap.add_argument("--stadium", action="store_true", help="stadium sheet + progression")
    ap.add_argument(
        "--braids",
        action="store_true",
        help="windychien 3_1, 4_1, 5_2 sheets + progression",
    )
    ap.add_argument(
        "--braid",
        default="",
        help="single windychien braid name (e.g. 3_1)",
    )
    ap.add_argument(
        "--early",
        action="store_true",
        help="short step + dense snapshots at the start of the run",
    )
    ap.add_argument("--steps", type=int, default=20)
    ap.add_argument("--blend", type=float, default=0.5, help="tangential chart step")
    ap.add_argument("--n", type=int, default=64, help="resample count for braid seeds")
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    out = args.out or str(ROOT / "build/ellipsoid_lox_frames")
    if args.early and args.steps == 20:
        args.steps = 12  # early window default

    def run_unit_probes() -> None:
        probe_jac_fd()
        probe_phi_sphere()
        probe_roundness()
        print("ellipsoid_loxodrome unit probes: ok")

    if args.braids or args.braid:
        names = (args.braid,) if args.braid else ("3_1", "4_1", "5_2")
        write_braid_sheets(
            out,
            names=names,
            n_steps=args.steps,
            n_out=args.n,
            early=args.early,
            blend=args.blend,
        )
        return
    if args.early:
        # short-step contact sheets for the beginning of the run
        run_unit_probes()
        write_stadium_sheet(
            out, n_steps=args.steps, early=True, blend=args.blend
        )
        write_braid_sheets(
            out,
            n_steps=args.steps,
            n_out=args.n,
            early=True,
            blend=args.blend,
        )
        return
    if args.stadium:
        run_unit_probes()
        write_stadium_sheet(
            out, n_steps=args.steps, early=False, blend=args.blend
        )
        return
    # default / --probes: fast units + one short block smoke
    run_unit_probes()
    probe_stadium_block()


if __name__ == "__main__":
    main()
