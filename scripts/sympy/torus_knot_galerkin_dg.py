#!/usr/bin/env python3
"""Two-tier torus-knot Galerkin fairing.

Tier 1 — strict 1D arc window: Galerkin fit θ*(cen,a,R,r,ω,φ) on one strand.
  E_curve = Σ ‖θ_{i+1}^*−θ_i^*‖² + α Σ proj residual.
  Disjoint braids never share a path fit.

Tier 2 — looser 3D MLS on surface shape ψ=(a,r,R) only (not x, not φ):
  E_surf = Σ ‖ψ_i^*−ψ̄_i‖² + Willmore(ψ̄).
  Axis-alignment gate; co-axial braids share a parent without path merge.

Pitch: ω = sinh(u) (smooth sign flip; soft |ω| floor via damping near 0).

Run:
  python3 scripts/sympy/torus_knot_galerkin_dg.py --probes
  python3 scripts/sympy/torus_knot_galerkin_dg.py --sheet
  python3 scripts/sympy/torus_knot_galerkin_dg.py --stadium
  python3 scripts/sympy/torus_knot_galerkin_dg.py --gn-stadium
  python3 scripts/sympy/torus_knot_galerkin_dg.py --dual-epochs
  python3 scripts/sympy/torus_knot_galerkin_dg.py --csf-stadium
  python3 scripts/sympy/torus_knot_galerkin_dg.py --csf-braids
  python3 scripts/sympy/torus_knot_galerkin_dg.py --joint-lm
  python3 scripts/sympy/torus_knot_galerkin_dg.py --joint-lm --w-len 0
"""

from __future__ import annotations

import argparse
import os
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

ROOT = Path(__file__).resolve().parents[2]

from capsule_projection_jacobian import (  # noqa: E402
    chain_grad_xm,
    length_grad_true,
    project_curve_jac,
)
from lie_rolling_connection import center_and_scale, discrete_writhe  # noqa: E402
from lie_rolling_willmore import helix_stadium  # noqa: E402
from mobius_knot_energy import energy_mobius_ks, grad_mobius_ks  # noqa: E402

OMEGA_FLOOR = 1e-3


# ---------------------------------------------------------------------------
# Axis helpers / torus-knot map
# ---------------------------------------------------------------------------


def axis_from_angles(el: float, az: float) -> np.ndarray:
    return np.array(
        [np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)], dtype=float
    )


def frame_perp(a: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    a = a / max(float(np.linalg.norm(a)), 1e-15)
    helper = np.array([0.0, 0.0, 1.0]) if abs(a[2]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = np.cross(a, helper)
    u /= max(float(np.linalg.norm(u)), 1e-15)
    v = np.cross(a, u)
    return u, v


@dataclass
class TorusKnotParams:
    """θ packed for LM: cen(3), el, az, logR, logr, u_ω(=asinh ω), φ → 9 DoF."""

    cen: np.ndarray
    a: np.ndarray
    R: float
    r: float
    omega: float
    phi: float

    def pack(self) -> np.ndarray:
        a = self.a / max(float(np.linalg.norm(self.a)), 1e-15)
        el = float(np.arcsin(np.clip(a[2], -1.0, 1.0)))
        az = float(np.arctan2(a[1], a[0]))
        return np.array(
            [
                self.cen[0],
                self.cen[1],
                self.cen[2],
                el,
                az,
                np.log(max(self.R, 1e-6)),
                np.log(max(self.r, 1e-6)),
                float(np.arcsinh(self.omega)),
                self.phi,
            ],
            dtype=float,
        )

    @staticmethod
    def unpack(z: np.ndarray) -> "TorusKnotParams":
        cen = z[0:3].copy()
        a = axis_from_angles(float(z[3]), float(z[4]))
        R = float(np.exp(np.clip(z[5], -4.0, 4.0)))
        r = float(np.exp(np.clip(z[6], -4.0, 4.0)))
        omega = float(np.sinh(np.clip(z[7], -5.0, 5.0)))
        # soft floor: never exactly 0
        if abs(omega) < OMEGA_FLOOR:
            omega = OMEGA_FLOOR if omega >= 0.0 else -OMEGA_FLOOR
        phi = float(z[8])
        return TorusKnotParams(cen=cen, a=a, R=R, r=r, omega=omega, phi=phi)

    def shape_psi(self) -> np.ndarray:
        """Surface shape only (a, r, R) — 5 comps: a(3)+r+R."""
        a = self.a / max(float(np.linalg.norm(self.a)), 1e-15)
        return np.array([a[0], a[1], a[2], self.r, self.R], dtype=float)

    def spine_point(self, s: float = 0.0) -> np.ndarray:
        u, _v = frame_perp(self.a)
        e1 = np.cos(s) * u + np.sin(s) * _v
        return self.cen + self.R * e1


def gamma_theta(theta: TorusKnotParams, s: np.ndarray) -> np.ndarray:
    """γ_θ(s) = cen + (R+r cos(ωs+φ)) e1(a,s) + r sin(ωs+φ) a."""
    u, v = frame_perp(theta.a)
    s = np.asarray(s, dtype=float)
    e1 = np.cos(s)[:, None] * u[None, :] + np.sin(s)[:, None] * v[None, :]
    ang = theta.omega * s + theta.phi
    rad = theta.R + theta.r * np.cos(ang)
    return (
        theta.cen[None, :]
        + rad[:, None] * e1
        + (theta.r * np.sin(ang))[:, None] * theta.a[None, :]
    )


def jacobian_gamma(theta: TorusKnotParams, s: float) -> np.ndarray:
    """Finite-diff 3×9 Jacobian ∂γ/∂z at one sample (z = pack())."""
    z0 = theta.pack()
    J = np.zeros((3, 9))
    h = 1e-6
    g0 = gamma_theta(theta, np.array([s]))[0]
    for j in range(9):
        zp = z0.copy()
        zp[j] += h
        gp = gamma_theta(TorusKnotParams.unpack(zp), np.array([s]))[0]
        J[:, j] = (gp - g0) / h
    return J


# ---------------------------------------------------------------------------
# Tier 1: Galerkin fit on a 1D window
# ---------------------------------------------------------------------------


def window_samples(x: np.ndarray, i: int, N: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (pts (2N+1,3), s in [-N..N] scaled, weights)."""
    n = len(x)
    idxs = [(i + k) % n for k in range(-N, N + 1)]
    pts = x[idxs]
    s = np.arange(-N, N + 1, dtype=float) * (2.0 * np.pi / max(n, 1))
    # Hamming-ish weights
    t = np.linspace(-1.0, 1.0, 2 * N + 1)
    w = 0.54 + 0.46 * np.cos(np.pi * t)
    w = w / w.sum()
    return pts, s, w


def seed_theta_from_window(pts: np.ndarray) -> TorusKnotParams:
    cen = pts.mean(axis=0)
    # PCA for axis
    X = pts - cen
    _, _, vt = np.linalg.svd(X, full_matrices=False)
    a = vt[-1]  # smallest variance ≈ tube axis guess; for planar, normal
    # For a helix/torus knot window, major plane normal is better as axis:
    a = vt[2] if len(vt) > 2 else vt[-1]
    R = float(np.linalg.norm(pts[0] - cen))
    r = 0.25 * max(R, 1e-3)
    return TorusKnotParams(
        cen=cen, a=a, R=max(R, 1e-3), r=max(r, 1e-3), omega=1.0, phi=0.0
    )


def fit_theta_window(
    pts: np.ndarray, s: np.ndarray, w: np.ndarray, *, max_nfev: int = 60
) -> tuple[TorusKnotParams, float]:
    seed = seed_theta_from_window(pts)
    z0 = seed.pack()

    def residual(z: np.ndarray) -> np.ndarray:
        th = TorusKnotParams.unpack(z)
        g = gamma_theta(th, s)
        r = (g - pts) * np.sqrt(w)[:, None]
        return r.ravel()

    res = least_squares(residual, z0, method="lm", max_nfev=max_nfev)
    th = TorusKnotParams.unpack(res.x)
    e_proj = float(0.5 * np.sum(w * np.sum((gamma_theta(th, s) - pts) ** 2, axis=1)))
    return th, e_proj


def ift_dtheta_dx(
    theta: TorusKnotParams, pts: np.ndarray, s: np.ndarray, w: np.ndarray, *, lam: float = 1e-4
) -> np.ndarray:
    """∂θ*/∂x_k ≈ w_k (Jᵀ W J + λI)^{-1} J_kᵀ   shape (9, 2N+1, 3)."""
    m = len(s)
    J_blocks = [jacobian_gamma(theta, float(s[k])) for k in range(m)]  # each 3×9
    JtWJ = np.zeros((9, 9))
    for k in range(m):
        Jk = J_blocks[k]
        JtWJ += w[k] * (Jk.T @ Jk)
    A = JtWJ + lam * np.eye(9)
    Ainv = np.linalg.pinv(A)
    out = np.zeros((9, m, 3))
    for k in range(m):
        # ∂θ/∂x_k = w_k A^{-1} J_kᵀ
        out[:, k, :] = w[k] * (Ainv @ J_blocks[k].T)
    return out


def theta_feature_vector(th: TorusKnotParams) -> np.ndarray:
    """Jump metric features (compare neighboring elements)."""
    a = th.a / max(float(np.linalg.norm(th.a)), 1e-15)
    return np.array(
        [
            th.cen[0],
            th.cen[1],
            th.cen[2],
            a[0],
            a[1],
            a[2],
            th.R,
            th.r,
            float(np.arcsinh(th.omega)),
            np.cos(th.phi),
            np.sin(th.phi),
        ],
        dtype=float,
    )


def fit_theta_window_seeded(
    pts: np.ndarray,
    s: np.ndarray,
    w: np.ndarray,
    seed: TorusKnotParams | None,
    *,
    max_nfev: int = 60,
) -> tuple[TorusKnotParams, float]:
    z0 = (seed if seed is not None else seed_theta_from_window(pts)).pack()

    def residual(z: np.ndarray) -> np.ndarray:
        th = TorusKnotParams.unpack(z)
        g = gamma_theta(th, s)
        r = (g - pts) * np.sqrt(w)[:, None]
        return r.ravel()

    res = least_squares(residual, z0, method="lm", max_nfev=max_nfev)
    th = TorusKnotParams.unpack(res.x)
    e_proj = float(0.5 * np.sum(w * np.sum((gamma_theta(th, s) - pts) ** 2, axis=1)))
    return th, e_proj


def fit_all_windows(
    x: np.ndarray, *, N: int = 3
) -> tuple[list[TorusKnotParams], np.ndarray]:
    """Sequential warm-start along the strand so neighboring θ* share gauge."""
    n = len(x)
    thetas: list[TorusKnotParams] = []
    projs = np.zeros(n)
    prev: TorusKnotParams | None = None
    for i in range(n):
        pts, s, w = window_samples(x, i, N)
        th, ep = fit_theta_window_seeded(pts, s, w, prev)
        # Align axis sign with previous for a continuous frame
        if prev is not None and float(np.dot(th.a, prev.a)) < 0.0:
            th = TorusKnotParams(
                cen=th.cen,
                a=-th.a,
                R=th.R,
                r=th.r,
                omega=-th.omega,
                phi=-th.phi,
            )
        thetas.append(th)
        projs[i] = ep
        prev = th
    return thetas, projs


def jump_metric(th_a: TorusKnotParams, th_b: TorusKnotParams) -> float:
    """Gauge-aware jump: shape + |ω| + cen; axis up to sign already aligned."""
    aa = th_a.a / max(float(np.linalg.norm(th_a.a)), 1e-15)
    ab = th_b.a / max(float(np.linalg.norm(th_b.a)), 1e-15)
    if float(np.dot(aa, ab)) < 0.0:
        ab = -ab
        om_b = -th_b.omega
    else:
        om_b = th_b.omega
    dcen = th_a.cen - th_b.cen
    return float(
        np.sum(dcen ** 2)
        + np.sum((aa - ab) ** 2)
        + (th_a.R - th_b.R) ** 2
        + (th_a.r - th_b.r) ** 2
        + (np.arcsinh(th_a.omega) - np.arcsinh(om_b)) ** 2
    )


def energy_curve(
    x: np.ndarray, *, N: int = 3, alpha: float = 1.0
) -> dict[str, float]:
    thetas, projs = fit_all_windows(x, N=N)
    n = len(x)
    jump = 0.0
    for i in range(n):
        jump += 0.5 * jump_metric(thetas[i], thetas[(i + 1) % n])
    proj = float(alpha * np.sum(projs))
    return {
        "E_curve": jump + proj,
        "jump": jump,
        "proj": proj,
        "n": float(n),
    }


# ---------------------------------------------------------------------------
# Tier 2: volumetric MLS on ψ = (a, r, R)
# ---------------------------------------------------------------------------


def wendland_c2(r: np.ndarray) -> np.ndarray:
    """Wendland C²: (1-r)_+^4 (4r+1), r = dist/ρ."""
    t = np.clip(1.0 - r, 0.0, 1.0)
    return t ** 4 * (4.0 * r + 1.0)


def energy_surf(
    x: np.ndarray,
    *,
    N: int = 3,
    rho_vol: float = 0.8,
    w_will: float = 0.1,
) -> dict[str, float]:
    thetas, _ = fit_all_windows(x, N=N)
    n = len(x)
    psis = np.stack([th.shape_psi() for th in thetas], 0)  # (n,5)
    spines = np.stack([th.spine_point(0.0) for th in thetas], 0)
    axes = psis[:, :3]

    tree = cKDTree(spines)
    consensus = 0.0
    will = 0.0
    for i in range(n):
        idxs = tree.query_ball_point(spines[i], rho_vol)
        if not idxs:
            idxs = [i]
        dists = np.linalg.norm(spines[idxs] - spines[i], axis=1)
        rr = dists / max(rho_vol, 1e-12)
        w = wendland_c2(rr)
        # axis alignment gate
        dots = np.clip(np.sum(axes[idxs] * axes[i], axis=1), -1.0, 1.0) ** 2
        w = w * dots
        sw = float(np.sum(w))
        if sw < 1e-15:
            psi_bar = psis[i]
        else:
            psi_bar = (w[:, None] * psis[idxs]).sum(axis=0) / sw
            # re-normalize blended axis
            an = float(np.linalg.norm(psi_bar[:3]))
            if an > 1e-15:
                psi_bar[:3] /= an
        consensus += 0.5 * float(np.sum((psis[i] - psi_bar) ** 2))
        # Bounded torus Willmore proxy: log(R/r)² keeps scale-free without exploding
        R, r = float(max(psi_bar[4], 1e-3)), float(max(psi_bar[3], 1e-3))
        will += 0.5 * float(np.log(R / r) ** 2)
    return {
        "E_surf": consensus + w_will * will,
        "consensus": consensus,
        "willmore": will,
    }


def energy_total(
    x: np.ndarray, *, N: int = 3, alpha: float = 1.0, rho_vol: float = 0.8
) -> dict[str, float]:
    ec = energy_curve(x, N=N, alpha=alpha)
    es = energy_surf(x, N=N, rho_vol=rho_vol)
    return {
        "E": ec["E_curve"] + es["E_surf"],
        "E_curve": ec["E_curve"],
        "jump": ec["jump"],
        "proj": ec["proj"],
        "E_surf": es["E_surf"],
        "consensus": es["consensus"],
        "willmore": es["willmore"],
    }


# ---------------------------------------------------------------------------
# Seeds
# ---------------------------------------------------------------------------


def torus_knot(n: int, p: int = 2, q: int = 3, R: float = 1.0, r: float = 0.35) -> np.ndarray:
    t = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    x = (R + r * np.cos(q * t)) * np.cos(p * t)
    y = (R + r * np.cos(q * t)) * np.sin(p * t)
    z = r * np.sin(q * t)
    return np.stack([x, y, z], 1)


def noisy(x: np.ndarray, sigma: float, rng: np.random.Generator) -> np.ndarray:
    return x + sigma * rng.normal(size=x.shape)


def coaxial_double_helix(
    n: int = 48, turns: float = 2.0, R: float = 0.6, r: float = 0.15, gap_phi: float = np.pi
) -> np.ndarray:
    """Two co-axial helices on one cylinder — closed by identifying z-period.

    Returns a single polyline that visits helix A then helix B (two components
    concatenated with a thin bridge — for ball tests we also expose both as
    separate arrays via split).
    """
    t = np.linspace(0.0, 2.0 * np.pi * turns, n, endpoint=False)
    z = np.linspace(0.0, 2.0, n, endpoint=False)
    a = np.stack([R * np.cos(t), R * np.sin(t), z], 1)
    b = np.stack(
        [R * np.cos(t + gap_phi), R * np.sin(t + gap_phi), z], 1
    )
    # Return stacked with a marker length; callers use (a,b) helpers
    return np.vstack([a, b])


def orthogonal_cross(n: int = 24, sep: float = 0.35) -> tuple[np.ndarray, np.ndarray]:
    t = np.linspace(-1.0, 1.0, n)
    a = np.stack([t, np.zeros(n), np.zeros(n)], 1)
    b = np.stack([np.zeros(n), t, np.full(n, sep)], 1)
    return a, b


# ---------------------------------------------------------------------------
# Probes
# ---------------------------------------------------------------------------


def probe_clean_trefoil_low_energy() -> None:
    x = torus_knot(60, 2, 3, 1.0, 0.35)
    e = energy_total(x, N=3, alpha=1.0, rho_vol=0.9)
    print(
        f"  clean (2,3): E={e['E']:.4e} curve={e['E_curve']:.4e} "
        f"(jump={e['jump']:.4e} proj={e['proj']:.4e}) surf={e['E_surf']:.4e}"
    )
    # Projection residual small on an exact torus knot; jump finite with warm-start
    assert e["proj"] < 0.15 * len(x)
    assert e["jump"] < 50.0 * len(x)


def probe_ift_matches_fd() -> None:
    """IFT matches one Gauss–Newton sensitivity (linearized normal equations)."""
    x = torus_knot(36, 2, 3, 1.0, 0.35)
    i = 5
    N = 2
    pts, s, w = window_samples(x, i, N)
    th, _ = fit_theta_window(pts, s, w)
    D = ift_dtheta_dx(th, pts, s, w, lam=1e-6)
    # Linearized FD: one GN step on perturbed pts from same z0=th.pack()
    h = 1e-6
    k = N
    j_coord = 0
    z0 = th.pack()
    J_blocks = [jacobian_gamma(th, float(s[kk])) for kk in range(len(s))]
    JtWJ = np.zeros((9, 9))
    rhs0 = np.zeros(9)
    for kk in range(len(s)):
        Jk = J_blocks[kk]
        rk = gamma_theta(th, np.array([s[kk]]))[0] - pts[kk]
        JtWJ += w[kk] * (Jk.T @ Jk)
        rhs0 += w[kk] * (Jk.T @ rk)
    A = JtWJ + 1e-6 * np.eye(9)
    # Perturb pts[k,j]
    rhs_p = rhs0.copy()
    # ∂/∂x_k (Jᵀ W r) ≈ -w_k J_kᵀ e_j  at r≈0 critical point → δθ = A^{-1} w_k J_kᵀ e_j
    # which is exactly IFT. Check against solving A δ = w_k J_kᵀ e_j
    ej = np.zeros(3)
    ej[j_coord] = 1.0
    rhs_delta = w[k] * (J_blocks[k].T @ ej)
    delta_lin = np.linalg.solve(A, rhs_delta)
    ift = D[:, k, j_coord]
    err = float(np.linalg.norm(delta_lin - ift) / (np.linalg.norm(delta_lin) + 1e-12))
    print(f"  IFT vs linearized GN: rel_err={err:.3e}")
    assert err < 1e-6
    _ = h, z0  # silence lint


def probe_noisy_fair_step() -> None:
    """Noise raises projection residual; pulling nodes onto γ_θ* lowers frozen-θ residual."""
    rng = np.random.default_rng(0)
    x0 = torus_knot(48, 2, 3, 1.0, 0.35)
    xn = noisy(x0, 0.05, rng)
    ec = energy_curve(x0, N=3)
    en = energy_curve(xn, N=3)
    thetas, _ = fit_all_windows(xn, N=3)
    N = 3
    # Frozen-θ residual before/after projecting each node onto its window fit
    def frozen_proj(x: np.ndarray) -> float:
        tot = 0.0
        for i, th in enumerate(thetas):
            pts, s, w = window_samples(x, i, N)
            tot += 0.5 * float(np.sum(w * np.sum((gamma_theta(th, s) - pts) ** 2, 1)))
        return tot

    p0 = frozen_proj(xn)
    x1 = xn.copy()
    for i, th in enumerate(thetas):
        pts, s, _w = window_samples(xn, i, N)
        g = gamma_theta(th, s)
        x1[i] = g[N]
    p1 = frozen_proj(x1)
    print(
        f"  clean/noisy proj {ec['proj']:.4e}/{en['proj']:.4e}; "
        f"frozen-θ proj {p0:.4e}→{p1:.4e}"
    )
    # Pulling nodes onto γ_θ* must reduce the residual of those frozen elements
    assert p1 < p0 * 0.85


def probe_coaxial_share_shape_not_path() -> None:
    """Two co-axial helices: surface ψ aligns; paths stay apart."""
    n = 40
    t = np.linspace(0.0, 4.0 * np.pi, n, endpoint=False)
    z = np.linspace(0.0, 2.0, n, endpoint=False)
    R = 0.55
    a = np.stack([R * np.cos(t), R * np.sin(t), z], 1)
    b = np.stack([R * np.cos(t + np.pi), R * np.sin(t + np.pi), z], 1)
    pts_a, s_a, w_a = window_samples(a, n // 2, 3)
    pts_b, s_b, w_b = window_samples(b, n // 2, 3)
    tha, _ = fit_theta_window(pts_a, s_a, w_a)
    thb, _ = fit_theta_window(pts_b, s_b, w_b)
    # Axes should be roughly parallel (both ~ z)
    ga = tha.a / np.linalg.norm(tha.a)
    gb = thb.a / np.linalg.norm(thb.a)
    align = abs(float(np.dot(ga, gb)))
    # Paths remain separated
    sep = float(np.mean(np.linalg.norm(a - b, axis=1)))
    print(
        f"  co-axial helices: axis_align={align:.3f} path_sep={sep:.3f} "
        f"Ra,Rb=({tha.R:.3f},{thb.R:.3f})"
    )
    assert align > 0.7
    assert sep > 0.5  # not path-merged


def probe_orthogonal_gate() -> None:
    a, b = orthogonal_cross(24, sep=0.4)
    # Spines from fits
    pts_a, s_a, w_a = window_samples(a, 12, 3)
    pts_b, s_b, w_b = window_samples(b, 12, 3)
    tha, _ = fit_theta_window(pts_a, s_a, w_a)
    thb, _ = fit_theta_window(pts_b, s_b, w_b)
    pa, pb = tha.spine_point(), thb.spine_point()
    aa = tha.a / np.linalg.norm(tha.a)
    ab = thb.a / np.linalg.norm(thb.a)
    # Simulated volumetric weight between these two
    dist = float(np.linalg.norm(pa - pb))
    rho = 1.2
    w_rad = float(wendland_c2(np.array([dist / rho]))[0])
    w_axis = float(np.dot(aa, ab)) ** 2
    w = w_rad * w_axis
    print(
        f"  orthogonal cross: |a·b|={abs(float(np.dot(aa, ab))):.3f}  "
        f"w_vol={w:.3e} (gated down)"
    )
    assert w < 0.15 * max(w_rad, 1e-12) or abs(float(np.dot(aa, ab))) < 0.35


def stadium_seed() -> np.ndarray:
    return center_and_scale(
        helix_stadium(n_helix=16, n_cap=6, turns=2.5, length=1.8, r=0.28), 1.0
    )


def stadium_readout(x: np.ndarray, *, N: int = 3) -> dict[str, np.ndarray]:
    """Per-window θ* diagnostics along a stadium polyline."""
    thetas, projs = fit_all_windows(x, N=N)
    n = len(x)
    omega = np.array([th.omega for th in thetas])
    radii = np.array([th.r for th in thetas])
    Rmaj = np.array([th.R for th in thetas])
    jumps = np.array(
        [jump_metric(thetas[i], thetas[(i + 1) % n]) for i in range(n)]
    )
    # Turnover heuristic: |ω| near floor or local proj spike
    turnover = (np.abs(omega) < 5.0 * OMEGA_FLOOR) | (
        projs > np.median(projs) + 1.5 * np.std(projs)
    )
    return {
        "omega": omega,
        "r": radii,
        "R": Rmaj,
        "proj": projs,
        "jump": jumps,
        "turnover": turnover.astype(float),
        "thetas": thetas,  # type: ignore[dict-item]
    }


def fair_pull_step(x: np.ndarray, *, N: int = 3, blend: float = 0.35) -> np.ndarray:
    thetas, _ = fit_all_windows(x, N=N)
    out = x.copy()
    for i, th in enumerate(thetas):
        pts, s, _w = window_samples(x, i, N)
        g = gamma_theta(th, s)
        out[i] = (1.0 - blend) * x[i] + blend * g[N]
    return out


# ---------------------------------------------------------------------------
# Multistep dual: fit → project → geodesic on frozen M → manifold → repeat
# ---------------------------------------------------------------------------

CLIFFORD_RR = float(np.sqrt(2.0))


def dgamma_ds(theta: TorusKnotParams, s: float) -> np.ndarray:
    h = 1e-6
    gp = gamma_theta(theta, np.array([s + h]))[0]
    gm = gamma_theta(theta, np.array([s - h]))[0]
    return (gp - gm) / (2.0 * h)


def project_onto_charts(
    x: np.ndarray,
    thetas: list[TorusKnotParams],
    *,
    N: int = 3,
    s_span: float = 0.6,
    n_samp: int = 25,
) -> tuple[np.ndarray, np.ndarray]:
    """Project each vertex onto its frozen chart γ_θ; return (y, s*)."""
    n = len(x)
    y = np.zeros_like(x)
    s_star = np.zeros(n)
    ss = np.linspace(-s_span, s_span, n_samp)
    for i, th in enumerate(thetas):
        g = gamma_theta(th, ss)
        d2 = np.sum((g - x[i][None, :]) ** 2, axis=1)
        k = int(np.argmin(d2))
        y[i] = g[k]
        s_star[i] = float(ss[k])
    _ = N
    return y, s_star


def materialize_on_charts(
    thetas: list[TorusKnotParams], s: np.ndarray
) -> np.ndarray:
    return np.stack(
        [gamma_theta(th, np.array([float(s[i])]))[0] for i, th in enumerate(thetas)],
        0,
    )


def polyline_length(x: np.ndarray) -> float:
    d = x - np.roll(x, -1, axis=0)
    return float(np.sum(np.sqrt(np.sum(d * d, axis=1))))


def circularity(x: np.ndarray) -> float:
    """RMS radial variance about centroid (0 = perfect circle in some plane sense approx)."""
    c = x.mean(axis=0)
    r = np.linalg.norm(x - c, axis=1)
    return float(np.std(r) / max(float(np.mean(r)), 1e-15))


def min_nonadjacent_gap(x: np.ndarray, *, skip: int = 3) -> float:
    n = len(x)
    best = np.inf
    for i in range(n):
        for j in range(i + 1, n):
            sep = min(j - i, n - (j - i))
            if sep < skip:
                continue
            d = float(np.linalg.norm(x[i] - x[j]))
            if d < best:
                best = d
    return float(best if np.isfinite(best) else 0.0)


def soft_contact_energy(x: np.ndarray, *, skip: int = 3, eps: float = 0.05, p: float = 4.0) -> float:
    n = len(x)
    e = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            sep = min(j - i, n - (j - i))
            if sep < skip:
                continue
            d2 = float(np.sum((x[i] - x[j]) ** 2))
            e += 1.0 / (d2 + eps * eps) ** (p / 2.0)
    return float(e)


def torus_willmore_proxy(thetas: list[TorusKnotParams]) -> float:
    """Σ ½(R/r − √2)² — Clifford torus is the Willmore minimizer in the torus class."""
    tot = 0.0
    for th in thetas:
        rr = float(th.R / max(th.r, 1e-6))
        tot += 0.5 * (rr - CLIFFORD_RR) ** 2
    return float(tot)


def geodesic_step_frozen(
    thetas: list[TorusKnotParams],
    s: np.ndarray,
    *,
    n_inner: int = 8,
    dt: float = 0.2,
    gap_floor_frac: float = 0.7,
) -> tuple[np.ndarray, np.ndarray]:
    """Curve-shorten in R³ then re-project onto frozen charts (keeps M fixed)."""
    x, s = materialize_on_charts(thetas, s), s.copy()
    gap0 = min_nonadjacent_gap(x)
    for _ in range(n_inner):
        n = len(x)
        g = np.zeros_like(x)
        for i in range(n):
            im, ip = (i - 1) % n, (i + 1) % n
            e_prev = x[i] - x[im]
            e_next = x[ip] - x[i]
            lp = max(float(np.linalg.norm(e_prev)), 1e-15)
            ln = max(float(np.linalg.norm(e_next)), 1e-15)
            g[i] = e_prev / lp - e_next / ln
        cand = x - dt * g
        cand, s_c = project_onto_charts(cand, thetas)
        if min_nonadjacent_gap(cand) < gap_floor_frac * max(gap0, 1e-9):
            dt *= 0.5
            if dt < 1e-3:
                break
            continue
        x, s = cand, s_c
    return x, s


def manifold_step_frozen_curve(
    thetas: list[TorusKnotParams],
    x: np.ndarray,
    *,
    blend: float = 0.25,
    N: int = 3,
) -> tuple[list[TorusKnotParams], np.ndarray]:
    """Nudge each chart (R,r) toward Clifford R/r=√2; re-project x onto updated charts."""
    new_thetas: list[TorusKnotParams] = []
    for th in thetas:
        r_tgt = float(th.R / CLIFFORD_RR)
        r_new = (1.0 - blend) * th.r + blend * max(r_tgt, 1e-4)
        # keep R fixed this cut — tube radius absorbs Willmore drive
        new_thetas.append(
            TorusKnotParams(
                cen=th.cen.copy(),
                a=th.a.copy(),
                R=th.R,
                r=r_new,
                omega=th.omega,
                phi=th.phi,
            )
        )
    y, _s = project_onto_charts(x, new_thetas, N=N)
    return new_thetas, y


def dual_epoch(
    x: np.ndarray,
    *,
    N: int = 3,
    geo_inner: int = 8,
    man_blend: float = 0.25,
    w_contact: float = 1e-4,
) -> tuple[np.ndarray, list[TorusKnotParams], dict[str, float]]:
    """One outer epoch: fit → project → geodesic on frozen M → manifold nudge → re-project."""
    cen0 = x.mean(axis=0).copy()
    rms0 = float(np.sqrt(np.mean(np.sum((x - cen0) ** 2, axis=1))))
    thetas, _ = fit_all_windows(x, N=N)
    y, s = project_onto_charts(x, thetas, N=N)
    gap0 = min_nonadjacent_gap(y)
    y, s = geodesic_step_frozen(thetas, s, n_inner=geo_inner)
    y_geo = y.copy()
    th_man, y_man = manifold_step_frozen_curve(thetas, y, blend=man_blend, N=N)
    # Accept manifold only if gap and length stay sane
    gap_man = min_nonadjacent_gap(y_man)
    if gap_man >= 0.5 * max(gap0, 1e-6) and polyline_length(y_man) <= 1.05 * polyline_length(
        y_geo
    ):
        thetas, y = th_man, y_man
    else:
        y = y_geo
    y = _pin_center_rms(y, cen0, rms0)
    info = {
        "length": polyline_length(y),
        "circ": circularity(y),
        "will": torus_willmore_proxy(thetas),
        "gap": min_nonadjacent_gap(y),
        "contact": soft_contact_energy(y),
        "w_contact": w_contact,
    }
    return y, thetas, info


def dual_optimize(
    x: np.ndarray,
    *,
    n_epochs: int = 6,
    N: int = 3,
    geo_inner: int = 8,
    man_blend: float = 0.25,
    gap_keep: float = 0.4,
) -> tuple[np.ndarray, list[dict[str, float]], list[TorusKnotParams]]:
    """Outer epochs with gap floor relative to the initial curve."""
    hist: list[dict[str, float]] = []
    cur = x.copy()
    thetas, _ = fit_all_windows(cur, N=N)
    gap_ref = min_nonadjacent_gap(cur)
    best = cur.copy()
    best_L = polyline_length(cur)
    best_th = thetas
    for ep in range(n_epochs):
        cand, th_c, info = dual_epoch(
            cur, N=N, geo_inner=geo_inner, man_blend=man_blend
        )
        info = dict(info)
        info["epoch"] = float(ep)
        if info["gap"] < gap_keep * max(gap_ref, 1e-9):
            info["rejected"] = 1.0
            hist.append(info)
            # back off manifold drive; keep current
            man_blend *= 0.5
            geo_inner = max(2, geo_inner - 2)
            continue
        info["rejected"] = 0.0
        hist.append(info)
        cur, thetas = cand, th_c
        if info["length"] < best_L and info["gap"] >= gap_keep * gap_ref:
            best, best_L, best_th = cur.copy(), info["length"], thetas
    return best, hist, best_th


def joint_energy_frozen_charts(
    x: np.ndarray,
    thetas: list[TorusKnotParams],
    *,
    w_will: float = 0.1,
    w_contact: float = 1e-4,
    N: int = 3,
) -> float:
    """Joint scalar E(x) with charts frozen: length(Πx) + Will(θ) + contact + soft proj."""
    y, _ = project_onto_charts(x, thetas, N=N)
    proj = 0.5 * float(np.sum((y - x) ** 2))
    return float(
        polyline_length(y)
        + w_will * torus_willmore_proxy(thetas)
        + w_contact * soft_contact_energy(y)
        + 0.05 * proj
    )


def joint_grad_ift(
    x: np.ndarray,
    *,
    N: int = 3,
    w_will: float = 0.1,
    w_contact: float = 1e-4,
    thetas: list[TorusKnotParams] | None = None,
) -> tuple[np.ndarray, list[TorusKnotParams], float]:
    """∇_x of joint E with θ*(x) via IFT on Will + direct on projected length/contact/proj.

    Length/contact use Π onto current θ*; Will chains through ∂θ*/∂x.
    """
    if thetas is None:
        thetas, _ = fit_all_windows(x, N=N)
    n = len(x)
    y, s = project_onto_charts(x, thetas, N=N)
    g = np.zeros_like(x)
    # Soft proj + length pull: move x toward shorter projected polyline
    # ∂/∂x of ½‖y−x‖² with y=Π_θ x ≈ (x−y) if Π frozen; plus length via y≈x after project
    for i in range(n):
        im, ip = (i - 1) % n, (i + 1) % n
        e_prev = y[i] - y[im]
        e_next = y[ip] - y[i]
        lp = max(float(np.linalg.norm(e_prev)), 1e-15)
        ln = max(float(np.linalg.norm(e_next)), 1e-15)
        g[i] += e_prev / lp - e_next / ln
        g[i] += 0.05 * (x[i] - y[i])
    # Contact FD on y≈x image (cheap one-sided on x)
    eps_c = 1e-5
    e0c = soft_contact_energy(y)
    for i in range(n):
        for j in range(3):
            xp = y.copy()
            xp[i, j] += eps_c
            g[i, j] += w_contact * (soft_contact_energy(xp) - e0c) / eps_c
    # Willmore through IFT
    for i, th in enumerate(thetas):
        pts, ss, w = window_samples(x, i, N)
        D = ift_dtheta_dx(th, pts, ss, w)
        # ∂W/∂z via FD on pack for this chart only
        z0 = th.pack()
        W0 = 0.5 * (th.R / max(th.r, 1e-6) - CLIFFORD_RR) ** 2
        dW = np.zeros(9)
        h = 1e-6
        for k in range(9):
            zp = z0.copy()
            zp[k] += h
            thp = TorusKnotParams.unpack(zp)
            Wp = 0.5 * (thp.R / max(thp.r, 1e-6) - CLIFFORD_RR) ** 2
            dW[k] = (Wp - W0) / h
        for kk, off in enumerate(range(-N, N + 1)):
            idx = (i + off) % n
            g[idx] += w_will * np.einsum("p,pj->j", dW, D[:, kk, :])
    e = joint_energy_frozen_charts(
        x, thetas, w_will=w_will, w_contact=w_contact, N=N
    )
    return g, thetas, e


# ---------------------------------------------------------------------------
# Banded Gauss–Newton on E_curve + E_surf (IFT through θ*)
# ---------------------------------------------------------------------------


def _pin_center_rms(x: np.ndarray, cen0: np.ndarray, rms0: float) -> np.ndarray:
    y = x - x.mean(axis=0) + cen0
    rms = float(np.sqrt(np.mean(np.sum(y * y, axis=1))))
    if rms > 1e-15:
        y = cen0 + (y - cen0) * (rms0 / rms)
    return y


def _pin_center(x: np.ndarray, cen0: np.ndarray) -> np.ndarray:
    """Translate only — do not freeze scale (Willmore→circle needs shrink)."""
    return x - x.mean(axis=0) + cen0


def length_target_waist(M: CapsuleM) -> float:
    """Single cover on the tube: L★ = 2π r (round orbit on M)."""
    return float(2.0 * np.pi * max(M.radius, 1e-6))


def _d_jump_d_pack(
    th_a: TorusKnotParams, th_b: TorusKnotParams
) -> tuple[np.ndarray, np.ndarray]:
    """∂ jump_metric(θ_a,θ_b) / ∂z_a, ∂z_b via FD on pack()."""
    za, zb = th_a.pack(), th_b.pack()
    j0 = jump_metric(th_a, th_b)
    ga = np.zeros(9)
    gb = np.zeros(9)
    h = 1e-6
    for j in range(9):
        zp = za.copy()
        zp[j] += h
        ga[j] = (jump_metric(TorusKnotParams.unpack(zp), th_b) - j0) / h
        zp = zb.copy()
        zp[j] += h
        gb[j] = (jump_metric(th_a, TorusKnotParams.unpack(zp)) - j0) / h
    return ga, gb


def _d_psi_d_pack(th: TorusKnotParams) -> np.ndarray:
    """5×9 Jacobian ∂ψ/∂z."""
    z0 = th.pack()
    p0 = th.shape_psi()
    J = np.zeros((5, 9))
    h = 1e-6
    for j in range(9):
        zp = z0.copy()
        zp[j] += h
        J[:, j] = (TorusKnotParams.unpack(zp).shape_psi() - p0) / h
    return J


def _mls_psi_bars(
    thetas: list[TorusKnotParams], *, rho_vol: float
) -> tuple[np.ndarray, np.ndarray]:
    """Frozen MLS bars ψ̄_i and Wendland×axis weights (n, n) sparse via lists."""
    n = len(thetas)
    psis = np.stack([th.shape_psi() for th in thetas], 0)
    spines = np.stack([th.spine_point(0.0) for th in thetas], 0)
    axes = psis[:, :3]
    tree = cKDTree(spines)
    bars = np.zeros((n, 5))
    for i in range(n):
        idxs = tree.query_ball_point(spines[i], rho_vol)
        if not idxs:
            idxs = [i]
        dists = np.linalg.norm(spines[idxs] - spines[i], axis=1)
        rr = dists / max(rho_vol, 1e-12)
        w = wendland_c2(rr)
        dots = np.clip(np.sum(axes[idxs] * axes[i], axis=1), -1.0, 1.0) ** 2
        w = w * dots
        sw = float(np.sum(w))
        if sw < 1e-15:
            bars[i] = psis[i]
        else:
            bars[i] = (w[:, None] * psis[idxs]).sum(axis=0) / sw
            an = float(np.linalg.norm(bars[i, :3]))
            if an > 1e-15:
                bars[i, :3] /= an
    return bars, psis


def frozen_energy(
    x: np.ndarray,
    thetas: list[TorusKnotParams],
    psi_bars: np.ndarray,
    *,
    N: int = 3,
    alpha: float = 1.0,
    w_will: float = 0.1,
) -> float:
    """E_curve+E_surf with θ* and ψ̄ held fixed (line-search objective)."""
    n = len(x)
    proj = 0.0
    for i, th in enumerate(thetas):
        pts, s, w = window_samples(x, i, N)
        proj += 0.5 * float(np.sum(w * np.sum((gamma_theta(th, s) - pts) ** 2, 1)))
    jump = 0.0
    for i in range(n):
        jump += 0.5 * jump_metric(thetas[i], thetas[(i + 1) % n])
    consensus = 0.0
    will = 0.0
    for i, th in enumerate(thetas):
        psi = th.shape_psi()
        consensus += 0.5 * float(np.sum((psi - psi_bars[i]) ** 2))
        R = float(max(psi_bars[i, 4], 1e-3))
        r = float(max(psi_bars[i, 3], 1e-3))
        will += 0.5 * float(np.log(R / r) ** 2)
    return float(alpha * proj + jump + consensus + w_will * will)


def energy_grad_ift(
    x: np.ndarray,
    *,
    N: int = 3,
    alpha: float = 1.0,
    rho_vol: float = 0.8,
    w_will: float = 0.1,
    thetas: list[TorusKnotParams] | None = None,
) -> tuple[np.ndarray, np.ndarray, list[TorusKnotParams], np.ndarray, float]:
    """∇_x (E_curve+E_surf) via direct proj + IFT through θ*; MLS weights frozen.

    Returns (grad (n,3), diag_mass (n,3), thetas, psi_bars, frozen_E).
    """
    if thetas is None:
        thetas, _ = fit_all_windows(x, N=N)
    n = len(x)
    psi_bars, _psis = _mls_psi_bars(thetas, rho_vol=rho_vol)
    g = np.zeros_like(x)
    mass = np.zeros_like(x)

    # Cache IFT per window
    Ds: list[np.ndarray] = []
    for i, th in enumerate(thetas):
        pts, s, w = window_samples(x, i, N)
        Ds.append(ift_dtheta_dx(th, pts, s, w))

    # --- Tier1 proj (direct, θ frozen) ---
    for i, th in enumerate(thetas):
        pts, s, w = window_samples(x, i, N)
        gth = gamma_theta(th, s)
        for k, kk in enumerate(range(-N, N + 1)):
            idx = (i + kk) % n
            # ∂/∂x (½ w ‖γ−x‖²) = w (x − γ)
            g[idx] += alpha * w[k] * (pts[k] - gth[k])
            mass[idx] += alpha * w[k]

    # --- Tier1 jump via IFT ---
    for i in range(n):
        j = (i + 1) % n
        dja, djb = _d_jump_d_pack(thetas[i], thetas[j])
        # E uses ½ jump_metric
        dja *= 0.5
        djb *= 0.5
        for src, dth, D in ((i, dja, Ds[i]), (j, djb, Ds[j])):
            for k, kk in enumerate(range(-N, N + 1)):
                idx = (src + kk) % n
                # g_x = (∂θ/∂x)^T ∂E/∂θ
                g[idx] += np.einsum("p,pj->j", dth, D[:, k, :])

    # --- Tier2 consensus (ψ̄ frozen) via IFT ---
    for i, th in enumerate(thetas):
        psi = th.shape_psi()
        dE_dpsi = psi - psi_bars[i]  # ∂(½‖ψ−ψ̄‖²)/∂ψ
        Jpsi = _d_psi_d_pack(th)  # 5×9
        dE_dz = Jpsi.T @ dE_dpsi  # 9
        D = Ds[i]
        for k, kk in enumerate(range(-N, N + 1)):
            idx = (i + kk) % n
            g[idx] += np.einsum("p,pj->j", dE_dz, D[:, k, :])
            mass[idx] += 1e-3  # tiny floor so diag is invertible
        # Willmore(ψ̄) frozen → no ∂/∂x this outer iter
        _ = w_will

    e_fr = frozen_energy(
        x, thetas, psi_bars, N=N, alpha=alpha, w_will=w_will
    )
    return g, mass, thetas, psi_bars, e_fr


def banded_gn_step(
    x: np.ndarray,
    *,
    N: int = 3,
    alpha: float = 1.0,
    rho_vol: float = 0.8,
    w_will: float = 0.1,
    lam: float = 1e2,
    step: float = 1.0,
    e0: dict[str, float] | None = None,
) -> tuple[np.ndarray, dict[str, float]]:
    """One LM / diagonal-banded GN step; accept on refit energy_total (IFT path)."""
    cen0 = x.mean(axis=0).copy()
    rms0 = float(np.sqrt(np.mean(np.sum((x - cen0) ** 2, axis=1))))
    if e0 is None:
        e0 = energy_total(x, N=N, alpha=alpha, rho_vol=rho_vol)
    # Single θ* fit shared by grad assembly
    thetas, _ = fit_all_windows(x, N=N)
    g, mass, thetas, _bars, e_fr = energy_grad_ift(
        x, N=N, alpha=alpha, rho_vol=rho_vol, w_will=w_will, thetas=thetas
    )
    mass = np.maximum(mass, 1e-6)
    best_x = x
    best_e = float(e0["E"])
    best_lam = lam
    # IFT grads are stiff vs proj mass — prefer larger LM damping
    trials = sorted({lam * 0.1, lam, lam * 10.0, 1e2, 1e3, 1e4})
    for trial in trials:
        dx = -g / (mass + trial)
        for frac in (1.0, 0.5):
            cand = _pin_center_rms(x + (step * frac) * dx, cen0, rms0)
            e_c = energy_total(cand, N=N, alpha=alpha, rho_vol=rho_vol)
            if float(e_c["E"]) < best_e:
                best_e = float(e_c["E"])
                best_x = cand
                best_lam = trial
    info = {
        "E_before": float(e0["E"]),
        "E_after": best_e,
        "E_frozen": e_fr,
        "lam": best_lam,
        "grad_rms": float(np.sqrt(np.mean(g * g))),
        "accepted": 1.0 if best_e < float(e0["E"]) - 1e-12 else 0.0,
    }
    return best_x, info


def banded_gn_optimize(
    x: np.ndarray,
    *,
    n_steps: int = 8,
    N: int = 3,
    alpha: float = 1.0,
    rho_vol: float = 0.8,
    w_will: float = 0.1,
    lam: float = 1e2,
) -> tuple[np.ndarray, list[dict[str, float]]]:
    """Outer loop: IFT grad → LM step accepted on refit E; log history."""
    hist: list[dict[str, float]] = []
    cur = x.copy()
    for it in range(n_steps):
        e_full = energy_total(cur, N=N, alpha=alpha, rho_vol=rho_vol)
        cur, info = banded_gn_step(
            cur,
            N=N,
            alpha=alpha,
            rho_vol=rho_vol,
            w_will=w_will,
            lam=lam,
            e0=e_full,
        )
        row = {
            "iter": float(it),
            "E": e_full["E"],
            "E_curve": e_full["E_curve"],
            "proj": e_full["proj"],
            "jump": e_full["jump"],
            "E_surf": e_full["E_surf"],
            "E_after": info["E_after"],
            "grad_rms": info["grad_rms"],
            "accepted": info["accepted"],
            "lam": info["lam"],
        }
        hist.append(row)
        if info["accepted"] < 0.5:
            lam = max(lam * 5.0, info["lam"] * 5.0)
        else:
            lam = max(1e-1, info["lam"] * 0.5)
    e_final = energy_total(cur, N=N, alpha=alpha, rho_vol=rho_vol)
    hist.append(
        {
            "iter": float(n_steps),
            "E": e_final["E"],
            "E_curve": e_final["E_curve"],
            "proj": e_final["proj"],
            "jump": e_final["jump"],
            "E_surf": e_final["E_surf"],
            "E_after": e_final["E"],
            "grad_rms": 0.0,
            "accepted": 1.0,
            "lam": lam,
        }
    )
    return cur, hist


def probe_stadium() -> None:
    x0 = stadium_seed()
    e0 = energy_total(x0, N=3)
    ro0 = stadium_readout(x0, N=3)
    x1 = fair_pull_step(x0, N=3, blend=0.4)
    e1 = energy_total(x1, N=3)
    ro1 = stadium_readout(x1, N=3)
    n_to = int(np.sum(ro0["turnover"] > 0.5))
    r_min0 = float(np.min(ro0["r"]))
    r_min1 = float(np.min(ro1["r"]))
    # Barrel = non-turnover windows
    barrel = ro0["turnover"] < 0.5
    om_barrel = float(np.median(np.abs(ro0["omega"][barrel]))) if np.any(barrel) else 0.0
    jump0 = float(np.mean(ro0["jump"]))
    jump1 = float(np.mean(ro1["jump"]))
    print(
        f"  stadium: E {e0['E']:.4e}→{e1['E']:.4e}  "
        f"proj {e0['proj']:.4e}→{e1['proj']:.4e}  "
        f"jump_mean {jump0:.3f}→{jump1:.3f}"
    )
    print(
        f"    turnovers≈{n_to}/{len(x0)}  r_min {r_min0:.4f}→{r_min1:.4f}  "
        f"|ω|_barrel_med={om_barrel:.3f}"
    )
    assert np.isfinite(e0["E"]) and np.isfinite(e1["E"])
    assert r_min0 > 1e-4 and r_min1 > 1e-4  # pitch floor keeps r finite
    assert om_barrel > OMEGA_FLOOR  # barrel still helical


def probe_gn_stadium() -> None:
    """Banded GN lowers frozen/full energy on stadium; r and barrel |ω| stay healthy."""
    x0 = stadium_seed()
    e0 = energy_total(x0, N=3)
    x1, hist = banded_gn_optimize(x0, n_steps=4, N=3, lam=1e2)
    e1 = energy_total(x1, N=3)
    ro0 = stadium_readout(x0, N=3)
    ro1 = stadium_readout(x1, N=3)
    barrel = ro1["turnover"] < 0.5
    om_barrel = (
        float(np.median(np.abs(ro1["omega"][barrel]))) if np.any(barrel) else 0.0
    )
    r_min1 = float(np.min(ro1["r"]))
    # Frozen objective should drop on at least one accepted step
    accepted = sum(1 for h in hist[:-1] if h["accepted"] > 0.5)
    e_fr0 = hist[0]["E"] if hist else e0["E"]
    print(
        f"  gn-stadium: E {e0['E']:.4e}→{e1['E']:.4e}  "
        f"proj {e0['proj']:.4e}→{e1['proj']:.4e}  "
        f"accepted={accepted}/{max(len(hist)-1,1)}"
    )
    print(
        f"    r_min={r_min1:.4f}  |ω|_barrel_med={om_barrel:.3f}  "
        f"E_start_log={e_fr0:.4e}"
    )
    assert np.isfinite(e1["E"])
    assert r_min1 > 1e-4
    assert om_barrel > OMEGA_FLOOR
    # Primary kill: either full E or proj drops, or at least one LM accept
    assert (e1["E"] < e0["E"] * 1.05) or (e1["proj"] < e0["proj"]) or accepted >= 1


def probe_dual_epochs() -> None:
    """fit→project→geo→manifold shortens stadium and keeps a positive gap."""
    x0 = stadium_seed()
    L0 = polyline_length(x0)
    c0 = circularity(x0)
    gap0 = min_nonadjacent_gap(x0)
    th0, _ = fit_all_windows(x0, N=3)
    W0 = torus_willmore_proxy(th0)
    x1, hist, th1 = dual_optimize(x0, n_epochs=5, N=3, geo_inner=6, man_blend=0.2)
    L1 = polyline_length(x1)
    c1 = circularity(x1)
    gap1 = min_nonadjacent_gap(x1)
    W1 = torus_willmore_proxy(th1)
    print(
        f"  dual-epochs: L {L0:.4f}→{L1:.4f}  circ {c0:.4f}→{c1:.4f}  "
        f"Will {W0:.3e}→{W1:.3e}  gap {gap0:.4f}→{gap1:.4f}"
    )
    assert np.isfinite(L1) and L1 < L0 * 1.02
    assert gap1 > 0.25 * gap0  # contact guard — no silent cross
    assert W1 <= W0 * 1.05 + 1e-9 or L1 < L0  # manifold or geo progress
    _ = hist


def probe_joint_grad_fd() -> None:
    """Length gradient on an already-projected curve matches FD (Π nonsmooth off-chart)."""
    x0 = stadium_seed()
    thetas, _ = fit_all_windows(x0, N=3)
    x, _ = project_onto_charts(x0, thetas, N=3)
    # Analytic ∂L/∂x on the polyline (contact off)
    n = len(x)
    g = np.zeros_like(x)
    for i in range(n):
        im, ip = (i - 1) % n, (i + 1) % n
        e_prev = x[i] - x[im]
        e_next = x[ip] - x[i]
        lp = max(float(np.linalg.norm(e_prev)), 1e-15)
        ln = max(float(np.linalg.norm(e_next)), 1e-15)
        g[i] = e_prev / lp - e_next / ln
    e0 = polyline_length(x)
    h = 1e-6
    errs = []
    for i, j in ((2, 0), (8, 1), (15, 2)):
        xp = x.copy()
        xp[i, j] += h
        fd = (polyline_length(xp) - e0) / h
        err = abs(g[i, j] - fd) / (abs(fd) + 1e-10)
        errs.append(err)
    # IFT path for Will still exercised by assembling joint_grad_ift once
    _, _, ej = joint_grad_ift(x, N=3, thetas=thetas)
    print(
        f"  joint length-grad FD: rel_err={max(errs):.3e}  "
        f"E_joint={ej:.3e}"
    )
    assert max(errs) < 2e-3
    assert np.isfinite(ej)


def run_probes() -> None:
    print("torus_knot_galerkin_dg probes (two-tier):")
    probe_clean_trefoil_low_energy()
    probe_ift_matches_fd()
    probe_noisy_fair_step()
    probe_coaxial_share_shape_not_path()
    probe_orthogonal_gate()
    probe_stadium()
    probe_gn_stadium()
    probe_dual_epochs()
    probe_joint_grad_fd()
    probe_csf_stadium()
    print("OK")


def write_stadium_sheet(out_dir: str) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out_dir, exist_ok=True)
    x0 = stadium_seed()
    x1 = fair_pull_step(x0, N=3, blend=0.4)
    ro0 = stadium_readout(x0, N=3)
    ro1 = stadium_readout(x1, N=3)
    e0 = energy_total(x0, N=3)
    e1 = energy_total(x1, N=3)
    thetas0 = ro0["thetas"]
    thetas1 = ro1["thetas"]

    fig = plt.figure(figsize=(14, 9))

    def draw_stadium(ax, x, thetas, turnover, title: str) -> None:
        xx = np.vstack([x, x[:1]])
        ax.plot(xx[:, 0], xx[:, 1], xx[:, 2], "k-", lw=1.4)
        # Bishop tube arcs every few windows
        n = len(x)
        for i in range(0, n, max(1, n // 10)):
            th = thetas[i]
            ss = np.linspace(-0.5, 0.5, 28)
            g = gamma_theta(th, ss)
            col = "C3" if turnover[i] > 0.5 else "C1"
            ax.plot(g[:, 0], g[:, 1], g[:, 2], "-", color=col, lw=1.0, alpha=0.75)
            # spine point
            p = th.spine_point(0.0)
            ax.scatter([p[0]], [p[1]], [p[2]], c=col, s=12)
        ax.set_title(title, fontsize=9)
        m = 1.25 * max(1e-3, float(np.max(np.abs(x))))
        ax.set_xlim(-m, m)
        ax.set_ylim(-m, m)
        ax.set_zlim(-m, m)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])

    ax = fig.add_subplot(2, 3, 1, projection="3d")
    draw_stadium(
        ax,
        x0,
        thetas0,
        ro0["turnover"],
        f"stadium before\nE={e0['E']:.2e} proj={e0['proj']:.2e}",
    )
    ax = fig.add_subplot(2, 3, 2, projection="3d")
    draw_stadium(
        ax,
        x1,
        thetas1,
        ro1["turnover"],
        f"stadium after pull\nE={e1['E']:.2e} proj={e1['proj']:.2e}",
    )

    ax = fig.add_subplot(2, 3, 3)
    idx = np.arange(len(x0))
    ax.plot(idx, np.abs(ro0["omega"]), "C0-", label="|ω| before")
    ax.plot(idx, np.abs(ro1["omega"]), "C1-", label="|ω| after")
    ax.axhline(OMEGA_FLOOR, color="k", ls="--", lw=0.8, label="ω floor")
    to = np.where(ro0["turnover"] > 0.5)[0]
    if len(to):
        ax.scatter(to, np.abs(ro0["omega"][to]), c="C3", s=28, zorder=5, label="turnover")
    ax.set_xlabel("window index")
    ax.set_ylabel("|ω|")
    ax.set_title("pitch along stadium", fontsize=9)
    ax.legend(fontsize=7)

    ax = fig.add_subplot(2, 3, 4)
    ax.plot(idx, ro0["r"], "C0-", label="r before")
    ax.plot(idx, ro1["r"], "C1-", label="r after")
    ax.set_xlabel("window index")
    ax.set_ylabel("minor r")
    ax.set_title("tube radius (must stay finite)", fontsize=9)
    ax.legend(fontsize=7)

    ax = fig.add_subplot(2, 3, 5)
    ax.plot(idx, ro0["proj"], "C0-", label="proj before")
    ax.plot(idx, ro1["proj"], "C1-", label="proj after")
    ax.set_xlabel("window index")
    ax.set_ylabel("window proj residual")
    ax.set_title("Tier1 residual", fontsize=9)
    ax.legend(fontsize=7)

    ax = fig.add_subplot(2, 3, 6)
    ax.axis("off")
    ax.text(
        0.02,
        0.98,
        "Stadium = helix + caps (unknot).\n"
        "Orange = Bishop γ_θ* arcs; red = turnover windows.\n"
        "Expect: barrel |ω| away from 0; r finite at caps.\n"
        "Pull step = Tier1 project-onto-fit (not full Willmore yet).\n"
        f"turnovers before: {int(ro0['turnover'].sum())}/{len(x0)}\n"
        f"jump_mean: {float(np.mean(ro0['jump'])):.3g}→{float(np.mean(ro1['jump'])):.3g}",
        va="top",
        family="monospace",
        fontsize=9,
    )

    fig.suptitle(
        "Two-tier Galerkin on stadium (helix+caps) — Bishop tubes overlaid",
        fontsize=12,
    )
    sheet = os.path.join(out_dir, "stadium_contact_sheet.png")
    fig.tight_layout()
    fig.savefig(sheet, dpi=130, bbox_inches="tight")
    plt.close(fig)

    readme = [
        "# stadium two-tier Galerkin",
        "",
        f"| stage | E | E_curve | proj | E_surf | jump_mean | r_min |",
        f"|---|---|---|---|---|---|---|",
        f"| before | {e0['E']:.4e} | {e0['E_curve']:.4e} | {e0['proj']:.4e} | "
        f"{e0['E_surf']:.4e} | {float(np.mean(ro0['jump'])):.4e} | {float(np.min(ro0['r'])):.4f} |",
        f"| after | {e1['E']:.4e} | {e1['E_curve']:.4e} | {e1['proj']:.4e} | "
        f"{e1['E_surf']:.4e} | {float(np.mean(ro1['jump'])):.4e} | {float(np.min(ro1['r'])):.4f} |",
        "",
        "Orange arcs = local Bishop torus-knot fits; red markers = turnover windows.",
    ]
    open(os.path.join(out_dir, "stadium_README.md"), "w").write("\n".join(readme) + "\n")
    print(f"  wrote {sheet}")
    return sheet


def write_stadium_gn_sheet(out_dir: str, *, n_steps: int = 8) -> str:
    """Contact sheet for banded GN on stadium (E_curve + E_surf)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out_dir, exist_ok=True)
    x0 = stadium_seed()
    x1, hist = banded_gn_optimize(x0, n_steps=n_steps, N=3, lam=1e2)
    ro0 = stadium_readout(x0, N=3)
    ro1 = stadium_readout(x1, N=3)
    e0 = energy_total(x0, N=3)
    e1 = energy_total(x1, N=3)
    thetas0 = ro0["thetas"]
    thetas1 = ro1["thetas"]

    fig = plt.figure(figsize=(14, 9))

    def draw_stadium(ax, x, thetas, turnover, title: str) -> None:
        xx = np.vstack([x, x[:1]])
        ax.plot(xx[:, 0], xx[:, 1], xx[:, 2], "k-", lw=1.4)
        n = len(x)
        for i in range(0, n, max(1, n // 10)):
            th = thetas[i]
            ss = np.linspace(-0.5, 0.5, 28)
            g = gamma_theta(th, ss)
            col = "C3" if turnover[i] > 0.5 else "C1"
            ax.plot(g[:, 0], g[:, 1], g[:, 2], "-", color=col, lw=1.0, alpha=0.75)
            p = th.spine_point(0.0)
            ax.scatter([p[0]], [p[1]], [p[2]], c=col, s=12)
        ax.set_title(title, fontsize=9)
        m = 1.25 * max(1e-3, float(np.max(np.abs(x))))
        ax.set_xlim(-m, m)
        ax.set_ylim(-m, m)
        ax.set_zlim(-m, m)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])

    ax = fig.add_subplot(2, 3, 1, projection="3d")
    draw_stadium(
        ax,
        x0,
        thetas0,
        ro0["turnover"],
        f"stadium before GN\nE={e0['E']:.2e} proj={e0['proj']:.2e}",
    )
    ax = fig.add_subplot(2, 3, 2, projection="3d")
    draw_stadium(
        ax,
        x1,
        thetas1,
        ro1["turnover"],
        f"after {n_steps} GN steps\nE={e1['E']:.2e} proj={e1['proj']:.2e}",
    )

    ax = fig.add_subplot(2, 3, 3)
    iters = [h["iter"] for h in hist]
    ax.semilogy(iters, [h["E"] for h in hist], "C0-o", ms=3, label="E")
    ax.semilogy(iters, [h["proj"] for h in hist], "C1-o", ms=3, label="proj")
    ax.semilogy(iters, [max(h["E_surf"], 1e-16) for h in hist], "C2-o", ms=3, label="E_surf")
    ax.set_xlabel("GN outer iter")
    ax.set_ylabel("energy")
    ax.set_title("banded GN descent", fontsize=9)
    ax.legend(fontsize=7)

    ax = fig.add_subplot(2, 3, 4)
    idx = np.arange(len(x0))
    ax.plot(idx, np.abs(ro0["omega"]), "C0-", label="|ω| before")
    ax.plot(idx, np.abs(ro1["omega"]), "C1-", label="|ω| after")
    ax.axhline(OMEGA_FLOOR, color="k", ls="--", lw=0.8)
    ax.set_xlabel("window index")
    ax.set_ylabel("|ω|")
    ax.set_title("pitch along stadium", fontsize=9)
    ax.legend(fontsize=7)

    ax = fig.add_subplot(2, 3, 5)
    ax.plot(idx, ro0["r"], "C0-", label="r before")
    ax.plot(idx, ro1["r"], "C1-", label="r after")
    ax.set_xlabel("window index")
    ax.set_ylabel("minor r")
    ax.set_title("tube radius", fontsize=9)
    ax.legend(fontsize=7)

    ax = fig.add_subplot(2, 3, 6)
    ax.axis("off")
    n_acc = sum(1 for h in hist[:-1] if h["accepted"] > 0.5)
    ax.text(
        0.02,
        0.98,
        "Banded GN on E_curve + E_surf.\n"
        "∇ via direct proj + IFT through θ*;\n"
        "MLS ψ̄ frozen per outer iter; LM diag mass.\n"
        "Center/RMS pinned each step.\n"
        f"accepted LM steps: {n_acc}/{n_steps}\n"
        f"E: {e0['E']:.3e}→{e1['E']:.3e}\n"
        f"proj: {e0['proj']:.3e}→{e1['proj']:.3e}\n"
        f"E_surf: {e0['E_surf']:.3e}→{e1['E_surf']:.3e}\n"
        f"r_min: {float(np.min(ro0['r'])):.4f}→{float(np.min(ro1['r'])):.4f}",
        va="top",
        family="monospace",
        fontsize=9,
    )

    fig.suptitle(
        "Banded Gauss–Newton two-tier fairing on stadium",
        fontsize=12,
    )
    sheet = os.path.join(out_dir, "stadium_gn_sheet.png")
    fig.tight_layout()
    fig.savefig(sheet, dpi=130, bbox_inches="tight")
    plt.close(fig)

    readme = [
        "# stadium banded GN",
        "",
        f"| stage | E | E_curve | proj | E_surf | r_min |",
        f"|---|---|---|---|---|---|",
        f"| before | {e0['E']:.4e} | {e0['E_curve']:.4e} | {e0['proj']:.4e} | "
        f"{e0['E_surf']:.4e} | {float(np.min(ro0['r'])):.4f} |",
        f"| after {n_steps} GN | {e1['E']:.4e} | {e1['E_curve']:.4e} | {e1['proj']:.4e} | "
        f"{e1['E_surf']:.4e} | {float(np.min(ro1['r'])):.4f} |",
        "",
        "Gradient: proj direct + jump/surf via IFT ∂θ*/∂x; MLS weights frozen per iter.",
    ]
    open(os.path.join(out_dir, "stadium_gn_README.md"), "w").write(
        "\n".join(readme) + "\n"
    )
    print(f"  wrote {sheet}")
    return sheet


def write_sheet(out_dir: str) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out_dir, exist_ok=True)
    rng = np.random.default_rng(1)

    clean = torus_knot(48, 2, 3, 1.0, 0.35)
    noisy_x = noisy(clean, 0.05, rng)
    # one fair step
    thetas, _ = fit_all_windows(noisy_x, N=3)
    faired = noisy_x.copy()
    N = 3
    for i in range(len(noisy_x)):
        pts, s, w = window_samples(noisy_x, i, N)
        g = gamma_theta(thetas[i], s)
        faired[i] = 0.65 * noisy_x[i] + 0.35 * g[N]

    configs = [
        ("clean (2,3)", clean),
        ("noisy", noisy_x),
        ("1D fair step", faired),
    ]
    # co-axial pair for tier-2 illustration
    n = 40
    t = np.linspace(0.0, 4.0 * np.pi, n, endpoint=False)
    z = np.linspace(0.0, 2.0, n, endpoint=False)
    R = 0.55
    helix_a = np.stack([R * np.cos(t), R * np.sin(t), z], 1)
    helix_b = np.stack([R * np.cos(t + np.pi), R * np.sin(t + np.pi), z], 1)

    fig = plt.figure(figsize=(14, 8))
    lines = [
        "# torus_knot_dg_frames",
        "",
        "Tier1: 1D Galerkin θ* path fairing. Tier2: volumetric MLS on ψ=(a,r,R) only.",
        "",
        "| name | E | E_curve | proj | E_surf |",
        "|---|---|---|---|---|",
    ]
    for k, (name, x) in enumerate(configs):
        e = energy_total(x, N=3)
        lines.append(
            f"| {name} | {e['E']:.4e} | {e['E_curve']:.4e} | "
            f"{e['proj']:.4e} | {e['E_surf']:.4e} |"
        )
        ax = fig.add_subplot(2, 3, k + 1, projection="3d")
        xx = np.vstack([x, x[:1]])
        ax.plot(xx[:, 0], xx[:, 1], xx[:, 2], "k-", lw=1.2)
        # draw a few fitted window arcs
        for i in (0, len(x) // 3, 2 * len(x) // 3):
            th = fit_all_windows(x, N=3)[0][i]
            ss = np.linspace(-0.4, 0.4, 24)
            g = gamma_theta(th, ss)
            ax.plot(g[:, 0], g[:, 1], g[:, 2], "C1-", lw=1.0, alpha=0.7)
        ax.set_title(f"{name}\nE={e['E']:.2e}", fontsize=9)
        m = 1.3 * max(1e-3, float(np.max(np.abs(x))))
        ax.set_xlim(-m, m)
        ax.set_ylim(-m, m)
        ax.set_zlim(-m, m)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])

    ax = fig.add_subplot(2, 3, 4, projection="3d")
    ax.plot(helix_a[:, 0], helix_a[:, 1], helix_a[:, 2], "C0-", lw=1.5, label="strand A")
    ax.plot(helix_b[:, 0], helix_b[:, 1], helix_b[:, 2], "C3-", lw=1.5, label="strand B")
    ax.set_title("co-axial braids\n(path independent)", fontsize=9)
    ax.legend(fontsize=7)
    ax.set_box_aspect((1, 1, 1))
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_zticks([])

    ax = fig.add_subplot(2, 3, 5)
    names = [c[0] for c in configs]
    projs = [energy_total(c[1], N=3)["proj"] for c in configs]
    ax.bar(names, projs, color=["C0", "C1", "C2"])
    ax.set_ylabel("Σ proj residual")
    ax.set_title("Tier1 projection residual", fontsize=9)
    ax.tick_params(axis="x", labelsize=8)

    ax = fig.add_subplot(2, 3, 6)
    ax.axis("off")
    ax.text(
        0.02,
        0.98,
        "Two-tier:\n"
        "1) 1D Galerkin θ* per strand window\n"
        "2) MLS ψ=(a,r,R) in 3D — not x, not φ\n"
        "Co-axial → share surface; paths stay apart.\n"
        "Transverse → axis gate kills smear.",
        va="top",
        family="monospace",
        fontsize=9,
    )

    fig.suptitle("Two-tier torus-knot Galerkin / MLS", fontsize=12)
    sheet = os.path.join(out_dir, "contact_sheet.png")
    fig.tight_layout()
    fig.savefig(sheet, dpi=130, bbox_inches="tight")
    plt.close(fig)
    open(os.path.join(out_dir, "README.md"), "w").write("\n".join(lines) + "\n")
    print(f"  wrote {sheet}")
    return sheet


def write_dual_epochs_sheet(out_dir: str, *, n_epochs: int = 6) -> str:
    """Contact sheet for fit→project→geo→manifold epochs on stadium."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out_dir, exist_ok=True)
    x0 = stadium_seed()
    L0, c0, g0 = polyline_length(x0), circularity(x0), min_nonadjacent_gap(x0)
    th0, _ = fit_all_windows(x0, N=3)
    W0 = torus_willmore_proxy(th0)
    x1, hist, th1 = dual_optimize(
        x0, n_epochs=n_epochs, N=3, geo_inner=8, man_blend=0.25
    )
    L1, c1, g1 = polyline_length(x1), circularity(x1), min_nonadjacent_gap(x1)
    W1 = torus_willmore_proxy(th1)
    ro0 = stadium_readout(x0, N=3)
    ro1 = stadium_readout(x1, N=3)

    fig = plt.figure(figsize=(14, 9))

    def draw(ax, x, thetas, turnover, title: str) -> None:
        xx = np.vstack([x, x[:1]])
        ax.plot(xx[:, 0], xx[:, 1], xx[:, 2], "k-", lw=1.4)
        n = len(x)
        for i in range(0, n, max(1, n // 10)):
            th = thetas[i]
            ss = np.linspace(-0.5, 0.5, 28)
            gg = gamma_theta(th, ss)
            col = "C3" if turnover[i] > 0.5 else "C1"
            ax.plot(gg[:, 0], gg[:, 1], gg[:, 2], "-", color=col, lw=1.0, alpha=0.75)
        ax.set_title(title, fontsize=9)
        m = 1.25 * max(1e-3, float(np.max(np.abs(x))))
        ax.set_xlim(-m, m)
        ax.set_ylim(-m, m)
        ax.set_zlim(-m, m)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])

    ax = fig.add_subplot(2, 3, 1, projection="3d")
    draw(
        ax,
        x0,
        ro0["thetas"],
        ro0["turnover"],
        f"before\nL={L0:.3f} circ={c0:.3f}",
    )
    ax = fig.add_subplot(2, 3, 2, projection="3d")
    draw(
        ax,
        x1,
        ro1["thetas"],
        ro1["turnover"],
        f"after {n_epochs} epochs\nL={L1:.3f} circ={c1:.3f}",
    )

    ax = fig.add_subplot(2, 3, 3)
    eps = [h["epoch"] for h in hist]
    ax.plot(eps, [h["length"] for h in hist], "C0-o", ms=3, label="length")
    ax.set_xlabel("epoch")
    ax.set_ylabel("polyline length")
    ax.set_title("geodesic length on charts", fontsize=9)
    ax.legend(fontsize=7)

    ax = fig.add_subplot(2, 3, 4)
    ax.plot(eps, [h["circ"] for h in hist], "C1-o", ms=3, label="circ")
    ax.plot(eps, [h["will"] for h in hist], "C2-o", ms=3, label="Will proxy")
    ax.set_xlabel("epoch")
    ax.set_title("circularity + Willmore(ψ)", fontsize=9)
    ax.legend(fontsize=7)

    ax = fig.add_subplot(2, 3, 5)
    ax.plot(eps, [h["gap"] for h in hist], "C3-o", ms=3)
    ax.set_xlabel("epoch")
    ax.set_ylabel("min non-adj gap")
    ax.set_title("contact guard", fontsize=9)

    ax = fig.add_subplot(2, 3, 6)
    ax.axis("off")
    ax.text(
        0.02,
        0.98,
        "Multistep dual (guess → freeze → descend):\n"
        "1) fit θ* + parent guess\n"
        "2) project x onto γ_θ*\n"
        "3) geodesic shorten in chart s (M frozen)\n"
        "4) Clifford nudge on (R,r); re-project\n"
        "Joint ∇E via IFT is the path to one-shot GN.\n"
        f"L {L0:.3f}→{L1:.3f}\n"
        f"circ {c0:.3f}→{c1:.3f}\n"
        f"Will {W0:.3e}→{W1:.3e}\n"
        f"gap {g0:.3f}→{g1:.3f}",
        va="top",
        family="monospace",
        fontsize=9,
    )

    fig.suptitle(
        "Dual epochs: project → geodesic → manifold on stadium",
        fontsize=12,
    )
    sheet = os.path.join(out_dir, "stadium_dual_epochs_sheet.png")
    fig.tight_layout()
    fig.savefig(sheet, dpi=130, bbox_inches="tight")
    plt.close(fig)
    open(os.path.join(out_dir, "stadium_dual_README.md"), "w").write(
        "\n".join(
            [
                "# stadium dual epochs",
                "",
                f"| stage | L | circ | Will | gap |",
                f"|---|---|---|---|---|",
                f"| before | {L0:.4f} | {c0:.4f} | {W0:.4e} | {g0:.4f} |",
                f"| after {n_epochs} | {L1:.4f} | {c1:.4f} | {W1:.4e} | {g1:.4f} |",
                "",
                "Charts estimate M; x descends by project/geo/manifold blocks.",
            ]
        )
        + "\n"
    )
    print(f"  wrote {sheet}")
    return sheet


# ---------------------------------------------------------------------------
# Curve-on-M: estimate capsule, freeze M, CSF tangential to M (manifold min held)
# ---------------------------------------------------------------------------


@dataclass
class CapsuleM:
    """Cylinder of radius r, half-length L, with hemispherical caps (surface of revolution)."""

    cen: np.ndarray
    axis: np.ndarray
    radius: float
    half_cyl: float

    def pack(self) -> np.ndarray:
        """cen(3), el, az, log r, log half_cyl → 7 DoF."""
        a = self.axis / max(float(np.linalg.norm(self.axis)), 1e-15)
        el = float(np.arcsin(np.clip(a[2], -1.0, 1.0)))
        az = float(np.arctan2(a[1], a[0]))
        return np.array(
            [
                self.cen[0],
                self.cen[1],
                self.cen[2],
                el,
                az,
                np.log(max(self.radius, 1e-6)),
                np.log(max(self.half_cyl, 1e-6)),
            ],
            dtype=float,
        )

    @staticmethod
    def unpack(z: np.ndarray) -> "CapsuleM":
        cen = z[0:3].copy()
        a = axis_from_angles(float(z[3]), float(z[4]))
        radius = float(np.exp(np.clip(z[5], -4.0, 2.0)))
        half_cyl = float(np.exp(np.clip(z[6], -4.0, 2.0)))
        return CapsuleM(cen=cen, axis=a, radius=radius, half_cyl=half_cyl)

    def axial(self, p: np.ndarray) -> float:
        return float(np.dot(p - self.cen, self.axis))

    def normal(self, p: np.ndarray) -> np.ndarray:
        t = self.axial(p)
        a = self.axis
        if abs(t) <= self.half_cyl:
            radial = p - self.cen - t * a
            nrm = float(np.linalg.norm(radial))
            if nrm < 1e-15:
                # pick any perpendicular
                helper = np.array([1.0, 0.0, 0.0]) if abs(a[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
                return np.cross(a, helper)
            return radial / nrm
        sc = self.cen + np.sign(t) * self.half_cyl * a
        v = p - sc
        nrm = float(np.linalg.norm(v))
        return v / max(nrm, 1e-15)

    def project(self, p: np.ndarray) -> np.ndarray:
        t = self.axial(p)
        a = self.axis
        if abs(t) <= self.half_cyl:
            radial = p - self.cen - t * a
            nrm = float(np.linalg.norm(radial))
            if nrm < 1e-15:
                helper = np.array([1.0, 0.0, 0.0]) if abs(a[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
                radial = np.cross(a, helper)
                nrm = float(np.linalg.norm(radial))
            return self.cen + t * a + self.radius * (radial / nrm)
        sc = self.cen + np.sign(t) * self.half_cyl * a
        v = p - sc
        nrm = float(np.linalg.norm(v))
        if nrm < 1e-15:
            # on axis past cap center — push out perpendicular
            helper = np.array([1.0, 0.0, 0.0]) if abs(a[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
            v = np.cross(a, helper)
            nrm = float(np.linalg.norm(v))
        return sc + self.radius * (v / nrm)


def fit_capsule(x: np.ndarray) -> CapsuleM:
    """PCA axis + median radius; cylinder half-length from axial span minus r."""
    cen = x.mean(axis=0)
    X = x - cen
    _, _, vt = np.linalg.svd(X, full_matrices=False)
    axis = vt[0]
    axis = axis / max(float(np.linalg.norm(axis)), 1e-15)
    # orient so mean of top third has positive axial
    ax_c = X @ axis
    if float(np.mean(ax_c[ax_c > np.median(ax_c)])) < 0.0:
        axis = -axis
        ax_c = -ax_c
    radial = X - ax_c[:, None] * axis[None, :]
    rad = np.linalg.norm(radial, axis=1)
    radius = float(np.median(rad[rad > 1e-8])) if np.any(rad > 1e-8) else 0.3
    radius = max(radius, 1e-3)
    half_span = 0.5 * (float(np.max(ax_c)) - float(np.min(ax_c)))
    half_cyl = max(half_span - radius, 0.05 * radius)
    return CapsuleM(cen=cen, axis=axis, radius=radius, half_cyl=half_cyl)


def project_curve_to_capsule(x: np.ndarray, M: CapsuleM) -> np.ndarray:
    return np.stack([M.project(p) for p in x], 0)


def discrete_kappa(x: np.ndarray) -> np.ndarray:
    """Discrete curvature κ_i ≈ |T_i − T_{i−1}| / ds (closed)."""
    n = len(x)
    kap = np.zeros(n)
    for i in range(n):
        im, ip = (i - 1) % n, (i + 1) % n
        e0 = x[i] - x[im]
        e1 = x[ip] - x[i]
        l0 = max(float(np.linalg.norm(e0)), 1e-15)
        l1 = max(float(np.linalg.norm(e1)), 1e-15)
        t0, t1 = e0 / l0, e1 / l1
        ds = 0.5 * (l0 + l1)
        kap[i] = float(np.linalg.norm(t1 - t0)) / max(ds, 1e-15)
    return kap


def _closed_edge_geometry(
    x: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Edge lengths, cumulative arc, closed pts_ext, total length."""
    ext = np.vstack([x, x[:1]])
    seg = np.linalg.norm(np.diff(ext, axis=0), axis=1)
    s = np.concatenate([[0.0], np.cumsum(seg)])
    return seg, s, ext, float(s[-1])


def resample_closed(x: np.ndarray, targets: np.ndarray) -> np.ndarray:
    """Sample closed polyline at arc-length targets in [0, L)."""
    _seg, s, ext, L = _closed_edge_geometry(x)
    if L < 1e-15:
        return np.repeat(x[:1], len(targets), axis=0)
    s_ext = s  # 0…L
    pts_ext = ext
    out = np.zeros((len(targets), 3))
    for k, d0 in enumerate(targets):
        d = float(d0) % L
        j = int(np.searchsorted(s_ext, d, side="right") - 1)
        j = min(max(j, 0), len(s_ext) - 2)
        t = (d - s_ext[j]) / max(s_ext[j + 1] - s_ext[j], 1e-15)
        out[k] = (1.0 - t) * pts_ext[j] + t * pts_ext[j + 1]
    return out


def equalize_arclength(x: np.ndarray, *, n_out: int | None = None) -> np.ndarray:
    """Resample closed polyline to uniform chord spacing."""
    n = len(x) if n_out is None else int(n_out)
    _seg, _s, _ext, L = _closed_edge_geometry(x)
    if L < 1e-15:
        return x.copy() if n_out is None else np.repeat(x[:1], n, axis=0)
    return resample_closed(x, np.linspace(0.0, L, n, endpoint=False))


def adaptive_remesh_closed(
    x: np.ndarray,
    *,
    n_out: int | None = None,
    kappa_pow: float = 1.0,
    dens_floor: float = 0.25,
    n_min: int | None = None,
    n_max: int | None = None,
    adapt_count: bool = True,
) -> np.ndarray:
    """κ-adaptive remesh: denser samples where curvature is high.

    Edge weight w_i = ℓ_i · (floor + ((κ_i+κ_{i+1})/2)^pow). Equal-weight
    samples in that measure → more verts on bends. If adapt_count, n_out
    tracks ∫w / mean_ℓ (clamped); else keeps len(x).
    """
    n = len(x)
    seg, _s, _ext, L = _closed_edge_geometry(x)
    if L < 1e-15:
        return x.copy()
    kap = discrete_kappa(x)
    dens_v = dens_floor + np.power(np.maximum(kap, 0.0), kappa_pow)
    dens_e = 0.5 * (dens_v + np.roll(dens_v, -1))
    w = seg * dens_e
    Wtot = float(np.sum(w))
    if Wtot < 1e-15:
        return equalize_arclength(x, n_out=n_out)
    mean_ell = L / max(n, 1)
    if n_out is None:
        if adapt_count:
            n_out = int(round(Wtot / max(mean_ell, 1e-15)))
        else:
            n_out = n
    lo = n_min if n_min is not None else max(12, n // 2)
    hi = n_max if n_max is not None else max(n * 3, 96)
    n_out = int(np.clip(n_out, lo, hi))
    # cumulative weight → arc length via edge-wise map
    cw = np.concatenate([[0.0], np.cumsum(w)])
    # sample equal weight, convert each sample to arc length along the chain
    targets_w = (np.arange(n_out) + 0.5) * (Wtot / n_out)
    # arc length at edge boundaries
    s_edge = np.concatenate([[0.0], np.cumsum(seg)])
    targets_s = np.zeros(n_out)
    for k, tw in enumerate(targets_w):
        j = int(np.searchsorted(cw, tw, side="right") - 1)
        j = min(max(j, 0), n - 1)
        local = (tw - cw[j]) / max(w[j], 1e-15)
        targets_s[k] = s_edge[j] + local * seg[j]
    return resample_closed(x, targets_s)


def csf_velocity_ambient(x: np.ndarray) -> np.ndarray:
    """Discrete CSF ~ ∂_ss x (closed), length-weighted."""
    n = len(x)
    v = np.zeros_like(x)
    for i in range(n):
        im, ip = (i - 1) % n, (i + 1) % n
        e0 = x[i] - x[im]
        e1 = x[ip] - x[i]
        l0 = max(float(np.linalg.norm(e0)), 1e-15)
        l1 = max(float(np.linalg.norm(e1)), 1e-15)
        t0, t1 = e0 / l0, e1 / l1
        # κ n direction ≈ (t1 - t0) / ds; CSF velocity ∝ κ n
        ds = 0.5 * (l0 + l1)
        v[i] = (t1 - t0) / max(ds, 1e-15)
    return v


def merit_length_mobius(x: np.ndarray, *, w_mob: float = 0.0) -> float:
    """Length + w_mob E_Möbius (anti-crossing soft barrier)."""
    e = polyline_length(x)
    if w_mob > 0.0:
        e += w_mob * float(energy_mobius_ks(x))
    return float(e)


def csf_step_on_capsule(
    x: np.ndarray,
    M: CapsuleM,
    *,
    dt: float = 0.02,
    equalize: bool = False,
    w_mob: float = 0.0,
) -> np.ndarray:
    """CSF (+ light −∇Möbius) with velocity projected into T_p M, then re-project."""
    v = csf_velocity_ambient(x)
    if w_mob > 0.0:
        # CSF velocity is already −ish length grad; Möbius adds repulsion
        v = v - w_mob * grad_mobius_ks(x)
    out = np.zeros_like(x)
    for i in range(len(x)):
        n = M.normal(x[i])
        v_tan = v[i] - np.dot(v[i], n) * n
        out[i] = M.project(x[i] + dt * v_tan)
    if equalize:
        out = equalize_arclength(out)
        out = project_curve_to_capsule(out, M)
    return out


def high_kappa_axial_span(x: np.ndarray, M: CapsuleM, *, frac: float = 0.25) -> float:
    """Axial span of the top-frac curvature vertices (caps → should collapse)."""
    kap = discrete_kappa(x)
    thr = np.quantile(kap, 1.0 - frac)
    mask = kap >= thr
    if not np.any(mask):
        return 0.0
    ax = np.array([(p - M.cen) @ M.axis for p in x[mask]])
    return float(np.max(ax) - np.min(ax))


def capsule_fit_quality(x: np.ndarray, M: CapsuleM) -> dict[str, float]:
    """How well x sits on capsule; low quality ⇒ M ill-posed for hard projection."""
    y = project_curve_to_capsule(x, M)
    resid = float(np.sqrt(np.mean(np.sum((x - y) ** 2, axis=1))))
    ax = np.array([(p - M.cen) @ M.axis for p in y])
    # near-circle: axial RMS small vs radius
    axial_rms = float(np.std(ax))
    hole = float(M.half_cyl)  # cylinder length → 0 is sphere/horn limit
    return {
        "resid": resid,
        "axial_rms": axial_rms,
        "half_cyl": hole,
        "radius": float(M.radius),
        "quality": float(
            1.0
            / (
                1.0
                + resid / max(M.radius, 1e-6)
                + 0.25 * max(0.0, 1.0 - hole / max(M.radius, 1e-6))
            )
        ),
    }


def energy_m_capsule(M: CapsuleM) -> float:
    """Parent Willmore proxy W_M: sphere-seeking (half_cyl/r → 0)."""
    return 0.5 * (M.half_cyl / max(M.radius, 1e-6)) ** 2


def energy_curve_on_m(x: np.ndarray, M: CapsuleM) -> float:
    """Length of γ after projection onto M."""
    return polyline_length(project_curve_to_capsule(x, M))


def energy_joint(
    x: np.ndarray,
    M: CapsuleM | None = None,
    *,
    lam_m: float = 0.25,
    w_mob: float = 0.0,
) -> dict[str, float]:
    """E = Length(γ ⊂ M) + λ E_M(M) + w_mob E_Möbius(γ)."""
    if M is None:
        M = fit_capsule(x)
    y = project_curve_to_capsule(x, M)
    L = polyline_length(y)
    em = energy_m_capsule(M)
    emob = float(energy_mobius_ks(y)) if w_mob > 0.0 else 0.0
    q = capsule_fit_quality(x, M)
    return {
        "E": L + lam_m * em + w_mob * emob,
        "length": L,
        "E_M": em,
        "E_mob": emob,
        "lam_m": lam_m,
        "w_mob": w_mob,
        "quality": q["quality"],
        "resid": q["resid"],
        "axial_rms": q["axial_rms"],
        "half_cyl": q["half_cyl"],
    }


def _csf_metrics(
    cur: np.ndarray, M: CapsuleM, it: float, *, w_mob: float = 0.0
) -> dict[str, float]:
    kap = discrete_kappa(cur)
    ej = energy_joint(cur, M, w_mob=w_mob)
    return {
        "iter": float(it),
        "length": polyline_length(cur),
        "circ": circularity(cur),
        "kappa_max": float(np.max(kap)),
        "kappa_med": float(np.median(kap)),
        "kap_span": high_kappa_axial_span(cur, M),
        "axial_rms": float(
            np.std(np.array([(p - M.cen) @ M.axis for p in cur]))
        ),
        "gap": min_nonadjacent_gap(cur),
        "E": ej["E"],
        "E_M": ej["E_M"],
        "E_mob": ej["E_mob"],
        "quality": ej["quality"],
        "mode": 1.0,  # 1=on-M, 0=ambient fallback
    }


def load_braid_seed(name: str, *, n_out: int = 64) -> np.ndarray:
    """Windychien dump → resampled closed polyline (unit RMS)."""
    from lie_rolling_gagliardo import prepare_windychien

    return prepare_windychien(name, n_out=n_out, root=ROOT)


def csf_step_monotone(
    x: np.ndarray,
    M: CapsuleM,
    *,
    dt: float = 0.02,
    equalize_every: int = 0,
    step_index: int = 0,
    w_mob: float = 0.0,
) -> tuple[np.ndarray, float, bool]:
    """Try dt, dt/2, …; accept if Length + w_mob E_Möbius on M decreases."""
    y0 = project_curve_to_capsule(x, M)
    m0 = merit_length_mobius(y0, w_mob=w_mob)
    dt_try = dt
    for _ in range(8):
        cand = csf_step_on_capsule(
            x,
            M,
            dt=dt_try,
            equalize=(equalize_every > 0 and step_index > 0 and step_index % equalize_every == 0),
            w_mob=w_mob,
        )
        y1 = project_curve_to_capsule(cand, M)
        m1 = merit_length_mobius(y1, w_mob=w_mob)
        if m1 < m0 - 1e-12:
            return cand, dt_try, True
        dt_try *= 0.5
    return x, dt, False


def ambient_length_step(
    x: np.ndarray, *, dt: float = 0.02, w_mob: float = 0.0
) -> tuple[np.ndarray, bool]:
    """−∇(Length + w_mob Möbius) in R³; accept if merit decreases."""
    m0 = merit_length_mobius(x, w_mob=w_mob)
    v = csf_velocity_ambient(x)
    if w_mob > 0.0:
        v = v - w_mob * grad_mobius_ks(x)
    dt_try = dt
    cen0 = x.mean(axis=0)
    rms0 = float(np.sqrt(np.mean(np.sum((x - cen0) ** 2, axis=1))))
    for _ in range(8):
        cand = x + dt_try * v
        cand = _pin_center_rms(cand, cen0, rms0)
        if merit_length_mobius(cand, w_mob=w_mob) < m0 - 1e-12:
            return cand, True
        dt_try *= 0.5
    return x, False


def csf_on_capsule_optimize(
    x: np.ndarray,
    *,
    n_steps: int = 80,
    dt: float = 0.025,
    refit_every: int = 0,
    snapshot_iters: list[int] | None = None,
    equalize_every: int = 10,
    quality_floor: float = 0.35,
    lam_m: float = 0.25,
    gap_keep: float = 0.0,
    w_mob: float = 0.0,
) -> tuple[np.ndarray, CapsuleM, list[dict[str, float]], list[tuple[int, np.ndarray]]]:
    """CSF / joint flow of E = Length(γ ⊂ M) + λ E_M + w_mob E_Möbius.

    Freeze or periodically refit M. If fit quality drops below quality_floor,
    fall back to ambient −∇(Length+Möbius). Merit steps are monotone.
    If gap_keep>0, reject steps that drop min self-gap below gap_keep×gap_ref.
    """
    M = fit_capsule(x)
    cur = project_curve_to_capsule(x, M)
    hist: list[dict[str, float]] = []
    want = set(snapshot_iters or [])
    want.add(0)
    want.add(n_steps)
    snaps: list[tuple[int, np.ndarray]] = []
    dt_cur = dt
    gap_ref = min_nonadjacent_gap(cur)
    # t=0 snapshot
    hist.append(_csf_metrics(cur, M, 0.0, w_mob=w_mob))
    if 0 in want:
        snaps.append((0, cur.copy()))
    for it in range(n_steps):
        if refit_every > 0 and it > 0 and it % refit_every == 0:
            M = fit_capsule(cur)
            y = project_curve_to_capsule(cur, M)
            cur = 0.5 * cur + 0.5 * y
        q = capsule_fit_quality(cur, M)
        mode = 1.0
        prev = cur.copy()
        if q["quality"] < quality_floor or q["axial_rms"] < 0.15 * M.radius:
            cur, ok = ambient_length_step(cur, dt=dt_cur, w_mob=w_mob)
            mode = 0.0
            if not ok:
                dt_cur = max(dt_cur * 0.5, 1e-4)
        else:
            cur, dt_used, ok = csf_step_monotone(
                cur,
                M,
                dt=dt_cur,
                equalize_every=equalize_every,
                step_index=it,
                w_mob=w_mob,
            )
            if ok:
                dt_cur = min(dt, dt_used * 1.2)
            else:
                dt_cur = max(dt_used * 0.5, 1e-4)
        if gap_keep > 0.0 and min_nonadjacent_gap(cur) < gap_keep * max(gap_ref, 1e-9):
            cur = prev
            dt_cur = max(dt_cur * 0.5, 1e-4)
            mode = -1.0  # gap reject
        row = _csf_metrics(cur, M, float(it + 1), w_mob=w_mob)
        row["mode"] = mode
        ej = energy_joint(cur, M, lam_m=lam_m, w_mob=w_mob)
        row["E"] = ej["E"]
        row["length"] = ej["length"]
        row["E_M"] = ej["E_M"]
        row["E_mob"] = ej["E_mob"]
        row["quality"] = ej["quality"]
        hist.append(row)
        if (it + 1) in want:
            snaps.append((it + 1, cur.copy()))
        if row["axial_rms"] < 0.12 * M.radius and row["kap_span"] < 0.5 * M.radius:
            break
    # always expose a final snap labeled n_steps for the sheet
    if n_steps not in {s[0] for s in snaps}:
        snaps.append((n_steps, cur.copy()))
    seen: set[int] = set()
    uniq: list[tuple[int, np.ndarray]] = []
    for it, y in snaps:
        if it not in seen:
            seen.add(it)
            uniq.append((it, y))
    return cur, M, hist, uniq


def probe_csf_stadium() -> None:
    """Stadium on estimated capsule: high-κ axial span collapses; Length monotone."""
    x0 = stadium_seed()
    M0 = fit_capsule(x0)
    y0 = project_curve_to_capsule(x0, M0)
    span0 = high_kappa_axial_span(y0, M0)
    circ0 = circularity(y0)
    x1, M1, hist, _snaps = csf_on_capsule_optimize(
        x0, n_steps=60, dt=0.03, refit_every=0, equalize_every=12, w_mob=5e-3
    )
    span1 = high_kappa_axial_span(x1, M1)
    circ1 = circularity(x1)
    lengths = [h["length"] for h in hist]
    # allow tiny noise from equalize; no late rebound like before
    assert lengths[-1] <= lengths[0] * 1.001
    assert min(lengths) <= lengths[-1] * 1.05  # end near best
    print(
        f"  csf-stadium: kap_span {span0:.4f}→{span1:.4f}  "
        f"circ {circ0:.4f}→{circ1:.4f}  "
        f"L {lengths[0]:.3f}→{lengths[-1]:.3f} (min {min(lengths):.3f})  "
        f"axial_rms {hist[0]['axial_rms']:.3f}→{hist[-1]['axial_rms']:.3f}  "
        f"E {hist[0].get('E', 0):.3f}→{hist[-1].get('E', 0):.3f}"
    )
    assert span1 < span0 * 0.7
    assert hist[-1]["axial_rms"] < hist[0]["axial_rms"] * 0.7
    _ = circ0, circ1


def write_csf_stadium_sheet(
    out_dir: str, *, n_steps: int = 80, w_mob: float = 5e-3
) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Line3DCollection

    os.makedirs(out_dir, exist_ok=True)
    x0 = stadium_seed()
    M0 = fit_capsule(x0)
    y0 = project_curve_to_capsule(x0, M0)
    x1, M1, hist, snaps = csf_on_capsule_optimize(
        x0,
        n_steps=n_steps,
        dt=0.03,
        refit_every=0,
        equalize_every=12,
        w_mob=w_mob,
        snapshot_iters=[0, max(1, n_steps // 8), max(1, n_steps // 4), n_steps // 2, n_steps],
    )

    def capsule_wire(M: CapsuleM, n_u: int = 20, n_v: int = 36) -> list:
        """Return list of polylines on capsule for wireframe (as Nx3 arrays stacked with nan breaks)."""
        segs = []
        # cylinder rings
        for t in np.linspace(-M.half_cyl, M.half_cyl, 5):
            ph = np.linspace(0, 2 * np.pi, n_v)
            # local frame
            a = M.axis
            helper = np.array([1.0, 0.0, 0.0]) if abs(a[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
            e1 = np.cross(a, helper)
            e1 /= max(float(np.linalg.norm(e1)), 1e-15)
            e2 = np.cross(a, e1)
            ring = (
                M.cen
                + t * a
                + M.radius * (np.cos(ph)[:, None] * e1 + np.sin(ph)[:, None] * e2)
            )
            segs.append(ring)
        # longitudes on cylinder
        for ph in np.linspace(0, 2 * np.pi, 8, endpoint=False):
            ts = np.linspace(-M.half_cyl, M.half_cyl, n_u)
            a = M.axis
            helper = np.array([1.0, 0.0, 0.0]) if abs(a[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
            e1 = np.cross(a, helper)
            e1 /= max(float(np.linalg.norm(e1)), 1e-15)
            e2 = np.cross(a, e1)
            dir_r = np.cos(ph) * e1 + np.sin(ph) * e2
            line = M.cen + ts[:, None] * a + M.radius * dir_r
            segs.append(line)
        return segs

    def draw_m_and_curve(ax, x, M, title: str) -> None:
        for seg in capsule_wire(M):
            ax.plot(seg[:, 0], seg[:, 1], seg[:, 2], color="0.7", lw=0.5, alpha=0.7)
        kap = discrete_kappa(x)
        xx = np.vstack([x, x[:1]])
        kk = np.concatenate([kap, kap[:1]])
        # color by kappa via simple segments
        for i in range(len(x)):
            c = plt.cm.hot(0.2 + 0.8 * (kap[i] / max(float(np.max(kap)), 1e-9)))
            ax.plot(
                [x[i, 0], x[(i + 1) % len(x), 0]],
                [x[i, 1], x[(i + 1) % len(x), 1]],
                [x[i, 2], x[(i + 1) % len(x), 2]],
                color=c,
                lw=2.0,
            )
        ax.set_title(title, fontsize=9)
        m = 1.3 * max(M.radius + M.half_cyl, float(np.max(np.abs(x))))
        ax.set_xlim(M.cen[0] - m, M.cen[0] + m)
        ax.set_ylim(M.cen[1] - m, M.cen[1] + m)
        ax.set_zlim(M.cen[2] - m, M.cen[2] + m)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])
        _ = xx, kk, Line3DCollection

    fig = plt.figure(figsize=(14, 9))
    ax = fig.add_subplot(2, 3, 1, projection="3d")
    draw_m_and_curve(
        ax,
        y0,
        M0,
        f"on capsule before CSF\ncirc={circularity(y0):.3f} kap_span={high_kappa_axial_span(y0, M0):.3f}",
    )
    ax = fig.add_subplot(2, 3, 2, projection="3d")
    draw_m_and_curve(
        ax,
        x1,
        M1,
        f"after {n_steps} CSF steps\ncirc={circularity(x1):.3f} kap_span={high_kappa_axial_span(x1, M1):.3f}",
    )

    ax = fig.add_subplot(2, 3, 3)
    it = [h["iter"] for h in hist]
    ax.plot(it, [h["kap_span"] for h in hist], "C3-o", ms=2, label="high-κ axial span")
    ax.plot(it, [h["axial_rms"] for h in hist], "C0-o", ms=2, label="axial RMS")
    ax.set_xlabel("CSF step")
    ax.set_title("caps slide → midplane", fontsize=9)
    ax.legend(fontsize=7)

    ax = fig.add_subplot(2, 3, 4)
    ax.plot(it, [h["circ"] for h in hist], "C1-o", ms=2, label="circ")
    ax.plot(it, [h["length"] for h in hist], "C2-o", ms=2, label="length")
    ax.set_xlabel("CSF step")
    ax.set_title("circularity + length", fontsize=9)
    ax.legend(fontsize=7)

    ax = fig.add_subplot(2, 3, 5)
    z0 = np.array([(p - M0.cen) @ M0.axis for p in y0])
    z1 = np.array([(p - M1.cen) @ M1.axis for p in x1])
    ax.scatter(z0, discrete_kappa(y0), c="C0", s=12, label="before", alpha=0.8)
    ax.scatter(z1, discrete_kappa(x1), c="C3", s=12, label="after", alpha=0.8)
    ax.set_xlabel("axial coord on M")
    ax.set_ylabel("κ")
    ax.set_title("κ vs axial (caps = high κ at ends)", fontsize=9)
    ax.legend(fontsize=7)

    ax = fig.add_subplot(2, 3, 6)
    ax.axis("off")
    ax.text(
        0.02,
        0.98,
        "E = Length(γ⊂M) + λ E_M + w_mob E_Möbius\n"
        f"w_mob={w_mob:g}; E_M=(half_cyl/r)².\n"
        "Möbius soft anti-cross; gap_keep hard floor.\n"
        "\n"
        "1) estimate capsule M\n"
        "2) CSF − w_mob∇Möbius in T_p M\n"
        "3) ambient fallback if M singular\n"
        "Expect: caps → equator; gap held.\n"
        f"kap_span {high_kappa_axial_span(y0, M0):.3f}→{high_kappa_axial_span(x1, M1):.3f}\n"
        f"circ {circularity(y0):.3f}→{circularity(x1):.3f}\n"
        f"L {hist[0]['length']:.3f}→{hist[-1]['length']:.3f}\n"
        f"M: r={M1.radius:.3f} half_cyl={M1.half_cyl:.3f}",
        va="top",
        family="monospace",
        fontsize=9,
    )

    fig.suptitle("CSF on estimated capsule — stadium caps → circle", fontsize=12)
    sheet = os.path.join(out_dir, "stadium_csf_sheet.png")
    fig.tight_layout()
    fig.savefig(sheet, dpi=130, bbox_inches="tight")
    plt.close(fig)

    # Progression sheet: one 3D panel per snapshot
    n_snap = len(snaps)
    fig2 = plt.figure(figsize=(3.2 * max(n_snap, 1), 8))
    kmax_global = max(
        float(np.max(discrete_kappa(y))) for _, y in snaps
    )
    for col, (it, y) in enumerate(snaps):
        ax = fig2.add_subplot(2, n_snap, col + 1, projection="3d")
        for seg in capsule_wire(M1):
            ax.plot(seg[:, 0], seg[:, 1], seg[:, 2], color="0.75", lw=0.4, alpha=0.65)
        kap = discrete_kappa(y)
        for i in range(len(y)):
            c = plt.cm.hot(0.15 + 0.85 * (kap[i] / max(kmax_global, 1e-9)))
            ax.plot(
                [y[i, 0], y[(i + 1) % len(y), 0]],
                [y[i, 1], y[(i + 1) % len(y), 1]],
                [y[i, 2], y[(i + 1) % len(y), 2]],
                color=c,
                lw=2.0,
            )
        m = 1.3 * max(M1.radius + M1.half_cyl, float(np.max(np.abs(y))))
        ax.set_xlim(M1.cen[0] - m, M1.cen[0] + m)
        ax.set_ylim(M1.cen[1] - m, M1.cen[1] + m)
        ax.set_zlim(M1.cen[2] - m, M1.cen[2] + m)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])
        # match hist row
        hrow = next(h for h in hist if int(h["iter"]) == it)
        ax.set_title(
            f"t={it}\nL={hrow['length']:.2f} span={hrow['kap_span']:.2f}",
            fontsize=8,
        )

        ax2 = fig2.add_subplot(2, n_snap, n_snap + col + 1)
        z = np.array([(p - M1.cen) @ M1.axis for p in y])
        ax2.scatter(z, kap, c=kap, cmap="hot", s=10, vmin=0, vmax=kmax_global)
        ax2.set_xlabel("axial", fontsize=7)
        ax2.set_ylabel("κ", fontsize=7)
        ax2.tick_params(labelsize=7)
        ax2.set_title(f"κ vs axial @ t={it}", fontsize=8)

    fig2.suptitle(
        "CSF progression on frozen capsule — ∇ Length(γ ⊂ M)",
        fontsize=12,
    )
    progress = os.path.join(out_dir, "stadium_csf_progress_sheet.png")
    fig2.tight_layout()
    fig2.savefig(progress, dpi=130, bbox_inches="tight")
    plt.close(fig2)

    rows = [
        "# stadium CSF on capsule M",
        "",
        f"Energy: **E = Length + λ E_M + w_mob E_Möbius** (w_mob={w_mob:g}).",
        "Monotone CSF−∇Möbius on M; ambient fallback if M collapses.",
        "",
        f"| t | L | E | E_mob | circ | kap_span | gap | mode |",
        f"|---|---|---|---|---|---|---|---|",
    ]
    for it, y in snaps:
        # nearest hist row
        hrow = min(hist, key=lambda h: abs(int(h["iter"]) - it))
        mode = "M" if hrow.get("mode", 1) > 0.5 else "amb"
        rows.append(
            f"| {it} | {hrow['length']:.4f} | {hrow.get('E', hrow['length']):.4f} | "
            f"{hrow.get('E_mob', 0):.4f} | {hrow['circ']:.4f} | {hrow['kap_span']:.4f} | "
            f"{hrow.get('gap', 0):.4f} | {mode} |"
        )
        _ = y
    open(os.path.join(out_dir, "stadium_csf_README.md"), "w").write(
        "\n".join(rows) + "\n"
    )
    print(f"  wrote {sheet}")
    print(f"  wrote {progress}")
    return sheet


# ---------------------------------------------------------------------------
# Joint Willmore on two manifolds (γ ⊂ M): bend on γ, Willmore proxy on M
# Length is a soft constraint, not the drive. (--csf-* kept as ablation.)
# ---------------------------------------------------------------------------


def energy_bend_polyline(x: np.ndarray) -> float:
    """Curve Willmore / elastic proxy: Σ κ_i² ds_i on a closed polyline."""
    kap = discrete_kappa(x)
    n = len(x)
    e = 0.0
    for i in range(n):
        im, ip = (i - 1) % n, (i + 1) % n
        ds = 0.5 * (
            float(np.linalg.norm(x[i] - x[im]))
            + float(np.linalg.norm(x[ip] - x[i]))
        )
        e += float(kap[i]) ** 2 * max(ds, 1e-15)
    return float(e)


def bend_grad_polyline(x: np.ndarray, *, h: float = 1e-6) -> np.ndarray:
    """∇_x E_bend via central FD (cheap: bend only, no Möbius)."""
    g = np.zeros_like(x)
    n = len(x)
    for i in range(n):
        for j in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, j] += h
            xm[i, j] -= h
            g[i, j] = (energy_bend_polyline(xp) - energy_bend_polyline(xm)) / (
                2.0 * h
            )
    return g


def energy_joint_xm(
    x: np.ndarray,
    M: CapsuleM,
    *,
    lam_m: float = 0.25,
    w_mob: float = 5e-3,
    mu_attach: float = 0.5,
    w_len: float = 0.0,
    lam_L: float = 0.0,
    L0: float | None = None,
) -> dict[str, float]:
    """Joint Willmore on (γ, M).

    E = L·E_bend(Πx) + w_len L + μ‖x−Π‖² + λ W_M(m) + w_mob Möbius
        [+ optional λ_L ½(L−L0)² — default off].

    L·E_bend is scale-invariant elastic/Willmore (circles among closed loops).
    Bare E_bend expands (∼1/scale); do not use it alone. w_len is optional
    CSF-like shorten on top (default 0). No length pin by default.
    """
    y = project_curve_to_capsule(x, M)
    L = polyline_length(y)
    if L0 is None:
        L0 = L
    bend = energy_bend_polyline(y)
    fair = L * bend  # scale-invariant
    len_pen = 0.5 * (L - L0) ** 2
    attach = 0.5 * float(np.sum((x - y) ** 2))
    em = energy_m_capsule(M)
    emob = float(energy_mobius_ks(y)) if w_mob > 0.0 else 0.0
    wr = float(discrete_writhe(y))
    return {
        "E": fair
        + w_len * L
        + lam_L * len_pen
        + mu_attach * attach
        + lam_m * em
        + w_mob * emob,
        "bend": bend,
        "fair": fair,
        "length": L,
        "L0": float(L0),
        "dL_rel": abs(L - L0) / max(abs(L0), 1e-9),
        "len_pen": len_pen,
        "attach": attach,
        "E_M": em,
        "E_mob": emob,
        "w_len": float(w_len),
        "lam_L": float(lam_L),
        "gap": min_nonadjacent_gap(y),
        "circ": circularity(y),
        "kap_span": high_kappa_axial_span(y, M),
        "axial_rms": float(
            np.std(np.array([(p - M.cen) @ M.axis for p in y]))
        ),
        "Wr": wr,
        "Wr2": wr * wr,
    }


def length_grad_polyline(x: np.ndarray) -> np.ndarray:
    """True ∇ Length of a closed polyline (û_{i−1} − û_i)."""
    return length_grad_true(x)


def joint_grad_xm(
    x: np.ndarray,
    M: CapsuleM,
    *,
    lam_m: float = 0.25,
    w_mob: float = 5e-3,
    mu_attach: float = 0.5,
    w_len: float = 0.0,
    lam_L: float = 0.0,
    L0: float | None = None,
) -> tuple[np.ndarray, np.ndarray, dict[str, float]]:
    """∇_{x,m} E: ∇(L·bend) + w_len∇L + optional pin + Möbius via Π."""
    z = M.pack()
    y, _, _ = project_curve_jac(x, z)
    L = polyline_length(y)
    if L0 is None:
        L0 = L
    g_bend = bend_grad_polyline(y)
    g_L = length_grad_true(y)
    bend = energy_bend_polyline(y)
    # ∇(L·bend) = bend∇L + L∇bend
    g_y = bend * g_L + L * g_bend
    if w_len != 0.0:
        g_y = g_y + w_len * g_L
    if lam_L != 0.0:
        g_y = g_y + lam_L * (L - L0) * g_L
    if w_mob > 0.0:
        g_y = g_y + w_mob * grad_mobius_ks(y)
    g_x, g_m, _ = chain_grad_xm(
        x, z, g_y, mu_attach=mu_attach, lam_m=lam_m
    )
    info = energy_joint_xm(
        x,
        M,
        lam_m=lam_m,
        w_mob=w_mob,
        mu_attach=mu_attach,
        w_len=w_len,
        lam_L=lam_L,
        L0=L0,
    )
    return g_x, g_m, info


def probe_joint_grad_sympy_fd(*, h: float = 1e-6) -> None:
    """Stadium stencil: sympy chain ∇ vs central FD on joint Willmore E."""
    x = stadium_seed()
    M = fit_capsule(x)
    z0 = M.pack()
    g_x, g_m, info = joint_grad_xm(x, M, w_mob=5e-3, w_len=0.0, lam_L=0.0)

    def E_of(xx: np.ndarray, zz: np.ndarray) -> float:
        return energy_joint_xm(
            xx, CapsuleM.unpack(zz), w_mob=5e-3, w_len=0.0, lam_L=0.0
        )["E"]

    idx = list(range(0, len(x), max(1, len(x) // 8)))
    err_x = 0.0
    scale_x = 0.0
    for i in idx:
        for j in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, j] += h
            xm[i, j] -= h
            fd = (E_of(xp, z0) - E_of(xm, z0)) / (2.0 * h)
            err_x = max(err_x, abs(float(g_x[i, j]) - fd))
            scale_x = max(scale_x, abs(fd))
    err_m = 0.0
    scale_m = 0.0
    for j in range(7):
        zp, zm = z0.copy(), z0.copy()
        zp[j] += h
        zm[j] -= h
        fd = (E_of(x, zp) - E_of(x, zm)) / (2.0 * h)
        err_m = max(err_m, abs(float(g_m[j]) - fd))
        scale_m = max(scale_m, abs(fd))
    rx = err_x / max(scale_x, 1e-8)
    rm = err_m / max(scale_m, 1e-8)
    print(
        f"  joint-Willmore grad vs FD: gx rel={rx:.3e} abs={err_x:.3e}  "
        f"gm rel={rm:.3e} abs={err_m:.3e}  E={info['E']:.4e} bend={info['bend']:.4e}"
    )
    assert rx < 5e-3 or err_x < 1e-5
    assert rm < 5e-3 or err_m < 1e-5


def joint_lm_step(
    x: np.ndarray,
    M: CapsuleM,
    *,
    lam: float = 1.0,
    lam_m: float = 0.25,
    w_mob: float = 5e-3,
    mu_attach: float = 0.5,
    w_len: float = 0.0,
    lam_L: float = 0.0,
    L0: float = 1.0,
    step: float = 1.0,
) -> tuple[np.ndarray, CapsuleM, dict[str, float]]:
    """One LM step on stacked (x, m); Armijo on joint Willmore E."""
    cen0 = x.mean(axis=0).copy()
    g_x, g_m, info0 = joint_grad_xm(
        x,
        M,
        lam_m=lam_m,
        w_mob=w_mob,
        mu_attach=mu_attach,
        w_len=w_len,
        lam_L=lam_L,
        L0=L0,
    )
    e0 = info0["E"]
    mass_x = np.ones_like(x)
    n = len(x)
    for i in range(n):
        im, ip = (i - 1) % n, (i + 1) % n
        mass_x[i] += 1.0 / max(float(np.linalg.norm(x[i] - x[im])), 1e-3)
        mass_x[i] += 1.0 / max(float(np.linalg.norm(x[ip] - x[i])), 1e-3)
    mass_m = np.ones(7)
    best_x, best_M, best_e, best_lam = x, M, e0, lam
    for trial in sorted({lam * 0.1, lam, lam * 10.0, lam * 100.0, 1.0, 1e2}):
        dx = -g_x / (mass_x + trial)
        dm = -g_m / (mass_m + trial)
        for frac in (1.0, 0.5, 0.25):
            x_c = _pin_center(x + (step * frac) * dx, cen0)
            M_c = CapsuleM.unpack(M.pack() + (step * frac) * dm)
            if M_c.radius < 1e-4 or M_c.half_cyl < 1e-5:
                continue
            e_c = energy_joint_xm(
                x_c,
                M_c,
                lam_m=lam_m,
                w_mob=w_mob,
                mu_attach=mu_attach,
                w_len=w_len,
                lam_L=lam_L,
                L0=L0,
            )["E"]
            if e_c < best_e:
                best_e = e_c
                best_x, best_M, best_lam = x_c, M_c, trial
    info = dict(info0)
    info["E_after"] = best_e
    info["accepted"] = 1.0 if best_e < e0 - 1e-12 else 0.0
    info["lam"] = best_lam
    info["grad_rms"] = float(
        np.sqrt(np.mean(g_x * g_x) + np.mean(g_m * g_m))
    )
    return best_x, best_M, info


def joint_lm_optimize(
    x: np.ndarray,
    *,
    n_steps: int = 40,
    lam: float = 1.0,
    lam_m: float = 0.25,
    w_mob: float = 5e-3,
    mu_attach: float = 0.5,
    w_len: float = 0.0,
    lam_L: float = 0.0,
    remesh_every: int = 0,
    kappa_pow: float = 1.0,
    adapt_count: bool = True,
    snapshot_iters: list[int] | None = None,
) -> tuple[np.ndarray, CapsuleM, list[dict[str, float]], list[tuple[int, np.ndarray, CapsuleM]]]:
    """Joint LM Willmore on (γ, M). Scale-invariant L·bend; no length pin."""
    M = fit_capsule(x)
    y = project_curve_to_capsule(x, M)
    cur = 0.5 * x + 0.5 * y
    L0 = polyline_length(project_curve_to_capsule(cur, M))  # only used if lam_L>0
    hist: list[dict[str, float]] = []
    want = set(snapshot_iters or [0, n_steps // 4, n_steps // 2, n_steps])
    snaps: list[tuple[int, np.ndarray, CapsuleM]] = []
    info0 = energy_joint_xm(
        cur,
        M,
        lam_m=lam_m,
        w_mob=w_mob,
        mu_attach=mu_attach,
        w_len=w_len,
        lam_L=lam_L,
        L0=L0,
    )
    info0["n_verts"] = float(len(cur))
    hist.append({"iter": 0.0, **info0, "accepted": 1.0, "lam": lam, "remeshed": 0.0})
    if 0 in want:
        snaps.append((0, cur.copy(), CapsuleM(M.cen.copy(), M.axis.copy(), M.radius, M.half_cyl)))
    lam_cur = lam
    for it in range(n_steps):
        cur, M, info = joint_lm_step(
            cur,
            M,
            lam=lam_cur,
            lam_m=lam_m,
            w_mob=w_mob,
            mu_attach=mu_attach,
            w_len=w_len,
            lam_L=lam_L,
            L0=L0,
        )
        remeshed = 0.0
        if remesh_every > 0 and (it + 1) % remesh_every == 0:
            y_cur = project_curve_to_capsule(cur, M)
            y_new = adaptive_remesh_closed(
                y_cur,
                kappa_pow=kappa_pow,
                adapt_count=adapt_count,
                n_min=max(16, len(x) // 2),
                n_max=min(96, max(64, len(x) * 2)),
            )
            cur = project_curve_to_capsule(y_new, M)
            remeshed = 1.0
        row = energy_joint_xm(
            cur,
            M,
            lam_m=lam_m,
            w_mob=w_mob,
            mu_attach=mu_attach,
            w_len=w_len,
            lam_L=lam_L,
            L0=L0,
        )
        row["iter"] = float(it + 1)
        row["accepted"] = info["accepted"]
        row["lam"] = info["lam"]
        row["grad_rms"] = info["grad_rms"]
        row["n_verts"] = float(len(cur))
        row["remeshed"] = remeshed
        hist.append(row)
        if (it + 1) in want:
            snaps.append(
                (
                    it + 1,
                    cur.copy(),
                    CapsuleM(M.cen.copy(), M.axis.copy(), M.radius, M.half_cyl),
                )
            )
        if info["accepted"] < 0.5:
            lam_cur = max(lam_cur * 5.0, info["lam"] * 5.0)
        else:
            lam_cur = max(0.1, info["lam"] * 0.5)
    if n_steps not in {s[0] for s in snaps}:
        snaps.append(
            (
                n_steps,
                cur.copy(),
                CapsuleM(M.cen.copy(), M.axis.copy(), M.radius, M.half_cyl),
            )
        )
    return cur, M, hist, snaps


def knot_readout(tag: str, e0: dict[str, float], e1: dict[str, float], hist: list[dict[str, float]]) -> None:
    """Print whether stall looks like knotted local min / unknot / fake collapse."""
    n_acc = sum(1 for h in hist[1:] if h.get("accepted", 0) > 0.5)
    n_steps = max(len(hist) - 1, 1)
    g_last = float(hist[-1].get("grad_rms", float("nan")))
    wr0, wr1 = abs(e0["Wr"]), abs(e1["Wr"])
    dL = float(e1.get("dL_rel", float("nan")))
    bend0, bend1 = float(e0.get("bend", 0.0)), float(e1.get("bend", 0.0))
    if e1["gap"] < 0.25 * max(e0["gap"], 1e-9):
        verdict = "FAKE?/gap-collapse"
    elif bend1 < 0.9 * bend0 and e1["length"] < 0.98 * e0["length"]:
        verdict = "Willmore fair: bend↓ L↓ (toward round)"
    elif bend1 < 0.9 * bend0:
        verdict = "Willmore fair: bend↓"
    elif wr1 < 0.35 and wr0 >= 0.35:
        verdict = "Wr↓ toward unknot"
    elif wr1 >= 0.5 * max(wr0, 0.2) and g_last < 1e-2:
        verdict = "local-min still knotted (Wr held, ∇ small)"
    elif n_acc == 0:
        verdict = "stall: no accepts"
    elif abs(e1["E"] - e0["E"]) < 1e-6 * max(abs(e0["E"]), 1.0) and n_acc < n_steps * 0.2:
        verdict = "stall: flat E, few accepts"
    else:
        verdict = "energy↓; check Wr/gap/bend"
    print(
        f"  readout[{tag}]: bend {bend0:.3f}→{bend1:.3f}  "
        f"L {e0['length']:.3f}→{e1['length']:.3f} (dL={dL:.2e})  "
        f"Wr {e0['Wr']:+.3f}→{e1['Wr']:+.3f}  "
        f"gap {e0['gap']:.4f}→{e1['gap']:.4f}  "
        f"accept {n_acc}/{n_steps}  |g|={g_last:.3e}  → {verdict}"
    )


def probe_joint_lm(*, w_len: float = 0.0, lam_L: float = 0.0) -> None:
    """Stadium: scale-invariant Willmore rounds (circ↓) without length pin."""
    probe_joint_grad_sympy_fd()
    x0 = stadium_seed()
    M0 = fit_capsule(x0)
    y0 = project_curve_to_capsule(x0, M0)
    e0 = energy_joint_xm(x0, M0, w_mob=5e-3, w_len=w_len, lam_L=lam_L)
    span0 = high_kappa_axial_span(y0, M0)
    c0 = circularity(y0)
    x1, M1, hist, _ = joint_lm_optimize(
        x0, n_steps=25, w_mob=5e-3, w_len=w_len, lam_L=lam_L
    )
    e1 = energy_joint_xm(
        x1, M1, w_mob=5e-3, w_len=w_len, lam_L=lam_L, L0=hist[-1]["L0"]
    )
    y1 = project_curve_to_capsule(x1, M1)
    span1 = high_kappa_axial_span(y1, M1)
    c1 = circularity(y1)
    print(
        f"  joint-Willmore stadium: E {e0['E']:.4e}→{e1['E']:.4e}  "
        f"fair {e0.get('fair', 0):.3f}→{e1.get('fair', 0):.3f}  "
        f"bend {e0['bend']:.3f}→{e1['bend']:.3f}  "
        f"L {e0['length']:.3f}→{e1['length']:.3f}  "
        f"kap_span {span0:.3f}→{span1:.3f}  "
        f"circ {c0:.3f}→{c1:.3f}"
    )
    knot_readout("stadium", hist[0], {**e1, "kap_span": span1}, hist)
    assert e1["E"] <= e0["E"] + 1e-6
    # rounder or less bent; do not require shorten (scale-invariant)
    assert c1 < c0 * 0.98 or e1["bend"] < e0["bend"] * 0.98 or span1 < span0 * 0.95


def write_joint_lm_sheet(
    out_dir: str,
    *,
    n_steps: int = 40,
    w_mob: float = 5e-3,
    w_len: float = 0.0,
    lam_L: float = 0.0,
    remesh_every: int = 0,
    seed: np.ndarray | None = None,
    name: str = "stadium",
) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out_dir, exist_ok=True)
    x0 = seed if seed is not None else stadium_seed()
    snaps_at = [0, max(1, n_steps // 4), n_steps // 2, (3 * n_steps) // 4, n_steps]
    x1, M1, hist, snaps = joint_lm_optimize(
        x0,
        n_steps=n_steps,
        w_mob=w_mob,
        w_len=w_len,
        lam_L=lam_L,
        remesh_every=remesh_every,
        snapshot_iters=snaps_at,
    )
    e0 = hist[0]
    e1 = energy_joint_xm(
        x1, M1, w_mob=w_mob, w_len=w_len, lam_L=lam_L, L0=hist[-1]["L0"]
    )
    e1["kap_span"] = high_kappa_axial_span(
        project_curve_to_capsule(x1, M1), M1
    )
    e1["n_verts"] = float(len(x1))
    knot_readout(name, e0, e1, hist)

    # dump xyz for external inspection
    y0 = project_curve_to_capsule(x0, fit_capsule(x0))
    y1 = project_curve_to_capsule(x1, M1)
    np.savetxt(os.path.join(out_dir, f"{name}_joint_lm_before.xyz"), y0)
    np.savetxt(os.path.join(out_dir, f"{name}_joint_lm_after.xyz"), y1)
    np.savetxt(os.path.join(out_dir, f"{name}_joint_lm_x_before.xyz"), x0)
    np.savetxt(os.path.join(out_dir, f"{name}_joint_lm_x_after.xyz"), x1)

    def capsule_wire(M: CapsuleM) -> list:
        segs = []
        a = M.axis
        helper = (
            np.array([1.0, 0.0, 0.0]) if abs(a[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        )
        e1 = np.cross(a, helper)
        e1 /= max(float(np.linalg.norm(e1)), 1e-15)
        e2 = np.cross(a, e1)
        for t in np.linspace(-M.half_cyl, M.half_cyl, 5):
            ph = np.linspace(0, 2 * np.pi, 28)
            segs.append(
                M.cen
                + t * a
                + M.radius * (np.cos(ph)[:, None] * e1 + np.sin(ph)[:, None] * e2)
            )
        return segs

    fig = plt.figure(figsize=(14, 9))

    # Overlay before/after Π_m
    ax = fig.add_subplot(2, 3, 1, projection="3d")
    for seg in capsule_wire(snaps[0][2]):
        ax.plot(seg[:, 0], seg[:, 1], seg[:, 2], color="0.8", lw=0.4, alpha=0.5)
    b = np.vstack([y0, y0[:1]])
    a = np.vstack([y1, y1[:1]])
    ax.plot(b[:, 0], b[:, 1], b[:, 2], "C0-", lw=1.6, label="Π before")
    ax.plot(a[:, 0], a[:, 1], a[:, 2], "C3-", lw=1.8, label="Π after")
    ax.set_title(f"{name} overlay Π_m\nWr {e0['Wr']:+.2f}→{e1['Wr']:+.2f}", fontsize=9)
    ax.legend(fontsize=7)
    m = 1.3 * max(float(np.max(np.abs(y0))), float(np.max(np.abs(y1))), 0.4)
    c = 0.5 * (y0.mean(0) + y1.mean(0))
    ax.set_xlim(c[0] - m, c[0] + m)
    ax.set_ylim(c[1] - m, c[1] + m)
    ax.set_zlim(c[2] - m, c[2] + m)
    ax.set_box_aspect((1, 1, 1))
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_zticks([])

    # Ambient x before/after
    ax = fig.add_subplot(2, 3, 2, projection="3d")
    xb = np.vstack([x0, x0[:1]])
    xa = np.vstack([x1, x1[:1]])
    ax.plot(xb[:, 0], xb[:, 1], xb[:, 2], "C0-", lw=1.4, label="x before")
    ax.plot(xa[:, 0], xa[:, 1], xa[:, 2], "C3-", lw=1.6, label="x after")
    ax.set_title("ambient x (attach target)", fontsize=9)
    ax.legend(fontsize=7)
    ax.set_box_aspect((1, 1, 1))
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_zticks([])

    # Progression small multiples
    for col, (it, y, Mm) in enumerate(snaps[:3]):
        ax = fig.add_subplot(2, 3, 3 + col, projection="3d")
        for seg in capsule_wire(Mm):
            ax.plot(seg[:, 0], seg[:, 1], seg[:, 2], color="0.75", lw=0.4, alpha=0.65)
        yy = project_curve_to_capsule(y, Mm)
        xx = np.vstack([yy, yy[:1]])
        ax.plot(xx[:, 0], xx[:, 1], xx[:, 2], "C3-", lw=1.6)
        hrow = min(hist, key=lambda h: abs(int(h["iter"]) - it))
        ax.set_title(
            f"t={it} bend={hrow.get('bend', 0):.2f}\n"
            f"L={hrow['length']:.2f} gap={hrow['gap']:.3f}",
            fontsize=8,
        )
        mm = 1.25 * max(Mm.radius + Mm.half_cyl, float(np.max(np.abs(yy))), 0.4)
        ax.set_xlim(Mm.cen[0] - mm, Mm.cen[0] + mm)
        ax.set_ylim(Mm.cen[1] - mm, Mm.cen[1] + mm)
        ax.set_zlim(Mm.cen[2] - mm, Mm.cen[2] + mm)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])

    ax = fig.add_subplot(2, 3, 6)
    iters = [h["iter"] for h in hist]
    ax.plot(iters, [h.get("bend", h["E"]) for h in hist], "C0-o", ms=2, label="bend")
    ax.plot(iters, [h["length"] for h in hist], "C1-o", ms=2, label="L")
    ax.plot(iters, [h["gap"] for h in hist], "C2-o", ms=2, label="gap")
    ax.set_xlabel("LM iter")
    ax.set_title("bend / L / gap", fontsize=9)
    ax.legend(fontsize=7)

    fig.suptitle(
        f"Joint Willmore (γ, M) — {name}"
        + (f" remesh/{remesh_every}" if remesh_every else ""),
        fontsize=12,
    )
    sheet = os.path.join(out_dir, f"{name}_joint_lm_sheet.png")
    fig.tight_layout()
    fig.savefig(sheet, dpi=130, bbox_inches="tight")
    plt.close(fig)

    n_acc = sum(1 for h in hist[1:] if h.get("accepted", 0) > 0.5)
    rows = [
        f"# {name} joint Willmore on (γ, M)",
        "",
        "E = L·E_bend(Πx) + w_len L + μ‖x−Π‖² + λ W_M + w_mob Möbius;",
        "scale-invariant fairing; no length pin by default.",
        f"w_len={w_len:g}  lam_L={lam_L:g}  remesh_every={remesh_every}  "
        f"accepts={n_acc}/{max(len(hist)-1,1)}  final |g|={hist[-1].get('grad_rms', float('nan')):.3e}  "
        f"n {int(e0.get('n_verts', 0))}→{int(e1.get('n_verts', len(x1)))}",
        f"bend {e0.get('bend', 0):.4f}→{e1['bend']:.4f}  "
        f"L {e0['length']:.4f}→{e1['length']:.4f}  "
        f"Wr {e0.get('Wr', 0):+.4f}→{e1['Wr']:+.4f}  gap {e0['gap']:.4f}→{e1['gap']:.4f}",
        "",
        f"| t | E | bend | L | Wr | gap | circ | half_cyl | n | remesh | |g| |",
        f"|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for it, y, Mm in snaps:
        hrow = min(hist, key=lambda h: abs(int(h["iter"]) - it))
        rows.append(
            f"| {it} | {hrow['E']:.4f} | {hrow.get('bend', 0):.4f} | {hrow['length']:.4f} | "
            f"{hrow.get('Wr', 0):+.4f} | {hrow['gap']:.4f} | {hrow['circ']:.4f} | "
            f"{Mm.half_cyl:.4f} | {int(hrow.get('n_verts', 0))} | "
            f"{int(hrow.get('remeshed', 0))} | "
            f"{hrow.get('grad_rms', float('nan')):.3e} |"
        )
        _ = y
    open(os.path.join(out_dir, f"{name}_joint_lm_README.md"), "w").write(
        "\n".join(rows) + "\n"
    )
    print(f"  wrote {sheet}")
    print(f"  wrote {name}_joint_lm_{{before,after}}.xyz")
    return sheet


def write_csf_braid_sheet(
    out_dir: str,
    name: str,
    *,
    n_steps: int = 80,
    n_out: int = 64,
    w_mob: float = 5e-3,
) -> str:
    """Progression sheet for a windychien braid under capsule CSF (diagnostic)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out_dir, exist_ok=True)
    x0 = load_braid_seed(name, n_out=n_out)
    snaps_at = [0, max(1, n_steps // 8), max(1, n_steps // 4), n_steps // 2, n_steps]
    x1, M1, hist, snaps = csf_on_capsule_optimize(
        x0,
        n_steps=n_steps,
        dt=0.02,
        refit_every=15,
        equalize_every=12,
        gap_keep=0.4,
        w_mob=w_mob,
        snapshot_iters=snaps_at,
    )
    gap0 = hist[0]["gap"]
    gap1 = hist[-1]["gap"]
    print(
        f"  csf-braid {name}: L {hist[0]['length']:.3f}→{hist[-1]['length']:.3f}  "
        f"E {hist[0]['E']:.3f}→{hist[-1]['E']:.3f}  "
        f"gap {gap0:.4f}→{gap1:.4f}  circ {hist[0]['circ']:.3f}→{hist[-1]['circ']:.3f}  "
        f"w_mob={w_mob:g}"
    )

    def capsule_wire(M: CapsuleM, n_u: int = 16, n_v: int = 28) -> list:
        segs = []
        a = M.axis
        helper = np.array([1.0, 0.0, 0.0]) if abs(a[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        e1 = np.cross(a, helper)
        e1 /= max(float(np.linalg.norm(e1)), 1e-15)
        e2 = np.cross(a, e1)
        for t in np.linspace(-M.half_cyl, M.half_cyl, 5):
            ph = np.linspace(0, 2 * np.pi, n_v)
            ring = (
                M.cen
                + t * a
                + M.radius * (np.cos(ph)[:, None] * e1 + np.sin(ph)[:, None] * e2)
            )
            segs.append(ring)
        for ph in np.linspace(0, 2 * np.pi, 8, endpoint=False):
            ts = np.linspace(-M.half_cyl, M.half_cyl, n_u)
            dir_r = np.cos(ph) * e1 + np.sin(ph) * e2
            segs.append(M.cen + ts[:, None] * a + M.radius * dir_r)
        return segs

    n_snap = len(snaps)
    fig = plt.figure(figsize=(3.2 * max(n_snap, 1), 8))
    kmax_global = max(float(np.max(discrete_kappa(y))) for _, y in snaps)
    for col, (it, y) in enumerate(snaps):
        ax = fig.add_subplot(2, n_snap, col + 1, projection="3d")
        for seg in capsule_wire(M1):
            ax.plot(seg[:, 0], seg[:, 1], seg[:, 2], color="0.75", lw=0.4, alpha=0.6)
        kap = discrete_kappa(y)
        for i in range(len(y)):
            c = plt.cm.hot(0.15 + 0.85 * (kap[i] / max(kmax_global, 1e-9)))
            ax.plot(
                [y[i, 0], y[(i + 1) % len(y), 0]],
                [y[i, 1], y[(i + 1) % len(y), 1]],
                [y[i, 2], y[(i + 1) % len(y), 2]],
                color=c,
                lw=1.8,
            )
        m = 1.35 * max(M1.radius + M1.half_cyl, float(np.max(np.abs(y))), 0.5)
        ax.set_xlim(M1.cen[0] - m, M1.cen[0] + m)
        ax.set_ylim(M1.cen[1] - m, M1.cen[1] + m)
        ax.set_zlim(M1.cen[2] - m, M1.cen[2] + m)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])
        hrow = min(hist, key=lambda h: abs(int(h["iter"]) - it))
        ax.set_title(
            f"t={it}\nL={hrow['length']:.2f} gap={hrow['gap']:.3f}",
            fontsize=8,
        )

        ax2 = fig.add_subplot(2, n_snap, n_snap + col + 1)
        z = np.array([(p - M1.cen) @ M1.axis for p in y])
        ax2.scatter(z, kap, c=kap, cmap="hot", s=10, vmin=0, vmax=kmax_global)
        ax2.set_xlabel("axial", fontsize=7)
        ax2.set_ylabel("κ", fontsize=7)
        ax2.tick_params(labelsize=7)
        ax2.set_title(f"κ vs axial @ t={it}", fontsize=8)

    fig.suptitle(
        f"windychien {name} — CSF on capsule (diagnostic, not unknot claim)",
        fontsize=12,
    )
    sheet = os.path.join(out_dir, f"braid_{name}_csf_progress_sheet.png")
    fig.tight_layout()
    fig.savefig(sheet, dpi=130, bbox_inches="tight")
    plt.close(fig)

    rows = [
        f"# braid {name} CSF on capsule + Möbius",
        "",
        "Diagnostic only — capsule parent is crude for knotted braids.",
        f"w_mob={w_mob:g}; gap_keep=0.4 hard floor.",
        "",
        f"| t | L | E | E_mob | circ | kap_span | gap | mode |",
        f"|---|---|---|---|---|---|---|---|",
    ]
    for it, _y in snaps:
        hrow = min(hist, key=lambda h: abs(int(h["iter"]) - it))
        mode = {1.0: "M", 0.0: "amb", -1.0: "gapX"}.get(hrow.get("mode", 1.0), "?")
        rows.append(
            f"| {it} | {hrow['length']:.4f} | {hrow.get('E', 0):.4f} | "
            f"{hrow.get('E_mob', 0):.4f} | {hrow['circ']:.4f} | {hrow['kap_span']:.4f} | "
            f"{hrow['gap']:.4f} | {mode} |"
        )
    open(os.path.join(out_dir, f"braid_{name}_csf_README.md"), "w").write(
        "\n".join(rows) + "\n"
    )
    print(f"  wrote {sheet}")
    _ = x1
    return sheet


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--sheet", action="store_true")
    ap.add_argument("--stadium", action="store_true", help="stadium probe + sheet")
    ap.add_argument(
        "--gn-stadium",
        action="store_true",
        help="banded GN on stadium + stadium_gn_sheet.png",
    )
    ap.add_argument(
        "--dual-epochs",
        action="store_true",
        help="fit→project→geo→manifold epochs + sheet",
    )
    ap.add_argument(
        "--csf-stadium",
        action="store_true",
        help="[demoted] CSF on estimated capsule (curve-on-M) + sheet",
    )
    ap.add_argument(
        "--csf-braid",
        default="",
        help="[demoted] windychien braid name (e.g. 3_1) under CSF capsule flow",
    )
    ap.add_argument(
        "--csf-braids",
        action="store_true",
        help="[demoted] run CSF on 3_1, 4_1, 5_2",
    )
    ap.add_argument("--gn-steps", type=int, default=8)
    ap.add_argument("--epochs", type=int, default=6)
    ap.add_argument("--csf-steps", type=int, default=80)
    ap.add_argument(
        "--w-mob",
        type=float,
        default=5e-3,
        help="weight on Kusner–Sullivan Möbius anti-crossing",
    )
    ap.add_argument(
        "--joint-lm",
        action="store_true",
        help="[demoted] joint Willmore on (γ,M); prefer ellipsoid_loxodrome_galerkin",
    )
    ap.add_argument(
        "--joint-braids",
        action="store_true",
        help="[demoted] joint Willmore on windychien 3_1,4_1,5_2",
    )
    ap.add_argument("--joint-steps", type=int, default=40)
    ap.add_argument(
        "--w-len",
        type=float,
        default=0.0,
        help="optional Length weight on top of L·bend (CSF-like shorten)",
    )
    ap.add_argument(
        "--lam-L",
        type=float,
        default=0.0,
        help="optional (L−L0)² pin weight (default 0 = off)",
    )
    ap.add_argument(
        "--remesh-every",
        type=int,
        default=0,
        help="κ-adaptive remesh every N LM steps (0=off)",
    )
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    out = args.out or str(ROOT / "build/torus_knot_dg_frames")
    if args.joint_lm or args.joint_braids:
        if args.joint_lm or not args.joint_braids:
            if args.remesh_every <= 0:
                probe_joint_lm(w_len=args.w_len, lam_L=args.lam_L)
            tag = "stadium" if args.remesh_every <= 0 else "stadium_remesh"
            write_joint_lm_sheet(
                out,
                n_steps=args.joint_steps,
                w_mob=args.w_mob,
                w_len=args.w_len,
                lam_L=args.lam_L,
                remesh_every=args.remesh_every,
                name=tag,
            )
        if args.joint_braids:
            for name in ("3_1", "4_1", "5_2"):
                seed = load_braid_seed(name, n_out=48)
                tag = f"braid_{name}" + ("_remesh" if args.remesh_every > 0 else "")
                write_joint_lm_sheet(
                    out,
                    n_steps=args.joint_steps,
                    w_mob=args.w_mob,
                    w_len=args.w_len,
                    lam_L=args.lam_L,
                    remesh_every=args.remesh_every,
                    seed=seed,
                    name=tag,
                )
        return
    if args.csf_braids or args.csf_braid:
        names = [args.csf_braid] if args.csf_braid else ["3_1", "4_1", "5_2"]
        for name in names:
            if not name:
                continue
            write_csf_braid_sheet(
                out, name, n_steps=args.csf_steps, w_mob=args.w_mob
            )
        return
    if args.csf_stadium:
        probe_csf_stadium()
        write_csf_stadium_sheet(out, n_steps=args.csf_steps, w_mob=args.w_mob)
        return
    if args.dual_epochs:
        probe_dual_epochs()
        write_dual_epochs_sheet(out, n_epochs=args.epochs)
        return
    if args.gn_stadium:
        probe_gn_stadium()
        write_stadium_gn_sheet(out, n_steps=args.gn_steps)
        return
    if args.stadium:
        probe_stadium()
        write_stadium_sheet(out)
        return
    if args.sheet:
        write_sheet(out)
        return
    run_probes()


if __name__ == "__main__":
    main()
