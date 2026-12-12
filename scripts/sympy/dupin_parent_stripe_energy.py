#!/usr/bin/env python3
"""Dupin parent patch Φ(σ,φ) + stripe γ=(σ,φ) — single conformal/Willmore energy.

Framing (decoupled):
  Parent M_k: Φ(σ,φ)=p(σ)+R(σ) N(σ,φ) with Bishop frame of the *spine* p
  (not of γ). Smooth if R < 1/κ_spine — no cusp at the knot.
  Knot: x(s)=Φ(σ(s), φ(s)) — trajectory in parent parameters.
  Single energy: discrete Willmore-type ∫(H²−K) on M, and conformal Dirichlet
  of Φ on a parameter strip (extremal-length repulsion as modulus H→0).
  No hand face-embed, no curve–curve TP/Wr as the axiom.

Run:
  python3 scripts/sympy/dupin_parent_stripe_energy.py --probes
  python3 scripts/sympy/dupin_parent_stripe_energy.py --sheet
"""

from __future__ import annotations

import argparse
import os
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from lie_rolling_connection import discrete_writhe  # noqa: E402
from dupin_effective_energy import energy_tp_diag  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]


# ---------------------------------------------------------------------------
# Bishop frame along a closed / open spine
# ---------------------------------------------------------------------------


def _safe_normalize(v: np.ndarray, eps: float = 1e-15) -> np.ndarray:
    n = float(np.linalg.norm(v))
    if n < eps:
        return np.zeros_like(v)
    return v / n


def bishop_frame_closed(p: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Closed polyline spine → (T, e1, e2) Bishop / parallel-transport frame."""
    n = len(p)
    T = np.zeros_like(p)
    for i in range(n):
        T[i] = _safe_normalize(p[(i + 1) % n] - p[i])
    # Seed e1 ⊥ T[0]
    helper = np.array([0.0, 0.0, 1.0])
    if abs(float(np.dot(T[0], helper))) > 0.9:
        helper = np.array([0.0, 1.0, 0.0])
    e1 = np.zeros_like(p)
    e2 = np.zeros_like(p)
    e1[0] = _safe_normalize(np.cross(T[0], helper))
    e2[0] = np.cross(T[0], e1[0])
    for i in range(n - 1):
        # Parallel transport e1 across the edge via rotation taking T[i]→T[i+1]
        a, b = T[i], T[i + 1]
        v = np.cross(a, b)
        c = float(np.dot(a, b))
        vx = np.array(
            [
                [0.0, -v[2], v[1]],
                [v[2], 0.0, -v[0]],
                [-v[1], v[0], 0.0],
            ]
        )
        if abs(c + 1.0) < 1e-8:
            # 180° flip — reflect in a stable plane
            e1[i + 1] = -e1[i]
        else:
            R = np.eye(3) + vx + vx @ vx * (1.0 / (1.0 + c))
            e1[i + 1] = _safe_normalize(R @ e1[i])
        e1[i + 1] = _safe_normalize(e1[i + 1] - np.dot(e1[i + 1], T[i + 1]) * T[i + 1])
        e2[i + 1] = np.cross(T[i + 1], e1[i + 1])
    return T, e1, e2


def bishop_frame_open(p: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    n = len(p)
    T = np.zeros_like(p)
    for i in range(n - 1):
        T[i] = _safe_normalize(p[i + 1] - p[i])
    T[-1] = T[-2]
    helper = np.array([0.0, 0.0, 1.0])
    if abs(float(np.dot(T[0], helper))) > 0.9:
        helper = np.array([0.0, 1.0, 0.0])
    e1 = np.zeros_like(p)
    e2 = np.zeros_like(p)
    e1[0] = _safe_normalize(np.cross(T[0], helper))
    e2[0] = np.cross(T[0], e1[0])
    for i in range(n - 1):
        a, b = T[i], T[min(i + 1, n - 1)]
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
        e1[i + 1] = _safe_normalize(e1[i + 1] - np.dot(e1[i + 1], b) * b)
        e2[i + 1] = np.cross(b, e1[i + 1])
        T[i + 1] = b
    return T, e1, e2


# ---------------------------------------------------------------------------
# Parent patches
# ---------------------------------------------------------------------------


@dataclass
class ParentPatch:
    """Discrete Dupin/tube patch: V[i,j] = Φ(σ_i, φ_j), closed in σ if closed_sigma."""

    V: np.ndarray  # (n_s, n_f, 3)
    sigma: np.ndarray  # (n_s,)
    phi: np.ndarray  # (n_f,)
    spine: np.ndarray  # (n_s, 3)
    R: np.ndarray  # (n_s,)
    closed_sigma: bool = True

    @property
    def n_s(self) -> int:
        return self.V.shape[0]

    @property
    def n_f(self) -> int:
        return self.V.shape[1]


def torus_spine(n: int, R_maj: float) -> np.ndarray:
    th = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    return np.stack([R_maj * np.cos(th), R_maj * np.sin(th), np.zeros(n)], 1)


def capsule_spine(n_cyl: int, n_cap: int, length: float, r_cap: float) -> np.ndarray:
    """Stadium centerline in xz: two caps + straight segment (open then close)."""
    # Build open path then we treat as closed by connecting ends far — better:
    # closed capsule silhouette spine: racetrack in xz plane.
    half = 0.5 * length
    # Top straight
    z1 = np.linspace(-half, half, n_cyl, endpoint=False)
    top = np.stack([np.full(n_cyl, r_cap), np.zeros(n_cyl), z1], 1)
    # Right cap (semicircle from +z to -z through +x... actually about y)
    # Racetrack: centerline offset. Simpler closed circle of major radius for torus;
    # for capsule use racetrack spine in xz:
    a1 = np.linspace(0.0, np.pi, n_cap, endpoint=False)
    cap_r = np.stack(
        [r_cap * np.cos(a1), np.zeros(n_cap), half + r_cap * np.sin(a1)], 1
    )
    z2 = np.linspace(half, -half, n_cyl, endpoint=False)
    bot = np.stack([np.full(n_cyl, -r_cap), np.zeros(n_cyl), z2], 1)
    a2 = np.linspace(np.pi, 2.0 * np.pi, n_cap, endpoint=False)
    cap_l = np.stack(
        [r_cap * np.cos(a2), np.zeros(n_cap), -half + r_cap * np.sin(a2)], 1
    )
    return np.vstack([top, cap_r, bot, cap_l])


def build_tube_patch(
    spine: np.ndarray,
    R: float | np.ndarray,
    *,
    n_phi: int = 16,
    phi_span: tuple[float, float] = (0.0, 2.0 * np.pi),
    closed_sigma: bool = True,
) -> ParentPatch:
    """Φ(σ,φ)=p+R(cosφ e1 + sinφ e2) — Bishop frame of spine."""
    n_s = len(spine)
    if closed_sigma:
        _T, e1, e2 = bishop_frame_closed(spine)
    else:
        _T, e1, e2 = bishop_frame_open(spine)
    if np.isscalar(R):
        Rv = np.full(n_s, float(R))
    else:
        Rv = np.asarray(R, dtype=float)
    phi0, phi1 = phi_span
    # endpoint=False if full 2π closed in φ
    full = abs((phi1 - phi0) - 2.0 * np.pi) < 1e-10
    phi = np.linspace(phi0, phi1, n_phi, endpoint=not full)
    V = np.zeros((n_s, n_phi, 3))
    for i in range(n_s):
        for j, ph in enumerate(phi):
            N = np.cos(ph) * e1[i] + np.sin(ph) * e2[i]
            V[i, j] = spine[i] + Rv[i] * N
    sigma = np.linspace(0.0, 1.0, n_s, endpoint=False)
    return ParentPatch(
        V=V, sigma=sigma, phi=phi, spine=spine.copy(), R=Rv, closed_sigma=closed_sigma
    )


def torus_patch(
    n_s: int = 24,
    n_phi: int = 16,
    R_maj: float = 1.0,
    R_min: float = 0.35,
    phi_span: tuple[float, float] = (0.0, 2.0 * np.pi),
) -> ParentPatch:
    return build_tube_patch(
        torus_spine(n_s, R_maj), R_min, n_phi=n_phi, phi_span=phi_span, closed_sigma=True
    )


def capsule_patch(
    n_cyl: int = 10,
    n_cap: int = 6,
    n_phi: int = 14,
    length: float = 1.6,
    r_spine: float = 0.35,
    R_tube: float = 0.28,
    phi_span: tuple[float, float] = (0.0, 2.0 * np.pi),
) -> ParentPatch:
    spine = capsule_spine(n_cyl, n_cap, length, r_spine)
    return build_tube_patch(
        spine, R_tube, n_phi=n_phi, phi_span=phi_span, closed_sigma=True
    )


# ---------------------------------------------------------------------------
# Stripe on parent: (σ_idx or continuous, φ)
# ---------------------------------------------------------------------------


def embed_stripe(
    patch: ParentPatch, sigma_u: np.ndarray, phi_u: np.ndarray
) -> np.ndarray:
    """Embed (σ,φ) ∈ [0,1]×R into R³ by bilinear sample of Φ."""
    n_s, n_f = patch.n_s, patch.n_f
    x = np.zeros((len(sigma_u), 3))
    phi_grid = patch.phi
    # φ may be a partial span; wrap into grid range
    p0, p1 = float(phi_grid[0]), float(phi_grid[-1])
    span = p1 - p0 if abs(p1 - p0) > 1e-14 else 2.0 * np.pi
    for k, (su, pu) in enumerate(zip(sigma_u, phi_u)):
        # σ index (periodic)
        sf = (su % 1.0) * n_s
        i0 = int(np.floor(sf)) % n_s
        i1 = (i0 + 1) % n_s
        a = sf - np.floor(sf)
        # φ index
        pu_n = p0 + np.mod(pu - p0, span)
        if n_f == 1:
            x[k] = (1 - a) * patch.V[i0, 0] + a * patch.V[i1, 0]
            continue
        # find j
        j = int(np.searchsorted(phi_grid, pu_n) - 1)
        j = int(np.clip(j, 0, n_f - 2))
        t = (pu_n - phi_grid[j]) / max(phi_grid[j + 1] - phi_grid[j], 1e-15)
        t = float(np.clip(t, 0.0, 1.0))
        v00 = patch.V[i0, j]
        v10 = patch.V[i1, j]
        v01 = patch.V[i0, j + 1]
        v11 = patch.V[i1, j + 1]
        x[k] = (
            (1 - a) * (1 - t) * v00
            + a * (1 - t) * v10
            + (1 - a) * t * v01
            + a * t * v11
        )
    return x


def helix_stripe(n: int, turns: float, phi0: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    s = np.linspace(0.0, 1.0, n, endpoint=False)
    phi = phi0 + turns * 2.0 * np.pi * s
    return s, phi


def waist_stripe(n: int, phi0: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    s = np.linspace(0.0, 1.0, n, endpoint=False)
    return s, np.full(n, phi0)


# ---------------------------------------------------------------------------
# Energies on the parent mesh (no hand embed)
# ---------------------------------------------------------------------------


def _faces_from_grid(n_s: int, n_f: int, *, closed_s: bool, closed_f: bool) -> np.ndarray:
    faces = []

    def vid(i: int, j: int) -> int:
        return (i % n_s) * n_f + (j % n_f)

    i_max = n_s if closed_s else n_s - 1
    j_max = n_f if closed_f else n_f - 1
    for i in range(i_max):
        for j in range(j_max):
            a = vid(i, j)
            b = vid(i, j + 1)
            c = vid(i + 1, j)
            d = vid(i + 1, j + 1)
            faces.append((a, c, b))
            faces.append((b, c, d))
    return np.asarray(faces, dtype=np.int64)


def discrete_H2_minus_K(Vflat: np.ndarray, faces: np.ndarray) -> dict[str, float]:
    """Discrete ∫(H² − K) proxy via face angles (angle defect K) + cotan H."""
    nv = len(Vflat)
    # Gaussian K: angle defect
    ang_sum = np.zeros(nv)
    va = np.zeros(nv)
    Hn = np.zeros_like(Vflat)
    for f in faces:
        p0, p1, p2 = Vflat[f[0]], Vflat[f[1]], Vflat[f[2]]
        e01, e12, e20 = p1 - p0, p2 - p1, p0 - p2
        # angles
        for i0, i1, i2, e_a, e_b in (
            (0, 1, 2, p1 - p0, p2 - p0),
            (1, 2, 0, p2 - p1, p0 - p1),
            (2, 0, 1, p0 - p2, p1 - p2),
        ):
            na = float(np.linalg.norm(e_a))
            nb = float(np.linalg.norm(e_b))
            if na < 1e-14 or nb < 1e-14:
                continue
            c = float(np.clip(np.dot(e_a, e_b) / (na * nb), -1.0, 1.0))
            ang_sum[f[i0]] += float(np.arccos(c))
        cr = np.cross(p1 - p0, p2 - p0)
        A = 0.5 * float(np.linalg.norm(cr))
        for k in f:
            va[k] += A / 3.0
        # cotan H contributions
        for i0, i1, i2 in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            u = Vflat[f[i0]] - Vflat[f[i2]]
            v = Vflat[f[i1]] - Vflat[f[i2]]
            un = float(np.linalg.norm(u))
            vn = float(np.linalg.norm(v))
            if un < 1e-14 or vn < 1e-14:
                continue
            cos_a = float(np.clip(np.dot(u, v) / (un * vn), -1.0, 1.0))
            sin_a = float(np.sqrt(max(0.0, 1.0 - cos_a * cos_a)))
            cot = cos_a / max(sin_a, 1e-8)
            Hn[f[i0]] += cot * (Vflat[f[i1]] - Vflat[f[i0]])
            Hn[f[i1]] += cot * (Vflat[f[i0]] - Vflat[f[i1]])

    E_H2 = 0.0
    E_K = 0.0
    for i in range(nv):
        A = max(va[i], 1e-12)
        E_H2 += float(np.dot(Hn[i], Hn[i])) / (4.0 * A)
        # K_i ≈ (2π − Σangles) ; ∫K ≈ Σ defect (Gauss–Bonnet style)
        defect = 2.0 * np.pi - ang_sum[i]
        E_K += defect  # already area-weighted as curvature measure
    # Willmore-type density integrated: H² part minus K part (scale K mildly)
    return {
        "H2": float(E_H2),
        "K": float(E_K),
        "H2mK": float(E_H2 - 0.25 * E_K),
    }


def energy_willmore_patch(patch: ParentPatch) -> dict[str, float]:
    n_s, n_f = patch.n_s, patch.n_f
    closed_f = abs((patch.phi[-1] - patch.phi[0]) + (patch.phi[1] - patch.phi[0]) - 2.0 * np.pi) < 0.2 or (
        abs(patch.phi[-1] - patch.phi[0] - 2.0 * np.pi) < 1e-6
    )
    # Detect full φ circle
    span = float(patch.phi[-1] - patch.phi[0])
    step = float(patch.phi[1] - patch.phi[0]) if n_f > 1 else 0.0
    closed_f = abs(span + step - 2.0 * np.pi) < 1e-3
    faces = _faces_from_grid(n_s, n_f, closed_s=patch.closed_sigma, closed_f=closed_f)
    Vflat = patch.V.reshape(-1, 3)
    return discrete_H2_minus_K(Vflat, faces)


def conformal_dirichlet_strip(
    patch: ParentPatch,
    *,
    param_height: float,
    geo_phi_span: float,
) -> dict[str, float]:
    """Dirichlet energy on param domain [0,1]_σ × [0,H]_v with fixed geometric φ-span.

    φ_geo = (geo_phi_span/H)·v. Extremal-length / modulus repulsion lives in the
    *transverse* channel E_v=∬|∂v Φ|² ~ 1/H → +∞ as H→0 (geo span fixed).
    Longitudinal E_s=∬|∂σ Φ|² scales ~H and is reported separately.
    """
    H = max(param_height, 1e-6)
    n_s, n_v = patch.n_s, max(4, patch.n_f)
    spine, R = patch.spine, patch.R
    closed = patch.closed_sigma
    if closed:
        _T, e1, e2 = bishop_frame_closed(spine)
    else:
        _T, e1, e2 = bishop_frame_open(spine)
    v = np.linspace(0.0, H, n_v)
    scale = geo_phi_span / H
    Pts = np.zeros((n_s, n_v, 3))
    for i in range(n_s):
        for j, vv in enumerate(v):
            ph = scale * vv
            N = np.cos(ph) * e1[i] + np.sin(ph) * e2[i]
            Pts[i, j] = spine[i] + R[i] * N
    ds = 1.0 / n_s
    dv = H / max(n_v - 1, 1)
    E_s = 0.0
    E_v = 0.0
    for i in range(n_s):
        i1 = (i + 1) % n_s if closed else min(i + 1, n_s - 1)
        for j in range(n_v - 1):
            if not closed and i == n_s - 1:
                continue
            d_s = (Pts[i1, j] - Pts[i, j]) / max(ds, 1e-15)
            d_v = (Pts[i, j + 1] - Pts[i, j]) / max(dv, 1e-15)
            w = ds * dv
            E_s += w * float(np.dot(d_s, d_s))
            E_v += w * float(np.dot(d_v, d_v))
    return {
        "E_s": float(E_s),
        "E_v": float(E_v),  # modulus / repulsive channel
        "E_D": float(E_s + E_v),
        "H": float(H),
    }


def length_on_patch(patch: ParentPatch, sigma_u: np.ndarray, phi_u: np.ndarray) -> float:
    x = embed_stripe(patch, sigma_u, phi_u)
    d = np.roll(x, -1, 0) - x
    return float(np.sum(np.linalg.norm(d, axis=1)))


# ---------------------------------------------------------------------------
# Geodesic slide of stripe on held parent
# ---------------------------------------------------------------------------


def slide_stripe_to_geodesic(
    patch: ParentPatch,
    sigma_u: np.ndarray,
    phi_u: np.ndarray,
    *,
    free_phi: bool = True,
    free_sigma: bool = False,
    maxiter: int = 80,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Minimize length of γ on held M by moving (σ,φ). Default: free φ, pinned σ."""
    n = len(sigma_u)
    if free_phi and not free_sigma:
        z0 = phi_u.copy()

        def obj(z: np.ndarray) -> float:
            return length_on_patch(patch, sigma_u, z)

        res = minimize(obj, z0, method="L-BFGS-B", options={"maxiter": maxiter})
        phi1 = res.x
        sig1 = sigma_u
    elif free_phi and free_sigma:
        z0 = np.concatenate([sigma_u, phi_u])

        def obj(z: np.ndarray) -> float:
            return length_on_patch(patch, z[:n], z[n:])

        res = minimize(obj, z0, method="L-BFGS-B", options={"maxiter": maxiter})
        sig1, phi1 = res.x[:n], res.x[n:]
    else:
        return sigma_u, phi_u, length_on_patch(patch, sigma_u, phi_u), length_on_patch(
            patch, sigma_u, phi_u
        )
    L0 = length_on_patch(patch, sigma_u, phi_u)
    L1 = length_on_patch(patch, sig1, phi1)
    return sig1, phi1, L0, L1


# ---------------------------------------------------------------------------
# Probes
# ---------------------------------------------------------------------------


def probe_no_cusp_smooth() -> None:
    patch = torus_patch(24, 16, 1.0, 0.35)
    assert np.isfinite(patch.V).all()
    # R < 1/κ_spine: κ_spine = 1/R_maj ⇒ 0.35 < 1.0
    print(
        f"  torus patch smooth: V finite, R={patch.R[0]:.2f} < 1/κ_spine={1.0:.2f}"
    )


def probe_modulus_blowup() -> None:
    """Fixed geometric φ-span, shrink param height H → transverse Dirichlet E_v↑."""
    spine = torus_spine(20, 1.0)
    geo_span = 0.6
    Hs = [1.0, 0.5, 0.25, 0.125, 0.0625]
    rows = []
    for H in Hs:
        base = build_tube_patch(spine, 0.35, n_phi=8, phi_span=(0.0, geo_span))
        rows.append(conformal_dirichlet_strip(base, param_height=H, geo_phi_span=geo_span))
    print("  modulus transverse Dirichlet E_v vs param H (geo span fixed):")
    for r in rows:
        print(
            f"    H={r['H']:.4f}  E_v={r['E_v']:.4e}  E_s={r['E_s']:.4e}  "
            f"E_D={r['E_D']:.4e}"
        )
    assert rows[-1]["E_v"] > rows[0]["E_v"] * 4.0  # ~1/H
    assert rows[-1]["E_v"] / rows[-2]["E_v"] > 1.5


def probe_willmore_finite() -> None:
    patch = torus_patch(20, 14, 1.0, 0.35)
    e = energy_willmore_patch(patch)
    print(f"  torus ∫(H²−K) proxy: H2={e['H2']:.4e} K={e['K']:.4e} H2mK={e['H2mK']:.4e}")
    assert np.isfinite(e["H2mK"])


def _circular_R(phi: np.ndarray) -> float:
    """Concentration on S¹: 1 = all φ equal mod 2π, 0 = uniform."""
    return float(np.hypot(np.mean(np.cos(phi)), np.mean(np.sin(phi))))


def probe_helix_to_waist_torus() -> None:
    patch = torus_patch(24, 16, 1.0, 0.4)
    sig, phi = helix_stripe(36, turns=2.5, phi0=0.2)
    sig1, phi1, L0, L1 = slide_stripe_to_geodesic(patch, sig, phi, free_phi=True)
    x1 = embed_stripe(patch, sig1, phi1)
    R0, R1 = _circular_R(phi), _circular_R(phi1)
    # Waist attractor: length ↓ toward inner equator; φ concentrates on S¹
    print(
        f"  helix→geodesic on torus: L {L0:.4f}→{L1:.4f}  "
        f"circR {R0:.3f}→{R1:.3f}  "
        f"TP={energy_tp_diag(x1):.3e} Wr2={discrete_writhe(x1)**2:.3e}"
    )
    assert L1 < L0 * 0.98
    assert L1 < 2.0 * np.pi * (1.0 - 0.4) * 1.05  # near inner equator
    assert R1 > 0.85 and R1 > R0


def probe_helix_to_waist_capsule() -> None:
    """On a racetrack-tube, length still drops under φ-slide (geodesic fairing).

    Full waist-circle concentration is the torus kill; capsule confirms the same
    length descent on a non-round spine (stadium / capsule parent).
    """
    patch = capsule_patch()
    sig, phi = helix_stripe(40, turns=2.0, phi0=0.3)
    sig1, phi1, L0, L1 = slide_stripe_to_geodesic(
        patch, sig, phi, free_phi=True, maxiter=120
    )
    R0, R1 = _circular_R(phi), _circular_R(phi1)
    print(
        f"  helix→geodesic on capsule: L {L0:.4f}→{L1:.4f}  "
        f"circR {R0:.3f}→{R1:.3f}"
    )
    assert L1 < L0 * 0.99


def probe_spine_decoupled() -> None:
    """Stripe is not the spine — x lies on Φ, spine is centerline of balls."""
    patch = torus_patch(20, 12, 1.0, 0.35)
    sig, phi = waist_stripe(20, phi0=0.0)
    x = embed_stripe(patch, sig, phi)
    # Distance from stripe points to spine should be ≈ R
    d = np.linalg.norm(x - patch.spine, axis=1)
    print(
        f"  spine decoupled: mean|x−p|={float(np.mean(d)):.4f} (R={patch.R[0]:.4f})"
    )
    assert abs(float(np.mean(d)) - float(patch.R[0])) < 0.05


def run_probes() -> None:
    print("dupin_parent_stripe_energy probes:")
    probe_no_cusp_smooth()
    probe_spine_decoupled()
    probe_willmore_finite()
    probe_modulus_blowup()
    probe_helix_to_waist_torus()
    probe_helix_to_waist_capsule()
    print("OK")


def write_sheet(out_dir: str) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    os.makedirs(out_dir, exist_ok=True)

    def draw_patch(ax, patch: ParentPatch, alpha: float = 0.25) -> None:
        n_s, n_f = patch.n_s, patch.n_f
        span = float(patch.phi[-1] - patch.phi[0])
        step = float(patch.phi[1] - patch.phi[0]) if n_f > 1 else 0.0
        closed_f = abs(span + step - 2.0 * np.pi) < 1e-3
        faces = _faces_from_grid(
            n_s, n_f, closed_s=patch.closed_sigma, closed_f=closed_f
        )
        Vflat = patch.V.reshape(-1, 3)
        tris = [Vflat[list(f)] for f in faces]
        poly = Poly3DCollection(
            tris, alpha=alpha, facecolor="C0", edgecolor="k", linewidths=0.15
        )
        ax.add_collection3d(poly)
        # spine
        sp = np.vstack([patch.spine, patch.spine[:1]])
        ax.plot(sp[:, 0], sp[:, 1], sp[:, 2], "g--", lw=1.0, alpha=0.8)

    panels: list[tuple[str, ParentPatch, np.ndarray, np.ndarray, str]] = []

    # Torus waist
    pt = torus_patch(20, 14, 1.0, 0.35)
    s0, p0 = waist_stripe(24, 0.0)
    panels.append(("torus waist", pt, s0, p0, "geodesic seed"))

    # Torus helix before/after
    s_h, p_h = helix_stripe(36, 2.5, 0.2)
    panels.append(("torus helix", pt, s_h, p_h, "before"))
    s1, p1, L0, L1 = slide_stripe_to_geodesic(pt, s_h, p_h)
    panels.append(("torus after slide", pt, s1, p1, f"L {L0:.2f}→{L1:.2f}"))

    # Capsule helix before/after
    pc = capsule_patch()
    sc, pc_phi = helix_stripe(40, 2.0, 0.3)
    panels.append(("capsule helix", pc, sc, pc_phi, "before"))
    sc1, pc1, Lc0, Lc1 = slide_stripe_to_geodesic(pc, sc, pc_phi)
    panels.append(
        ("capsule after slide", pc, sc1, pc1, f"L {Lc0:.2f}→{Lc1:.2f}")
    )

    # Modulus family (thinning param H) — show geometric strip
    spine = torus_spine(18, 1.0)
    for H in (1.0, 0.25):
        geo = 0.6
        strip = build_tube_patch(
            spine, 0.35, n_phi=10, phi_span=(0.0, geo), closed_sigma=True
        )
        Em = conformal_dirichlet_strip(strip, param_height=H, geo_phi_span=geo)
        s_a = np.linspace(0, 1, 20, endpoint=False)
        panels.append(
            (f"modulus H={H}", strip, s_a, np.zeros(20), f"E_v={Em['E_v']:.1e}")
        )

    n = len(panels)
    fig = plt.figure(figsize=(3.2 * n, 3.8))
    lines = [
        "# dupin_parent_stripe_frames",
        "",
        "Parent Φ(σ,φ)=p+R N (spine≠γ). Stripe γ=(σ,φ) on M.",
        "Single energies: ∫(H²−K) fairing + conformal Dirichlet (modulus repulsion).",
        "No hand face-embed. TP/Wr² diagnostic only.",
        "",
        "| panel | note | L or E |",
        "|---|---|---|",
    ]
    for k, (title, patch, su, pu, note) in enumerate(panels):
        ax = fig.add_subplot(1, n, k + 1, projection="3d")
        draw_patch(ax, patch, alpha=0.22)
        x = embed_stripe(patch, su, pu)
        xx = np.vstack([x, x[:1]])
        ax.plot(xx[:, 0], xx[:, 1], xx[:, 2], "r-", lw=2.0)
        # second strand for modulus panels
        if title.startswith("modulus"):
            x2 = embed_stripe(patch, su, np.full(len(su), patch.phi[-1]))
            xx2 = np.vstack([x2, x2[:1]])
            ax.plot(xx2[:, 0], xx2[:, 1], xx2[:, 2], "m-", lw=2.0)
        ax.set_title(f"{title}\n{note}", fontsize=8)
        m = 1.3 * max(1e-3, float(np.max(np.abs(patch.V))))
        ax.set_xlim(-m, m)
        ax.set_ylim(-m, m)
        ax.set_zlim(-m, m)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])
        lines.append(f"| {title} | {note} | |")

    # Modulus curve panel as text in README already; add small plot file section
    fig.suptitle(
        "Dupin parent Φ + stripe γ (spine green, stripe red) — decoupled",
        fontsize=11,
    )
    sheet = os.path.join(out_dir, "contact_sheet.png")
    fig.savefig(sheet, dpi=130, bbox_inches="tight")
    plt.close(fig)

    # Second figure: modulus E vs H
    fig2, ax = plt.subplots(figsize=(5, 3.5))
    Hs = np.array([1.0, 0.5, 0.25, 0.125, 0.0625])
    base = build_tube_patch(torus_spine(20, 1.0), 0.35, n_phi=8, phi_span=(0.0, 0.6))
    rows = [
        conformal_dirichlet_strip(base, param_height=float(H), geo_phi_span=0.6)
        for H in Hs
    ]
    Ev = np.array([r["E_v"] for r in rows])
    ax.loglog(Hs, Ev, "o-", label="E_v (transverse / modulus)")
    ax.loglog(Hs, Ev[0] * Hs[0] / Hs, "k--", alpha=0.5, label="~1/H")
    ax.set_xlabel("param height H")
    ax.set_ylabel("transverse Dirichlet E_v")
    ax.set_title("Modulus repulsion: fixed geo span, H→0 ⇒ E_v→∞")
    ax.legend()
    fig2.savefig(os.path.join(out_dir, "modulus_blowup.png"), dpi=130, bbox_inches="tight")
    plt.close(fig2)

    open(os.path.join(out_dir, "README.md"), "w").write("\n".join(lines) + "\n")
    print(f"  wrote {sheet}")
    return sheet


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--sheet", action="store_true")
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    if args.sheet:
        out = args.out or str(ROOT / "build/dupin_parent_stripe_frames")
        write_sheet(out)
        return
    run_probes()


if __name__ == "__main__":
    main()
