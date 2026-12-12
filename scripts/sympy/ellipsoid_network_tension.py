#!/usr/bin/env python3
"""Per-element patches + volumetric support — SCAFFOLD ONLY (canal energy is wrong).

Theory (authoritative): a knot is a **Bishop curve on a fair parent surface M**,
not a canal of γ.  3₁ is a Bishop frame on a torus; M is the torus, γ ⊂ M.
Not every knot lives on a torus.  Canal / tube-around-γ is thickness, not parent.

Tiering here is still the right shape:
  Tier 1 — local patch E_i per window (should approximate M, not a tube of γ).
  Tier 2 — volumetric support on the patch network; global fairing of M.

WARNING: the current E_tension / E_dupin terms still read as canal area/volume
on centers+radii.  Replace with surface tension / Willmore / minimal energy on
the assembled M (Bishop γ ⊂ M), with a conformal/genus constraint so M does
not dump every class to a sphere.

Run:
  python3 scripts/sympy/ellipsoid_network_tension.py --probes
  python3 scripts/sympy/ellipsoid_network_tension.py --early --out build/ellipsoid_network_frames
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

from lie_rolling_willmore import helix_stadium  # noqa: E402
from lie_rolling_connection import center_and_scale  # noqa: E402


# ---------------------------------------------------------------------------
# Local ellipsoid element
# ---------------------------------------------------------------------------


@dataclass
class LocalEllipsoid:
    """Oriented ellipsoid for one Galerkin window (Tier 1 DoF)."""

    cen: np.ndarray  # (3,)
    R: np.ndarray  # (3,3) body → world
    axes: np.ndarray  # (A,B,C) > 0

    def tube_radius(self) -> float:
        """Minor-plane radius proxy (two smaller semi-axes)."""
        a = np.sort(np.asarray(self.axes, dtype=float))
        return float(np.sqrt(max(a[0] * a[1], 1e-12)))

    def as_sphere(self) -> tuple[np.ndarray, float]:
        """Dupin-style curvature sphere: center + mean of smaller axes."""
        return self.cen.copy(), self.tube_radius()


def _pca_ellipsoid(pts: np.ndarray) -> LocalEllipsoid:
    cen = pts.mean(axis=0)
    X = pts - cen
    _, s, vt = np.linalg.svd(X, full_matrices=False)
    R = vt.T
    if np.linalg.det(R) < 0:
        R[:, -1] *= -1.0
    # RMS along body axes, inflate slightly so the window sits inside
    Xb = X @ R
    rms = np.sqrt(np.mean(Xb * Xb, axis=0))
    axes = np.maximum(1.15 * rms, 1e-3)
    return LocalEllipsoid(cen=cen, R=R, axes=axes)


def fit_window_ellipsoid(
    x: np.ndarray,
    i: int,
    N: int,
    *,
    refine: bool = True,
) -> LocalEllipsoid:
    """Tier 1: PCA seed + optional LM fit of diagonal ellipsoid to the window."""
    n = len(x)
    idxs = [(i + k) % n for k in range(-N, N + 1)]
    pts = x[idxs]
    E0 = _pca_ellipsoid(pts)
    if not refine:
        return E0

    u0 = np.log(np.maximum(E0.axes, 1e-3))

    def resid(u):
        axes = np.exp(np.clip(u, -4.0, 4.0))
        # soft: points should lie near the ellipsoid (algebraic)
        xb = (pts - E0.cen) @ E0.R
        # (x/A)^2+(y/B)^2+(z/C)^2 - 1
        q = (xb[:, 0] / axes[0]) ** 2 + (xb[:, 1] / axes[1]) ** 2 + (
            xb[:, 2] / axes[2]
        ) ** 2
        return q - 1.0

    sol = least_squares(resid, u0, method="lm", max_nfev=25)
    axes = np.exp(np.clip(sol.x, -4.0, 4.0))
    return LocalEllipsoid(cen=E0.cen.copy(), R=E0.R.copy(), axes=axes)


def fit_all_elements(x: np.ndarray, *, N: int = 4, stride: int = 2) -> list[LocalEllipsoid]:
    n = len(x)
    centers = list(range(0, n, max(stride, 1)))
    return [fit_window_ellipsoid(x, i, N) for i in centers]


# ---------------------------------------------------------------------------
# Support / MLS on the element network
# ---------------------------------------------------------------------------


def wendland_c2(r: np.ndarray) -> np.ndarray:
    t = np.clip(1.0 - r, 0.0, 1.0)
    return t ** 4 * (4.0 * r + 1.0)


def _pack_psi(E: LocalEllipsoid) -> np.ndarray:
    """Shape vector for MLS: (axis_dir[3], r_tube, A_major)."""
    ax = E.axes
    order = np.argsort(ax)  # small → large
    # major axis direction = largest body axis in world
    major = E.R[:, int(order[-1])]
    return np.array(
        [
            float(major[0]),
            float(major[1]),
            float(major[2]),
            E.tube_radius(),
            float(ax[int(order[-1])]),
        ],
        dtype=float,
    )


def mls_bars(
    elems: list[LocalEllipsoid], *, rho_vol: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (psi_bars (m,5), psis (m,5), spines (m,3))."""
    m = len(elems)
    psis = np.stack([_pack_psi(E) for E in elems], 0)
    spines = np.stack([E.cen for E in elems], 0)
    axes = psis[:, :3]
    tree = cKDTree(spines)
    bars = np.zeros((m, 5))
    for i in range(m):
        idxs = tree.query_ball_point(spines[i], rho_vol)
        if not idxs:
            idxs = [i]
        dists = np.linalg.norm(spines[idxs] - spines[i], axis=1)
        w = wendland_c2(dists / max(rho_vol, 1e-12))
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
    return bars, psis, spines


# ---------------------------------------------------------------------------
# Global energies: consensus + canal surface tension + Dupin
# ---------------------------------------------------------------------------


def canal_length_radii(
    elems: list[LocalEllipsoid],
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Closed canal from element centers + tube radii → (ds, r, Area, Vol)."""
    m = len(elems)
    c = np.stack([E.cen for E in elems], 0)
    r = np.array([E.tube_radius() for E in elems], dtype=float)
    d = np.linalg.norm(np.roll(c, -1, axis=0) - c, axis=1)
    # trapezoid radius along edges
    r_edge = 0.5 * (r + np.roll(r, -1))
    area = float(np.sum(2.0 * np.pi * r_edge * d))
    vol = float(np.sum(np.pi * r_edge ** 2 * d))
    return d, r, area, vol


def energy_dupin(elems: list[LocalEllipsoid]) -> float:
    """Neighbor curvature-sphere compatibility (internal bitangent residual).

    For consecutive Dupin/osculating spheres, ‖c_i−c_j‖ ≈ |r_i−r_j|
    (co-curvature pencil).  External bitangent ‖c_i−c_j‖≈r_i+r_j is gated out
    unless closer to that branch.
    """
    m = len(elems)
    e = 0.0
    for i in range(m):
        j = (i + 1) % m
        ci, ri = elems[i].as_sphere()
        cj, rj = elems[j].as_sphere()
        d = float(np.linalg.norm(ci - cj))
        internal = abs(d - abs(ri - rj))
        external = abs(d - (ri + rj))
        e += 0.5 * min(internal, external) ** 2
    return e


def energy_network(
    elems: list[LocalEllipsoid],
    *,
    rho_vol: float,
    V0: float | None,
    w_cons: float = 1.0,
    w_ten: float = 1.0,
    w_vol: float = 4.0,
    w_dup: float = 2.0,
) -> dict[str, float]:
    bars, psis, _spines = mls_bars(elems, rho_vol=rho_vol)
    consensus = 0.5 * float(np.sum((psis - bars) ** 2))
    _d, _r, area, vol = canal_length_radii(elems)
    if V0 is None:
        V0 = vol
    tension = area + w_vol * (vol - V0) ** 2 / max(V0, 1e-6) ** 2
    dup = energy_dupin(elems)
    E = w_cons * consensus + w_ten * tension + w_dup * dup
    return {
        "E": E,
        "consensus": consensus,
        "tension": tension,
        "area": area,
        "volume": vol,
        "V0": float(V0),
        "dupin": dup,
        "r_mean": float(np.mean([E.tube_radius() for E in elems])),
        "r_std": float(np.std([E.tube_radius() for E in elems])),
        "round_mean": float(
            np.mean([roundness_local(E) for E in elems])
        ),
    }


def roundness_local(E: LocalEllipsoid) -> float:
    a = np.asarray(E.axes, dtype=float)
    m = float(np.mean(a))
    if m < 1e-15:
        return 0.0
    return float(np.sum((a - m) ** 2) / (m * m))


# ---------------------------------------------------------------------------
# Block step: refit elements, descend network DoFs, pull curve (CFL)
# ---------------------------------------------------------------------------


def _min_edge(x: np.ndarray) -> float:
    return float(np.min(np.linalg.norm(np.roll(x, -1, axis=0) - x, axis=1)))


def clamp_displacements(x_from: np.ndarray, x_to: np.ndarray, h_max: float) -> np.ndarray:
    d = x_to - x_from
    nrm = np.linalg.norm(d, axis=1, keepdims=True)
    scale = np.minimum(1.0, h_max / np.maximum(nrm, 1e-15))
    return x_from + scale * d


def descend_network_radii(
    elems: list[LocalEllipsoid],
    *,
    V0: float,
    rho_vol: float,
    w_cons: float,
    w_ten: float,
    w_vol: float,
    w_dup: float,
    step: float = 0.15,
) -> list[LocalEllipsoid]:
    """One explicit step on log tube-radii (+ mild axis mix toward sphere in tube plane).

    Spine centers held this substep (curve owns them via pull).  Surface tension
    wants smaller area at fixed V; Dupin couples neighbor radii.
    """
    m = len(elems)
    r0 = np.array([E.tube_radius() for E in elems], dtype=float)
    # FD gradient on log r
    g = np.zeros(m)
    h = 1e-4
    base = energy_network(
        elems, rho_vol=rho_vol, V0=V0, w_cons=w_cons, w_ten=w_ten, w_vol=w_vol, w_dup=w_dup
    )["E"]
    for i in range(m):
        trial = [LocalEllipsoid(E.cen.copy(), E.R.copy(), E.axes.copy()) for E in elems]
        ax = trial[i].axes.copy()
        order = np.argsort(ax)
        # scale the two smaller axes together (tube)
        fac = np.exp(h)
        ax[order[0]] *= fac
        ax[order[1]] *= fac
        trial[i] = LocalEllipsoid(trial[i].cen, trial[i].R, ax)
        Ep = energy_network(
            trial, rho_vol=rho_vol, V0=V0, w_cons=w_cons, w_ten=w_ten, w_vol=w_vol, w_dup=w_dup
        )["E"]
        g[i] = (Ep - base) / h

    # gradient descent on log r
    out = []
    for i, E in enumerate(elems):
        ax = E.axes.copy()
        order = np.argsort(ax)
        fac = np.exp(-step * g[i])
        fac = float(np.clip(fac, 0.85, 1.15))  # CFL-ish on radius
        ax[order[0]] *= fac
        ax[order[1]] *= fac
        # mild equalize the two tube axes (local → sphere in cross-section = Dupin-OK)
        mid = 0.5 * (ax[order[0]] + ax[order[1]])
        ax[order[0]] = 0.7 * ax[order[0]] + 0.3 * mid
        ax[order[1]] = 0.7 * ax[order[1]] + 0.3 * mid
        out.append(LocalEllipsoid(E.cen.copy(), E.R.copy(), np.maximum(ax, 1e-3)))
    return out


def pull_curve_to_network(
    x: np.ndarray,
    elems: list[LocalEllipsoid],
    elem_centers: list[int],
    *,
    N: int,
    blend: float,
    cfl: float,
) -> np.ndarray:
    """Soft-pull window points toward each local ellipsoid surface (CFL-capped)."""
    n = len(x)
    h_max = max(cfl * _min_edge(x), 1e-9)
    pred = np.zeros_like(x)
    wsum = np.zeros(n)
    for E, c in zip(elems, elem_centers):
        for k in range(-N, N + 1):
            ix = (c + k) % n
            # support projection onto this ellipsoid
            xb = E.R.T @ (x[ix] - E.cen)
            # map to ellipsoid: scale ray to quadratic
            nrm = np.linalg.norm(xb / np.maximum(E.axes, 1e-9))
            if nrm < 1e-15:
                p = E.cen + E.R @ (E.axes * np.array([1.0, 0.0, 0.0]))
            else:
                xb_s = xb / nrm  # on unit sphere in axis-scaled space? 
                # actually xb/axes on unit sphere ⇒ point = R @ (axes * u)
                u = (xb / np.maximum(E.axes, 1e-9))
                u = u / max(float(np.linalg.norm(u)), 1e-15)
                p = E.cen + E.R @ (E.axes * u)
            w = max(0.0, 1.0 - abs(k) / max(N, 1))
            pred[ix] += w * p
            wsum[ix] += w
    miss = wsum < 1e-15
    pred[miss] = x[miss]
    wsum = np.maximum(wsum, 1e-15)
    y = pred / wsum[:, None]
    trial = (1.0 - blend) * x + blend * y
    return clamp_displacements(x, trial, h_max)


def block_optimize(
    x0: np.ndarray,
    *,
    n_steps: int = 20,
    N: int = 4,
    stride: int = 2,
    blend: float = 0.25,
    cfl: float = 0.3,
    rho_vol: float | None = None,
    w_cons: float = 1.0,
    w_ten: float = 1.0,
    w_vol: float = 4.0,
    w_dup: float = 2.0,
    net_step: float = 0.12,
    snapshot_iters: list[int] | None = None,
) -> tuple[np.ndarray, list[dict], list[tuple[int, np.ndarray, list[LocalEllipsoid]]]]:
    x = x0.copy()
    elems = fit_all_elements(x, N=N, stride=stride)
    centers = list(range(0, len(x), max(stride, 1)))
    _d, _r, _A, V0 = canal_length_radii(elems)
    if rho_vol is None:
        # a few mean edge lengths of the element spine
        c = np.stack([E.cen for E in elems], 0)
        se = float(np.mean(np.linalg.norm(np.roll(c, -1, 0) - c, axis=1)))
        rho_vol = max(3.0 * se, 0.35)

    hist: list[dict] = []
    want = set(snapshot_iters or [])
    snaps: list[tuple[int, np.ndarray, list[LocalEllipsoid]]] = []

    def row(it: int, info: dict) -> dict:
        return {
            "iter": float(it),
            "E": info["E"],
            "consensus": info["consensus"],
            "tension": info["tension"],
            "area": info["area"],
            "volume": info["volume"],
            "dupin": info["dupin"],
            "r_mean": info["r_mean"],
            "round_mean": info["round_mean"],
            "length": float(
                np.sum(np.linalg.norm(np.roll(x, -1, 0) - x, axis=1))
            ),
        }

    info0 = energy_network(
        elems, rho_vol=rho_vol, V0=V0, w_cons=w_cons, w_ten=w_ten, w_vol=w_vol, w_dup=w_dup
    )
    hist.append(row(0, info0))
    if 0 in want:
        snaps.append((0, x.copy(), list(elems)))

    for it in range(n_steps):
        # Tier 1 refit
        elems = fit_all_elements(x, N=N, stride=stride)
        centers = list(range(0, len(x), max(stride, 1)))
        # Tier 2 network descend (radii / tube axes)
        elems = descend_network_radii(
            elems,
            V0=V0,
            rho_vol=rho_vol,
            w_cons=w_cons,
            w_ten=w_ten,
            w_vol=w_vol,
            w_dup=w_dup,
            step=net_step,
        )
        # curve pull toward local patches
        x = pull_curve_to_network(
            x, elems, centers, N=N, blend=blend, cfl=cfl
        )
        info = energy_network(
            elems, rho_vol=rho_vol, V0=V0, w_cons=w_cons, w_ten=w_ten, w_vol=w_vol, w_dup=w_dup
        )
        hist.append(row(it + 1, info))
        if (it + 1) in want:
            snaps.append((it + 1, x.copy(), list(elems)))

    if n_steps not in {s[0] for s in snaps} and (not want or n_steps in want):
        snaps.append((n_steps, x.copy(), list(elems)))
    return x, hist, snaps


# ---------------------------------------------------------------------------
# Seeds / probes / sheets
# ---------------------------------------------------------------------------


def stadium_seed(n_out: int = 48) -> np.ndarray:
    raw = center_and_scale(
        helix_stadium(n_helix=16, n_cap=6, turns=2.5, length=1.8, r=0.28), 1.0
    )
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


def braid_seed(name: str, n_out: int = 64) -> np.ndarray:
    from lie_rolling_gagliardo import prepare_windychien

    return prepare_windychien(name, n_out=n_out, root=ROOT)


def probe_unit() -> None:
    x = stadium_seed(40)
    elems = fit_all_elements(x, N=4, stride=2)
    assert len(elems) >= 4
    info = energy_network(elems, rho_vol=0.8, V0=None)
    assert np.isfinite(info["E"])
    assert info["area"] > 0 and info["volume"] > 0
    # Dupin residual finite
    assert np.isfinite(info["dupin"])
    print(
        f"  network: m={len(elems)} E={info['E']:.3e} area={info['area']:.3f} "
        f"vol={info['volume']:.3f} dup={info['dupin']:.3e} "
        f"round={info['round_mean']:.3f}"
    )
    print("  probe_unit: ok")


def probe_block_smoke() -> None:
    x0 = stadium_seed(40)
    x1, hist, _ = block_optimize(
        x0, n_steps=6, N=4, stride=2, blend=0.2, cfl=0.25, net_step=0.1
    )
    print(
        f"  block: E {hist[0]['E']:.3e}→{hist[-1]['E']:.3e}  "
        f"area {hist[0]['area']:.3f}→{hist[-1]['area']:.3f}  "
        f"dup {hist[0]['dupin']:.3e}→{hist[-1]['dupin']:.3e}  "
        f"round {hist[0]['round_mean']:.3f}→{hist[-1]['round_mean']:.3f}"
    )
    # surface tension should not explode; volume pin holds ballpark
    assert hist[-1]["E"] < hist[0]["E"] * 1.5 or hist[-1]["area"] <= hist[0]["area"] * 1.05
    assert abs(hist[-1]["volume"] - hist[0]["volume"]) / max(hist[0]["volume"], 1e-9) < 0.5
    _ = x1
    print("  probe_block_smoke: ok")


def _draw_ellipsoids(ax, elems: list[LocalEllipsoid], *, n: int = 24, max_draw: int = 12):
    t = np.linspace(0.0, 2.0 * np.pi, n)
    step = max(1, len(elems) // max_draw)
    for E in elems[::step]:
        A, B, C = E.axes
        # three principal ellipses
        loops = [
            np.stack([A * np.cos(t), B * np.sin(t), np.zeros_like(t)], 1),
            np.stack([A * np.cos(t), np.zeros_like(t), C * np.sin(t)], 1),
            np.stack([np.zeros_like(t), B * np.cos(t), C * np.sin(t)], 1),
        ]
        for pb in loops:
            w = E.cen + pb @ E.R.T
            ax.plot(w[:, 0], w[:, 1], w[:, 2], color="0.55", lw=0.5, alpha=0.45)


def write_sheet(
    out_dir: str,
    *,
    name: str,
    seed: np.ndarray,
    n_steps: int = 12,
    early: bool = True,
) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

    os.makedirs(out_dir, exist_ok=True)
    x0 = np.asarray(seed, dtype=float)
    if early:
        snap_iters = list(range(0, min(n_steps, 8) + 1))
        if n_steps > 8:
            snap_iters += [n_steps]
        blend, cfl, net_step = 0.18, 0.25, 0.08
    else:
        snap_iters = [0, max(1, n_steps // 4), n_steps // 2, n_steps]
        blend, cfl, net_step = 0.3, 0.35, 0.12

    x1, hist, snaps = block_optimize(
        x0,
        n_steps=n_steps,
        blend=blend,
        cfl=cfl,
        net_step=net_step,
        snapshot_iters=snap_iters,
    )
    tag = name + ("_early" if early else "")

    # before / after + energy
    fig = plt.figure(figsize=(11, 4.5))
    for col, (title, x, elems) in enumerate(
        [
            ("before", snaps[0][1], snaps[0][2]),
            (f"after {n_steps}", snaps[-1][1], snaps[-1][2]),
        ]
    ):
        ax = fig.add_subplot(1, 3, col + 1, projection="3d")
        _draw_ellipsoids(ax, elems)
        xx = np.vstack([x, x[:1]])
        ax.plot(xx[:, 0], xx[:, 1], xx[:, 2], "C3-", lw=1.8)
        hrow = hist[0] if col == 0 else hist[-1]
        ax.set_title(
            f"{title}\nE={hrow['E']:.2e} area={hrow['area']:.2f}\n"
            f"round={hrow['round_mean']:.2f} dup={hrow['dupin']:.2e}",
            fontsize=8,
        )
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])
    ax = fig.add_subplot(1, 3, 3)
    it = [h["iter"] for h in hist]
    ax.plot(it, [h["E"] for h in hist], "C0-o", ms=3, label="E")
    ax.plot(it, [h["area"] for h in hist], "C1-o", ms=3, label="area")
    ax.plot(it, [h["dupin"] for h in hist], "C2-o", ms=3, label="dupin")
    ax.legend(fontsize=8)
    ax.set_title("network energies", fontsize=9)
    fig.suptitle(f"Per-element ellipsoid network + surface tension — {tag}", fontsize=11)
    path = os.path.join(out_dir, f"{tag}_network_tension_sheet.png")
    fig.tight_layout()
    fig.savefig(path, dpi=130, bbox_inches="tight")
    plt.close(fig)

    # progression
    n_snap = len(snaps)
    fig2 = plt.figure(figsize=(2.8 * max(n_snap, 1), 3.6))
    extent = max(
        float(np.max(np.linalg.norm(y - y.mean(0), axis=1))) for _, y, _ in snaps
    )
    cen0 = snaps[0][1].mean(axis=0)
    for col, (it_s, y, elems) in enumerate(snaps):
        ax = fig2.add_subplot(1, n_snap, col + 1, projection="3d")
        _draw_ellipsoids(ax, elems, max_draw=10)
        yy = np.vstack([y, y[:1]])
        ax.plot(yy[:, 0], yy[:, 1], yy[:, 2], "C0-", lw=1.6)
        m = 1.25 * extent
        ax.set_xlim(cen0[0] - m, cen0[0] + m)
        ax.set_ylim(cen0[1] - m, cen0[1] + m)
        ax.set_zlim(cen0[2] - m, cen0[2] + m)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])
        hrow = min(hist, key=lambda h: abs(int(h["iter"]) - it_s))
        ax.set_title(
            f"t={it_s}\nE={hrow['E']:.1e} A={hrow['area']:.1f}\n"
            f"rnd={hrow['round_mean']:.2f}",
            fontsize=7,
        )
    fig2.suptitle(f"Network tension progression — {tag}", fontsize=11)
    progress = os.path.join(out_dir, f"{tag}_network_tension_progress_sheet.png")
    fig2.tight_layout()
    fig2.savefig(progress, dpi=120, bbox_inches="tight")
    plt.close(fig2)

    rows = [
        f"# {tag}: per-element ellipsoids + canal surface tension + Dupin",
        "",
        "Grey = local element principal ellipses (one per Galerkin window).",
        "Global: Wendland MLS consensus + canal area at fixed volume + Dupin neighbor.",
        "Local roundness↑ is OK (Dupin = sphere envelope); torus lives in the network.",
        f"E {hist[0]['E']:.4e}→{hist[-1]['E']:.4e}  "
        f"area {hist[0]['area']:.3f}→{hist[-1]['area']:.3f}  "
        f"dup {hist[0]['dupin']:.3e}→{hist[-1]['dupin']:.3e}  "
        f"round {hist[0]['round_mean']:.3f}→{hist[-1]['round_mean']:.3f}",
        "",
        "| t | E | area | vol | dup | round | r_mean | L |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for h in hist:
        rows.append(
            f"| {int(h['iter'])} | {h['E']:.3e} | {h['area']:.3f} | {h['volume']:.3f} | "
            f"{h['dupin']:.3e} | {h['round_mean']:.3f} | {h['r_mean']:.3f} | "
            f"{h['length']:.3f} |"
        )
    open(os.path.join(out_dir, f"{tag}_network_tension_README.md"), "w").write(
        "\n".join(rows) + "\n"
    )
    np.savetxt(os.path.join(out_dir, f"{tag}_network_tension_before.xyz"), x0)
    np.savetxt(os.path.join(out_dir, f"{tag}_network_tension_after.xyz"), x1)
    print(f"  wrote {path}")
    print(f"  wrote {progress}")
    return path


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Per-element ellipsoid network + surface tension (real two-tier)"
    )
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--early", action="store_true")
    ap.add_argument("--stadium", action="store_true")
    ap.add_argument("--braids", action="store_true")
    ap.add_argument("--steps", type=int, default=12)
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    out = args.out or str(ROOT / "build/ellipsoid_network_frames")

    if args.probes or (not args.early and not args.stadium and not args.braids):
        probe_unit()
        probe_block_smoke()
        if not args.early and not args.stadium and not args.braids:
            return

    if args.early or args.stadium:
        write_sheet(out, name="stadium", seed=stadium_seed(), n_steps=args.steps, early=True)
    if args.early or args.braids:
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
