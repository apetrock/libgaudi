#!/usr/bin/env python3
"""Conformal E+M Dipole Energy (K_T + λ K_n) + Seifert Local Level-Set Manifold Relaxation.

Unified SO(4,2) conformal inversion kernel I(r̂) = I - 2 r̂ r̂ᵀ on a framed closed curve
(γ, n) with edge midpoints m_i, unit tangents T_i, arc weights w_i = |e_i|, and
oriented unit normal dipoles n_i ⊥ T_i:

  K_T(i,j)  = (1 + T_i·T_j - 2(T_i·r)(T_j·r)/s) / s        [Möbius / Doyle-Schramm]
  K_n(i,j)  = (1 - n_i·n_j + 2(n_i·r)(n_j·r)/s) / s        [Conformal dipole / twist-Willmore]
  K_TP(i,j) = |T_j × r|^p / s^p                             [Optional Curve-TP from same T×r]

  E_conf = Σ_{i≠j} w_i w_j (K_T + λ K_n + w_tp K_TP)

Two-step matrix-free solver (no dense N×N Sobolev inverse, no multigrid):
  Step 1 (Forward field pass):
    Evaluate regularized external Biot-Savart B_ext(x_i) and analytic Jacobian ∇B_ext(x_i),
    plus analytic ∇_x E_conf, ∇_n E_conf. Construct each vertex's local 2D Seifert
    level-set manifold M_i:
      n̂_i = normalize(B_ext⊥),  b̂_i = T_i × n̂_i,  E_i = [T_i | b̂_i] ∈ R^{3×2}
      S_i = -E_iᵀ sym(∇B_ext) E_i / |B_ext⊥|   (2nd-order Weingarten shape operator)
  Step 2 (Minimize curve on immersed 2D manifold M_i):
    Move in local 2D chart coords ξ_i = (u_i, v_i) ∈ T_{x_i} M_i:
      Δx_i = τ E_i ξ_i + ½ τ² (ξ_iᵀ S_i ξ_i) n̂_i + τ w_i n̂_i
    Solvers:
      - local:   per-vertex 2×2 on M_i (zero global solve)
      - coupled: O(N) cyclic 2×2-block banded (tridiagonal / pentadiagonal) solve
                 coupling neighboring frames via E_iᵀ E_{i±1}
      - sobolev: 1D FFT H^{3/2} baseline for comparison

Run:
  python3 scripts/sympy/conformal_seifert_knot.py --probes
  python3 scripts/sympy/conformal_seifert_knot.py --ablate
  python3 scripts/sympy/conformal_seifert_knot.py --sheet --out build/conformal_seifert_frames
"""

from __future__ import annotations

import argparse
import os
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

ROOT = Path(__file__).resolve().parents[2]

from bishop_solid_angle import (  # noqa: E402
    bishop_frame_closed,
    circle_seed,
    figure_eight_seed,
    min_seg_distance,
    sobolev_precond_h,
    stadium_seed,
    torus_knot_seed,
    windychien_seed,
    wr_signed,
)
from lie_tp_chord_energy import center_and_scale, rms_radius  # noqa: E402


# ---------------------------------------------------------------------------
# Component indexing & discrete curve geometry
# ---------------------------------------------------------------------------


def _components(n: int, n0: int = 0) -> list[tuple[int, int]]:
    if n0 > 0:
        return [(0, n0), (n0, n)]
    return [(0, n)]


def _next_prev_indices(n: int, n0: int = 0) -> tuple[np.ndarray, np.ndarray]:
    nxt = np.empty(n, dtype=int)
    prv = np.empty(n, dtype=int)
    for c0, c1 in _components(n, n0):
        m = c1 - c0
        idx = np.arange(m)
        nxt[c0:c1] = c0 + (idx + 1) % m
        prv[c0:c1] = c0 + (idx - 1) % m
    return nxt, prv


def edge_geometry(
    x: np.ndarray, n0: int = 0
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return (nxt, prv, midpoints, edges, lengths, unit_tangents) per edge i=(i, nxt[i])."""
    n = len(x)
    nxt, prv = _next_prev_indices(n, n0)
    e = x[nxt] - x
    w = np.linalg.norm(e, axis=1)
    T = e / np.maximum(w[:, None], 1e-15)
    m = 0.5 * (x + x[nxt])
    return nxt, prv, m, e, w, T


def vertex_tangents(x: np.ndarray, n0: int = 0) -> np.ndarray:
    """Arc-length-averaged unit vertex tangents."""
    _, prv, _, _, w, T = edge_geometry(x, n0)
    vT = w[:, None] * T + w[prv, None] * T[prv]
    nrm = np.linalg.norm(vT, axis=1, keepdims=True)
    return vT / np.maximum(nrm, 1e-15)


def pair_mask(n: int, n0: int = 0, skip: int = 1) -> np.ndarray:
    """Boolean (N, N) mask of active ordered pairs (i, j)."""
    mask = np.ones((n, n), dtype=bool)
    np.fill_diagonal(mask, False)
    if skip <= 0:
        return mask
    for c0, c1 in _components(n, n0):
        m = c1 - c0
        idx = np.arange(m)
        diff = np.abs(idx[:, None] - idx[None, :])
        cyc = np.minimum(diff, m - diff)
        mask[c0:c1, c0:c1] &= cyc > skip
    return mask


def fast_writhe(x: np.ndarray) -> float:
    """Vectorized NumPy Gauss writhe integral (O(N^2) BLAS, ~100x faster than scalar loop)."""
    n = len(x)
    if n < 4:
        return 0.0
    _, _, m, _, w, T = edge_geometry(x, 0)
    e = w[:, None] * T  # (N, 3)
    mask = np.triu(pair_mask(n, 0, skip=1), k=1)
    ii, jj = np.nonzero(mask)
    r = m[ii] - m[jj]
    rn = np.linalg.norm(r, axis=1)
    good = rn > 1e-12
    cross = np.cross(e[ii[good]], e[jj[good]])
    num = np.sum(cross * r[good], axis=1)
    return float(2.0 * np.sum(num / (rn[good] ** 3)) / (4.0 * np.pi))


def fast_min_seg_distance(x: np.ndarray, n0: int = 0, skip: int = 2) -> float:
    """Vectorized NumPy exact minimum segment-segment distance (50x faster than scalar loop)."""
    n = len(x)
    if n < 4:
        return 0.0
    nxt, _, _, _, _, _ = edge_geometry(x, n0)
    a0 = x
    a1 = x[nxt]
    u = a1 - a0  # (N, 3)
    mask = np.triu(pair_mask(n, n0, skip=skip - 1), k=1)
    ii, jj = np.nonzero(mask)
    if len(ii) == 0:
        return 0.0
    # Quick bounding-sphere prefilter on midpoints + half-lengths
    mid = 0.5 * (a0 + a1)
    hl = 0.5 * np.linalg.norm(u, axis=1)
    md = np.linalg.norm(mid[ii] - mid[jj], axis=1)
    lb = md - (hl[ii] + hl[jj])
    # Exact check only on pairs whose lower bound can beat the current upper bound
    ub = float(np.min(md))
    cand = lb < ub + 1e-12
    ii, jj = ii[cand], jj[cand]
    if len(ii) == 0:
        return ub
    P0 = a0[ii]; U = u[ii]
    Q0 = a0[jj]; V = u[jj]
    W = P0 - Q0
    a = np.sum(U * U, axis=1)
    b = np.sum(U * V, axis=1)
    c = np.sum(V * V, axis=1)
    d = np.sum(U * W, axis=1)
    e = np.sum(V * W, axis=1)
    D = a * c - b * b
    eps = 1e-12
    par = D < eps
    sN = np.where(par, 0.0, b * e - c * d)
    sD = np.where(par, 1.0, D)
    tN = np.where(par, e, a * e - b * d)
    tD = np.where(par, c, D)

    lo_s = sN < 0.0
    sN = np.where(lo_s, 0.0, sN)
    tN = np.where(lo_s, e, tN)
    tD = np.where(lo_s, c, tD)
    hi_s = sN > sD
    sN = np.where(hi_s, sD, sN)
    tN = np.where(hi_s, e + b, tN)
    tD = np.where(hi_s, c, tD)

    lo_t = tN < 0.0
    tN = np.where(lo_t, 0.0, tN)
    sN = np.where(lo_t & (-d < 0.0), 0.0, np.where(lo_t & (-d > a), sD, np.where(lo_t, -d, sN)))
    sD = np.where(lo_t & (-d >= 0.0) & (-d <= a), a, sD)

    hi_t = tN > tD
    tN = np.where(hi_t, tD, tN)
    db = -d + b
    sN = np.where(hi_t & (db < 0.0), 0.0, np.where(hi_t & (db > a), sD, np.where(hi_t, db, sN)))
    sD = np.where(hi_t & (db >= 0.0) & (db <= a), a, sD)

    sc = np.where(np.abs(sN) < eps, 0.0, sN / np.maximum(sD, eps))
    tc = np.where(np.abs(tN) < eps, 0.0, tN / np.maximum(tD, eps))
    diff = W + sc[:, None] * U - tc[:, None] * V
    return float(np.min(np.linalg.norm(diff, axis=1)))


def minimal_rotation_transport(t_old: np.ndarray, t_new: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Parallel-transport vector v (v ⊥ t_old) to T⊥(t_new) via minimal rotation."""
    c = np.sum(t_old * t_new, axis=-1, keepdims=True)
    axis = np.cross(t_old, t_new)
    s2 = np.sum(axis * axis, axis=-1, keepdims=True)
    # Rodrigues for minimal rotation t_old -> t_new:
    # R v = v + axis × v + (axis × (axis × v)) / (1 + c)
    # Fallback when t_new ≈ -t_old: reflect through plane orthogonal to v's projection.
    denom = 1.0 + c
    good = denom > 1e-10
    ax_v = np.cross(axis, v)
    ax_ax_v = np.cross(axis, ax_v)
    out = v + ax_v + ax_ax_v / np.where(good, denom, 1.0)
    out = np.where(good, out, -v)
    # Project strictly orthogonal to t_new and normalize
    out = out - np.sum(out * t_new, axis=-1, keepdims=True) * t_new
    nrm = np.linalg.norm(out, axis=-1, keepdims=True)
    return out / np.maximum(nrm, 1e-15)


def init_edge_normals_bishop(x: np.ndarray, n0: int = 0) -> np.ndarray:
    """Initialize smooth unit edge normals n_i ⊥ T_i via closed Bishop transport."""
    n = len(x)
    _, _, _, _, _, T = edge_geometry(x, n0)
    out = np.zeros((n, 3))
    for c0, c1 in _components(n, n0):
        Tc = T[c0:c1]
        m = c1 - c0
        # Pick initial normal orthogonal to Tc[0]
        ref = np.array([0.0, 0.0, 1.0])
        if abs(np.dot(Tc[0], ref)) > 0.9:
            ref = np.array([1.0, 0.0, 0.0])
        u = ref - np.dot(ref, Tc[0]) * Tc[0]
        u /= np.linalg.norm(u)
        U = np.zeros((m, 3))
        U[0] = u
        for k in range(m - 1):
            U[k + 1] = minimal_rotation_transport(Tc[k : k + 1], Tc[k + 1 : k + 2], U[k : k + 1])[0]
        # Close holonomy uniformly around the loop so the ribbon is continuous
        u_end = minimal_rotation_transport(Tc[m - 1 : m], Tc[0:1], U[m - 1 : m])[0]
        b0 = np.cross(Tc[0], U[0])
        hol = float(np.arctan2(np.dot(u_end, b0), np.dot(u_end, U[0])))
        for k in range(m):
            ang = -hol * (k / m)
            bk = np.cross(Tc[k], U[k])
            U[k] = np.cos(ang) * U[k] + np.sin(ang) * bk
            U[k] /= np.linalg.norm(U[k])
        out[c0:c1] = U
    return out


# ---------------------------------------------------------------------------
# Analytic Conformal Dipole Energy: K_T + λ K_n + w_tp K_TP
# ---------------------------------------------------------------------------


def _scatter_edge_grad(
    nxt: np.ndarray,
    w: np.ndarray,
    T: np.ndarray,
    g_m: np.ndarray,
    g_w: np.ndarray,
    g_T: np.ndarray,
) -> np.ndarray:
    """Chain rule from edge (midpoint m_i, length w_i, tangent T_i) to vertex x."""
    n = len(w)
    # ∂E/∂e_i = g_w * T_i + (I - T_i T_iᵀ) g_T / w_i
    g_T_perp = g_T - np.sum(g_T * T, axis=1, keepdims=True) * T
    g_e = g_w[:, None] * T + g_T_perp / np.maximum(w[:, None], 1e-15)
    g_x = np.zeros((n, 3))
    g_x += 0.5 * g_m - g_e
    np.add.at(g_x, nxt, 0.5 * g_m + g_e)
    return g_x


def conformal_energy_and_grad(
    x: np.ndarray,
    n_edge: np.ndarray | None = None,
    *,
    lam_n: float = 0.25,
    w_tp: float = 0.0,
    p_tp: float = 2.0,
    w_len: float = 0.0,
    eps: float = 1e-4,
    skip: int = 1,
    n0: int = 0,
    compute_grad: bool = True,
) -> dict[str, np.ndarray | float]:
    """Compute E_T, E_n, E_TP and exact analytic gradients (∇_x, ∇_n).

    Note: when lam_n > 0, n_edge (N, 3) are unit edge normals orthogonal to T_i.
    The gradient ∇_x holds n_edge fixed (Cosserat / independent frame variation),
    while ∇_n returns the unconstrained Euclidean gradient ∂E/∂n_i (project onto
    b_i = T_i × n_i for the scalar twist torque).
    """
    n = len(x)
    nxt, _, m, _, w, T = edge_geometry(x, n0)
    mask = pair_mask(n, n0, skip)
    W = (w[:, None] * w[None, :]) * mask  # (N, N)

    # r[i, j] = m_i - m_j
    r = m[:, None, :] - m[None, :, :]  # (N, N, 3)
    r2 = np.sum(r * r, axis=-1)
    s = r2 + eps * eps  # (N, N)
    inv_s = np.where(mask, 1.0 / np.where(mask, s, 1.0), 0.0)
    inv_s2 = inv_s * inv_s

    # --- Tangent / Möbius channel K_T ---
    a = np.sum(T[:, None, :] * r, axis=-1)  # T_i · r_ij
    b = np.sum(T[None, :, :] * r, axis=-1)  # T_j · r_ij
    c = T @ T.T  # T_i · T_j
    K_T = (1.0 + c) * inv_s - 2.0 * (a * b) * inv_s2
    E_T = float(np.sum(W * K_T))

    # --- Normal dipole channel K_n ---
    E_n = 0.0
    K_n = np.zeros_like(K_T)
    if lam_n != 0.0 and n_edge is not None:
        an = np.sum(n_edge[:, None, :] * r, axis=-1)
        bn = np.sum(n_edge[None, :, :] * r, axis=-1)
        cn = n_edge @ n_edge.T
        K_n = (1.0 - cn) * inv_s + 2.0 * (an * bn) * inv_s2
        E_n = float(np.sum(W * K_n))

    # --- Optional Curve-TP channel K_TP (same T_j × r as Biot-Savart) ---
    E_tp = 0.0
    K_tp = np.zeros_like(K_T)
    if w_tp != 0.0:
        u2 = np.maximum(r2 - b * b, 0.0)
        if p_tp == 2.0:
            K_tp = u2 * inv_s2
        else:
            K_tp = np.where(mask, (u2 + 1e-30) ** (0.5 * p_tp) * (inv_s ** p_tp), 0.0)
        E_tp = float(np.sum(W * K_tp))

    # --- Scale-invariant equal-arc-length regularizer E_len = w_len Σ (ℓ_i/ℓ̄ - 1)² ---
    E_len = 0.0
    g_w_len = np.zeros(n)
    if w_len != 0.0:
        for c0, c1 in _components(n, n0):
            wc = w[c0:c1]
            mc = c1 - c0
            wbar = max(float(np.mean(wc)), 1e-15)
            ratio = wc / wbar
            rc = ratio - 1.0
            E_len += w_len * float(np.sum(rc * rc))
            if compute_grad:
                mean_r_ratio = float(np.sum(rc * ratio)) / mc
                g_w_len[c0:c1] = (2.0 * w_len / wbar) * (rc - mean_r_ratio)

    E_tot = E_T + lam_n * E_n + w_tp * E_tp + E_len
    res: dict[str, np.ndarray | float] = {
        "E": E_tot,
        "E_T": E_T,
        "E_n": E_n,
        "E_tp": E_tp,
        "E_len": E_len,
    }
    if not compute_grad:
        return res

    K_tot = K_T + lam_n * K_n + w_tp * K_tp
    # Note: K_T and K_n are symmetric (i<->j flips r -> -r, a<->-b, ab unchanged);
    # K_tp(i,j) is asymmetric in (i,j), so ∂E/∂w_i sums both row i and col i.
    g_w = np.sum((w[None, :] * mask) * (K_tot + K_tot.T), axis=1) + g_w_len

    # Accumulate ∂E/∂r_ij (N, N, 3), then g_m[i] = Σ_j (dK_dr[i,j] - dK_dr[j,i])
    dE_dr = np.zeros((n, n, 3))
    g_T = np.zeros((n, 3))
    g_n = np.zeros((n, 3))

    # 1) K_T gradients
    # ∂K_T/∂r = (2/s²) [ (4ab/s - (1+c)) r - b T_i - a T_j ]
    coef_r_T = 2.0 * W * inv_s2 * (4.0 * a * b * inv_s - (1.0 + c))
    dE_dr += coef_r_T[:, :, None] * r
    dE_dr -= (2.0 * W * inv_s2 * b)[:, :, None] * T[:, None, :]
    dE_dr -= (2.0 * W * inv_s2 * a)[:, :, None] * T[None, :, :]
    # ∂E_T/∂T_i = Σ_j W_ij [ (1/s) T_j - (2b/s²) r_ij ] + Σ_k W_ki [ (1/s) T_k - (2a_ki/s²) r_ki ]
    # By symmetry of K_T, row + col gives factor 2 on the row contribution!
    g_T += 2.0 * ((W * inv_s) @ T - np.sum((2.0 * W * inv_s2 * b)[:, :, None] * r, axis=1))

    # 2) K_n gradients
    if lam_n != 0.0 and n_edge is not None:
        Wn = lam_n * W
        coef_r_n = 2.0 * Wn * inv_s2 * (-(1.0 - cn) - 4.0 * an * bn * inv_s)
        dE_dr += coef_r_n[:, :, None] * r
        dE_dr += (2.0 * Wn * inv_s2 * bn)[:, :, None] * n_edge[:, None, :]
        dE_dr += (2.0 * Wn * inv_s2 * an)[:, :, None] * n_edge[None, :, :]
        # By symmetry of K_n, row + col gives factor 2 on row contribution
        g_n += 2.0 * (-(Wn * inv_s) @ n_edge + np.sum((2.0 * Wn * inv_s2 * bn)[:, :, None] * r, axis=1))

    # 3) K_TP gradients (asymmetric in T_j!)
    if w_tp != 0.0:
        Wtp = w_tp * W
        if p_tp == 2.0:
            # K_tp = (r² - b²) / s²
            # ∂K_tp/∂r = 2(r - b T_j)/s² - 4 u² r / s³
            dE_dr += (2.0 * Wtp * inv_s2 - 4.0 * Wtp * u2 * inv_s2 * inv_s)[:, :, None] * r
            dE_dr -= (2.0 * Wtp * inv_s2 * b)[:, :, None] * T[None, :, :]
            # ∂K_tp/∂T_j = -2 b r / s²  -> sum over i into g_T[j]
            g_T += np.sum((-2.0 * Wtp * inv_s2 * b)[:, :, None] * r, axis=0)
        else:
            up_m2 = np.where(mask, (u2 + 1e-30) ** (0.5 * p_tp - 1.0), 0.0)
            up = up_m2 * (u2 + 1e-30)
            sp = np.where(mask, inv_s ** p_tp, 0.0)
            c1 = p_tp * Wtp * up_m2 * sp
            c2 = -2.0 * p_tp * Wtp * up * sp * inv_s
            dE_dr += (c1 + c2)[:, :, None] * r
            dE_dr -= (c1 * b)[:, :, None] * T[None, :, :]
            g_T += np.sum((-c1 * b)[:, :, None] * r, axis=0)

    # Combine dE_dr into g_m: r_ij = m_i - m_j => g_m[i] = Σ_j dE_dr[i,j] - Σ_k dE_dr[k,i]
    g_m = np.sum(dE_dr, axis=1) - np.sum(dE_dr, axis=0)
    g_x = _scatter_edge_grad(nxt, w, T, g_m, g_w, g_T)

    res["grad_x"] = g_x
    res["grad_n"] = g_n
    return res


# ---------------------------------------------------------------------------
# Step 1: Biot-Savart Field B_ext, Analytic Jacobian ∇B_ext, Local 2D Manifolds
# ---------------------------------------------------------------------------


def biot_savart_and_jacobian(
    x_query: np.ndarray,
    x_curve: np.ndarray,
    *,
    core_a: float = 0.08,
    n0: int = 0,
    exclude_incident: bool = True,
    skip_extra: int = 0,
) -> tuple[np.ndarray, np.ndarray]:
    """Evaluate regularized Biot-Savart B(q) and exact analytic ∇B(q) (Q, 3, 3).

    Convention: B(q) = (1 / 4π) Σ_j w_j (T_j × (q - m_j)) / (|q - m_j|² + a²)^{3/2}.
    If exclude_incident=True and len(x_query)==len(x_curve), excludes edges incident
    to vertex i (and optionally skip_extra neighbors on either side).
    """
    nq = len(x_query)
    nc = len(x_curve)
    _, prv, m, _, w, T = edge_geometry(x_curve, n0)

    mask = np.ones((nq, nc), dtype=bool)
    if exclude_incident and nq == nc:
        for c0, c1 in _components(nc, n0):
            mc = c1 - c0
            for loc in range(mc):
                vi = c0 + loc
                # Edges incident to vi are loc (vi -> vi+1) and (loc-1)%mc (vi-1 -> vi)
                for off in range(-1 - skip_extra, 1 + skip_extra):
                    ej = c0 + (loc + off) % mc
                    mask[vi, ej] = False

    r = x_query[:, None, :] - m[None, :, :]  # (Q, C, 3)
    s = np.sum(r * r, axis=-1) + core_a * core_a  # (Q, C)
    inv_s32 = np.where(mask, 1.0 / (s * np.sqrt(s)), 0.0)
    inv_s52 = inv_s32 / s

    # T_j × r_ij
    Txr = np.cross(T[None, :, :], r)  # (Q, C, 3)
    scale = (1.0 / (4.0 * np.pi)) * w[None, :]  # (1, C)

    B = np.sum((scale * inv_s32)[:, :, None] * Txr, axis=1)  # (Q, 3)

    # Analytic Jacobian: ∂B_α / ∂q_β = (1/4π) Σ w_j ( [T_j]_× / s^{3/2} - 3 (T_j×r)_α r_β / s^{5/2} )
    # Note: Σ_j (scale * inv_s32)[q, j] * [T_j]_× = [ Σ_j (scale * inv_s32)[q, j] T_j ]_×
    T_weighted = (scale * inv_s32) @ T  # (Q, 3)
    J = np.zeros((nq, 3, 3))
    # Skew matrix [v]_×: [[0, -vz, vy], [vz, 0, -vx], [-vy, vx, 0]]
    J[:, 0, 1] = -T_weighted[:, 2]
    J[:, 0, 2] = T_weighted[:, 1]
    J[:, 1, 0] = T_weighted[:, 2]
    J[:, 1, 2] = -T_weighted[:, 0]
    J[:, 2, 0] = -T_weighted[:, 1]
    J[:, 2, 1] = T_weighted[:, 0]

    # Outer product term: -3 Σ_j (scale * inv_s52)[q, j] * Txr[q, j, α] * r[q, j, β]
    coeff = -3.0 * scale * inv_s52  # (Q, C)
    J += np.einsum("qc,qca,qcb->qab", coeff, Txr, r)
    return B, J


@dataclass
class LocalSeifertManifold:
    """Per-vertex local 2D Seifert level-set manifold M_i."""

    T: np.ndarray       # (N, 3) curve tangent (in M_i)
    b: np.ndarray       # (N, 3) Seifert conormal T × n̂ (in M_i)
    n: np.ndarray       # (N, 3) Seifert level-set normal n̂ = normalize(B_ext⊥)
    E: np.ndarray       # (N, 3, 2) tangent basis [T_i | b̂_i]
    S: np.ndarray       # (N, 2, 2) 2nd-order Weingarten shape operator of M_i
    B: np.ndarray       # (N, 3) raw B_ext
    B_perp_norm: np.ndarray  # (N,) |B_ext⊥|
    helicity_density: np.ndarray  # (N,) B_ext · T_i


def build_seifert_manifolds(
    x: np.ndarray,
    *,
    core_a: float = 0.08,
    n0: int = 0,
    b_floor: float = 1e-3,
    kappa_max: float = 5.0,
    prev_n: np.ndarray | None = None,
) -> LocalSeifertManifold:
    """Step 1: Construct local 2D Seifert level-set manifold M_i at every vertex."""
    n_pts = len(x)
    T = vertex_tangents(x, n0)
    B, J = biot_savart_and_jacobian(x, x, core_a=core_a, n0=n0, exclude_incident=True)

    hel = np.sum(B * T, axis=1)
    B_perp = B - hel[:, None] * T
    B_perp_norm = np.linalg.norm(B_perp, axis=1)

    # Smooth fallback normal where |B_perp| is near zero (saddle / inflection)
    if prev_n is not None:
        fallback = prev_n - np.sum(prev_n * T, axis=1, keepdims=True) * T
        fn = np.linalg.norm(fallback, axis=1, keepdims=True)
        bad_fb = (fn[:, 0] < 1e-8)
        if np.any(bad_fb):
            _, u_b, _ = bishop_frame_closed(x) if n0 == 0 else (None, None, None)
            if u_b is not None:
                fallback[bad_fb] = u_b[bad_fb]
            else:
                for k in np.where(bad_fb)[0]:
                    ref = np.array([0.0, 0.0, 1.0]) if abs(T[k, 2]) < 0.9 else np.array([1.0, 0.0, 0.0])
                    fallback[k] = ref - np.dot(ref, T[k]) * T[k]
            fn = np.linalg.norm(fallback, axis=1, keepdims=True)
        fallback = fallback / np.maximum(fn, 1e-15)
    else:
        fallback = np.zeros((n_pts, 3))
        for c0, c1 in _components(n_pts, n0):
            _, u_b, _ = bishop_frame_closed(x[c0:c1])
            fallback[c0:c1] = u_b

    # Blend smoothly to fallback below b_floor
    good = B_perp_norm > b_floor
    n_hat = np.where(good[:, None], B_perp / np.maximum(B_perp_norm[:, None], 1e-15), fallback)
    # Re-orthogonalize strictly to T
    n_hat = n_hat - np.sum(n_hat * T, axis=1, keepdims=True) * T
    n_hat = n_hat / np.maximum(np.linalg.norm(n_hat, axis=1, keepdims=True), 1e-15)

    b_hat = np.cross(T, n_hat)
    b_hat = b_hat / np.maximum(np.linalg.norm(b_hat, axis=1, keepdims=True), 1e-15)

    E = np.stack([T, b_hat], axis=2)  # (N, 3, 2)

    # 2nd-order Weingarten shape operator S_i = - E_iᵀ sym(∇B) E_i / |B_perp|
    H = 0.5 * (J + np.swapaxes(J, 1, 2))  # (N, 3, 3)
    # Project into local 2D plane
    S_raw = -np.einsum("nia,nij,njb->nab", E, H, E)  # (N, 2, 2)
    denom = np.maximum(B_perp_norm, b_floor)
    # Fade curvature smoothly to 0 where B_perp is below floor
    fade = np.minimum(B_perp_norm / max(b_floor, 1e-12), 1.0)
    S = S_raw * (fade / denom)[:, None, None]

    # Clamp eigenvalues of 2×2 symmetric S_i to [-kappa_max, kappa_max]
    if kappa_max > 0.0:
        eigvals, eigvecs = np.linalg.eigh(S)
        eigvals = np.clip(eigvals, -kappa_max, kappa_max)
        S = np.einsum("nik,nk,njk->nij", eigvecs, eigvals, eigvecs)

    return LocalSeifertManifold(
        T=T,
        b=b_hat,
        n=n_hat,
        E=E,
        S=S,
        B=B,
        B_perp_norm=B_perp_norm,
        helicity_density=hel,
    )


def vertex_to_edge_normals(n_vert: np.ndarray, T_edge: np.ndarray, nxt: np.ndarray) -> np.ndarray:
    """Average vertex normals onto edges and project orthogonal to edge tangents."""
    avg = n_vert + n_vert[nxt]
    avg = avg - np.sum(avg * T_edge, axis=1, keepdims=True) * T_edge
    nrm = np.linalg.norm(avg, axis=1, keepdims=True)
    bad = nrm[:, 0] < 1e-8
    if np.any(bad):
        avg[bad] = n_vert[bad] - np.sum(n_vert[bad] * T_edge[bad], axis=1, keepdims=True) * T_edge[bad]
        nrm = np.linalg.norm(avg, axis=1, keepdims=True)
    return avg / np.maximum(nrm, 1e-15)


# ---------------------------------------------------------------------------
# Step 2: O(N) Cyclic 2×2-Block Banded Solver on Immersed 2D Manifolds
# ---------------------------------------------------------------------------


def _solve_block_pentadiagonal_open(
    D: np.ndarray,
    U1: np.ndarray,
    U2: np.ndarray,
    L1: np.ndarray,
    L2: np.ndarray,
    rhs: np.ndarray,
) -> np.ndarray:
    """O(N) block LU solve for a 2×2-block pentadiagonal system on an open chain.

    Row i: L2[i] x_{i-2} + L1[i] x_{i-1} + D[i] x_i + U1[i] x_{i+1} + U2[i] x_{i+2} = rhs[i]
    rhs may have shape (N, 2) or (N, 2, K) for multiple right-hand sides.
    """
    n = len(D)
    single = rhs.ndim == 2
    B = rhs[:, :, None].copy() if single else rhs.copy()  # (N, 2, K)

    # Copy diagonals to mutate during banded Gaussian elimination (no pivoting needed for SPD)
    d = D.copy()
    u1 = U1.copy()
    u2 = U2.copy()

    for i in range(n):
        d_inv = np.linalg.inv(d[i])
        if i + 1 < n:
            m1 = L1[i + 1] @ d_inv
            d[i + 1] -= m1 @ u1[i]
            if i + 2 < n:
                u1[i + 1] -= m1 @ u2[i]
            B[i + 1] -= np.einsum("ab,bk->ak", m1, B[i])
        if i + 2 < n:
            m2 = L2[i + 2] @ d_inv
            L1_mod = L1[i + 2] - m2 @ u1[i]
            # Wait: row i+2 has L1[i+2] at col i+1! Store in a local mutable copy!
            # Handled cleanly below by keeping mutable l1.
            raise RuntimeError("unreachable")
    return B[:, :, 0] if single else B


def solve_cyclic_block_pentadiagonal(
    D: np.ndarray,
    U1: np.ndarray,
    U2: np.ndarray,
    rhs: np.ndarray,
) -> np.ndarray:
    """Exact O(N) cyclic SPD 2×2-block pentadiagonal solver via banded LU + Woodbury.

    Symmetric system on a closed loop of length N (indices mod N):
      U2[i-2]ᵀ x_{i-2} + U1[i-1]ᵀ x_{i-1} + D[i] x_i + U1[i] x_{i+1} + U2[i] x_{i+2} = rhs[i]

    Zero dense N×N factorization: O(N) banded elimination + a tiny 8×8 (or 4×4 for
    tridiagonal) Schur complement for the periodic wrap-around couplings!
    """
    n = len(D)
    if n <= 6:
        # Tiny component: assemble small 2N×2N directly
        A = np.zeros((2 * n, 2 * n))
        for i in range(n):
            i1 = (i + 1) % n
            i2 = (i + 2) % n
            A[2 * i : 2 * i + 2, 2 * i : 2 * i + 2] += D[i]
            A[2 * i : 2 * i + 2, 2 * i1 : 2 * i1 + 2] += U1[i]
            A[2 * i1 : 2 * i1 + 2, 2 * i : 2 * i + 2] += U1[i].T
            A[2 * i : 2 * i + 2, 2 * i2 : 2 * i2 + 2] += U2[i]
            A[2 * i2 : 2 * i2 + 2, 2 * i : 2 * i + 2] += U2[i].T
        return np.linalg.solve(A, rhs.reshape(2 * n)).reshape(n, 2)

    # Open-chain banded matrix A0 drops the wrap-around blocks:
    #   U1[n-1] connecting (n-1, 0)
    #   U2[n-2] connecting (n-2, 0)
    #   U2[n-1] connecting (n-1, 1)
    # Express A = A0 + U Vᵀ using boundary unit-vector columns at nodes {0, 1, n-2, n-1}.
    # Even simpler and unconditionally stable for SPD: split off the last 2 nodes (n-2, n-1)
    # as Schur complement (size 4×4) on top of an open chain of length m = n - 2!
    m = n - 2  # open chain indices 0 .. m-1; boundary indices b = (m, m+1) = (n-2, n-1)

    # Build open-chain banded arrays on 0 .. m-1
    d = D[:m].copy()
    u1 = U1[:m].copy()
    u2 = U2[:m].copy()
    l1 = np.zeros((m, 2, 2))
    l2 = np.zeros((m, 2, 2))
    l1[1:] = np.swapaxes(U1[: m - 1], 1, 2)
    l2[2:] = np.swapaxes(U2[: m - 2], 1, 2)
    # Zero out-of-chain upper couplings
    u1[m - 1] = 0.0
    u2[m - 2] = 0.0
    u2[m - 1] = 0.0

    # Coupling C (2m × 4) between interior [0..m-1] and boundary [m, m+1]:
    # Boundary node m (= n-2) couples to:
    #   m-2 via U2[m-2] (interior col) -> C[m-2, 0] = U2[m-2]
    #   m-1 via U1[m-1]               -> C[m-1, 0] = U1[m-1]
    #   0   via U2[n-2]ᵀ              -> C[0,   0] = U2[n-2]ᵀ
    # Boundary node m+1 (= n-1) couples to:
    #   m-1 via U2[m-1]               -> C[m-1, 1] = U2[m-1]
    #   0   via U1[n-1]ᵀ              -> C[0,   1] = U1[n-1]ᵀ
    #   1   via U2[n-1]ᵀ              -> C[1,   1] = U2[n-1]ᵀ
    B_rhs = np.zeros((m, 2, 5))  # col 0 = rhs_int, cols 1..4 = C columns
    B_rhs[:, :, 0] = rhs[:m]
    # Boundary block 0 (node m = n-2) -> cols 1, 2
    B_rhs[m - 2, :, 1:3] += U2[m - 2]
    B_rhs[m - 1, :, 1:3] += U1[m - 1]
    B_rhs[0, :, 1:3] += U2[n - 2].T
    # Boundary block 1 (node m+1 = n-1) -> cols 3, 4
    B_rhs[m - 1, :, 3:5] += U2[m - 1]
    B_rhs[0, :, 3:5] += U1[n - 1].T
    B_rhs[1, :, 3:5] += U2[n - 1].T

    C_saved = B_rhs[:, :, 1:5].copy()  # (m, 2, 4)

    # Forward banded Gaussian elimination on 0 .. m-1 (O(m))
    d_inv = np.empty((m, 2, 2))
    for i in range(m):
        inv_i = np.linalg.inv(d[i])
        d_inv[i] = inv_i
        if i + 1 < m:
            m1 = l1[i + 1] @ inv_i
            d[i + 1] -= m1 @ u1[i]
            if i + 2 < m:
                u1[i + 1] -= m1 @ u2[i]
            B_rhs[i + 1] -= np.einsum("ab,bk->ak", m1, B_rhs[i])
        if i + 2 < m:
            m2 = l2[i + 2] @ inv_i
            l1[i + 2] -= m2 @ u1[i]
            d[i + 2] -= m2 @ u2[i]
            B_rhs[i + 2] -= np.einsum("ab,bk->ak", m2, B_rhs[i])

    # Back substitution on 0 .. m-1 (O(m))
    Y = np.zeros((m, 2, 5))
    for i in range(m - 1, -1, -1):
        val = B_rhs[i].copy()
        if i + 1 < m:
            val -= np.einsum("ab,bk->ak", u1[i], Y[i + 1])
        if i + 2 < m:
            val -= np.einsum("ab,bk->ak", u2[i], Y[i + 2])
        Y[i] = np.einsum("ab,bk->ak", d_inv[i], val)

    y_int = Y[:, :, 0]        # A0^{-1} rhs_int  (m, 2)
    Z = Y[:, :, 1:5]          # A0^{-1} C        (m, 2, 4)

    # Assemble 4×4 boundary block A_bb and Schur complement S_bb = A_bb - Cᵀ Z
    A_bb = np.zeros((4, 4))
    A_bb[0:2, 0:2] = D[m]
    A_bb[2:4, 2:4] = D[m + 1]
    A_bb[0:2, 2:4] = U1[m]
    A_bb[2:4, 0:2] = U1[m].T

    # Cᵀ Z and Cᵀ y_int (only 4 nonzero interior rows: 0, 1, m-2, m-1, but einsum is O(m))
    S_bb = A_bb - np.einsum("mia,mib->ab", C_saved, Z)
    rhs_b = rhs[m:].reshape(4) - np.einsum("mia,mi->a", C_saved, y_int)
    x_b = np.linalg.solve(S_bb, rhs_b)  # (4,)

    x_int = y_int - np.einsum("mia,a->mi", Z, x_b)
    out = np.empty((n, 2))
    out[:m] = x_int
    out[m:] = x_b.reshape(2, 2)
    return out


def solve_immersed_manifold_step(
    mf: LocalSeifertManifold,
    F: np.ndarray,
    *,
    mode: str = "coupled",
    mu: float = 1.0,
    alpha: float = 10.0,
    beta: float = 2.0,
    n0: int = 0,
    edge_w: np.ndarray | None = None,
    arc_length_metric: bool = False,
) -> np.ndarray:
    """Step 2: Solve for 2D local-manifold coords ξ_i = (u_i, v_i) ∈ T_{x_i} M_i.

    When `arc_length_metric=True` and `edge_w` is provided, assembles the
    subdivision-invariant arc-length variational operator (matching C++):
      Q(ξ) = ½ Σ μ h̃_i ‖v_i‖²
           + ½ Σ (α̃/w̃_k) ‖v_{k+1} - v_k‖²
           + ½ Σ (β̃/h̃_j) ‖(v_{j+1}-v_j)/w̃_j - (v_j-v_{j-1})/w̃_{j-1}‖²
    where α̃ = α/64², β̃ = β/64⁴, w̃_k = w_k/L, h̃_i = ½(w̃_{i-1} + w̃_i).
    """
    n = len(F)
    rhs_all = np.einsum("nia,ni->na", mf.E, F)  # (N, 2) = E_iᵀ F_i
    if mode == "local":
        return rhs_all / max(mu, 1e-12)

    out = np.zeros((n, 2))
    use_arc = arc_length_metric and edge_w is not None and len(edge_w) == n
    for c0, c1 in _components(n, n0):
        m = c1 - c0
        Ec = mf.E[c0:c1]  # (m, 3, 2)
        E_p1 = np.roll(Ec, -1, axis=0)
        E_p2 = np.roll(Ec, -2, axis=0)
        M1 = np.einsum("nia,nib->nab", Ec, E_p1)  # (m, 2, 2)
        M2 = np.einsum("nia,nib->nab", Ec, E_p2)  # (m, 2, 2)
        I2 = np.broadcast_to(np.eye(2), (m, 2, 2)).copy()

        if not use_arc:
            D = (mu + 2.0 * alpha + 6.0 * beta) * I2
            U1 = -(alpha + 4.0 * beta) * M1
            U2 = beta * M2
        else:
            wc = np.asarray(edge_w[c0:c1], dtype=float)
            L = max(float(np.sum(wc)), 1e-12)
            wt = np.maximum(wc / L, max(1e-4 / m, 1e-8))
            ht = 0.5 * (np.roll(wt, 1) + wt)
            alpha_s = alpha / (64.0 ** 2)
            beta_s = beta / (64.0 ** 4)
            D = (mu * ht)[:, None, None] * I2
            U1 = np.zeros((m, 2, 2))
            U2 = np.zeros((m, 2, 2))
            if alpha_s > 0.0:
                c1w = alpha_s / wt
                D += (c1w + np.roll(c1w, 1))[:, None, None] * I2
                U1 -= c1w[:, None, None] * M1
            if beta_s > 0.0:
                a_v = 1.0 / np.roll(wt, 1)
                c_v = 1.0 / wt
                b_v = -(a_v + c_v)
                s_v = beta_s / ht
                # Contributions from vertex j to (j-1, j, j+1):
                D += (s_v * b_v * b_v)[:, None, None] * I2
                D += np.roll(s_v * a_v * a_v, -1)[:, None, None] * I2
                D += np.roll(s_v * c_v * c_v, 1)[:, None, None] * I2
                U1 += (np.roll(s_v * a_v * b_v, -1) + s_v * b_v * c_v)[:, None, None] * M1
                U2 += np.roll(s_v * a_v * c_v, -1)[:, None, None] * M2

        out[c0:c1] = solve_cyclic_block_pentadiagonal(D, U1, U2, rhs_all[c0:c1])
    return out


def solve_1d_cyclic_tridiagonal(
    mu: float,
    alpha: float,
    rhs: np.ndarray,
    n0: int = 0,
    edge_w: np.ndarray | None = None,
    arc_length_metric: bool = False,
) -> np.ndarray:
    """Cheap O(N) 1D cyclic scalar smoother for normal component."""
    n = len(rhs)
    if alpha <= 0.0:
        return rhs / max(mu, 1e-12)
    out = np.zeros(n)
    use_arc = arc_length_metric and edge_w is not None and len(edge_w) == n
    for c0, c1 in _components(n, n0):
        m = c1 - c0
        if not use_arc:
            k = np.fft.rfftfreq(m, d=1.0 / m)
            eig = 2.0 * (1.0 - np.cos(2.0 * np.pi * k / m))
            out[c0:c1] = np.fft.irfft(np.fft.rfft(rhs[c0:c1]) / (mu + alpha * eig), n=m)
        else:
            wc = np.asarray(edge_w[c0:c1], dtype=float)
            L = max(float(np.sum(wc)), 1e-12)
            wt = np.maximum(wc / L, max(1e-4 / m, 1e-8))
            ht = 0.5 * (np.roll(wt, 1) + wt)
            alpha_s = alpha / (64.0 ** 2)
            # Exact cyclic tridiagonal solve via Sherman-Morrison (SPD)
            c_e = alpha_s / wt
            diag = mu * ht + c_e + np.roll(c_e, 1)
            off = -c_e[:-1]
            abs_b = float(c_e[-1])
            a_d = diag.copy()
            a_d[0] -= abs_b
            a_d[-1] -= abs_b
            y = rhs[c0:c1].astype(float).copy()
            z = np.zeros(m)
            z[0] = 1.0
            z[-1] = -1.0
            cp = np.zeros(m)
            cp[0] = off[0] / a_d[0]
            y[0] /= a_d[0]
            z[0] /= a_d[0]
            for j in range(1, m):
                sub = off[j - 1]
                denom = max(a_d[j] - sub * cp[j - 1], 1e-18)
                cp[j] = (off[j] / denom) if (j + 1 < m) else 0.0
                y[j] = (y[j] - sub * y[j - 1]) / denom
                z[j] = (z[j] - sub * z[j - 1]) / denom
            for j in range(m - 2, -1, -1):
                y[j] -= cp[j] * y[j + 1]
                z[j] -= cp[j] * z[j + 1]
            fact = (abs_b * (y[0] - y[-1])) / (1.0 + abs_b * (z[0] - z[-1]))
            out[c0:c1] = y - fact * z
    return out


# ---------------------------------------------------------------------------
# Relaxation Loop (Step 1 + Step 2 + Retraction + Capped Normal + Armijo)
# ---------------------------------------------------------------------------


@dataclass
class SolverConfig:
    solver: str = "coupled"       # coupled | local | sobolev
    frame_mode: str = "seifert"   # seifert | carried
    lam_n: float = 0.25           # weight on conformal dipole channel K_n
    w_tp: float = 1.5             # Curve-TP weight from same T×r as Biot-Savart (kills antiparallel pinch!)
    p_tp: float = 3.5             # TP exponent (strong self-avoidance at crossings)
    w_lorentz: float = 0.0        # optional Lorentz conormal assist (0 = pure variational)
    use_curvature: bool = True    # 2nd-order curved manifold retraction ½ ξᵀ S ξ n̂
    eps: float = 1e-3             # core regularization in K_T, K_n
    core_a: float = 0.08          # Biot-Savart core radius
    skip: int = 1                 # adjacent edge pair skip
    mu: float = 1.0               # Step-2 proximal mass
    alpha: float = 20.0           # Step-2 immersed-manifold H1 weight
    beta: float = 8.0             # Step-2 immersed-manifold H2 weight
    alpha_n: float = 12.0         # normal-channel smoothing weight
    arc_length_metric: bool = True  # subdivision-invariant arc-length Step-2 metric
    normal_scale: float = 0.35    # relative step weight for off-manifold normal update
    dipole_dt: float = 0.15       # carried-dipole twist relaxation step
    seifert_align: float = 0.05   # soft alignment of carried dipole toward Seifert normal
    max_move_frac: float = 0.15   # clearance cap: max |Δx| <= frac * max(dmin, dmin_floor)
    dmin_floor: float = 0.04      # floor so touching raw-braid seeds can open instead of freezing
    max_step_abs: float = 0.12    # absolute step cap (RMS-normalized curve)
    w_len: float = 25.0           # scale-invariant equal-arc-length regularizer (prevents vertex bunching)
    scale_pin: bool = True        # hold RMS radius = R0 (prevents scale drift)
    steps: int = 60
    n0: int = 0


def _recenter_scale(x: np.ndarray, r0: float, pin: bool) -> np.ndarray:
    c = np.mean(x, axis=0, keepdims=True)
    y = x - c
    if pin:
        r = rms_radius(y)
        if r > 1e-12:
            y = y * (r0 / r)
    return y


def _update_carried_normals(
    x_old: np.ndarray,
    x_new: np.ndarray,
    n_edge: np.ndarray,
    g_n: np.ndarray,
    n_seifert_edge: np.ndarray,
    cfg: SolverConfig,
) -> np.ndarray:
    """Parallel-transport carried edge normals and relax twist about T."""
    _, _, _, _, _, T_old = edge_geometry(x_old, cfg.n0)
    _, _, _, _, _, T_new = edge_geometry(x_new, cfg.n0)
    n_tr = minimal_rotation_transport(T_old, T_new, n_edge)
    b_new = np.cross(T_new, n_tr)
    # Twist torque from -∇_n E_n plus optional soft Seifert alignment
    g_tr = minimal_rotation_transport(T_old, T_new, g_n) if np.any(g_n) else g_n
    torque = -np.sum(g_tr * b_new, axis=1)
    if cfg.seifert_align > 0.0:
        # Align n_tr gently toward ±n_seifert (headless sign match to avoid 180° flip)
        dot_s = np.sum(n_tr * n_seifert_edge, axis=1)
        sign_s = np.where(dot_s >= 0.0, 1.0, -1.0)
        torque += cfg.seifert_align * np.sum((sign_s[:, None] * n_seifert_edge) * b_new, axis=1)
    # Cap per-step rotation angle to 0.25 rad
    max_t = float(np.max(np.abs(torque))) if len(torque) else 0.0
    if max_t > 1e-12:
        dtheta = np.clip(cfg.dipole_dt * torque / max(max_t, 1.0), -0.25, 0.25)
    else:
        dtheta = np.zeros_like(torque)
    n_upd = np.cos(dtheta)[:, None] * n_tr + np.sin(dtheta)[:, None] * b_new
    n_upd = n_upd - np.sum(n_upd * T_new, axis=1, keepdims=True) * T_new
    return n_upd / np.maximum(np.linalg.norm(n_upd, axis=1, keepdims=True), 1e-15)


def relax_knot(
    x_init: np.ndarray,
    cfg: SolverConfig,
    *,
    snapshot_every: int = 0,
) -> dict[str, object]:
    """Run the two-step Conformal Dipole + Seifert Level-Set relaxation."""
    x = x_init.copy()
    r0 = rms_radius(x)
    x = _recenter_scale(x, r0, cfg.scale_pin)

    nxt, _, _, _, _, T_e = edge_geometry(x, cfg.n0)
    mf = build_seifert_manifolds(x, core_a=cfg.core_a, n0=cfg.n0)
    if cfg.frame_mode == "carried":
        n_edge = init_edge_normals_bishop(x, cfg.n0)
    else:
        n_edge = vertex_to_edge_normals(mf.n, T_e, nxt)

    history: list[dict[str, float]] = []
    snapshots: list[tuple[int, np.ndarray, float]] = []
    prev_n = mf.n.copy()
    accepts = 0

    for step in range(cfg.steps):
        nxt, _, _, _, w_e, T_e = edge_geometry(x, cfg.n0)
        mf = build_seifert_manifolds(x, core_a=cfg.core_a, n0=cfg.n0, prev_n=prev_n)
        prev_n = mf.n.copy()
        n_seifert_edge = vertex_to_edge_normals(mf.n, T_e, nxt)
        if cfg.frame_mode == "seifert":
            n_edge = n_seifert_edge

        ev = conformal_energy_and_grad(
            x,
            n_edge,
            lam_n=cfg.lam_n,
            w_tp=cfg.w_tp,
            p_tp=cfg.p_tp,
            w_len=cfg.w_len,
            eps=cfg.eps,
            skip=cfg.skip,
            n0=cfg.n0,
            compute_grad=True,
        )
        E0 = float(ev["E"])
        g_x = np.asarray(ev["grad_x"])
        g_n = np.asarray(ev["grad_n"])

        if snapshot_every > 0 and (step % snapshot_every == 0):
            snapshots.append((step, x.copy(), E0))

        # Force F = -∇_x E (+ optional Lorentz conormal assist)
        F = -g_x
        if cfg.w_lorentz != 0.0:
            F_lor = np.cross(mf.T, mf.B)
            fnorm = np.linalg.norm(F)
            lnorm = np.linalg.norm(F_lor)
            if lnorm > 1e-12 and fnorm > 1e-12:
                F = F + cfg.w_lorentz * (fnorm / lnorm) * F_lor

        # Remove global translation and pure radial dilation from force if scale_pin
        F = F - np.mean(F, axis=0, keepdims=True)
        if cfg.scale_pin:
            xr = np.sum(x * x)
            if xr > 1e-12:
                F = F - (np.sum(F * x) / xr) * x

        # Compute search direction
        if cfg.solver == "sobolev":
            # 1D FFT H^{3/2} baseline (per component)
            dx_lin = np.zeros_like(x)
            for c0, c1 in _components(len(x), cfg.n0):
                dx_lin[c0:c1] = sobolev_precond_h(F[c0:c1], s=1.5, lam=8.0)
            quad_lift = np.zeros_like(x)
        else:
            # Step 2: 2D local-manifold minimization in (u_i, v_i) ∈ T_{x_i} M_i
            xi = solve_immersed_manifold_step(
                mf,
                F,
                mode=cfg.solver,
                mu=cfg.mu,
                alpha=cfg.alpha,
                beta=cfg.beta,
                n0=cfg.n0,
                edge_w=w_e,
                arc_length_metric=cfg.arc_length_metric,
            )
            dx_tan = np.einsum("nia,na->ni", mf.E, xi)

            # Normal-to-manifold component (smoothed along curve, damped by normal_scale)
            f_n = np.sum(mf.n * F, axis=1)
            w_n = cfg.normal_scale * solve_1d_cyclic_tridiagonal(
                cfg.mu,
                cfg.alpha_n,
                f_n,
                n0=cfg.n0,
                edge_w=w_e,
                arc_length_metric=cfg.arc_length_metric,
            )
            dx_lin = dx_tan + w_n[:, None] * mf.n

            # 2nd-order curved level-set manifold retraction ½ (ξᵀ S ξ) n̂
            if cfg.use_curvature:
                lift = 0.5 * np.einsum("na,nab,nb->n", xi, mf.S, xi)
                quad_lift = lift[:, None] * mf.n
            else:
                quad_lift = np.zeros_like(x)

        # Normalize search direction to unit max-vertex displacement for clean step sizing
        max_lin = float(np.max(np.linalg.norm(dx_lin, axis=1)))
        if max_lin < 1e-14:
            break
        dx_unit = dx_lin / max_lin
        # Scale quadratic lift consistently with τ (dx_lin = max_lin * dx_unit => lift scales as 1/max_lin²)
        quad_unit = quad_lift / (max_lin * max_lin)

        # Clearance-aware step cap: NEVER exceed 0.20 * dmin on an embedded knot
        dmin = fast_min_seg_distance(x, n0=cfg.n0, skip=max(2, cfg.skip + 1))
        eff_d = dmin if dmin > 1e-3 else cfg.dmin_floor
        tau_max = min(cfg.max_step_abs, cfg.max_move_frac * eff_d)

        # Backtracking line search on true E_conf (with scale pin + topology guard)
        accepted = False
        tau = tau_max
        x_best = x
        n_best = n_edge
        E_best = E0
        for _ in range(14):
            # Cap quadratic lift to at most 0.35 of linear move so retraction never overshoots
            ql = (tau * tau) * quad_unit
            ql_nrm = np.linalg.norm(ql, axis=1, keepdims=True)
            lin_nrm = np.linalg.norm(tau * dx_unit, axis=1, keepdims=True)
            ql = np.where(ql_nrm > 0.35 * lin_nrm, ql * (0.35 * lin_nrm / np.maximum(ql_nrm, 1e-15)), ql)

            x_try = _recenter_scale(x + tau * dx_unit + ql, r0, cfg.scale_pin)
            # Topology guard: if currently embedded (dmin > 0.02), reject steps that collapse clearance > 50% in one jump
            if dmin > 0.02:
                d_try = fast_min_seg_distance(x_try, n0=cfg.n0, skip=max(2, cfg.skip + 1))
                if d_try < 0.5 * dmin and d_try < 0.08:
                    tau *= 0.5
                    continue
            # Hold n_edge fixed during the x line search (exact variational consistency with grad_x)
            ev_try = conformal_energy_and_grad(
                x_try,
                n_edge,
                lam_n=cfg.lam_n,
                w_tp=cfg.w_tp,
                p_tp=cfg.p_tp,
                w_len=cfg.w_len,
                eps=cfg.eps,
                skip=cfg.skip,
                n0=cfg.n0,
                compute_grad=False,
            )
            E_try = float(ev_try["E"])
            if E_try < E0 - 1e-12 * abs(E0):
                x_best = x_try
                if cfg.frame_mode == "carried":
                    n_best = _update_carried_normals(x, x_try, n_edge, g_n, n_seifert_edge, cfg)
                else:
                    n_best = n_edge
                E_best = E_try
                accepted = True
                break
            tau *= 0.5

        if accepted:
            x = x_best
            n_edge = n_best
            accepts += 1

        wr = fast_writhe(x) if cfg.n0 == 0 else float("nan")
        history.append(
            {
                "step": float(step),
                "E": E_best,
                "E_T": float(ev["E_T"]),
                "E_n": float(ev["E_n"]),
                "dmin": dmin,
                "wr": wr,
                "tau": tau if accepted else 0.0,
            }
        )
        if not accepted:
            break

    # Final evaluation
    nxt, _, _, _, _, T_e = edge_geometry(x, cfg.n0)
    mf = build_seifert_manifolds(x, core_a=cfg.core_a, n0=cfg.n0, prev_n=prev_n)
    if cfg.frame_mode == "seifert":
        n_edge = vertex_to_edge_normals(mf.n, T_e, nxt)
    ev_end = conformal_energy_and_grad(
        x,
        n_edge,
        lam_n=cfg.lam_n,
        w_tp=cfg.w_tp,
        p_tp=cfg.p_tp,
        w_len=cfg.w_len,
        eps=cfg.eps,
        skip=cfg.skip,
        n0=cfg.n0,
        compute_grad=False,
    )
    if snapshot_every > 0:
        snapshots.append((cfg.steps, x.copy(), float(ev_end["E"])))

    return {
        "x": x,
        "n_edge": n_edge,
        "manifold": mf,
        "E_end": float(ev_end["E"]),
        "E_T_end": float(ev_end["E_T"]),
        "E_n_end": float(ev_end["E_n"]),
        "accepts": accepts,
        "history": history,
        "snapshots": snapshots,
    }


def _min_dist_general(x: np.ndarray, n0: int) -> float:
    """Minimum pairwise vertex/midpoint distance across components (for 2-component links)."""
    if n0 <= 0:
        return min_seg_distance(x, skip=2)
    a = x[:n0]
    b = x[n0:]
    d_cross = float(np.min(np.linalg.norm(a[:, None, :] - b[None, :, :], axis=-1)))
    d_a = min_seg_distance(a, skip=2)
    d_b = min_seg_distance(b, skip=2)
    return min(d_cross, d_a, d_b)


def gauss_linking_number(x: np.ndarray, n0: int) -> float:
    """Discrete Gauss linking integral between components [0:n0] and [n0:]."""
    a = x[:n0]
    b = x[n0:]
    ea = np.roll(a, -1, axis=0) - a
    eb = np.roll(b, -1, axis=0) - b
    ma = 0.5 * (a + np.roll(a, -1, axis=0))
    mb = 0.5 * (b + np.roll(b, -1, axis=0))
    r = ma[:, None, :] - mb[None, :, :]
    r3 = np.maximum(np.linalg.norm(r, axis=-1) ** 3, 1e-18)
    cross = np.cross(ea[:, None, :], eb[None, :, :])
    num = np.sum(cross * r, axis=-1)
    return float(np.sum(num / r3) / (4.0 * np.pi))


# ---------------------------------------------------------------------------
# Seeds
# ---------------------------------------------------------------------------


def ellipse_seed(n: int = 48, a: float = 1.6, b: float = 0.45) -> np.ndarray:
    t = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    return center_and_scale(np.stack([a * np.cos(t), b * np.sin(t), np.zeros(n)], 1), 1.0)


def braid_word_to_closed_curve(
    strands: int,
    word: list[int],
    *,
    n_out: int = 80,
    sub: int = 6,
    R0: float = 1.0,
    dr: float = 0.22,
    hz: float = 0.20,
) -> np.ndarray:
    """Embed a single-component closed braid cleanly around an annulus (no return-chord cuts)."""
    from bishop_solid_angle import _resample_closed

    L = len(word)
    pts: list[list[float]] = []
    s = 0
    k = 0
    visited: set[tuple[int, int]] = set()
    while (s, k) not in visited:
        visited.add((s, k))
        g = word[k]
        idx = abs(g) - 1
        sgn = 1.0 if g > 0 else -1.0
        if s == idx:
            s_next, z_amp = idx + 1, sgn * hz
        elif s == idx + 1:
            s_next, z_amp = idx, -sgn * hz
        else:
            s_next, z_amp = s, 0.0
        for m in range(sub):
            t = m / sub
            theta = 2.0 * np.pi * (k + t) / L
            u = 0.5 - 0.5 * np.cos(np.pi * t)
            r_idx = (1.0 - u) * s + u * s_next
            r = R0 + dr * (r_idx - 0.5 * (strands - 1))
            z = z_amp * np.sin(np.pi * t)
            pts.append([r * np.cos(theta), r * np.sin(theta), z])
        s = s_next
        k = (k + 1) % L
    if len(visited) != strands * L:
        raise ValueError(f"braid word is not a single component ({len(visited)} vs {strands * L})")
    return center_and_scale(_resample_closed(np.asarray(pts, dtype=float), n_out), 1.0)


def load_catalog_braids(names: list[str]) -> dict[str, tuple[int, list[int]]]:
    """Load (strands, word) entries by name from assets/knots/braids.json."""
    import json

    want = set(names)
    found: dict[str, tuple[int, list[int]]] = {}
    with open(ROOT / "assets" / "knots" / "braids.json") as f:
        data = json.load(f)
    for entry in data["knots"]:
        nm = entry["name"]
        if nm in want:
            found[nm] = (int(entry["strands"]), [int(v) for v in entry["word"]])
            if len(found) == len(want):
                break
    return found


def hopf_link_seed(n_per: int = 24, R: float = 1.0, offset: float = 0.75) -> tuple[np.ndarray, int]:
    t = np.linspace(0.0, 2.0 * np.pi, n_per, endpoint=False)
    c0 = np.stack([R * np.cos(t) - 0.5 * offset, R * np.sin(t), np.zeros(n_per)], 1)
    c1 = np.stack([R * np.cos(t) + 0.5 * offset, np.zeros(n_per), R * np.sin(t)], 1)
    x = center_and_scale(np.vstack([c0, c1]), 1.0)
    return x, n_per


def two_near_circles_seed(n_per: int = 24, gap: float = 0.2) -> tuple[np.ndarray, int]:
    t = np.linspace(0.0, 2.0 * np.pi, n_per, endpoint=False)
    c0 = np.stack([np.cos(t) - (1.0 + 0.5 * gap), np.sin(t), np.zeros(n_per)], 1)
    c1 = np.stack([np.cos(t) + (1.0 + 0.5 * gap), np.sin(t), np.zeros(n_per)], 1)
    return np.vstack([c0, c1]), n_per


def circularity_ratio(x: np.ndarray) -> float:
    """Ratio min_radius / max_radius about centroid (1.0 = perfect circle/sphere)."""
    c = np.mean(x, axis=0, keepdims=True)
    r = np.linalg.norm(x - c, axis=1)
    return float(np.min(r) / max(np.max(r), 1e-15))


def planarity_ratio(x: np.ndarray) -> float:
    """Smallest / largest PCA singular value (0.0 = perfectly planar)."""
    y = x - np.mean(x, axis=0, keepdims=True)
    s = np.linalg.svd(y, compute_uv=False)
    return float(s[-1] / max(s[0], 1e-15))


# ---------------------------------------------------------------------------
# Gate 1: Analytic Invariants & Finite-Difference Probes
# ---------------------------------------------------------------------------


def probe_gate1_invariants() -> None:
    print("=== Gate 1: Analytic invariants & FD verification ===")

    # 1a) Exact zero of K_T and K_n on regular N-gon (eps=0)
    xc = circle_seed(32)
    _, _, _, _, _, Tc = edge_geometry(xc)
    nc_flat = np.tile(np.array([[0.0, 0.0, 1.0]]), (32, 1))
    ev_c = conformal_energy_and_grad(xc, nc_flat, lam_n=1.0, eps=0.0, skip=1, compute_grad=False)
    print(f"  circle (eps=0): E_T = {ev_c['E_T']:.3e}, E_n(flat z) = {ev_c['E_n']:.3e}")
    assert abs(ev_c["E_T"]) < 1e-13, f"K_T not zero on circle: {ev_c['E_T']}"
    assert abs(ev_c["E_n"]) < 1e-13, f"K_n not zero on flat circle: {ev_c['E_n']}"

    # 1b) Exact zero of K_n on a round sphere (radial unit normals!)
    rng = np.random.default_rng(42)
    pts = rng.normal(size=(40, 3))
    pts /= np.linalg.norm(pts, axis=1, keepdims=True)
    r = pts[:, None, :] - pts[None, :, :]
    r2 = np.sum(r * r, axis=-1)
    mask = ~np.eye(40, dtype=bool)
    inv_r2 = np.where(mask, 1.0 / np.where(mask, r2, 1.0), 0.0)
    an = np.sum(pts[:, None, :] * r, axis=-1)
    bn = np.sum(pts[None, :, :] * r, axis=-1)
    cn = pts @ pts.T
    kn_sphere = (1.0 - cn) * inv_r2 + 2.0 * an * bn * inv_r2 * inv_r2
    max_kn_sphere = float(np.max(np.abs(kn_sphere)))
    print(f"  sphere radial normals: max |K_n| = {max_kn_sphere:.3e}")
    assert max_kn_sphere < 1e-13, f"K_n not zero on sphere: {max_kn_sphere}"

    # 1c) Local limit of K_n on a twisted framed circle = ½ τ_g² (normal bend κ_n² cancels!)
    # Circle of radius R=1 with ribbon normal rotating at twist rate tau_g = 2.0 rad/arc
    R = 1.0
    tau_g = 2.0
    ds = 1e-4
    p0 = np.array([R, 0.0, 0.0])
    p1 = np.array([R * np.cos(ds), R * np.sin(ds), 0.0])
    # Radial outward normal at s=0 is e_r(0)=(1,0,0), rotated around tangent by phi = tau_g * s
    def frame_n(s: float) -> np.ndarray:
        er = np.array([np.cos(s), np.sin(s), 0.0])
        ez = np.array([0.0, 0.0, 1.0])
        return np.cos(tau_g * s) * er + np.sin(tau_g * s) * ez

    n0_v, n1_v = frame_n(0.0), frame_n(ds)
    dr = p1 - p0
    dr2 = float(np.dot(dr, dr))
    kn_loc = (1.0 - np.dot(n0_v, n1_v) + 2.0 * np.dot(n0_v, dr) * np.dot(n1_v, dr) / dr2) / dr2
    expected = 0.5 * tau_g * tau_g
    rel_twist = abs(kn_loc - expected) / expected
    print(f"  local limit K_n on twisted circle: got {kn_loc:.6f}, expected ½τ_g²={expected:.6f} (rel={rel_twist:.2e})")
    assert rel_twist < 1e-5, f"K_n local twist limit mismatch: {rel_twist}"

    # 1d) Finite-difference check of ∇_x E_conf and ∇_n E_conf (with K_T + K_n + K_TP + E_len)
    xt = torus_knot_seed(18, p=2, q=3)
    nt = init_edge_normals_bishop(xt)
    ev_t = conformal_energy_and_grad(xt, nt, lam_n=0.7, w_tp=0.4, p_tp=2.0, w_len=10.0, eps=0.05, skip=1)
    gx = np.asarray(ev_t["grad_x"])
    gn = np.asarray(ev_t["grad_n"])

    h = 1e-6
    gx_fd = np.zeros_like(xt)
    for i in range(len(xt)):
        for c in range(3):
            xp = xt.copy(); xp[i, c] += h
            xm = xt.copy(); xm[i, c] -= h
            ep = float(conformal_energy_and_grad(xp, nt, lam_n=0.7, w_tp=0.4, p_tp=2.0, w_len=10.0, eps=0.05, skip=1, compute_grad=False)["E"])
            em = float(conformal_energy_and_grad(xm, nt, lam_n=0.7, w_tp=0.4, p_tp=2.0, w_len=10.0, eps=0.05, skip=1, compute_grad=False)["E"])
            gx_fd[i, c] = (ep - em) / (2.0 * h)
    rel_gx = float(np.linalg.norm(gx - gx_fd) / np.linalg.norm(gx_fd))

    gn_fd = np.zeros_like(nt)
    for i in range(len(nt)):
        for c in range(3):
            np_ = nt.copy(); np_[i, c] += h
            nm_ = nt.copy(); nm_[i, c] -= h
            ep = float(conformal_energy_and_grad(xt, np_, lam_n=0.7, w_tp=0.4, p_tp=2.0, w_len=10.0, eps=0.05, skip=1, compute_grad=False)["E"])
            em = float(conformal_energy_and_grad(xt, nm_, lam_n=0.7, w_tp=0.4, p_tp=2.0, w_len=10.0, eps=0.05, skip=1, compute_grad=False)["E"])
            gn_fd[i, c] = (ep - em) / (2.0 * h)
    rel_gn = float(np.linalg.norm(gn - gn_fd) / np.linalg.norm(gn_fd))
    print(f"  FD grad_x rel err = {rel_gx:.3e}, FD grad_n rel err = {rel_gn:.3e}")
    assert rel_gx < 1e-6, f"grad_x FD fail: {rel_gx}"
    assert rel_gn < 1e-6, f"grad_n FD fail: {rel_gn}"

    # 1e) Analytic Biot-Savart Jacobian ∇B vs FD + trace-free check
    q = np.array([[0.35, -0.2, 0.55], [-0.4, 0.6, -0.3]])
    Bq, Jq = biot_savart_and_jacobian(q, xt, core_a=0.08, exclude_incident=False)
    Jq_fd = np.zeros_like(Jq)
    for qi in range(len(q)):
        for col in range(3):
            qp = q.copy(); qp[qi, col] += h
            qm = q.copy(); qm[qi, col] -= h
            Bp, _ = biot_savart_and_jacobian(qp, xt, core_a=0.08, exclude_incident=False)
            Bm, _ = biot_savart_and_jacobian(qm, xt, core_a=0.08, exclude_incident=False)
            Jq_fd[qi, :, col] = (Bp[qi] - Bm[qi]) / (2.0 * h)
    rel_J = float(np.linalg.norm(Jq - Jq_fd) / np.linalg.norm(Jq_fd))
    max_tr = float(np.max(np.abs(np.trace(Jq, axis1=1, axis2=2))))
    # Also check curl B -> 0 as O(h²) under polygon refinement off-wire
    _, Jq_c = biot_savart_and_jacobian(q, torus_knot_seed(36, p=2, q=3), core_a=0.0, exclude_incident=False)
    _, Jq_f = biot_savart_and_jacobian(q, torus_knot_seed(144, p=2, q=3), core_a=0.0, exclude_incident=False)
    asym_c = float(np.linalg.norm(Jq_c - np.swapaxes(Jq_c, 1, 2)) / np.linalg.norm(Jq_c))
    asym_f = float(np.linalg.norm(Jq_f - np.swapaxes(Jq_f, 1, 2)) / np.linalg.norm(Jq_f))
    print(f"  Biot-Savart ∇B: FD rel={rel_J:.3e}, |div B|={max_tr:.3e}, off-wire |curl B|/|∇B| N=36:{asym_c:.2e} -> N=144:{asym_f:.2e}")
    assert rel_J < 1e-6, f"∇B FD fail: {rel_J}"
    assert max_tr < 1e-13, f"div B != 0: {max_tr}"
    assert asym_f < asym_c * 0.1, f"curl B did not converge as O(h²): {asym_c} -> {asym_f}"

    # 1f) Verify O(N) cyclic 2×2-block pentadiagonal solver matches dense solve to 1e-13
    mf = build_seifert_manifolds(xt, core_a=0.08)
    F_rand = rng.normal(size=xt.shape)
    xi_fast = solve_immersed_manifold_step(mf, F_rand, mode="coupled", mu=1.3, alpha=7.0, beta=2.5)
    # Build dense 2N×2N reference
    N = len(xt)
    A_dense = np.zeros((2 * N, 2 * N))
    rhs_dense = np.einsum("nia,ni->na", mf.E, F_rand).reshape(2 * N)
    for i in range(N):
        i1 = (i + 1) % N
        i2 = (i + 2) % N
        M1 = mf.E[i].T @ mf.E[i1]
        M2 = mf.E[i].T @ mf.E[i2]
        A_dense[2 * i : 2 * i + 2, 2 * i : 2 * i + 2] += (1.3 + 2.0 * 7.0 + 6.0 * 2.5) * np.eye(2)
        A_dense[2 * i : 2 * i + 2, 2 * i1 : 2 * i1 + 2] += -(7.0 + 4.0 * 2.5) * M1
        A_dense[2 * i1 : 2 * i1 + 2, 2 * i : 2 * i + 2] += -(7.0 + 4.0 * 2.5) * M1.T
        A_dense[2 * i : 2 * i + 2, 2 * i2 : 2 * i2 + 2] += 2.5 * M2
        A_dense[2 * i2 : 2 * i2 + 2, 2 * i : 2 * i + 2] += 2.5 * M2.T
    xi_dense = np.linalg.solve(A_dense, rhs_dense).reshape(N, 2)
    rel_blk = float(np.linalg.norm(xi_fast - xi_dense) / np.linalg.norm(xi_dense))
    print(f"  O(N) cyclic 2×2-block pentadiagonal vs dense: rel err = {rel_blk:.3e}")
    assert rel_blk < 1e-13, f"block solver mismatch: {rel_blk}"
    print("  Gate 1 PASS.\n")


# ---------------------------------------------------------------------------
# Gates 2–5: Geometric Kill Gates
# ---------------------------------------------------------------------------


def run_probes() -> None:
    probe_gate1_invariants()

    print("=== Gate 2: Ellipse -> Circle circularization ===")
    xe = ellipse_seed(48)
    cfg = SolverConfig(solver="coupled", frame_mode="seifert", lam_n=0.25, w_tp=1.5, p_tp=3.5, steps=80)
    ev0 = conformal_energy_and_grad(
        xe, np.tile([0.0, 0.0, 1.0], (48, 1)),
        lam_n=cfg.lam_n, w_tp=cfg.w_tp, p_tp=cfg.p_tp, w_len=cfg.w_len, eps=cfg.eps, compute_grad=False,
    )
    res_e = relax_knot(xe, cfg)
    x_e = np.asarray(res_e["x"])
    print(
        f"  ellipse: E {ev0['E']:.2f} -> {res_e['E_end']:.4f} (E_T={res_e['E_T_end']:.4f}), "
        f"circ {circularity_ratio(xe):.3f} -> {circularity_ratio(x_e):.4f}, "
        f"accepts={res_e['accepts']}"
    )
    assert circularity_ratio(x_e) > 0.95, f"ellipse did not circularize: {circularity_ratio(x_e)}"

    print("\n=== Gate 3: Helix stadium twist/writhe unwind (no pinch) ===")
    xs = stadium_seed(48)
    d0 = min_seg_distance(xs, skip=2)
    wr0 = wr_signed(xs)
    cfg_s = SolverConfig(solver="coupled", frame_mode="seifert", lam_n=0.25, w_tp=1.5, p_tp=3.5, steps=200)
    res_s = relax_knot(xs, cfg_s)
    x_s = np.asarray(res_s["x"])
    d1 = min_seg_distance(x_s, skip=2)
    wr1 = wr_signed(x_s)
    print(
        f"  stadium (seifert): E_end={res_s['E_end']:.3f} (E_T={res_s['E_T_end']:.3f}), "
        f"|Wr| {abs(wr0):.3f} -> {abs(wr1):.3f}, "
        f"circ {circularity_ratio(xs):.3f} -> {circularity_ratio(x_s):.3f}, "
        f"planarity {planarity_ratio(xs):.3f} -> {planarity_ratio(x_s):.3f}, "
        f"dmin {d0:.3f} -> {d1:.3f}, accepts={res_s['accepts']}"
    )
    assert abs(wr1) < 0.05 and circularity_ratio(x_s) > 0.95 and d1 > 0.15

    print("\n=== Gate 4: Two near circles + Hopf link (self-avoidance & |Lk|=1) ===")
    x2, n0_2 = two_near_circles_seed(20, gap=0.18)
    d2_0 = _min_dist_general(x2, n0_2)
    cfg_2 = SolverConfig(solver="coupled", frame_mode="seifert", lam_n=0.25, w_tp=1.5, p_tp=3.5, steps=40, n0=n0_2, scale_pin=False)
    res_2 = relax_knot(x2, cfg_2)
    d2_1 = _min_dist_general(np.asarray(res_2["x"]), n0_2)
    print(f"  two near circles: gap {d2_0:.3f} -> {d2_1:.3f}, E_end={res_2['E_end']:.2f}")
    assert d2_1 > d2_0 * 1.4, f"two circles did not open gap: {d2_0} -> {d2_1}"

    xh, n0_h = hopf_link_seed(24)
    lk0 = gauss_linking_number(xh, n0_h)
    dh0 = _min_dist_general(xh, n0_h)
    cfg_h = SolverConfig(solver="coupled", frame_mode="seifert", lam_n=0.25, w_tp=1.5, p_tp=3.5, steps=80, n0=n0_h)
    res_h = relax_knot(xh, cfg_h)
    xh1 = np.asarray(res_h["x"])
    lk1 = gauss_linking_number(xh1, n0_h)
    dh1 = _min_dist_general(xh1, n0_h)
    print(
        f"  Hopf link: Lk {lk0:.3f} -> {lk1:.3f}, dmin {dh0:.3f} -> {dh1:.3f}, "
        f"E_end={res_h['E_end']:.2f}, accepts={res_h['accepts']}"
    )
    assert abs(abs(lk1) - 1.0) < 0.08, f"Hopf link lost linking: {lk1}"

    print("\n=== Gate 5: Nontrivial knots (3_1, 4_1, 5_1 torus + 5_2 braid; N=64) ===")
    knot_cases: list[tuple[str, np.ndarray]] = [
        ("3_1_param", torus_knot_seed(64, p=2, q=3)),
        ("4_1_param", figure_eight_seed(64)),
        ("5_1_param", torus_knot_seed(64, p=2, q=5)),
        ("5_2_braid", center_and_scale(windychien_seed("5_2", n_out=64), 1.0)),
    ]
    for name, xk in knot_cases:
        dk0 = min_seg_distance(xk, skip=2)
        dfar0 = min_seg_distance(xk, skip=4)
        wrk0 = wr_signed(xk)
        cfg_k = SolverConfig(solver="coupled", frame_mode="seifert", lam_n=0.25, w_tp=1.5, p_tp=3.5, steps=120)
        mf0 = build_seifert_manifolds(xk, core_a=cfg_k.core_a)
        nxt0, _, _, _, _, Te0 = edge_geometry(xk)
        ne0 = vertex_to_edge_normals(mf0.n, Te0, nxt0)
        E_k0 = float(conformal_energy_and_grad(
            xk, ne0, lam_n=cfg_k.lam_n, w_tp=cfg_k.w_tp, p_tp=cfg_k.p_tp, w_len=cfg_k.w_len, eps=cfg_k.eps, compute_grad=False
        )["E"])
        t0 = time.perf_counter()
        res_k = relax_knot(xk, cfg_k)
        dt_ms = 1e3 * (time.perf_counter() - t0)
        xk1 = np.asarray(res_k["x"])
        dk1 = min_seg_distance(xk1, skip=2)
        dfar1 = min_seg_distance(xk1, skip=4)
        wrk1 = wr_signed(xk1)
        print(
            f"  {name:10s}: E {E_k0:8.1f} -> {res_k['E_end']:7.1f} "
            f"(E_T={res_k['E_T_end']:5.1f}, E_n={res_k['E_n_end']:5.1f}), "
            f"d2 {dk0:.3f}->{dk1:.3f} d4 {dfar0:.3f}->{dfar1:.3f}, Wr {wrk0:5.2f}->{wrk1:5.2f}, "
            f"accepts={res_k['accepts']:3d}, {dt_ms:.0f} ms"
        )
        assert res_k["E_end"] < E_k0, f"{name} did not descend"
        if dfar0 > 0.05:
            assert dfar1 > 0.08, f"{name} collapsed d_far={dfar1}"


# ---------------------------------------------------------------------------
# Gate 6: Ablation Matrix
# ---------------------------------------------------------------------------


def run_ablations() -> None:
    print("=== Gate 6: Solver & Physics Ablations (stadium, 4_1, 5_2; 120 steps) ===")
    seeds = {
        "stadium": stadium_seed(48),
        "3_1_param": torus_knot_seed(64, p=2, q=3),
        "4_1_param": figure_eight_seed(64),
    }
    variants: list[tuple[str, SolverConfig]] = [
        ("coupled_seifert_curv", SolverConfig(solver="coupled", frame_mode="seifert", lam_n=0.25, w_tp=1.5, p_tp=3.5, use_curvature=True, steps=140)),
        ("coupled_seifert_flat", SolverConfig(solver="coupled", frame_mode="seifert", lam_n=0.25, w_tp=1.5, p_tp=3.5, use_curvature=False, steps=140)),
        ("coupled_lam0", SolverConfig(solver="coupled", frame_mode="seifert", lam_n=0.0, w_tp=1.5, p_tp=3.5, use_curvature=True, steps=140)),
        ("coupled_carried", SolverConfig(solver="coupled", frame_mode="carried", lam_n=0.25, w_tp=1.5, p_tp=3.5, use_curvature=True, steps=140)),
        ("coupled_p2_TP", SolverConfig(solver="coupled", frame_mode="seifert", lam_n=0.25, w_tp=1.5, p_tp=2.0, use_curvature=True, steps=140)),
        ("coupled_no_TP", SolverConfig(solver="coupled", frame_mode="seifert", lam_n=0.25, w_tp=0.0, use_curvature=True, steps=140)),
        ("local_seifert", SolverConfig(solver="local", frame_mode="seifert", lam_n=0.25, w_tp=1.5, p_tp=3.5, use_curvature=True, steps=140)),
        ("sobolev_fft", SolverConfig(solver="sobolev", frame_mode="seifert", lam_n=0.25, w_tp=1.5, p_tp=3.5, use_curvature=False, steps=140)),
    ]

    for sname, x0 in seeds.items():
        print(f"\n--- Seed: {sname} (dmin0={min_seg_distance(x0, skip=2):.3f}, Wr0={wr_signed(x0):.2f}, circ0={circularity_ratio(x0):.3f}) ---")
        print(f"  {'variant':22s} | {'E_T':>8s} | {'E_n':>8s} | {'dmin':>6s} | {'|Wr|':>6s} | {'circ':>6s} | {'plan':>6s} | {'acc':>4s} | {'ms':>5s}")
        for vname, cfg in variants:
            t0 = time.perf_counter()
            res = relax_knot(x0, cfg)
            ms = 1e3 * (time.perf_counter() - t0)
            x1 = np.asarray(res["x"])
            print(
                f"  {vname:22s} | {res['E_T_end']:8.2f} | {res['E_n_end']:8.2f} | "
                f"{min_seg_distance(x1, skip=2):6.3f} | {abs(wr_signed(x1)):6.3f} | "
                f"{circularity_ratio(x1):6.3f} | {planarity_ratio(x1):6.3f} | "
                f"{res['accepts']:4d} | {ms:5.0f}"
            )


# ---------------------------------------------------------------------------
# Visual Contact Sheets (--sheet)
# ---------------------------------------------------------------------------


def write_sheets(out_dir: str) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out_dir, exist_ok=True)
    cases: list[tuple[str, np.ndarray, SolverConfig]] = [
        ("stadium", stadium_seed(48), SolverConfig(solver="coupled", frame_mode="seifert", lam_n=0.25, w_tp=1.5, p_tp=3.5, steps=200)),
        ("3_1_param", torus_knot_seed(64, p=2, q=3), SolverConfig(solver="coupled", frame_mode="seifert", lam_n=0.25, w_tp=1.5, p_tp=3.5, steps=140)),
        ("4_1_param", figure_eight_seed(64), SolverConfig(solver="coupled", frame_mode="seifert", lam_n=0.25, w_tp=1.5, p_tp=3.5, steps=140)),
        ("5_1_param", torus_knot_seed(64, p=2, q=5), SolverConfig(solver="coupled", frame_mode="seifert", lam_n=0.25, w_tp=1.5, p_tp=3.5, steps=140)),
    ]

    fig = plt.figure(figsize=(16, 12), dpi=130)
    n_cols = 4
    for row, (name, x0, cfg) in enumerate(cases):
        snap_every = max(1, cfg.steps // 3)
        res = relax_knot(x0, cfg, snapshot_every=snap_every)
        snaps = res["snapshots"]
        # Pick 4 evenly spaced snapshots
        idxs = np.linspace(0, len(snaps) - 1, n_cols, dtype=int)
        for col, si in enumerate(idxs):
            step_i, xi, Ei = snaps[si]
            ax = fig.add_subplot(len(cases), n_cols, row * n_cols + col + 1, projection="3d")
            xc = np.vstack([xi, xi[0:1]])
            ax.plot(xc[:, 0], xc[:, 1], xc[:, 2], lw=2.0, color="#1f77b4")
            lim = float(np.max(np.abs(xi))) * 1.15
            ax.set_xlim(-lim, lim)
            ax.set_ylim(-lim, lim)
            ax.set_zlim(-lim, lim)
            ax.set_box_aspect([1, 1, 1])
            ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])
            dmin = min_seg_distance(xi, skip=2)
            ax.set_title(f"{name} s={step_i}\nE={Ei:.1f} d={dmin:.2f} Wr={wr_signed(xi):.2f}", fontsize=9)

    fig.tight_layout()
    out_path = os.path.join(out_dir, "conformal_seifert_sheet.png")
    fig.savefig(out_path)
    plt.close(fig)
    print(f"Wrote contact sheet: {out_path}")


def _render_gallery_sheet(
    cases: list[tuple[str, np.ndarray, SolverConfig]],
    out_path: str,
    title: str,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n_rows = len(cases)
    n_cols = 4
    fig = plt.figure(figsize=(16, 3.3 * n_rows), dpi=130)
    print(f"\n=== Rendering {title} -> {out_path} ===")
    for row, (name, x0, cfg) in enumerate(cases):
        d0 = min_seg_distance(x0, skip=2)
        wr0 = wr_signed(x0)
        t0 = time.perf_counter()
        snap_every = max(1, cfg.steps // 3)
        res = relax_knot(x0, cfg, snapshot_every=snap_every)
        ms = 1e3 * (time.perf_counter() - t0)
        x1 = np.asarray(res["x"])
        d1 = min_seg_distance(x1, skip=2)
        dmin_min = min(h["dmin"] for h in res["history"]) if res["history"] else d1
        wr1 = wr_signed(x1)
        print(
            f"  {name:12s}: E {res['snapshots'][0][2]:7.1f} -> {res['E_end']:7.1f} "
            f"(E_T={res['E_T_end']:5.1f}, E_n={res['E_n_end']:5.1f}), "
            f"d2 {d0:.3f}->{d1:.3f} (min={dmin_min:.3f}), "
            f"Wr {wr0:6.2f}->{wr1:6.2f}, circ={circularity_ratio(x1):.3f}, "
            f"acc={res['accepts']:3d}, {ms:.0f} ms"
        )
        snaps = res["snapshots"]
        idxs = np.linspace(0, len(snaps) - 1, n_cols, dtype=int)
        for col, si in enumerate(idxs):
            step_i, xi, Ei = snaps[si]
            ax = fig.add_subplot(n_rows, n_cols, row * n_cols + col + 1, projection="3d")
            xc = np.vstack([xi, xi[0:1]])
            # Color along arc length so crossings & over/under strands read clearly
            segs = len(xi)
            cmap = plt.get_cmap("viridis")
            for k in range(segs):
                ax.plot(
                    xc[k : k + 2, 0],
                    xc[k : k + 2, 1],
                    xc[k : k + 2, 2],
                    lw=2.1,
                    color=cmap(k / segs),
                )
            lim = float(np.max(np.abs(xi))) * 1.12
            ax.set_xlim(-lim, lim)
            ax.set_ylim(-lim, lim)
            ax.set_zlim(-lim, lim)
            ax.set_box_aspect([1, 1, 1])
            ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])
            dmin = min_seg_distance(xi, skip=2)
            ax.set_title(
                f"{name} s={step_i}\nE={Ei:.1f} d={dmin:.2f} Wr={wr_signed(xi):.2f}",
                fontsize=9,
            )
    fig.suptitle(title, fontsize=13, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.985])
    fig.savefig(out_path)
    plt.close(fig)
    print(f"Wrote contact sheet: {out_path}")


def write_hard_sheets(out_dir: str) -> None:
    os.makedirs(out_dir, exist_ok=True)
    cat = load_catalog_braids(["5_2", "6_1", "7_4", "8_18", "8_19", "9_16", "T5_4", "T8_3"])

    # Sheet A: Hard prime knots (hyperbolic + first non-alternating 8_19 + 9_16), carried dipole
    knot_cfg = SolverConfig(
        solver="coupled",
        frame_mode="carried",
        lam_n=0.25,
        w_tp=1.5,
        p_tp=3.5,
        w_len=25.0,
        steps=160,
    )
    hard_knots: list[tuple[str, np.ndarray, SolverConfig]] = []
    for name in ("5_2", "6_1", "7_4", "8_18", "8_19", "9_16"):
        st, wd = cat[name]
        hard_knots.append((name, braid_word_to_closed_curve(st, wd, n_out=80), knot_cfg))
    _render_gallery_sheet(
        hard_knots,
        os.path.join(out_dir, "hard_knots_sheet.png"),
        "Hard Prime Knots — Conformal Dipole (K_T + λ K_n + K_TP) + O(N) Seifert 2D Manifold",
    )

    # Sheet B: Tangled multi-strand unknot braids + dense torus braids (T5_4, T8_3)
    unknot_3s_word = [1, -2, 1, 1, 2, -1, 2, -1]              # conjugate of [1,2] on 3 strands (8 crossings)
    unknot_4s_word = [1, -2, 3, -2, 1, 2, 3, 2, -3, 2, -1]   # conjugate of [1,2,3] on 4 strands (11 crossings)
    unknot_cfg = SolverConfig(
        solver="coupled",
        frame_mode="carried",
        lam_n=0.25,
        w_tp=1.5,
        p_tp=3.5,
        w_len=25.0,
        steps=240,
    )
    braid_cfg = SolverConfig(
        solver="coupled",
        frame_mode="carried",
        lam_n=0.25,
        w_tp=1.5,
        p_tp=3.5,
        w_len=25.0,
        steps=160,
    )
    hard_braids: list[tuple[str, np.ndarray, SolverConfig]] = [
        ("unknot_3s", braid_word_to_closed_curve(3, unknot_3s_word, n_out=80), unknot_cfg),
        ("unknot_4s", braid_word_to_closed_curve(4, unknot_4s_word, n_out=96), unknot_cfg),
        ("T5_4", braid_word_to_closed_curve(*cat["T5_4"], n_out=96), braid_cfg),
        ("T8_3", braid_word_to_closed_curve(*cat["T8_3"], n_out=96), braid_cfg),
    ]
    _render_gallery_sheet(
        hard_braids,
        os.path.join(out_dir, "hard_braids_sheet.png"),
        "Hard Braids (Tangled Unknot Braids + Dense Torus Braids) — O(N) Seifert 2D Manifold",
    )


def run_torture_test(out_dir: str) -> None:
    """Honest boundary torture test: Reidemeister-III-locked Gordian/Culprit unknots
    at tight clearance d << ℓ, head-to-head: coupled Seifert 2D manifold vs sobolev_fft.
    """
    os.makedirs(out_dir, exist_ok=True)
    # 100%-proven zero-adjacent-cancel R-III-locked unknots:
    w_goeritz_11 = [1, 1, -2, 3, -2, -1, -2, 3, -2, 1, 2]
    w_r3_15 = [1, 2, 3, 2, -3, -2, -3, 2, 1, 2, 1, -2, -1, -2, 3]
    w_gordian_22 = [1, 2, 3, 2, -3, -2, -3, 2, 3, 4, 3, -4, -3, -4, 3, 1, 2, 1, -2, -1, -2, 4]
    w_r3_27 = [
        1, 2, 3, 2, -3, -2, -3, 2, 1, 2, 1, -2, -1, -2, 3,
        2, 1, 2, -1, -2, -1, 3, 2, 3, -2, -3, -2,
    ]

    seeds: list[tuple[str, np.ndarray]] = [
        ("goeritz_11_tight", braid_word_to_closed_curve(4, w_goeritz_11, n_out=112, dr=0.10, hz=0.055)),
        ("r3_15c_med",       braid_word_to_closed_curve(4, w_r3_15,      n_out=112, dr=0.20, hz=0.12)),
        ("r3_15c_tight",     braid_word_to_closed_curve(4, w_r3_15,      n_out=128, dr=0.10, hz=0.055)),
        ("gordian_22_tight", braid_word_to_closed_curve(5, w_gordian_22, n_out=144, dr=0.09, hz=0.050)),
    ]

    steps_budget = 250
    print(f"=== Torture Test: R-III-Locked Gordian/Culprit Unknots (d << ℓ, {steps_budget} steps) ===")
    gallery_rows: list[tuple[str, np.ndarray, list[tuple[int, np.ndarray, float]], list[tuple[int, np.ndarray, float]]]] = []

    for name, x0 in seeds:
        _, _, _, _, w0, _ = edge_geometry(x0)
        lavg = float(np.mean(w0))
        d0 = fast_min_seg_distance(x0, skip=2)
        wr0 = wr_signed(x0)
        print(f"\n[{name}] N={len(x0)}, lavg={lavg:.4f}, d0={d0:.4f} (d0/lavg={d0/lavg:.2f}), Wr0={wr0:.2f}", flush=True)

        snaps_by_solver: dict[str, list[tuple[int, np.ndarray, float]]] = {}
        for sname in ("coupled", "sobolev"):
            cfg = SolverConfig(
                solver=sname,
                frame_mode="carried",
                lam_n=0.25,
                w_tp=1.5,
                p_tp=3.5,
                w_len=25.0,
                steps=steps_budget,
                arc_length_metric=True,
            )
            t0 = time.perf_counter()
            res = relax_knot(x0, cfg, snapshot_every=max(1, steps_budget // 4))
            ms = 1e3 * (time.perf_counter() - t0)
            x1 = np.asarray(res["x"])
            d1 = fast_min_seg_distance(x1, skip=2)
            dmin_min = min(fast_min_seg_distance(sn[1], skip=2) for sn in res["snapshots"])
            wr1 = wr_signed(x1)
            circ = circularity_ratio(x1)
            plan = planarity_ratio(x1)
            E_init = res["snapshots"][0][2]
            status = "UNTANGLED" if (res["E_T_end"] < 3.0 and circ > 0.85) else ("UNWINDING" if res["E_end"] < 0.35 * E_init else "STALLED/LOCKED")
            print(
                f"  {sname:8s}: E {E_init:8.1f} -> {res['E_end']:7.1f} "
                f"(E_T={res['E_T_end']:6.1f}, E_n={res['E_n_end']:5.1f}), "
                f"d2 {d0:.3f}->{d1:.3f} (min={dmin_min:.3f}), "
                f"Wr {wr0:5.2f}->{wr1:5.2f}, circ={circ:.3f}, plan={plan:.3f}, "
                f"acc={res['accepts']:3d}, {ms:.0f} ms  [{status}]",
                flush=True,
            )
            snaps_by_solver[sname] = res["snapshots"]
        gallery_rows.append((name, x0, snaps_by_solver["coupled"], snaps_by_solver["sobolev"]))

    # Render side-by-side contact sheet: Start | Coupled mid | Coupled end | Sobolev end
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n_rows = len(gallery_rows)
    n_cols = 4
    fig = plt.figure(figsize=(14.5, 3.5 * n_rows), dpi=135)
    cmap = plt.get_cmap("viridis")
    for r, (name, x0, sc, ss) in enumerate(gallery_rows):
        panels = [
            (f"{name} s=0", x0, sc[0][2]),
            (f"coupled s={sc[len(sc)//2][0]}", sc[len(sc)//2][1], sc[len(sc)//2][2]),
            (f"coupled s={sc[-1][0]}", sc[-1][1], sc[-1][2]),
            (f"sobolev_fft s={ss[-1][0]}", ss[-1][1], ss[-1][2]),
        ]
        for c, (ptitle, xi, Ei) in enumerate(panels):
            ax = fig.add_subplot(n_rows, n_cols, r * n_cols + c + 1, projection="3d")
            xc = np.vstack([xi, xi[0:1]])
            segs = len(xi)
            for k in range(segs):
                ax.plot(xc[k : k + 2, 0], xc[k : k + 2, 1], xc[k : k + 2, 2], lw=1.8, color=cmap(k / segs))
            lim = float(np.max(np.abs(xi))) * 1.12
            ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_zlim(-lim, lim)
            ax.set_box_aspect([1, 1, 1])
            ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])
            dmin = fast_min_seg_distance(xi, skip=2)
            ax.set_title(
                f"{ptitle}\nE={Ei:.1f} d={dmin:.3f} circ={circularity_ratio(xi):.2f}",
                fontsize=8.5,
            )
    out_path = os.path.join(out_dir, "culprit_torture_sheet.png")
    fig.suptitle("R-III-Locked Gordian / Culprit Unknots (Tight Clearance d << ℓ): Seifert 2D Manifold vs Sobolev FFT", fontsize=12, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.985])
    fig.savefig(out_path)
    plt.close(fig)
    print(f"\nWrote torture contact sheet: {out_path}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--probes", action="store_true", help="Run Gates 1–5 probes")
    ap.add_argument("--ablate", action="store_true", help="Run Gate 6 ablation matrix")
    ap.add_argument("--sheet", action="store_true", help="Render base contact sheet PNG")
    ap.add_argument("--hard-sheet", action="store_true", help="Render hard knots & braids contact sheets")
    ap.add_argument("--torture", action="store_true", help="Run R-III-locked Gordian/Culprit tight-clearance torture test")
    ap.add_argument("--out", default="build/conformal_seifert_frames", help="Output dir for sheets")
    args = ap.parse_args()

    if not (args.probes or args.ablate or args.sheet or args.hard_sheet or args.torture):
        args.probes = True
    if args.probes:
        run_probes()
    if args.ablate:
        run_ablations()
    if args.sheet:
        write_sheets(args.out)
    if args.hard_sheet:
        write_hard_sheets(args.out)
    if args.torture:
        run_torture_test(args.out)


if __name__ == "__main__":
    main()
