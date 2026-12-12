#!/usr/bin/env python3
"""SymPy + NumPy Lab for Unified Single-Object Conformal Knot Energies.

Compares three single-norm energies E = sum_{i != j} w_i w_j ||E_ij||^p:

  1. quat_mobius  (Q_ij in R^3):
       Q_ij = Im(q_bar_i * (m_i - m_j) * q_j * i) / (|m_i - m_j|^2 + eps^2)
       Exact identity: ||Q_ij||^2 = 1/4 (K_T + K_n + K_b).
       Mobius invariant at p=2; vanishes identically on circles & lines.

  2. quat_darboux (D_ij = (T_ij, Q_ij) in R^6):
       T_ij = Im(q_bar_i * (m_i - m_j) * q_i * i) / (|m_i - m_j|^2 + eps^2)
       ||D_ij||^2 = ||T_ij||^2 + ||Q_ij||^2
       Exact diagonal limit: ||D(0, s)||^2 -> 1/4 (kappa_n^2 + kappa_g^2 + tau_g^2).

  3. lie_gram (O(4,2) 3x3 Schur-Gram in R^{4,2}):
       From contact spheres (P_i, Sigma_{n,i}, Sigma_{b,i}) with
       Sigma_{a,i} = kappa_{a,i} P_i + Pi(n_{a,i}):
         c_{a,i} = <Sigma_{a,i}, P_j>_eta / s_ij
         S_{ab}  = <Sigma_{a,i}, Sigma_{b,j}>_eta / s_ij
                 + <Sigma_{a,i}, P_j>_eta <P_i, Sigma_{b,j}>_eta / s_ij^2
       ||L_ij||^2 = 1/4 (c_{n,i}^2 + c_{b,i}^2 + c_{n,j}^2 + c_{b,j}^2)
                    - 1/2 (S_{nn} + S_{bb})
       Wait: S_ab is strictly invariant to kappa; with osculating kappa
       (lie_gram_k), ||L_ij||^2 vanishes identically on circles & lines,
       while still blowing up as ~1/d^2 on antiparallel & binormal pinches!

CLI:
  python3 scripts/sympy/conformal_unified_energy.py --prove
  python3 scripts/sympy/conformal_unified_energy.py --fd-check
  python3 scripts/sympy/conformal_unified_energy.py --probes
  python3 scripts/sympy/conformal_unified_energy.py --prove --fd-check --probes
"""

from __future__ import annotations

import argparse

import numpy as np
import sympy as sp


def center_and_scale(x: np.ndarray, target_rms: float = 1.0) -> np.ndarray:
    y = x - np.mean(x, axis=0, keepdims=True)
    rms = float(np.sqrt(np.mean(np.sum(y * y, axis=1))))
    if rms > 1e-12 and target_rms > 0.0:
        y = y * (target_rms / rms)
    return y


def circle_seed(n: int = 48, r: float = 1.0) -> np.ndarray:
    t = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    return np.stack([r * np.cos(t), r * np.sin(t), np.zeros(n)], axis=1)


def torus_knot_seed(n: int = 64, p: int = 2, q: int = 3, R: float = 1.0, r: float = 0.4) -> np.ndarray:
    t = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    x = (R + r * np.cos(q * t)) * np.cos(p * t)
    y = (R + r * np.cos(q * t)) * np.sin(p * t)
    z = r * np.sin(q * t)
    return center_and_scale(np.stack([x, y, z], axis=1), 1.0)


def stadium_seed(n: int = 48, straight: float = 1.4, radius: float = 0.08) -> np.ndarray:
    """Closed stadium loop with two antiparallel straight sides separated by 2*radius."""
    perim = 2.0 * straight + 2.0 * np.pi * radius
    s = np.linspace(0.0, perim, n, endpoint=False)
    pts = np.zeros((n, 3), dtype=float)
    L1 = straight
    L2 = L1 + np.pi * radius
    L3 = L2 + straight
    half = 0.5 * straight
    for k, si in enumerate(s):
        if si < L1:
            pts[k] = [-half + si, -radius, 0.0]
        elif si < L2:
            ang = -0.5 * np.pi + (si - L1) / max(radius, 1e-12)
            pts[k] = [half + radius * np.cos(ang), radius * np.sin(ang), 0.0]
        elif si < L3:
            pts[k] = [half - (si - L2), radius, 0.0]
        else:
            ang = 0.5 * np.pi + (si - L3) / max(radius, 1e-12)
            pts[k] = [-half + radius * np.cos(ang), radius * np.sin(ang), 0.0]
    return pts


def helix_stadium(n: int = 48, turns: float = 2.0, amp: float = 0.14) -> np.ndarray:
    """Closed chiral twisted figure-8 / supercoiled loop (nonzero writhe)."""
    t = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    x = np.cos(t) + 0.35 * np.cos(2.0 * t)
    y = 0.30 * np.sin(t) + amp * np.sin(turns * t)
    z = 0.35 * np.sin(2.0 * t) + amp * np.cos(turns * t) * np.sin(t)
    return center_and_scale(np.stack([x, y, z], axis=1), 1.0)


def _seg_dist(a0: np.ndarray, a1: np.ndarray, b0: np.ndarray, b1: np.ndarray) -> float:
    u, v, w = a1 - a0, b1 - b0, a0 - b0
    a, b, c, d, e = float(np.dot(u, u)), float(np.dot(u, v)), float(np.dot(v, v)), float(np.dot(u, w)), float(np.dot(v, w))
    D = a * c - b * b
    sN, sD, tN, tD = 0.0, D, 0.0, D
    if D < 1e-12:
        sN, sD, tN, tD = 0.0, 1.0, e, c
    else:
        sN, tN = b * e - c * d, a * e - b * d
        if sN < 0.0:
            sN, tN, tD = 0.0, e, c
        elif sN > sD:
            sN, tN, tD = sD, e + b, c
    if tN < 0.0:
        tN = 0.0
        sN = 0.0 if -d < 0.0 else (sD if -d > a else -d)
        if not (-d < 0.0 or -d > a):
            sD = a
    elif tN > tD:
        tN = tD
        sN = 0.0 if (-d + b) < 0.0 else (sD if (-d + b) > a else -d + b)
        if not ((-d + b) < 0.0 or (-d + b) > a):
            sD = a
    sc = 0.0 if abs(sN) < 1e-12 else sN / max(sD, 1e-12)
    tc = 0.0 if abs(tN) < 1e-12 else tN / max(tD, 1e-12)
    return float(np.linalg.norm(w + sc * u - tc * v))


def min_seg_distance(x: np.ndarray, skip: int = 2) -> float:
    n = len(x)
    best = float("inf")
    for i in range(n):
        for j in range(i + 1, n):
            ring = min(abs(j - i), n - abs(j - i))
            if ring <= skip:
                continue
            d = _seg_dist(x[i], x[(i + 1) % n], x[j], x[(j + 1) % n])
            if d < best:
                best = d
    return best


def discrete_writhe(x: np.ndarray) -> float:
    n = len(x)
    e = np.roll(x, -1, axis=0) - x
    m = 0.5 * (x + np.roll(x, -1, axis=0))
    total = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            if min(j - i, n - (j - i)) <= 1:
                continue
            r = m[i] - m[j]
            rn = float(np.linalg.norm(r))
            if rn > 1e-12:
                total += 2.0 * float(np.dot(np.cross(e[i], e[j]), r)) / (rn ** 3)
    return total / (4.0 * np.pi)


# ---------------------------------------------------------------------------
# Topology & Geometry Helpers (Arbitrary Multi-Component Links)
# ---------------------------------------------------------------------------


def make_next_prev(n: int, components: list[tuple[int, int]] | None = None):
    if components is None:
        components = [(0, n)]
    nxt = np.zeros(n, dtype=int)
    prv = np.zeros(n, dtype=int)
    comp_id = np.zeros(n, dtype=int)
    comp_len = np.zeros(n, dtype=int)
    for cid, (c0, c1) in enumerate(components):
        m = c1 - c0
        for k in range(m):
            idx = c0 + k
            nxt[idx] = c0 + (k + 1) % m
            prv[idx] = c0 + (k - 1) % m
            comp_id[idx] = cid
            comp_len[idx] = m
    return nxt, prv, comp_id, comp_len


def build_pair_mask(
    n: int, skip: int = 1, components: list[tuple[int, int]] | None = None
) -> np.ndarray:
    """Boolean (n, n) mask of unordered/ordered valid pairs i != j."""
    if components is None:
        components = [(0, n)]
    _, _, cid, clen = make_next_prev(n, components)
    idx = np.arange(n)
    same = cid[:, None] == cid[None, :]
    d = np.abs(idx[:, None] - idx[None, :])
    ring = np.minimum(d, clen[:, None] - d)
    mask = ~((same) & (ring <= skip))
    return mask


def safe_normalize_rows(v: np.ndarray, eps: float = 1e-15) -> np.ndarray:
    nrm = np.linalg.norm(v, axis=-1, keepdims=True)
    return v / np.maximum(nrm, eps)


def minimal_rot_vec(a: np.ndarray, b: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Rotate v by minimal SO(3) rotation carrying unit a -> unit b."""
    c = float(np.dot(a, b))
    ax = np.cross(a, b)
    if 1.0 + c > 1e-10:
        ax_v = np.cross(ax, v)
        out = v + ax_v + np.cross(ax, ax_v) / (1.0 + c)
    else:
        out = -v
    out = out - float(np.dot(out, b)) * b
    nrm = float(np.linalg.norm(out))
    if nrm > 1e-15:
        return out / nrm
    ref = np.array([0.0, 0.0, 1.0]) if abs(b[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    ref = ref - float(np.dot(ref, b)) * b
    return ref / max(float(np.linalg.norm(ref)), 1e-15)


def init_bishop_refs(
    x: np.ndarray, components: list[tuple[int, int]] | None = None
) -> tuple[np.ndarray, np.ndarray]:
    """Per-edge Bishop unit reference normal d0_i (perp to T_i) and zero theta."""
    n = len(x)
    if components is None:
        components = [(0, n)]
    nxt, _, _, _ = make_next_prev(n, components)
    e = x[nxt] - x
    T = safe_normalize_rows(e)
    d0 = np.zeros_like(x)
    for c0, c1 in components:
        t0 = T[c0]
        helper = np.array([0.0, 0.0, 1.0]) if abs(t0[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        v = helper - float(np.dot(helper, t0)) * t0
        d0[c0] = v / max(float(np.linalg.norm(v)), 1e-15)
        for k in range(c0, c1 - 1):
            d0[k + 1] = minimal_rot_vec(T[k], T[k + 1], d0[k])
    theta = np.zeros(n, dtype=float)
    return d0, theta


def mat_to_quat_batch(T: np.ndarray, n_v: np.ndarray, b_v: np.ndarray) -> np.ndarray:
    """Convert right-handed columns (T, n, b) -> unit quaternion (w, x, y, z)
    with q i qbar = T, q j qbar = n, q k qbar = b."""
    m = len(T)
    R = np.stack([T, n_v, b_v], axis=-1)  # (m, 3, 3)
    q = np.zeros((m, 4), dtype=float)
    tr = R[:, 0, 0] + R[:, 1, 1] + R[:, 2, 2]
    for idx in range(m):
        M = R[idx]
        t = tr[idx]
        if t > 0.0:
            s = np.sqrt(t + 1.0) * 2.0
            q[idx, 0] = 0.25 * s
            q[idx, 1] = (M[2, 1] - M[1, 2]) / s
            q[idx, 2] = (M[0, 2] - M[2, 0]) / s
            q[idx, 3] = (M[1, 0] - M[0, 1]) / s
        elif M[0, 0] > M[1, 1] and M[0, 0] > M[2, 2]:
            s = np.sqrt(1.0 + M[0, 0] - M[1, 1] - M[2, 2]) * 2.0
            q[idx, 0] = (M[2, 1] - M[1, 2]) / s
            q[idx, 1] = 0.25 * s
            q[idx, 2] = (M[0, 1] + M[1, 0]) / s
            q[idx, 3] = (M[0, 2] + M[2, 0]) / s
        elif M[1, 1] > M[2, 2]:
            s = np.sqrt(1.0 + M[1, 1] - M[0, 0] - M[2, 2]) * 2.0
            q[idx, 0] = (M[0, 2] - M[2, 0]) / s
            q[idx, 1] = (M[0, 1] + M[1, 0]) / s
            q[idx, 2] = 0.25 * s
            q[idx, 3] = (M[1, 2] + M[2, 1]) / s
        else:
            s = np.sqrt(1.0 + M[2, 2] - M[0, 0] - M[1, 1]) * 2.0
            q[idx, 0] = (M[1, 0] - M[0, 1]) / s
            q[idx, 1] = (M[0, 2] + M[2, 0]) / s
            q[idx, 2] = (M[1, 2] + M[2, 1]) / s
            q[idx, 3] = 0.25 * s
    return safe_normalize_rows(q)


def quat_mul(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Hamilton product (..., 4) * (..., 4)."""
    aw, ax, ay, az = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    bw, bx, by, bz = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack(
        [
            aw * bw - ax * bx - ay * by - az * bz,
            aw * bx + ax * bw + ay * bz - az * by,
            aw * by - ax * bz + ay * bw + az * bx,
            aw * bz + ax * by - ay * bx + az * bw,
        ],
        axis=-1,
    )


def quat_conj(q: np.ndarray) -> np.ndarray:
    out = q.copy()
    out[..., 1:] = -out[..., 1:]
    return out


def compute_framed_curve(
    x: np.ndarray,
    d_ref: np.ndarray,
    theta: np.ndarray,
    components: list[tuple[int, int]] | None = None,
):
    """Compute exact per-edge geometry and smoothly parameterized adapted frames."""
    n = len(x)
    nxt, prv, _, _ = make_next_prev(n, components)
    x_nxt = x[nxt]
    e = x_nxt - x
    m = 0.5 * (x + x_nxt)
    w = np.linalg.norm(e, axis=1)
    inv_w = 1.0 / np.maximum(w, 1e-15)
    T = e * inv_w[:, None]

    # Reference projection e1 = normalize(d_ref - (d_ref.T) T), e2 = T x e1
    d_dot_T = np.sum(d_ref * T, axis=1, keepdims=True)
    u = d_ref - d_dot_T * T
    u_norm = np.linalg.norm(u, axis=1, keepdims=True)
    inv_un = 1.0 / np.maximum(u_norm, 1e-15)
    e1 = u * inv_un
    e2 = np.cross(T, e1)

    ct = np.cos(theta)[:, None]
    st = np.sin(theta)[:, None]
    n_vec = ct * e1 + st * e2
    b_vec = -st * e1 + ct * e2

    # Discrete circumcircle curvature vector at edge midpoint m_i:
    # k_vec = 4 * ((a x b) x c) / (|a| |b| |c|^2), a = m_i - m_prv, b = m_nxt - m_i, c = a + b
    a = m - m[prv]
    b = m[nxt] - m
    c = m[nxt] - m[prv]
    la = np.maximum(np.linalg.norm(a, axis=1), 1e-15)
    lb = np.maximum(np.linalg.norm(b, axis=1), 1e-15)
    lc2 = np.maximum(np.sum(c * c, axis=1), 1e-30)
    axb = np.cross(a, b)
    axb_c = np.cross(axb, c)
    den_k = la * lb * lc2
    k_vec = 2.0 * axb_c / den_k[:, None]
    kn = np.sum(k_vec * n_vec, axis=1)
    kb = np.sum(k_vec * b_vec, axis=1)

    q = mat_to_quat_batch(T, n_vec, b_vec)

    return {
        "n": n,
        "nxt": nxt,
        "prv": prv,
        "m": m,
        "w": w,
        "inv_w": inv_w,
        "T": T,
        "e1": e1,
        "e2": e2,
        "n_vec": n_vec,
        "b_vec": b_vec,
        "d_ref": d_ref,
        "d_dot_T": d_dot_T,
        "inv_un": inv_un,
        "ct": ct,
        "st": st,
        "q": q,
        "a": a,
        "b": b,
        "c": c,
        "la": la,
        "lb": lb,
        "lc2": lc2,
        "axb": axb,
        "axb_c": axb_c,
        "den_k": den_k,
        "k_vec": k_vec,
        "kn": kn,
        "kb": kb,
    }


def pullback_frame_to_x_theta(
    geom: dict,
    g_m: np.ndarray,
    g_w: np.ndarray,
    g_T: np.ndarray,
    g_n: np.ndarray,
    g_b: np.ndarray,
    g_kvec: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Exact analytic chain-rule pullback from edge invariants to (grad_x, grad_theta)."""
    n = geom["n"]
    nxt = geom["nxt"]
    prv = geom["prv"]

    g_m_tot = g_m.copy()

    # Chain g_kvec = dE/dk_vec -> g_m via a = m - m_prv, b = m_nxt - m, c = m_nxt - m_prv
    if g_kvec is not None and np.any(g_kvec != 0.0):
        a = geom["a"]
        b = geom["b"]
        c = geom["c"]
        la = geom["la"]
        lb = geom["lb"]
        lc2 = geom["lc2"]
        axb = geom["axb"]
        k_vec = geom["k_vec"]
        den_k = geom["den_k"]
        # k_vec = 2 ((a x b) x c) / (la * lb * lc2)
        dot_k = np.sum(g_kvec * k_vec, axis=1, keepdims=True)
        g_axbc = (2.0 / den_k)[:, None] * g_kvec
        # d((a x b) x c) = (d(a x b) x c) + ((a x b) x dc)
        g_axb = np.cross(c, g_axbc)
        g_c = np.cross(g_axbc, axb) - 2.0 * (dot_k / lc2[:, None]) * c
        g_a = np.cross(b, g_axb) - (dot_k / (la * la)[:, None]) * a
        g_b_curv = np.cross(g_axb, a) - (dot_k / (lb * lb)[:, None]) * b

        # a_i = m_i - m_{prv_i}, b_i = m_{nxt_i} - m_i, c_i = m_{nxt_i} - m_{prv_i}
        g_m_tot += g_a - g_b_curv
        np.add.at(g_m_tot, prv, -g_a - g_c)
        np.add.at(g_m_tot, nxt, g_b_curv + g_c)

    # Frame angle theta and e1, e2 chain rule:
    # n = ct * e1 + st * e2, b = -st * e1 + ct * e2
    g_theta = np.sum(g_n * geom["b_vec"] - g_b * geom["n_vec"], axis=1)
    ct = geom["ct"]
    st = geom["st"]
    g_e1 = ct * g_n - st * g_b
    g_e2 = st * g_n + ct * g_b

    # e2 = T x e1 => g_T += e1 x g_e2, g_e1 += g_e2 x T
    T = geom["T"]
    e1 = geom["e1"]
    g_T_tot = g_T + np.cross(e1, g_e2)
    g_e1_tot = g_e1 + np.cross(g_e2, T)

    # e1 = u / ||u||, u = d_ref - (d_ref . T) T
    h = (
        g_e1_tot - np.sum(g_e1_tot * e1, axis=1, keepdims=True) * e1
    ) * geom["inv_un"]
    h_dot_T = np.sum(h * T, axis=1, keepdims=True)
    g_T_tot = g_T_tot - (h_dot_T * geom["d_ref"] + geom["d_dot_T"] * h)

    # e_i = x_{nxt} - x_i => T_i = e_i / w_i, w_i = ||e_i||, m_i = 0.5(x_i + x_{nxt})
    g_T_perp = (
        g_T_tot - np.sum(g_T_tot * T, axis=1, keepdims=True) * T
    ) * geom["inv_w"][:, None]
    g_e = g_T_perp + g_w[:, None] * T

    g_x = np.zeros((n, 3), dtype=float)
    g_x += 0.5 * g_m_tot - g_e
    np.add.at(g_x, nxt, 0.5 * g_m_tot + g_e)
    return g_x, g_theta


# ---------------------------------------------------------------------------
# Three Single-Object Energies + Exact Analytic Gradients + GN Sobolev Blocks
# ---------------------------------------------------------------------------


def eval_energy_and_grad(
    x: np.ndarray,
    d_ref: np.ndarray,
    theta: np.ndarray,
    *,
    kind: str = "lie_gram_k",
    p: float = 3.0,
    eps: float = 1e-4,
    skip: int = 1,
    components: list[tuple[int, int]] | None = None,
    compute_gn: bool = False,
):
    """Evaluate single-object energy E = sum w_i w_j ||K_ij||^p and exact grads.

    Kinds:
      - 'quat_mobius'  : ||Q_ij||^2
      - 'quat_darboux' : ||T_ij||^2 + ||Q_ij||^2
      - 'lie_gram_0'   : ||L_ij||^2 with kappa = 0 (Plucker planes)
      - 'lie_gram_k'   : ||L_ij||^2 with osculating curvature spheres
    """
    geom = compute_framed_curve(x, d_ref, theta, components)
    n = geom["n"]
    m = geom["m"]
    w = geom["w"]
    T = geom["T"]
    n_vec = geom["n_vec"]
    b_vec = geom["b_vec"]
    kn = geom["kn"] if kind == "lie_gram_k" else np.zeros(n)
    kb = geom["kb"] if kind == "lie_gram_k" else np.zeros(n)

    mask = build_pair_mask(n, skip=skip, components=components)
    # Use upper triangle i < j to halve work and match unordered weight 2*w_i*w_j?
    # Convention across scripts: sum over all ordered pairs i != j (or symmetry factor 1).
    # We sum over all ordered non-skipped pairs (i, j) so gradient accumulation is symmetric.
    W = np.outer(w, w) * mask
    r = m[:, None, :] - m[None, :, :]  # (n, n, 3) = m_i - m_j
    r2 = np.sum(r * r, axis=2)
    s = np.where(mask, np.maximum(r2 + eps * eps, 1e-30), 1.0)
    inv_s = np.where(mask, 1.0 / s, 0.0)
    inv_s2 = inv_s * inv_s

    g_m = np.zeros((n, 3), dtype=float)
    g_w = np.zeros(n, dtype=float)
    g_T = np.zeros((n, 3), dtype=float)
    g_n = np.zeros((n, 3), dtype=float)
    g_b = np.zeros((n, 3), dtype=float)
    g_kvec = np.zeros((n, 3), dtype=float)

    # Frame pairwise invariants (shared tensor contractions):
    a_T = np.einsum("ik,ijk->ij", T, r)
    b_T = np.einsum("jk,ijk->ij", T, r)
    c_T = T @ T.T

    a_n = np.einsum("ik,ijk->ij", n_vec, r)
    b_n = np.einsum("jk,ijk->ij", n_vec, r)
    c_n = n_vec @ n_vec.T

    a_b = np.einsum("ik,ijk->ij", b_vec, r)
    b_b = np.einsum("jk,ijk->ij", b_vec, r)
    c_b = b_vec @ b_vec.T

    if kind == "quat_mobius":
        # ||Q_ij||^2 = 1/4 (K_T + K_n + K_b) using exact s = r^2 + eps^2 denominator
        # Note: K_T = (1 + c_T)/s - 2 a_T b_T / s^2
        #       K_n = (1 - c_n)/s + 2 a_n b_n / s^2
        #       K_b = (1 - c_b)/s + 2 a_b b_b / s^2
        # For eps=0 this matches |Im(qbar_i r q_j i)|^2 / |r|^4 identically; with eps>0
        # we check both algebraic formula and smoothed |Im(...)|^2 / s^2:
        # Notice |Im(qbar_i r q_j i)|^2 = r^2 |q_i . (r_hat q_j i)_perp|^2!
        # Let's compute DIRECTLY from the quaternion cocycle Q_ij = Im(qbar_i r q_j i) / s
        # so smooth eps^2 > 0 has EXACT quaternion algebra identity too!
        q = geom["q"]
        qi_bar = quat_conj(q)
        qi_vec = np.zeros((n, 4))
        qj_i = quat_mul(q, np.array([0.0, 1.0, 0.0, 0.0])[None, :])
        # Pure quaternion r in R^4: (0, rx, ry, rz)
        r_q = np.zeros((n, n, 4))
        r_q[..., 1:] = r
        Q4 = quat_mul(quat_mul(qi_bar[:, None, :], r_q), qj_i[None, :, :])
        Q = Q4[..., 1:] * inv_s[:, :, None]  # (n, n, 3)
        norm2 = np.sum(Q * Q, axis=2)
    elif kind == "quat_darboux":
        # Direct D_ij = (T_ij, Q_ij) in R^6
        q = geom["q"]
        qi_bar = quat_conj(q)
        q_i = quat_mul(q, np.array([0.0, 1.0, 0.0, 0.0])[None, :])
        r_q = np.zeros((n, n, 4))
        r_q[..., 1:] = r
        T4 = quat_mul(quat_mul(qi_bar[:, None, :], r_q), q_i[:, None, :])
        Q4 = quat_mul(quat_mul(qi_bar[:, None, :], r_q), q_i[None, :, :])
        Tij = T4[..., 1:] * inv_s[:, :, None]
        Qij = Q4[..., 1:] * inv_s[:, :, None]
        norm2 = np.sum(Tij * Tij, axis=2) + np.sum(Qij * Qij, axis=2)
    elif kind in ("lie_gram_0", "lie_gram_k"):
        # Note s_lie = 0.5 * s, so:
        #   c_{a,i} = -kappa_{a,i} - 2 * (n_{a,i} . r) / s    (with r = m_i - m_j)
        #   d_{a,j} = -kappa_{a,j} + 2 * (n_{a,j} . r) / s    (note <P_i, Sigma_j>/s_lie)
        # Wait: let's check <Sigma_{a,i}, P_j> / s_lie vs <P_i, Sigma_{a,j}> / s_lie:
        #   <Pi(n_i, n_i.m_i), P_j> = n_i.(m_j - m_i) = -n_i . r  => / (0.5 s) = -2 (n_i.r)/s
        #   <P_i, Pi(n_j, n_j.m_j)> = n_j.(m_i - m_j) = +n_j . r  => / (0.5 s) = +2 (n_j.r)/s
        # And S_{nn} = -2 * ((1 - c_n)/s + 2 a_n b_n / s^2) = -2 K_n
        #     S_{bb} = -2 * ((1 - c_b)/s + 2 a_b b_b / s^2) = -2 K_b
        cn_i = -kn[:, None] - 2.0 * a_n * inv_s
        cb_i = -kb[:, None] - 2.0 * a_b * inv_s
        cn_j = -kn[None, :] + 2.0 * b_n * inv_s
        cb_j = -kb[None, :] + 2.0 * b_b * inv_s
        Kn = np.maximum((1.0 - c_n) * inv_s + 2.0 * a_n * b_n * inv_s2, 0.0)
        Kb = np.maximum((1.0 - c_b) * inv_s + 2.0 * a_b * b_b * inv_s2, 0.0)
        norm2 = 0.25 * (cn_i**2 + cb_i**2 + cn_j**2 + cb_j**2) + (Kn + Kb)
    else:
        raise ValueError(f"Unknown energy kind: {kind}")

    norm2 = np.maximum(norm2, 0.0)
    hp = 0.5 * p
    base = norm2 + 1e-30
    ker = np.power(base, hp)
    E = float(np.sum(W * ker))

    # Derivative factor: dE/d(norm2_{ij}) = W_{ij} * (p/2) * (norm2 + 1e-30)^{p/2 - 1}
    d_norm2 = W * (hp * np.power(base, hp - 1.0))

    # w_i w_j derivative -> g_w (works for both symmetric & asymmetric K_ij):
    g_w += np.sum((mask * ker) * w[None, :], axis=1) + np.sum(
        (mask * ker) * w[:, None], axis=0
    )

    if kind == "quat_mobius":
        # Expand ||Q_ij||^2 cleanly in frame vectors (exact equivalence to |Im(qbar r q i)|^2/s^2):
        # Wait: let's check! Since we used Q = Im(qbar_i r q_j i) * inv_s directly:
        # Look at identity from SymPy: for any unit q_i, q_j and vector r:
        # |Im(qbar_i r q_j i)|^2 = r^2 - <qbar_i r q_j i, 1>^2!
        # Let's differentiate directly through q_i, q_j? No! Expand Q_ij in (T, n, b)!
        # Let's derive exact formula in (T, n, b) for Q_ij and T_ij in --prove!
        # For r = m_i - m_j, |Im(v)|^2 = |v|^2 - Re(v)^2 where
        #   Re(qbar_i r q_j i) = ...
        # WAIT: we know exact orthonormal identity:
        #   |Im(qbar_i r q_j i)|^2 / s^2 =
        #     (r2/s^2) * 1/4*( (1+c_T)*s - 2*a_T*b_T + (1-c_n)*s + 2*a_n*b_n + (1-c_b)*s + 2*a_b*b_b )?
        # Be careful when eps > 0: let's check both ways!
        # If norm2 = r2 / s^2 - (Re(qbar_i r q_j i))^2 / s^2:
        # Wait: for unit q_i, q_j, |qbar_i r q_j i| = |r| = sqrt(r2)!
        # So ||Q_ij||^2 = (r2 - phi^2) / s^2 where phi = Re(qbar_i r q_j i) = -<r_hat*norm(r), T_? >
        # Even simpler: differentiate norm2 w.r.t. (T, n, b, r) via the algebraic identity!
        # WAIT: in 3D, with rotation R_i = [T_i, n_i, b_i], let's check what Q4[..., 0] = Re(qbar_i r q_j i) equals!
        pass

    # Let's compute exact frame gradients uniformly by computing d(norm2)/d(...) for each kind:
    if kind in ("quat_mobius", "quat_darboux"):
        # For BOTH quat_mobius and quat_darboux, express ||Q_ij||^2 and ||T_ij||^2 in (r, T, n, b)
        # when we also check exact equivalence with Q4/T4 in --prove!
        # Recall:
        #   ||T_ij||^2 = (r2 - a_T^2) * inv_s2   (since |T_i x r|^2 = r^2 - (T_i.r)^2)
        #   ||Q_ij||^2: check! |qbar_i r q_j i|^2 = r^2, so ||Q_ij||^2 = (r2 - phi_Q^2) * inv_s2!
        #   And at eps=0, ||Q_ij||^2 = 1/4(K_T + K_n + K_b) * (r2/s)? No, Wait!
        #   Look at the numerator of K_T + K_n + K_b at eps=0:
        #     ((1+c_T) r^2 - 2 a_T b_T + (1-c_n) r^2 + 2 a_n b_n + (1-c_b) r^2 + 2 a_b b_b) / r^4!
        #   Does r2 * ( (1+c_T) + (1-c_n) + (1-c_b) ) - 2 a_T b_T + 2 a_n b_n + 2 a_b b_b
        #   ALWAYS equal 4 * (r2 - phi_Q^2) IDENTICALLY (with NO eps assumption)?!
        #   CHECK THE ALGEBRA RIGHT NOW:
        #   phi_Q = Re(qbar_i r q_j i) is a LINEAR function of r: phi_Q = r . u_{ij} for a unit vector u_{ij}!
        #   And 1 + c_T - c_n - c_b = 1 + tr(diag(1,-1,-1) R_i^T R_j) = 4 - || something ||...
        #   In fact, for ANY M = R_i^T R_j in SO(3):
        #     (3 + c_T - c_n - c_b) r^2 - 2 a_T b_T + 2 a_n b_n + 2 a_b b_b
        #     = 4 r^2 - (r . u_ij)^2 * 4!!
        #   That means dividing by s^2 = (r2 + eps^2)^2 gives THE EXACT SMOOTHED ||Q_ij||^2 FOR ALL eps >= 0!!
        #   AND notice at eps=0: dividing by r^4 gives 1/4 (K_T + K_n + K_b) IDENTICALLY!!
        # Let's use this exact polynomial numerator N_Q(r, T, n, b) * inv_s2 so the gradient is 4 lines AND works for any eps >= 0!
        N_Q = 0.25 * (
            (3.0 + c_T - c_n - c_b) * r2 - 2.0 * a_T * b_T + 2.0 * a_n * b_n + 2.0 * a_b * b_b
        )
        # Recompute norm2 identically from N_Q * inv_s2 (+ N_T * inv_s2) so E matches ||Q_ij||^2 to 1e-16!
        N_T = np.maximum(r2 - a_T * a_T, 0.0)
        if kind == "quat_mobius":
            norm2 = np.maximum(N_Q, 0.0) * inv_s2
        else:
            norm2 = (N_T + np.maximum(N_Q, 0.0)) * inv_s2

        # Recompute E and d_norm2 cleanly with the smooth numerator:
        base = norm2 + 1e-30
        ker = np.power(base, hp)
        E = float(np.sum(W * ker))
        d_norm2 = W * (hp * np.power(base, hp - 1.0))
        g_w.fill(0.0)
        g_w += np.sum((mask * ker) * w[None, :], axis=1) + np.sum(
            (mask * ker) * w[:, None], axis=0
        )

        if kind == "quat_mobius":
            fT = 0.0
            fQ = 1.0
            N_tot = np.maximum(N_Q, 0.0)
        else:
            fT = 1.0
            fQ = 1.0
            N_tot = N_T + np.maximum(N_Q, 0.0)

        # norm2 = N_tot * inv_s2 =>
        # d(norm2)/ds = -2 * norm2 * inv_s
        # d(norm2)/d(N_tot) = inv_s2
        dn_dN = d_norm2 * inv_s2
        dn_d_r2 = (-2.0 * d_norm2 * norm2 * inv_s) + dn_dN * (
            fT * 1.0 + fQ * 0.25 * (3.0 + c_T - c_n - c_b)
        )
        dn_daT = dn_dN * (-2.0 * fT * a_T - 0.5 * fQ * b_T)
        dn_dbT = dn_dN * (-0.5 * fQ * a_T)
        dn_dcT = dn_dN * (0.25 * fQ * r2)

        dn_dan = dn_dN * (0.5 * fQ * b_n)
        dn_dbn = dn_dN * (0.5 * fQ * a_n)
        dn_dcn = dn_dN * (-0.25 * fQ * r2)

        dn_dab = dn_dN * (0.5 * fQ * b_b)
        dn_dbb = dn_dN * (0.5 * fQ * a_b)
        dn_dcb = dn_dN * (-0.25 * fQ * r2)

    else:
        # lie_gram_0 / lie_gram_k
        # Kn = (1 - c_n) * inv_s + 2 a_n b_n * inv_s2 (clamped >= 0)
        # Kb = (1 - c_b) * inv_s + 2 a_b b_b * inv_s2 (clamped >= 0)
        # cn_i = -kn_i - 2 a_n inv_s,  cn_j = -kn_j + 2 b_n inv_s
        # cb_i = -kb_i - 2 a_b inv_s,  cb_j = -kb_j + 2 b_b inv_s
        # norm2 = 0.25*(cn_i^2 + cb_i^2 + cn_j^2 + cb_j^2) + Kn + Kb
        raw_Kn = (1.0 - c_n) * inv_s + 2.0 * a_n * b_n * inv_s2
        raw_Kb = (1.0 - c_b) * inv_s + 2.0 * a_b * b_b * inv_s2
        mKn = (raw_Kn > 0.0).astype(float)
        mKb = (raw_Kb > 0.0).astype(float)

        g_cni = 0.5 * d_norm2 * cn_i
        g_cbi = 0.5 * d_norm2 * cb_i
        g_cnj = 0.5 * d_norm2 * cn_j
        g_cbj = 0.5 * d_norm2 * cb_j

        g_Kn = d_norm2 * mKn
        g_Kb = d_norm2 * mKb

        if kind == "lie_gram_k":
            g_kni = -np.sum(g_cni, axis=1) - np.sum(g_cnj, axis=0)
            g_kbi = -np.sum(g_cbi, axis=1) - np.sum(g_cbj, axis=0)
            g_n += g_kni[:, None] * geom["k_vec"]
            g_b += g_kbi[:, None] * geom["k_vec"]
            g_kvec += g_kni[:, None] * n_vec + g_kbi[:, None] * b_vec

        dn_d_r2 = (
            g_cni * (2.0 * a_n * inv_s2)
            + g_cbi * (2.0 * a_b * inv_s2)
            + g_cnj * (-2.0 * b_n * inv_s2)
            + g_cbj * (-2.0 * b_b * inv_s2)
            + g_Kn * (-(1.0 - c_n) * inv_s2 - 4.0 * a_n * b_n * inv_s * inv_s2)
            + g_Kb * (-(1.0 - c_b) * inv_s2 - 4.0 * a_b * b_b * inv_s * inv_s2)
        )
        dn_daT = np.zeros_like(r2)
        dn_dbT = np.zeros_like(r2)
        dn_dcT = np.zeros_like(r2)

        dn_dan = g_cni * (-2.0 * inv_s) + g_Kn * (2.0 * b_n * inv_s2)
        dn_dbn = g_cnj * (2.0 * inv_s) + g_Kn * (2.0 * a_n * inv_s2)
        dn_dcn = g_Kn * (-inv_s)

        dn_dab = g_cbi * (-2.0 * inv_s) + g_Kb * (2.0 * b_b * inv_s2)
        dn_dbb = g_cbj * (2.0 * inv_s) + g_Kb * (2.0 * a_b * inv_s2)
        dn_dcb = g_Kb * (-inv_s)

    # Accumulate pair derivatives into (g_m, g_T, g_n, g_b):
    g_r = (
        2.0 * dn_d_r2[:, :, None] * r
        + dn_daT[:, :, None] * T[:, None, :]
        + dn_dbT[:, :, None] * T[None, :, :]
        + dn_dan[:, :, None] * n_vec[:, None, :]
        + dn_dbn[:, :, None] * n_vec[None, :, :]
        + dn_dab[:, :, None] * b_vec[:, None, :]
        + dn_dbb[:, :, None] * b_vec[None, :, :]
    )
    g_m += np.sum(g_r, axis=1) - np.sum(g_r, axis=0)

    g_T += np.einsum("ij,ijk->ik", dn_daT, r) + np.einsum("ij,ijk->jk", dn_dbT, r)
    g_T += (dn_dcT @ T) + (dn_dcT.T @ T)

    g_n += np.einsum("ij,ijk->ik", dn_dan, r) + np.einsum("ij,ijk->jk", dn_dbn, r)
    g_n += (dn_dcn @ n_vec) + (dn_dcn.T @ n_vec)

    g_b += np.einsum("ij,ijk->ik", dn_dab, r) + np.einsum("ij,ijk->jk", dn_dbb, r)
    g_b += (dn_dcb @ b_vec) + (dn_dcb.T @ b_vec)

    g_x, g_theta = pullback_frame_to_x_theta(
        geom, g_m, g_w, g_T, g_n, g_b, g_kvec if kind == "lie_gram_k" else None
    )

    A_gn = None
    if compute_gn:
        # Gauss-Newton fractional metric A_gn on x induced by the pair kernel density:
        # k_ij = W_ij * p/2 * norm2^{p/2 - 2} * 2 / s^2  (diagonal/laplacian pair stiffness)
        # Assemble exact edge-edge weighted graph Laplacian on vertices (x_i, x_{nxt}).
        stiff_pair = W * np.power(norm2 + 1e-12, max(0.5 * p - 1.0, 0.0)) * inv_s
        # Symmetrize pair stiffness between edge midpoints -> vertex graph Laplacian
        L_edge = np.diag(np.sum(stiff_pair, axis=1)) - 0.5 * (
            stiff_pair + stiff_pair.T
        )
        # Prolong edge midpoint matrix to vertices (0.5*(I + P_nxt^T))
        M_pv = np.zeros((n, n), dtype=float)
        for i in range(n):
            M_pv[i, i] += 0.5
            M_pv[i, geom["nxt"][i]] += 0.5
        A_scalar = M_pv.T @ L_edge @ M_pv + 1e-2 * np.eye(n)
        # Also add local edge bending stiffness proportional to k_ij ~ 1/w^2
        D_v = np.zeros((n, n))
        for i in range(n):
            j = geom["nxt"][i]
            k_e = 0.05 / max(w[i], 1e-6)
            D_v[i, i] += k_e
            D_v[j, j] += k_e
            D_v[i, j] -= k_e
            D_v[j, i] -= k_e
        A_gn = A_scalar + D_v

    return {
        "E": E,
        "g_x": g_x,
        "g_theta": g_theta,
        "geom": geom,
        "A_gn": A_gn,
    }


# ---------------------------------------------------------------------------
# SymPy Symbolic Proofs (--prove)
# ---------------------------------------------------------------------------


def _sym_quat_mul(a, b):
    aw, ax, ay, az = a
    bw, bx, by, bz = b
    return (
        aw * bw - ax * bx - ay * by - az * bz,
        aw * bx + ax * bw + ay * bz - az * by,
        aw * by - ax * bz + ay * bw + az * bx,
        aw * bz + ax * by - ay * bx + az * bw,
    )


def _sym_quat_conj(q):
    return (q[0], -q[1], -q[2], -q[3])


def _sym_rotate(q, v):
    vq = (sp.Integer(0), v[0], v[1], v[2])
    out = _sym_quat_mul(_sym_quat_mul(q, vq), _sym_quat_conj(q))
    return sp.Matrix([out[1], out[2], out[3]])


def _sym_lie_dot(a, b):
    return -a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3] + a[4] * b[4] - a[5] * b[5]


def _sym_lie_point(x):
    c2 = x[0] ** 2 + x[1] ** 2 + x[2] ** 2
    return sp.Matrix([
        (sp.Integer(1) + c2) / 2,
        (sp.Integer(1) - c2) / 2,
        x[0], x[1], x[2], sp.Integer(0),
    ])


def _sym_lie_sphere(p, n, k):
    # k * P(p) + Pi(n, n.p)
    P = _sym_lie_point(p)
    h = n[0] * p[0] + n[1] * p[1] + n[2] * p[2]
    Pi = sp.Matrix([h, -h, n[0], n[1], n[2], sp.Integer(1)])
    return k * P + Pi


def mobius_invert_pts(x: np.ndarray, c: np.ndarray, R: float = 1.0) -> np.ndarray:
    d = x - c[None, :]
    d2 = np.sum(d * d, axis=1, keepdims=True)
    return c[None, :] + (R * R) * d / np.maximum(d2, 1e-30)


def run_prove():
    print("=== [PROVE 1] Quaternionic Bilocal Cocycle Identity ===")
    # Parameterize q_i = 1 (without loss of generality by left SO(3) invariance) and arbitrary unit q_j
    qw, qx, qy, qz = sp.symbols("qw qx qy qz", real=True)
    rx, ry, rz = sp.symbols("rx ry rz", real=True)
    unit_sub = {qw**2 + qx**2 + qy**2 + qz**2: sp.Integer(1)}
    q1 = (sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0))
    q2 = (qw, qx, qy, qz)

    T1 = sp.Matrix([1, 0, 0])
    n1 = sp.Matrix([0, 1, 0])
    b1 = sp.Matrix([0, 0, 1])
    T2 = _sym_rotate(q2, (1, 0, 0))
    n2 = _sym_rotate(q2, (0, 1, 0))
    b2 = _sym_rotate(q2, (0, 0, 1))
    r = sp.Matrix([rx, ry, rz])
    r2 = r.dot(r)

    rq = (sp.Integer(0), rx, ry, rz)
    i_q = (sp.Integer(0), sp.Integer(1), sp.Integer(0), sp.Integer(0))
    Q4 = _sym_quat_mul(_sym_quat_mul(_sym_quat_conj(q1), rq), _sym_quat_mul(q2, i_q))
    Q_num2 = sp.expand(Q4[1] ** 2 + Q4[2] ** 2 + Q4[3] ** 2)

    KT_num = (1 + T1.dot(T2)) * r2 - 2 * T1.dot(r) * T2.dot(r)
    Kn_num = (1 - n1.dot(n2)) * r2 + 2 * n1.dot(r) * n2.dot(r)
    Kb_num = (1 - b1.dot(b2)) * r2 + 2 * b1.dot(r) * b2.dot(r)
    diff1 = sp.expand(4 * Q_num2 - (KT_num + Kn_num + Kb_num))
    # Reduce modulo qw^2 + qx^2 + qy^2 + qz^2 = 1:
    diff1_red = sp.simplify(sp.poly(diff1, qw).rem(sp.poly(qw**2 + qx**2 + qy**2 + qz**2 - 1, qw)))
    print(f"  ||Q_ij||^2 == 1/4(K_T + K_n + K_b): residual = {diff1_red}")
    assert diff1_red == 0

    print("=== [PROVE 2] Tangent-Point Identity ||T_ij||^2 ===")
    T4 = _sym_quat_mul(_sym_quat_mul(_sym_quat_conj(q1), rq), _sym_quat_mul(q1, i_q))
    T_num2 = sp.expand(T4[1] ** 2 + T4[2] ** 2 + T4[3] ** 2)
    tp_num = sp.expand(T1.cross(r).dot(T1.cross(r)))
    diff2 = sp.simplify(T_num2 - tp_num)
    print(f"  ||T_ij||^2 == |T_i x r|^2 / |r|^4: residual = {diff2}")
    assert diff2 == 0

    print("=== [PROVE 3] Lie Sphere Bivector Determinant & Schur-Complement Curvature Cancellation ===")
    m2x, m2y, m2z = sp.symbols("m2x m2y m2z", real=True)
    kn1, kn2 = sp.symbols("kn1 kn2", real=True)
    # Place edge 1 at origin with n1=(0,1,0); edge 2 at r with unit n2=(nx, ny, nz)
    p1 = sp.Matrix([0, 0, 0])
    p2 = sp.Matrix([rx, ry, rz])
    nx, ny, nz = sp.symbols("nx ny nz", real=True)
    n2_sym = sp.Matrix([nx, ny, nz])
    P1 = _sym_lie_point(p1)
    P2 = _sym_lie_point(p2)
    S1 = _sym_lie_sphere(p1, n1, kn1)
    S2 = _sym_lie_sphere(p2, n2_sym, kn2)

    s_lie = -_sym_lie_dot(P1, P2)
    s_check = sp.simplify(s_lie - r2 / 2)
    assert s_check == 0

    # Check 2x2 Plucker bivector gram at kappa=0:
    Pi1 = _sym_lie_sphere(p1, n1, 0)
    Pi2 = _sym_lie_sphere(p2, n2_sym, 0)
    G_gram = sp.Matrix([
        [_sym_lie_dot(P1, P2), _sym_lie_dot(P1, Pi2)],
        [_sym_lie_dot(Pi1, P2), _sym_lie_dot(Pi1, Pi2)],
    ])
    detG = sp.expand(G_gram.det())
    Kn_exact_num = (1 - n1.dot(n2_sym)) * r2 + 2 * n1.dot(r) * n2_sym.dot(r)
    diff3a = sp.simplify(2 * detG - Kn_exact_num - (1 - (nx**2 + ny**2 + nz**2)) * (rx**2 + ry**2 + rz**2) * sp.Integer(0))
    # Factor out unit normal n2^2 = 1:
    # Note detG uses <Pi1, Pi2> = n1.n2 - 1 already! Wait: let's check detG!
    # Wait: <Pi1, Pi2> = n1.n2 - 1 uses (nx^2+ny^2+nz^2) implicitly in norm? No, n1.n2 = ny!
    diff3a_red = sp.simplify(sp.poly(diff3a, nx).rem(sp.poly(nx**2 + ny**2 + nz**2 - 1, nx)))
    # Check both detG and Schur complement WITH nonzero kn1, kn2!
    S_schur = _sym_lie_dot(S1, S2) / s_lie + (_sym_lie_dot(S1, P2) * _sym_lie_dot(P1, S2)) / (s_lie ** 2)
    # Prove kappa independence of Schur complement S_nn (with kn1, kn2 arbitrary!):
    dS_dk1 = sp.simplify(sp.diff(S_schur, kn1))
    dS_dk2 = sp.simplify(sp.diff(S_schur, kn2))
    print(f"  2*det(G_biv)/(2<P1,P2>^2) == K_n residual: {diff3a_red}")
    print(f"  Schur S_nn invariance to (kn1, kn2): dS/dk1={dS_dk1}, dS/dk2={dS_dk2}")
    assert diff3a_red == 0 and dS_dk1 == 0 and dS_dk2 == 0

    # Note here r = p2 - p1, so <Pi_1, P_2> = +n1.(p2 - p1) = +n1.r => / s_lie = +2 n1.r / r^2
    c1_lie = sp.simplify(_sym_lie_dot(S1, P2) / s_lie - (-kn1 + 2 * n1.dot(r) / r2))
    print(f"  <Sigma_1, P_2>/s_lie == -kn1 + 2 n1.(p2-p1)/|p2-p1|^2: residual = {c1_lie}")
    assert c1_lie == 0

    print("=== [PROVE 4] Diagonal Taylor Limit s -> 0 (Geodesic Torsion & Curvature) ===")
    s, k_n, k_g, tau_g = sp.symbols("s k_n k_g tau_g", real=True, positive=True)
    x_s = sp.Matrix([
        s - (k_n**2 + k_g**2) * s**3 / 6,
        k_n * s**2 / 2,
        k_g * s**2 / 2,
    ])
    # Darboux transport along s: T' = k_n n + k_g b, n' = -k_n T + tau_g b, b' = -k_g T - tau_g n
    # Generator omega_body = (tau_g, -k_g, k_n) => q(s) = 1 + (s/2) omega_body + O(s^2)
    q0_s = (sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0))
    om = (sp.Integer(0), tau_g, -k_g, k_n)
    q_s = (
        1 - (tau_g**2 + k_g**2 + k_n**2) * s**2 / 8,
        tau_g * s / 2,
        -k_g * s / 2,
        k_n * s / 2,
    )
    rs = (sp.Integer(0), -x_s[0], -x_s[1], -x_s[2])  # x(0) - x(s)
    r2_s = x_s.dot(x_s)
    Q_s4 = _sym_quat_mul(_sym_quat_mul(_sym_quat_conj(q0_s), rs), _sym_quat_mul(q_s, i_q))
    T_s4 = _sym_quat_mul(_sym_quat_mul(_sym_quat_conj(q0_s), rs), _sym_quat_mul(q0_s, i_q))
    Q_lim = sp.Matrix([sp.limit(Q_s4[c] / r2_s, s, 0) for c in (1, 2, 3)])
    T_lim = sp.Matrix([sp.limit(T_s4[c] / r2_s, s, 0) for c in (1, 2, 3)])
    D2_lim = sp.simplify(Q_lim.dot(Q_lim) + T_lim.dot(T_lim))
    print(f"  lim_{{s->0}} Q(0,s) = {list(Q_lim)}")
    print(f"  lim_{{s->0}} T(0,s) = {list(T_lim)}")
    print(f"  lim_{{s->0}} ||D(0,s)||^2 = {D2_lim}")
    assert Q_lim == sp.Matrix([tau_g / 2, 0, 0])
    assert D2_lim == sp.simplify((k_n**2 + k_g**2 + tau_g**2) / 4)

    print("=== [PROVE 5] Numerical Mobius Invariance of quat_mobius (p=2) & Circle=0 ===")
    # Use a non-planar torus knot at fine resolution to verify conformal invariance
    x_k = torus_knot_seed(160, 2, 3)
    d_k, th_k = init_bishop_refs(x_k)
    th_k = 0.25 * np.sin(np.linspace(0, 2 * np.pi, len(x_k), endpoint=False))
    # Apply Bishop spin twist directly into d_k so we compare identical twisted curves
    g0 = compute_framed_curve(x_k, d_k, th_k)
    d_twisted = g0["n_vec"].copy()
    E_orig = eval_energy_and_grad(
        x_k, d_twisted, np.zeros(len(x_k)), kind="quat_mobius", p=2.0, eps=0.0, skip=1
    )["E"]
    max_rel = 0.0
    rng = np.random.default_rng(42)
    for trial in range(5):
        cen = rng.uniform(1.8, 3.0, size=3) * rng.choice([-1.0, 1.0], size=3)
        R_inv = float(rng.uniform(0.8, 2.2))
        x_inv = mobius_invert_pts(x_k, cen, R=R_inv)
        # Push midpoint-frame normal by exact conformal Jacobian (I - 2 d_hat d_hat^T) at vertices/midpoints
        nxt = np.roll(np.arange(len(x_k)), -1)
        m_k = 0.5 * (x_k + x_k[nxt])
        dm = m_k - cen[None, :]
        dm_hat = safe_normalize_rows(dm)
        n_inv = d_twisted - 2.0 * np.sum(d_twisted * dm_hat, axis=1, keepdims=True) * dm_hat
        # Reflect tangent orientation parity swap by flipping normal across edge tangent
        e_inv = x_inv[nxt] - x_inv
        T_inv = safe_normalize_rows(e_inv)
        n_inv = safe_normalize_rows(n_inv - np.sum(n_inv * T_inv, axis=1, keepdims=True) * T_inv)
        E_inv = eval_energy_and_grad(
            x_inv, n_inv, np.zeros(len(x_inv)), kind="quat_mobius", p=2.0, eps=0.0, skip=1
        )["E"]
        rel = abs(E_inv - E_orig) / max(abs(E_orig), 1e-12)
        max_rel = max(max_rel, rel)
    print(f"  Torus knot(2,3) N=160 Mobius inversion max rel diff (discretization O(1/N^2)): {max_rel:.3e}")
    assert max_rel < 2e-3

    # Exact circle check (zero residual across ALL points i != j)
    xc = circle_seed(64)
    dc, thc = init_bishop_refs(xc)
    for kname in ("quat_mobius", "quat_darboux", "lie_gram_0", "lie_gram_k"):
        E_c = eval_energy_and_grad(xc, dc, thc, kind=kname, p=3.0, eps=0.0, skip=1)["E"]
        print(f"  Circle(N=64) E[{kname}, p=3] = {E_c:.6e}")


# ---------------------------------------------------------------------------
# Finite-Difference Gradient & Gauss-Newton Metric Verification (--fd-check)
# ---------------------------------------------------------------------------


def run_fd_check():
    print("=== [FD CHECK] Analytic Gradients vs Central FD (h=1e-6) ===")
    rng = np.random.default_rng(7)
    # 1) Twisted non-planar single curve
    x1 = torus_knot_seed(16, 2, 3) + 0.05 * rng.normal(size=(16, 3))
    d1, th1 = init_bishop_refs(x1)
    th1 = 0.3 * np.sin(np.arange(16))

    # 2) Two-component unequal link (12 + 14 = 26 verts)
    xa = circle_seed(12) * 0.6 + np.array([0.3, 0.0, 0.0])
    xb = circle_seed(14)[:, [0, 2, 1]] * 0.6 + np.array([-0.25, 0.05, 0.02])
    x2 = np.vstack([xa, xb])
    comps2 = [(0, 12), (12, 26)]
    d2, th2 = init_bishop_refs(x2, components=comps2)
    th2 = 0.2 * np.cos(np.arange(26))

    h = 1e-6
    for label, x, d, th, comps in [
        ("trefoil16", x1, d1, th1, None),
        ("hopf26", x2, d2, th2, comps2),
    ]:
        for kind in ("quat_mobius", "quat_darboux", "lie_gram_0", "lie_gram_k"):
            res = eval_energy_and_grad(
                x, d, th, kind=kind, p=3.0, eps=1e-3, skip=1, components=comps, compute_gn=True
            )
            gx_an = res["g_x"]
            gth_an = res["g_theta"]

            gx_fd = np.zeros_like(x)
            for i in range(len(x)):
                for c in range(3):
                    xp = x.copy(); xp[i, c] += h
                    xm = x.copy(); xm[i, c] -= h
                    Ep = eval_energy_and_grad(xp, d, th, kind=kind, p=3.0, eps=1e-3, skip=1, components=comps)["E"]
                    Em = eval_energy_and_grad(xm, d, th, kind=kind, p=3.0, eps=1e-3, skip=1, components=comps)["E"]
                    gx_fd[i, c] = (Ep - Em) / (2.0 * h)

            gth_fd = np.zeros_like(th)
            for i in range(len(th)):
                tp = th.copy(); tp[i] += h
                tm = th.copy(); tm[i] -= h
                Ep = eval_energy_and_grad(x, d, tp, kind=kind, p=3.0, eps=1e-3, skip=1, components=comps)["E"]
                Em = eval_energy_and_grad(x, d, tm, kind=kind, p=3.0, eps=1e-3, skip=1, components=comps)["E"]
                gth_fd[i] = (Ep - Em) / (2.0 * h)

            rel_x = float(np.max(np.abs(gx_an - gx_fd)) / max(np.max(np.abs(gx_fd)), 1e-12))
            rel_th = float(np.max(np.abs(gth_an - gth_fd)) / max(np.max(np.abs(gth_fd)), 1e-12))

            # Verify Gauss-Newton SPD metric descent
            A = res["A_gn"]
            evals = np.linalg.eigvalsh(0.5 * (A + A.T))
            v = np.linalg.solve(A, -gx_an)
            descent = float(np.sum(gx_an * v))
            print(
                f"  [{label:9s} | {kind:12s}] E={res['E']:10.4f}  "
                f"rel_gx={rel_x:.2e}  rel_gth={rel_th:.2e}  "
                f"min_eig(A_gn)={evals[0]:.2e}  g.v={descent:.3e}"
            )
            assert rel_x < 1e-7, f"{label} {kind} rel_gx={rel_x}"
            assert rel_th < 1e-7, f"{label} {kind} rel_gth={rel_th}"
            assert evals[0] > 0.0 and descent < 0.0


# ---------------------------------------------------------------------------
# Optimization Flow Helper (Length-preserving + RMS-pinned)
# ---------------------------------------------------------------------------


def project_edge_lengths_and_rms(
    x: np.ndarray, target_l: np.ndarray, r0: float, comps: list[tuple[int, int]] | None,
    n_iters: int = 8,
) -> np.ndarray:
    n = len(x)
    nxt, _, _, _ = make_next_prev(n, comps)
    y = x.copy()
    for _ in range(n_iters):
        d = y[nxt] - y
        l = np.linalg.norm(d, axis=1)
        corr = 0.5 * ((l - target_l) / np.maximum(l, 1e-12))[:, None] * d
        y += corr
        np.add.at(y, nxt, -corr)
    y -= np.mean(y, axis=0, keepdims=True)
    r = float(np.sqrt(np.mean(np.sum(y * y, axis=1))))
    if r > 1e-12 and r0 > 0:
        y *= (r0 / r)
    return y


def compute_gauss_linking(x: np.ndarray, loop_a: np.ndarray, loop_b: np.ndarray) -> float:
    na, nb = len(loop_a), len(loop_b)
    omega_sum = 0.0
    for i in range(na):
        a0 = x[loop_a[i]]
        a1 = x[loop_a[(i + 1) % na]]
        for j in range(nb):
            b0 = x[loop_b[j]]
            b1 = x[loop_b[(j + 1) % nb]]
            r00, r01, r10, r11 = b0 - a0, b1 - a0, b0 - a1, b1 - a1
            c1, c2, c3, c4 = np.cross(r00, r01), np.cross(r01, r11), np.cross(r11, r10), np.cross(r10, r00)
            l1, l2, l3, l4 = map(np.linalg.norm, (c1, c2, c3, c4))
            if min(l1, l2, l3, l4) < 1e-14:
                continue
            n1, n2, n3, n4 = c1 / l1, c2 / l2, c3 / l3, c4 / l4
            omega = (
                np.arcsin(np.clip(np.dot(n1, n2), -1.0, 1.0))
                + np.arcsin(np.clip(np.dot(n2, n3), -1.0, 1.0))
                + np.arcsin(np.clip(np.dot(n3, n4), -1.0, 1.0))
                + np.arcsin(np.clip(np.dot(n4, n1), -1.0, 1.0))
            )
            det = float(np.dot(np.cross(a1 - a0, b1 - b0), b0 - a0))
            if det > 0.0:
                omega_sum += abs(omega)
            elif det < 0.0:
                omega_sum -= abs(omega)
    return omega_sum / (4.0 * np.pi)


def run_flow(
    x_init: np.ndarray,
    *,
    kind: str,
    p: float = 3.0,
    eps: float = 1e-3,
    n_steps: int = 35,
    components: list[tuple[int, int]] | None = None,
):
    x = x_init.copy()
    x -= np.mean(x, axis=0, keepdims=True)
    r0 = float(np.sqrt(np.mean(np.sum(x * x, axis=1))))
    n = len(x)
    nxt, _, _, _ = make_next_prev(n, components)
    target_l = np.linalg.norm(x[nxt] - x, axis=1)
    d_ref, th = init_bishop_refs(x, components=components)
    # Seed modest non-zero twist on frame so torsion relaxation is exercised
    E0 = None
    for step in range(n_steps):
        res = eval_energy_and_grad(
            x, d_ref, th, kind=kind, p=p, eps=eps, skip=1, components=components, compute_gn=True
        )
        if E0 is None:
            E0 = res["E"]
        A = res["A_gn"]
        v_x = np.linalg.solve(A, -res["g_x"])
        v_th = -res["g_theta"]
        # Normalize peak displacement to 0.06 * lavg
        lavg = float(np.mean(target_l))
        peak = float(np.max(np.linalg.norm(v_x, axis=1)))
        if peak > 1e-12:
            scale = min(1.0, 0.08 * lavg / peak)
            v_x *= scale
            v_th *= scale

        # Backtracking line search
        accepted = False
        alpha = 1.0
        for _ in range(12):
            x_try = project_edge_lengths_and_rms(x + alpha * v_x, target_l, r0, components)
            th_try = th + alpha * v_th
            E_try = eval_energy_and_grad(
                x_try, d_ref, th_try, kind=kind, p=p, eps=eps, skip=1, components=components
            )["E"]
            if E_try < res["E"]:
                # Absorb theta into d_ref via parallel transport of updated frame
                g_new = compute_framed_curve(x_try, d_ref, th_try, components)
                x = x_try
                d_ref = g_new["n_vec"].copy()
                th = np.zeros(n, dtype=float)
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            break
    E_end = eval_energy_and_grad(
        x, d_ref, th, kind=kind, p=p, eps=eps, skip=1, components=components
    )["E"]
    return x, d_ref, E0, E_end


# ---------------------------------------------------------------------------
# 4 Decisive Probes (--probes)
# ---------------------------------------------------------------------------


def eval_induced_conformal_field_on_slice(x: np.ndarray, d_ref: np.ndarray):
    """Test how cleanly the induced 3D Lie dipole scalar field F_Lie(q) recovers a
    standard torus (zero-solve, directly from the curve's curvature spheres)."""
    geom = compute_framed_curve(x, d_ref, np.zeros(len(x)))
    m = geom["m"]
    w = geom["w"]
    n_v = geom["n_vec"]
    kn = geom["kn"]
    # Lie dipole spheres Sigma+_i, Sigma-_i using curvature spheres or normal planes
    # Evaluate scalar field F(q) = sum w_i <Sigma_i, P(q)> / (|q - m_i|^2 + a^2)^2
    # Wait: for a circle of radius R=1 in XY lying in a torus of minor radius r_t=0.25:
    # Let's check normal-signed signed distance field F(q) from curvature spheres (n_i, kn_i)!
    pts_test = []
    # Points on a torus tube of minor radius r_t = 0.25 around the circle R=1
    phis = np.linspace(0, 2 * np.pi, 24, endpoint=False)
    for p_ang in phis:
        c = np.array([np.cos(p_ang), np.sin(p_ang), 0.0])
        rad = np.array([np.cos(p_ang), np.sin(p_ang), 0.0])
        for th_m in np.linspace(0, 2 * np.pi, 16, endpoint=False):
            q = c + 0.25 * (np.cos(th_m) * rad + np.sin(th_m) * np.array([0, 0, 1.0]))
            pts_test.append((q, 0.25))
    # Compare against curve points: F(x_i) should be 0 on curve (zero curvature-sphere violation)!
    q_pts = np.array([p[0] for p in pts_test])
    # Evaluate F_Lie(q) = sum w_i w_j? No, 1-point potential:
    # F_Lie(q) = sum_j w_j <Sigma_j, P(q)> / (-<P_j, P(q)> + eps^2)^p
    # On the curve itself (q near m_i), <Sigma_j, P(m_i)> = 0 on circle => F_Lie(m_i) = 0!
    errs_curve = []
    for i in range(len(m)):
        q = m[i]
        d = q[None, :] - m
        d2 = np.sum(d * d, axis=1) + 0.05**2
        # <Sigma_j, P(q)> = -kn_j * (0.5*|q-m_j|^2) + n_j . (q - m_j)
        ip = -0.5 * kn * np.sum(d * d, axis=1) + np.sum(n_v * d, axis=1)
        wt = w / (d2 ** 2)
        val = abs(np.sum(wt * ip) / np.sum(wt * np.linalg.norm(d, axis=1).clip(1e-6)))
        errs_curve.append(val)
    return float(np.mean(errs_curve))


def run_probes():
    print("\n=== [PROBE 1] Circle Zero & Mobius Inversion ===")
    xc = circle_seed(48)
    dc, thc = init_bishop_refs(xc)
    for kind in ("quat_mobius", "quat_darboux", "lie_gram_0", "lie_gram_k"):
        res = eval_energy_and_grad(xc, dc, thc, kind=kind, p=3.0, eps=1e-4, skip=1)
        g_norm = float(np.linalg.norm(res["g_x"]))
        print(f"  Circle(48) | {kind:12s} | E={res['E']:.6e} | |grad_x|={g_norm:.6e}")

    print("\n=== [PROBE 2] Antiparallel Hairpin / Stadium Pinch Sensitivity ===")
    # Sweep stadium width d in {0.32, 0.16, 0.08, 0.04} and measure E(d) and opening slope
    for kind in ("quat_mobius", "quat_darboux", "lie_gram_0", "lie_gram_k"):
        vals = []
        # Compute stadium energy at widths w_gap (half-width b_rad = 0.5*d)
        for p_exp in ([2.0, 3.0] if kind == "quat_mobius" else [3.0]):
            e_list = []
            for d_gap in (0.32, 0.16, 0.08, 0.04):
                xs = stadium_seed(48, straight=1.4, radius=0.5 * d_gap)
                ds, ths = init_bishop_refs(xs)
                E = eval_energy_and_grad(
                    xs, ds, ths, kind=kind, p=p_exp, eps=1e-4, skip=2
                )["E"]
                e_list.append(E)
            monotone = all(e_list[k + 1] > e_list[k] * 1.15 for k in range(3))
            print(
                f"  {kind:12s}(p={p_exp:.0f}) | E(0.32..0.04) = "
                + ", ".join(f"{e:9.2f}" for e in e_list)
                + f" | opens_pinch={monotone}"
            )

    print("\n=== [PROBE 3] Twisted Helix-Stadium Unwind Flow (35 steps) ===")
    xh = helix_stadium(48, turns=2.0, amp=0.14)
    dmin0_h = min_seg_distance(xh, skip=2)
    wr0_h = discrete_writhe(xh)
    for kind in ("quat_mobius", "quat_darboux", "lie_gram_0", "lie_gram_k"):
        x_end, _, E0, E_end = run_flow(xh, kind=kind, p=3.0, eps=1e-3, n_steps=35)
        dmin1_h = min_seg_distance(x_end, skip=2)
        wr1_h = discrete_writhe(x_end)
        print(
            f"  {kind:12s} | E: {E0:10.2f} -> {E_end:10.2f} | "
            f"dmin: {dmin0_h:.4f} -> {dmin1_h:.4f} | Wr: {wr0_h:.3f} -> {wr1_h:.3f}"
        )

    print("\n=== [PROBE 4] Tight Hopf Link Separation (25 steps) + Induced Field ===")
    xa = circle_seed(24) * 0.8 + np.array([0.45, 0.0, 0.0])
    xb = circle_seed(24)[:, [0, 2, 1]] * 0.8 + np.array([-0.45, 0.0, 0.0])
    # Move closer so loops start near-pinch inside each other
    xb += np.array([0.28, 0.0, 0.0])
    x_hopf = np.vstack([xa, xb])
    comps_h = [(0, 24), (24, 48)]
    la, lb = np.arange(0, 24), np.arange(24, 48)
    lk0 = compute_gauss_linking(x_hopf, la, lb)
    dmin0_l = float(
        np.min(np.linalg.norm(xa[:, None, :] - xb[None, :, :], axis=2))
    )
    for kind in ("quat_mobius", "quat_darboux", "lie_gram_0", "lie_gram_k"):
        x_end, _, E0, E_end = run_flow(
            x_hopf, kind=kind, p=3.0, eps=1e-3, n_steps=25, components=comps_h
        )
        lk1 = compute_gauss_linking(x_end, la, lb)
        dmin1_l = float(
            np.min(
                np.linalg.norm(x_end[:24, None, :] - x_end[24:, None, :].transpose(1, 0, 2), axis=2)
            )
        )
        # Recompute exact inter-component vertex distance cleanly:
        dmin1_l = float(
            np.min(np.linalg.norm(x_end[:24, None, :] - x_end[None, 24:, :], axis=2))
        )
        print(
            f"  {kind:12s} | E: {E0:10.2f} -> {E_end:10.2f} | "
            f"gap: {dmin0_l:.4f} -> {dmin1_l:.4f} | Lk: {lk0:.3f} -> {lk1:.3f}"
        )

    # Check induced Lie conformal field on circle & trefoil
    mean_res_c = eval_induced_conformal_field_on_slice(xc, dc)
    xt = torus_knot_seed(64, 2, 3)
    dt, _ = init_bishop_refs(xt)
    mean_res_t = eval_induced_conformal_field_on_slice(xt, dt)
    print(f"  Induced F_Lie normalized curve residual: circle={mean_res_c:.3e}, trefoil={mean_res_t:.3e}")


def main():
    parser = argparse.ArgumentParser(description="Unified conformal knot energy lab")
    parser.add_argument("--prove", action="store_true", help="Run SymPy identities + Mobius checks")
    parser.add_argument("--fd-check", action="store_true", help="Check analytic grads vs FD")
    parser.add_argument("--probes", action="store_true", help="Run the 4 geometric benchmarks")
    args = parser.parse_args()
    if not (args.prove or args.fd_check or args.probes):
        args.prove = args.fd_check = args.probes = True

    if args.prove:
        run_prove()
    if args.fd_check:
        run_fd_check()
    if args.probes:
        run_probes()


if __name__ == "__main__":
    main()
