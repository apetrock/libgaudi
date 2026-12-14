#!/usr/bin/env python3
"""SymPy + NumPy Lab for Scale-Invariant & Elastic Conformal Knot Energies.

Derives, proves, and benchmarks three length-free knot-energy regimes against a
fixed-total-length baseline:

  baseline_total_L    : fixed sum(l_e) = L_0 + conformal custom (p=3)
  optA_scale_inv_p3   : E_hat = L^{p-2} * E_conf (p=3, free L, automatic -k tension)
  optB1_elastic_p3    : B_comp + beta * L^{p-2} * E_conf_p3  (B_comp = sum_k L_k B_DER,k)
  optB2_elastic_mob_p2: B_comp + beta * E_{quat_mobius, p=2} (exact Mobius barrier)
  optB3_elastic_darb_p2: B_comp + beta * E_{quat_darboux, p=2}
  optC_conserve_B     : hard 1-row constraint B_DER(x) = C_0 + conformal custom (p=3)

CLI:
  python3 scripts/sympy/conformal_scale_elastic_lab.py --prove
  python3 scripts/sympy/conformal_scale_elastic_lab.py --probes
  python3 scripts/sympy/conformal_scale_elastic_lab.py --prove --probes
"""

from __future__ import annotations

import argparse
import os
import sys
import time

import numpy as np
import sympy as sp

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import conformal_sobolev_metric as csm
import conformal_unified_energy as cue


# ---------------------------------------------------------------------------
# Topology & Component Helpers
# ---------------------------------------------------------------------------


def component_ranges(n: int, components: list[tuple[int, int]] | None) -> list[tuple[int, int]]:
    return [(0, n)] if components is None else components


def total_length_and_grad(
    x: np.ndarray, components: list[tuple[int, int]] | None = None
) -> tuple[float, np.ndarray, list[float], list[np.ndarray]]:
    """Total arc length L(x), per-component lengths L_k, and exact gradients."""
    n = len(x)
    comps = component_ranges(n, components)
    nxt, _, _, _ = cue.make_next_prev(n, comps)
    e = x[nxt] - x
    ell = np.linalg.norm(e, axis=1)
    T = e / np.maximum(ell[:, None], 1e-15)

    g_L = np.zeros_like(x)
    g_L -= T
    np.add.at(g_L, nxt, T)
    L_tot = float(np.sum(ell))

    L_comp: list[float] = []
    g_comp: list[np.ndarray] = []
    for c0, c1 in comps:
        Lc = float(np.sum(ell[c0:c1]))
        gc = np.zeros_like(x)
        gc[c0:c1] -= T[c0:c1]
        np.add.at(gc, nxt[c0:c1], T[c0:c1])
        L_comp.append(Lc)
        g_comp.append(gc)

    return L_tot, g_L, L_comp, g_comp


# ---------------------------------------------------------------------------
# Smooth DER Bending Energy B_DER(x) = sum_i 4 / lbar_i * (1 - c_i)/(1 + c_i + delta)
# ---------------------------------------------------------------------------


def eval_der_bending_and_grad(
    x: np.ndarray,
    components: list[tuple[int, int]] | None = None,
    delta: float = 1e-4,
) -> dict:
    """Evaluate B_DER = int kappa^2 ds, scale-invariant B = sum_k L_k B_DER,k,
    total curvature K_tot = int kappa ds, exact analytic gradients, and
    the 5-point Gauss-Newton bending preconditioner H_bend_GN.
    """
    n = len(x)
    comps = component_ranges(n, components)
    nxt, prv, _, _ = cue.make_next_prev(n, comps)

    e = x[nxt] - x
    ell = np.linalg.norm(e, axis=1)
    inv_ell = 1.0 / np.maximum(ell, 1e-15)
    T = e * inv_ell[:, None]

    # Vertex i joins incoming edge p = prv[i] and outgoing edge i
    ell_p = ell[prv]
    T_p = T[prv]
    lbar = 0.5 * (ell_p + ell)
    inv_lbar = 1.0 / np.maximum(lbar, 1e-15)

    c = np.sum(T_p * T, axis=1)
    denom = np.maximum(1.0 + c + delta, 1e-12)
    inv_denom = 1.0 / denom
    f_vert = (4.0 * inv_lbar) * ((1.0 - c) * inv_denom)

    # Turning angle total curvature int kappa ds = sum_i 2*atan(|Tp x Ti| / (1 + c_i))
    cr = np.cross(T_p, T)
    cr_nrm = np.linalg.norm(cr, axis=1)
    phi = 2.0 * np.arctan2(cr_nrm, np.maximum(1.0 + c, 1e-15))
    k_tot = float(np.sum(phi))

    # Gradient of B_DER w.r.t. lbar_i and c_i
    df_dlbar = -f_vert * inv_lbar
    df_dc = -(4.0 * inv_lbar) * (2.0 + delta) * (inv_denom * inv_denom)

    def pullback_from_vert_weights(w_v: np.ndarray) -> np.ndarray:
        """Pull back sum_i w_v[i] * f_vert[i] to grad_x."""
        gl = np.zeros(n, dtype=float)
        gl += 0.5 * (w_v * df_dlbar)
        np.add.at(gl, prv, 0.5 * (w_v * df_dlbar))

        gT = np.zeros((n, 3), dtype=float)
        gT += (w_v * df_dc)[:, None] * T_p
        np.add.at(gT, prv, (w_v * df_dc)[:, None] * T)

        gT_perp = (gT - np.sum(gT * T, axis=1, keepdims=True) * T) * inv_ell[:, None]
        ge = gT_perp + gl[:, None] * T
        gx = np.zeros_like(x)
        gx -= ge
        np.add.at(gx, nxt, ge)
        return gx

    B_tot = float(np.sum(f_vert))
    g_Btot = pullback_from_vert_weights(np.ones(n, dtype=float))

    L_tot, g_Ltot, L_comp, g_Lcomp = total_length_and_grad(x, comps)
    B_comp: list[float] = []
    cal_B_comp = 0.0
    g_cal_B = np.zeros_like(x)
    w_cal = np.zeros(n, dtype=float)
    for idx_c, (c0, c1) in enumerate(comps):
        Bk = float(np.sum(f_vert[c0:c1]))
        Lk = L_comp[idx_c]
        B_comp.append(Bk)
        cal_B_comp += Lk * Bk
        w_cal[c0:c1] = Lk
        g_cal_B += Bk * g_Lcomp[idx_c]
    g_cal_B += pullback_from_vert_weights(w_cal)

    return {
        "B_tot": B_tot,
        "g_Btot": g_Btot,
        "B_comp": B_comp,
        "L_tot": L_tot,
        "g_Ltot": g_Ltot,
        "L_comp": L_comp,
        "g_Lcomp": g_Lcomp,
        "cal_B_comp": cal_B_comp,
        "g_cal_B_comp": g_cal_B,
        "cal_B_global": L_tot * B_tot,
        "g_cal_B_global": L_tot * g_Btot + B_tot * g_Ltot,
        "k_tot": k_tot,
        "ell": ell,
        "T": T,
        "lbar": lbar,
        "denom": denom,
        "cr": cr,
        "nxt": nxt,
        "prv": prv,
    }


def _skew(v: np.ndarray) -> np.ndarray:
    return np.array([
        [0.0, -v[2], v[1]],
        [v[2], 0.0, -v[0]],
        [-v[1], v[0], 0.0],
    ])


def build_bending_gn_hessian(
    x: np.ndarray,
    components: list[tuple[int, int]] | None = None,
    delta: float = 1e-4,
    weight_per_comp: list[float] | None = None,
) -> np.ndarray:
    """Exact 5-point sparse Gauss-Newton Hessian for sum_k w_k * B_DER,k.

    Using Darboux/discrete curvature binormal residual:
      y_i = 2 / sqrt(lbar_i) * (T_p x T_i) / (1 + T_p . T_i + delta)
    Note at delta -> 0: ||y_i||^2 == 4/lbar_i * (1 - c_i)/(1 + c_i) == f_vert[i].
    Linearizing w.r.t. dT_p, dT_i gives a guaranteed-PSD discrete H^2 matrix.
    """
    n = len(x)
    comps = component_ranges(n, components)
    nxt, prv, comp_id, _ = cue.make_next_prev(n, comps)
    e = x[nxt] - x
    ell = np.linalg.norm(e, axis=1)
    inv_ell = 1.0 / np.maximum(ell, 1e-15)
    T = e * inv_ell[:, None]
    lbar = 0.5 * (ell[prv] + ell)

    H = np.zeros((3 * n, 3 * n), dtype=float)
    for i in range(n):
        p = int(prv[i])
        nx = int(nxt[i])
        Tp = T[p]
        Ti = T[i]
        d = max(1.0 + float(np.dot(Tp, Ti)) + delta, 1e-12)
        pref = 2.0 / np.sqrt(max(float(lbar[i]), 1e-15))
        y_raw = np.cross(Tp, Ti) / d

        # d(y_raw)/dTp = (-[Ti]_x - y_raw * Ti^T) / d
        # d(y_raw)/dTi = (+[Tp]_x - y_raw * Tp^T) / d
        dy_dTp = pref * (-_skew(Ti) - np.outer(y_raw, Ti)) / d
        dy_dTi = pref * (_skew(Tp) - np.outer(y_raw, Tp)) / d

        Pp = np.eye(3) - np.outer(Tp, Tp)
        Pi = np.eye(3) - np.outer(Ti, Ti)
        Gp = dy_dTp @ (Pp * inv_ell[p])
        Gi = dy_dTi @ (Pi * inv_ell[i])

        # dTp = (P_p / ell_p) (du_i - du_p), dTi = (P_i / ell_i) (du_nx - du_i)
        # Local 3-vertex Jacobian on vertices (p, i, nx) -> note edge p goes from p to i, edge i from i to nx
        wk = 1.0 if weight_per_comp is None else float(weight_per_comp[int(comp_id[i])])
        J = np.zeros((3, 9), dtype=float)
        J[:, 0:3] = -Gp
        J[:, 3:6] = Gp - Gi
        J[:, 6:9] = Gi
        Hloc = wk * (J.T @ J)

        idx = [p, i, nx]
        for a in range(3):
            va = idx[a]
            sa = slice(3 * va, 3 * va + 3)
            for b in range(3):
                vb = idx[b]
                sb = slice(3 * vb, 3 * vb + 3)
                H[sa, sb] += Hloc[3 * a : 3 * a + 3, 3 * b : 3 * b + 3]

    return 0.5 * (H + H.T)


# ---------------------------------------------------------------------------
# Unified Objective Evaluator (Options A, B, C, Baseline)
# ---------------------------------------------------------------------------


def build_conformal_sobolev_precond(
    x: np.ndarray,
    d_ref: np.ndarray,
    theta: np.ndarray,
    cfg: csm.ConformalConfig,
    comps: list[tuple[int, int]] | None,
    *,
    p1: float = 1.7,
    mg_kernel_w: float = 0.5,
    alpha_M: float = 1e-3,
    extra_H: np.ndarray | None = None,
    conformal_scale: float = 1.0,
) -> np.ndarray:
    """Build C++-matched conformal Sobolev preconditioner (conformal_pair_weight on p1=1.7)."""
    ep0, ep1, ell, T, mid = csm.build_edge_geometry_arrays(x, comps)
    n = len(x)
    res = csm.eval_unified_energy_and_grad(x, d_ref, theta, cfg, skip=1, components=comps, need_grad=False)
    mask = res["mask"]
    r = res["r"]
    r2 = res["r2"]
    s = res["s"]
    inv_s = res["inv_s"]
    norm2 = res["norm2"]
    rn = np.sqrt(np.maximum(r2, 1e-30))
    eps_soft = max(cfg.eps, 1e-4)

    W = np.outer(ell, ell) * mask
    a_T = np.einsum("ik,ijk->ij", T, r)
    N_T_i = np.maximum(r2 - a_T * a_T, 0.0)
    sin2_i = np.where(r2 > 1e-24, N_T_i / np.maximum(r2, 1e-24), 0.0)
    sin2_sym = 0.5 * (sin2_i + sin2_i.T)

    # w_base from sample_pair_weight(p1)
    w_B_base = 2.0 * W / (np.power(rn, p1) + eps_soft**p1)
    w_B0_base = 2.0 * W * sin2_sym * r2 / (np.power(rn, p1 + 4.0) + eps_soft ** (p1 + 4.0))

    rms = float(np.sqrt(np.mean(np.sum((x - np.mean(x, axis=0)) ** 2, axis=1))))
    norm2_floor = 0.05 / max(rms * rms, 1e-6)
    c_B = max(0.25 * cfg.w_mob + 0.5 * cfg.w_tp + cfg.w_plucker + 0.5 * cfg.w_sph, 1e-6)
    n_ref = c_B * inv_s + norm2_floor
    rho = norm2 / np.maximum(n_ref, 1e-12)
    q_conf = np.power(np.maximum(rho, 0.25), 0.5 * max(cfg.p, 2.0) - 1.0)
    mod_raw = (1.0 + mg_kernel_w * q_conf) / (1.0 + mg_kernel_w)
    mod_B = np.clip(mod_raw, 0.5, 2.0) * mask
    mod_B0 = np.clip(mod_raw, 0.5, 1.5) * mask

    # Remember assemble_bh_operator defines u^T B0 u = 1/2 sum K_B0 ||Eu_i-Eu_j||^2 with symmetric K_B0;
    # sample_pair_weight already includes factor 2 -> matches assemble_bh_operator directly.
    K_B = w_B_base * mod_B * conformal_scale
    K_B0 = w_B0_base * mod_B0 * conformal_scale
    M_id = np.broadcast_to(np.eye(3), (n, 3, 3)).copy()

    return csm.assemble_bh_operator(
        x, d_ref, theta, K_B=K_B, K_B0=K_B0, M_edge=M_id,
        alpha_B=1.0, alpha_0=1.0, alpha_M=alpha_M, ell=ell, T=T, ep0=ep0, ep1=ep1,
        extra_bending_H=extra_H,
    )


def eval_regime_energy_and_grad(
    x: np.ndarray,
    d_ref: np.ndarray,
    theta: np.ndarray,
    regime: str,
    comps: list[tuple[int, int]] | None,
    *,
    need_grad: bool = True,
) -> dict:
    """Evaluate objective and gradient for each of the 6 comparison regimes."""
    bend = eval_der_bending_and_grad(x, comps)
    L = bend["L_tot"]

    if regime in ("baseline_total_L", "optC_conserve_B"):
        cfg = csm.MODE_CONFIGS["custom"]
        cres = csm.eval_unified_energy_and_grad(x, d_ref, theta, cfg, skip=1, components=comps, need_grad=need_grad)
        out = {
            "Obj": cres["E"],
            "E_conf": cres["E"],
            "cfg": cfg,
            "bend": bend,
            "w_B": 0.0,
            "conf_scale": 1.0,
        }
        if need_grad:
            out["g_x"] = cres["g_x"]
        return out

    if regime == "optA_scale_inv_p3":
        cfg = csm.MODE_CONFIGS["custom"]
        cres = csm.eval_unified_energy_and_grad(x, d_ref, theta, cfg, skip=1, components=comps, need_grad=need_grad)
        Ep = cres["E"]
        p_m_2 = cfg.p - 2.0  # 1.0
        L_pow = L ** p_m_2
        out = {
            "Obj": L_pow * Ep,
            "E_conf": Ep,
            "cfg": cfg,
            "bend": bend,
            "w_B": 0.0,
            "conf_scale": L_pow,
        }
        if need_grad:
            out["g_x"] = L_pow * cres["g_x"] + (p_m_2 * (L ** (p_m_2 - 1.0)) * Ep) * bend["g_Ltot"]
        return out

    if regime == "optB1_elastic_p3":
        cfg = csm.MODE_CONFIGS["custom"]
        beta = 0.01
        cres = csm.eval_unified_energy_and_grad(x, d_ref, theta, cfg, skip=1, components=comps, need_grad=need_grad)
        Ep = cres["E"]
        p_m_2 = cfg.p - 2.0
        L_pow = L ** p_m_2
        Obj = bend["cal_B_comp"] + beta * L_pow * Ep
        out = {
            "Obj": Obj,
            "E_conf": Ep,
            "cfg": cfg,
            "bend": bend,
            "w_B": 1.0,
            "conf_scale": beta * L_pow,
        }
        if need_grad:
            out["g_x"] = bend["g_cal_B_comp"] + beta * (
                L_pow * cres["g_x"] + (p_m_2 * (L ** (p_m_2 - 1.0)) * Ep) * bend["g_Ltot"]
            )
        return out

    if regime == "optB2_elastic_mob_p2":
        cfg = csm.ConformalConfig("quat_mobius_p2", 1.0, 0.0, 0.0, 0.0, False, 2.0, 1e-3)
        beta = 1.0
        cres = csm.eval_unified_energy_and_grad(x, d_ref, theta, cfg, skip=1, components=comps, need_grad=need_grad)
        out = {
            "Obj": bend["cal_B_comp"] + beta * cres["E"],
            "E_conf": cres["E"],
            "cfg": cfg,
            "bend": bend,
            "w_B": 1.0,
            "conf_scale": beta,
        }
        if need_grad:
            out["g_x"] = bend["g_cal_B_comp"] + beta * cres["g_x"]
        return out

    if regime == "optB3_elastic_darb_p2":
        cfg = csm.ConformalConfig("quat_darboux_p2", 1.0, 1.0, 0.0, 0.0, False, 2.0, 1e-3)
        beta = 0.5
        cres = csm.eval_unified_energy_and_grad(x, d_ref, theta, cfg, skip=1, components=comps, need_grad=need_grad)
        out = {
            "Obj": bend["cal_B_comp"] + beta * cres["E"],
            "E_conf": cres["E"],
            "cfg": cfg,
            "bend": bend,
            "w_B": 1.0,
            "conf_scale": beta,
        }
        if need_grad:
            out["g_x"] = bend["g_cal_B_comp"] + beta * cres["g_x"]
        return out

    raise ValueError(f"Unknown regime: {regime}")


# ---------------------------------------------------------------------------
# Option C Projection & Backprojection (Hard B_DER(x) = C_0)
# ---------------------------------------------------------------------------


def project_direction_conserve_B(
    A: np.ndarray, v: np.ndarray, g_B: np.ndarray
) -> np.ndarray:
    """Metric-A orthogonal projection onto ker(J_C) with J_C = g_B^T."""
    jc = g_B.reshape(-1)
    jc_nrm2 = float(np.dot(jc, jc))
    if jc_nrm2 < 1e-24:
        return v
    A_inv_jc = np.linalg.solve(A, jc)
    denom = float(np.dot(jc, A_inv_jc))
    if denom < 1e-24:
        return v
    vf = v.reshape(-1)
    coeff = float(np.dot(jc, vf)) / denom
    return (vf - coeff * A_inv_jc).reshape(v.shape)


def backproject_conserve_B(
    x: np.ndarray,
    C0: float,
    comps: list[tuple[int, int]] | None,
    *,
    tol: float = 1e-10,
    max_iters: int = 8,
) -> tuple[np.ndarray, float]:
    """Enforce B_DER(x) = C0 via damped Newton step + exact dilation fallback."""
    y = x - np.mean(x, axis=0, keepdims=True)
    for _ in range(max_iters):
        b = eval_der_bending_and_grad(y, comps)
        err = b["B_tot"] - C0
        rel = abs(err) / max(C0, 1e-15)
        if rel < tol:
            return y, rel
        g = b["g_Btot"]
        g2 = float(np.sum(g * g))
        if g2 < 1e-24:
            break
        step = -(err / g2) * g
        # Accept Newton step only if it strictly decreases |B - C0|
        accepted = False
        alpha = 1.0
        for _ in range(6):
            yt = y + alpha * step
            bt = eval_der_bending_and_grad(yt, comps)["B_tot"]
            if abs(bt - C0) < abs(err):
                y = yt - np.mean(yt, axis=0, keepdims=True)
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            break

    # Exact degree-(-1) homogeneity fallback: B_DER(lam * y) = B_DER(y) / lam => lam = B_DER(y) / C0
    b_cur = eval_der_bending_and_grad(y, comps)["B_tot"]
    if b_cur > 1e-15 and C0 > 1e-15:
        y = y * (b_cur / C0)
    b_end = eval_der_bending_and_grad(y, comps)["B_tot"]
    return y, abs(b_end - C0) / max(C0, 1e-15)


def project_total_length(
    x: np.ndarray, target_L: float, comps: list[tuple[int, int]] | None, tol: float = 1e-10
) -> np.ndarray:
    """1-row constraint sum_e l_e = target_L Newton backprojection (free local edge slack!)."""
    y = x - np.mean(x, axis=0, keepdims=True)
    for _ in range(8):
        L, g_L, _, _ = total_length_and_grad(y, comps)
        err = L - target_L
        if abs(err) / max(target_L, 1e-15) < tol:
            return y
        g2 = float(np.sum(g_L * g_L))
        if g2 < 1e-24:
            break
        y = y - (err / g2) * g_L
        y -= np.mean(y, axis=0, keepdims=True)
    L, _, _, _ = total_length_and_grad(y, comps)
    if L > 1e-15:
        y *= target_L / L
    return y


# ---------------------------------------------------------------------------
# Part 1: SymPy Proofs & FD Verification (--prove)
# ---------------------------------------------------------------------------


def run_prove():
    print("=========================================================================")
    print("PART 1: SYMPY 3-VERTEX B_DER DERIVATION, SCALE INVARIANCE & FD CHECKS")
    print("=========================================================================")

    # 1A. Exact SymPy 3-vertex stencil differentiation for B_DER
    print("\n--- [PROVE 1A] SymPy 3-Vertex B_DER Gradient & Degree-(-1) Homogeneity ---")
    x_p = sp.Matrix(sp.symbols("xp0 xp1 xp2", real=True))
    x_i = sp.Matrix(sp.symbols("xi0 xi1 xi2", real=True))
    x_n = sp.Matrix(sp.symbols("xn0 xn1 xn2", real=True))
    delta = sp.symbols("delta", real=True, positive=True)

    ep = x_i - x_p
    ei = x_n - x_i
    lp = sp.sqrt(ep.dot(ep))
    li = sp.sqrt(ei.dot(ei))
    Tp = ep / lp
    Ti = ei / li
    lbar = sp.Rational(1, 2) * (lp + li)
    c = Tp.dot(Ti)
    f_sym = (4 / lbar) * (1 - c) / (1 + c + delta)

    # Analytic chain rule formula from eval_der_bending_and_grad:
    df_dlbar = -f_sym / lbar
    df_dc = -(4 / lbar) * (2 + delta) / ((1 + c + delta) ** 2)
    glp = sp.Rational(1, 2) * df_dlbar
    gli = sp.Rational(1, 2) * df_dlbar
    gTp = df_dc * Ti
    gTi = df_dc * Tp
    gep = (sp.eye(3) - Tp * Tp.T) * gTp / lp + glp * Tp
    gei = (sp.eye(3) - Ti * Ti.T) * gTi / li + gli * Ti

    gx_p_an = -gep
    gx_i_an = gep - gei
    gx_n_an = gei

    # Numerical check on non-planar random stencil with delta=1e-4 to avoid massive symbolic poly blowup,
    # AND exact symbolic Euler homogeneity check x . grad f == -f!
    subs_pts = {
        x_p[0]: sp.Rational(-7, 5), x_p[1]: sp.Rational(3, 10), x_p[2]: sp.Rational(1, 2),
        x_i[0]: sp.Rational(1, 4),  x_i[1]: sp.Rational(-2, 3), x_i[2]: sp.Rational(4, 5),
        x_n[0]: sp.Rational(9, 5),  x_n[1]: sp.Rational(1, 2),  x_n[2]: sp.Rational(-3, 4),
        delta: sp.Rational(1, 10000),
    }
    res_p = sp.simplify((sp.Matrix([sp.diff(f_sym, x_p[k]) for k in range(3)]) - gx_p_an).subs(subs_pts))
    res_i = sp.simplify((sp.Matrix([sp.diff(f_sym, x_i[k]) for k in range(3)]) - gx_i_an).subs(subs_pts))
    res_n = sp.simplify((sp.Matrix([sp.diff(f_sym, x_n[k]) for k in range(3)]) - gx_n_an).subs(subs_pts))
    euler_res = sp.simplify((x_p.dot(gx_p_an) + x_i.dot(gx_i_an) + x_n.dot(gx_n_an) + f_sym).subs(subs_pts))
    print(f"  SymPy grad residuals (xp, xi, xn) : {list(res_p)}, {list(res_i)}, {list(res_n)}")
    print(f"  SymPy Euler homogeneity (x.grad + f): {euler_res}")
    assert res_p == sp.Matrix([0, 0, 0]) and res_i == sp.Matrix([0, 0, 0]) and res_n == sp.Matrix([0, 0, 0])
    assert euler_res == 0

    # 1B. Exact circle limit: L * B_DER -> 4 * pi^2
    n_sym = sp.symbols("n_sym", positive=True, real=True)
    # Circle of radius 1: L = 2*n*sin(pi/n), lbar = 2*sin(pi/n), 4*(1-c)/(1+c) = 4*tan^2(pi/n)
    LB_circle = (2 * n_sym * sp.sin(sp.pi / n_sym)) * (n_sym * (4 / (2 * sp.sin(sp.pi / n_sym))) * sp.tan(sp.pi / n_sym) ** 2)
    lim_circle = sp.simplify(sp.limit(LB_circle, n_sym, sp.oo))
    print(f"  lim_{{n->oo}} L(circle_n) * B_DER(circle_n) = {lim_circle} (4*pi^2)")
    assert lim_circle == 4 * sp.pi ** 2

    # 1C. Full-rank proof of Option C constraint & FD gradient checks on trefoil + Hopf
    print("\n--- [PROVE 1B] Central FD Gradient & Scale Invariance Verification ---")
    rng = np.random.default_rng(11)
    xt = cue.torus_knot_seed(20, 2, 3) + 0.04 * rng.normal(size=(20, 3))
    dt0, th0 = cue.init_bishop_refs(xt)
    th_t = np.zeros(20)
    dt_t = cue.compute_framed_curve(xt, dt0, 0.25 * np.sin(np.arange(20)))["n_vec"].copy()

    xa = cue.circle_seed(14) * 0.7 + np.array([0.35, 0.0, 0.0])
    xb = cue.circle_seed(14)[:, [0, 2, 1]] * 0.65 + np.array([-0.22, 0.04, 0.02])
    xh = np.vstack([xa, xb]) + 0.03 * rng.normal(size=(28, 3))
    comps_h = [(0, 14), (14, 28)]
    dh, th_h = cue.init_bishop_refs(xh, comps_h)

    h = 1e-6
    for cname, x_c, d_c, th_c, comps_c in [("trefoil20", xt, dt_t, th_t, None), ("hopf28", xh, dh, th_h, comps_h)]:
        # Check B_DER alone + all scale-invariant regimes
        b_res = eval_der_bending_and_grad(x_c, comps_c)
        g_fd_B = np.zeros_like(x_c)
        for v in range(len(x_c)):
            for c in range(3):
                xp = x_c.copy(); xp[v, c] += h
                xm = x_c.copy(); xm[v, c] -= h
                Bp = eval_der_bending_and_grad(xp, comps_c)["B_tot"]
                Bm = eval_der_bending_and_grad(xm, comps_c)["B_tot"]
                g_fd_B[v, c] = (Bp - Bm) / (2.0 * h)
        rel_B = float(np.max(np.abs(b_res["g_Btot"] - g_fd_B)) / max(np.max(np.abs(g_fd_B)), 1e-12))
        euler_num = abs(float(np.sum(x_c * b_res["g_Btot"])) + b_res["B_tot"]) / max(b_res["B_tot"], 1e-12)
        print(f"  [{cname:9s} | B_DER      ] B={b_res['B_tot']:8.3f} | rel_FD={rel_B:.2e} | euler_rel={euler_num:.2e}")
        assert rel_B < 1e-7 and euler_num < 1e-12

        for reg in ("optA_scale_inv_p3", "optB1_elastic_p3", "optB2_elastic_mob_p2", "optB3_elastic_darb_p2"):
            r0 = eval_regime_energy_and_grad(x_c, d_c, th_c, reg, comps_c, need_grad=True)
            g_fd = np.zeros_like(x_c)
            for v in range(len(x_c)):
                for c in range(3):
                    xp = x_c.copy(); xp[v, c] += h
                    xm = x_c.copy(); xm[v, c] -= h
                    Ep = eval_regime_energy_and_grad(xp, d_c, th_c, reg, comps_c, need_grad=False)["Obj"]
                    Em = eval_regime_energy_and_grad(xm, d_c, th_c, reg, comps_c, need_grad=False)["Obj"]
                    g_fd[v, c] = (Ep - Em) / (2.0 * h)
            rel_g = float(np.max(np.abs(r0["g_x"] - g_fd)) / max(np.max(np.abs(g_fd)), 1e-12))
            # Check exact scale invariance at eps=0 (with eps=1e-3, residual is O(eps^2) ~ 1e-6)
            scale_dot = abs(float(np.sum(x_c * r0["g_x"]))) / max(b_res["L_tot"] * float(np.linalg.norm(r0["g_x"])), 1e-12)
            print(f"  [{cname:9s} | {reg:21s}] Obj={r0['Obj']:9.3f} | rel_FD={rel_g:.2e} | scale_inv={scale_dot:.2e}")
            assert rel_g < 1e-7

        # Verify exact scale invariance at eps = 0 for L^{p-2} E_conf and cal_B_comp
        scale_B = abs(float(np.sum(x_c * b_res["g_cal_B_comp"]))) / max(b_res["L_tot"] * float(np.linalg.norm(b_res["g_cal_B_comp"])), 1e-12)
        cfg0 = csm.ConformalConfig("custom_eps0", 1.0, 0.5, 0.5, 0.5, False, 3.0, 0.0)
        cr0 = csm.eval_unified_energy_and_grad(x_c, d_c, th_c, cfg0, skip=1, components=comps_c, need_grad=True)
        g_A0 = b_res["L_tot"] * cr0["g_x"] + cr0["E"] * b_res["g_Ltot"]
        scale_A0 = abs(float(np.sum(x_c * g_A0))) / max(b_res["L_tot"] * float(np.linalg.norm(g_A0)), 1e-12)
        print(f"  [{cname:9s} | exact_eps0_scale_inv ] cal_B: {scale_B:.2e} | optA: {scale_A0:.2e}")
        assert scale_B < 1e-11 and scale_A0 < 1e-11

    # 1D. Verify 5-point Gauss-Newton bending preconditioner & Option C backprojection
    print("\n--- [PROVE 1C] 5-Point H_bend_GN Preconditioner & Option C Projection ---")
    H_bend = build_bending_gn_hessian(xt, None, weight_per_comp=[eval_der_bending_and_grad(xt)["L_tot"]])
    evals_Hb = np.linalg.eigvalsh(H_bend)
    u_tr = np.tile(np.array([1.0, -0.5, 0.25]), (len(xt), 1)).reshape(-1)
    u_dil = xt.reshape(-1)
    assert np.linalg.norm(H_bend @ u_tr) < 1e-10
    assert np.linalg.norm(H_bend @ u_dil) < 1e-10
    pos_cnt = int(np.sum(evals_Hb > 1e-6))
    assert evals_Hb[0] > -1e-10 and pos_cnt >= 2 * len(xt) - 6
    print(f"  H_bend_GN kernel=(tr:{np.linalg.norm(H_bend @ u_tr):.1e}, dil:{np.linalg.norm(H_bend @ u_dil):.1e}), pos_modes={pos_cnt}, eig_max={evals_Hb[-1]:.3e}")

    # Option C projection & backprojection check after large asymmetric deformation
    C0 = eval_der_bending_and_grad(xt)["B_tot"]
    x_pert = xt + 0.08 * rng.normal(size=xt.shape)
    x_proj, err_C = backproject_conserve_B(x_pert, C0, None)
    print(f"  Option C backprojection |B_DER - C0|/C0 = {err_C:.2e} (free L0={total_length_and_grad(xt)[0]:.4f} -> L1={total_length_and_grad(x_proj)[0]:.4f})")
    assert err_C < 1e-10
    print("  All Part 1 proofs and FD verifications PASSED.")


# ---------------------------------------------------------------------------
# Probe Curve Generators
# ---------------------------------------------------------------------------


def _resample_closed_curve(pts_in: np.ndarray, n_out: int) -> np.ndarray:
    """Arc-length resample a closed polyline to n_out uniform vertices."""
    m = len(pts_in)
    closed = np.vstack([pts_in, pts_in[0:1]])
    seglen = np.linalg.norm(np.diff(closed, axis=0), axis=1)
    s_cum = np.concatenate([[0.0], np.cumsum(seglen)])
    L = float(s_cum[-1])
    s_targets = np.linspace(0.0, L, n_out, endpoint=False)
    out = np.zeros((n_out, 3), dtype=float)
    for k, st in enumerate(s_targets):
        idx = int(np.searchsorted(s_cum, st, side="right")) - 1
        idx = max(0, min(idx, m - 1))
        ds = st - s_cum[idx]
        t = ds / max(seglen[idx], 1e-15)
        out[k] = (1.0 - t) * closed[idx] + t * closed[idx + 1]
    return out


def make_redundant_trefoil(n: int = 56) -> np.ndarray:
    """Trefoil (2,3) with a localized 3D redundant kinked loop adding ~35% excess wire."""
    M = 240
    t = np.linspace(0.0, 2.0 * np.pi, M, endpoint=False)
    # Base trefoil + localized radial-normal-binormal excess loop around t = 0.6
    x = (1.0 + 0.4 * np.cos(3.0 * t)) * np.cos(2.0 * t)
    y = (1.0 + 0.4 * np.cos(3.0 * t)) * np.sin(2.0 * t)
    z = 0.4 * np.sin(3.0 * t)
    base = np.stack([x, y, z], axis=1)
    # Add localized smooth excess meander/hairpin bump along outward/vertical directions
    dt = np.angle(np.exp(1j * (t - 0.6)))
    w = np.exp(-0.5 * (dt / 0.28) ** 2)
    x += w * (0.45 * np.cos(7.0 * dt) + 0.35 * np.sin(3.0 * dt))
    y += w * (0.45 * np.sin(7.0 * dt))
    z += w * (0.40 * np.sin(5.0 * dt))
    pts = _resample_closed_curve(np.stack([x, y, z], axis=1), n)
    return cue.center_and_scale(pts, 1.0)


def make_pretzel_3_m3_2(n: int = 64) -> np.ndarray:
    """Smooth 3D closed pretzel knot P(3, -3, 2) (= 8_20) generated from 3 twist bands."""
    def twist_seg(x_cen: float, y0: float, y1: float, left_to_right: bool, n_half: int, start_side: int, reverse: bool):
        # 2-strand braid with |n_half| half-twists, sign = sign(n_half).
        # start_side = -1 (left) or +1 (right) at y_start.
        m_pts = 28
        s = np.linspace(0.0, 1.0, m_pts, endpoint=False)
        ya = y0 + s * (y1 - y0)
        sign_t = 1.0 if n_half >= 0 else -1.0
        # angle runs pi * |n_half| * s; strand starts at phase 0 (+1) or pi (-1)
        phi0 = 0.0 if start_side > 0 else np.pi
        if reverse:
            # Traverse top (y1) to bottom (y0)
            s_b = np.linspace(1.0, 0.0, m_pts, endpoint=False)
            ya = y0 + s_b * (y1 - y0)
            theta = phi0 + sign_t * np.pi * abs(n_half) * (s_b - (1.0 if n_half % 2 != 0 else 0.0))
            # Wait: check exact continuity cleanly by parameterizing u in [0,1] from bottom->top, then reversing!
        u = np.linspace(0.0, 1.0, m_pts, endpoint=False)
        # At u=0 (bottom): phase0 (left=-1 -> pi, right=+1 -> 0)
        # Wait: let's track endpoints explicitly: left_bot=(-w,y0), right_bot=(+w,y0)
        w = 0.18
        d = 0.14
        phi_base = 0.0 if start_side > 0 else np.pi
        # At u=0, if reverse=False we want start at u=0 bottom! If reverse=True we start at u=1 top!
        if not reverse:
            th = phi_base + sign_t * np.pi * abs(n_half) * u
            yy = y0 + u * (y1 - y0)
        else:
            # Start at top with side `start_side`, walk down u: 1 -> 0
            # End at bottom has phase phi_top - sign_t*pi*|n_half|
            uu = 1.0 - u
            th = phi_base - sign_t * np.pi * abs(n_half) * (1.0 - uu)
            yy = y0 + uu * (y1 - y0)
        xx = x_cen + w * np.cos(th)
        zz = d * np.sin(th)
        return np.stack([xx, yy, zz], axis=1)

    def arc_join(p0, p1, y_bulge, z_bulge=0.0, m_pts=14):
        s = np.linspace(0.0, 1.0, m_pts, endpoint=False)
        ctrl = np.array([0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1]) + y_bulge, 0.5 * (p0[2] + p1[2]) + z_bulge])
        pts = ((1 - s) ** 2)[:, None] * p0 + (2 * (1 - s) * s)[:, None] * ctrl + (s ** 2)[:, None] * p1
        return pts

    # Bands centered at x = -1.0, 0.0, +1.0, y in [-0.6, +0.6], half-width w = 0.18
    # Trace verified single loop:
    # 0L_top -> down band0(+3) -> 0R_bot -> 1L_bot -> up band1(-3) -> 1R_top -> 2L_top
    #   -> down band2(+2) -> 2L_bot -> 1R_bot -> up band1(-3) -> 1L_top -> 0R_top
    #   -> down band0(+3) -> 0L_bot -> outer_bot -> 2R_bot -> up band2(+2) -> 2R_top -> outer_top -> 0L_top
    w, y0, y1 = 0.18, -0.55, 0.55
    p0L_t, p0R_t = np.array([-1.0 - w, y1, 0.0]), np.array([-1.0 + w, y1, 0.0])
    p0L_b, p0R_b = np.array([-1.0 - w, y0, 0.0]), np.array([-1.0 + w, y0, 0.0])
    p1L_t, p1R_t = np.array([0.0 - w, y1, 0.0]), np.array([0.0 + w, y1, 0.0])
    p1L_b, p1R_b = np.array([0.0 - w, y0, 0.0]), np.array([0.0 + w, y0, 0.0])
    p2L_t, p2R_t = np.array([1.0 - w, y1, 0.0]), np.array([1.0 + w, y1, 0.0])
    p2L_b, p2R_b = np.array([1.0 - w, y0, 0.0]), np.array([1.0 + w, y0, 0.0])

    # Build each band pass bottom->top or top->bottom carefully:
    def band_pass(x_cen, n_half, go_up, start_side):
        m_pts = 32
        u = np.linspace(0.0, 1.0, m_pts, endpoint=False)
        sign_t = 1.0 if n_half >= 0 else -1.0
        phi_s = 0.0 if start_side > 0 else np.pi
        if go_up:
            yy = y0 + u * (y1 - y0)
            th = phi_s + sign_t * np.pi * abs(n_half) * u
        else:
            yy = y1 - u * (y1 - y0)
            th = phi_s - sign_t * np.pi * abs(n_half) * u
        return np.stack([x_cen + w * np.cos(th), yy, 0.16 * np.sin(th)], axis=1)

    segs = [
        band_pass(-1.0, +3, go_up=False, start_side=-1),           # 0L_t -> 0R_b
        arc_join(p0R_b, p1L_b, -0.22),                             # 0R_b -> 1L_b
        band_pass(0.0, -3, go_up=True, start_side=-1),             # 1L_b -> 1R_t
        arc_join(p1R_t, p2L_t, +0.22),                             # 1R_t -> 2L_t
        band_pass(+1.0, +2, go_up=False, start_side=-1),           # 2L_t -> 2L_b
        arc_join(p2L_b, p1R_b, -0.22),                             # 2L_b -> 1R_b
        band_pass(0.0, -3, go_up=True, start_side=+1),             # 1R_b -> 1L_t
        arc_join(p1L_t, p0R_t, +0.22),                             # 1L_t -> 0R_t
        band_pass(-1.0, +3, go_up=False, start_side=+1),           # 0R_t -> 0L_b
        arc_join(p0L_b, p2R_b, -0.85, z_bulge=0.05, m_pts=28),     # 0L_b -> 2R_b
        band_pass(+1.0, +2, go_up=True, start_side=+1),            # 2R_b -> 2R_t
        arc_join(p2R_t, p0L_t, +0.85, z_bulge=-0.05, m_pts=28),    # 2R_t -> 0L_t
    ]
    raw = np.vstack(segs)
    pts = _resample_closed_curve(raw, n)
    return cue.center_and_scale(pts, 1.0)


def make_tight_hopf(n_each: int = 24):
    xa = cue.circle_seed(n_each) * 0.8 + np.array([0.42, 0.0, 0.0])
    xb = cue.circle_seed(n_each)[:, [0, 2, 1]] * 0.8 + np.array([-0.22, 0.03, 0.02])
    x = cue.center_and_scale(np.vstack([xa, xb]), 1.0)
    comps = [(0, n_each), (n_each, 2 * n_each)]
    return x, comps


def min_seg_distance_all(x: np.ndarray, skip: int = 2, comps: list[tuple[int, int]] | None = None) -> float:
    n = len(x)
    comps_l = component_ranges(n, comps)
    nxt, _, cid, clen = cue.make_next_prev(n, comps_l)
    best = float("inf")
    for i in range(n):
        for j in range(i + 1, n):
            if cid[i] == cid[j]:
                d_idx = min(abs(j - i), clen[i] - abs(j - i))
                if d_idx <= skip:
                    continue
            d = cue._seg_dist(x[i], x[nxt[i]], x[j], x[nxt[j]])
            if d < best:
                best = d
    return best


# ---------------------------------------------------------------------------
# Optimization Runner & Part 2 Probes (--probes)
# ---------------------------------------------------------------------------


def run_regime_flow(
    x0: np.ndarray,
    d0: np.ndarray,
    th0: np.ndarray,
    regime: str,
    comps: list[tuple[int, int]] | None,
    *,
    n_steps: int = 60,
):
    n = len(x0)
    comps_l = component_ranges(n, comps)
    x = x0.copy() - np.mean(x0, axis=0, keepdims=True)
    d_ref = d0.copy()
    th = th0.copy()

    bend0 = eval_der_bending_and_grad(x, comps_l)
    C0_B = bend0["B_tot"]
    L0 = bend0["L_tot"]
    dmin0 = min_seg_distance_all(x, skip=2, comps=comps_l)
    lk0 = cue.compute_gauss_linking(x, np.arange(*comps_l[0]), np.arange(*comps_l[1])) if len(comps_l) == 2 else cue.discrete_writhe(x)

    res0 = eval_regime_energy_and_grad(x, d_ref, th, regime, comps_l, need_grad=True)
    Obj0 = res0["Obj"]
    cur_res = res0

    accepted_steps = 0
    for step in range(n_steps):
        bend_cur = cur_res["bend"]
        lavg = bend_cur["L_tot"] / n
        H_bend = None
        if cur_res["w_B"] > 0.0:
            H_bend = build_bending_gn_hessian(x, comps_l, weight_per_comp=bend_cur["L_comp"])
            H_bend *= cur_res["w_B"]

        A = build_conformal_sobolev_precond(
            x, d_ref, th, cur_res["cfg"], comps_l,
            p1=1.7, mg_kernel_w=0.5, alpha_M=1e-3,
            extra_H=H_bend, conformal_scale=max(cur_res["conf_scale"], 1e-4),
        )
        gx = cur_res["g_x"].reshape(-1)
        v = np.linalg.solve(A, -gx).reshape(n, 3)
        v -= np.mean(v, axis=0, keepdims=True)

        if regime == "baseline_total_L":
            v = project_direction_conserve_B(A, v, bend_cur["g_Ltot"])
        elif regime == "optC_conserve_B":
            v = project_direction_conserve_B(A, v, bend_cur["g_Btot"])

        peak = float(np.max(np.linalg.norm(v, axis=1)))
        if peak > 1e-12:
            v *= min(1.0, 0.35 * lavg / peak)

        accepted = False
        alpha = 1.0
        for _ in range(18):
            xt = x + alpha * v
            if regime == "baseline_total_L":
                xt = project_total_length(xt, L0, comps_l)
            elif regime == "optC_conserve_B":
                xt, _ = backproject_conserve_B(xt, C0_B, comps_l)
            else:
                xt = xt - np.mean(xt, axis=0, keepdims=True)

            # Topology / non-pinch safety guard (prevent edge collapse or tunnel-through)
            dmin_t = min_seg_distance_all(xt, skip=2, comps=comps_l)
            if dmin_t < 0.25 * min(dmin0, lavg) and dmin_t < 0.008:
                alpha *= 0.5
                continue
            if len(comps_l) == 2:
                lk_t = cue.compute_gauss_linking(xt, np.arange(*comps_l[0]), np.arange(*comps_l[1]))
                if abs(lk_t - lk0) > 0.25:
                    alpha *= 0.5
                    continue

            try_res = eval_regime_energy_and_grad(xt, d_ref, th, regime, comps_l, need_grad=False)
            if try_res["Obj"] < cur_res["Obj"] and np.isfinite(try_res["Obj"]):
                g_new = cue.compute_framed_curve(xt, d_ref, th, comps_l)
                x = xt
                d_ref = g_new["n_vec"].copy()
                th = np.zeros(n, dtype=float)
                cur_res = eval_regime_energy_and_grad(x, d_ref, th, regime, comps_l, need_grad=True)
                accepted = True
                accepted_steps += 1
                break
            alpha *= 0.5
        if not accepted:
            break

    bend1 = cur_res["bend"]
    L1 = bend1["L_tot"]
    ell1 = bend1["ell"]
    lavg1 = float(np.mean(ell1))
    rms1 = float(np.sqrt(np.mean(np.sum((x - np.mean(x, axis=0)) ** 2, axis=1))))
    dmin1 = min_seg_distance_all(x, skip=2, comps=comps_l)
    lk1 = cue.compute_gauss_linking(x, np.arange(*comps_l[0]), np.arange(*comps_l[1])) if len(comps_l) == 2 else cue.discrete_writhe(x)

    return {
        "regime": regime,
        "Obj0": Obj0,
        "Obj1": cur_res["Obj"],
        "L_ratio": L1 / max(L0, 1e-12),
        "L_comp_ratio": [bend1["L_comp"][k] / max(bend0["L_comp"][k], 1e-12) for k in range(len(comps_l))],
        "lmin_lavg": float(np.min(ell1)) / max(lavg1, 1e-12),
        "lmax_lavg": float(np.max(ell1)) / max(lavg1, 1e-12),
        "Bnorm0": bend0["cal_B_comp"] / (4.0 * np.pi ** 2),
        "Bnorm1": bend1["cal_B_comp"] / (4.0 * np.pi ** 2),
        "Ktot_2pi_0": bend0["k_tot"] / (2.0 * np.pi),
        "Ktot_2pi_1": bend1["k_tot"] / (2.0 * np.pi),
        "dmin_rms": dmin1 / max(rms1, 1e-12),
        "topo0": lk0,
        "topo1": lk1,
        "err_C": abs(bend1["B_tot"] - C0_B) / max(C0_B, 1e-12),
        "steps": accepted_steps,
    }


def run_probes():
    print("\n=========================================================================")
    print("PART 2: 60-STEP RELAXATION BENCHMARK (OPTIONS A, B, C VS TOTAL_LENGTH)")
    print("=========================================================================")

    x_red = make_redundant_trefoil(56)
    d_red, th_red = cue.init_bishop_refs(x_red)

    x_prz = make_pretzel_3_m3_2(64)
    d_prz, th_prz = cue.init_bishop_refs(x_prz)

    x_hopf, comps_h = make_tight_hopf(24)
    d_hopf, th_hopf = cue.init_bishop_refs(x_hopf, comps_h)

    regimes = [
        "baseline_total_L",
        "optA_scale_inv_p3",
        "optB1_elastic_p3",
        "optB2_elastic_mob_p2",
        "optB3_elastic_darb_p2",
        "optC_conserve_B",
    ]

    for label, x0, d0, th0, comps in [
        ("redundant_trefoil56", x_red, d_red, th_red, None),
        ("pretzel_3_-3_2_64", x_prz, d_prz, th_prz, None),
        ("hopf48 (24+24)", x_hopf, d_hopf, th_hopf, comps_h),
    ]:
        t0 = time.perf_counter()
        print(f"\n=== Geometry: {label} (dmin0/Rrms0={min_seg_distance_all(x0, 2, comps):.3f}) ===")
        print(
            f"  {'Regime':22s} | {'Obj0 -> Obj1':21s} | {'L1/L0':>6s} | {'[lmin,lmax]/lavg':>16s} | "
            f"{'B/(4pi^2)':>12s} | {'K/(2pi)':>11s} | {'dmin/R':>6s} | {'Wr/Lk':>11s} | {'st':>2s}"
        )
        hopf_extra = []
        optC_err = None
        for reg in regimes:
            st = run_regime_flow(x0, d0, th0, reg, comps, n_steps=60)
            obj_s = f"{st['Obj0']:.2e}->{st['Obj1']:.2e}"
            rng_s = f"[{st['lmin_lavg']:.2f}, {st['lmax_lavg']:.2f}]"
            b_s = f"{st['Bnorm0']:.2f}->{st['Bnorm1']:.2f}"
            k_s = f"{st['Ktot_2pi_0']:.2f}->{st['Ktot_2pi_1']:.2f}"
            tp_s = f"{st['topo0']:+.2f}->{st['topo1']:+.2f}"
            print(
                f"  {reg:22s} | {obj_s:21s} | {st['L_ratio']:6.3f} | {rng_s:>16s} | "
                f"{b_s:>12s} | {k_s:>11s} | {st['dmin_rms']:6.3f} | {tp_s:>11s} | {st['steps']:2d}"
            )
            if len(st["L_comp_ratio"]) == 2:
                hopf_extra.append(
                    f"{reg}: La1/La0={st['L_comp_ratio'][0]:.3f}, Lb1/Lb0={st['L_comp_ratio'][1]:.3f}"
                )
            if reg == "optC_conserve_B":
                optC_err = st["err_C"]
        if hopf_extra:
            print("  Hopf component ratios: " + " | ".join(hopf_extra))
        if optC_err is not None:
            print(f"  Option C |B_DER - C0|/C0 = {optC_err:.2e}  (elapsed {time.perf_counter() - t0:.1f}s)")


def main():
    parser = argparse.ArgumentParser(description="Scale-invariant & elastic conformal knot energy lab")
    parser.add_argument("--prove", action="store_true", help="Run SymPy stencil proofs & FD checks")
    parser.add_argument("--probes", action="store_true", help="Run 60-step geometric relaxation probes")
    args = parser.parse_args()
    if not (args.prove or args.probes):
        args.prove = args.probes = True
    if args.prove:
        run_prove()
    if args.probes:
        run_probes()


if __name__ == "__main__":
    main()
