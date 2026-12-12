#!/usr/bin/env python3
"""Lie dipole fit + sphere–sphere opening barrier.

Monopole (baseline TP chord fit):
  one (k*, n*) per sample from chord leaves Σ_st.

Dipole:
  shared n_s; split leaves by sign(n_st · n_s) → (k+, k−);
  Σ± = k± P + π(n).

  E_fit = Σ μ (κ_st − k^{σ})²          local canal agreement on Σ±
  E_ss  = Σ μ (ε + |⟨P_i,P_j⟩|)^{-p}   point-leaf Doyle–Schramm barrier
  E_G   = Σ μ G²                       canal G=−⟨Σ,Σ⟩ (ablation only)
  E     = E_fit + w_ss E_ss + λ_G E_G

Barrier is on **point spheres** P (opens gaps / flares). Canal-leaf
1/|⟨Σ,Σ⟩|^p pinches helix stadium (same kill as soft-σ DS-on-K).
Default: w_ss>0, λ_G=0. Douglas μ pair measure; Douglas A / FFT search.

Run:
  python3 scripts/sympy/lie_dipole_fit_energy.py --probes
  python3 scripts/sympy/lie_dipole_fit_energy.py --sheet --out build/lie_dipole_fit_frames
  python3 scripts/sympy/lie_dipole_fit_energy.py --stadium-open --out build/lie_dipole_fit_frames
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

ROOT = Path(__file__).resolve().parents[2]

from bishop_solid_angle import (  # noqa: E402
    circle_seed,
    min_seg_distance,
    sobolev_precond_h,
    stadium_seed,
    torus_knot_seed,
)
from lie_contact_lift_energy import lie_dot, lie_point  # noqa: E402
from lie_tp_chord_energy import (  # noqa: E402
    contact_pair_skip,
    contact_weight,
    center_and_scale,
    douglas_search_direction,
    lie_tp_G,
    pair_skip,
    pair_weight,
    rms_radius,
    tp_chord_normal,
    tp_kappa,
)
from mobius_knot_energy import edge_weights, tangents  # noqa: E402

FD_H = 1e-6
DEFAULT_BETA = 4.0
DEFAULT_LAM_G = 0.0  # G² ablation; opening is E_ss
DEFAULT_W_SS = 1.0
DEFAULT_P_SS = 2.0
DEFAULT_EPS_SS = 1e-6
DEFAULT_SKIP = 1
MU_FLOOR = 1e-30
DEFAULT_WEIGHT = "douglas"  # douglas | euclidean
DEFAULT_METRIC = "douglas"  # douglas | fft
DEFAULT_SOBOLEV_S = 1.5
DEFAULT_SOBOLEV_LAM = 8.0
# Back-compat alias used by older call sites / CLI --lam
DEFAULT_LAM = DEFAULT_LAM_G


def ellipse_seed(n: int = 32, a: float = 1.6, b: float = 0.45) -> np.ndarray:
    t = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    return center_and_scale(
        np.stack([a * np.cos(t), b * np.sin(t), np.zeros(n)], 1), 1.0
    )


def point_spheres(x: np.ndarray) -> np.ndarray:
    return np.stack([lie_point(xi) for xi in x], axis=0)


def douglas_mu(wi: float, wj: float, Pi: np.ndarray, Pj: np.ndarray) -> float:
    """Douglas / Gagliardo pair mass μ_ij = w_i w_j / |⟨P_i,P_j⟩|."""
    gij = abs(float(lie_dot(Pi, Pj)))
    if gij < MU_FLOOR:
        return 0.0
    return wi * wj / gij


def pair_mass(
    d2: float,
    wi: float,
    wj: float,
    Pi: np.ndarray,
    Pj: np.ndarray,
    *,
    weight: str,
    beta: float,
    for_contact: bool,
) -> float:
    """Energy pair measure: Douglas μ (default) or Euclidean TP weights."""
    if weight == "euclidean":
        if for_contact:
            return contact_weight(d2, wi, wj)
        return pair_weight(d2, wi, wj, beta)
    return douglas_mu(wi, wj, Pi, Pj)


def fit_monopole(
    x: np.ndarray,
    T: np.ndarray,
    *,
    n0: int = 0,
    skip: int = DEFAULT_SKIP,
    beta: float = DEFAULT_BETA,
    weight: str = DEFAULT_WEIGHT,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(k*, n*, W) — same as lie_tp_chord monopole, optional Douglas μ."""
    n = len(x)
    w = edge_weights(x, n0)
    P = point_spheres(x)
    k_num = np.zeros(n)
    W = np.zeros(n)
    n_acc = np.zeros((n, 3))
    for s in range(n):
        for t in range(n):
            if pair_skip(s, t, n, skip, n0):
                continue
            d = x[t] - x[s]
            d2 = float(np.dot(d, d))
            ww = pair_mass(
                d2, w[s], w[t], P[s], P[t], weight=weight, beta=beta, for_contact=False
            )
            if ww <= 0:
                continue
            kap = tp_kappa(T[s], d)
            nn = tp_chord_normal(T[s], d)
            W[s] += ww
            k_num[s] += ww * kap
            if float(np.dot(n_acc[s], nn)) < 0:
                nn = -nn
            n_acc[s] += ww * nn
    k_star = np.zeros(n)
    n_star = np.zeros((n, 3))
    for s in range(n):
        if W[s] > 1e-30:
            k_star[s] = k_num[s] / W[s]
        nn = float(np.linalg.norm(n_acc[s]))
        if nn > 1e-15:
            n_star[s] = n_acc[s] / nn
        else:
            helper = np.array([0.0, 0.0, 1.0])
            if abs(float(np.dot(T[s], helper))) > 0.9:
                helper = np.array([0.0, 1.0, 0.0])
            n_star[s] = np.cross(T[s], helper)
            n_star[s] /= max(float(np.linalg.norm(n_star[s])), 1e-30)
    return k_star, n_star, W


def fit_dipole(
    x: np.ndarray,
    T: np.ndarray,
    *,
    n0: int = 0,
    skip: int = DEFAULT_SKIP,
    beta: float = DEFAULT_BETA,
    weight: str = DEFAULT_WEIGHT,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """(k_plus, k_minus, n, W_plus, W_minus) with shared n from monopole."""
    k_mono, n_star, _W = fit_monopole(
        x, T, n0=n0, skip=skip, beta=beta, weight=weight
    )
    n = len(x)
    w = edge_weights(x, n0)
    P = point_spheres(x)
    kp_num = np.zeros(n)
    km_num = np.zeros(n)
    Wp = np.zeros(n)
    Wm = np.zeros(n)
    for s in range(n):
        ns = n_star[s]
        for t in range(n):
            if pair_skip(s, t, n, skip, n0):
                continue
            d = x[t] - x[s]
            d2 = float(np.dot(d, d))
            ww = pair_mass(
                d2, w[s], w[t], P[s], P[t], weight=weight, beta=beta, for_contact=False
            )
            if ww <= 0:
                continue
            nn = tp_chord_normal(T[s], d)
            kap = tp_kappa(T[s], d)
            # Signed curvature relative to shared n.
            sgn = float(np.dot(nn, ns))
            if sgn < 0:
                nn = -nn
                kap = -kap
            # After align to ns: kap>0 → + mode, kap<0 → − mode.
            if kap >= 0:
                Wp[s] += ww
                kp_num[s] += ww * kap
            else:
                Wm[s] += ww
                km_num[s] += ww * kap
    kp = np.zeros(n)
    km = np.zeros(n)
    for s in range(n):
        if Wp[s] > 1e-30:
            kp[s] = kp_num[s] / Wp[s]
        else:
            kp[s] = max(k_mono[s], 0.0)
        if Wm[s] > 1e-30:
            km[s] = km_num[s] / Wm[s]
        else:
            km[s] = min(k_mono[s], 0.0)
    return kp, km, n_star, Wp, Wm


def energy_parts_T(
    x: np.ndarray,
    T: np.ndarray,
    *,
    mode: str = "dipole",
    n0: int = 0,
    skip: int = DEFAULT_SKIP,
    beta: float = DEFAULT_BETA,
    lam: float = DEFAULT_LAM_G,
    w_ss: float = DEFAULT_W_SS,
    p_ss: float = DEFAULT_P_SS,
    eps_ss: float = DEFAULT_EPS_SS,
    weight: str = DEFAULT_WEIGHT,
) -> dict:
    """Return E_fit, E_ss, E_G, E, per-vertex fit, and diagnostics."""
    n = len(x)
    w = edge_weights(x, n0)
    P = point_spheres(x)
    if mode == "monopole":
        k_star, n_star, _W = fit_monopole(
            x, T, n0=n0, skip=skip, beta=beta, weight=weight
        )
        kp, km = k_star, k_star
    else:
        kp, km, n_star, _Wp, _Wm = fit_dipole(
            x, T, n0=n0, skip=skip, beta=beta, weight=weight
        )
    E_fit = 0.0
    E_g = 0.0
    E_ss = 0.0
    fit_vert = np.zeros(n)
    ss_vert = np.zeros(n)
    n_plus = n_minus = 0
    for s in range(n):
        ns = n_star[s]
        for t in range(n):
            if pair_skip(s, t, n, skip, n0):
                continue
            d = x[t] - x[s]
            d2 = float(np.dot(d, d))
            ww = pair_mass(
                d2, w[s], w[t], P[s], P[t], weight=weight, beta=beta, for_contact=False
            )
            if ww <= 0:
                continue
            nn = tp_chord_normal(T[s], d)
            kap = tp_kappa(T[s], d)
            sgn = float(np.dot(nn, ns))
            if sgn < 0:
                kap = -kap
            if mode == "monopole":
                k_tgt = kp[s]
            else:
                if kap >= 0:
                    k_tgt = kp[s]
                    n_plus += 1
                else:
                    k_tgt = km[s]
                    n_minus += 1
            term = ww * (kap - k_tgt) ** 2
            E_fit += term
            fit_vert[s] += term

    # Point-leaf barrier + optional canal G²: unordered pairs (contact skip).
    for s in range(n):
        for t in range(s + 1, n):
            if contact_pair_skip(s, t, n, skip, n0):
                continue
            d = x[t] - x[s]
            d2 = float(np.dot(d, d))
            cw = pair_mass(
                d2,
                w[s],
                w[t],
                P[s],
                P[t],
                weight=weight,
                beta=beta,
                for_contact=True,
            )
            if cw <= 0:
                continue
            if lam != 0.0:
                if mode == "monopole":
                    Gp = lie_tp_G(kp[s], kp[t], n_star[s], n_star[t], d)
                    E_g += cw * Gp * Gp
                else:
                    if abs(kp[s]) + abs(kp[t]) > 1e-12:
                        Gp = lie_tp_G(kp[s], kp[t], n_star[s], n_star[t], d)
                        E_g += cw * Gp * Gp
                    if abs(km[s]) + abs(km[t]) > 1e-12:
                        Gm = lie_tp_G(km[s], km[t], n_star[s], n_star[t], d)
                        E_g += cw * Gm * Gm
            if w_ss != 0.0:
                # Point-leaf DS with edge masses (not Douglas μ — that double-counts
                # 1/|⟨P,P⟩| and stiffens into a pinch).
                inn = abs(float(lie_dot(P[s], P[t])))
                mw = w[s] * w[t]
                term = mw * (eps_ss + inn) ** (-p_ss)
                E_ss += term
                ss_vert[s] += 0.5 * term
                ss_vert[t] += 0.5 * term
    return {
        "E_fit": float(E_fit),
        "E_G": float(E_g),
        "E_ss": float(E_ss),
        "E": float(E_fit + w_ss * E_ss + lam * E_g),
        "k_plus_mean": float(np.mean(np.abs(kp))),
        "k_minus_mean": float(np.mean(np.abs(km))),
        "n_plus": n_plus,
        "n_minus": n_minus,
        "kp": kp,
        "km": km,
        "n": n_star,
        "fit_vert": fit_vert,
        "ss_vert": ss_vert,
    }


def helical_aperture(x: np.ndarray) -> float:
    """Mean radial distance from the PCA long axis (stadium flare proxy)."""
    c = x.mean(axis=0)
    y = x - c
    _, _, vt = np.linalg.svd(y, full_matrices=False)
    axis = vt[0]
    radial = y - np.outer(y @ axis, axis)
    return float(np.mean(np.linalg.norm(radial, axis=1)))


def end_extent(x: np.ndarray) -> float:
    """Extent along PCA long axis (stadium length / end separation proxy)."""
    c = x.mean(axis=0)
    y = x - c
    _, _, vt = np.linalg.svd(y, full_matrices=False)
    axis = vt[0]
    proj = y @ axis
    return float(np.max(proj) - np.min(proj))


def _ekw(
    *,
    mode: str = "dipole",
    n0: int = 0,
    skip: int = DEFAULT_SKIP,
    beta: float = DEFAULT_BETA,
    lam: float = DEFAULT_LAM_G,
    w_ss: float = DEFAULT_W_SS,
    p_ss: float = DEFAULT_P_SS,
    eps_ss: float = DEFAULT_EPS_SS,
    weight: str = DEFAULT_WEIGHT,
) -> dict:
    return dict(
        mode=mode,
        n0=n0,
        skip=skip,
        beta=beta,
        lam=lam,
        w_ss=w_ss,
        p_ss=p_ss,
        eps_ss=eps_ss,
        weight=weight,
    )


def _merge_ekw(**kw) -> dict:
    base = _ekw()
    base.update({k: v for k, v in kw.items() if k in base or k == "mode"})
    return base


def total_energy(x: np.ndarray, **kw) -> float:
    base = _merge_ekw(**kw)
    return energy_parts_T(x, tangents(x, base["n0"]), **base)["E"]


def energy_T(x: np.ndarray, T: np.ndarray, **kw) -> float:
    return energy_parts_T(x, T, **_merge_ekw(**kw))["E"]


def grad_fd(x: np.ndarray, *, h: float = FD_H, **kw) -> np.ndarray:
    base = _merge_ekw(**kw)
    T0 = tangents(x, base["n0"])
    g = np.zeros_like(x)
    for i in range(len(x)):
        for k in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, k] += h
            xm[i, k] -= h
            g[i, k] = (energy_T(xp, T0, **base) - energy_T(xm, T0, **base)) / (
                2.0 * h
            )
    return g


def drop_dilation(g: np.ndarray, x: np.ndarray) -> np.ndarray:
    num = float(np.sum(g * x))
    den = float(np.sum(x * x))
    if den < 1e-30:
        return g
    return g - (num / den) * x


def search_direction(
    x: np.ndarray,
    g: np.ndarray,
    *,
    n0: int = 0,
    skip: int = DEFAULT_SKIP,
    metric: str = DEFAULT_METRIC,
    sobolev_s: float = DEFAULT_SOBOLEV_S,
    sobolev_lam: float = DEFAULT_SOBOLEV_LAM,
) -> np.ndarray:
    if metric == "fft":
        return sobolev_precond_h(g, lam=sobolev_lam, s=sobolev_s)
    return douglas_search_direction(x, g, n0=n0, skip_adjacent=skip)


def flow_step(
    x: np.ndarray,
    *,
    dt: float = 2e-2,
    metric: str = DEFAULT_METRIC,
    sobolev_s: float = DEFAULT_SOBOLEV_S,
    sobolev_lam: float = DEFAULT_SOBOLEV_LAM,
    pin_scale: bool = True,
    max_backtracks: int = 12,
    **kw,
) -> tuple[np.ndarray, float, float, bool]:
    base = _merge_ekw(**kw)
    rms0 = rms_radius(x)
    E0 = total_energy(x, **base)
    g = grad_fd(x, **base)
    if pin_scale:
        g = drop_dilation(g, x)
    else:
        # Translation gauge only.
        g = g - g.mean(axis=0, keepdims=True)
    delta = search_direction(
        x,
        g,
        n0=base["n0"],
        skip=base["skip"],
        metric=metric,
        sobolev_s=sobolev_s,
        sobolev_lam=sobolev_lam,
    )
    dmax = float(np.max(np.linalg.norm(delta, axis=1)))
    if dmax < 1e-15:
        return x, E0, E0, False
    delta = delta / dmax
    step = dt
    best, E1, accepted = x, E0, False
    for _ in range(max_backtracks):
        trial = x - step * delta
        trial = trial - trial.mean(axis=0, keepdims=True)
        if pin_scale:
            trial = center_and_scale(trial, rms0)
        Et = total_energy(trial, **base)
        if Et < E1:
            best, E1, accepted = trial, Et, True
            break
        step *= 0.5
    return best, E0, E1, accepted


def flow(
    x0: np.ndarray,
    *,
    n_steps: int = 30,
    dt: float = 2e-2,
    metric: str = DEFAULT_METRIC,
    sobolev_s: float = DEFAULT_SOBOLEV_S,
    sobolev_lam: float = DEFAULT_SOBOLEV_LAM,
    pin_scale: bool = True,
    **kw,
) -> tuple[np.ndarray, list[dict]]:
    base = _merge_ekw(**kw)
    x = np.asarray(x0, dtype=float).copy()
    x = x - x.mean(axis=0, keepdims=True)
    if pin_scale:
        x = center_and_scale(x, 1.0)
    hist: list[dict] = []
    for it in range(n_steps + 1):
        parts = energy_parts_T(x, tangents(x, base["n0"]), **base)
        ms = min_seg_distance(x) if base["n0"] == 0 else 0.0
        hist.append(
            {
                "iter": it,
                "E": parts["E"],
                "E_fit": parts["E_fit"],
                "E_G": parts["E_G"],
                "E_ss": parts["E_ss"],
                "k_plus": parts["k_plus_mean"],
                "k_minus": parts["k_minus_mean"],
                "min_seg": ms,
                "aperture": helical_aperture(x),
                "extent": end_extent(x),
                "fit_vert": parts["fit_vert"].copy(),
                "ss_vert": parts["ss_vert"].copy(),
                "x": x.copy(),
            }
        )
        if it == n_steps:
            break
        x, _e0, _e1, ok = flow_step(
            x,
            dt=dt,
            metric=metric,
            sobolev_s=sobolev_s,
            sobolev_lam=sobolev_lam,
            pin_scale=pin_scale,
            **base,
        )
        if not ok:
            break
    return x, hist


def run_probes(*, n: int = 16, n_steps: int = 20) -> None:
    print("lie_dipole_fit_energy probes (E_fit + w_ss E_ss):")
    xc = center_and_scale(circle_seed(n), 1.0)
    # Fit-only on circle (E_ss coincides on one sphere — singularity by design).
    pm = energy_parts_T(
        xc, tangents(xc, 0), mode="monopole", w_ss=0.0, lam=0.0, weight="douglas"
    )
    pd = energy_parts_T(
        xc, tangents(xc, 0), mode="dipole", w_ss=0.0, lam=0.0, weight="douglas"
    )
    print(
        f"  circle fit-only: mono E={pm['E']:.4e}  dip E={pd['E']:.4e} "
        f"|k+|={pd['k_plus_mean']:.3f} |k-|={pd['k_minus_mean']:.3f}"
    )
    assert np.isfinite(pm["E"]) and np.isfinite(pd["E"])

    xs = center_and_scale(stadium_seed(n), 1.0)
    ps = energy_parts_T(xs, tangents(xs, 0), mode="dipole", weight="douglas")
    print(
        f"  stadium: E={ps['E']:.4e} fit={ps['E_fit']:.4e} ss={ps['E_ss']:.4e} "
        f"n+/n-={ps['n_plus']}/{ps['n_minus']} aperture={helical_aperture(xs):.3f}"
    )
    assert ps["n_plus"] > 0 and ps["n_minus"] > 0
    assert ps["E_ss"] > 0.0

    # Ellipse circularize = fit-only (single-comp E_ss fights coalesce).
    xe = center_and_scale(ellipse_seed(n), 1.0)
    _xf, hf = flow(
        xe, mode="dipole", n_steps=n_steps, dt=2e-2, w_ss=0.0, lam=0.0, weight="douglas"
    )
    print(
        f"  ellipse fit-only: E {hf[0]['E']:.4e}→{hf[-1]['E']:.4e} "
        f"steps={len(hf)-1}"
    )
    assert hf[-1]["E"] <= hf[0]["E"] * 1.001

    # Near circles: E_ss barrier opens gap.
    from mobius_knot_energy import two_near_circles, component_gap

    x2, n0 = two_near_circles(10, 1.0, 0.30)
    g0 = component_gap(x2, n0)
    E0 = total_energy(x2, mode="dipole", n0=n0, w_ss=1.0, lam=0.0, weight="douglas")
    accepts = 0
    for _ in range(15):
        x2, _, _, ok = flow_step(
            x2, mode="dipole", n0=n0, dt=2e-2, w_ss=1.0, lam=0.0, weight="douglas"
        )
        if ok:
            accepts += 1
    g1 = component_gap(x2, n0)
    E1 = total_energy(x2, mode="dipole", n0=n0, w_ss=1.0, lam=0.0, weight="douglas")
    print(
        f"  near-circles E_ss: gap {g0:.3f}→{g1:.3f} E {E0:.3e}→{E1:.3e} "
        f"accepts={accepts}"
    )
    assert accepts >= 2
    assert g1 > g0
    assert E1 < E0

    # Stadium: point-leaf E_ss without RMS pin should raise aperture / clearance.
    a0 = helical_aperture(xs)
    ms0 = min_seg_distance(xs)
    _xss, hs = flow(
        xs,
        mode="dipole",
        n_steps=min(12, n_steps),
        dt=3e-2,
        w_ss=1.0,
        lam=0.0,
        pin_scale=False,
    )
    _xg, hg = flow(
        xs,
        mode="dipole",
        n_steps=min(12, n_steps),
        dt=3e-2,
        w_ss=0.0,
        lam=0.25,
        pin_scale=False,
    )
    print(
        f"  stadium open: E_ss ap {a0:.3f}→{hs[-1]['aperture']:.3f} "
        f"min_seg {ms0:.3f}→{hs[-1]['min_seg']:.3f} "
        f"(E {hs[0]['E']:.3e}→{hs[-1]['E']:.3e}); "
        f"G² ap→{hg[-1]['aperture']:.3f} min_seg→{hg[-1]['min_seg']:.3f}"
    )
    assert hs[-1]["min_seg"] > ms0, "E_ss should open self-clearance"
    assert hs[-1]["aperture"] >= hg[-1]["aperture"] * 0.95
    print("OK")


def write_sheet(
    out_dir: str | Path,
    *,
    n: int = 20,
    n_steps: int = 25,
    lam: float = DEFAULT_LAM_G,
    w_ss: float = DEFAULT_W_SS,
    weight: str = DEFAULT_WEIGHT,
    metric: str = DEFAULT_METRIC,
) -> Path:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    makers = [
        ("circle", lambda: circle_seed(n)),
        ("ellipse", lambda: ellipse_seed(n)),
        ("stadium", lambda: stadium_seed(n)),
        ("3_1", lambda: torus_knot_seed(n, 2, 3)),
    ]

    snap_fracs = [0.0, 0.33, 0.66, 1.0]
    ncol = 2 + len(snap_fracs)
    fig = plt.figure(figsize=(14.0, 12.0))
    rows_meta: list[dict] = []

    for row, (name, maker) in enumerate(makers):
        x0 = center_and_scale(maker(), 1.0)
        # Single-comp circularize: drop E_ss on circle/ellipse; keep on coiled.
        w_use = 0.0 if name in ("circle", "ellipse") else w_ss
        print(
            f"  flow {name} n={n} steps={n_steps} w_ss={w_use:g} lam_g={lam:g} …"
        )
        _xm, hm = flow(
            x0,
            mode="monopole",
            n_steps=n_steps,
            lam=lam,
            w_ss=w_use,
            weight=weight,
            metric=metric,
        )
        _xd, hd = flow(
            x0,
            mode="dipole",
            n_steps=n_steps,
            lam=lam,
            w_ss=w_use,
            weight=weight,
            metric=metric,
        )
        meta = {
            "name": name,
            "Em0": hm[0]["E"],
            "Emb": hm[-1]["E"],
            "Ed0": hd[0]["E"],
            "Edb": hd[-1]["E"],
            "fit_d0": hd[0]["E_fit"],
            "fit_db": hd[-1]["E_fit"],
            "ss_d0": hd[0]["E_ss"],
            "ss_db": hd[-1]["E_ss"],
            "ap0": hd[0]["aperture"],
            "ap1": hd[-1]["aperture"],
            "hm": hm,
            "hd": hd,
        }
        rows_meta.append(meta)
        print(
            f"    mono E {meta['Em0']:.3e}→{meta['Emb']:.3e}  "
            f"dip E {meta['Ed0']:.3e}→{meta['Edb']:.3e} "
            f"(fit {meta['fit_d0']:.3e}→{meta['fit_db']:.3e}, "
            f"ss {meta['ss_d0']:.3e}→{meta['ss_db']:.3e}, "
            f"ap {meta['ap0']:.3f}→{meta['ap1']:.3f})"
        )

        ax = fig.add_subplot(len(makers), ncol, row * ncol + 1)
        ax.plot([h["iter"] for h in hm], [h["E"] for h in hm], "C1-", label="mono")
        ax.plot([h["iter"] for h in hd], [h["E"] for h in hd], "C0-", label="dipole")
        ax.plot(
            [h["iter"] for h in hd],
            [h["E_fit"] for h in hd],
            "C0--",
            alpha=0.6,
            label="fit",
        )
        ax.plot(
            [h["iter"] for h in hd],
            [max(w_use, 1e-30) * h["E_ss"] for h in hd],
            "C3:",
            alpha=0.7,
            label="w_ss E_ss",
        )
        ax.set_yscale("log")
        ax.set_title(f"{name} energy", fontsize=8)
        ax.legend(fontsize=6, loc="best")
        ax.tick_params(labelsize=6)
        ax.grid(True, alpha=0.3)

        for col, frac in enumerate(snap_fracs):
            ax = fig.add_subplot(
                len(makers), ncol, row * ncol + 2 + col, projection="3d"
            )
            idx = min(int(frac * (len(hd) - 1)), len(hd) - 1)
            xx = hd[idx]["x"]
            yy = np.vstack([xx, xx[:1]])
            ax.plot(yy[:, 0], yy[:, 1], yy[:, 2], "C0-", lw=1.3)
            parts = energy_parts_T(
                xx,
                tangents(xx, 0),
                mode="dipole",
                lam=lam,
                w_ss=w_use,
                weight=weight,
            )
            kp, km, ns = parts["kp"], parts["km"], parts["n"]
            for i in range(0, len(xx), max(1, len(xx) // 6)):
                if abs(kp[i]) > 1e-6:
                    c = xx[i] + ns[i] / kp[i]
                    ax.scatter(*c, c="C3", s=8, alpha=0.7)
                if abs(km[i]) > 1e-6:
                    c = xx[i] + ns[i] / km[i]
                    ax.scatter(*c, c="C2", s=8, alpha=0.7)
            ax.set_title(
                f"dip t={hd[idx]['iter']}\nE={hd[idx]['E']:.2e}", fontsize=7
            )
            c0 = xx.mean(axis=0)
            r = float(np.max(np.linalg.norm(xx - c0, axis=1))) + 1e-9
            ax.set_xlim(c0[0] - r, c0[0] + r)
            ax.set_ylim(c0[1] - r, c0[1] + r)
            ax.set_zlim(c0[2] - r, c0[2] + r)
            ax.set_box_aspect((1, 1, 1))
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_zticks([])

    fig.suptitle(
        rf"Lie dipole  $E=E_{{\mathrm{{fit}}}}+w_{{\mathrm{{ss}}}}E_{{\mathrm{{ss}}}}$  "
        rf"($w_{{\mathrm{{ss}}}}={w_ss:g}$, $\lambda_G={lam:g}$, $\mu$={weight})",
        fontsize=11,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    png = out / "lie_dipole_fit_sheet.png"
    fig.savefig(png, dpi=130, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {png}")

    fig2, axes = plt.subplots(1, len(rows_meta), figsize=(3.2 * len(rows_meta), 3.0))
    if len(rows_meta) == 1:
        axes = [axes]
    for ax, m in zip(axes, rows_meta):
        hd = m["hd"]
        ax.plot([h["iter"] for h in hd], [h["E_ss"] for h in hd], "C3-", label="E_ss")
        ax.plot([h["iter"] for h in hd], [h["E_fit"] for h in hd], "C0--", label="E_fit")
        ax.set_yscale("log")
        ax.set_title(m["name"], fontsize=9)
        ax.grid(True, alpha=0.3)
        ax.tick_params(labelsize=7)
    axes[0].legend(fontsize=7)
    fig2.suptitle("Dipole E_ss barrier vs fit residual", fontsize=11)
    fig2.tight_layout()
    png2 = out / "lie_dipole_contact_split.png"
    fig2.savefig(png2, dpi=130, bbox_inches="tight")
    plt.close(fig2)
    print(f"wrote {png2}")

    md = out / "README.md"
    lines = [
        "# Lie dipole fit + E_ss opening",
        "",
        r"Locally canal $\Sigma^\pm$; opening drive $E_{ss}=(\varepsilon+|\langle\Sigma,\Sigma\rangle|)^{-p}$.",
        "",
        f"n={n}, steps≤{n_steps}, w_ss={w_ss:g}, λ_G={lam:g}, weight={weight}, metric={metric}.",
        "",
        f"Sheets: [`{png.name}`]({png.name}), [`{png2.name}`]({png2.name})",
        "",
        "| curve | mono E0→end | dip E0→end | fit | E_ss | aperture |",
        "|---|---|---|---|---|---|",
    ]
    for m in rows_meta:
        lines.append(
            f"| {m['name']} | {m['Em0']:.3e}→{m['Emb']:.3e} | "
            f"{m['Ed0']:.3e}→{m['Edb']:.3e} | "
            f"{m['fit_d0']:.3e}→{m['fit_db']:.3e} | "
            f"{m['ss_d0']:.3e}→{m['ss_db']:.3e} | "
            f"{m['ap0']:.3f}→{m['ap1']:.3f} |"
        )
    lines.append("")
    md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {md}")
    return png


def write_stadium_open(
    out_dir: str | Path,
    *,
    n: int = 24,
    n_steps: int = 30,
    w_ss: float = DEFAULT_W_SS,
) -> Path:
    """Stadium kill: E_ss flare vs G²-agreement control."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    x0 = center_and_scale(stadium_seed(n), 1.0)
    a0 = helical_aperture(x0)
    e0 = end_extent(x0)
    ms0 = min_seg_distance(x0)
    print(f"  stadium n={n}: aperture={a0:.4f} extent={e0:.4f} min_seg={ms0:.4f}")

    print("  flow E_ss (w_ss>0, λ_G=0, no RMS pin) …")
    _xs, hs = flow(
        x0,
        mode="dipole",
        n_steps=n_steps,
        w_ss=w_ss,
        lam=0.0,
        weight="douglas",
        pin_scale=False,
    )
    print("  flow G² control (w_ss=0, λ_G=0.25, no RMS pin) …")
    _xg, hg = flow(
        x0,
        mode="dipole",
        n_steps=n_steps,
        w_ss=0.0,
        lam=0.25,
        weight="douglas",
        pin_scale=False,
    )
    print("  flow E_ss + FFT metric …")
    _xf, hf = flow(
        x0,
        mode="dipole",
        n_steps=n_steps,
        w_ss=w_ss,
        lam=0.0,
        weight="douglas",
        metric="fft",
        pin_scale=False,
    )
    print(
        f"  E_ss:  E {hs[0]['E']:.3e}→{hs[-1]['E']:.3e}  "
        f"ap {hs[0]['aperture']:.3f}→{hs[-1]['aperture']:.3f}  "
        f"min_seg {hs[0]['min_seg']:.3f}→{hs[-1]['min_seg']:.3f}"
    )
    print(
        f"  G²:    E {hg[0]['E']:.3e}→{hg[-1]['E']:.3e}  "
        f"ap {hg[0]['aperture']:.3f}→{hg[-1]['aperture']:.3f}  "
        f"min_seg {hg[0]['min_seg']:.3f}→{hg[-1]['min_seg']:.3f}"
    )
    print(
        f"  FFT:   E {hf[0]['E']:.3e}→{hf[-1]['E']:.3e}  "
        f"ap {hf[0]['aperture']:.3f}→{hf[-1]['aperture']:.3f}"
    )

    fig = plt.figure(figsize=(12.5, 8.5))

    ax = fig.add_subplot(2, 3, 1)
    ax.plot([h["iter"] for h in hs], [h["aperture"] for h in hs], "C0-", label="E_ss")
    ax.plot([h["iter"] for h in hg], [h["aperture"] for h in hg], "C1-", label="G²")
    ax.plot([h["iter"] for h in hf], [h["aperture"] for h in hf], "C3--", label="E_ss+FFT")
    ax.set_title("helical aperture", fontsize=9)
    ax.legend(fontsize=7)
    ax.grid(True, alpha=0.3)

    ax = fig.add_subplot(2, 3, 2)
    ax.plot([h["iter"] for h in hs], [h["min_seg"] for h in hs], "C0-", label="E_ss")
    ax.plot([h["iter"] for h in hg], [h["min_seg"] for h in hg], "C1-", label="G²")
    ax.set_title("min segment distance", fontsize=9)
    ax.legend(fontsize=7)
    ax.grid(True, alpha=0.3)

    ax = fig.add_subplot(2, 3, 3)
    ax.plot([h["iter"] for h in hs], [h["E"] for h in hs], "C0-", label="E_ss total")
    ax.plot([h["iter"] for h in hs], [h["E_ss"] for h in hs], "C3:", label="E_ss raw")
    ax.plot([h["iter"] for h in hs], [h["E_fit"] for h in hs], "C0--", label="fit")
    ax.set_yscale("log")
    ax.set_title("E_ss residuals", fontsize=9)
    ax.legend(fontsize=7)
    ax.grid(True, alpha=0.3)

    for col, (title, hist, key) in enumerate(
        [
            ("t=0 ss_vert", hs, "ss_vert"),
            (f"E_ss t={hs[-1]['iter']}", hs, "ss_vert"),
            (f"G² t={hg[-1]['iter']}", hg, "fit_vert"),
        ]
    ):
        ax = fig.add_subplot(2, 3, 4 + col, projection="3d")
        xx = hist[0]["x"] if col == 0 else hist[-1]["x"]
        cv = hist[0][key] if col == 0 else hist[-1][key]
        yy = np.vstack([xx, xx[:1]])
        ax.plot(yy[:, 0], yy[:, 1], yy[:, 2], "k-", lw=0.8, alpha=0.5)
        sc = ax.scatter(
            xx[:, 0], xx[:, 1], xx[:, 2], c=cv, cmap="magma", s=28, depthshade=False
        )
        fig.colorbar(sc, ax=ax, shrink=0.55, pad=0.02)
        ax.set_title(title, fontsize=8)
        c0 = xx.mean(axis=0)
        r = float(np.max(np.linalg.norm(xx - c0, axis=1))) + 1e-9
        ax.set_xlim(c0[0] - r, c0[0] + r)
        ax.set_ylim(c0[1] - r, c0[1] + r)
        ax.set_zlim(c0[2] - r, c0[2] + r)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])

    fig.suptitle(
        rf"Stadium open: $E_{{\mathrm{{ss}}}}$ barrier vs $G^2$ control "
        rf"($w_{{\mathrm{{ss}}}}={w_ss:g}$, n={n})",
        fontsize=11,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    png = out / "lie_dipole_stadium_open.png"
    fig.savefig(png, dpi=130, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {png}")

    md = out / "STADIUM_OPEN.md"
    md.write_text(
        "\n".join(
            [
                "# Stadium opening: E_ss vs G²",
                "",
                f"n={n}, steps≤{n_steps}, w_ss={w_ss:g}.",
                "",
                f"- start: aperture={a0:.4f}, extent={e0:.4f}, min_seg={ms0:.4f}",
                f"- E_ss: aperture {hs[0]['aperture']:.4f}→{hs[-1]['aperture']:.4f}, "
                f"min_seg {hs[0]['min_seg']:.4f}→{hs[-1]['min_seg']:.4f}, "
                f"E {hs[0]['E']:.3e}→{hs[-1]['E']:.3e}",
                f"- G²: aperture {hg[0]['aperture']:.4f}→{hg[-1]['aperture']:.4f}, "
                f"min_seg {hg[0]['min_seg']:.4f}→{hg[-1]['min_seg']:.4f}, "
                f"E {hg[0]['E']:.3e}→{hg[-1]['E']:.3e}",
                f"- E_ss+FFT: aperture {hf[0]['aperture']:.4f}→{hf[-1]['aperture']:.4f}",
                "",
                f"Sheet: [`{png.name}`]({png.name})",
                "",
            ]
        ),
        encoding="utf-8",
    )
    print(f"wrote {md}")
    return png


def main() -> None:
    ap = argparse.ArgumentParser(description="Lie dipole fit + E_ss opening")
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--sheet", action="store_true")
    ap.add_argument("--stadium-open", action="store_true")
    ap.add_argument("--stadium-caps", action="store_true", help="alias of --stadium-open")
    ap.add_argument("--n", type=int, default=0)
    ap.add_argument("--steps", type=int, default=0)
    ap.add_argument("--lam-g", "--lam", type=float, default=DEFAULT_LAM_G, dest="lam_g")
    ap.add_argument("--w-ss", type=float, default=DEFAULT_W_SS, dest="w_ss")
    ap.add_argument(
        "--weight",
        choices=("douglas", "euclidean"),
        default=DEFAULT_WEIGHT,
    )
    ap.add_argument(
        "--metric",
        choices=("douglas", "fft"),
        default=DEFAULT_METRIC,
    )
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()
    out = args.out or str(ROOT / "build/lie_dipole_fit_frames")
    if args.stadium_open or args.stadium_caps:
        n = args.n if args.n > 0 else 24
        steps = args.steps if args.steps > 0 else 30
        write_stadium_open(out, n=n, n_steps=steps, w_ss=float(args.w_ss))
        return
    if args.sheet:
        n = args.n if args.n > 0 else 20
        steps = args.steps if args.steps > 0 else 25
        write_sheet(
            out,
            n=n,
            n_steps=steps,
            lam=float(args.lam_g),
            w_ss=float(args.w_ss),
            weight=args.weight,
            metric=args.metric,
        )
        return
    n = args.n if args.n > 0 else 16
    steps = args.steps if args.steps > 0 else 20
    run_probes(n=n, n_steps=steps)


if __name__ == "__main__":
    main()
