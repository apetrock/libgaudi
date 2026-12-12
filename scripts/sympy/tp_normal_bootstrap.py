#!/usr/bin/env python3
"""Raw TP → N_i = ±Ĝ_i bootstrap; A/B gradient + circle null.

Pass 1: G = ∇ E_TP (raw chord-normal TP, λ=0).
  N_i = ± Ĝ_{i,⊥} when ‖G_i‖ > τ; else fitted n*_i, oriented outgoing.
Pass 2: E_N with frozen N; also E_TP with frozen n*=N for ΔE.
Circle null: outgoing N only, ΔE_TP ≈ 0.

Run:
  python3 scripts/sympy/tp_normal_bootstrap.py --probes
  python3 scripts/sympy/tp_normal_bootstrap.py --sheet --out build/tp_normal_bootstrap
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
    bishop_frame_closed,
    circle_seed,
    figure_eight_seed,
    stadium_seed,
    torus_knot_seed,
)
from lie_tp_chord_energy import (  # noqa: E402
    contact_pair_skip,
    contact_weight,
    edge_weights,
    fit_vertex_spheres,
    lie_tp_G,
    lie_tp_chord_energy_T,
    lie_tp_chord_grad_fd,
    pair_skip,
    pair_weight,
    tangents,
    tp_kappa,
)

DEFAULT_P = 6.0
DEFAULT_SKIP = 2
FD_H = 1e-6
G_FLOOR = 1e-12
G_BOOT_TAU = 1e-6  # below this ‖G_i‖ → use fitted n*
KAPPA_FLOOR = 1e-8


def _safe_unit(v: np.ndarray, eps: float = 1e-15) -> np.ndarray:
    n = float(np.linalg.norm(v))
    if n < eps:
        return np.zeros_like(v)
    return v / n


def drop_dilation(g: np.ndarray, x: np.ndarray) -> np.ndarray:
    num = float(np.sum(g * x))
    den = float(np.sum(x * x))
    if den < 1e-30:
        return g
    return g - (num / den) * x


def project_normal_to_T(N: np.ndarray, T: np.ndarray) -> np.ndarray:
    out = np.zeros_like(N)
    for i in range(len(N)):
        v = N[i] - float(np.dot(N[i], T[i])) * T[i]
        out[i] = _safe_unit(v)
        if float(np.linalg.norm(out[i])) < 1e-15:
            helper = np.array([0.0, 0.0, 1.0])
            if abs(float(np.dot(T[i], helper))) > 0.9:
                helper = np.array([0.0, 1.0, 0.0])
            out[i] = _safe_unit(np.cross(T[i], helper))
    return out


def radial_unit(x: np.ndarray) -> np.ndarray:
    c = x.mean(axis=0)
    r = np.zeros_like(x)
    for i in range(len(x)):
        r[i] = _safe_unit(x[i] - c)
    return r


def orient_outgoing(N: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Flip global polarity so Σ N·r̂ ≥ 0 (outgoing from centroid)."""
    r = radial_unit(x)
    if float(np.sum(N * r)) < 0.0:
        return -N
    return N


def strip_tangent(G: np.ndarray, T: np.ndarray) -> np.ndarray:
    out = np.zeros_like(G)
    for i in range(len(G)):
        out[i] = G[i] - float(np.dot(G[i], T[i])) * T[i]
    return out


def mean_alignment(G: np.ndarray, N: np.ndarray) -> float:
    nums = []
    for i in range(len(G)):
        gn = float(np.linalg.norm(G[i]))
        if gn < G_FLOOR:
            continue
        nums.append(abs(float(np.dot(G[i], N[i]))) / gn)
    if not nums:
        return float("nan")
    return float(np.mean(nums))


def mean_normal_frac(G: np.ndarray, T: np.ndarray) -> float:
    nums = []
    for i in range(len(G)):
        gn = float(np.linalg.norm(G[i]))
        if gn < G_FLOOR:
            continue
        gp = G[i] - float(np.dot(G[i], T[i])) * T[i]
        nums.append(float(np.linalg.norm(gp)) / gn)
    if not nums:
        return float("nan")
    return float(np.mean(nums))


def grad_norm_rms(G: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.sum(G * G, axis=1))))


def mean_outgoing(N: np.ndarray, x: np.ndarray) -> float:
    r = radial_unit(x)
    return float(np.mean([float(np.dot(N[i], r[i])) for i in range(len(N))]))


def bootstrap_N(
    x: np.ndarray,
    G: np.ndarray,
    T: np.ndarray,
    e1_ref: np.ndarray,
    *,
    tau: float = G_BOOT_TAU,
    skip: int = DEFAULT_SKIP,
) -> tuple[np.ndarray, int, int]:
    """N_i = ±Ĝ_{i,⊥} if ‖G_i‖>τ else ±n*_i. Prefer outgoing; tie-break vs e1.

    Returns (N, global_sign, n_from_fit).
    """
    k_star, n_star, _W = fit_vertex_spheres(x, T, skip_adjacent=skip)
    del k_star
    N = np.zeros_like(G)
    n_fit = 0
    for i in range(len(G)):
        gi = G[i] - float(np.dot(G[i], T[i])) * T[i]
        if float(np.linalg.norm(gi)) > tau:
            N[i] = _safe_unit(gi)
        else:
            N[i] = _safe_unit(n_star[i])
            n_fit += 1
            if float(np.linalg.norm(N[i])) < 1e-15:
                N[i] = e1_ref[i].copy()
    N = project_normal_to_T(N, T)
    # Outgoing first (circle null); if radial score ~0 (non-planar knot),
    # fall back to Bishop e1 agreement.
    r = radial_unit(x)
    rad_score = float(np.sum(N * r))
    e1_score = float(np.sum(N * e1_ref))
    if abs(rad_score) >= abs(e1_score):
        sign = 1 if rad_score >= 0.0 else -1
    else:
        sign = 1 if e1_score >= 0.0 else -1
    return sign * N, sign, n_fit


def energy_N_channel(
    x: np.ndarray,
    N: np.ndarray,
    *,
    p: float = DEFAULT_P,
    eps: float = 1e-6,
    skip: int = DEFAULT_SKIP,
) -> float:
    n = len(x)
    e = 0.0
    for i in range(n):
        for j in range(n):
            ring = min((i - j) % n, (j - i) % n)
            if ring <= skip:
                continue
            d = x[j] - x[i]
            r2 = float(np.dot(d, d))
            c = float(np.dot(N[i], d))
            e += (c * c) / (r2 ** (0.5 * p) + eps)
    return 0.5 * e


def grad_N_channel_fd(
    x: np.ndarray,
    N: np.ndarray,
    *,
    p: float = DEFAULT_P,
    eps: float = 1e-6,
    skip: int = DEFAULT_SKIP,
    h: float = FD_H,
) -> np.ndarray:
    g = np.zeros_like(x)
    for i in range(len(x)):
        for k in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, k] += h
            xm[i, k] -= h
            g[i, k] = (
                energy_N_channel(xp, N, p=p, eps=eps, skip=skip)
                - energy_N_channel(xm, N, p=p, eps=eps, skip=skip)
            ) / (2.0 * h)
    return g


def lie_tp_energy_frozen_N(
    x: np.ndarray,
    T: np.ndarray,
    N: np.ndarray,
    k_star: np.ndarray,
    *,
    skip: int = DEFAULT_SKIP,
    beta: float = 4.0,
    lam: float = 0.0,
) -> float:
    """E_TP with prescribed (k*, N) instead of refitting n*."""
    n = len(x)
    w = edge_weights(x, 0)
    E_tp = 0.0
    E_g = 0.0
    for s in range(n):
        for t in range(n):
            if pair_skip(s, t, n, skip, 0):
                continue
            d = x[t] - x[s]
            d2 = float(np.dot(d, d))
            ww = pair_weight(d2, w[s], w[t], beta)
            kap = tp_kappa(T[s], d)
            E_tp += ww * kap * kap
            if lam != 0.0 and not contact_pair_skip(s, t, n, skip, 0):
                G = lie_tp_G(float(k_star[s]), float(k_star[t]), N[s], N[t], d)
                E_g += contact_weight(d2, w[s], w[t]) * G * G
    return float(E_tp + lam * E_g)


def sphere_center_side(n_i: np.ndarray, k_i: float, N_i: np.ndarray) -> float:
    """(c − x)·N with c = x + n/κ. Negative ⇒ interior side of N."""
    if abs(k_i) < KAPPA_FLOOR:
        return float(np.dot(n_i, N_i))
    return float(np.dot(n_i / k_i, N_i))


def sphere_polarity_data(
    x: np.ndarray,
    T: np.ndarray,
    N: np.ndarray,
    *,
    skip: int = DEFAULT_SKIP,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, int, int]:
    """Agree = center on interior (−N) side of bootstrapped N.

    With outgoing N on a circle, osculating centers sit inward ⇒ all agree.
    """
    k_star, n_star, W = fit_vertex_spheres(x, T, skip_adjacent=skip)
    agree_mask = np.zeros(len(x), dtype=bool)
    counted = 0
    agree = 0
    for i in range(len(x)):
        if W[i] < 1e-30 or abs(float(k_star[i])) < KAPPA_FLOOR:
            continue
        counted += 1
        ok = sphere_center_side(n_star[i], float(k_star[i]), N[i]) <= 0.0
        agree_mask[i] = ok
        if ok:
            agree += 1
    frac = float(agree) / counted if counted else 0.0
    return k_star, n_star, agree_mask, frac, agree, counted


def flip_disagreeing_sphere_normals(
    n_star: np.ndarray, k_star: np.ndarray, N: np.ndarray
) -> tuple[np.ndarray, np.ndarray, int]:
    """Reflect wrong-side (+N) sphere centers through γ: n → −n (κ fixed)."""
    n2 = n_star.copy()
    k2 = k_star.copy()
    flipped = 0
    for i in range(len(N)):
        if abs(float(k2[i])) < KAPPA_FLOOR:
            # No reliable center; align n with −N (interior).
            if float(np.dot(n2[i], N[i])) > 0.0:
                n2[i] = -n2[i]
                flipped += 1
            continue
        if sphere_center_side(n2[i], float(k2[i]), N[i]) > 0.0:
            n2[i] = -n2[i]
            flipped += 1
    return n2, k2, flipped


def polarity_penalty(
    n_star: np.ndarray, k_star: np.ndarray, N: np.ndarray
) -> float:
    """Σ max(0, (c−x)·N)² — cost of centers on the +N side."""
    pen = 0.0
    for i in range(len(N)):
        if abs(float(k_star[i])) < KAPPA_FLOOR:
            continue
        s = sphere_center_side(n_star[i], float(k_star[i]), N[i])
        if s > 0.0:
            pen += s * s
    return float(pen)


def measure_curve(
    name: str,
    x: np.ndarray,
    *,
    skip: int = DEFAULT_SKIP,
    beta: float = 4.0,
    p_N: float = DEFAULT_P,
    return_fields: bool = False,
) -> dict:
    x = np.asarray(x, dtype=float)
    T, e1, _e2 = bishop_frame_closed(x)
    G0 = lie_tp_chord_grad_fd(
        x, skip_adjacent=skip, beta=beta, lam=0.0, h=FD_H
    )
    G0 = drop_dilation(G0, x)
    G0p = strip_tangent(G0, T)

    N, sign, n_fit = bootstrap_N(x, G0, T, e1, skip=skip)
    N = project_normal_to_T(N, T)
    N = orient_outgoing(N, x) if name == "circle" else N
    # Recompute sign after forced outgoing on circle.
    if name == "circle":
        sign = 1 if float(np.sum(N * e1)) >= 0.0 else -1

    k_star, n_star, agree_mask, pol_frac, pol_agree, pol_n = sphere_polarity_data(
        x, T, N, skip=skip
    )
    n_flip_v, k_flip_v, n_flip = flip_disagreeing_sphere_normals(n_star, k_star, N)

    E_tp = float(
        lie_tp_chord_energy_T(
            x, tangents(x), skip_adjacent=skip, beta=beta, lam=0.0
        )
    )
    E_tp_frozen = lie_tp_energy_frozen_N(
        x, T, N, k_star, skip=skip, beta=beta, lam=0.0
    )
    # λ=0 ⇒ E_tp depends only on κ(x,T), so freeze is exact identity.
    # Use λ>0 for a real ΔE check on the contact residual with frozen N.
    k_fit, n_fit_v, _W = fit_vertex_spheres(x, T, skip_adjacent=skip)
    # Sign-align natural n* to N so polarity alone is not a false ΔE.
    n_nat = n_fit_v.copy()
    for i in range(len(n_nat)):
        if float(np.dot(n_nat[i], N[i])) < 0.0:
            n_nat[i] = -n_nat[i]
    E_tp_G_nat = lie_tp_energy_frozen_N(
        x, T, n_nat, k_fit, skip=skip, beta=beta, lam=0.25
    )
    E_tp_G_boot = lie_tp_energy_frozen_N(
        x, T, N, k_fit, skip=skip, beta=beta, lam=0.25
    )
    dE = E_tp_G_boot - E_tp_G_nat
    dE_rel = abs(dE) / (abs(E_tp_G_nat) + 1e-30)

    # Polarity-filter A/B: natural fit vs wrong-side centers flipped to −N.
    E_pol_nat = lie_tp_energy_frozen_N(
        x, T, n_star, k_star, skip=skip, beta=beta, lam=0.25
    )
    E_pol_flip = lie_tp_energy_frozen_N(
        x, T, n_flip_v, k_flip_v, skip=skip, beta=beta, lam=0.25
    )
    pen_nat = polarity_penalty(n_star, k_star, N)
    pen_flip = polarity_penalty(n_flip_v, k_flip_v, N)
    dE_pol = E_pol_flip - E_pol_nat
    dE_pol_rel = abs(dE_pol) / (abs(E_pol_nat) + 1e-30)

    e1_out = orient_outgoing(e1.copy(), x)
    E_N_before = float(energy_N_channel(x, e1_out, p=p_N, skip=skip))
    E_N_after = float(energy_N_channel(x, N, p=p_N, skip=skip))
    dE_N = E_N_after - E_N_before
    dE_N_rel = abs(dE_N) / (abs(E_N_before) + 1e-30)

    G1 = grad_N_channel_fd(x, N, p=p_N, skip=skip, h=FD_H)
    G1 = drop_dilation(G1, x)
    G1p = strip_tangent(G1, T)

    out = {
        "name": name,
        "n": len(x),
        "sign": sign,
        "n_fit": n_fit,
        "E_tp": E_tp,
        "E_tp_frozen": E_tp_frozen,
        "E_tp_G_nat": E_tp_G_nat,
        "E_tp_G_boot": E_tp_G_boot,
        "dE": dE,
        "dE_rel": dE_rel,
        "E_pol_nat": E_pol_nat,
        "E_pol_flip": E_pol_flip,
        "dE_pol": dE_pol,
        "dE_pol_rel": dE_pol_rel,
        "pen_nat": pen_nat,
        "pen_flip": pen_flip,
        "E_N_before": E_N_before,
        "E_N_after": E_N_after,
        "dE_N": dE_N,
        "dE_N_rel": dE_N_rel,
        "rms_G0": grad_norm_rms(G0),
        "rms_G1": grad_norm_rms(G1),
        "normal_frac0": mean_normal_frac(G0, T),
        "align_G0_bishop": mean_alignment(G0p, e1),
        "align_G0_N": mean_alignment(G0p, N),
        "align_G1_N": mean_alignment(G1p, N),
        "outgoing": mean_outgoing(N, x),
        "polarity_frac": pol_frac,
        "polarity_agree": pol_agree,
        "polarity_n": pol_n,
        "n_flip": n_flip,
    }
    if return_fields:
        out["_x"] = x
        out["_T"] = T
        out["_e1"] = e1
        out["_N"] = N
        out["_G0p"] = G0p
        out["_G1p"] = G1p
        out["_k_star"] = k_star
        out["_n_star"] = n_star
        out["_n_flip"] = n_flip_v
        out["_agree"] = agree_mask
    return out


def _fmt_row(m: dict) -> str:
    a0 = m["align_G0_N"]
    a0s = f"{a0:.3f}" if a0 == a0 else "  nan"
    a1 = m["align_G1_N"]
    a1s = f"{a1:.3f}" if a1 == a1 else "  nan"
    return (
        f"{m['name']:10s}  n={m['n']:2d}  sign={m['sign']:+d}  "
        f"fit={m['n_fit']:2d}  ‖G0‖={m['rms_G0']:.3e}  "
        f"out={m['outgoing']:+.3f}  dE_rel={m['dE_rel']:.2e}  "
        f"dE_pol={m['dE_pol_rel']:.2e}  pen={m['pen_nat']:.2e}→{m['pen_flip']:.2e}  "
        f"G⊥·N={a0s}  G1⊥·N={a1s}  "
        f"in={m['polarity_agree']}/{m['polarity_n']} "
        f"({m['polarity_frac']:.2f})  flip={m['n_flip']}"
    )


def run_probes(*, n: int = 20) -> list[dict]:
    curves = [
        ("circle", circle_seed(n)),
        ("stadium", stadium_seed(n)),
        ("3_1", torus_knot_seed(n, 2, 3)),
    ]
    rows: list[dict] = []
    print("tp_normal_bootstrap A/B (Ĝ / n* outgoing fallback):")
    for name, x in curves:
        m = measure_curve(name, x)
        rows.append(m)
        print(" ", _fmt_row(m))

    by = {str(r["name"]): r for r in rows}
    ci, st, tr = by["circle"], by["stadium"], by["3_1"]

    # Circle null: outgoing N, inward osculating centers, energy unchanged.
    assert float(ci["outgoing"]) > 0.95, "circle N must be outgoing"
    assert int(ci["n_fit"]) == int(ci["n"]), "circle should use n* fallback (‖G‖~0)"
    assert float(ci["dE_rel"]) < 1e-10, "circle ΔE_TP(G) should be ~0 after freeze"
    assert float(ci["dE_N_rel"]) < 1e-6, "circle E_N(e1)≈E_N(N) when both outgoing"
    assert float(ci["polarity_frac"]) > 0.95, "circle spheres should all sit interior (−N)"
    assert int(ci["n_flip"]) == 0, "circle needs no polarity flips"
    assert float(ci["pen_nat"]) < 1e-12 and float(ci["pen_flip"]) < 1e-12
    assert float(ci["dE_pol_rel"]) < 1e-10, "circle polarity filter is a no-op"

    assert float(st["rms_G0"]) > 1e2 * float(ci["rms_G0"])
    assert float(tr["rms_G0"]) > 1e2 * float(ci["rms_G0"])
    aN = float(tr["align_G0_N"])
    if aN == aN and int(tr["n_fit"]) < int(tr["n"]):
        assert aN > 0.9, "knot Ĝ vertices should align with N"
    assert float(tr["align_G1_N"]) > 0.85
    # After flip, wrong-side penalty must vanish.
    assert float(st["pen_flip"]) < 1e-12
    assert float(tr["pen_flip"]) < 1e-12
    print("OK")
    return rows


def _set_equal_3d(ax, pts: np.ndarray) -> None:
    c = pts.mean(axis=0)
    r = float(np.max(np.linalg.norm(pts - c, axis=1))) + 1e-9
    ax.set_xlim(c[0] - r, c[0] + r)
    ax.set_ylim(c[1] - r, c[1] + r)
    ax.set_zlim(c[2] - r, c[2] + r)
    ax.set_box_aspect((1, 1, 1))
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_zticks([])


def _plot_curve(ax, x: np.ndarray, color: str = "C3", lw: float = 1.4) -> None:
    yy = np.vstack([x, x[:1]])
    ax.plot(yy[:, 0], yy[:, 1], yy[:, 2], color=color, lw=lw)


def _plot_quivers(
    ax,
    x: np.ndarray,
    V: np.ndarray,
    *,
    color: str,
    scale: float,
    stride: int = 1,
    alpha: float = 0.85,
) -> None:
    for i in range(0, len(x), stride):
        v = V[i]
        vn = float(np.linalg.norm(v))
        if vn < 1e-15:
            continue
        d = (scale / max(vn, 1e-30)) * v
        p = x[i]
        q = p + d
        ax.plot(
            [p[0], q[0]],
            [p[1], q[1]],
            [p[2], q[2]],
            color=color,
            lw=0.9,
            alpha=alpha,
        )


def _quiver_scale(V: np.ndarray, x: np.ndarray, frac: float = 0.18) -> float:
    c = x.mean(axis=0)
    R = float(np.mean(np.linalg.norm(x - c, axis=1))) + 1e-9
    norms = np.linalg.norm(V, axis=1)
    m = float(np.median(norms[norms > G_FLOOR])) if np.any(norms > G_FLOOR) else 1.0
    if m < 1e-30:
        m = 1.0
    return frac * R / m


def write_sheet(out_dir: str | Path, *, n: int = 24) -> Path:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    makers = [
        ("circle", lambda: circle_seed(n)),
        ("stadium", lambda: stadium_seed(n)),
        ("3_1", lambda: torus_knot_seed(n, 2, 3)),
        ("4_1", lambda: figure_eight_seed(n)),
    ]
    rows: list[dict] = []
    fields: list[dict] = []
    for name, maker in makers:
        m = measure_curve(name, maker(), return_fields=True)
        rows.append({k: v for k, v in m.items() if not str(k).startswith("_")})
        fields.append(m)
        print(" ", _fmt_row(rows[-1]))

    fig = plt.figure(figsize=(11.5, 12.0))
    for row, m in enumerate(fields):
        x = m["_x"]
        e1 = m["_e1"]
        N = m["_N"]
        G0p = m["_G0p"]
        G1p = m["_G1p"]
        k_star = m["_k_star"]
        n_star = m["_n_star"]
        agree = m["_agree"]
        stride = max(1, len(x) // 16)
        sG = _quiver_scale(G0p, x)
        sN = _quiver_scale(N, x, frac=0.22)
        sG1 = _quiver_scale(G1p, x)

        # Col A — before: Bishop e1 + G_⊥
        ax = fig.add_subplot(4, 3, 3 * row + 1, projection="3d")
        _plot_curve(ax, x)
        _plot_quivers(ax, x, e1, color="0.55", scale=sN, stride=stride, alpha=0.55)
        if float(m["rms_G0"]) > 10 * G_BOOT_TAU:
            _plot_quivers(ax, x, G0p, color="C3", scale=sG, stride=stride)
        a_be = m["align_G0_bishop"]
        a_bes = f"{a_be:.2f}" if a_be == a_be else "nan"
        ax.set_title(
            f"{m['name']} before\n‖G0‖={m['rms_G0']:.2e}  G⊥·e1={a_bes}",
            fontsize=7,
        )
        _set_equal_3d(ax, x)

        # Col B — after: N + G'_⊥ (omit G' when TP-critical: ΔE=0 is the story)
        ax = fig.add_subplot(4, 3, 3 * row + 2, projection="3d")
        _plot_curve(ax, x)
        _plot_quivers(ax, x, N, color="C0", scale=sN, stride=stride)
        tp_critical = float(m["rms_G0"]) <= 10 * G_BOOT_TAU
        if (not tp_critical) and float(m["rms_G1"]) > 10 * G_BOOT_TAU:
            _plot_quivers(ax, x, G1p, color="C2", scale=sG1, stride=stride)
        a1 = m["align_G1_N"]
        a1s = f"{a1:.2f}" if a1 == a1 else "nan"
        ax.set_title(
            f"after N (fit={m['n_fit']}/{m['n']})\n"
            f"out={m['outgoing']:+.2f}  dE_rel={m['dE_rel']:.1e}  G1·N={a1s}",
            fontsize=7,
        )
        _set_equal_3d(ax, x)

        # Col C — TP sphere sticks agree/disagree
        ax = fig.add_subplot(4, 3, 3 * row + 3, projection="3d")
        _plot_curve(ax, x, color="0.4", lw=1.0)
        c = x.mean(axis=0)
        R = float(np.mean(np.linalg.norm(x - c, axis=1))) + 1e-9
        stick = 0.2 * R
        for i in range(len(x)):
            if abs(float(k_star[i])) < KAPPA_FLOOR:
                continue
            direction = _safe_unit(n_star[i] / float(k_star[i]))
            if float(np.linalg.norm(direction)) < 1e-15:
                direction = n_star[i]
            q = x[i] + stick * direction
            col = "C0" if agree[i] else "C3"
            ax.plot(
                [x[i, 0], q[0]],
                [x[i, 1], q[1]],
                [x[i, 2], q[2]],
                color=col,
                lw=1.0,
                alpha=0.9,
            )
        ax.set_title(
            f"TP spheres (−N=in)\n"
            f"in={m['polarity_agree']}/{m['polarity_n']} ({m['polarity_frac']:.2f})  "
            f"flip={m['n_flip']}  pen={m['pen_nat']:.1e}→{m['pen_flip']:.1e}",
            fontsize=7,
        )
        _set_equal_3d(ax, x)

    fig.suptitle(
        "TP bootstrap A/B — gray/blue=N, red=G⊥, green=G'⊥; "
        "sphere sticks C0=interior(−N) C3=flip(+N)",
        fontsize=10,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    png = out / "tp_normal_bootstrap_ab_sheet.png"
    fig.savefig(png, dpi=130, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {png}")

    md = out / "tp_normal_bootstrap_README.md"
    lines = [
        "# TP normal bootstrap A/B",
        "",
        "Pass 1: raw TP (λ=0) → $G$. "
        "$N_i=\\pm\\widehat{G}_{i,\\perp}$ if $\\|G_i\\|>\\tau$, else fitted $n^\\star_i$ "
        "(outgoing on the circle).",
        "Pass 2: frozen-$N$ channel $E_N$; polarity filter flips centers with $(c-x)\\cdot N>0$ "
        "to the interior (−N) side.",
        "",
        f"Sheet: [`{png.name}`]({png.name})",
        "",
        "| curve | n | fit | ‖G0‖ | out | dE_rel | dE_pol | pen→ | G⊥·e1 | G1⊥·N | interior | flip |",
        "|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---|---:|",
    ]
    for m in rows:
        def _f(v: float) -> str:
            return f"{v:.3f}" if v == v else "nan"

        lines.append(
            f"| {m['name']} | {m['n']} | {m['n_fit']}/{m['n']} | "
            f"{m['rms_G0']:.3e} | {m['outgoing']:+.3f} | "
            f"{m['dE_rel']:.2e} | {m['dE_pol_rel']:.2e} | "
            f"{m['pen_nat']:.1e}→{m['pen_flip']:.1e} | "
            f"{_f(float(m['align_G0_bishop']))} | "
            f"{_f(float(m['align_G1_N']))} | "
            f"{m['polarity_agree']}/{m['polarity_n']} ({m['polarity_frac']:.2f}) | "
            f"{m['n_flip']} |"
        )
    lines.append("")
    md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {md}")
    return png


def main() -> None:
    ap = argparse.ArgumentParser(description="TP → N=±Ĝ bootstrap A/B")
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--sheet", action="store_true")
    ap.add_argument("--n", type=int, default=0, help="samples (0 → probe 20 / sheet 24)")
    ap.add_argument(
        "--out",
        type=str,
        default="",
        help="sheet output dir (default build/tp_normal_bootstrap)",
    )
    args = ap.parse_args()
    if args.sheet:
        n = args.n if args.n > 0 else 24
        out = args.out or str(ROOT / "build/tp_normal_bootstrap")
        write_sheet(out, n=n)
        return
    n = args.n if args.n > 0 else 20
    run_probes(n=n)


if __name__ == "__main__":
    main()
