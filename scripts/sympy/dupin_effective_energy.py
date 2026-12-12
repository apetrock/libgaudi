#!/usr/bin/env python3
"""Bulk (γ ⊂ M_h) → eliminate local thickness → E_eff (not assuming TP/Wr²).

Hypothesis (see plan / knot_project_descend):
  - True parent is some high-genus M ∈ ℳ_g; Dupin is a Galerkin *trial* chart.
  - Canal / curvature-sphere radius r along γ is *thickness*, not the parent.
  - Bulk energy (no curve–curve TP or Wr² terms):
        E_bulk = w_M Σ w_i / r_i^p     (Willmore-style canal proxy)
               + w_g E_geo(γ)          (elastic κ² on the polyline)
               + tube embeddedness: balls B(x_i + r_i N_i, r_i) disjoint
  - Eliminate r → E_eff(γ) = E_bulk(r*(γ), γ).

TP and Wr² appear only as *diagnostic baselines* (known failure modes).

Run:
  python3 scripts/sympy/dupin_effective_energy.py --probes
  python3 scripts/sympy/dupin_effective_energy.py --sheet
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import numpy as np

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from lie_gagliardo_ab import discrete_frenet  # noqa: E402
from lie_rolling_connection import (  # noqa: E402
    center_and_scale,
    discrete_writhe,
    rms_radius,
    sobolev_precond,
)
from lie_rolling_willmore import helix_stadium, min_self_distance  # noqa: E402
from mobius_knot_energy import discrete_circle, edge_weights  # noqa: E402

EPS = 1e-14
ROOT = Path(__file__).resolve().parents[2]


def _ring(i: int, j: int, n: int) -> int:
    return min((i - j) % n, (j - i) % n)


def elastic_kappa2(x: np.ndarray) -> float:
    kappa, _ = discrete_frenet(x)
    w = edge_weights(x)
    return float(np.sum(w * kappa ** 2))


def inv_R_tp_diag(x: np.ndarray, N: np.ndarray, *, skip: int = 2) -> np.ndarray:
    """Diagnostic only: classical per-vertex max 1/R_TP."""
    n = len(x)
    out = np.zeros(n)
    for i in range(n):
        best = 0.0
        for j in range(n):
            if _ring(i, j, n) <= skip:
                continue
            dp = x[j] - x[i]
            d2 = float(np.dot(dp, dp))
            if d2 < 1e-30:
                continue
            tp = 2.0 * abs(float(np.dot(N[i], dp))) / d2
            best = max(best, tp)
        out[i] = best
    return out


def energy_tp_diag(x: np.ndarray, *, skip: int = 2, p: float = 2.0) -> float:
    """Diagnostic TP-style density — baseline only."""
    _, N = discrete_frenet(x)
    w = edge_weights(x)
    inv = inv_R_tp_diag(x, N, skip=skip)
    return float(np.sum(w * inv ** p))


def max_r_pair(
    x_i: np.ndarray, N_i: np.ndarray, x_j: np.ndarray, N_j: np.ndarray
) -> float:
    """Largest equal radius r≥0 s.t. |c_i(r)-c_j(r)| ≥ 2r with c=x+r N."""
    d = x_i - x_j
    n = N_i - N_j
    a = float(np.dot(n, n) - 4.0)
    b = 2.0 * float(np.dot(d, n))
    c = float(np.dot(d, d))
    if c < 0:
        return 0.0
    if abs(a) < 1e-14:
        if abs(b) < 1e-14:
            return np.inf if c >= 0 else 0.0
        if b >= 0:
            return np.inf
        return max(0.0, -c / b)
    disc = b * b - 4.0 * a * c
    if disc < 0:
        return np.inf if a > 0 and c >= 0 else 0.0
    s = np.sqrt(disc)
    r1 = (-b - s) / (2.0 * a)
    r2 = (-b + s) / (2.0 * a)
    lo, hi = (r1, r2) if r1 < r2 else (r2, r1)
    if a < 0:
        return max(0.0, hi) if hi > 0 else 0.0
    candidates = [r for r in (lo, hi) if r > 1e-14]
    if not candidates:
        return np.inf
    return float(min(candidates))


def thickness_clearance(x: np.ndarray, N: np.ndarray, *, skip: int = 2) -> np.ndarray:
    """Per-vertex max equal-r packing radius from non-adjacent pairs."""
    n = len(x)
    clr = np.full(n, np.inf)
    for i in range(n):
        for j in range(i + 1, n):
            if _ring(i, j, n) <= skip:
                continue
            rij = max_r_pair(x[i], N[i], x[j], N[j])
            clr[i] = min(clr[i], rij)
            clr[j] = min(clr[j], rij)
    clr[~np.isfinite(clr)] = 1e6
    return clr


def r_star(
    x: np.ndarray, *, skip: int = 2, kappa_floor: float = 1e-4
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Eliminate local thickness: r* = min(1/|κ|, clearance)."""
    kappa, N = discrete_frenet(x, kappa_floor=kappa_floor)
    bend = 1.0 / np.maximum(np.abs(kappa), kappa_floor)
    clr = thickness_clearance(x, N, skip=skip)
    r = np.minimum(bend, clr)
    r = np.maximum(r, 1e-8)
    return r, kappa, N


def energy_bulk_willmore_r(r: np.ndarray, w: np.ndarray, *, p: float = 1.0) -> float:
    return float(np.sum(w / np.maximum(r, 1e-8) ** p))


def energy_eff(
    x: np.ndarray,
    *,
    w_M: float = 1.0,
    w_g: float = 0.25,
    p: float = 1.0,
    skip: int = 2,
) -> dict[str, float]:
    """E_eff after r* elimination + geodesic (elastic) term."""
    w = edge_weights(x)
    r, kappa, _N = r_star(x, skip=skip)
    Em = energy_bulk_willmore_r(r, w, p=p)
    Eg = elastic_kappa2(x)
    total = w_M * Em + w_g * Eg
    return {
        "total": float(total),
        "willmore_r": float(Em),
        "geo": float(Eg),
        "r_mean": float(np.mean(r)),
        "r_min": float(np.min(r)),
        "kappa_rms": float(np.sqrt(np.mean(kappa ** 2))),
    }


def energy_eff_scalar(x: np.ndarray, **kw) -> float:
    return energy_eff(x, **kw)["total"]


def diagnostics(x: np.ndarray) -> dict[str, float]:
    return {
        "E_eff": energy_eff_scalar(x),
        "TP_diag": energy_tp_diag(x),
        "Wr2": float(discrete_writhe(x) ** 2),
        "self": min_self_distance(x),
        "elastic": elastic_kappa2(x),
    }


def grad_eff_fd(x: np.ndarray, *, h: float = 1e-5, **ekw) -> np.ndarray:
    g = np.zeros_like(x)
    for i in range(len(x)):
        for k in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, k] += h
            xm[i, k] -= h
            g[i, k] = (energy_eff_scalar(xp, **ekw) - energy_eff_scalar(xm, **ekw)) / (
                2.0 * h
            )
    return g


def flow_step(
    x: np.ndarray,
    *,
    dt: float = 0.15,
    sobolev_lam: float = 0.0,
    max_bt: int = 12,
    **ekw,
) -> tuple[np.ndarray, float, float, bool]:
    """Plain Armijo on E_eff; sobolev_lam=0 default (no fractional MG)."""
    rms0 = rms_radius(x)
    E0 = energy_eff_scalar(x, **ekw)
    g = grad_eff_fd(x, **ekw)
    num = float(np.sum(g * x))
    den = float(np.sum(x * x))
    if den > 1e-30:
        g = g - (num / den) * x
    if sobolev_lam > 0.0:
        g = sobolev_precond(g, lam=sobolev_lam)
    dmax = float(np.max(np.linalg.norm(g, axis=1)))
    if dmax < 1e-15:
        return x, E0, E0, False
    delta = g / dmax
    step = dt
    best, E1, ok = x, E0, False
    for _ in range(max_bt):
        trial = center_and_scale(x - step * delta, rms0)
        Et = energy_eff_scalar(trial, **ekw)
        if Et < E1 - 1e-14:
            best, E1, ok = trial, Et, True
            break
        step *= 0.5
    return best, E0, E1, ok


def anti_parallel_strands(
    n: int = 12, length: float = 2.0, gap: float = 0.25
) -> np.ndarray:
    """Closed thin loop with two anti-parallel long edges at separation `gap`."""
    z = np.linspace(-0.5 * length, 0.5 * length, n)
    a = np.stack([np.zeros(n), np.full(n, -0.5 * gap), z], 1)
    b = np.stack([np.zeros(n), np.full(n, 0.5 * gap), z[::-1]], 1)
    cap0 = np.array([[0.0, 0.0, 0.5 * length]])
    cap1 = np.array([[0.0, 0.0, -0.5 * length]])
    return np.vstack([a, cap0, b, cap1])


def probe_circle_finite() -> None:
    x = center_and_scale(discrete_circle(48, 1.0), 1.0)
    e = energy_eff(x)
    d = diagnostics(x)
    print(
        f"  circle: E_eff={e['total']:.4e} willmore_r={e['willmore_r']:.4e} "
        f"r*={e['r_mean']:.4f} TP_diag={d['TP_diag']:.4e} Wr2={d['Wr2']:.4e}"
    )
    assert np.isfinite(e["total"])
    assert e["r_mean"] > 0.1


def probe_antiparallel_repels() -> None:
    gaps = [0.8, 0.4, 0.2]
    rows = []
    for g in gaps:
        x = center_and_scale(anti_parallel_strands(14, length=2.0, gap=g), 1.0)
        rows.append((g, diagnostics(x)))
    print("  anti-parallel gaps → E_eff / TP_diag / Wr2:")
    for g, d in rows:
        print(
            f"    gap={g:.2f}  E_eff={d['E_eff']:.4e}  "
            f"TP={d['TP_diag']:.4e}  Wr2={d['Wr2']:.4e}  self={d['self']:.4f}"
        )
    assert rows[-1][1]["E_eff"] > rows[0][1]["E_eff"] * 1.05


def probe_stadium_flow() -> None:
    seed = center_and_scale(
        helix_stadium(n_helix=12, n_cap=5, turns=2.5, length=1.8, r=0.24), 1.0
    )
    d0 = diagnostics(seed)
    x = seed.copy()
    acc = 0
    for _ in range(16):
        x, _, _, ok = flow_step(x, dt=0.2, sobolev_lam=0.0, w_M=1.0, w_g=0.35)
        acc += int(ok)
    d1 = diagnostics(x)
    print(
        f"  stadium E_eff {d0['E_eff']:.4e}→{d1['E_eff']:.4e}  "
        f"self {d0['self']:.4f}→{d1['self']:.4f}  "
        f"Wr2 {d0['Wr2']:.4e}→{d1['Wr2']:.4e}  "
        f"TP {d0['TP_diag']:.4e}→{d1['TP_diag']:.4e}  accepts={acc}"
    )
    assert acc >= 3
    assert d1["E_eff"] < d0["E_eff"] * 0.995


def probe_rstar_identity() -> None:
    """r* = min(1/|κ|, clearance) componentwise (circle is clearance-bound)."""
    x = center_and_scale(discrete_circle(32, 1.0), 1.0)
    kappa, N = discrete_frenet(x)
    bend = 1.0 / np.maximum(np.abs(kappa), 1e-4)
    clr = thickness_clearance(x, N)
    r, _, _ = r_star(x)
    expect = np.minimum(bend, clr)
    err = float(np.max(np.abs(r - expect)))
    n_clr = int(np.sum(clr < bend - 1e-9))
    print(
        f"  circle r*=min(1/|κ|,clr): max|Δ|={err:.3e} mean r*={np.mean(r):.4f} "
        f"(clr-bound verts={n_clr}/{len(x)})"
    )
    assert err < 1e-9
    assert n_clr == len(x)  # discrete circle packs tighter than osculating radius


def run_probes() -> None:
    print("dupin_effective_energy probes:")
    probe_rstar_identity()
    probe_circle_finite()
    probe_antiparallel_repels()
    probe_stadium_flow()
    print("OK")


def write_sheet(out_dir: str) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out_dir, exist_ok=True)

    configs: list[tuple[str, np.ndarray]] = [
        ("circle", center_and_scale(discrete_circle(48, 1.0), 1.0)),
        (
            "anti-par g=0.6",
            center_and_scale(anti_parallel_strands(14, gap=0.6), 1.0),
        ),
        (
            "anti-par g=0.25",
            center_and_scale(anti_parallel_strands(14, gap=0.25), 1.0),
        ),
        (
            "stadium",
            center_and_scale(
                helix_stadium(n_helix=12, n_cap=5, turns=2.5, length=1.8, r=0.24),
                1.0,
            ),
        ),
    ]
    stad = configs[-1][1].copy()
    for _ in range(12):
        stad, _, _, _ = flow_step(stad, dt=0.2, sobolev_lam=0.0, w_M=1.0, w_g=0.35)
    configs.append(("stadium E_eff flow", stad))

    n = len(configs)
    fig = plt.figure(figsize=(3.3 * n, 7.0))
    lines = [
        "# dupin_eff_energy_frames",
        "",
        "E_eff from bulk thickness elimination (Dupin = Galerkin trial later).",
        "TP / Wr² are diagnostics only.",
        "",
        "| name | E_eff | TP_diag | Wr2 | self | r*_mean |",
        "|---|---|---|---|---|---|",
    ]
    for k, (name, x) in enumerate(configs):
        d = diagnostics(x)
        r, _, N = r_star(x)
        c = x + r[:, None] * N
        lines.append(
            f"| {name} | {d['E_eff']:.4e} | {d['TP_diag']:.4e} | "
            f"{d['Wr2']:.4e} | {d['self']:.4f} | {float(np.mean(r)):.4f} |"
        )
        ax = fig.add_subplot(2, n, k + 1, projection="3d")
        xx = np.vstack([x, x[:1]])
        ax.plot(xx[:, 0], xx[:, 1], xx[:, 2], "k-", lw=1.2)
        ax.scatter(c[:, 0], c[:, 1], c[:, 2], c="C0", s=8, alpha=0.5)
        ax.set_title(f"{name}\nE={d['E_eff']:.2e}", fontsize=8)
        m = 1.2 * max(1e-3, float(np.max(np.abs(x))))
        ax.set_xlim(-m, m)
        ax.set_ylim(-m, m)
        ax.set_zlim(-m, m)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])

        ax2 = fig.add_subplot(2, n, n + k + 1)
        ax2.bar(
            [0, 1, 2],
            [d["E_eff"], d["TP_diag"], max(d["Wr2"], 1e-16)],
            color=["C0", "C1", "C2"],
        )
        ax2.set_xticks([0, 1, 2], ["E_eff", "TP", "Wr2"], fontsize=7)
        ax2.set_yscale("log")
        ax2.set_title("diagnostics", fontsize=8)

    fig.suptitle(
        "Bulk thickness elimination → E_eff (TP/Wr² diagnostic only)", fontsize=11
    )
    sheet = os.path.join(out_dir, "contact_sheet.png")
    fig.savefig(sheet, dpi=130, bbox_inches="tight")
    plt.close(fig)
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
        out = args.out or str(ROOT / "build/dupin_eff_energy_frames")
        write_sheet(out)
        return
    run_probes()


if __name__ == "__main__":
    main()
