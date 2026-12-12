#!/usr/bin/env python3
"""Darboux stripe on a parent immersion → eliminate chart DoFs → E_eff.

Surface-first (NOT canal):
  Σ --f--> R³,   u: S¹ → Σ,   γ = f∘u
  Along γ, Darboux data vs Weingarten trial (κ1, κ2, φ).
  φ = angle of principal axes of II_f from the curve tangent in T_p M.
  Geodesic stripe ≈ κ_g → 0  ⇔  ambient κ ≈ |κ_n|, with
      κ_n = κ1 cos²φ + κ2 sin²φ.

Canal Frenet-radius elimination is imported only as a diagnostic column.

Genus dictionary (parent trial):
  sphere  — κ1=κ2 (umbilic); unknot / great-circle attractor
  torus   — global (κ1,κ2) + per-vertex φ; trefoil-class stripe
  free    — per-vertex (κ1,κ2,φ) with umbilic + H² + geodesic match

Run:
  python3 scripts/sympy/dupin_stripe_energy.py --probes
  python3 scripts/sympy/dupin_stripe_energy.py --sheet
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from lie_gagliardo_ab import discrete_frenet  # noqa: E402
from lie_rolling_connection import (  # noqa: E402
    center_and_scale,
    discrete_writhe,
    rms_radius,
)
from lie_rolling_willmore import helix_stadium, min_self_distance  # noqa: E402
from mobius_knot_energy import discrete_circle, edge_weights  # noqa: E402

# Canal thickness E_eff — diagnostic only (demoted).
from dupin_effective_energy import (  # noqa: E402
    energy_eff_scalar as canal_eff_scalar,
    anti_parallel_strands,
)

ROOT = Path(__file__).resolve().parents[2]


def ambient_kappa(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    kappa, N = discrete_frenet(x)
    return kappa, N


def kappa_n(k1: np.ndarray, k2: np.ndarray, phi: np.ndarray) -> np.ndarray:
    c = np.cos(phi) ** 2
    s = np.sin(phi) ** 2
    return k1 * c + k2 * s


def chart_energy(
    k1: np.ndarray,
    k2: np.ndarray,
    phi: np.ndarray,
    kappa: np.ndarray,
    w: np.ndarray,
    *,
    w_H: float = 1.0,
    w_umb: float = 1.0,
    w_g: float = 4.0,
    w_phi: float = 0.05,
) -> dict[str, float]:
    """Bulk on the stripe chart — no Frenet radius, no canal balls."""
    kn = kappa_n(k1, k2, phi)
    H = 0.5 * (k1 + k2)
    # Geodesic soft match: κ_n ≈ ±κ  (κ_g² ≈ κ² − κ_n² when |κ_n|≤κ).
    geo = (np.abs(kn) - kappa) ** 2
    umb = (k1 - k2) ** 2
    will = H ** 2
    dphi = np.roll(phi, -1) - phi
    dphi = (dphi + np.pi) % (2.0 * np.pi) - np.pi
    fair = dphi ** 2
    Em = float(np.sum(w * will))
    Eu = float(np.sum(w * umb))
    Eg = float(np.sum(w * geo))
    Ef = float(np.sum(w * fair))
    total = w_H * Em + w_umb * Eu + w_g * Eg + w_phi * Ef
    return {
        "total": total,
        "willmore_H": Em,
        "umbilic": Eu,
        "geo": Eg,
        "phi_fair": Ef,
        "kn_rms": float(np.sqrt(np.mean(kn ** 2))),
        "umb_rms": float(np.sqrt(np.mean(umb))),
    }


def _pack_free(k1: np.ndarray, k2: np.ndarray, phi: np.ndarray) -> np.ndarray:
    return np.concatenate([k1, k2, phi])


def _unpack_free(z: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    return z[:n].copy(), z[n : 2 * n].copy(), z[2 * n :].copy()


def eliminate_free(
    kappa: np.ndarray,
    w: np.ndarray,
    *,
    seed_phi: float = 0.3,
    **ekw,
) -> tuple[dict[str, float], np.ndarray, np.ndarray, np.ndarray]:
    """Per-vertex (κ1,κ2,φ) Galerkin chart; minimize chart_energy."""
    n = len(kappa)
    k1 = kappa.copy()
    k2 = kappa.copy()
    phi = np.full(n, seed_phi)

    def obj(z: np.ndarray) -> float:
        a, b, p = _unpack_free(z, n)
        return chart_energy(a, b, p, kappa, w, **ekw)["total"]

    z0 = _pack_free(k1, k2, phi)
    res = minimize(obj, z0, method="L-BFGS-B", options={"maxiter": 200})
    a, b, p = _unpack_free(res.x, n)
    return chart_energy(a, b, p, kappa, w, **ekw), a, b, p


def eliminate_sphere(
    kappa: np.ndarray,
    w: np.ndarray,
    *,
    w_H: float = 1.0,
    **_extra,
) -> tuple[dict[str, float], np.ndarray, np.ndarray, np.ndarray]:
    """Sphere parent: umbilic κ1=κ2=H with hard geodesic H=κ (great-circle match).

    Then E_eff = w_H Σ w κ² — Willmore of the sphere that carries γ as a geodesic.
    φ is irrelevant on an umbilic surface.
    """
    n = len(kappa)
    H = kappa.copy()
    k1 = H.copy()
    k2 = H.copy()
    phi = np.zeros(n)
    e = chart_energy(
        k1, k2, phi, kappa, w, w_H=w_H, w_umb=0.0, w_g=0.0, w_phi=0.0
    )
    return e, k1, k2, phi


def eliminate_torus(
    kappa: np.ndarray,
    w: np.ndarray,
    *,
    seed_phi: float = 0.4,
    **ekw,
) -> tuple[dict[str, float], np.ndarray, np.ndarray, np.ndarray]:
    """Torus trial: global (κ1,κ2) + per-vertex φ."""
    n = len(kappa)
    # z = [K1, K2, φ_0…φ_{n-1}]
    z0 = np.concatenate(
        [
            np.array([float(np.mean(kappa)), float(np.mean(kappa) * 0.5)]),
            np.full(n, seed_phi),
        ]
    )

    def obj(z: np.ndarray) -> float:
        k1 = np.full(n, z[0])
        k2 = np.full(n, z[1])
        phi = z[2:]
        return chart_energy(k1, k2, phi, kappa, w, **ekw)["total"]

    res = minimize(obj, z0, method="L-BFGS-B", options={"maxiter": 300})
    k1 = np.full(n, res.x[0])
    k2 = np.full(n, res.x[1])
    phi = res.x[2:].copy()
    e = chart_energy(k1, k2, phi, kappa, w, **ekw)
    e["K1"] = float(res.x[0])
    e["K2"] = float(res.x[1])
    return e, k1, k2, phi


ELIMINATORS = {
    "sphere": eliminate_sphere,
    "torus": eliminate_torus,
    "free": eliminate_free,
}


def energy_eff(
    x: np.ndarray,
    *,
    mode: str = "sphere",
    **ekw,
) -> dict[str, float]:
    """E_eff after eliminating Weingarten chart DoFs (Darboux stripe)."""
    kappa, _N = ambient_kappa(x)
    w = edge_weights(x)
    elim = ELIMINATORS[mode]
    e, k1, k2, phi = elim(kappa, w, **ekw)
    out = {
        "total": float(e["total"]),
        "willmore_H": float(e["willmore_H"]),
        "umbilic": float(e.get("umbilic", 0.0)),
        "geo": float(e["geo"]),
        "phi_fair": float(e.get("phi_fair", 0.0)),
        "kappa_rms": float(np.sqrt(np.mean(kappa ** 2))),
        "phi_std": float(np.std(phi)),
        "k1_mean": float(np.mean(k1)),
        "k2_mean": float(np.mean(k2)),
        "mode": mode,
    }
    if "K1" in e:
        out["K1"] = e["K1"]
        out["K2"] = e["K2"]
    return out


def energy_eff_scalar(x: np.ndarray, **kw) -> float:
    return energy_eff(x, **kw)["total"]


def diagnostics(x: np.ndarray, *, mode: str = "sphere") -> dict[str, float]:
    e = energy_eff(x, mode=mode)
    return {
        "E_eff": e["total"],
        "E_sphere": energy_eff_scalar(x, mode="sphere"),
        "E_torus": energy_eff_scalar(x, mode="torus"),
        "canal_diag": canal_eff_scalar(x),
        "Wr2": float(discrete_writhe(x) ** 2),
        "self": min_self_distance(x),
        "kappa_rms": e["kappa_rms"],
        "phi_std": e["phi_std"],
    }


def grad_eff_fd(
    x: np.ndarray, *, h: float = 1e-5, mode: str = "sphere", **ekw
) -> np.ndarray:
    g = np.zeros_like(x)
    for i in range(len(x)):
        for k in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, k] += h
            xm[i, k] -= h
            g[i, k] = (
                energy_eff_scalar(xp, mode=mode, **ekw)
                - energy_eff_scalar(xm, mode=mode, **ekw)
            ) / (2.0 * h)
    return g


def flow_step(
    x: np.ndarray,
    *,
    dt: float = 0.15,
    mode: str = "sphere",
    max_bt: int = 12,
    **ekw,
) -> tuple[np.ndarray, float, float, bool]:
    rms0 = rms_radius(x)
    E0 = energy_eff_scalar(x, mode=mode, **ekw)
    g = grad_eff_fd(x, mode=mode, **ekw)
    num = float(np.sum(g * x))
    den = float(np.sum(x * x))
    if den > 1e-30:
        g = g - (num / den) * x
    dmax = float(np.max(np.linalg.norm(g, axis=1)))
    if dmax < 1e-15:
        return x, E0, E0, False
    delta = g / dmax
    step = dt
    best, E1, ok = x, E0, False
    for _ in range(max_bt):
        trial = center_and_scale(x - step * delta, rms0)
        Et = energy_eff_scalar(trial, mode=mode, **ekw)
        if Et < E1 - 1e-14:
            best, E1, ok = trial, Et, True
            break
        step *= 0.5
    return best, E0, E1, ok


def probe_sphere_circle() -> None:
    x = center_and_scale(discrete_circle(48, 1.0), 1.0)
    e = energy_eff(x, mode="sphere")
    d = diagnostics(x, mode="sphere")
    print(
        f"  circle/sphere: E={e['total']:.4e} geo={e['geo']:.4e} "
        f"H~{e['k1_mean']:.4f} κ_rms={e['kappa_rms']:.4f} "
        f"canal_diag={d['canal_diag']:.4e}"
    )
    assert np.isfinite(e["total"])
    assert e["geo"] < 1e-12
    assert abs(e["k1_mean"] - e["kappa_rms"]) < 1e-9


def probe_sphere_beats_stadium() -> None:
    circ = center_and_scale(discrete_circle(40, 1.0), 1.0)
    stad = center_and_scale(
        helix_stadium(n_helix=12, n_cap=5, turns=2.5, length=1.8, r=0.24), 1.0
    )
    Ec = energy_eff_scalar(circ, mode="sphere")
    Es = energy_eff_scalar(stad, mode="sphere")
    Et = energy_eff_scalar(stad, mode="torus")
    print(
        f"  circle vs stadium: E_sphere {Ec:.4e} vs {Es:.4e} "
        f"(torus-trial on stadium {Et:.4e})"
    )
    assert Es > Ec * 1.05


def probe_antiparallel_shape_not_gap() -> None:
    """Stripe E_eff tracks bend/shape; gap repulsion is canal diagnostic only."""
    rows = []
    for g in (0.8, 0.4, 0.2):
        x = center_and_scale(anti_parallel_strands(14, length=2.0, gap=g), 1.0)
        d = diagnostics(x, mode="sphere")
        rows.append((g, d))
    print("  anti-parallel (stripe vs canal diagnostic):")
    for g, d in rows:
        print(
            f"    gap={g:.2f}  E_sphere={d['E_sphere']:.4e}  "
            f"canal={d['canal_diag']:.4e}  Wr2={d['Wr2']:.4e}  self={d['self']:.4f}"
        )
    # Canal diagnostic must rise as strands close; stripe need not (no canal state).
    assert rows[-1][1]["canal_diag"] > rows[0][1]["canal_diag"] * 1.05


def probe_stadium_flow() -> None:
    seed = center_and_scale(
        helix_stadium(n_helix=12, n_cap=5, turns=2.5, length=1.8, r=0.24), 1.0
    )
    d0 = diagnostics(seed, mode="sphere")
    x = seed.copy()
    acc = 0
    for _ in range(12):
        x, _, _, ok = flow_step(x, dt=0.2, mode="sphere")
        acc += int(ok)
    d1 = diagnostics(x, mode="sphere")
    print(
        f"  stadium sphere-flow E {d0['E_sphere']:.4e}→{d1['E_sphere']:.4e}  "
        f"κ_rms {d0['kappa_rms']:.4f}→{d1['kappa_rms']:.4f}  "
        f"accepts={acc}"
    )
    assert acc >= 2
    assert d1["E_sphere"] < d0["E_sphere"] * 0.999


def probe_torus_phi_freedom() -> None:
    """φ from the curvature frame is a real DoF — not canal-locked to 0.

    Synthetic: fixed principals (κ1,κ2)=(2,0), target κ≡1. Then κ_n=2cos²φ,
    so φ=π/4 gives κ_n=1 (geo match) while φ=0 gives κ_n=2 (geo residual).
    """
    n = 24
    kappa = np.ones(n)
    w = np.ones(n)
    k1 = np.full(n, 2.0)
    k2 = np.full(n, 0.0)

    def obj(phi: np.ndarray) -> float:
        return chart_energy(k1, k2, phi, kappa, w, w_phi=0.0)["total"]

    phi0 = np.zeros(n)
    res = minimize(obj, np.full(n, 0.1), method="L-BFGS-B", options={"maxiter": 100})
    e_star = obj(res.x)
    e_locked = obj(phi0)
    mean_abs = float(np.mean(np.abs(res.x)))
    print(
        f"  φ-DoF synthetic: E(φ*)={e_star:.4e} vs E(φ=0)={e_locked:.4e} "
        f"mean|φ*|={mean_abs:.4f} (expect ~π/4)"
    )
    assert e_star < e_locked * 0.6
    assert abs(mean_abs - 0.25 * np.pi) < 0.05  # ~π/4, not canal-locked 0


def run_probes() -> None:
    print("dupin_stripe_energy probes (Darboux / surface-first):")
    probe_sphere_circle()
    probe_sphere_beats_stadium()
    probe_antiparallel_shape_not_gap()
    probe_torus_phi_freedom()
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
    for _ in range(10):
        stad, _, _, _ = flow_step(stad, dt=0.2, mode="sphere")
    configs.append(("stadium sphere-flow", stad))

    n = len(configs)
    fig = plt.figure(figsize=(3.3 * n, 7.2))
    lines = [
        "# dupin_stripe_frames",
        "",
        "Darboux stripe on parent trial (sphere / torus). Canal E_eff diagnostic only.",
        "State: (κ1,κ2,φ) Weingarten chart; geodesic match κ_n≈κ. No Frenet-canal r*.",
        "",
        "| name | E_sphere | E_torus | canal_diag | Wr2 | self | κ_rms |",
        "|---|---|---|---|---|---|---|",
    ]
    for k, (name, x) in enumerate(configs):
        d = diagnostics(x, mode="sphere")
        lines.append(
            f"| {name} | {d['E_sphere']:.4e} | {d['E_torus']:.4e} | "
            f"{d['canal_diag']:.4e} | {d['Wr2']:.4e} | {d['self']:.4f} | "
            f"{d['kappa_rms']:.4f} |"
        )
        ax = fig.add_subplot(2, n, k + 1, projection="3d")
        xx = np.vstack([x, x[:1]])
        ax.plot(xx[:, 0], xx[:, 1], xx[:, 2], "k-", lw=1.2)
        # Draw a local principal angle hint: T and rotated in approx normal plane.
        kappa, N = ambient_kappa(x)
        _, _, _, phi = eliminate_torus(kappa, edge_weights(x))
        # Tangent estimates
        T = np.roll(x, -1, 0) - x
        Tn = np.linalg.norm(T, axis=1, keepdims=True)
        T = T / np.maximum(Tn, 1e-15)
        for i in range(0, len(x), max(1, len(x) // 8)):
            # g ≈ N×T proxy in ambient (illustration only)
            gdir = np.cross(N[i], T[i])
            gn = float(np.linalg.norm(gdir))
            if gn < 1e-12:
                continue
            gdir /= gn
            e1 = np.cos(phi[i]) * T[i] + np.sin(phi[i]) * gdir
            p0, p1 = x[i], x[i] + 0.25 * e1
            ax.plot([p0[0], p1[0]], [p0[1], p1[1]], [p0[2], p1[2]], "C1-", lw=1.0)
        ax.set_title(
            f"{name}\nEs={d['E_sphere']:.2e} Et={d['E_torus']:.2e}", fontsize=8
        )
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
            [d["E_sphere"], d["E_torus"], d["canal_diag"]],
            color=["C0", "C2", "C3"],
        )
        ax2.set_xticks([0, 1, 2], ["sphere", "torus", "canal"], fontsize=7)
        ax2.set_yscale("log")
        ax2.set_title("E_eff / diagnostic", fontsize=8)

    fig.suptitle(
        "Darboux stripe E_eff (surface-first); canal column = demoted diagnostic",
        fontsize=11,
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
    ap.add_argument(
        "--mode",
        default="sphere",
        choices=sorted(ELIMINATORS.keys()),
        help="parent trial for scalar E_eff / flow",
    )
    args = ap.parse_args()
    if args.sheet:
        out = args.out or str(ROOT / "build/dupin_stripe_frames")
        write_sheet(out)
        return
    run_probes()


if __name__ == "__main__":
    main()
