#!/usr/bin/env python3
"""Kernel readout of the joint Darboux bulk — is there a knot energy on γ?

Framing: same unknot / stripe-on-M_g inquiry. Do not assume TP or Wr².
Measure E_eff(γ) from the joint bulk and split channels by ablation:

  E = w_M Willmore(M) + w_g κ_g²(γ|M) + w_e embed(M)

Proxy: bootstrap strip from γ, optional short M-relax, freeze M → read E on
that (M,γ). Scans:

  (B) anti-parallel gap → repulsive signature?
  (C) Fourier modes / stadium vs circle → low-order signature?

TP / Wr² overlay diagnostics only.

Run:
  python3 scripts/sympy/darboux_joint_kernel.py --kernel
  python3 scripts/sympy/darboux_joint_kernel.py --sheet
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

from darboux_joint_energy import (  # noqa: E402
    StripMesh,
    bootstrap_strip,
    energy_joint,
    joint_step,
)
from dupin_effective_energy import anti_parallel_strands, energy_tp_diag  # noqa: E402
from lie_gagliardo_ab import discrete_frenet  # noqa: E402
from lie_rolling_connection import (  # noqa: E402
    center_and_scale,
    discrete_writhe,
    rms_radius,
)
from lie_rolling_willmore import helix_stadium, min_self_distance  # noqa: E402
from mobius_knot_energy import discrete_circle  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]

# Ablation packs: name → (w_M, w_g, w_e)
ABLATIONS: dict[str, tuple[float, float, float]] = {
    "all": (1.0, 0.5, 0.25),
    "no_embed": (1.0, 0.5, 0.0),
    "no_willmore": (0.0, 0.5, 0.25),
    "no_geo": (1.0, 0.0, 0.25),
}


def relax_mesh(mesh: StripMesh, n_steps: int, **ekw) -> StripMesh:
    for _ in range(n_steps):
        mesh, _, _, ok = joint_step(mesh, dt=0.08, **ekw)
        if not ok:
            break
    return mesh


def eff_from_gamma(
    gamma: np.ndarray,
    *,
    m: int = 3,
    half_width: float = 0.15,
    relax: int = 0,
    w_M: float = 1.0,
    w_g: float = 0.5,
    w_e: float = 0.25,
) -> dict[str, float]:
    """E_eff proxy: bootstrap M(γ), optional short joint relax, evaluate bulk."""
    mesh = bootstrap_strip(gamma, m=m, half_width=half_width)
    ekw = dict(w_M=w_M, w_g=w_g, w_e=w_e)
    if relax > 0:
        mesh = relax_mesh(mesh, relax, **ekw)
    e = energy_joint(mesh, **ekw)
    g = mesh.stripe()
    return {
        "E_eff": e["total"],
        "willmore": e["willmore"],
        "geo": e["geo"],
        "embed": e["embed"],
        "TP_diag": energy_tp_diag(g),
        "Wr2": float(discrete_writhe(g) ** 2),
        "self": min_self_distance(g),
    }


def fourier_circle(n: int, mode: int, amp: float) -> np.ndarray:
    """Unit circle + radial Fourier bump (low-order probe)."""
    base = discrete_circle(n, 1.0)
    th = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    # Radial normal in the plane
    N = base / np.maximum(np.linalg.norm(base, axis=1, keepdims=True), 1e-15)
    return center_and_scale(base + amp * np.sin(mode * th)[:, None] * N, 1.0)


def gap_scan(
    *, relax: int = 0, gaps: tuple[float, ...] = (0.8, 0.5, 0.35, 0.22)
) -> dict[str, list[dict[str, float]]]:
    out: dict[str, list[dict[str, float]]] = {}
    for name, (w_M, w_g, w_e) in ABLATIONS.items():
        rows = []
        for gap in gaps:
            gamma = center_and_scale(
                anti_parallel_strands(10, length=2.0, gap=gap), 1.0
            )
            d = eff_from_gamma(
                gamma, relax=relax, w_M=w_M, w_g=w_g, w_e=w_e, half_width=0.12
            )
            d["gap"] = gap
            rows.append(d)
        out[name] = rows
    return out


def mode_scan(
    *, relax: int = 0, amps: tuple[float, ...] = (0.0, 0.08, 0.16, 0.24)
) -> dict[str, list[dict[str, float]]]:
    """n=2 Fourier on a circle — low-order channel probe."""
    out: dict[str, list[dict[str, float]]] = {}
    for name, (w_M, w_g, w_e) in ABLATIONS.items():
        rows = []
        for amp in amps:
            gamma = fourier_circle(24, mode=2, amp=amp)
            d = eff_from_gamma(
                gamma, relax=relax, w_M=w_M, w_g=w_g, w_e=w_e, half_width=0.18
            )
            d["amp"] = amp
            rows.append(d)
        out[name] = rows
    return out


def stadium_vs_circle(*, relax: int = 0) -> dict[str, dict[str, float]]:
    circ = center_and_scale(discrete_circle(20, 1.0), 1.0)
    stad = center_and_scale(
        helix_stadium(n_helix=8, n_cap=4, turns=2.0, length=1.6, r=0.28), 1.0
    )
    out: dict[str, dict[str, float]] = {}
    for name, (w_M, w_g, w_e) in ABLATIONS.items():
        ec = eff_from_gamma(circ, relax=relax, w_M=w_M, w_g=w_g, w_e=w_e)
        es = eff_from_gamma(
            stad, relax=relax, w_M=w_M, w_g=w_g, w_e=w_e, half_width=0.18
        )
        out[name] = {
            "E_circle": ec["E_eff"],
            "E_stadium": es["E_eff"],
            "ratio": es["E_eff"] / max(ec["E_eff"], 1e-30),
            "Wr2_stadium": es["Wr2"],
            "TP_stadium": es["TP_diag"],
        }
    return out


def rises_with_gap(rows: list[dict[str, float]], key: str = "E_eff") -> bool:
    return rows[-1][key] > rows[0][key] * 1.05


def rises_with_amp(rows: list[dict[str, float]], key: str = "E_eff") -> bool:
    return rows[-1][key] > rows[0][key] * 1.05


def verdict_table(
    gap: dict[str, list[dict[str, float]]],
    mode: dict[str, list[dict[str, float]]],
    stad: dict[str, dict[str, float]],
) -> list[str]:
    lines = [
        "## Ablation verdict",
        "",
        "| ablation | repulsive (gap↑E) | low-order (mode↑E) | stadium/circle |",
        "|---|---|---|---|",
    ]
    for name in ABLATIONS:
        rep = rises_with_gap(gap[name])
        low = rises_with_amp(mode[name])
        ratio = stad[name]["ratio"]
        lines.append(
            f"| {name} | {'yes' if rep else 'no'} | "
            f"{'yes' if low else 'no'} | {ratio:.2f}× |"
        )
    lines += [
        "",
        "Reading:",
        "- If `no_embed` loses gap rise → repulsion was sheet embed, not Willmore-derived.",
        "- If `all` / `no_embed` raise E on Fourier/stadium → low-order channel in Willmore/geo.",
        "- TP / Wr² columns are diagnostics only.",
    ]
    return lines


def run_kernel(*, relax: int = 0) -> dict:
    print(f"darboux_joint_kernel readout (relax={relax}):")
    gap = gap_scan(relax=relax)
    print("  gap scan (E_eff):")
    for name, rows in gap.items():
        xs = ", ".join(f"{r['gap']:.2f}:{r['E_eff']:.3e}" for r in rows)
        flag = "REP" if rises_with_gap(rows) else "flat"
        print(f"    {name:12s} [{flag}] {xs}")

    mode = mode_scan(relax=relax)
    print("  Fourier n=2 mode scan (E_eff):")
    for name, rows in mode.items():
        xs = ", ".join(f"{r['amp']:.2f}:{r['E_eff']:.3e}" for r in rows)
        flag = "LOW" if rises_with_amp(rows) else "flat"
        print(f"    {name:12s} [{flag}] {xs}")

    stad = stadium_vs_circle(relax=relax)
    print("  stadium / circle:")
    for name, d in stad.items():
        print(
            f"    {name:12s}  {d['ratio']:.2f}×  "
            f"(Wr2={d['Wr2_stadium']:.3e} TP={d['TP_stadium']:.3e})"
        )

    # Soft asserts: document behavior; hard-require embed channel for repulsion
    assert rises_with_gap(gap["all"]) or rises_with_gap(gap["no_willmore"])
    # Low-order: stadium should beat circle under full weights
    assert stad["all"]["ratio"] > 1.05
    print("OK")
    return {"gap": gap, "mode": mode, "stad": stad}


def write_sheet(out_dir: str, *, relax: int = 0) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out_dir, exist_ok=True)
    data = run_kernel(relax=relax)
    gap, mode, stad = data["gap"], data["mode"], data["stad"]

    fig, axes = plt.subplots(2, 2, figsize=(11, 8))

    ax = axes[0, 0]
    for name, rows in gap.items():
        ax.plot(
            [r["gap"] for r in rows],
            [r["E_eff"] for r in rows],
            "o-",
            label=name,
        )
    # Overlay TP on 'all' geometry
    ax2 = ax.twinx()
    ax2.plot(
        [r["gap"] for r in gap["all"]],
        [r["TP_diag"] for r in gap["all"]],
        "k--",
        alpha=0.5,
        label="TP_diag",
    )
    ax2.plot(
        [r["gap"] for r in gap["all"]],
        [max(r["Wr2"], 1e-16) for r in gap["all"]],
        ":",
        color="0.4",
        alpha=0.7,
        label="Wr2",
    )
    ax.set_xlabel("gap")
    ax.set_ylabel("E_eff")
    ax.set_yscale("log")
    ax.set_title("Repulsion scan (anti-parallel)")
    ax.invert_xaxis()
    ax.legend(fontsize=7, loc="upper left")
    ax2.legend(fontsize=7, loc="upper right")

    ax = axes[0, 1]
    for name, rows in mode.items():
        ax.plot(
            [r["amp"] for r in rows],
            [r["E_eff"] for r in rows],
            "o-",
            label=name,
        )
    ax.set_xlabel("Fourier n=2 amplitude")
    ax.set_ylabel("E_eff")
    ax.set_yscale("log")
    ax.set_title("Low-order scan (circle + mode)")
    ax.legend(fontsize=7)

    ax = axes[1, 0]
    names = list(ABLATIONS.keys())
    ratios = [stad[n]["ratio"] for n in names]
    ax.bar(names, ratios, color=["C0", "C1", "C2", "C3"])
    ax.axhline(1.0, color="k", lw=0.8)
    ax.set_ylabel("E_stadium / E_circle")
    ax.set_title("Stadium vs circle")
    ax.tick_params(axis="x", labelsize=8)

    ax = axes[1, 1]
    ax.axis("off")
    verdict = "\n".join(verdict_table(gap, mode, stad))
    ax.text(0.02, 0.98, verdict, va="top", family="monospace", fontsize=8)

    fig.suptitle(
        "Joint Darboux kernel readout — ablation of Willmore / κ_g / embed",
        fontsize=12,
    )
    sheet = os.path.join(out_dir, "contact_sheet.png")
    fig.tight_layout()
    fig.savefig(sheet, dpi=130, bbox_inches="tight")
    plt.close(fig)

    readme = [
        "# darboux_joint_kernel_frames",
        "",
        "E_eff proxy from joint bulk (bootstrap M ± short relax).",
        "Ablations isolate repulsive vs low-order channels.",
        "TP / Wr² = diagnostics only.",
        "",
        *verdict_table(gap, mode, stad),
        "",
        "## Gap E_eff (all)",
        "| gap | E_eff | embed | willmore | geo | TP | Wr2 |",
        "|---|---|---|---|---|---|---|",
    ]
    for r in gap["all"]:
        readme.append(
            f"| {r['gap']:.2f} | {r['E_eff']:.4e} | {r['embed']:.4e} | "
            f"{r['willmore']:.4e} | {r['geo']:.4e} | {r['TP_diag']:.4e} | "
            f"{r['Wr2']:.4e} |"
        )
    open(os.path.join(out_dir, "README.md"), "w").write("\n".join(readme) + "\n")
    print(f"  wrote {sheet}")
    return sheet


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--kernel", action="store_true")
    ap.add_argument("--sheet", action="store_true")
    ap.add_argument("--relax", type=int, default=0)
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    if args.sheet:
        out = args.out or str(ROOT / "build/darboux_joint_kernel_frames")
        write_sheet(out, relax=args.relax)
        return
    run_kernel(relax=args.relax)


if __name__ == "__main__":
    main()
