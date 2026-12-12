#!/usr/bin/env python3
"""Dense (N²-prep / O(N)) Hopf transform of a space curve → curve on S².

Pipeline (no Barnes–Hut yet):

  γ ⊂ R³  --stereographic-->  Γ ⊂ S³ ⊂ R⁴  --Hopf-->  π(Γ) ⊂ S²

Closed knot  → closed (usually immersed) spherical curve.
Open arc     → open path on S².

Plots:
  - 3D: original γ + image on the unit sphere
  - 2D: stereographic chart of S² (south-pole projection) — “Hopf space” plane

Topology is *not* preserved as a knot on S² (crossings can appear/vanish);
this is a diagnostic projection, like an FFT: tangled shape → spherical signal.

Run:
  python3 scripts/sympy/hopf_knot_transform.py --probes
  python3 scripts/sympy/hopf_knot_transform.py --sheet
  python3 scripts/sympy/hopf_knot_transform.py --sheet --stadium
  python3 scripts/sympy/hopf_knot_transform.py --sheet --open
  python3 scripts/sympy/hopf_knot_transform.py --knot 3_1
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

from lie_rolling_connection import center_and_scale  # noqa: E402
from lie_rolling_willmore import helix_stadium  # noqa: E402
from mobius_knot_energy import discrete_circle  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
EPS = 1e-14


def stereographic_r3_to_s3(x: np.ndarray) -> np.ndarray:
    """Inverse stereographic: R³ → S³ ⊂ R⁴ (omit north pole).

    σ⁻¹(x) = (2x, |x|² − 1) / (|x|² + 1).
    """
    x = np.asarray(x, dtype=float)
    r2 = np.sum(x * x, axis=-1, keepdims=True)
    den = r2 + 1.0
    xyz = 2.0 * x / den
    w = (r2 - 1.0) / den
    return np.concatenate([xyz, w], axis=-1)


def hopf_s3_to_s2(p: np.ndarray) -> np.ndarray:
    """Hopf fibration π: S³ → S².

    Identify (z₁, z₂) ∈ C² with z₁ = p₀ + i p₁, z₂ = p₂ + i p₃,
    π = (2 z₁ conj(z₂), |z₁|² − |z₂|²) ∈ S² ⊂ R³ ≅ C × R.
    """
    p = np.asarray(p, dtype=float)
    z1_re, z1_im = p[..., 0], p[..., 1]
    z2_re, z2_im = p[..., 2], p[..., 3]
    # 2 z1 conj(z2) = 2 (z1_re + i z1_im)(z2_re − i z2_im)
    eta_re = 2.0 * (z1_re * z2_re + z1_im * z2_im)
    eta_im = 2.0 * (z1_im * z2_re - z1_re * z2_im)
    h = (z1_re * z1_re + z1_im * z1_im) - (z2_re * z2_re + z2_im * z2_im)
    s2 = np.stack([eta_re, eta_im, h], axis=-1)
    # renorm numerically
    n = np.linalg.norm(s2, axis=-1, keepdims=True)
    return s2 / np.maximum(n, EPS)


def hopf_transform(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """R³ polyline → (S³ lift, S² Hopf image)."""
    s3 = stereographic_r3_to_s3(x)
    s2 = hopf_s3_to_s2(s3)
    return s3, s2


def stereographic_s2_to_r2(s2: np.ndarray, *, pole: str = "north") -> np.ndarray:
    """Chart S² → R² for plotting ‘Hopf space’ in the plane."""
    x, y, z = s2[:, 0], s2[:, 1], s2[:, 2]
    if pole == "north":
        # project from +z; chart on equatorial plane
        den = 1.0 - z
        den = np.where(np.abs(den) < 1e-10, np.nan, den)
        return np.stack([x / den, y / den], axis=1)
    den = 1.0 + z
    den = np.where(np.abs(den) < 1e-10, np.nan, den)
    return np.stack([x / den, y / den], axis=1)


def spherical_arc_length(s2: np.ndarray, *, closed: bool) -> float:
    n = len(s2)
    L = 0.0
    last = n if closed else n - 1
    for i in range(last):
        a, b = s2[i], s2[(i + 1) % n]
        c = float(np.clip(np.dot(a, b), -1.0, 1.0))
        L += float(np.arccos(c))
    return L


def spherical_self_crossings_2d(uv: np.ndarray, *, closed: bool) -> int:
    """Crude N² count of chart-segment intersections (diagnostic only)."""
    n = len(uv)
    segs = n if closed else n - 1
    # drop nan rows from pole hits
    if np.any(~np.isfinite(uv)):
        return -1  # chart singular

    def orient(a, b, c):
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])

    def proper_cross(a, b, c, d):
        o1, o2 = orient(a, b, c), orient(a, b, d)
        o3, o4 = orient(c, d, a), orient(c, d, b)
        return (o1 * o2 < 0) and (o3 * o4 < 0)

    count = 0
    for i in range(segs):
        a, b = uv[i], uv[(i + 1) % n]
        for j in range(i + 1, segs):
            if closed:
                if (j - i) % n <= 1 or (i - j) % n <= 1:
                    continue
                if (i == 0 and j == segs - 1) or (j == 0 and i == segs - 1):
                    continue
            else:
                if abs(i - j) <= 1:
                    continue
            c, d = uv[j], uv[(j + 1) % n]
            if proper_cross(a, b, c, d):
                count += 1
    return count


def open_helix_arc(
    n: int = 40, turns: float = 2.5, length: float = 2.0, r: float = 0.35
) -> np.ndarray:
    """Open helical arc (unclosed knot / braid strand)."""
    t = np.linspace(0.0, 2.0 * np.pi * turns, n)
    z = np.linspace(-0.5 * length, 0.5 * length, n)
    return np.stack([r * np.cos(t), r * np.sin(t), z], axis=1)


def load_windychien(name: str) -> np.ndarray | None:
    path = ROOT / "build" / f"windychien_{name}_comp0.xyz"
    if not path.is_file():
        return None
    return np.loadtxt(path)


def summarize(tag: str, x: np.ndarray, *, closed: bool) -> dict:
    x = center_and_scale(x, 1.0)
    s3, s2 = hopf_transform(x)
    uv = stereographic_s2_to_r2(s2, pole="north")
    # sphere coverage: std of coordinates + bounding box on chart
    L = spherical_arc_length(s2, closed=closed)
    cross = spherical_self_crossings_2d(uv, closed=closed)
    spread = float(np.std(s2, axis=0).mean())
    info = {
        "tag": tag,
        "n": len(x),
        "closed": closed,
        "s2_len": L,
        "s2_spread": spread,
        "chart_cross": cross,
        "x": x,
        "s2": s2,
        "uv": uv,
    }
    print(
        f"  {tag}: n={len(x)} closed={closed}  "
        f"S²-len={L:.3f} spread={spread:.3f} chart-X≈{cross}"
    )
    return info


def run_probes() -> None:
    print("hopf_knot_transform probes:")
    summarize("circle", discrete_circle(48, 1.0), closed=True)
    summarize(
        "stadium",
        helix_stadium(n_helix=14, n_cap=6, turns=3.0, length=2.0, r=0.26),
        closed=True,
    )
    summarize("open-helix", open_helix_arc(48, turns=2.5), closed=False)
    th = np.linspace(0, 2 * np.pi, 64, endpoint=False)
    # mild trefoil-like torus knot (2,3)
    R, r = 1.0, 0.35
    tre = np.stack(
        [
            (R + r * np.cos(3 * th)) * np.cos(2 * th),
            (R + r * np.cos(3 * th)) * np.sin(2 * th),
            r * np.sin(3 * th),
        ],
        1,
    )
    summarize("torus-knot-23", tre, closed=True)
    w = load_windychien("3_1")
    if w is not None:
        summarize("windychien-3_1", w, closed=True)
    print("OK")


def write_sheet(
    out_dir: str,
    items: list[dict],
    *,
    title: str,
) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

    os.makedirs(out_dir, exist_ok=True)
    n = len(items)
    fig = plt.figure(figsize=(4.2 * n, 8.2))
    for k, info in enumerate(items):
        x, s2, uv = info["x"], info["s2"], info["uv"]
        closed = info["closed"]

        # top: R³ knot
        ax0 = fig.add_subplot(2, n, k + 1, projection="3d")
        if closed:
            xx = np.vstack([x, x[:1]])
        else:
            xx = x
        ax0.plot(xx[:, 0], xx[:, 1], xx[:, 2], "k-", lw=1.2)
        ax0.set_title(f"{info['tag']}\nR³", fontsize=9)
        m = 1.2 * max(1e-3, float(np.max(np.abs(x))))
        ax0.set_xlim(-m, m)
        ax0.set_ylim(-m, m)
        ax0.set_zlim(-m, m)
        ax0.set_box_aspect((1, 1, 1))
        ax0.set_xticks([])
        ax0.set_yticks([])
        ax0.set_zticks([])

        # bottom: Hopf image — sphere + 2D chart inset style as second row
        ax1 = fig.add_subplot(2, n, n + k + 1)
        # draw S² image in stereographic R²
        if closed:
            uu = np.vstack([uv, uv[:1]])
        else:
            uu = uv
        ax1.plot(uu[:, 0], uu[:, 1], "C0-", lw=1.2)
        ax1.scatter(uv[0, 0], uv[0, 1], c="C3", s=18, zorder=5)
        if not closed:
            ax1.scatter(uv[-1, 0], uv[-1, 1], c="C2", s=18, zorder=5)
        ax1.set_aspect("equal")
        ax1.set_title(
            f"Hopf→S² chart\nlen={info['s2_len']:.2f} X≈{info['chart_cross']}",
            fontsize=9,
        )
        ax1.grid(True, alpha=0.3)
        # clip insane chart blow-up near pole
        fin = uv[np.isfinite(uv).all(axis=1)]
        if len(fin):
            rad = np.linalg.norm(fin, axis=1)
            lim = float(np.quantile(rad, 0.95)) * 1.3 + 0.5
            ax1.set_xlim(-lim, lim)
            ax1.set_ylim(-lim, lim)

    fig.suptitle(title, fontsize=12)
    sheet = os.path.join(out_dir, "contact_sheet.png")
    fig.savefig(sheet, dpi=130, bbox_inches="tight")
    plt.close(fig)

    # also a sphere embedding sheet
    fig2 = plt.figure(figsize=(4.0 * n, 3.8))
    for k, info in enumerate(items):
        ax = fig2.add_subplot(1, n, k + 1, projection="3d")
        s2 = info["s2"]
        # wire unit sphere
        u = np.linspace(0, 2 * np.pi, 24)
        v = np.linspace(0, np.pi, 12)
        xs = np.outer(np.cos(u), np.sin(v))
        ys = np.outer(np.sin(u), np.sin(v))
        zs = np.outer(np.ones_like(u), np.cos(v))
        ax.plot_wireframe(xs, ys, zs, color="0.8", linewidth=0.2, alpha=0.5)
        if info["closed"]:
            ss = np.vstack([s2, s2[:1]])
        else:
            ss = s2
        ax.plot(ss[:, 0], ss[:, 1], ss[:, 2], "C0-", lw=1.4)
        ax.scatter(*s2[0], c="C3", s=20)
        ax.set_title(info["tag"], fontsize=9)
        ax.set_xlim(-1.1, 1.1)
        ax.set_ylim(-1.1, 1.1)
        ax.set_zlim(-1.1, 1.1)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])
    fig2.suptitle(title + " — on S²", fontsize=12)
    sheet2 = os.path.join(out_dir, "hopf_on_sphere.png")
    fig2.savefig(sheet2, dpi=130, bbox_inches="tight")
    plt.close(fig2)

    lines = [f"# {Path(out_dir).name}", "", title, "", "| curve | n | S² len | spread | chart crossings |", "|---|---|---|---|---|"]
    for info in items:
        lines.append(
            f"| {info['tag']} | {info['n']} | {info['s2_len']:.3f} | "
            f"{info['s2_spread']:.3f} | {info['chart_cross']} |"
        )
    open(os.path.join(out_dir, "README.md"), "w").write("\n".join(lines) + "\n")
    print(f"  wrote {sheet}")
    print(f"  wrote {sheet2}")
    return sheet


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--sheet", action="store_true")
    ap.add_argument("--stadium", action="store_true")
    ap.add_argument("--open", action="store_true")
    ap.add_argument("--knot", default="")
    ap.add_argument("--out", default="")
    args = ap.parse_args()

    if args.sheet or args.knot:
        items = []
        items.append(summarize("circle", discrete_circle(64, 1.0), closed=True))
        if args.stadium or not args.open:
            items.append(
                summarize(
                    "stadium",
                    helix_stadium(
                        n_helix=14, n_cap=6, turns=3.0, length=2.0, r=0.26
                    ),
                    closed=True,
                )
            )
        th = np.linspace(0, 2 * np.pi, 96, endpoint=False)
        R, r = 1.0, 0.35
        tre = np.stack(
            [
                (R + r * np.cos(3 * th)) * np.cos(2 * th),
                (R + r * np.cos(3 * th)) * np.sin(2 * th),
                r * np.sin(3 * th),
            ],
            1,
        )
        items.append(summarize("torus-knot-23", tre, closed=True))
        if args.open:
            items.append(
                summarize("open-helix", open_helix_arc(64, turns=3.0), closed=False)
            )
            # open trefoil arc = first 70% of samples
            items.append(
                summarize("open-23-arc", tre[: int(0.7 * len(tre))], closed=False)
            )
        if args.knot:
            w = load_windychien(args.knot)
            if w is None:
                print(f"  missing build/windychien_{args.knot}_comp0.xyz")
            else:
                items.append(
                    summarize(f"windychien-{args.knot}", w, closed=True)
                )
        out = args.out or str(ROOT / "build/hopf_transform_frames")
        write_sheet(
            out,
            items,
            title="Hopf transform: R³ → S³ → S² (dense)",
        )
        return

    run_probes()


if __name__ == "__main__":
    main()
