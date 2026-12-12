#!/usr/bin/env python3
"""Knöppel rolling on the adjoint / osculating sphere congruence — for real.

No Frenet ω·T. Payload is the sphere chain Σ_i itself:

  φ_i  = intersection angle(Σ_i, Σ_{i+1})
  R_i  = SO(3) rolling Σ_i → Σ_{i+1} about a radical-axis diameter
         (axis from the center-polyline binormal — sphere data only)
  H    = R_{n-1} ⋯ R_0
  E_loc  = Σ w_i φ_i²              # connection curvature (discrete Willmore 1-skeleton)
  E_hol  = ‖log H‖²                # signed loop holonomy

Section modes:
  osculating — Σ = κP+π  (Willmore leaf; round circle ⇒ all Σ coincident ⇒ E=0)
  adjoint    — Σ = θπ+κP (canal; θ>0)

Refs: Knöppel–Pinkall–Schröder–Soliman 2023 (rolling spheres / Willmore).

Run:
  python3 scripts/sympy/lie_knoppel_rolling.py --probes
  python3 scripts/sympy/lie_knoppel_rolling.py --sheet
  python3 scripts/sympy/lie_knoppel_rolling.py --sheet --stadium
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from lie_channel_ds_roll import energy_elastic, osculating_section  # noqa: E402
from lie_contact_lift_energy import lie_dot, lie_sphere  # noqa: E402
from lie_gagliardo_ab import (  # noqa: E402
    adjoint_centers_radii,
    adjoint_spheres,
    spheres_from_cr,
)
from lie_rolling_connection import center_and_scale, rms_radius, sobolev_precond  # noqa: E402
from lie_rolling_willmore import helix_stadium, min_self_distance  # noqa: E402
from mobius_knot_energy import discrete_circle, edge_weights  # noqa: E402

EPS = 1e-14
ROOT = Path(__file__).resolve().parents[2]


def _next(i: int, n: int) -> int:
    return (i + 1) % n


def _prev(i: int, n: int) -> int:
    return (i - 1) % n


def cr_from_lie_spheres(S: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Recover Euclidean (c,r) from lie_sphere coordinates (our chart)."""
    # S = [0.5(1+c²-r²), 0.5(1-c²+r²), c, r] ⇒ c=S[2:5], r=S[5]
    c = S[:, 2:5].copy()
    r = S[:, 5].copy()
    return c, r


def section_cr(
    x: np.ndarray, *, mode: str = "osculating", theta: float = 0.1
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (c, r, S) for the chosen sphere congruence."""
    if mode == "osculating":
        S = osculating_section(x)
        c, r = cr_from_lie_spheres(S)
        # osculating chart uses plane+point mix; r may be in S[5] as plane weight.
        # Prefer geometric envelope: c = x + N/κ, r = 1/κ via adjoint θ→ with κ.
        # osculating_section = κP+π; extract via known identity with discrete_frenet.
        from lie_gagliardo_ab import discrete_frenet

        kappa, N = discrete_frenet(x)
        rho = 1.0 / np.maximum(np.abs(kappa), 1e-4)
        # sign: curvature sphere center = x + N/κ with signed κ
        c = x + (np.sign(kappa) * rho)[:, None] * N
        r = np.sign(kappa) * rho
        S = spheres_from_cr(c, r)
        return c, r, S
    if mode == "adjoint":
        c, r = adjoint_centers_radii(x, theta=theta)
        S = spheres_from_cr(c, r)
        return c, r, S
    raise ValueError(mode)


def intersection_angle(c0: np.ndarray, r0: float, c1: np.ndarray, r1: float) -> float:
    """Sphere–sphere intersection angle φ ∈ [0, π]. Identical ⇒ 0."""
    rr0 = abs(float(r0))
    rr1 = abs(float(r1))
    if rr0 < EPS or rr1 < EPS:
        return 0.0
    d2 = float(np.dot(c1 - c0, c1 - c0))
    cos_phi = (rr0 * rr0 + rr1 * rr1 - d2) / (2.0 * rr0 * rr1)
    cos_phi = float(np.clip(cos_phi, -1.0, 1.0))
    return float(np.arccos(cos_phi))


def _perp_axis(d: np.ndarray, hint: np.ndarray) -> np.ndarray:
    """Unit axis ⊥ d, preferring hint (center-polyline binormal)."""
    dn = float(np.linalg.norm(d))
    if dn < EPS:
        return np.array([0.0, 0.0, 1.0])
    dhat = d / dn
    axis = hint - np.dot(hint, dhat) * dhat
    an = float(np.linalg.norm(axis))
    if an > 1e-10:
        return axis / an
    # arbitrary perpendicular
    helper = np.array([0.0, 0.0, 1.0])
    if abs(float(np.dot(dhat, helper))) > 0.9:
        helper = np.array([0.0, 1.0, 0.0])
    axis = np.cross(dhat, helper)
    return axis / max(float(np.linalg.norm(axis)), EPS)


def center_binormal(c: np.ndarray, i: int) -> np.ndarray:
    """Binormal of the sphere-center polyline at i (no Frenet of x)."""
    n = len(c)
    e_prev = c[i] - c[_prev(i, n)]
    e_next = c[_next(i, n)] - c[i]
    b = np.cross(e_prev, e_next)
    bn = float(np.linalg.norm(b))
    if bn > 1e-10:
        return b / bn
    # nearly collinear centers — fall back to cumulative plane
    return np.array([0.0, 0.0, 1.0])


def rolling_rotation(
    c0: np.ndarray, r0: float, c1: np.ndarray, r1: float, axis_hint: np.ndarray
) -> np.ndarray:
    """SO(3) that rolls sphere0 onto sphere1 about a radical diameter."""
    phi = intersection_angle(c0, r0, c1, r1)
    d = c1 - c0
    if abs(phi) < 1e-12 or float(np.linalg.norm(d)) < EPS:
        return np.eye(3)
    axis = _perp_axis(d, axis_hint)
    return Rotation.from_rotvec(phi * axis).as_matrix()


def rolling_data(
    x: np.ndarray, *, mode: str = "osculating", theta: float = 0.1
) -> dict:
    c, r, S = section_cr(x, mode=mode, theta=theta)
    n = len(x)
    w = edge_weights(x)
    phis = np.zeros(n)
    Rs = np.zeros((n, 3, 3))
    H = np.eye(3)
    for i in range(n):
        j = _next(i, n)
        hint = center_binormal(c, i)
        phis[i] = intersection_angle(c[i], float(r[i]), c[j], float(r[j]))
        Rs[i] = rolling_rotation(c[i], float(r[i]), c[j], float(r[j]), hint)
        H = Rs[i] @ H
    # holonomy angle
    rotvec = Rotation.from_matrix(H).as_rotvec()
    hol_angle = float(np.linalg.norm(rotvec))
    E_loc = float(np.sum(w * phis ** 2))
    E_hol = hol_angle * hol_angle
    # sphere coalesce diagnostics
    U = np.stack([s / max(float(np.linalg.norm(s)), EPS) for s in S])
    mean = np.linalg.eigh(U.T @ U)[1][:, -1]
    spread = float(
        sum(1.0 - abs(float(np.dot(U[i], mean))) ** 2 for i in range(n)) / n
    )
    return {
        "c": c,
        "r": r,
        "S": S,
        "phi": phis,
        "R": Rs,
        "H": H,
        "hol_angle": hol_angle,
        "E_loc": E_loc,
        "E_hol": E_hol,
        "E": E_loc + E_hol,
        "spread": spread,
        "r_std": float(np.std(np.abs(r))),
        "c_std": float(np.std(c, axis=0).mean()),
    }


def energy_knoppel(
    x: np.ndarray,
    *,
    mode: str = "osculating",
    theta: float = 0.1,
    w_loc: float = 1.0,
    w_hol: float = 1.0,
) -> float:
    d = rolling_data(x, mode=mode, theta=theta)
    return float(w_loc * d["E_loc"] + w_hol * d["E_hol"])


def energy_grad_fd(
    x: np.ndarray,
    *,
    mode: str = "osculating",
    theta: float = 0.1,
    w_loc: float = 1.0,
    w_hol: float = 1.0,
    h: float = 1e-5,
) -> np.ndarray:
    g = np.zeros_like(x)
    base = dict(mode=mode, theta=theta, w_loc=w_loc, w_hol=w_hol)
    for i in range(len(x)):
        for k in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, k] += h
            xm[i, k] -= h
            g[i, k] = (energy_knoppel(xp, **base) - energy_knoppel(xm, **base)) / (
                2.0 * h
            )
    return g


def circ_rms(x: np.ndarray) -> float:
    y = x - x.mean(axis=0)
    rr = np.linalg.norm(y, axis=1)
    R = float(rr.mean())
    return float(np.sqrt(np.mean((rr - R) ** 2)) / max(R, 1e-12))


def flow_step(
    x: np.ndarray,
    *,
    dt: float = 0.12,
    sobolev_lam: float = 5.0,
    w_elast: float = 0.25,
    mode: str = "osculating",
    theta: float = 0.1,
    w_loc: float = 1.0,
    w_hol: float = 1.0,
    max_bt: int = 12,
) -> tuple[np.ndarray, float, float, bool]:
    rms0 = rms_radius(x)

    def E(xx: np.ndarray) -> float:
        e = energy_knoppel(
            xx, mode=mode, theta=theta, w_loc=w_loc, w_hol=w_hol
        )
        if w_elast != 0.0:
            e += w_elast * float(energy_elastic(xx))
        return e

    E0 = E(x)
    g = energy_grad_fd(
        x, mode=mode, theta=theta, w_loc=w_loc, w_hol=w_hol
    )
    if w_elast != 0.0:
        # FD elastic
        h = 1e-5
        for i in range(len(x)):
            for k in range(3):
                xp, xm = x.copy(), x.copy()
                xp[i, k] += h
                xm[i, k] -= h
                g[i, k] += w_elast * (
                    float(energy_elastic(xp)) - float(energy_elastic(xm))
                ) / (2.0 * h)
    # drop dilation mode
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
        Et = E(trial)
        if Et < E1 - 1e-14:
            best, E1, ok = trial, Et, True
            break
        step *= 0.5
    return best, E0, E1, ok


# ---------------------------------------------------------------------------
# Probes
# ---------------------------------------------------------------------------


def probe_circle_flat() -> None:
    x = center_and_scale(discrete_circle(32, 1.0), 1.0)
    for mode in ("osculating", "adjoint"):
        d = rolling_data(x, mode=mode, theta=0.1)
        print(
            f"  circle [{mode}]: E_loc={d['E_loc']:.3e} E_hol={d['E_hol']:.3e} "
            f"hol={d['hol_angle']:.3e} spread={d['spread']:.3e} "
            f"|r|σ={d['r_std']:.3e}"
        )
        if mode == "osculating":
            assert d["E_loc"] < 1e-6, "osculating Knöppel must vanish on round circle"
            assert d["spread"] < 1e-6, "osculating spheres coincide on round circle"


def probe_stadium_raises() -> None:
    circ = center_and_scale(discrete_circle(36, 1.0), 1.0)
    stad = center_and_scale(
        helix_stadium(n_helix=14, n_cap=6, turns=3.0, length=2.0, r=0.26), 1.0
    )
    dc = rolling_data(circ, mode="osculating")
    ds = rolling_data(stad, mode="osculating")
    print(
        f"  osculating circle vs stadium: "
        f"E_loc {dc['E_loc']:.3e} vs {ds['E_loc']:.3e}  "
        f"E_hol {dc['E_hol']:.3e} vs {ds['E_hol']:.3e}  "
        f"spread {dc['spread']:.3e} vs {ds['spread']:.3e}"
    )
    assert ds["E_loc"] > dc["E_loc"] + 1e-4
    assert ds["spread"] > dc["spread"] + 1e-4


def probe_stadium_flow() -> None:
    seed = center_and_scale(
        helix_stadium(n_helix=12, n_cap=5, turns=2.5, length=1.8, r=0.24), 1.0
    )
    d0 = rolling_data(seed, mode="osculating")
    x = seed.copy()
    acc = 0
    # Prefer local φ² (sphere coalesce) over bare holonomy cancelation.
    kw = dict(
        dt=0.18,
        sobolev_lam=5.0,
        w_elast=0.4,
        mode="osculating",
        w_loc=1.0,
        w_hol=0.25,
    )
    for _ in range(24):
        x, _, _, ok = flow_step(x, **kw)
        acc += int(ok)
    d1 = rolling_data(x, mode="osculating")
    print(
        f"  stadium flow: E_loc {d0['E_loc']:.3e}→{d1['E_loc']:.3e}  "
        f"E_hol {d0['E_hol']:.3e}→{d1['E_hol']:.3e}  "
        f"spread {d0['spread']:.3e}→{d1['spread']:.3e}  "
        f"circ {circ_rms(seed):.3f}→{circ_rms(x):.3f}  "
        f"self {min_self_distance(seed):.3f}→{min_self_distance(x):.3f}  "
        f"accepts={acc}"
    )
    assert acc >= 3
    assert d1["E_loc"] + d1["E_hol"] < (d0["E_loc"] + d0["E_hol"]) * 0.98


def run_probes() -> None:
    print("lie_knoppel_rolling probes:")
    probe_circle_flat()
    probe_stadium_raises()
    probe_stadium_flow()
    print("OK")


def _draw_spheres(ax, c: np.ndarray, r: np.ndarray, *, stride: int = 2) -> None:
    u = np.linspace(0.0, 2.0 * np.pi, 14)
    v = np.linspace(0.0, np.pi, 8)
    su, cu = np.sin(u), np.cos(u)
    sv, cv = np.sin(v), np.cos(v)
    for i in range(0, len(r), stride):
        rad = abs(float(r[i]))
        if rad < 1e-8:
            continue
        xs = c[i, 0] + rad * np.outer(cu, sv)
        ys = c[i, 1] + rad * np.outer(su, sv)
        zs = c[i, 2] + rad * np.outer(np.ones_like(u), cv)
        ax.plot_wireframe(xs, ys, zs, color="C0", linewidth=0.25, alpha=0.35)


def write_sheet(
    out_dir: str,
    *,
    seed: np.ndarray,
    title: str,
    steps: int = 24,
    every: int = 6,
    mode: str = "osculating",
) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out_dir, exist_ok=True)
    x = seed.copy()
    frames = []

    def snap(step: int, xi: np.ndarray) -> None:
        d = rolling_data(xi, mode=mode)
        st = {
            "E_loc": d["E_loc"],
            "E_hol": d["E_hol"],
            "hol": d["hol_angle"],
            "spread": d["spread"],
            "circ": circ_rms(xi),
            "self": min_self_distance(xi),
            "r_std": d["r_std"],
        }
        frames.append((step, xi.copy(), d["c"].copy(), d["r"].copy(), st))
        print(
            f"  s={step} E_loc={st['E_loc']:.3e} E_hol={st['E_hol']:.3e} "
            f"spread={st['spread']:.3e} circ={st['circ']:.3f} "
            f"self={st['self']:.3f} |r|σ={st['r_std']:.3f}"
        )

    snap(0, x)
    acc = 0
    for s in range(1, steps + 1):
        x, _, _, ok = flow_step(
            x,
            dt=0.2,
            sobolev_lam=6.0,
            w_elast=0.5,
            mode=mode,
            w_loc=1.0,
            w_hol=0.0,  # local φ² = discrete Willmore of Σ-chain; hol as diagnostic
        )
        acc += int(ok)
        if s % every == 0 or s == steps:
            snap(s, x)

    n = len(frames)
    fig = plt.figure(figsize=(3.4 * n, 3.8))
    for k, (step, xi, ci, ri, st) in enumerate(frames):
        ax = fig.add_subplot(1, n, k + 1, projection="3d")
        xx = np.vstack([xi, xi[:1]])
        ax.plot(xx[:, 0], xx[:, 1], xx[:, 2], "k-", lw=1.4)
        _draw_spheres(ax, ci, ri, stride=max(1, len(ri) // 12))
        ax.set_title(
            f"s={step}\nloc={st['E_loc']:.1e} hol={st['E_hol']:.1e}\n"
            f"spread={st['spread']:.2e} circ={st['circ']:.2f}",
            fontsize=8,
        )
        pts = np.vstack([xi, ci])
        m = 1.15 * max(1e-3, float(np.max(np.abs(pts))))
        ax.set_xlim(-m, m)
        ax.set_ylim(-m, m)
        ax.set_zlim(-m, m)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])
    fig.suptitle(title, fontsize=11)
    sheet = os.path.join(out_dir, "contact_sheet.png")
    fig.savefig(sheet, dpi=120, bbox_inches="tight")
    plt.close(fig)
    s0, s1 = frames[0][4], frames[-1][4]
    open(os.path.join(out_dir, "README.md"), "w").write(
        f"# {Path(out_dir).name}\n\n{title}\n\n"
        f"E_loc {s0['E_loc']:.4e}→{s1['E_loc']:.4e}  "
        f"E_hol {s0['E_hol']:.4e}→{s1['E_hol']:.4e}  "
        f"spread {s0['spread']:.4e}→{s1['spread']:.4e}  "
        f"circ {s0['circ']:.4f}→{s1['circ']:.4f}  accepts={acc}\n"
    )
    print(f"  wrote {sheet} accepts={acc}")
    return sheet


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--sheet", action="store_true")
    ap.add_argument("--stadium", action="store_true")
    ap.add_argument(
        "--mode",
        default="osculating",
        choices=("osculating", "adjoint"),
    )
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    if args.sheet:
        if args.stadium:
            seed = center_and_scale(
                helix_stadium(
                    n_helix=12, n_cap=5, turns=2.5, length=1.8, r=0.24
                ),
                1.0,
            )
            out = args.out or str(ROOT / "build/knoppel_stadium_frames")
            write_sheet(
                out,
                seed=seed,
                title=f"Knöppel rolling on {args.mode} Σ — stadium",
                mode=args.mode,
                steps=24,
                every=6,
            )
        else:
            # ellipse → want circle under osculating Knöppel
            th = np.linspace(0, 2 * np.pi, 36, endpoint=False)
            seed = center_and_scale(
                np.stack([1.6 * np.cos(th), 0.55 * np.sin(th), 0.08 * np.sin(2 * th)], 1),
                1.0,
            )
            out = args.out or str(ROOT / "build/knoppel_ellipse_frames")
            write_sheet(
                out,
                seed=seed,
                title=f"Knöppel rolling on {args.mode} Σ — ellipse",
                mode=args.mode,
                steps=20,
                every=5,
            )
        return
    run_probes()


if __name__ == "__main__":
    main()
