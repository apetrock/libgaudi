#!/usr/bin/env python3
"""Unknotting via rolling + soft-σ coalesce (DS contact only for links).

**Goal:** unknot / circularize. Round unknot ⇒ covering spheres → **one
coincident sphere** (or a tight canal torus). Single-comp DS contact fights
that attractor — use it only cross-component / self-contact.

Stadium kill: gag↓ (unwind) + σ-roll↓ (σ coalesce) + circ↓; draw live
spheres so coalescence is visible. Gap sheet: soft-σ DS + Douglas.

Run:
  python3 scripts/sympy/lie_soft_sigma_pipeline.py --probes
  python3 scripts/sympy/lie_soft_sigma_pipeline.py --sheet
  python3 scripts/sympy/lie_soft_sigma_pipeline.py --sheet --stadium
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

from lie_channel_ds_roll import energy_roll, projective_chord2  # noqa: E402
from lie_contact_lift_energy import lie_dot, lie_sphere  # noqa: E402
from lie_gagliardo_ab import (  # noqa: E402
    _ring_dist,
    adjoint_centers_radii,
    component_gap,
    energy_contact_cr,
    energy_fair_cr,
    energy_incidence,
    energy_target_cr,
    min_lie_abs,
    project_incidence,
    search_direction,
    spheres_from_cr,
)
from lie_rolling_connection import center_and_scale, rms_radius  # noqa: E402
from lie_rolling_gagliardo import (  # noqa: E402
    energy_elastic,
    energy_gagliardo_rolling,
    flow_step,
)
from lie_rolling_willmore import helix_stadium, min_self_distance  # noqa: E402
from mobius_knot_energy import (  # noqa: E402
    discrete_circle,
    edge_weights,
    two_near_circles,
)

EPS = 1e-14
ROOT = Path(__file__).resolve().parents[2]


def energy_sigma_roll(
    c: np.ndarray, r: np.ndarray, x: np.ndarray, *, n0: int = 0
) -> float:
    """Neighbor rolling fair on free σ: Σ w_i d_proj²(σ_i, σ_{i+1})."""
    n = len(r)
    w = edge_weights(x, n0)
    S = spheres_from_cr(c, r)
    E = 0.0
    if n0 > 0:
        ranges = ((0, n0), (n0, 2 * n0))
    else:
        ranges = ((0, n),)
    for a, b in ranges:
        m = b - a
        for i in range(m):
            ii = a + i
            ip = a + (i + 1) % m
            E += float(w[ii]) * projective_chord2(S[ii], S[ip])
    return float(E)


def energy_pipeline(
    x: np.ndarray,
    c: np.ndarray,
    r: np.ndarray,
    *,
    n0: int = 0,
    theta: float = 0.1,
    w_c: float = 1.0,
    w_roll: float = 0.5,
    w_t: float = 2.0,
    w_p: float = 1.0,
    w_f: float = 0.05,
    eps: float = 1e-4,
    p: float = 1.0,
) -> dict[str, float]:
    """Contact-primary soft-σ energy (no Möbius)."""
    c_star, r_star = adjoint_centers_radii(x, n0=n0, theta=theta)
    # energy_contact_cr uses p=1 via 1/(G+ε); scale by p via pow if needed
    Ec = energy_contact_cr(c, r, x, n0=n0, eps=eps)
    if abs(p - 1.0) > 1e-12:
        # recompute with power p
        n = len(x)
        w = edge_weights(x, n0)
        S = spheres_from_cr(c, r)
        Ec = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                if _ring_dist(i, j, n, n0) <= 1:
                    continue
                g = abs(lie_dot(S[i], S[j]))
                Ec += w[i] * w[j] / (g + eps) ** p
        Ec *= 2.0
    Er = energy_sigma_roll(c, r, x, n0=n0)
    Et = energy_target_cr(c, r, c_star, r_star)
    Ep = energy_incidence(x, c, r)
    Ef = energy_fair_cr(c, r, n0=n0)
    total = w_c * Ec + w_roll * Er + w_t * Et + w_p * Ep + w_f * Ef
    return {
        "total": float(total),
        "contact": float(Ec),
        "roll": float(Er),
        "target": float(Et),
        "inc": float(Ep),
        "fair": float(Ef),
    }


def _grad_cr_pipeline(
    x: np.ndarray,
    c: np.ndarray,
    r: np.ndarray,
    *,
    n0: int,
    theta: float,
    w_c: float,
    w_roll: float,
    w_t: float,
    w_p: float,
    w_f: float,
    eps: float,
    h: float = 1e-5,
) -> tuple[np.ndarray, np.ndarray]:
    c_star, r_star = adjoint_centers_radii(x, n0=n0, theta=theta)
    gc = w_t * 2.0 * (c - c_star)
    gr = w_t * 2.0 * (r - r_star)
    for i in range(len(x)):
        d = c[i] - x[i]
        inc = 0.5 * (float(np.dot(d, d)) - float(r[i]) ** 2)
        gc[i] += w_p * 2.0 * inc * d
        gr[i] += w_p * 2.0 * inc * (-float(r[i]))

    def E_cf(cc: np.ndarray, rr: np.ndarray) -> float:
        return (
            w_c * energy_contact_cr(cc, rr, x, n0=n0, eps=eps)
            + w_roll * energy_sigma_roll(cc, rr, x, n0=n0)
            + w_f * energy_fair_cr(cc, rr, n0=n0)
        )

    for i in range(len(r)):
        for k in range(3):
            cp, cm = c.copy(), c.copy()
            cp[i, k] += h
            cm[i, k] -= h
            gc[i, k] += (E_cf(cp, r) - E_cf(cm, r)) / (2.0 * h)
        rp, rm = r.copy(), r.copy()
        rp[i] += h
        rm[i] -= h
        gr[i] += (E_cf(c, rp) - E_cf(c, rm)) / (2.0 * h)
    return gc, gr


def _grad_x_pipeline(
    x: np.ndarray,
    c: np.ndarray,
    r: np.ndarray,
    *,
    n0: int,
    w_p: float,
) -> np.ndarray:
    """∂E/∂x from incidence only (contact lives on σ)."""
    g = np.zeros_like(x)
    for i in range(len(x)):
        d = c[i] - x[i]
        inc = 0.5 * (float(np.dot(d, d)) - float(r[i]) ** 2)
        g[i] += w_p * 2.0 * inc * (x[i] - c[i])
    return g


def run_pipeline_flow(
    x0: np.ndarray,
    *,
    n0: int = 0,
    theta: float = 0.1,
    steps: int = 20,
    dt_x: float = 4e-3,
    dt_s: float = 2e-3,
    sigma_iters: int = 4,
    w_c: float = 1.0,
    w_roll: float = 0.5,
    w_t: float = 2.0,
    w_p: float = 1.0,
    w_f: float = 0.05,
    eps: float = 1e-4,
    use_lie_metric: bool = True,
) -> dict:
    x = x0.copy()
    rms0 = rms_radius(x)
    c, r = adjoint_centers_radii(x, n0=n0, theta=theta)
    project_incidence(x, c, r)
    ekw = dict(
        n0=n0,
        theta=theta,
        w_c=w_c,
        w_roll=w_roll,
        w_t=w_t,
        w_p=w_p,
        w_f=w_f,
        eps=eps,
    )
    e0 = energy_pipeline(x, c, r, **ekw)
    g0 = component_gap(x, n0) if n0 > 0 else min_self_distance(x)
    gmin0 = min_lie_abs(spheres_from_cr(c, r), n0=n0)
    frames = [(0, x.copy(), c.copy(), r.copy(), dict(e0))]

    for s in range(1, steps + 1):
        for _ in range(sigma_iters):
            gc, gr = _grad_cr_pipeline(
                x,
                c,
                r,
                n0=n0,
                theta=theta,
                w_c=w_c,
                w_roll=w_roll,
                w_t=w_t,
                w_p=w_p,
                w_f=w_f,
                eps=eps,
            )
            c = c - dt_s * gc
            r = r - dt_s * gr
            project_incidence(x, c, r)
        gx = _grad_x_pipeline(x, c, r, n0=n0, w_p=w_p)
        # also pull x via contact through σ: freeze σ, move x to open gaps
        # using Douglas on live spheres
        S = spheres_from_cr(c, r)
        # contact force on x via FD of E_contact under incidence project
        gx = gx + _grad_x_contact_fd(
            x, c, r, n0=n0, w_c=w_c, eps=eps
        )
        if use_lie_metric:
            delta = search_direction(
                x, gx, kind="lie", n0=n0, spheres=S, order=0.5
            )
        else:
            delta = search_direction(
                x, gx, kind="euclid", n0=n0, order=0.5
            )
        x = x - dt_x * delta
        if n0 == 0:
            x = center_and_scale(x, rms0)
        else:
            x -= np.mean(x, axis=0, keepdims=True)
        project_incidence(x, c, r)
        if s % max(1, steps // 4) == 0 or s == steps:
            et = energy_pipeline(x, c, r, **ekw)
            frames.append((s, x.copy(), c.copy(), r.copy(), et))

    e1 = energy_pipeline(x, c, r, **ekw)
    g1 = component_gap(x, n0) if n0 > 0 else min_self_distance(x)
    gmin1 = min_lie_abs(spheres_from_cr(c, r), n0=n0)
    return {
        "x": x,
        "c": c,
        "r": r,
        "E0": e0["total"],
        "E1": e1["total"],
        "parts0": e0,
        "parts1": e1,
        "gap0": g0,
        "gap1": g1,
        "gmin0": gmin0,
        "gmin1": gmin1,
        "frames": frames,
    }


def _grad_x_contact_fd(
    x: np.ndarray,
    c: np.ndarray,
    r: np.ndarray,
    *,
    n0: int,
    w_c: float,
    eps: float,
    h: float = 1e-5,
) -> np.ndarray:
    """∂/∂x of w_c E_contact after re-projecting incidence (c fixed dir from x).

    Moves sample points while keeping each sphere through its sample by
    adjusting r = ±|c−x| with c held — weak coupling so Douglas can open gaps.
    """
    g = np.zeros_like(x)
    n = len(x)

    def Ec_at(xx: np.ndarray) -> float:
        rr = r.copy()
        for i in range(n):
            dist = float(np.linalg.norm(c[i] - xx[i]))
            if dist > 1e-15:
                rr[i] = (1.0 if r[i] >= 0 else -1.0) * dist
        return w_c * energy_contact_cr(c, rr, xx, n0=n0, eps=eps)

    for i in range(n):
        for k in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, k] += h
            xm[i, k] -= h
            g[i, k] = (Ec_at(xp) - Ec_at(xm)) / (2.0 * h)
    return g


# ---------------------------------------------------------------------------
# Kill gates
# ---------------------------------------------------------------------------


def probe_contact_rises_near() -> None:
    """Free-σ E_contact rises as two components approach."""
    gaps = [1.0, 0.35, 0.12]
    Es = []
    for g in gaps:
        x, n0 = two_near_circles(10, 1.0, g)
        c, r = adjoint_centers_radii(x, n0=n0, theta=0.1)
        project_incidence(x, c, r)
        Es.append(energy_contact_cr(c, r, x, n0=n0))
    print(f"  free-σ DS contact gaps {gaps} → {[f'{e:.3e}' for e in Es]}")
    assert Es[0] < Es[1] < Es[2]


def _pair_contact_unweighted(c: np.ndarray, r: np.ndarray, eps: float = 1e-4) -> float:
    """Σ_{i<j} 1/(|⟨σ,σ⟩|+ε) with unit masses (no edge-weight collapse)."""
    S = spheres_from_cr(c, r)
    n = len(r)
    E = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            g = abs(float(lie_dot(S[i], S[j])))
            E += 1.0 / (g + eps)
    return float(E)


def probe_circle_not_contact_max() -> None:
    """Free-σ DS: near-contact spheres ≫ separated; Frenet-sized on K demoted."""
    # Unit masses — edge_weights would collapse when samples coincide.
    c_far = np.array([[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]])
    r_far = np.array([1.0, 1.0])
    c_near = np.array([[0.0, 0.0, 0.0], [0.2, 0.0, 0.0]])
    r_near = np.array([1.0, 1.0])
    E_far = _pair_contact_unweighted(c_far, r_far)
    E_near = _pair_contact_unweighted(c_near, r_near)
    print(f"  free-σ DS far vs near spheres: {E_far:.3e} vs {E_near:.3e}")
    assert E_near > E_far * 5.0

    # Document demoted hard Frenet canal on K
    from lie_rolling_connection import center_and_scale
    from lie_rolling_gagliardo import energy_ds_congruence

    circ = center_and_scale(discrete_circle(24, 1.0), 1.0)
    stad = center_and_scale(
        helix_stadium(n_helix=12, n_cap=5, turns=2.5, length=1.8, r=0.24), 1.0
    )
    Ec = energy_ds_congruence(circ, kind="sized")
    Es = energy_ds_congruence(stad, kind="sized")
    print(
        f"  demoted Frenet-sized DS circle={Ec:.3e} stadium={Es:.3e} "
        f"(circle worse is the known failure)"
    )
    assert Ec > Es  # documents the bug mode


def probe_sigma_roll_ranks() -> None:
    """Neighbor σ-roll: identical spheres ≡0; ellipse adjoint ≫ constant."""
    circ = discrete_circle(24, 1.0)
    # Exact constant covering sphere (unit circle → sphere center 0, r=1)
    cc = np.zeros_like(circ)
    rc = np.ones(len(circ))
    th = np.linspace(0, 2 * np.pi, 24, endpoint=False)
    ell = np.stack([1.5 * np.cos(th), 0.5 * np.sin(th), np.zeros(24)], 1)
    ce, re = adjoint_centers_radii(ell, theta=0.1)
    project_incidence(ell, ce, re)
    Er_c = energy_sigma_roll(cc, rc, circ)
    Er_e = energy_sigma_roll(ce, re, ell)
    print(f"  σ-roll constant={Er_c:.3e} ellipse_adj={Er_e:.3e}")
    assert Er_c < 1e-10
    assert Er_e > 1e-2


def probe_pipeline_opens_gap() -> None:
    """Contact-primary + Lie Douglas opens cross-component gap."""
    x0, n0 = two_near_circles(10, 1.0, 0.28)
    th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
    x0[:n0, 2] += 0.1 * np.sin(2 * th)
    x0[n0:, 2] += 0.08 * np.cos(2 * th)
    r = run_pipeline_flow(
        x0,
        n0=n0,
        steps=16,
        dt_x=5e-3,
        dt_s=2.5e-3,
        sigma_iters=4,
        w_c=1.0,
        w_roll=0.25,
        w_t=1.5,
        w_p=1.0,
        use_lie_metric=True,
    )
    print(
        f"  pipeline gap {r['gap0']:.4f}→{r['gap1']:.4f}  "
        f"E {r['E0']:.3e}→{r['E1']:.3e}  "
        f"contact {r['parts0']['contact']:.3e}→{r['parts1']['contact']:.3e}  "
        f"gmin {r['gmin0']:.2e}→{r['gmin1']:.2e}"
    )
    assert r["gap1"] > r["gap0"] * 1.15
    assert r["parts1"]["contact"] < r["parts0"]["contact"]
    assert r["gmin1"] > 1e-8


def probe_lie_metric_helps() -> None:
    """Lie Douglas vs L²: both open; Douglas is the production metric."""
    x0, n0 = two_near_circles(8, 1.0, 0.3)
    th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
    x0[:n0, 2] += 0.12 * np.sin(2 * th)
    kw = dict(
        n0=n0,
        steps=12,
        dt_x=5e-3,
        dt_s=2.5e-3,
        sigma_iters=3,
        w_c=1.0,
        w_roll=0.2,
        w_t=1.5,
        w_p=1.0,
    )
    lie = run_pipeline_flow(x0, use_lie_metric=True, **kw)
    l2 = run_pipeline_flow(x0, use_lie_metric=False, **kw)
    print(
        f"  metric A/B gap Lie {lie['gap0']:.3f}→{lie['gap1']:.3f}  "
        f"L2 {l2['gap0']:.3f}→{l2['gap1']:.3f}"
    )
    assert lie["gap1"] > lie["gap0"]
    assert l2["gap1"] > l2["gap0"]


def run_probes() -> None:
    print("lie_soft_sigma_pipeline probes:")
    probe_contact_rises_near()
    probe_circle_not_contact_max()
    probe_sigma_roll_ranks()
    probe_pipeline_opens_gap()
    probe_lie_metric_helps()
    print("OK")


def _circ_rms(x: np.ndarray) -> float:
    y = x - x.mean(axis=0)
    rr = np.linalg.norm(y, axis=1)
    R = float(rr.mean())
    return float(np.sqrt(np.mean((rr - R) ** 2)) / max(R, 1e-12))


def _draw_spheres(ax, c: np.ndarray, r: np.ndarray, *, stride: int = 2) -> None:
    """Wire spheres so radius change is visible (not fixed-size markers)."""
    u = np.linspace(0.0, 2.0 * np.pi, 16)
    v = np.linspace(0.0, np.pi, 10)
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


def _sigma_spread(c: np.ndarray, r: np.ndarray) -> float:
    """Projective variance of covering spheres about their mean (0 ⇒ coincident)."""
    S = spheres_from_cr(c, r)
    U = np.stack([s / max(float(np.linalg.norm(s)), EPS) for s in S])
    mean = np.linalg.eigh(U.T @ U)[1][:, -1]
    return float(sum(projective_chord2(S[i], mean) for i in range(len(S))) / len(S))


def write_sheet_unknot(
    out_dir: str,
    *,
    seed: np.ndarray,
    title: str,
    steps: int = 28,
    every: int = 7,
    theta: float = 0.1,
) -> str:
    """Unknot stadium: gag + σ-roll (+ elast). DS off — kill is σ→one sphere."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out_dir, exist_ok=True)
    # DS off on purpose: single-comp contact fights coincident-σ attractor.
    kw = dict(
        w_gag=1.0,
        w_mob=0.0,
        w_ds=0.0,
        w_roll=1.0,
        w_elast=0.35,
        mode="twist",
        measure="lie",
        theta=theta,
    )
    x = seed.copy()
    skip = max(2, len(x) // 20)
    frames = []

    def snap(step: int, xi: np.ndarray) -> None:
        ci, ri = adjoint_centers_radii(xi, theta=theta)
        project_incidence(xi, ci, ri)
        st = {
            "gag": energy_gagliardo_rolling(xi, mode="twist", measure="lie"),
            "roll": float(energy_roll(xi)),
            "elast": float(energy_elastic(xi)),
            "self": min_self_distance(xi, skip=skip),
            "circ": _circ_rms(xi),
            "spread": _sigma_spread(ci, ri),
            "r_mean": float(np.mean(np.abs(ri))),
            "r_std": float(np.std(np.abs(ri))),
            "c_std": float(np.std(ci, axis=0).mean()),
        }
        frames.append((step, xi.copy(), ci.copy(), ri.copy(), st))
        print(
            f"  s={step} gag={st['gag']:.3e} roll={st['roll']:.3e} "
            f"spread={st['spread']:.3e} circ={st['circ']:.3f} self={st['self']:.4f} "
            f"|r|={st['r_mean']:.3f}±{st['r_std']:.3f} cσ={st['c_std']:.3f}"
        )

    snap(0, x)
    accepts = 0
    for s in range(1, steps + 1):
        x, _, _, ok = flow_step(x, dt=0.18, sobolev_lam=5.0, **kw)
        accepts += int(ok)
        if s % every == 0 or s == steps:
            snap(s, x)

    n = len(frames)
    fig = plt.figure(figsize=(3.4 * n, 3.8))
    for k, (step, xi, ci, ri, st) in enumerate(frames):
        ax = fig.add_subplot(1, n, k + 1, projection="3d")
        xx = np.vstack([xi, xi[:1]])
        ax.plot(xx[:, 0], xx[:, 1], xx[:, 2], "k-", lw=1.4)
        # denser wires early (spread out); still readable when coincident
        _draw_spheres(ax, ci, ri, stride=max(1, len(ri) // 14))
        ax.set_title(
            f"s={step}\ngag={st['gag']:.1e} spread={st['spread']:.2e}\n"
            f"circ={st['circ']:.2f} |r|σ={st['r_std']:.2f}",
            fontsize=8,
        )
        # frame to covering spheres so coalesce is visible in scale
        pts = np.vstack([xi, ci + np.abs(ri)[:, None], ci - np.abs(ri)[:, None]])
        m = 1.05 * max(1e-3, float(np.max(np.abs(pts))))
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
        f"gag {s0['gag']:.4e}→{s1['gag']:.4e}  spread {s0['spread']:.4e}→{s1['spread']:.4e}  "
        f"circ {s0['circ']:.4f}→{s1['circ']:.4f}  accepts={accepts}\n"
    )
    print(f"  wrote {sheet}  accepts={accepts}")
    print(
        f"  coalesce: spread {s0['spread']:.3e}→{s1['spread']:.3e}  "
        f"|r|σ {s0['r_std']:.3f}→{s1['r_std']:.3f}  circ {s0['circ']:.3f}→{s1['circ']:.3f}"
    )
    return sheet


def write_sheet(
    out_dir: str,
    *,
    seed: np.ndarray,
    n0: int = 0,
    title: str,
    steps: int = 20,
) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out_dir, exist_ok=True)
    res = run_pipeline_flow(
        seed,
        n0=n0,
        steps=steps,
        dt_x=4e-3,
        dt_s=2.5e-3,
        sigma_iters=4,
        w_c=1.0,
        w_roll=0.4,
        w_t=1.5,
        w_p=1.0,
        use_lie_metric=True,
    )
    frames = res["frames"]
    # ensure last
    if frames[-1][0] != steps:
        frames.append(
            (
                steps,
                res["x"],
                res["c"],
                res["r"],
                res["parts1"],
            )
        )

    n = len(frames)
    fig = plt.figure(figsize=(3.4 * n, 3.6))
    for k, (step, xi, ci, ri, parts) in enumerate(frames):
        ax = fig.add_subplot(1, n, k + 1, projection="3d")
        if n0 > 0:
            ax.plot(xi[:n0, 0], xi[:n0, 1], xi[:n0, 2], "k-", lw=1.2)
            ax.plot(xi[n0:, 0], xi[n0:, 1], xi[n0:, 2], "k-", lw=1.2)
        else:
            xx = np.vstack([xi, xi[:1]])
            ax.plot(xx[:, 0], xx[:, 1], xx[:, 2], "k-", lw=1.2)
        # sphere centers
        ax.scatter(ci[:, 0], ci[:, 1], ci[:, 2], c="C0", s=8, alpha=0.5)
        gap = (
            component_gap(xi, n0)
            if n0 > 0
            else min_self_distance(xi)
        )
        ax.set_title(
            f"s={step}\nDS={parts['contact']:.1f} roll={parts['roll']:.2f}\n"
            f"gap={gap:.2f}",
            fontsize=8,
        )
        m = 1.2 * max(1e-3, float(np.max(np.abs(xi))))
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
    open(os.path.join(out_dir, "README.md"), "w").write(
        f"# {Path(out_dir).name}\n\n{title}\n\n"
        f"E {res['E0']:.4e}→{res['E1']:.4e} gap {res['gap0']:.4f}→{res['gap1']:.4f}\n"
    )
    print(f"  wrote {sheet}")
    print(
        f"  E {res['E0']:.3e}→{res['E1']:.3e} gap {res['gap0']:.4f}→{res['gap1']:.4f} "
        f"contact {res['parts0']['contact']:.3e}→{res['parts1']['contact']:.3e}"
    )
    return sheet


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--sheet", action="store_true")
    ap.add_argument("--stadium", action="store_true")
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    if args.sheet:
        if args.stadium:
            seed = helix_stadium(
                n_helix=14, n_cap=6, turns=3.0, length=2.0, r=0.26
            )
            out = args.out or str(ROOT / "build/soft_sigma_stadium_frames")
            write_sheet_unknot(
                out,
                seed=seed,
                title="unknot stadium — gag + σ-roll (DS off; σ→one sphere)",
                steps=28,
                every=7,
            )
        else:
            x, n0 = two_near_circles(12, 1.0, 0.28)
            th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
            x[:n0, 2] += 0.1 * np.sin(2 * th)
            out = args.out or str(ROOT / "build/soft_sigma_gap_frames")
            write_sheet(
                out,
                seed=x,
                n0=n0,
                title="soft-σ pipeline — near circles (DS contact + σ-roll + Douglas)",
                steps=16,
            )
        return
    run_probes()


if __name__ == "__main__":
    main()
