#!/usr/bin/env python3
"""Hopf-as-bend unwind: S² geo + S³ angle + winding + spirograph fairing.

  π_i = Hopf(σ⁻¹(x_i)) ∈ S²
  Γ_i = σ⁻¹(x_i) ∈ S³
  E_geo    = Σ (1 − ⟨π_i, π_{i+1}⟩)          (S² geodesic-angle²)
  E_∠      = Σ (1 − Re⟨Γ_i, Γ_{i+1}⟩)        (S³ adjacent; circularizes)
  E_W      = (W ∓ 2π)²                        (unwrap-only once-around)
  E_smooth = Σ ‖π_{i+1} − 2π_i + π_{i−1}‖²   (spirograph fairing)
  E = E_geo + ε_∠ E_∠ + ε_W E_W + ε_s E_smooth  [+ w_thick E_thick]

Shape ∇ (E_geo, E_smooth, thick) in Bishop T⊥; fiber ∇ (E_∠, E_W) keeps
tangential so once-around can equalize. Centered circle ⇒ near-null.

Run:
  python3 scripts/sympy/hopf_dirichlet_unwind.py --probes
  python3 scripts/sympy/hopf_dirichlet_unwind.py --sheet --out build/hopf_variation_frames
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
    _resample_closed,
    bishop_frame_closed,
    circle_seed,
    energy_thickness,
    min_seg_distance,
    mean_edge_length,
    sobolev_precond_h,
    stadium_seed,
    torus_knot_seed,
)
from hopf_knot_transform import (  # noqa: E402
    hopf_transform,
    stereographic_r3_to_s3,
    stereographic_s2_to_r2,
)
from lie_rolling_connection import center_and_scale  # noqa: E402

FD_H = 1e-6
DEFAULT_TAU = 1.5
DEFAULT_W_THICK = 50.0
DEFAULT_EPS_ANGLE = 1.0
DEFAULT_EPS_W = 1.0
DEFAULT_EPS_SMOOTH = 2.0
G_FLOOR = 1e-15


def _herm_prod(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """⟨a,b⟩_{C²} from S³ ≅ C² coords (complex array)."""
    re = a[:, 0] * b[:, 0] + a[:, 1] * b[:, 1] + a[:, 2] * b[:, 2] + a[:, 3] * b[:, 3]
    im = (
        a[:, 0] * b[:, 1]
        - a[:, 1] * b[:, 0]
        + a[:, 2] * b[:, 3]
        - a[:, 3] * b[:, 2]
    )
    return re + 1j * im


def connection_deltas(s3: np.ndarray) -> np.ndarray:
    """Discrete Hopf connection: Δθ_i = arg⟨Γ_i, Γ_{i+1}⟩ ∈ (−π, π]."""
    z = _herm_prod(s3, np.roll(s3, -1, axis=0))
    return np.angle(z)


def unwrap_connection_winding(s3: np.ndarray) -> float:
    """Continuously unwrapped net connection W (radians)."""
    return float(np.sum(connection_deltas(s3)))


def energy_geo(x: np.ndarray) -> float:
    """Smooth S² geodesic-angle²: Σ(1 − ⟨π_i, π_{i+1}⟩)."""
    _s3, s2 = hopf_transform(x)
    dots = np.sum(s2 * np.roll(s2, -1, axis=0), axis=1)
    return float(np.sum(1.0 - dots))


def energy_pi(x: np.ndarray) -> float:
    """Chordal ‖Δπ‖² (= 2 E_geo). Kept as diagnostic alias."""
    return 2.0 * energy_geo(x)


def energy_angle(x: np.ndarray) -> float:
    """S³ adjacent Dirichlet: Σ(1 − Re⟨Γ_i, Γ_{i+1}⟩). Circle attractor with E_W."""
    s3 = stereographic_r3_to_s3(x)
    z = _herm_prod(s3, np.roll(s3, -1, axis=0))
    return float(np.sum(1.0 - np.real(z)))


def energy_winding(x: np.ndarray) -> float:
    """Once-around pin from unwrapped connection W (no per-edge arg penalty)."""
    s3 = stereographic_r3_to_s3(x)
    w = unwrap_connection_winding(s3)
    target = (2.0 * np.pi) if abs(w - 2.0 * np.pi) <= abs(w + 2.0 * np.pi) else (
        -2.0 * np.pi
    )
    return (w - target) ** 2


def energy_smooth(x: np.ndarray) -> float:
    """Spirograph fairing: second differences of π on S²."""
    _s3, s2 = hopf_transform(x)
    lap = np.roll(s2, -1, axis=0) - 2.0 * s2 + np.roll(s2, 1, axis=0)
    return float(np.sum(lap * lap))


def hopf_spread(x: np.ndarray) -> float:
    _s3, s2 = hopf_transform(x)
    mu = s2.mean(axis=0)
    d = s2 - mu
    return float(np.mean(np.sum(d * d, axis=1)))


def connection_winding_turns(x: np.ndarray) -> float:
    """Net Hopf connection winding W/(2π)."""
    s3 = stereographic_r3_to_s3(x)
    return unwrap_connection_winding(s3) / (2.0 * np.pi)


def choose_chart_pole(s2: np.ndarray) -> str:
    """Pick N/S pole farthest from the π-cloud (max min chordal distance)."""
    z = s2[:, 2]
    min_dist_n = float(np.min(1.0 - z))
    min_dist_s = float(np.min(1.0 + z))
    return "north" if min_dist_n >= min_dist_s else "south"


def chart_loops_about_zero(s2: np.ndarray, *, pole: str | None = None) -> float:
    """Stereographic chart winding of π(Γ) about the origin."""
    if pole is None:
        pole = choose_chart_pole(s2)
    uv = stereographic_s2_to_r2(s2, pole=pole)
    if not np.all(np.isfinite(uv)):
        return float("nan")
    rad = np.linalg.norm(uv, axis=1)
    ok = rad < 50.0
    if int(np.count_nonzero(ok)) < 4:
        return float("nan")
    ang = np.arctan2(uv[ok, 1], uv[ok, 0])
    d = np.diff(ang)
    if int(np.count_nonzero(ok)) >= len(s2) - 2:
        d = np.append(d, (ang[0] - ang[-1]))
    d = (d + np.pi) % (2.0 * np.pi) - np.pi
    return float(np.sum(d) / (2.0 * np.pi))


def s2_readout(x: np.ndarray) -> dict:
    _s3, s2 = hopf_transform(x)
    pole = choose_chart_pole(s2)
    uv = stereographic_s2_to_r2(s2, pole=pole)
    return {
        "spread": hopf_spread(x),
        "W": connection_winding_turns(x),
        "loops": chart_loops_about_zero(s2, pole=pole),
        "pole": pole,
        "s2": s2,
        "uv": uv,
    }


def total_energy(
    x: np.ndarray,
    *,
    eps_angle: float = DEFAULT_EPS_ANGLE,
    eps_w: float = DEFAULT_EPS_W,
    eps_smooth: float = DEFAULT_EPS_SMOOTH,
    w_thick: float = 0.0,
    tau: float = DEFAULT_TAU,
) -> float:
    e = (
        energy_geo(x)
        + float(eps_angle) * energy_angle(x)
        + float(eps_w) * energy_winding(x)
        + float(eps_smooth) * energy_smooth(x)
    )
    if w_thick > 0.0:
        e += w_thick * energy_thickness(x, tau=tau)
    return e


def _energy_shape(
    x: np.ndarray,
    *,
    eps_smooth: float,
    w_thick: float,
    tau: float,
) -> float:
    """S² collapse + fairing (+ thick): force stays in T⊥."""
    e = energy_geo(x) + float(eps_smooth) * energy_smooth(x)
    if w_thick > 0.0:
        e += w_thick * energy_thickness(x, tau=tau)
    return e


def _energy_fiber(
    x: np.ndarray,
    *,
    eps_angle: float,
    eps_w: float,
) -> float:
    """S³ angle + winding: needs tangential motion to uniformize on a fiber."""
    return float(eps_angle) * energy_angle(x) + float(eps_w) * energy_winding(x)


def _grad_fd_of(fn, x: np.ndarray, h: float = FD_H) -> np.ndarray:
    g = np.zeros_like(x)
    for i in range(len(x)):
        for k in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, k] += h
            xm[i, k] -= h
            g[i, k] = (fn(xp) - fn(xm)) / (2.0 * h)
    return g


def grad_fd(
    x: np.ndarray,
    *,
    eps_angle: float = DEFAULT_EPS_ANGLE,
    eps_w: float = DEFAULT_EPS_W,
    eps_smooth: float = DEFAULT_EPS_SMOOTH,
    w_thick: float = 0.0,
    tau: float = DEFAULT_TAU,
    h: float = FD_H,
) -> np.ndarray:
    """Shape ∇ in T⊥; fiber ∇ keeps tangential so once-around can equalize."""
    g_shape = _grad_fd_of(
        lambda y: _energy_shape(
            y, eps_smooth=eps_smooth, w_thick=w_thick, tau=tau
        ),
        x,
        h=h,
    )
    g_fiber = _grad_fd_of(
        lambda y: _energy_fiber(y, eps_angle=eps_angle, eps_w=eps_w),
        x,
        h=h,
    )
    g_shape = project_normal_plane(drop_dilation(g_shape, x), x)
    g_fiber = drop_dilation(g_fiber, x)
    return g_shape + g_fiber


def drop_dilation(g: np.ndarray, x: np.ndarray) -> np.ndarray:
    num = float(np.sum(g * x))
    den = float(np.sum(x * x))
    if den < 1e-30:
        return g
    return g - (num / den) * x


def project_normal_plane(g: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Strip tangential component: keep null/binormal (Bishop e1,e2) plane."""
    T, _e1, _e2 = bishop_frame_closed(x)
    out = np.zeros_like(g)
    for i in range(len(g)):
        out[i] = g[i] - float(np.dot(g[i], T[i])) * T[i]
    return out


def grad_split_fractions(g: np.ndarray, x: np.ndarray) -> dict[str, float]:
    T, e1, e2 = bishop_frame_closed(x)
    t_acc = e1_acc = e2_acc = 0.0
    n_acc = 0
    for i in range(len(x)):
        gn = float(np.linalg.norm(g[i]))
        if gn < G_FLOOR:
            continue
        t_acc += abs(float(np.dot(g[i], T[i]))) / gn
        e1_acc += abs(float(np.dot(g[i], e1[i]))) / gn
        e2_acc += abs(float(np.dot(g[i], e2[i]))) / gn
        n_acc += 1
    if n_acc == 0:
        return {"T": float("nan"), "e1": float("nan"), "e2": float("nan"), "n": 0}
    return {
        "T": t_acc / n_acc,
        "e1": e1_acc / n_acc,
        "e2": e2_acc / n_acc,
        "n": n_acc,
    }


def pca_axes(x: np.ndarray) -> tuple[np.ndarray, str]:
    """Return normalized PCA eigenvalues and a coarse shape tag."""
    y = x - x.mean(axis=0)
    c = (y.T @ y) / max(len(x), 1)
    w = np.sort(np.linalg.eigvalsh(c))[::-1]
    w = np.maximum(w, 0.0)
    s = float(np.sum(w)) + 1e-30
    frac = w / s
    if frac[0] > 0.92:
        tag = "line"
    elif frac[2] < 0.05 and frac[1] > 0.15:
        tag = "planar"
    else:
        tag = "spatial"
    return frac, tag


def roundness(x: np.ndarray) -> float:
    """1 = round planar circle (equal in-plane PCA); 0 = degenerate."""
    frac, tag = pca_axes(x)
    if tag == "line":
        return float(frac[1] / max(frac[0], 1e-30))
    return float(min(frac[0], frac[1]) / max(frac[0], frac[1], 1e-30))


def flow(
    x0: np.ndarray,
    *,
    n_steps: int = 25,
    dt: float = 0.05,
    eps_angle: float = DEFAULT_EPS_ANGLE,
    eps_w: float = DEFAULT_EPS_W,
    eps_smooth: float = DEFAULT_EPS_SMOOTH,
    w_thick: float = 0.0,
    tau: float = DEFAULT_TAU,
    sobolev_s: float = 1.0,
    sobolev_lam: float = 8.0,
) -> tuple[np.ndarray, list[dict]]:
    x = center_and_scale(np.asarray(x0, dtype=float), 1.0)
    hist: list[dict] = []
    kw = dict(eps_angle=eps_angle, eps_w=eps_w, eps_smooth=eps_smooth, tau=tau)
    for it in range(n_steps + 1):
        eg = energy_geo(x)
        ea = energy_angle(x)
        ew = energy_winding(x)
        es = energy_smooth(x)
        Et = energy_thickness(x, tau=tau) if w_thick > 0 else 0.0
        ms = min_seg_distance(x)
        ebar = mean_edge_length(x)
        frac, tag = pca_axes(x)
        hist.append(
            {
                "iter": it,
                "E_geo": eg,
                "E_angle": ea,
                "E_W": ew,
                "E_smooth": es,
                "E_pi": 2.0 * eg,
                "E_thick": Et,
                "E": (
                    eg
                    + eps_angle * ea
                    + eps_w * ew
                    + eps_smooth * es
                    + w_thick * Et
                ),
                "spread": hopf_spread(x),
                "min_seg": ms,
                "seg_over_edge": ms / max(ebar, 1e-12),
                "pca": frac,
                "shape": tag,
                "round": roundness(x),
            }
        )
        if it == n_steps:
            break
        # grad_fd already: T⊥(shape) + fiber (tangential kept for uniformization)
        g = drop_dilation(grad_fd(x, w_thick=w_thick, **kw), x)
        v = sobolev_precond_h(g, lam=sobolev_lam, s=sobolev_s)
        vn = float(np.max(np.linalg.norm(v, axis=1)))
        if vn < 1e-15:
            break
        step = dt / vn
        E0 = hist[-1]["E"]
        accepted = False
        for _ in range(10):
            trial = center_and_scale(x - step * v, 1.0)
            Etot = total_energy(trial, w_thick=w_thick, **kw)
            if Etot <= E0 * 1.0000001:
                x = trial
                accepted = True
                break
            step *= 0.5
        if not accepted:
            break
    return x, hist


def _fmt_split(sp: dict[str, float]) -> str:
    if sp["n"] == 0:
        return "T/e1/e2=n/a"
    return f"T={sp['T']:.2f} e1={sp['e1']:.2f} e2={sp['e2']:.2f}"


def measure_splits(
    x: np.ndarray,
    *,
    eps_angle: float = DEFAULT_EPS_ANGLE,
    eps_w: float = DEFAULT_EPS_W,
    eps_smooth: float = DEFAULT_EPS_SMOOTH,
    tau: float = DEFAULT_TAU,
) -> dict:
    x = center_and_scale(x, 1.0)
    kw = dict(eps_angle=eps_angle, eps_w=eps_w, eps_smooth=eps_smooth, tau=tau)
    gh = grad_fd(x, w_thick=0.0, **kw)
    gh = drop_dilation(gh, x)
    gh_p = project_normal_plane(gh, x)
    g_thick = np.zeros_like(x)
    h = FD_H
    for i in range(len(x)):
        for k in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, k] += h
            xm[i, k] -= h
            g_thick[i, k] = (
                energy_thickness(xp, tau=tau) - energy_thickness(xm, tau=tau)
            ) / (2.0 * h)
    g_thick = drop_dilation(g_thick, x)
    return {
        "hopf_raw": grad_split_fractions(gh, x),
        "hopf_Tperp": grad_split_fractions(gh_p, x),
        "thick": grad_split_fractions(g_thick, x),
        "E_geo": energy_geo(x),
        "E_angle": energy_angle(x),
        "E_W": energy_winding(x),
        "E_smooth": energy_smooth(x),
        "rms_gh": float(np.sqrt(np.mean(np.sum(gh_p * gh_p, axis=1)))),
    }


def ellipse_seed(n_out: int = 48, a: float = 1.6, b: float = 0.45) -> np.ndarray:
    """Planar ellipse — W≈2π already; E_∠+E_W should circularize."""
    t = np.linspace(0.0, 2.0 * np.pi, n_out, endpoint=False)
    return center_and_scale(
        np.stack([a * np.cos(t), b * np.sin(t), np.zeros(n_out)], 1), 1.0
    )


def run_probes(*, n: int = 20, n_steps: int = 25) -> None:
    print(
        f"hopf-as-bend probes "
        f"(E_geo + {DEFAULT_EPS_ANGLE:g} E_∠ + {DEFAULT_EPS_W:g} E_W + "
        f"{DEFAULT_EPS_SMOOTH:g} E_s, ∇ in T⊥):"
    )
    curves = [
        ("circle", circle_seed(n)),
        ("ellipse", ellipse_seed(n)),
        ("stadium", stadium_seed(n)),
        ("3_1", torus_knot_seed(n, 2, 3)),
    ]
    for name, x0 in curves:
        x0 = center_and_scale(x0, 1.0)
        sp = measure_splits(x0)
        print(
            f"  {name}: Egeo={sp['E_geo']:.3e} E∠={sp['E_angle']:.3e} "
            f"EW={sp['E_W']:.3e} Es={sp['E_smooth']:.3e}  "
            f"raw[{_fmt_split(sp['hopf_raw'])}]  "
            f"T⊥[{_fmt_split(sp['hopf_Tperp'])}]"
        )
        xb, hb = flow(x0, n_steps=n_steps, w_thick=0.0)
        xt, ht = flow(x0, n_steps=n_steps, w_thick=DEFAULT_W_THICK)
        print(
            f"    bare:  Egeo {hb[0]['E_geo']:.3e}→{hb[-1]['E_geo']:.3e}  "
            f"E∠ {hb[0]['E_angle']:.3e}→{hb[-1]['E_angle']:.3e}  "
            f"shape {hb[0]['shape']}→{hb[-1]['shape']}  "
            f"round {hb[0]['round']:.2f}→{hb[-1]['round']:.2f}  "
            f"seg/ē {hb[0]['seg_over_edge']:.2f}→{hb[-1]['seg_over_edge']:.2f}"
        )
        print(
            f"    +thick: Egeo {ht[0]['E_geo']:.3e}→{ht[-1]['E_geo']:.3e}  "
            f"shape {ht[-1]['shape']} round {ht[-1]['round']:.2f}  "
            f"seg/ē {ht[0]['seg_over_edge']:.2f}→{ht[-1]['seg_over_edge']:.2f}"
        )
        del xb, xt

    xc = center_and_scale(circle_seed(n), 1.0)
    assert energy_geo(xc) < 1e-8
    assert energy_winding(xc) < 1e-6, f"circle EW={energy_winding(xc)}"
    # Circle fiber: E_∠ = n(1 − cos(2π/n)) > 0; just require flow stays planar null.
    _x1, h1 = flow(xc, n_steps=8, w_thick=0.0)
    assert h1[-1]["E_geo"] < 1e-6
    assert h1[-1]["shape"] == "planar"
    assert h1[-1]["round"] > 0.95

    xe = center_and_scale(ellipse_seed(n), 1.0)
    xeb, heb = flow(xe, n_steps=max(n_steps, 40), w_thick=0.0)
    assert heb[-1]["E_geo"] < heb[0]["E_geo"] * 0.2
    assert heb[-1]["shape"] != "line"
    assert heb[-1]["round"] > 0.80, (
        f"ellipse should circularize: round={heb[-1]['round']:.2f}"
    )
    del xeb

    xs = center_and_scale(stadium_seed(n), 1.0)
    xsb, hsb = flow(xs, n_steps=n_steps, w_thick=0.0)
    assert hsb[-1]["E"] < hsb[0]["E"] * 0.98
    assert hsb[-1]["shape"] != "line", (
        f"stadium bare ended as line PCA={hsb[-1]['pca']}"
    )
    del xsb
    print("OK")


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


def _plot_curve3(ax, x: np.ndarray, color: str = "C3") -> None:
    yy = np.vstack([x, x[:1]])
    ax.plot(yy[:, 0], yy[:, 1], yy[:, 2], color=color, lw=1.4)


def _plot_s2(ax, s2: np.ndarray) -> None:
    u = np.linspace(0, 2 * np.pi, 36)
    v = np.linspace(0, np.pi, 18)
    xs = np.outer(np.cos(u), np.sin(v))
    ys = np.outer(np.sin(u), np.sin(v))
    zs = np.outer(np.ones_like(u), np.cos(v))
    ax.plot_wireframe(xs, ys, zs, color="0.85", linewidth=0.25, alpha=0.55)
    ss = np.vstack([s2, s2[:1]])
    ax.plot(ss[:, 0], ss[:, 1], ss[:, 2], "C0-", lw=1.5)
    ax.scatter(s2[0, 0], s2[0, 1], s2[0, 2], c="C3", s=14, zorder=5)
    ax.set_xlim(-1.05, 1.05)
    ax.set_ylim(-1.05, 1.05)
    ax.set_zlim(-1.05, 1.05)
    ax.set_box_aspect((1, 1, 1))
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_zticks([])


def _plot_stereo(ax, uv: np.ndarray, *, pole: str) -> None:
    """2D stereographic chart of π (cusps visible here)."""
    ok = np.all(np.isfinite(uv), axis=1)
    rad = np.linalg.norm(uv, axis=1)
    ok &= rad < 20.0
    if int(np.count_nonzero(ok)) < 2:
        ax.text(0.5, 0.5, "pole hit", ha="center", va="center", transform=ax.transAxes)
        ax.set_xticks([])
        ax.set_yticks([])
        return
    pts = uv[ok]
    yy = np.vstack([pts, pts[:1]]) if int(np.count_nonzero(ok)) == len(uv) else pts
    ax.plot(yy[:, 0], yy[:, 1], "C0-", lw=1.2)
    ax.scatter(pts[0, 0], pts[0, 1], c="C3", s=14, zorder=5)
    ax.axhline(0, color="0.85", lw=0.5)
    ax.axvline(0, color="0.85", lw=0.5)
    m = float(np.max(np.abs(pts))) + 0.05
    ax.set_xlim(-m, m)
    ax.set_ylim(-m, m)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])


def _fmt_loop(v: float) -> str:
    if v != v:
        return "nan"
    return f"{v:+.2f}"


def write_sheet(
    out_dir: str | Path,
    *,
    n: int = 32,
    n_plot: int = 96,
    n_steps: int = 40,
) -> Path:
    """Flow at `n` (FD cost), resample to `n_plot` for drawings.

    Layout per row: R³ before/bare/thick | S² bare | stereo before/bare.
    """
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

    def hi(x: np.ndarray) -> np.ndarray:
        return center_and_scale(_resample_closed(x, n_plot), 1.0)

    ncol = 6
    rows_meta: list[dict] = []
    fig = plt.figure(figsize=(15.0, 13.0))
    for row, (name, maker) in enumerate(makers):
        x0 = center_and_scale(maker(), 1.0)
        gh = project_normal_plane(
            drop_dilation(grad_fd(x0, w_thick=0.0), x0), x0
        )
        sp_T = grad_split_fractions(gh, x0)
        xb, hb = flow(x0, n_steps=n_steps, w_thick=0.0)
        xt, ht = flow(
            x0, n_steps=max(12, n_steps // 3), w_thick=DEFAULT_W_THICK
        )
        x0p, xbp, xtp = hi(x0), hi(xb), hi(xt)
        r0 = s2_readout(x0p)
        rb = s2_readout(xbp)
        rt = s2_readout(xtp)

        meta = {
            "name": name,
            "n": n,
            "n_plot": n_plot,
            "Egeo0": hb[0]["E_geo"],
            "Eang0": hb[0]["E_angle"],
            "EW0": hb[0]["E_W"],
            "Es0": hb[0]["E_smooth"],
            "Egeob": hb[-1]["E_geo"],
            "Eangb": hb[-1]["E_angle"],
            "EWb": hb[-1]["E_W"],
            "Esb": hb[-1]["E_smooth"],
            "Egeot": ht[-1]["E_geo"],
            "Eangt": ht[-1]["E_angle"],
            "EWt": ht[-1]["E_W"],
            "Est": ht[-1]["E_smooth"],
            "seg0": hb[0]["seg_over_edge"],
            "seg_b": hb[-1]["seg_over_edge"],
            "seg_t": ht[-1]["seg_over_edge"],
            "shape_b": hb[-1]["shape"],
            "shape_t": ht[-1]["shape"],
            "round_b": hb[-1]["round"],
            "round_t": ht[-1]["round"],
            "W0": r0["W"],
            "Wb": rb["W"],
            "Wt": rt["W"],
            "loops0": r0["loops"],
            "loops_b": rb["loops"],
            "loops_t": rt["loops"],
            "pole0": r0["pole"],
            "pole_b": rb["pole"],
            "split_Tperp": sp_T,
        }
        rows_meta.append(meta)
        print(
            f"  {name} n={n}→plot {n_plot}: "
            f"Egeo {meta['Egeo0']:.3e}→{meta['Egeob']:.3e}/{meta['Egeot']:.3e}  "
            f"E∠ {meta['Eang0']:.3e}→{meta['Eangb']:.3e}  "
            f"W {meta['W0']:+.2f}→{meta['Wb']:+.2f}/{meta['Wt']:+.2f}  "
            f"bare {meta['shape_b']} r={meta['round_b']:.2f}  "
            f"seg/ē {meta['seg0']:.2f}→{meta['seg_b']:.2f}/{meta['seg_t']:.2f}"
        )

        panels = [
            (
                x0p,
                f"{name} before\nn_flow={n} n_plot={n_plot}\n"
                f"Egeo={meta['Egeo0']:.2e} E∠={meta['Eang0']:.2e}",
            ),
            (
                xbp,
                f"bare geo+∠+W+s\n{meta['shape_b']} r={meta['round_b']:.2f}\n"
                f"Egeo={meta['Egeob']:.2e} E∠={meta['Eangb']:.2e}",
            ),
            (
                xtp,
                f"+thick\n{meta['shape_t']} r={meta['round_t']:.2f}\n"
                f"Egeo={meta['Egeot']:.2e} seg/ē={meta['seg_t']:.2f}",
            ),
        ]
        nrow = len(makers)
        for col, (xx, title) in enumerate(panels):
            ax = fig.add_subplot(nrow, ncol, row * ncol + col + 1, projection="3d")
            _plot_curve3(ax, xx)
            ax.set_title(title, fontsize=7)
            _set_equal_3d(ax, xx)

        ax = fig.add_subplot(nrow, ncol, row * ncol + 4, projection="3d")
        _plot_s2(ax, rb["s2"])
        ax.set_title(
            f"S² bare ({rb['pole'][0]})\n"
            f"W/2π={rb['W']:+.2f}  loops={_fmt_loop(rb['loops'])}\n"
            f"spread={rb['spread']:.2e}",
            fontsize=7,
        )

        for col, (rd, label) in enumerate(
            [(r0, "stereo before"), (rb, "stereo bare")]
        ):
            ax = fig.add_subplot(nrow, ncol, row * ncol + 5 + col)
            _plot_stereo(ax, rd["uv"], pole=rd["pole"])
            ax.set_title(
                f"{label} ({rd['pole'][0]})\n"
                f"loops={_fmt_loop(rd['loops'])} spread={rd['spread']:.2e}",
                fontsize=7,
            )

    fig.suptitle(
        rf"Hopf-as-bend  $E=E_{{\mathrm{{geo}}}}+\varepsilon_\angle E_\angle+"
        rf"\varepsilon_W E_W+\varepsilon_s E_{{\mathrm{{smooth}}}}$  "
        rf"($\varepsilon_\angle={DEFAULT_EPS_ANGLE:g}$, "
        rf"$\varepsilon_W={DEFAULT_EPS_W:g}$, "
        rf"$\varepsilon_s={DEFAULT_EPS_SMOOTH:g}$), "
        rf"$\nabla\in T^\perp$, flow n={n}, plot n={n_plot}",
        fontsize=11,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    png = out / "hopf_dirichlet_unwind_sheet.png"
    fig.savefig(png, dpi=130, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {png}")

    fig2, axes = plt.subplots(
        1, len(rows_meta), figsize=(3.2 * len(rows_meta), 3.2), sharey=True
    )
    if len(rows_meta) == 1:
        axes = [axes]
    for ax, m in zip(axes, rows_meta):
        sp = m["split_Tperp"]
        ax.bar(
            [-0.22, 0.0, 0.22],
            [sp["T"], sp["e1"], sp["e2"]],
            width=0.2,
            color=["C0", "C1", "C2"],
            label=["T", "e1", "e2"],
        )
        ax.set_xticks([0])
        ax.set_xticklabels(["Hopf T⊥"])
        ax.set_ylim(0, 1.05)
        ax.set_title(
            f"{m['name']}\nW {m['W0']:+.2f}→{m['Wb']:+.2f}", fontsize=9
        )
        ax.grid(True, axis="y", alpha=0.3)
    axes[0].legend(fontsize=7, loc="upper right")
    fig2.suptitle(
        "Bishop split of T⊥-projected Hopf ∇", fontsize=11
    )
    fig2.tight_layout()
    png2 = out / "hopf_dirichlet_grad_split.png"
    fig2.savefig(png2, dpi=130, bbox_inches="tight")
    plt.close(fig2)
    print(f"wrote {png2}")

    md = out / "README.md"
    lines = [
        "# Hopf-as-bend unwind (S² geo + S³ angle)",
        "",
        r"$E=E_{\mathrm{geo}}+\varepsilon_\angle E_\angle+\varepsilon_W E_W+"
        r"\varepsilon_s E_{\mathrm{smooth}}$, $\nabla\in T^\perp$.",
        "",
        f"flow n={n}, plot n={n_plot}, steps={n_steps}, "
        f"ε_∠={DEFAULT_EPS_ANGLE:g}, ε_W={DEFAULT_EPS_W:g}, "
        f"ε_s={DEFAULT_EPS_SMOOTH:g}.",
        "",
        f"Sheets: [`{png.name}`]({png.name}), [`{png2.name}`]({png2.name})",
        "",
        "| curve | Egeo0→bare | E∠0→bare | W0→bare/+tp | shape/round bare | seg/ē 0→bare/+tp |",
        "|---|---|---|---|---|---|",
    ]
    for m in rows_meta:
        lines.append(
            f"| {m['name']} | {m['Egeo0']:.3e}→{m['Egeob']:.3e} | "
            f"{m['Eang0']:.3e}→{m['Eangb']:.3e} | "
            f"{m['W0']:+.2f}→{m['Wb']:+.2f}/{m['Wt']:+.2f} | "
            f"{m['shape_b']}/{m['round_b']:.2f} | "
            f"{m['seg0']:.2f}→{m['seg_b']:.2f}/{m['seg_t']:.2f} |"
        )
    lines.append("")
    md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {md}")
    return png


def main() -> None:
    global DEFAULT_EPS_ANGLE, DEFAULT_EPS_W, DEFAULT_EPS_SMOOTH
    ap = argparse.ArgumentParser(description="Hopf-as-bend S²/S³ unwind")
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--sheet", action="store_true")
    ap.add_argument("--n", type=int, default=0, help="flow sample count")
    ap.add_argument("--n-plot", type=int, default=0, help="display resample count")
    ap.add_argument("--steps", type=int, default=0)
    ap.add_argument("--eps-angle", type=float, default=DEFAULT_EPS_ANGLE)
    ap.add_argument("--eps-w", type=float, default=DEFAULT_EPS_W)
    ap.add_argument("--eps-smooth", type=float, default=DEFAULT_EPS_SMOOTH)
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()
    DEFAULT_EPS_ANGLE = float(args.eps_angle)
    DEFAULT_EPS_W = float(args.eps_w)
    DEFAULT_EPS_SMOOTH = float(args.eps_smooth)
    if args.sheet:
        n = args.n if args.n > 0 else 32
        n_plot = args.n_plot if args.n_plot > 0 else 96
        steps = args.steps if args.steps > 0 else 40
        out = args.out or str(ROOT / "build/hopf_variation_frames")
        write_sheet(out, n=n, n_plot=n_plot, n_steps=steps)
        return
    n = args.n if args.n > 0 else 20
    steps = args.steps if args.steps > 0 else 25
    run_probes(n=n, n_steps=steps)


if __name__ == "__main__":
    main()
