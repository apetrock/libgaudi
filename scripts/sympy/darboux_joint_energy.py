#!/usr/bin/env python3
"""Joint (M, γ) unknotting bulk — Darboux stripe on a real discrete surface.

Framing:
  Goal = unknot.
  Hypothesis: knot = stripe/geodesic on higher-order M_g (not canal/Frenet).
  Method: E(M) + E(γ|M) + embed(M); both move; TP/Wr² diagnostics only.

State:
  Coarse annular strip mesh M_h bootstrapped from a polyline γ, then freed.
  Stripe = middle transverse row (γ ⊂ M by construction as mesh vertices).

Bulk (no curve–curve TP/Wr terms):
  E(M)     = discrete Willmore ∝ Σ A_i |H_i|²
  E(γ|M)   = Σ w κ_g²   (Darboux geodesic curvature of the stripe on M)
  E_embed  = soft face–face barrier on M (sheet self-avoidance)

Run:
  python3 scripts/sympy/darboux_joint_energy.py --probes
  python3 scripts/sympy/darboux_joint_energy.py --sheet
"""

from __future__ import annotations

import argparse
import os
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from dupin_effective_energy import (  # noqa: E402
    anti_parallel_strands,
    energy_tp_diag,
)
from lie_gagliardo_ab import discrete_frenet  # noqa: E402
from lie_rolling_connection import (  # noqa: E402
    center_and_scale,
    discrete_writhe,
    rms_radius,
)
from lie_rolling_willmore import helix_stadium, min_self_distance  # noqa: E402
from mobius_knot_energy import discrete_circle  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]


@dataclass
class StripMesh:
    """Annular strip: n along stripe × m transverse. Stripe row = m//2."""

    V: np.ndarray  # (n*m, 3)
    n: int
    m: int
    faces: np.ndarray  # (F, 3) int

    @property
    def stripe_idx(self) -> np.ndarray:
        j = self.m // 2
        return np.arange(self.n) * self.m + j

    def stripe(self) -> np.ndarray:
        return self.V[self.stripe_idx].copy()

    def reshape(self) -> np.ndarray:
        return self.V.reshape(self.n, self.m, 3)


def _vertex(i: int, j: int, n: int, m: int) -> int:
    return (i % n) * m + j


def build_strip_faces(n: int, m: int) -> np.ndarray:
    faces = []
    for i in range(n):
        for j in range(m - 1):
            a = _vertex(i, j, n, m)
            b = _vertex(i, j + 1, n, m)
            c = _vertex(i + 1, j, n, m)
            d = _vertex(i + 1, j + 1, n, m)
            faces.append((a, c, b))
            faces.append((b, c, d))
    return np.asarray(faces, dtype=np.int64)


def bootstrap_strip(
    gamma: np.ndarray, *, m: int = 5, half_width: float | None = None
) -> StripMesh:
    """Bootstrap M from γ by offsetting in the binormal (init only — then free).

    Binormal ribbon: for a round circle this is a cylindrical strip on which the
    centerline is a Darboux geodesic (κ_g=0, κ_n=κ). Normal-plane (canal-like)
    offset would make a planar annulus where κ_g=κ — wrong embedding order.
    """
    n = len(gamma)
    _kappa, N = discrete_frenet(gamma)
    T = np.roll(gamma, -1, 0) - gamma
    Tn = np.linalg.norm(T, axis=1, keepdims=True)
    T = T / np.maximum(Tn, 1e-15)
    B = np.cross(T, N)
    Bn = np.linalg.norm(B, axis=1, keepdims=True)
    B = B / np.maximum(Bn, 1e-15)
    # Stabilize where Frenet flops: pick any unit ⊥ T.
    for i in range(n):
        if Bn[i, 0] < 0.5:
            helper = np.array([0.0, 0.0, 1.0])
            if abs(float(np.dot(T[i], helper))) > 0.9:
                helper = np.array([0.0, 1.0, 0.0])
            b = np.cross(T[i], helper)
            b = b / max(float(np.linalg.norm(b)), 1e-15)
            B[i] = b

    rms = rms_radius(gamma)
    hw = 0.2 * rms if half_width is None else half_width
    offsets = np.linspace(-hw, hw, m)
    V = np.zeros((n * m, 3))
    for i in range(n):
        for j, o in enumerate(offsets):
            V[i * m + j] = gamma[i] + o * B[i]
    return StripMesh(V=V, n=n, m=m, faces=build_strip_faces(n, m))


def face_geometry(
    V: np.ndarray, faces: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    a, b, c = V[faces[:, 0]], V[faces[:, 1]], V[faces[:, 2]]
    cr = np.cross(b - a, c - a)
    area = 0.5 * np.linalg.norm(cr, axis=1)
    nrm = cr / np.maximum(2.0 * area[:, None], 1e-30)
    bary = (a + b + c) / 3.0
    return area, nrm, bary


def vertex_normals_areas(
    V: np.ndarray, faces: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    area, nrm, _ = face_geometry(V, faces)
    vn = np.zeros_like(V)
    va = np.zeros(len(V))
    for f, (A, n) in enumerate(zip(area, nrm)):
        for k in faces[f]:
            vn[k] += A * n
            va[k] += A / 3.0
    nn = np.linalg.norm(vn, axis=1, keepdims=True)
    vn = vn / np.maximum(nn, 1e-30)
    return vn, va


def discrete_willmore(V: np.ndarray, faces: np.ndarray) -> float:
    """Σ A_i |H_i|² with cotan-style mean-curvature vector proxy."""
    nv = len(V)
    Hn = np.zeros_like(V)
    # Build edge → opposite angles in adjacent faces (one-ring cotan).
    # For each face, accumulate (cot α) contributions on edges.
    area, nrm, _ = face_geometry(V, faces)
    # Per-vertex dual area
    va = np.zeros(nv)
    for f_idx, f in enumerate(faces):
        A = area[f_idx]
        for k in f:
            va[k] += A / 3.0
        # Cotan Laplacian contributions within the triangle
        for i0, i1, i2 in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            p0, p1, p2 = V[f[i0]], V[f[i1]], V[f[i2]]
            u = p0 - p2
            v = p1 - p2
            un = float(np.linalg.norm(u))
            vn = float(np.linalg.norm(v))
            if un < 1e-14 or vn < 1e-14:
                continue
            cos_a = float(np.dot(u, v) / (un * vn))
            cos_a = float(np.clip(cos_a, -1.0, 1.0))
            sin_a = float(np.sqrt(max(0.0, 1.0 - cos_a * cos_a)))
            cot = cos_a / max(sin_a, 1e-8)
            Hn[f[i0]] += cot * (p1 - p0)
            Hn[f[i1]] += cot * (p0 - p1)

    # Mean curvature vector ≈ Hn / (2 A); energy Σ A |H|² = Σ |Hn|² / (4 A)
    E = 0.0
    for i in range(nv):
        A = max(va[i], 1e-12)
        E += float(np.dot(Hn[i], Hn[i])) / (4.0 * A)
    return E


def stripe_geodesic_kappa2(mesh: StripMesh) -> float:
    """Darboux κ_g² of the stripe path: turning in the surface tangent plane."""
    idx = mesh.stripe_idx
    X = mesh.V[idx]
    vn, _ = vertex_normals_areas(mesh.V, mesh.faces)
    n = mesh.n
    E = 0.0
    for i in range(n):
        im, ip = (i - 1) % n, (i + 1) % n
        nrm = vn[idx[i]]
        e0 = X[i] - X[im]
        e1 = X[ip] - X[i]
        # Project to tangent plane
        e0t = e0 - np.dot(e0, nrm) * nrm
        e1t = e1 - np.dot(e1, nrm) * nrm
        l0 = float(np.linalg.norm(e0t))
        l1 = float(np.linalg.norm(e1t))
        if l0 < 1e-14 or l1 < 1e-14:
            continue
        u0 = e0t / l0
        u1 = e1t / l1
        c = float(np.clip(np.dot(u0, u1), -1.0, 1.0))
        # Signed turning via surface normal
        s = float(np.dot(nrm, np.cross(u0, u1)))
        ang = float(np.arctan2(s, c))
        ds = 0.5 * (l0 + l1)
        kg = ang / max(ds, 1e-12)
        E += kg * kg * ds
    return float(E)


def face_embed_energy(
    V: np.ndarray,
    faces: np.ndarray,
    *,
    skip_ring: int = 2,
    n: int = 0,
    m: int = 0,
    p: float = 2.0,
    eps: float = 1e-4,
) -> float:
    """Soft barrier between face barycenters that are far apart on the strip grid."""
    area, _nrm, bary = face_geometry(V, faces)
    F = len(faces)
    # Face grid index (i, j-edge): faces come in pairs per cell (i, j)
    # Approximate adjacency via shared vertices; non-adjacent if no shared verts
    # and circumferential ring distance > skip_ring.
    E = 0.0
    # Precompute face → set of verts
    # O(F²) ok for small F
    for a in range(F):
        va = set(int(x) for x in faces[a])
        ia = faces[a][0] // max(m, 1)
        for b in range(a + 1, F):
            vb = set(int(x) for x in faces[b])
            if va & vb:
                continue
            ib = faces[b][0] // max(m, 1)
            if n > 0:
                ring = min((ia - ib) % n, (ib - ia) % n)
                if ring <= skip_ring:
                    continue
            d = float(np.linalg.norm(bary[a] - bary[b]))
            # Weight by geometric mean area
            w = float(np.sqrt(max(area[a] * area[b], 0.0)))
            E += w / (d ** p + eps)
    return float(E)


def energy_joint(
    mesh: StripMesh,
    *,
    w_M: float = 1.0,
    w_g: float = 0.5,
    w_e: float = 0.05,
) -> dict[str, float]:
    Em = discrete_willmore(mesh.V, mesh.faces)
    Eg = stripe_geodesic_kappa2(mesh)
    Ee = face_embed_energy(mesh.V, mesh.faces, n=mesh.n, m=mesh.m)
    total = w_M * Em + w_g * Eg + w_e * Ee
    return {
        "total": float(total),
        "willmore": float(Em),
        "geo": float(Eg),
        "embed": float(Ee),
    }


def diagnostics(mesh: StripMesh, **ekw) -> dict[str, float]:
    e = energy_joint(mesh, **ekw)
    gamma = mesh.stripe()
    return {
        "E_joint": e["total"],
        "willmore": e["willmore"],
        "geo": e["geo"],
        "embed": e["embed"],
        "TP_diag": energy_tp_diag(gamma),
        "Wr2": float(discrete_writhe(gamma) ** 2),
        "self": min_self_distance(gamma),
    }


def grad_V_fd(
    mesh: StripMesh, *, h: float = 1e-4, **ekw
) -> np.ndarray:
    """FD gradient w.r.t. all mesh vertices (joint: M and stripe move together)."""
    g = np.zeros_like(mesh.V)
    base = mesh.V
    for i in range(len(base)):
        for k in range(3):
            Vp, Vm = base.copy(), base.copy()
            Vp[i, k] += h
            Vm[i, k] -= h
            ep = energy_joint(StripMesh(Vp, mesh.n, mesh.m, mesh.faces), **ekw)[
                "total"
            ]
            em = energy_joint(StripMesh(Vm, mesh.n, mesh.m, mesh.faces), **ekw)[
                "total"
            ]
            g[i, k] = (ep - em) / (2.0 * h)
    return g


def joint_step(
    mesh: StripMesh,
    *,
    dt: float = 0.1,
    max_bt: int = 10,
    **ekw,
) -> tuple[StripMesh, float, float, bool]:
    """One Armijo step on all of M (stripe is middle row ⊂ M)."""
    gamma0 = mesh.stripe()
    rms0 = rms_radius(gamma0)
    E0 = energy_joint(mesh, **ekw)["total"]
    g = grad_V_fd(mesh, **ekw)
    # Pin global scale/translation of the stripe mildly via recentering after step
    dmax = float(np.max(np.linalg.norm(g, axis=1)))
    if dmax < 1e-15:
        return mesh, E0, E0, False
    delta = g / dmax
    step = dt
    best, E1, ok = mesh, E0, False
    for _ in range(max_bt):
        Vtrial = mesh.V - step * delta
        # Rescale so stripe RMS matches (keeps size gauge)
        trial = StripMesh(Vtrial, mesh.n, mesh.m, mesh.faces)
        gtr = trial.stripe()
        c = gtr.mean(axis=0)
        Vtrial = Vtrial - c
        gtr = gtr - c
        r = rms_radius(gtr)
        if r > 1e-12:
            Vtrial = Vtrial * (rms0 / r)
        trial = StripMesh(Vtrial, mesh.n, mesh.m, mesh.faces)
        Et = energy_joint(trial, **ekw)["total"]
        if Et < E1 - 1e-14:
            best, E1, ok = trial, Et, True
            break
        step *= 0.5
    return best, E0, E1, ok


def probe_circle_finite() -> None:
    gamma = center_and_scale(discrete_circle(20, 1.0), 1.0)
    mesh = bootstrap_strip(gamma, m=3, half_width=0.25)
    d = diagnostics(mesh)
    print(
        f"  circle: E={d['E_joint']:.4e} W={d['willmore']:.4e} "
        f"geo={d['geo']:.4e} embed={d['embed']:.4e} "
        f"TP={d['TP_diag']:.4e} Wr2={d['Wr2']:.4e}"
    )
    assert np.isfinite(d["E_joint"])
    assert d["geo"] < 1.0  # near-geodesic on binormal/cylindrical strip


def probe_antiparallel_embed_rises() -> None:
    """Sheet embed on M must rise as strands close — Wr² failure check.

    Weight embed so joint E tracks the repulsion channel (Willmore can move
    the other way on a thin bootstrap ribbon).
    """
    rows = []
    for gap in (0.8, 0.4, 0.22):
        gamma = center_and_scale(
            anti_parallel_strands(10, length=2.0, gap=gap), 1.0
        )
        mesh = bootstrap_strip(gamma, m=3, half_width=0.12)
        d = diagnostics(mesh, w_M=0.25, w_g=0.25, w_e=1.0)
        rows.append((gap, d))
    print("  anti-parallel joint E / embed / Wr2 / TP:")
    for gap, d in rows:
        print(
            f"    gap={gap:.2f}  E={d['E_joint']:.4e}  embed={d['embed']:.4e}  "
            f"Wr2={d['Wr2']:.4e}  TP={d['TP_diag']:.4e}"
        )
    assert rows[-1][1]["embed"] > rows[0][1]["embed"] * 1.2
    assert rows[-1][1]["E_joint"] > rows[0][1]["E_joint"] * 1.05


def probe_stadium_joint_flow() -> None:
    gamma = center_and_scale(
        helix_stadium(n_helix=8, n_cap=4, turns=2.0, length=1.6, r=0.28), 1.0
    )
    mesh = bootstrap_strip(gamma, m=3, half_width=0.18)
    d0 = diagnostics(mesh)
    acc = 0
    for _ in range(6):
        mesh, _, _, ok = joint_step(mesh, dt=0.08, w_e=0.05)
        acc += int(ok)
    d1 = diagnostics(mesh)
    print(
        f"  stadium joint E {d0['E_joint']:.4e}→{d1['E_joint']:.4e}  "
        f"W {d0['willmore']:.4e}→{d1['willmore']:.4e}  "
        f"geo {d0['geo']:.4e}→{d1['geo']:.4e}  accepts={acc}"
    )
    assert acc >= 1
    assert d1["E_joint"] < d0["E_joint"] * 0.999


def run_probes() -> None:
    print("darboux_joint_energy probes (joint M + stripe):")
    probe_circle_finite()
    probe_antiparallel_embed_rises()
    probe_stadium_joint_flow()
    print("OK")


def write_sheet(out_dir: str) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    os.makedirs(out_dir, exist_ok=True)

    def make(name: str, gamma: np.ndarray, flow: int = 0) -> tuple[str, StripMesh]:
        mesh = bootstrap_strip(gamma, m=3, half_width=0.18)
        for _ in range(flow):
            mesh, _, _, _ = joint_step(mesh, dt=0.08)
        return name, mesh

    configs = [
        make("circle", center_and_scale(discrete_circle(20, 1.0), 1.0)),
        make(
            "anti-par g=0.6",
            center_and_scale(anti_parallel_strands(10, gap=0.6), 1.0),
        ),
        make(
            "anti-par g=0.22",
            center_and_scale(anti_parallel_strands(10, gap=0.22), 1.0),
        ),
        make(
            "stadium",
            center_and_scale(
                helix_stadium(n_helix=8, n_cap=4, turns=2.0, length=1.6, r=0.28),
                1.0,
            ),
        ),
    ]
    configs.append(
        make(
            "stadium joint-flow",
            center_and_scale(
                helix_stadium(n_helix=8, n_cap=4, turns=2.0, length=1.6, r=0.28),
                1.0,
            ),
            flow=5,
        )
    )

    n = len(configs)
    fig = plt.figure(figsize=(3.4 * n, 7.0))
    lines = [
        "# darboux_joint_frames",
        "",
        "Joint E(M)+E(γ|M)+embed(M); Darboux stripe on discrete strip.",
        "TP / Wr² diagnostic only. Canal/jet scripts demoted.",
        "",
        "| name | E_joint | willmore | geo | embed | TP_diag | Wr2 | self |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for k, (name, mesh) in enumerate(configs):
        d = diagnostics(mesh)
        lines.append(
            f"| {name} | {d['E_joint']:.4e} | {d['willmore']:.4e} | "
            f"{d['geo']:.4e} | {d['embed']:.4e} | {d['TP_diag']:.4e} | "
            f"{d['Wr2']:.4e} | {d['self']:.4f} |"
        )
        ax = fig.add_subplot(2, n, k + 1, projection="3d")
        # Draw M faces
        tris = []
        for f in mesh.faces:
            tris.append(mesh.V[list(f)])
        poly = Poly3DCollection(
            tris, alpha=0.25, facecolor="C0", edgecolor="k", linewidths=0.2
        )
        ax.add_collection3d(poly)
        g = mesh.stripe()
        gg = np.vstack([g, g[:1]])
        ax.plot(gg[:, 0], gg[:, 1], gg[:, 2], "r-", lw=2.0)
        ax.set_title(f"{name}\nE={d['E_joint']:.2e}", fontsize=8)
        m = 1.3 * max(1e-3, float(np.max(np.abs(mesh.V))))
        ax.set_xlim(-m, m)
        ax.set_ylim(-m, m)
        ax.set_zlim(-m, m)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])

        ax2 = fig.add_subplot(2, n, n + k + 1)
        ax2.bar(
            [0, 1, 2, 3],
            [
                max(d["E_joint"], 1e-16),
                max(d["embed"], 1e-16),
                max(d["TP_diag"], 1e-16),
                max(d["Wr2"], 1e-16),
            ],
            color=["C0", "C1", "C3", "C4"],
        )
        ax2.set_xticks([0, 1, 2, 3], ["E", "embed", "TP", "Wr2"], fontsize=7)
        ax2.set_yscale("log")
        ax2.set_title("joint vs diagnostics", fontsize=8)

    fig.suptitle(
        "Joint Darboux (M,γ): Willmore + κ_g + embed(M) — derive unknotting E_eff",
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
    args = ap.parse_args()
    if args.sheet:
        out = args.out or str(ROOT / "build/darboux_joint_frames")
        write_sheet(out)
        return
    run_probes()


if __name__ == "__main__":
    main()
