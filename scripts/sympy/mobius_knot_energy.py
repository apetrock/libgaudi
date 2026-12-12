#!/usr/bin/env python3
"""Discrete O'Hara / Kusner–Sullivan Möbius energy on polygonal knots.

Möbius-invariant self-avoidance in sphere language: the continuum density is
Doyle–Schramm / Kusner–Sullivan

    ∬ (1 - cos φ(x,y)) / |x-y|² dx dy

with φ the conformal angle between the two circles through {x,y} tangent at
each end. The practical polygonal first cut (Kusner–Sullivan / Kimura–Kusner
style) is

    E = Σ_{i≠j} (1/|p_i-p_j|² - 1/d(i,j)²) w_i w_j

with d the shorter arc length along the polygon and w edge-mass weights.
Cross-component pairs (two-component links, n0>0) use only 1/|p_i-p_j|²
(no intrinsic subtract).

This is the Möbius cousin of tangent-point (TP is the plane-section kernel;
Möbius is the invariant circle-angle story). First cut: dense energy + FD
flow. Barnes–Hut on circle/sphere reps comes later via lie_sphere_tree.

Refs: O'Hara 1991; Freedman–He–Wang 1994; Kusner–Sullivan discrete e(Γ);
MATH.md 18.9. Run:

  python3 scripts/sympy/mobius_knot_energy.py
  python3 scripts/sympy/mobius_knot_energy.py --probes
  python3 scripts/sympy/mobius_knot_energy.py --flow
"""

from __future__ import annotations

import argparse

import numpy as np


def discrete_circle(n: int = 16, radius: float = 1.0) -> np.ndarray:
    th = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    return np.stack(
        [radius * np.cos(th), radius * np.sin(th), np.zeros(n)], axis=1
    )


def two_near_circles(
    n: int = 12, radius: float = 1.0, gap: float = 0.25
) -> tuple[np.ndarray, int]:
    x0 = discrete_circle(n, radius)
    x1 = x0 + np.array([2.0 * radius + gap, 0.0, 0.0])
    return np.vstack([x0, x1]), n


def edge_weights(x: np.ndarray, n0: int = 0) -> np.ndarray:
    """Half-sum of incident edge lengths (Kusner–Sullivan |p'|)."""
    n = len(x)
    w = np.zeros(n)
    if n0 > 0:
        comps = ((0, n0), (n0, 2 * n0))
    else:
        comps = ((0, n),)
    for a, b in comps:
        m = b - a
        for i in range(m):
            im = a + (i - 1) % m
            ip = a + (i + 1) % m
            ii = a + i
            w[ii] = 0.5 * (
                np.linalg.norm(x[ii] - x[im]) + np.linalg.norm(x[ip] - x[ii])
            )
    return w


def arc_distance_matrix(x: np.ndarray, n0: int = 0) -> np.ndarray:
    """Shorter polygonal arc length; inf across components when n0>0."""
    n = len(x)
    d = np.full((n, n), np.inf)
    if n0 > 0:
        ranges = ((0, n0), (n0, 2 * n0))
    else:
        ranges = ((0, n),)
    for a, b in ranges:
        m = b - a
        edge = np.array(
            [np.linalg.norm(x[a + (i + 1) % m] - x[a + i]) for i in range(m)]
        )
        # prefix along the ring
        pref = np.zeros(m + 1)
        for i in range(m):
            pref[i + 1] = pref[i] + edge[i]
        total = pref[m]
        for i in range(m):
            for j in range(m):
                if i == j:
                    d[a + i, a + j] = 0.0
                    continue
                forward = (pref[j] - pref[i]) % total
                d[a + i, a + j] = min(forward, total - forward)
    return d


def tangents(x: np.ndarray, n0: int = 0) -> np.ndarray:
    n = len(x)
    T = np.zeros_like(x)
    if n0 > 0:
        ranges = ((0, n0), (n0, 2 * n0))
    else:
        ranges = ((0, n),)
    for a, b in ranges:
        m = b - a
        for i in range(m):
            ip = a + (i + 1) % m
            im = a + (i - 1) % m
            t = x[ip] - x[im]
            nn = np.linalg.norm(t)
            T[a + i] = t / nn if nn > 1e-15 else np.array([1.0, 0.0, 0.0])
    return T


def conformal_cos(x: np.ndarray, T: np.ndarray, i: int, j: int) -> float:
    """cos φ of the two circles through {i,j} tangent at each end."""
    d = x[j] - x[i]
    d2 = float(np.dot(d, d))
    if d2 < 1e-30:
        return 1.0
    return float(
        2.0 * np.dot(d, T[i]) * np.dot(d, T[j]) / d2 - np.dot(T[i], T[j])
    )


def energy_mobius_ks(
    x: np.ndarray, n0: int = 0, skip_adjacent: int = 1
) -> float:
    """Kusner–Sullivan polygonal Möbius energy."""
    n = len(x)
    w = edge_weights(x, n0)
    D = arc_distance_matrix(x, n0)
    E = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            same = n0 <= 0 or ((i < n0) == (j < n0))
            if same:
                if n0 > 0:
                    m = n0
                    ii, jj = (i, j) if i < n0 else (i - n0, j - n0)
                    ring = min(abs(jj - ii), m - abs(jj - ii))
                else:
                    ring = min(j - i, n - (j - i))
                if ring <= skip_adjacent:
                    continue
                dij = D[i, j]
                if not np.isfinite(dij) or dij < 1e-14:
                    continue
                rij2 = float(np.dot(x[i] - x[j], x[i] - x[j]))
                if rij2 < 1e-30:
                    continue
                E += (1.0 / rij2 - 1.0 / (dij * dij)) * w[i] * w[j]
            else:
                rij2 = float(np.dot(x[i] - x[j], x[i] - x[j]))
                if rij2 < 1e-30:
                    continue
                E += (1.0 / rij2) * w[i] * w[j]
    return 2.0 * E  # undo i<j halving to match full double sum style


def energy_mobius_cosine(
    x: np.ndarray, n0: int = 0, skip_adjacent: int = 1
) -> float:
    """Doyle–Schramm cosine form on samples (dense check vs KS)."""
    n = len(x)
    w = edge_weights(x, n0)
    T = tangents(x, n0)
    E = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            same = n0 <= 0 or ((i < n0) == (j < n0))
            if same:
                if n0 > 0:
                    m = n0
                    ii, jj = (i, j) if i < n0 else (i - n0, j - n0)
                    ring = min(abs(jj - ii), m - abs(jj - ii))
                else:
                    ring = min(j - i, n - (j - i))
                if ring <= skip_adjacent:
                    continue
            rij2 = float(np.dot(x[i] - x[j], x[i] - x[j]))
            if rij2 < 1e-30:
                continue
            c = conformal_cos(x, T, i, j)
            c = float(np.clip(c, -1.0, 1.0))
            E += (1.0 - c) / rij2 * w[i] * w[j]
    return 2.0 * E


def component_gap(x: np.ndarray, n0: int) -> float:
    a, b = x[:n0], x[n0:]
    dmin = np.inf
    for i in range(len(a)):
        dmin = min(dmin, float(np.min(np.linalg.norm(b - a[i], axis=1))))
    return float(dmin)


def _component_meta(i: int, n: int, n0: int) -> tuple[int, int, int]:
    """(c0, m, local_index) for vertex i."""
    if n0 > 0:
        c0 = 0 if i < n0 else n0
        return c0, n0, i - c0
    return 0, n, i


def _edge_len_grad(
    x: np.ndarray, a: int, b: int, g: np.ndarray, scale: float
) -> None:
    """Accumulate scale * ∂|x_b−x_a|/∂x into g."""
    d = x[b] - x[a]
    nrm = float(np.linalg.norm(d))
    if nrm < 1e-15:
        return
    u = d / nrm
    g[a] -= scale * u
    g[b] += scale * u


def grad_mobius_ks(
    x: np.ndarray, n0: int = 0, skip_adjacent: int = 1
) -> np.ndarray:
    """Analytic ∇ of `energy_mobius_ks` (same skip / n0 conventions)."""
    n = len(x)
    g = np.zeros_like(x)
    w = edge_weights(x, n0)
    D = arc_distance_matrix(x, n0)

    # Prefetch edge endpoints per component for arc-path grads.
    def forward_path(c0: int, m: int, ii: int, jj: int) -> list[tuple[int, int]]:
        edges = []
        k = ii
        while k != jj:
            a = c0 + k
            b = c0 + (k + 1) % m
            edges.append((a, b))
            k = (k + 1) % m
        return edges

    for i in range(n):
        for j in range(i + 1, n):
            same = n0 <= 0 or ((i < n0) == (j < n0))
            if same:
                c0, m, ii = _component_meta(i, n, n0)
                _, _, jj = _component_meta(j, n, n0)
                ring = min(abs(jj - ii), m - abs(jj - ii))
                if ring <= skip_adjacent:
                    continue

            dvec = x[i] - x[j]
            rij2 = float(np.dot(dvec, dvec))
            if rij2 < 1e-30:
                continue
            wij = w[i] * w[j]
            # Energy uses 2 * sum_{i<j}, so each pair's contribution to E is
            # 2 * α * wij with α = 1/rij² [- 1/dij²].
            if same:
                dij = D[i, j]
                if not np.isfinite(dij) or dij < 1e-14:
                    continue
                alpha = 1.0 / rij2 - 1.0 / (dij * dij)
            else:
                dij = None
                alpha = 1.0 / rij2

            pair_scale = 2.0 * wij  # matches energy_mobius_ks

            # ∂(1/rij²)/∂xi = -2 (xi-xj)/rij⁴
            d_inv_r2_i = -2.0 * dvec / (rij2 * rij2)
            g[i] += pair_scale * d_inv_r2_i
            g[j] -= pair_scale * d_inv_r2_i

            if same and dij is not None:
                # ∂(-1/dij²)/∂ = (+2/dij³) ∂dij
                c0, m, ii = _component_meta(i, n, n0)
                _, _, jj = _component_meta(j, n, n0)
                # total length and both ways
                total = 0.0
                for k in range(m):
                    a = c0 + k
                    b = c0 + (k + 1) % m
                    total += float(np.linalg.norm(x[b] - x[a]))
                fwd = forward_path(c0, m, ii, jj)
                fwd_len = sum(
                    float(np.linalg.norm(x[b] - x[a])) for a, b in fwd
                )
                use_fwd = fwd_len <= total - fwd_len + 1e-15
                path = fwd if use_fwd else forward_path(c0, m, jj, ii)
                d_alpha_dd = 2.0 / (dij**3)
                for a, b in path:
                    _edge_len_grad(x, a, b, g, pair_scale * d_alpha_dd)

            # ∂(α wi wj)/∂ through weights: α * (∂wi wj + wi ∂wj)
            # wi = ½(|e_{i-1}|+|e_i|)
            def accum_weight(v: int, scale: float) -> None:
                c0, m, vv = _component_meta(v, n, n0)
                im = c0 + (vv - 1) % m
                ip = c0 + (vv + 1) % m
                _edge_len_grad(x, im, v, g, 0.5 * scale)
                _edge_len_grad(x, v, ip, g, 0.5 * scale)

            accum_weight(i, 2.0 * alpha * w[j])
            accum_weight(j, 2.0 * alpha * w[i])

    return g


def fd_grad(x: np.ndarray, n0: int = 0, h: float = 1e-6) -> np.ndarray:
    g = np.zeros_like(x)
    for i in range(len(x)):
        for k in range(3):
            xp = x.copy()
            xm = x.copy()
            xp[i, k] += h
            xm[i, k] -= h
            g[i, k] = (energy_mobius_ks(xp, n0) - energy_mobius_ks(xm, n0)) / (
                2.0 * h
            )
    return g


def invert_through_sphere(
    x: np.ndarray, center: np.ndarray, radius: float
) -> np.ndarray:
    """Möbius inversion in the sphere |y-c|=r."""
    y = x - center
    r2 = radius * radius
    n2 = np.sum(y * y, axis=1, keepdims=True)
    return center + r2 * y / np.maximum(n2, 1e-30)


# ---------------------------------------------------------------------------
# Probes
# ---------------------------------------------------------------------------


def probe_circle_finite() -> None:
    x = discrete_circle(24)
    E = energy_mobius_ks(x)
    print(f"circle n=24 KS E={E:.6e}")
    assert np.isfinite(E) and E > 0


def probe_near_collision() -> None:
    gaps = [1.0, 0.25, 0.08]
    Es = []
    for g in gaps:
        x, n0 = two_near_circles(n=10, gap=g)
        Es.append(energy_mobius_ks(x, n0=n0))
        print(f"near_circles gap={g:.2f} E={Es[-1]:.6e}")
    assert Es[0] < Es[1] < Es[2], "Möbius should rise as gap shrinks"


def probe_cosine_tracks_ks() -> None:
    # Round circle: continuum φ≡0 ⇒ cosine form ~0; KS polygonal stays O(1).
    x = discrete_circle(16)
    Eks = energy_mobius_ks(x)
    Ecos = energy_mobius_cosine(x)
    print(f"circle KS={Eks:.6e} cosine={Ecos:.6e} (cosine~0 expected)")
    assert Eks > 0 and Ecos < 1e-6
    x2, n0 = two_near_circles(n=10, gap=0.2)
    c2 = energy_mobius_cosine(x2, n0=n0)
    print(f"near_circles cosine={c2:.6e}")
    assert c2 > 1e-3


def probe_inversion_smoke() -> None:
    """Energy changes under inversion for KS polygonal form are O(1) relative
    on a round circle (true continuum Möbius is invariant; discrete is approx)."""
    x = discrete_circle(20)
    E0 = energy_mobius_ks(x)
    xi = invert_through_sphere(x, np.array([0.3, 0.1, 0.0]), 1.2)
    E1 = energy_mobius_ks(xi)
    rel = abs(E1 - E0) / max(E0, 1e-12)
    print(f"inversion smoke E0={E0:.6e} E1={E1:.6e} rel={rel:.3e}")
    assert np.isfinite(E1)


def flow_near_circles(
    n: int = 10,
    gap0: float = 0.25,
    steps: int = 15,
    dt: float = 2e-3,
) -> dict[str, float]:
    x, n0 = two_near_circles(n=n, gap=gap0)
    g0 = component_gap(x, n0)
    E0 = energy_mobius_ks(x, n0=n0)
    for _ in range(steps):
        g = grad_mobius_ks(x, n0=n0)
        x = x - dt * g
    g1 = component_gap(x, n0)
    E1 = energy_mobius_ks(x, n0=n0)
    return {"gap0": g0, "gap1": g1, "E0": E0, "E1": E1}


def probe_grad_matches_fd() -> None:
    # Regular polygons have equal-arc ties (nondiff); break ring symmetry.
    n0 = 8
    th = np.linspace(0.0, 2.0 * np.pi, n0, endpoint=False)
    xs = []
    for c, cx in enumerate((0.0, 2.3)):
        r = 1.0 + 0.04 * np.arange(n0) / n0 + 0.02 * c
        xs.append(
            np.stack(
                [
                    cx + r * np.cos(th),
                    r * np.sin(th),
                    0.05 * np.sin(th + 0.7 * np.arange(n0)),
                ],
                axis=1,
            )
        )
    x = np.vstack(xs)
    ga = grad_mobius_ks(x, n0=n0)
    gf = fd_grad(x, n0=n0, h=1e-6)
    err = float(np.linalg.norm(ga - gf))
    scale = float(np.linalg.norm(gf)) + 1e-12
    print(f"grad vs FD: abs={err:.3e} rel={err/scale:.3e}")
    assert err / scale < 1e-6, "analytic ∇ should match FD"


def probe_flow() -> None:
    r = flow_near_circles()
    print(
        f"Möbius flow (analytic ∇): gap {r['gap0']:.4f}->{r['gap1']:.4f}  "
        f"E {r['E0']:.4e}->{r['E1']:.4e}"
    )
    assert r["gap1"] > r["gap0"], "Möbius flow should open the gap"
    assert r["E1"] < r["E0"], "Möbius flow should lower E"


def run_probes() -> None:
    print("--- Möbius knot energy probes ---")
    probe_circle_finite()
    probe_near_collision()
    probe_cosine_tracks_ks()
    probe_inversion_smoke()
    probe_grad_matches_fd()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--flow", action="store_true")
    args = ap.parse_args()

    x = discrete_circle(12)
    print(f"circle n=12 KS E={energy_mobius_ks(x):.6e}")

    if args.probes:
        run_probes()
    if args.flow:
        probe_flow()
    print("PASS")


if __name__ == "__main__":
    main()
