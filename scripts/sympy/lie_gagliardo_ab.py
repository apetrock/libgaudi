#!/usr/bin/env python3
"""A/B: Euclidean vs Lie Gagliardo preconditioners on the same Möbius energy.

MATH.md §18.9.4 / TODO #23. Same energy (dense KS Möbius), same starts; only
the metric that turns ∇E into a search direction changes.

  dμ_eucl ~ w_i w_j / |x_i − x_j|²
  dμ_lie  ~ w_i w_j / |⟨σ_i, σ_j⟩|

On the **point-sphere** lift σ = p(x) one has ⟨p(x),p(y)⟩ = −½|x−y|², so
μ_lie = 2 μ_eucl and the flows match up to that scale (sanity).

**Adjoint lift:** σ_i = θ π(K_i,N_i) + κ_i p(K_i) — canal spheres with radius
θ/κ along the Frenet normal (projective form; no blow-up at κ→0).

**Soft free-σ** (`--soft`): spheres parameterized by centers/radii `(c,r)` on
the Lie quadric, free except for soft pullbacks. Joint energy

  E = w_m E_Möbius(x) + w_c E_contact(σ) + w_t E_target(σ,Σ_*)
      + w_p E_inc(x,σ) + w_f E_fair(σ)

  E_contact = Σ_{i<j} w_i w_j / (|⟨σ_i,σ_j⟩| + ε)   # TP-like in Lie space
  E_target  = Σ |c−c_*|² + (r−r_*)²                 # soft adjoint / covering target
  E_inc     = Σ ⟨σ_i, p(x_i)⟩²                     # K_i lies on σ_i
  E_fair    = Σ |Δc|² + (Δr)²

Init `(c,r)` from the adjoint lift `Σ_*`. Large `w_t` ⇒ hard adjoint; small
`w_t` + contact lets σ slide. `E_inc` alone does not pin the adjoint (any
sphere through `K_i` is incident).

The bilinear form is the Douglas / H^{1/2} Gagliardo slot

  B(u,u) = Σ_{i<j} |u_i − u_j|² μ_ij

assembled as the graph Laplacian of μ (kernel = constants; barycenter pinned).
H^{3/2} (apply B to discrete derivatives) is optional `--order 1.5`.

Run:
  python3 scripts/sympy/lie_gagliardo_ab.py --probes
  python3 scripts/sympy/lie_gagliardo_ab.py --flow
  python3 scripts/sympy/lie_gagliardo_ab.py --ab
  python3 scripts/sympy/lie_gagliardo_ab.py --adjoint
  python3 scripts/sympy/lie_gagliardo_ab.py --soft
  python3 scripts/sympy/lie_gagliardo_ab.py --contact
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from lie_contact_lift_energy import (  # noqa: E402
    lie_dot,
    lie_plane,
    lie_point,
    lie_sphere,
)
from mobius_knot_energy import (  # noqa: E402
    component_gap,
    discrete_circle,
    edge_weights,
    energy_mobius_ks,
    grad_mobius_ks,
    tangents,
    two_near_circles,
)


# ---------------------------------------------------------------------------
# Pair measure μ
# ---------------------------------------------------------------------------


def _ring_dist(i: int, j: int, n: int, n0: int) -> int:
    if n0 > 0:
        if (i < n0) != (j < n0):
            return n  # cross-component: never "adjacent skip"
        m = n0
        ii = i if i < n0 else i - n0
        jj = j if j < n0 else j - n0
        return min(abs(jj - ii), m - abs(jj - ii))
    return min(abs(j - i), n - abs(j - i))


def discrete_frenet(
    x: np.ndarray, n0: int = 0, kappa_floor: float = 1e-4
) -> tuple[np.ndarray, np.ndarray]:
    """Polygonal Frenet (κ, N) via the circumcircle of three consecutive verts.

    N points toward the circumcenter (principal normal). κ ≥ kappa_floor.
    """
    n = len(x)
    kappa = np.zeros(n)
    N = np.zeros_like(x)
    if n0 > 0:
        ranges = ((0, n0), (n0, 2 * n0))
    else:
        ranges = ((0, n),)
    for a, b in ranges:
        m = b - a
        for i in range(m):
            im = a + (i - 1) % m
            ii = a + i
            ip = a + (i + 1) % m
            p0, p1, p2 = x[im], x[ii], x[ip]
            e1 = p1 - p0
            e2 = p2 - p1
            cr = np.cross(e1, e2)
            area2 = float(np.linalg.norm(cr))
            l01 = float(np.linalg.norm(e1))
            l12 = float(np.linalg.norm(p2 - p1))
            l20 = float(np.linalg.norm(p0 - p2))
            denom = l01 * l12 * l20
            if area2 < 1e-16 or denom < 1e-30:
                # Near-collinear: keep a tiny κ, borrow a stable normal.
                kappa[ii] = kappa_floor
                t = e1 + e2
                tn = float(np.linalg.norm(t))
                if tn < 1e-14:
                    t = np.array([1.0, 0.0, 0.0])
                    tn = 1.0
                t = t / tn
                # Arbitrary normal ⊥ t.
                helper = np.array([0.0, 0.0, 1.0])
                if abs(float(np.dot(t, helper))) > 0.9:
                    helper = np.array([0.0, 1.0, 0.0])
                nrm = np.cross(t, helper)
                nrm /= max(float(np.linalg.norm(nrm)), 1e-15)
                N[ii] = nrm
                continue
            # Menger curvature κ = 4Δ / (abc); circumradius R = abc/(4Δ).
            kappa[ii] = max(2.0 * area2 / denom, kappa_floor)
            # Circumcenter of p0,p1,p2 (plane of the three points).
            a2 = l12 * l12
            b2 = l20 * l20
            c2 = l01 * l01
            alpha = a2 * (b2 + c2 - a2)
            beta = b2 * (c2 + a2 - b2)
            gamma = c2 * (a2 + b2 - c2)
            s = alpha + beta + gamma
            if abs(s) < 1e-30:
                kappa[ii] = kappa_floor
                N[ii] = cr / area2
                continue
            circ = (alpha * p0 + beta * p1 + gamma * p2) / s
            nvec = circ - p1
            nn = float(np.linalg.norm(nvec))
            if nn < 1e-14:
                N[ii] = cr / area2
            else:
                N[ii] = nvec / nn
    return kappa, N


def adjoint_spheres(
    x: np.ndarray, n0: int = 0, theta: float = 0.1, kappa_floor: float = 1e-4
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Projective adjoint lift Σ = θ π(K,N) + κ p(K).

    Returns (spheres [n,6], kappa, N). Admissible while min_{i≠j} |⟨Σ_i,Σ_j⟩| > 0.
    """
    kappa, N = discrete_frenet(x, n0=n0, kappa_floor=kappa_floor)
    n = len(x)
    S = np.zeros((n, 6))
    for i in range(n):
        P = lie_point(x[i])
        Pi = lie_plane(N[i], float(np.dot(N[i], x[i])))
        S[i] = theta * Pi + kappa[i] * P
    return S, kappa, N


def min_lie_abs(spheres: np.ndarray, n0: int = 0, skip_adjacent: int = 1) -> float:
    """min_{i<j, not skipped} |⟨σ_i,σ_j⟩| — admissibility monitor."""
    n = len(spheres)
    m = np.inf
    for i in range(n):
        for j in range(i + 1, n):
            if _ring_dist(i, j, n, n0) <= skip_adjacent:
                continue
            m = min(m, abs(lie_dot(spheres[i], spheres[j])))
    return float(m)


def pair_measure(
    x: np.ndarray,
    *,
    kind: str,
    n0: int = 0,
    skip_adjacent: int = 1,
    radii: np.ndarray | None = None,
    spheres: np.ndarray | None = None,
) -> np.ndarray:
    """Dense symmetric μ_ij (≥0); 0 on diagonal / skipped near pairs.

    For kind='lie', prefer `spheres` (n×6 adjoint / covering); else radii on
    knot centers; else point spheres.
    """
    n = len(x)
    w = edge_weights(x, n0)
    mu = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            if _ring_dist(i, j, n, n0) <= skip_adjacent:
                continue
            if kind == "euclid":
                d2 = float(np.dot(x[i] - x[j], x[i] - x[j]))
                if d2 < 1e-30:
                    continue
                mij = w[i] * w[j] / d2
            elif kind == "lie":
                if spheres is not None:
                    si = spheres[i]
                    sj = spheres[j]
                elif radii is None:
                    si = lie_point(x[i])
                    sj = lie_point(x[j])
                else:
                    si = lie_sphere(x[i], float(radii[i]))
                    sj = lie_sphere(x[j], float(radii[j]))
                g = abs(lie_dot(si, sj))
                if g < 1e-30:
                    continue
                mij = w[i] * w[j] / g
            else:
                raise ValueError(f"unknown kind {kind!r}")
            mu[i, j] = mu[j, i] = mij
    return mu


def gagliardo_laplacian(mu: np.ndarray) -> np.ndarray:
    """A with A_ii = Σ_j μ_ij, A_ij = −μ_ij (Douglas metric on scalars)."""
    n = mu.shape[0]
    A = -mu.copy()
    for i in range(n):
        A[i, i] = float(np.sum(mu[i]))
    return A


def metric_solve(
    A: np.ndarray,
    rhs: np.ndarray,
    *,
    reg: float = 1e-8,
) -> np.ndarray:
    """Solve (A ⊗ I_3) δ = rhs with barycenter pin (A has constant kernel)."""
    n = A.shape[0]
    # Pin: add reg * ones; also tiny mass for numerical SPD.
    A_pin = A + reg * np.eye(n) + (reg * 10.0) * np.ones((n, n)) / n
    delta = np.zeros_like(rhs)
    for k in range(3):
        delta[:, k] = np.linalg.solve(A_pin, rhs[:, k])
    # Kill residual rigid translation.
    delta -= np.mean(delta, axis=0, keepdims=True)
    return delta


def discrete_diff_matrix(n: int, n0: int = 0) -> np.ndarray:
    """Closed forward difference D (n×n): (Dx)_i = x_i − x_{i−1} per component."""
    D = np.zeros((n, n))
    if n0 > 0:
        ranges = ((0, n0), (n0, 2 * n0))
    else:
        ranges = ((0, n),)
    for a, b in ranges:
        m = b - a
        for i in range(m):
            ii = a + i
            im = a + (i - 1) % m
            D[ii, ii] = 1.0
            D[ii, im] = -1.0
    return D


def metric_operator(
    x: np.ndarray,
    *,
    kind: str,
    n0: int = 0,
    skip_adjacent: int = 1,
    radii: np.ndarray | None = None,
    spheres: np.ndarray | None = None,
    order: float = 0.5,
) -> np.ndarray:
    """Scalar metric matrix on vertices (order 0.5 = Douglas, 1.5 = Dᵀ A D)."""
    mu = pair_measure(
        x,
        kind=kind,
        n0=n0,
        skip_adjacent=skip_adjacent,
        radii=radii,
        spheres=spheres,
    )
    A = gagliardo_laplacian(mu)
    if abs(order - 0.5) < 1e-12:
        return A
    if abs(order - 1.5) < 1e-12:
        D = discrete_diff_matrix(len(x), n0)
        return D.T @ A @ D
    raise ValueError(f"order must be 0.5 or 1.5, got {order}")


def search_direction(
    x: np.ndarray,
    grad: np.ndarray,
    *,
    kind: str,
    n0: int = 0,
    skip_adjacent: int = 1,
    radii: np.ndarray | None = None,
    spheres: np.ndarray | None = None,
    order: float = 0.5,
    reg: float = 1e-8,
) -> np.ndarray:
    A = metric_operator(
        x,
        kind=kind,
        n0=n0,
        skip_adjacent=skip_adjacent,
        radii=radii,
        spheres=spheres,
        order=order,
    )
    return metric_solve(A, grad, reg=reg)


# ---------------------------------------------------------------------------
# Flow
# ---------------------------------------------------------------------------


def flow_step(
    x: np.ndarray,
    *,
    kind: str,
    n0: int = 0,
    dt: float = 1e-2,
    order: float = 0.5,
    radii: np.ndarray | None = None,
    spheres: np.ndarray | None = None,
    skip_adjacent: int = 1,
) -> np.ndarray:
    g = grad_mobius_ks(x, n0=n0, skip_adjacent=skip_adjacent)
    # Descent: solve A δ = g, step −δ (A ≻ 0 on mean-free).
    delta = search_direction(
        x,
        g,
        kind=kind,
        n0=n0,
        skip_adjacent=skip_adjacent,
        radii=radii,
        spheres=spheres,
        order=order,
    )
    y = x - dt * delta
    y -= np.mean(y, axis=0, keepdims=True)
    return y


def run_flow(
    x0: np.ndarray,
    *,
    kind: str,
    n0: int = 0,
    steps: int = 20,
    dt: float = 1e-2,
    order: float = 0.5,
    radii_fn=None,
    spheres_fn=None,
    reject_contact: bool = False,
) -> dict:
    """Flow under Möbius ∇ preconditioned by Euclid / Lie Gagliardo.

    If `reject_contact` and spheres_fn is set, skip a step that would make
    min |⟨σ,σ⟩| non-positive (adjoint admissibility).
    """
    x = x0.copy()
    E0 = energy_mobius_ks(x, n0=n0)
    g0 = component_gap(x, n0) if n0 > 0 else float("nan")
    rejected = 0
    gmin = np.inf
    for _ in range(steps):
        radii = None if radii_fn is None else radii_fn(x)
        spheres = None if spheres_fn is None else spheres_fn(x)
        if spheres is not None:
            gmin = min(gmin, min_lie_abs(spheres, n0=n0))
        y = flow_step(
            x,
            kind=kind,
            n0=n0,
            dt=dt,
            order=order,
            radii=radii,
            spheres=spheres,
        )
        if reject_contact and spheres_fn is not None:
            S_try = spheres_fn(y)
            if min_lie_abs(S_try, n0=n0) <= 1e-10:
                rejected += 1
                continue
        x = y
    E1 = energy_mobius_ks(x, n0=n0)
    g1 = component_gap(x, n0) if n0 > 0 else float("nan")
    return {
        "x": x,
        "E0": E0,
        "E1": E1,
        "gap0": g0,
        "gap1": g1,
        "gmin": float(gmin) if np.isfinite(gmin) else float("nan"),
        "rejected": rejected,
    }


# ---------------------------------------------------------------------------
# Probes
# ---------------------------------------------------------------------------


def probe_point_sphere_proportional() -> None:
    """⟨p(x),p(y)⟩ = −½|x−y|² ⇒ μ_lie = 2 μ_eucl on point spheres."""
    x, n0 = two_near_circles(n=8, gap=0.4)
    mu_e = pair_measure(x, kind="euclid", n0=n0)
    mu_l = pair_measure(x, kind="lie", n0=n0)
    mask = mu_e > 0
    ratio = mu_l[mask] / mu_e[mask]
    mean_r = float(np.mean(ratio))
    err = float(np.max(np.abs(ratio - 2.0)))
    print(f"point-sphere μ_lie/μ_eucl: mean={mean_r:.6f} max|·−2|={err:.3e}")
    assert err < 1e-10, "point-sphere lifts must give μ_lie = 2 μ_eucl"

    # Direct Lie identity check
    i, j = 0, n0
    d2 = float(np.dot(x[i] - x[j], x[i] - x[j]))
    g = lie_dot(lie_point(x[i]), lie_point(x[j]))
    print(f"⟨p,p⟩ vs −½|d|²: {g:.6e} vs {-0.5 * d2:.6e}")
    assert abs(g + 0.5 * d2) < 1e-12


def probe_radius_breaks_proportionality() -> None:
    # Far pairs with tiny Δr barely move |⟨σ,σ⟩|; use O(1) radius contrast.
    x, n0 = two_near_circles(n=8, gap=0.25)
    radii = np.zeros(len(x))
    radii[:n0] = 0.0
    radii[n0:] = 0.75
    mu_e = pair_measure(x, kind="euclid", n0=n0)
    mu_l = pair_measure(x, kind="lie", n0=n0, radii=radii)
    mask = mu_e > 0
    ratio = mu_l[mask] / mu_e[mask]
    err = float(np.max(np.abs(ratio - 2.0)))
    print(
        f"variable-r μ_lie/μ_eucl: mean={float(np.mean(ratio)):.4f} "
        f"max|·−2|={err:.3e} (should not be ~0)"
    )
    assert err > 0.2, "radius variation should break μ_lie = 2 μ_eucl"


def probe_flows_match_on_points() -> None:
    """Same energy; point-sphere Lie vs Euclid metrics → same path (scale dt)."""
    x0, n0 = two_near_circles(n=8, gap=0.3)
    # μ_lie = 2 μ_eucl ⇒ A_lie = 2 A_eucl ⇒ δ_lie = ½ δ_eucl ⇒ use dt_lie = 2 dt_eucl
    dt = 5e-3
    steps = 12
    re = run_flow(x0, kind="euclid", n0=n0, steps=steps, dt=dt, order=0.5)
    rl = run_flow(x0, kind="lie", n0=n0, steps=steps, dt=2.0 * dt, order=0.5)
    dx = float(np.linalg.norm(re["x"] - rl["x"]))
    scale = float(np.linalg.norm(re["x"])) + 1e-12
    print(
        f"point-sphere flows (dt_lie=2 dt_eucl): "
        f"gap euclid {re['gap0']:.4f}->{re['gap1']:.4f}  "
        f"lie {rl['gap0']:.4f}->{rl['gap1']:.4f}  "
        f"|Δx|/|x|={dx / scale:.3e}"
    )
    assert re["gap1"] > re["gap0"] and rl["gap1"] > rl["gap0"]
    assert dx / scale < 1e-8, "point-sphere A/B flows should coincide"


def probe_variable_r_flows_diverge() -> None:
    x0, n0 = two_near_circles(n=8, gap=0.3)
    r0 = np.zeros(len(x0))
    r0[:n0] = 0.0
    r0[n0:] = 0.75

    def radii_fn(x: np.ndarray) -> np.ndarray:
        # Freeze radii in the metric (lagged); positions move under Möbius ∇.
        return r0

    dt = 5e-3
    steps = 12
    # Scale dt so point-sphere paths would match; residual gap is the signal.
    re = run_flow(x0, kind="euclid", n0=n0, steps=steps, dt=dt)
    rl = run_flow(
        x0, kind="lie", n0=n0, steps=steps, dt=2.0 * dt, radii_fn=radii_fn
    )
    dx = float(np.linalg.norm(re["x"] - rl["x"]))
    scale = float(np.linalg.norm(re["x"])) + 1e-12
    print(
        f"variable-r flows (dt_lie=2 dt_eucl): "
        f"gap euclid {re['gap1']:.4f} lie {rl['gap1']:.4f}  "
        f"|Δx|/|x|={dx / scale:.3e}"
    )
    assert dx / scale > 1e-4, "variable-r Lie metric should move off the Euclid path"


def hooked_start(seed: int, n: int = 8, gap: float = 0.2) -> tuple[np.ndarray, int]:
    """Two circles with a lateral offset (hooked, still unlinked)."""
    rng = np.random.default_rng(seed)
    x, n0 = two_near_circles(n=n, gap=gap)
    # Bend one ring out of plane and shift.
    x[:n0, 2] += 0.35 * np.sin(
        np.linspace(0, 2 * np.pi, n0, endpoint=False)
    )
    x[n0:, 1] += 0.15 * rng.standard_normal()
    x[n0:, 2] += 0.25 + 0.05 * rng.standard_normal()
    return x, n0


def probe_ab_basin_census(
    n_starts: int = 6, steps: int = 25, dt: float = 8e-3
) -> None:
    """Count gap-open successes under each preconditioner (same energy/starts)."""
    ok_e = ok_l = 0
    for s in range(n_starts):
        x0, n0 = hooked_start(s)
        re = run_flow(x0, kind="euclid", n0=n0, steps=steps, dt=dt)
        rl = run_flow(x0, kind="lie", n0=n0, steps=steps, dt=2.0 * dt)
        se = re["gap1"] > re["gap0"] * 1.25
        sl = rl["gap1"] > rl["gap0"] * 1.25
        ok_e += int(se)
        ok_l += int(sl)
        print(
            f"  start {s}: euclid gap {re['gap0']:.3f}->{re['gap1']:.3f} "
            f"{'ok' if se else '--'}  "
            f"lie {rl['gap0']:.3f}->{rl['gap1']:.3f} {'ok' if sl else '--'}"
        )
    print(f"basin census (point spheres): euclid {ok_e}/{n_starts}  lie {ok_l}/{n_starts}")
    # Point-sphere case: expect agreement (both succeed or both fail similarly).
    assert abs(ok_e - ok_l) <= 1


def _adjoint_fn(n0: int, theta: float):
    def spheres_fn(x: np.ndarray) -> np.ndarray:
        S, _, _ = adjoint_spheres(x, n0=n0, theta=theta)
        return S

    return spheres_fn


def probe_adjoint_circle_kappa() -> None:
    """Unit circle: κ≈1, N inward to origin; adjoint θ=0.1 stays admissible."""
    x = discrete_circle(24, radius=1.0)
    S, kappa, N = adjoint_spheres(x, theta=0.1)
    kmean = float(np.mean(kappa))
    # N should point roughly toward origin (circumcenter of local triple).
    inward = float(np.mean([np.dot(N[i], -x[i]) for i in range(len(x))]))
    gmin = min_lie_abs(S)
    print(
        f"adjoint circle: mean κ={kmean:.4f} inward·N={inward:.4f} "
        f"min|⟨Σ,Σ⟩|={gmin:.3e}"
    )
    assert 0.8 < kmean < 1.25
    assert inward > 0.5
    assert gmin > 1e-6


def probe_adjoint_breaks_point_proportionality() -> None:
    x, n0 = two_near_circles(n=10, gap=0.3)
    S, _, _ = adjoint_spheres(x, n0=n0, theta=0.1)
    mu_e = pair_measure(x, kind="euclid", n0=n0)
    mu_l = pair_measure(x, kind="lie", n0=n0, spheres=S)
    mask = mu_e > 0
    ratio = mu_l[mask] / mu_e[mask]
    err = float(np.max(np.abs(ratio - 2.0)))
    gmin = min_lie_abs(S, n0=n0)
    print(
        f"adjoint θ=0.1 μ_lie/μ_eucl: mean={float(np.mean(ratio)):.4f} "
        f"max|·−2|={err:.3e} min|⟨Σ,Σ⟩|={gmin:.3e}"
    )
    assert gmin > 1e-8, "θ=0.1 should be admissible on near-circles"
    assert err > 0.05, "adjoint lift should break point-sphere proportionality"


def probe_adjoint_flows_diverge() -> None:
    """Same Möbius ∇; Euclid vs Lie-on-adjoint metrics take different paths."""
    x0, n0 = two_near_circles(n=10, gap=0.3)
    # Mild out-of-plane so Frenet κ varies along each ring.
    th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
    x0[:n0, 2] += 0.2 * np.sin(2 * th)
    x0[n0:, 2] += 0.15 * np.cos(2 * th)
    sfn = _adjoint_fn(n0, theta=0.1)
    assert min_lie_abs(sfn(x0), n0=n0) > 1e-8

    dt = 5e-3
    steps = 15
    re = run_flow(x0, kind="euclid", n0=n0, steps=steps, dt=dt)
    rl = run_flow(
        x0,
        kind="lie",
        n0=n0,
        steps=steps,
        dt=dt,
        spheres_fn=sfn,
        reject_contact=True,
    )
    dx = float(np.linalg.norm(re["x"] - rl["x"]))
    scale = float(np.linalg.norm(re["x"])) + 1e-12
    print(
        f"adjoint flows (same dt): "
        f"gap euclid {re['gap0']:.4f}->{re['gap1']:.4f}  "
        f"lie {rl['gap0']:.4f}->{rl['gap1']:.4f}  "
        f"|Δx|/|x|={dx / scale:.3e}  gmin={rl['gmin']:.3e}  "
        f"rejected={rl['rejected']}"
    )
    assert re["gap1"] > re["gap0"] * 0.9
    assert rl["gap1"] > rl["gap0"] * 0.9
    assert dx / scale > 1e-4, "adjoint Lie metric should diverge from Euclid path"


def probe_adjoint_basin_census(
    n_starts: int = 6,
    steps: int = 25,
    dt: float = 8e-3,
    theta: float = 0.1,
) -> None:
    """Hooked starts: Euclid vs Lie-adjoint preconditioner (same Möbius energy)."""
    ok_e = ok_l = 0
    for s in range(n_starts):
        x0, n0 = hooked_start(s, n=10, gap=0.25)
        sfn = _adjoint_fn(n0, theta=theta)
        gmin0 = min_lie_abs(sfn(x0), n0=n0)
        re = run_flow(x0, kind="euclid", n0=n0, steps=steps, dt=dt)
        rl = run_flow(
            x0,
            kind="lie",
            n0=n0,
            steps=steps,
            dt=dt,
            spheres_fn=sfn,
            reject_contact=True,
        )
        se = re["gap1"] > re["gap0"] * 1.25
        sl = rl["gap1"] > rl["gap0"] * 1.25
        ok_e += int(se)
        ok_l += int(sl)
        print(
            f"  start {s}: gmin0={gmin0:.2e}  "
            f"euclid {re['gap0']:.3f}->{re['gap1']:.3f} {'ok' if se else '--'}  "
            f"lie-adj {rl['gap0']:.3f}->{rl['gap1']:.3f} {'ok' if sl else '--'}  "
            f"rej={rl['rejected']}"
        )
    print(
        f"basin census (adjoint θ={theta}): "
        f"euclid {ok_e}/{n_starts}  lie-adj {ok_l}/{n_starts}"
    )


# ---------------------------------------------------------------------------
# Soft free-σ + covering pullback
# ---------------------------------------------------------------------------


def adjoint_centers_radii(
    x: np.ndarray, n0: int = 0, theta: float = 0.1, kappa_floor: float = 1e-4
) -> tuple[np.ndarray, np.ndarray]:
    """Geometric adjoint: c = K + (θ/κ) N, r = θ/κ (same sphere as θπ+κp)."""
    kappa, N = discrete_frenet(x, n0=n0, kappa_floor=kappa_floor)
    rho = theta / np.maximum(kappa, kappa_floor)
    c = x + rho[:, None] * N
    return c, rho


def spheres_from_cr(c: np.ndarray, r: np.ndarray) -> np.ndarray:
    n = len(r)
    S = np.zeros((n, 6))
    for i in range(n):
        S[i] = lie_sphere(c[i], float(r[i]))
    return S


def project_incidence(x: np.ndarray, c: np.ndarray, r: np.ndarray) -> None:
    """In-place: set |r_i| = |c_i − x_i| so each sphere passes through K_i."""
    for i in range(len(x)):
        dist = float(np.linalg.norm(c[i] - x[i]))
        if dist < 1e-15:
            continue
        r[i] = (1.0 if r[i] >= 0.0 else -1.0) * dist


def energy_incidence(x: np.ndarray, c: np.ndarray, r: np.ndarray) -> float:
    """Σ ⟨σ_i, p(x_i)⟩² = Σ (½(|c−x|² − r²))² — knot samples on their spheres."""
    E = 0.0
    for i in range(len(x)):
        d = c[i] - x[i]
        inc = 0.5 * (float(np.dot(d, d)) - float(r[i]) * float(r[i]))
        E += inc * inc
    return E


def energy_contact_cr(
    c: np.ndarray,
    r: np.ndarray,
    x: np.ndarray,
    n0: int = 0,
    skip_adjacent: int = 1,
    eps: float = 1e-4,
) -> float:
    """Σ w_i w_j / (|⟨σ_i,σ_j⟩| + ε) — soft Lie contact (TP cousin)."""
    n = len(x)
    w = edge_weights(x, n0)
    S = spheres_from_cr(c, r)
    E = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            if _ring_dist(i, j, n, n0) <= skip_adjacent:
                continue
            g = abs(lie_dot(S[i], S[j]))
            E += w[i] * w[j] / (g + eps)
    return 2.0 * E


def energy_fair_cr(c: np.ndarray, r: np.ndarray, n0: int = 0) -> float:
    """Discrete Dirichlet on the (c,r) sphere curve."""
    n = len(r)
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
            dc = c[ip] - c[ii]
            E += float(np.dot(dc, dc)) + (float(r[ip]) - float(r[ii])) ** 2
    return E


def energy_target_cr(
    c: np.ndarray, r: np.ndarray, c_star: np.ndarray, r_star: np.ndarray
) -> float:
    """Soft pull to a target covering (usually the adjoint of live x)."""
    dc = c - c_star
    return float(np.sum(dc * dc) + np.sum((r - r_star) ** 2))


def energy_soft_total(
    x: np.ndarray,
    c: np.ndarray,
    r: np.ndarray,
    *,
    n0: int = 0,
    theta: float = 0.1,
    w_m: float = 1.0,
    w_c: float = 0.25,
    w_t: float = 5.0,
    w_p: float = 1.0,
    w_f: float = 0.05,
    eps: float = 1e-4,
) -> dict[str, float]:
    c_star, r_star = adjoint_centers_radii(x, n0=n0, theta=theta)
    Em = energy_mobius_ks(x, n0=n0)
    Ec = energy_contact_cr(c, r, x, n0=n0, eps=eps)
    Et = energy_target_cr(c, r, c_star, r_star)
    Ep = energy_incidence(x, c, r)
    Ef = energy_fair_cr(c, r, n0=n0)
    total = w_m * Em + w_c * Ec + w_t * Et + w_p * Ep + w_f * Ef
    return {
        "total": total,
        "mobius": Em,
        "contact": Ec,
        "target": Et,
        "inc": Ep,
        "fair": Ef,
    }


def _grad_x_soft(
    x: np.ndarray,
    c: np.ndarray,
    r: np.ndarray,
    *,
    n0: int,
    w_m: float,
    w_p: float,
) -> np.ndarray:
    """∂E/∂x: Möbius + incidence (target/contact frozen w.r.t. x this cut)."""
    g = w_m * grad_mobius_ks(x, n0=n0)
    for i in range(len(x)):
        d = c[i] - x[i]
        inc = 0.5 * (float(np.dot(d, d)) - float(r[i]) ** 2)
        g[i] += w_p * 2.0 * inc * (x[i] - c[i])
    return g


def _grad_cr(
    x: np.ndarray,
    c: np.ndarray,
    r: np.ndarray,
    *,
    n0: int,
    theta: float,
    w_c: float,
    w_t: float,
    w_p: float,
    w_f: float,
    eps: float,
    h: float = 1e-5,
) -> tuple[np.ndarray, np.ndarray]:
    """Grad of contact + target + incidence + fair wrt (c,r).

    Target and incidence are analytic; contact + fair by central FD.
    """
    c_star, r_star = adjoint_centers_radii(x, n0=n0, theta=theta)
    # Analytic target + incidence
    gc = w_t * 2.0 * (c - c_star)
    gr = w_t * 2.0 * (r - r_star)
    for i in range(len(x)):
        d = c[i] - x[i]
        inc = 0.5 * (float(np.dot(d, d)) - float(r[i]) ** 2)
        gc[i] += w_p * 2.0 * inc * d
        gr[i] += w_p * 2.0 * inc * (-float(r[i]))

    def E_cf(cc: np.ndarray, rr: np.ndarray) -> float:
        return w_c * energy_contact_cr(cc, rr, x, n0=n0, eps=eps) + w_f * energy_fair_cr(
            cc, rr, n0=n0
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


def run_soft_flow(
    x0: np.ndarray,
    *,
    n0: int = 0,
    theta: float = 0.1,
    steps: int = 20,
    dt_x: float = 5e-3,
    dt_s: float = 2e-3,
    sigma_iters: int = 3,
    w_m: float = 1.0,
    w_c: float = 0.25,
    w_t: float = 5.0,
    w_p: float = 1.0,
    w_f: float = 0.05,
    eps: float = 1e-4,
    use_lie_metric: bool = True,
) -> dict:
    """Alternating descent: several σ-steps then one x-step."""
    x = x0.copy()
    c, r = adjoint_centers_radii(x, n0=n0, theta=theta)
    e0 = energy_soft_total(
        x,
        c,
        r,
        n0=n0,
        theta=theta,
        w_m=w_m,
        w_c=w_c,
        w_t=w_t,
        w_p=w_p,
        w_f=w_f,
        eps=eps,
    )
    g0 = component_gap(x, n0) if n0 > 0 else float("nan")
    c_adj0, r_adj0 = adjoint_centers_radii(x0, n0=n0, theta=theta)
    drift0 = float(
        np.sqrt(np.mean((c - c_adj0) ** 2) + np.mean((r - r_adj0) ** 2))
    )
    gmin0 = min_lie_abs(spheres_from_cr(c, r), n0=n0)

    for _ in range(steps):
        for _s in range(sigma_iters):
            gc, gr = _grad_cr(
                x,
                c,
                r,
                n0=n0,
                theta=theta,
                w_c=w_c,
                w_t=w_t,
                w_p=w_p,
                w_f=w_f,
                eps=eps,
            )
            c = c - dt_s * gc
            r = r - dt_s * gr
            project_incidence(x, c, r)
        gx = _grad_x_soft(x, c, r, n0=n0, w_m=w_m, w_p=w_p)
        if use_lie_metric:
            S = spheres_from_cr(c, r)
            delta = search_direction(
                x, gx, kind="lie", n0=n0, spheres=S, order=0.5
            )
        else:
            delta = search_direction(
                x, gx, kind="euclid", n0=n0, order=0.5
            )
        x = x - dt_x * delta
        x -= np.mean(x, axis=0, keepdims=True)
        project_incidence(x, c, r)

    e1 = energy_soft_total(
        x,
        c,
        r,
        n0=n0,
        theta=theta,
        w_m=w_m,
        w_c=w_c,
        w_t=w_t,
        w_p=w_p,
        w_f=w_f,
        eps=eps,
    )
    g1 = component_gap(x, n0) if n0 > 0 else float("nan")
    c_adj1, r_adj1 = adjoint_centers_radii(x, n0=n0, theta=theta)
    drift1 = float(
        np.sqrt(np.mean((c - c_adj1) ** 2) + np.mean((r - r_adj1) ** 2))
    )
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
        "drift0": drift0,
        "drift1": drift1,
        "gmin0": gmin0,
        "gmin1": gmin1,
    }


def probe_soft_strong_pull_stays_near_adjoint() -> None:
    """Large w_t: free σ returns to the adjoint target of frozen x."""
    x, n0 = two_near_circles(n=8, gap=0.35)
    c0, r0 = adjoint_centers_radii(x, n0=n0, theta=0.1)
    c, r = c0.copy(), r0.copy()
    rng = np.random.default_rng(0)
    c = c + 0.05 * rng.standard_normal(c.shape)
    r = r + 0.02 * rng.standard_normal(r.shape)
    drift_start = float(
        np.sqrt(np.mean((c - c0) ** 2) + np.mean((r - r0) ** 2))
    )
    for _ in range(30):
        gc, gr = _grad_cr(
            x,
            c,
            r,
            n0=n0,
            theta=0.1,
            w_c=0.0,
            w_t=20.0,
            w_p=0.0,
            w_f=0.0,
            eps=1e-4,
        )
        c = c - 2e-2 * gc
        r = r - 2e-2 * gr
    drift_end = float(
        np.sqrt(np.mean((c - c0) ** 2) + np.mean((r - r0) ** 2))
    )
    print(
        f"soft strong-pull: drift {drift_start:.4f}->{drift_end:.4f}"
    )
    assert drift_end < 0.2 * drift_start


def probe_soft_flow_opens_gap() -> None:
    x0, n0 = two_near_circles(n=8, gap=0.3)
    th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
    x0[:n0, 2] += 0.15 * np.sin(2 * th)
    r = run_soft_flow(
        x0,
        n0=n0,
        theta=0.1,
        steps=18,
        dt_x=5e-3,
        dt_s=3e-3,
        sigma_iters=4,
        w_m=1.0,
        w_c=0.35,
        w_t=8.0,
        w_p=1.0,
        w_f=0.05,
        use_lie_metric=True,
    )
    print(
        f"soft flow: gap {r['gap0']:.4f}->{r['gap1']:.4f}  "
        f"E {r['E0']:.4e}->{r['E1']:.4e}  "
        f"Möbius {r['parts0']['mobius']:.4e}->{r['parts1']['mobius']:.4e}  "
        f"drift {r['drift0']:.4f}->{r['drift1']:.4f}  "
        f"gmin {r['gmin0']:.3e}->{r['gmin1']:.3e}"
    )
    assert r["gap1"] > r["gap0"]
    assert r["parts1"]["mobius"] < r["parts0"]["mobius"]
    assert r["gmin1"] > 1e-8


def probe_soft_weak_pull_drifts() -> None:
    """Weak w_t: σ drifts off the live adjoint under contact; incidence held by w_p."""
    x0, n0 = two_near_circles(n=8, gap=0.3)
    th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
    x0[:n0, 2] += 0.2 * np.sin(2 * th)
    r = run_soft_flow(
        x0,
        n0=n0,
        theta=0.1,
        steps=20,
        dt_x=4e-3,
        dt_s=3e-3,
        sigma_iters=3,
        w_m=1.0,
        w_c=0.7,
        w_t=0.2,
        w_p=8.0,
        w_f=0.02,
        use_lie_metric=True,
    )
    print(
        f"soft weak-pull: drift {r['drift0']:.4f}->{r['drift1']:.4f}  "
        f"inc {r['parts1']['inc']:.3e}  gap {r['gap0']:.4f}->{r['gap1']:.4f}  "
        f"gmin {r['gmin1']:.3e}"
    )
    assert r["drift1"] > r["drift0"] + 0.01
    assert r["parts1"]["inc"] < 1e-18  # projection enforces covering
    assert r["gap1"] > r["gap0"] * 0.9
    assert r["gmin1"] > 1e-8


def probe_soft_vs_hard_adjoint(
    n_starts: int = 4, steps: int = 20, dt: float = 6e-3
) -> None:
    """Compare hard-adjoint Lie metric vs soft free-σ on hooked starts."""
    print("soft vs hard-adjoint census:")
    for s in range(n_starts):
        x0, n0 = hooked_start(s, n=8, gap=0.28)
        sfn = _adjoint_fn(n0, theta=0.1)
        hard = run_flow(
            x0,
            kind="lie",
            n0=n0,
            steps=steps,
            dt=dt,
            spheres_fn=sfn,
            reject_contact=True,
        )
        soft = run_soft_flow(
            x0,
            n0=n0,
            theta=0.1,
            steps=steps,
            dt_x=dt,
            dt_s=2e-3,
            w_m=1.0,
            w_c=0.35,
            w_t=3.0,
            w_p=1.0,
            w_f=0.05,
        )
        print(
            f"  start {s}: hard gap {hard['gap0']:.3f}->{hard['gap1']:.3f}  "
            f"soft {soft['gap0']:.3f}->{soft['gap1']:.3f}  "
            f"soft drift {soft['drift1']:.3f} gmin {soft['gmin1']:.2e}"
        )


def run_probes() -> None:
    print("--- Lie Gagliardo A/B probes ---")
    probe_point_sphere_proportional()
    probe_radius_breaks_proportionality()
    probe_flows_match_on_points()
    probe_variable_r_flows_diverge()
    print("--- adjoint lift ---")
    probe_adjoint_circle_kappa()
    probe_adjoint_breaks_point_proportionality()
    probe_adjoint_flows_diverge()


def run_soft_probes() -> None:
    print("--- soft free-σ ---")
    probe_soft_strong_pull_stays_near_adjoint()
    probe_soft_flow_opens_gap()
    probe_soft_weak_pull_drifts()
    probe_soft_vs_hard_adjoint()


# ---------------------------------------------------------------------------
# Residual contact / covering as primary energy
# ---------------------------------------------------------------------------


def reflect_swap(v: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Householder reflection through the perpendicular bisector of chord d.

    Swaps the chord endpoints as points; acts on free vectors as
    R(v) = v − 2 (v·û) û with û = d/|d|.
    """
    d2 = float(np.dot(d, d))
    if d2 < 1e-30:
        return v.copy()
    return v - (2.0 * float(np.dot(v, d)) / d2) * d


def energy_chord_contact(
    x: np.ndarray,
    n0: int = 0,
    skip_adjacent: int = 1,
    beta: float = 2.0,
    lam_T: float = 0.0,
) -> float:
    """Geodesic chord-sphere residual (Doyle–Schramm on N).

      E = Σ (½|N_i − R_d N_j|² + λ ½|T_i + R_d T_j|²) / |d|^β · w_i w_j

    Circle ⇒ 0. β=2 logarithmic barrier; β∈(2,3) stronger (TP analog).
    """
    n = len(x)
    w = edge_weights(x, n0)
    _, N = discrete_frenet(x, n0=n0)
    T = tangents(x, n0) if lam_T > 0.0 else None
    E = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            if _ring_dist(i, j, n, n0) <= skip_adjacent:
                continue
            d = x[j] - x[i]
            d2 = float(np.dot(d, d))
            if d2 < 1e-30:
                continue
            Rn = reflect_swap(N[j], d)
            res = 0.5 * float(np.dot(N[i] - Rn, N[i] - Rn))
            if lam_T > 0.0 and T is not None:
                Rt = reflect_swap(T[j], d)
                res += lam_T * 0.5 * float(np.dot(T[i] + Rt, T[i] + Rt))
            E += res / (d2 ** (0.5 * beta)) * w[i] * w[j]
    return 2.0 * E


def fd_grad_chord_contact(
    x: np.ndarray,
    n0: int = 0,
    beta: float = 2.0,
    lam_T: float = 0.0,
    h: float = 1e-6,
) -> np.ndarray:
    g = np.zeros_like(x)
    for i in range(len(x)):
        for k in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, k] += h
            xm[i, k] -= h
            g[i, k] = (
                energy_chord_contact(xp, n0=n0, beta=beta, lam_T=lam_T)
                - energy_chord_contact(xm, n0=n0, beta=beta, lam_T=lam_T)
            ) / (2.0 * h)
    return g


def run_contact_flow(
    x0: np.ndarray,
    *,
    n0: int = 0,
    steps: int = 20,
    dt: float = 5e-3,
    beta: float = 2.0,
    lam_T: float = 0.0,
    metric: str = "lie_adjoint",
    theta: float = 0.1,
) -> dict:
    """Descend residual contact energy; metric euclid | lie_adjoint | none."""
    x = x0.copy()
    E0 = energy_chord_contact(x, n0=n0, beta=beta, lam_T=lam_T)
    g0 = component_gap(x, n0) if n0 > 0 else float("nan")
    for _ in range(steps):
        g = fd_grad_chord_contact(x, n0=n0, beta=beta, lam_T=lam_T)
        if metric == "none":
            delta = g - np.mean(g, axis=0, keepdims=True)
        elif metric == "euclid":
            delta = search_direction(x, g, kind="euclid", n0=n0)
        elif metric == "lie_adjoint":
            S, _, _ = adjoint_spheres(x, n0=n0, theta=theta)
            delta = search_direction(x, g, kind="lie", n0=n0, spheres=S)
        else:
            raise ValueError(metric)
        x = x - dt * delta
        x -= np.mean(x, axis=0, keepdims=True)
    E1 = energy_chord_contact(x, n0=n0, beta=beta, lam_T=lam_T)
    g1 = component_gap(x, n0) if n0 > 0 else float("nan")
    return {"x": x, "E0": E0, "E1": E1, "gap0": g0, "gap1": g1}


def probe_chord_circle_zero() -> None:
    x = discrete_circle(24)
    E = energy_chord_contact(x)
    print(f"chord-contact circle E_N={E:.6e}")
    assert E < 1e-6


def probe_chord_rises_near_collision() -> None:
    Es = []
    for gap in (1.0, 0.25, 0.08):
        x, n0 = two_near_circles(n=10, gap=gap)
        Es.append(energy_chord_contact(x, n0=n0))
        print(f"chord-contact gap={gap:.2f} E_N={Es[-1]:.6e}")
    assert Es[0] < Es[1] < Es[2]


def probe_beta_barrier() -> None:
    """Higher β: near/far energy ratio grows (TP-style power-law barrier)."""
    x_far, n0 = two_near_circles(n=10, gap=1.0)
    x_near, _ = two_near_circles(n=10, gap=0.05)
    r2 = energy_chord_contact(x_near, n0=n0, beta=2.0) / max(
        energy_chord_contact(x_far, n0=n0, beta=2.0), 1e-12
    )
    r25 = energy_chord_contact(x_near, n0=n0, beta=2.5) / max(
        energy_chord_contact(x_far, n0=n0, beta=2.5), 1e-12
    )
    print(f"β near/far ratio: β=2 → {r2:.3f}  β=2.5 → {r25:.3f}")
    assert r25 > r2


def probe_chord_flow_opens_gap() -> None:
    x0, n0 = two_near_circles(n=8, gap=0.3)
    th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
    x0[:n0, 2] += 0.12 * np.sin(2 * th)
    r = run_contact_flow(
        x0, n0=n0, steps=15, dt=8e-3, beta=2.0, metric="lie_adjoint"
    )
    print(
        f"chord-contact flow: gap {r['gap0']:.4f}->{r['gap1']:.4f}  "
        f"E_N {r['E0']:.4e}->{r['E1']:.4e}"
    )
    assert r["gap1"] > r["gap0"]
    assert r["E1"] < r["E0"]


def probe_contact_primary_vs_mobius() -> None:
    """Same start: contact-primary vs Möbius-primary (Lie-adjoint metric)."""
    x0, n0 = two_near_circles(n=8, gap=0.3)
    th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
    x0[:n0, 2] += 0.15 * np.sin(2 * th)
    sfn = _adjoint_fn(n0, 0.1)
    rc = run_contact_flow(
        x0, n0=n0, steps=15, dt=6e-3, metric="lie_adjoint"
    )
    rm = run_flow(
        x0,
        kind="lie",
        n0=n0,
        steps=15,
        dt=6e-3,
        spheres_fn=sfn,
        reject_contact=True,
    )
    dx = float(np.linalg.norm(rc["x"] - rm["x"]))
    scale = float(np.linalg.norm(rc["x"])) + 1e-12
    print(
        f"primary A/B: contact gap {rc['gap0']:.4f}->{rc['gap1']:.4f}  "
        f"Möbius {rm['gap0']:.4f}->{rm['gap1']:.4f}  "
        f"|Δx|/|x|={dx / scale:.3e}"
    )
    assert rc["gap1"] > rc["gap0"] and rm["gap1"] > rm["gap0"]
    assert dx / scale > 1e-4


def probe_soft_contact_primary() -> None:
    """Soft free-σ with tiny w_m: Lie contact drives; covering projected."""
    x0, n0 = two_near_circles(n=8, gap=0.3)
    th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
    x0[:n0, 2] += 0.15 * np.sin(2 * th)
    r = run_soft_flow(
        x0,
        n0=n0,
        theta=0.1,
        steps=18,
        dt_x=5e-3,
        dt_s=3e-3,
        sigma_iters=4,
        w_m=0.05,
        w_c=1.0,
        w_t=3.0,
        w_p=1.0,
        w_f=0.05,
        use_lie_metric=True,
    )
    print(
        f"soft contact-primary: gap {r['gap0']:.4f}->{r['gap1']:.4f}  "
        f"contact {r['parts0']['contact']:.4e}->{r['parts1']['contact']:.4e}  "
        f"Möbius {r['parts0']['mobius']:.4e}->{r['parts1']['mobius']:.4e}  "
        f"gmin {r['gmin1']:.3e}"
    )
    assert r["gap1"] > r["gap0"]
    assert r["parts1"]["contact"] < r["parts0"]["contact"]
    assert r["gmin1"] > 1e-8


def run_contact_probes() -> None:
    print("--- residual contact primary ---")
    probe_chord_circle_zero()
    probe_chord_rises_near_collision()
    probe_beta_barrier()
    probe_chord_flow_opens_gap()
    probe_contact_primary_vs_mobius()
    probe_soft_contact_primary()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--flow", action="store_true")
    ap.add_argument("--ab", action="store_true", help="hooked basin census (point)")
    ap.add_argument(
        "--adjoint",
        action="store_true",
        help="adjoint-lift A/B probes + hooked census",
    )
    ap.add_argument(
        "--soft",
        action="store_true",
        help="soft free-σ + covering pullback experiment",
    )
    ap.add_argument(
        "--contact",
        action="store_true",
        help="residual chord-contact / covering as primary energy",
    )
    ap.add_argument("--theta", type=float, default=0.1)
    ap.add_argument("--order", type=float, default=0.5, choices=[0.5, 1.5])
    args = ap.parse_args()

    x = discrete_circle(12)
    print(f"sanity circle KS E={energy_mobius_ks(x):.6e}")

    if args.probes:
        run_probes()
    if args.flow:
        x0, n0 = two_near_circles(n=8, gap=0.3)
        for kind, dt in (("euclid", 5e-3), ("lie", 1e-2)):
            r = run_flow(
                x0, kind=kind, n0=n0, steps=15, dt=dt, order=args.order
            )
            print(
                f"flow {kind} order={args.order}: "
                f"gap {r['gap0']:.4f}->{r['gap1']:.4f}  "
                f"E {r['E0']:.4e}->{r['E1']:.4e}"
            )
    if args.ab:
        probe_ab_basin_census()
    if args.adjoint:
        print("--- adjoint lift ---")
        probe_adjoint_circle_kappa()
        probe_adjoint_breaks_point_proportionality()
        probe_adjoint_flows_diverge()
        probe_adjoint_basin_census(theta=args.theta)
    if args.soft:
        run_soft_probes()
    if args.contact:
        run_contact_probes()
    if not (
        args.probes
        or args.flow
        or args.ab
        or args.adjoint
        or args.soft
        or args.contact
    ):
        run_probes()
    print("PASS")


if __name__ == "__main__":
    main()
