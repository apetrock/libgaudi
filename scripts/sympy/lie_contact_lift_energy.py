#!/usr/bin/env python3
"""Three-term Lie contact-lift energy on a knot (investigation).

Geometric object: project a knot into a *connected section* of its contact
lift — S_i = kappa_i P_i + Pi_i — whose envelope is a candidate isotropic
coverage surface M. Not Hepworth projection_solver; not a Crane TP rederivation.

    E = w_fair E_fair + w_bar E_bar + w_ss E_ss

  E_fair  — ||rigid_log(g_ij)||_F^p, g = lie_rigid carrying (x,N)_i -> (x,N)_j
  E_bar   — pencil barrier (eps^2 + |<S_i,P_j>/<P_i,P_j>|^2)^{p/2}
            (= |1/R_TP|^p at kappa=0; blows as strands approach)
  E_ss    — sphere-sphere (eps + |<S_i,S_j>|)^{-p}  (NOT TP at kappa=0;
            blows at oriented contact <S,S>->0)

Mirrors include/gaudi/albers/lie_sphere.hpp. MATH.md 18.9 / TODO #23.

Run:
  python3 scripts/sympy/lie_contact_lift_energy.py
  python3 scripts/sympy/lie_contact_lift_energy.py --probes
  python3 scripts/sympy/lie_contact_lift_energy.py --flow
  python3 scripts/sympy/lie_contact_lift_energy.py --ablate
  # --ablate: TP-slice vs joint-(x,κ) on hard starts + barrier homotopy
"""

from __future__ import annotations

import argparse

import numpy as np
from scipy.linalg import expm
from scipy.spatial.transform import Rotation

ETA = np.diag([-1.0, 1.0, 1.0, 1.0, 1.0, -1.0])


def lie_dot(a: np.ndarray, b: np.ndarray) -> float:
    return float(
        -a[0] * b[0]
        + a[1] * b[1]
        + a[2] * b[2]
        + a[3] * b[3]
        + a[4] * b[4]
        - a[5] * b[5]
    )


def lie_sphere(c: np.ndarray, r: float) -> np.ndarray:
    c2 = float(np.dot(c, c))
    return np.array(
        [
            0.5 * (1.0 + c2 - r * r),
            0.5 * (1.0 - c2 + r * r),
            c[0],
            c[1],
            c[2],
            r,
        ],
        dtype=float,
    )


def lie_point(x: np.ndarray) -> np.ndarray:
    return lie_sphere(x, 0.0)


def lie_plane(n: np.ndarray, h: float) -> np.ndarray:
    return np.array([h, -h, n[0], n[1], n[2], 1.0], dtype=float)


def lie_contact(p: np.ndarray, n: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    return lie_point(p), lie_plane(n, float(np.dot(n, p)))


def lie_curvature_sphere(p: np.ndarray, n: np.ndarray, kappa: float) -> np.ndarray:
    """S = kappa P + Pi  (tangent plane at kappa=0)."""
    P, Pi = lie_contact(p, n)
    return kappa * P + Pi


def lie_group_defect(A: np.ndarray) -> float:
    return float(np.max(np.abs(A.T @ ETA @ A - ETA)))


def lie_algebra_defect(X: np.ndarray) -> float:
    return float(np.max(np.abs(X.T @ ETA + ETA @ X)))


def lie_rotation(R: np.ndarray) -> np.ndarray:
    A = np.eye(6)
    A[2:5, 2:5] = R
    return A


def lie_translation(t: np.ndarray) -> np.ndarray:
    t2 = 0.5 * float(np.dot(t, t))
    A = np.eye(6)
    A[0, 0] += t2
    A[0, 1] = t2
    A[1, 0] = -t2
    A[1, 1] -= t2
    A[0, 2:5] = t
    A[1, 2:5] = -t
    A[2:5, 0] = t
    A[2:5, 1] = t
    return A


def lie_rigid(R: np.ndarray, t: np.ndarray) -> np.ndarray:
    return lie_translation(t) @ lie_rotation(R)


def hat(w: np.ndarray) -> np.ndarray:
    return np.array(
        [[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]],
        dtype=float,
    )


def X_rot(w: np.ndarray) -> np.ndarray:
    X = np.zeros((6, 6))
    X[2:5, 2:5] = hat(w)
    return X


def X_trans(v: np.ndarray) -> np.ndarray:
    X = np.zeros((6, 6))
    X[0, 2:5] = v
    X[1, 2:5] = -v
    X[2:5, 0] = v
    X[2:5, 1] = v
    return X


def se3_log(R: np.ndarray, t: np.ndarray) -> tuple[np.ndarray, np.ndarray, bool]:
    """Body twist (ω, u). exact=True when exp recovers (R,t); near π may proxy."""
    w = Rotation.from_matrix(R).as_rotvec()
    th = float(np.linalg.norm(w))
    if th < 1e-12:
        return w, t.copy(), True
    if th > np.pi - 1e-4:
        return w, 0.5 * t, False
    K = hat(w)
    a = (1.0 - np.cos(th)) / (th * th)
    b = (th - np.sin(th)) / (th**3)
    V = np.eye(3) + a * K + b * (K @ K)
    u = np.linalg.solve(V, t)
    return w, u, True


def rigid_log(g: np.ndarray) -> tuple[np.ndarray, bool]:
    """so(4,2) algebra element for a rigid Lie-sphere motion."""
    R = g[2:5, 2:5]
    p0 = lie_point(np.zeros(3))
    gp = g @ p0
    t = gp[2:5] / (gp[0] + gp[1])
    om, u, exact = se3_log(R, t)
    return X_rot(om) + X_trans(u), exact


def rotation_taking(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a = a / np.linalg.norm(a)
    b = b / np.linalg.norm(b)
    c = float(np.dot(a, b))
    if c > 1.0 - 1e-14:
        return np.eye(3)
    if c < -1.0 + 1e-14:
        axis = np.array([1.0, 0.0, 0.0])
        if abs(a[0]) > 0.9:
            axis = np.array([0.0, 1.0, 0.0])
        axis = axis - np.dot(axis, a) * a
        axis /= np.linalg.norm(axis)
        K = np.array(
            [
                [0.0, -axis[2], axis[1]],
                [axis[2], 0.0, -axis[0]],
                [-axis[1], axis[0], 0.0],
            ]
        )
        return np.eye(3) + 2.0 * (K @ K)
    v = np.cross(a, b)
    s = np.linalg.norm(v)
    K = np.array(
        [[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]]
    )
    return np.eye(3) + K + K @ K * ((1.0 - c) / (s * s))


def contact_transport(
    p_i: np.ndarray, n_i: np.ndarray, p_j: np.ndarray, n_j: np.ndarray
) -> np.ndarray:
    R = rotation_taking(n_i, n_j)
    t = p_j - R @ p_i
    return lie_rigid(R, t)


def frobenius_norm(X: np.ndarray) -> float:
    return float(np.linalg.norm(X, "fro"))


def discrete_circle(
    n: int = 16,
    radius: float = 1.0,
    outward: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    th = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    x = np.stack(
        [radius * np.cos(th), radius * np.sin(th), np.zeros(n)], axis=1
    )
    # Default inward (toward axis); outward for non-singular canal sections.
    sgn = 1.0 if outward else -1.0
    N = np.stack(
        [sgn * np.cos(th), sgn * np.sin(th), np.zeros(n)], axis=1
    )
    dx = np.roll(x, -1, axis=0) - x
    ell = np.linalg.norm(dx, axis=1)
    return x, N, ell


def two_near_circles(
    n: int = 12,
    radius: float = 1.0,
    gap: float = 0.05,
    outward: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Two circles in xy, centers separated by 2r+gap (near collision)."""
    x0, N0, ell0 = discrete_circle(n, radius, outward=outward)
    shift = np.array([2.0 * radius + gap, 0.0, 0.0])
    x1 = x0 + shift
    N1 = N0.copy()
    x = np.vstack([x0, x1])
    N = np.vstack([N0, N1])
    ell = np.concatenate([ell0, ell0])
    return x, N, ell


def hopf_link_circles(
    n: int = 12, radius: float = 1.0
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Two linked unit circles (Hopf): A in xy about 0; B in xz about (r,0,0).

    B = (r + r cos s, 0, r sin s) passes through the origin (inside A's disk),
    so Lk = ±1. (A circle confined to the plane x=r does *not* link A.)
    """
    x0, N0, ell0 = discrete_circle(n, radius, outward=True)
    th = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    x1 = np.stack(
        [
            radius + radius * np.cos(th),
            np.zeros(n),
            radius * np.sin(th),
        ],
        axis=1,
    )
    c1 = np.array([radius, 0.0, 0.0])
    N1 = x1 - c1
    N1 /= np.linalg.norm(N1, axis=1)[:, None]
    dx1 = np.roll(x1, -1, axis=0) - x1
    ell1 = np.linalg.norm(dx1, axis=1)
    return np.vstack([x0, x1]), np.vstack([N0, N1]), np.concatenate([ell0, ell1])


def component_gap(x: np.ndarray, n0: int) -> float:
    """Min Euclidean distance between points of component 0 and component 1."""
    a = x[:n0]
    b = x[n0:]
    # brute force — n small
    dmin = np.inf
    for i in range(len(a)):
        d = np.linalg.norm(b - a[i], axis=1).min()
        dmin = min(dmin, float(d))
    return dmin


def edge_lengths(x: np.ndarray) -> np.ndarray:
    return np.linalg.norm(np.roll(x, -1, axis=0) - x, axis=1)


def min_ss_abs(
    x: np.ndarray,
    N: np.ndarray,
    kappa: np.ndarray,
    skip_adjacent: int = 1,
    n0: int | None = None,
) -> float:
    """Min |<S_i,S_j>| over non-skipped pairs — near 0 means at the singularity."""
    n = len(x)
    S = [
        lie_curvature_sphere(x[i], N[i], float(kappa[i])) for i in range(n)
    ]
    m = np.inf
    for i in range(n):
        for j in range(i + 1, n):
            if pair_skip(i, j, n, skip_adjacent, n0=n0):
                continue
            m = min(m, abs(lie_dot(S[i], S[j])))
    return float(m)


def envelope_centers_radii(
    x: np.ndarray, N: np.ndarray, kappa: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Canal envelope samples: c = x + N/kappa, r = 1/|kappa| (kappa!=0)."""
    k = np.asarray(kappa, dtype=float)
    safe = np.where(np.abs(k) < 1e-12, np.nan, k)
    c = x + N / safe[:, None]
    r = 1.0 / np.abs(safe)
    return c, r


# ---------------------------------------------------------------------------
# Energies
# ---------------------------------------------------------------------------


def pair_skip(
    i: int,
    j: int,
    n: int,
    skip_adjacent: int,
    n0: int | None = None,
) -> bool:
    """Skip near-diagonal pairs. If n0 is set, two equal components of size n0;
    cross-component pairs are never skipped."""
    if n0 is not None:
        if (i < n0) != (j < n0):
            return False
        ii = i if i < n0 else i - n0
        jj = j if j < n0 else j - n0
        d = min(abs(jj - ii), n0 - abs(jj - ii))
        return d <= skip_adjacent
    d = min(j - i, n - (j - i))
    return d <= skip_adjacent


def component_edge_lengths(x: np.ndarray, n0: int | None = None) -> np.ndarray:
    if n0 is None:
        return edge_lengths(x)
    e0 = np.linalg.norm(np.roll(x[:n0], -1, axis=0) - x[:n0], axis=1)
    e1 = np.linalg.norm(np.roll(x[n0:], -1, axis=0) - x[n0:], axis=1)
    return np.concatenate([e0, e1])


def energy_fair(
    x: np.ndarray,
    N: np.ndarray,
    ell: np.ndarray,
    p: float = 2.0,
    skip_adjacent: int = 1,
    n0: int | None = None,
) -> float:
    n = len(x)
    E = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            if pair_skip(i, j, n, skip_adjacent, n0=n0):
                continue
            g = contact_transport(x[i], N[i], x[j], N[j])
            xi, _ = rigid_log(g)
            E += ell[i] * ell[j] * frobenius_norm(xi) ** p
    return float(E)


def pencil_ratio(
    S_i: np.ndarray, P_i: np.ndarray, P_j: np.ndarray, eps: float
) -> float:
    den = lie_dot(P_i, P_j)
    # Soft floor on denominator (Cauchy-style); keep sign of den.
    den_s = den if abs(den) > eps else (eps if den >= 0 else -eps)
    return lie_dot(S_i, P_j) / den_s


def energy_bar(
    x: np.ndarray,
    N: np.ndarray,
    ell: np.ndarray,
    kappa: np.ndarray,
    p: float = 2.0,
    eps: float = 1e-6,
    skip_adjacent: int = 1,
    n0: int | None = None,
) -> float:
    """Pencil barrier; at kappa=0 density ~ |1/R_TP|^p (large when close)."""
    n = len(x)
    E = 0.0
    for i in range(n):
        P_i, _ = lie_contact(x[i], N[i])
        S_i = lie_curvature_sphere(x[i], N[i], float(kappa[i]))
        for j in range(n):
            if i == j or pair_skip(i, j, n, skip_adjacent, n0=n0):
                continue
            P_j, _ = lie_contact(x[j], N[j])
            r = pencil_ratio(S_i, P_i, P_j, eps)
            E += ell[i] * ell[j] * (eps * eps + r * r) ** (0.5 * p)
    return float(E)


def energy_ss(
    x: np.ndarray,
    N: np.ndarray,
    ell: np.ndarray,
    kappa: np.ndarray,
    p: float = 2.0,
    eps: float = 1e-6,
    skip_adjacent: int = 1,
    n0: int | None = None,
) -> float:
    n = len(x)
    S = [
        lie_curvature_sphere(x[i], N[i], float(kappa[i])) for i in range(n)
    ]
    E = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            if pair_skip(i, j, n, skip_adjacent, n0=n0):
                continue
            inn = abs(lie_dot(S[i], S[j]))
            E += ell[i] * ell[j] * (eps + inn) ** (-p)
    return float(E)


def energy_total(
    x: np.ndarray,
    N: np.ndarray,
    ell: np.ndarray,
    kappa: np.ndarray,
    w_fair: float = 1.0,
    w_bar: float = 1.0,
    w_ss: float = 1.0,
    p: float = 2.0,
    eps: float = 1e-6,
    skip_adjacent: int = 1,
    n0: int | None = None,
) -> dict[str, float]:
    Ef = (
        energy_fair(x, N, ell, p=p, skip_adjacent=skip_adjacent, n0=n0)
        if w_fair != 0.0
        else 0.0
    )
    Eb = (
        energy_bar(
            x,
            N,
            ell,
            kappa,
            p=p,
            eps=eps,
            skip_adjacent=skip_adjacent,
            n0=n0,
        )
        if w_bar != 0.0
        else 0.0
    )
    Es = (
        energy_ss(
            x,
            N,
            ell,
            kappa,
            p=p,
            eps=eps,
            skip_adjacent=skip_adjacent,
            n0=n0,
        )
        if w_ss != 0.0
        else 0.0
    )
    return {
        "fair": Ef,
        "bar": Eb,
        "ss": Es,
        "total": w_fair * Ef + w_bar * Eb + w_ss * Es,
    }


# Back-compat alias used by older checks
def energy(x, N, ell, p=2.0, skip_adjacent=1):
    return energy_fair(x, N, ell, p=p, skip_adjacent=skip_adjacent), []


# ---------------------------------------------------------------------------
# Identity checks
# ---------------------------------------------------------------------------


def check_group_algebra_on_circle(n: int = 12) -> None:
    x, N, _ = discrete_circle(n)
    max_g = 0.0
    max_explog = 0.0
    max_a = 0.0
    max_map = 0.0
    n_proxy = 0
    for i in range(n):
        for j in range(i + 1, n):
            g = contact_transport(x[i], N[i], x[j], N[j])
            max_g = max(max_g, lie_group_defect(g))
            xi, exact = rigid_log(g)
            max_a = max(max_a, lie_algebra_defect(xi))
            P_i, Pi_i = lie_contact(x[i], N[i])
            P_j, Pi_j = lie_contact(x[j], N[j])
            max_map = max(
                max_map,
                float(np.linalg.norm(g @ P_i - P_j)),
                float(np.linalg.norm(g @ Pi_i - Pi_j)),
            )
            if exact:
                max_explog = max(
                    max_explog, float(np.max(np.abs(expm(xi) - g)))
                )
            else:
                n_proxy += 1
    print(f"max group defect:           {max_g:.3e}")
    print(f"max rigid exp-log (exact):  {max_explog:.3e}")
    print(f"max algebra defect:         {max_a:.3e}")
    print(f"max contact map defect:     {max_map:.3e}")
    print(f"near-pi proxy pairs:        {n_proxy}")
    assert max_g < 1e-8
    assert max_explog < 1e-8
    assert max_a < 1e-8
    assert max_map < 1e-8


def check_identity_transport() -> None:
    p = np.array([0.2, -0.1, 0.3])
    n = np.array([0.0, 0.0, 1.0])
    g = contact_transport(p, n, p, n)
    xi, exact = rigid_log(g)
    print(f"identity ||xi||_F: {frobenius_norm(xi):.3e}  exact={exact}")
    assert frobenius_norm(xi) < 1e-10
    assert lie_group_defect(g) < 1e-12


def check_null_contact() -> None:
    p = np.array([0.5, 0.0, 0.0])
    n = np.array([0.0, 0.0, 1.0])
    P, Pi = lie_contact(p, n)
    assert abs(lie_dot(P, P)) < 1e-12
    assert abs(lie_dot(Pi, Pi)) < 1e-12
    assert abs(lie_dot(Pi, P)) < 1e-12
    for k in (0.0, 0.5, 2.0, -1.0):
        S = lie_curvature_sphere(p, n, k)
        assert abs(lie_dot(S, S)) < 1e-10, f"S not null at kappa={k}"
    print("null / contact of (P, Pi, S(kappa)): ok")


def check_small_ds_expansion(n: int = 64) -> None:
    x, N, _ = discrete_circle(n, radius=1.0)
    norms = []
    for i in range(n):
        j = (i + 2) % n
        g = contact_transport(x[i], N[i], x[j], N[j])
        xi, _ = rigid_log(g)
        norms.append(frobenius_norm(xi))
    mean_xi = float(np.mean(norms))
    ds = 2.0 * 2.0 * np.pi / n
    ratio = mean_xi / ds
    print(
        f"mean ||xi|| (skip 2) / chord: {ratio:.4f}  (mean_xi={mean_xi:.4e})"
    )
    assert 0.1 < ratio < 10.0


def check_grad_fd(n: int = 8, p: float = 2.0, h: float = 1e-3) -> None:
    x, N, ell = discrete_circle(n)
    E0 = energy_fair(x, N, ell, p=p, skip_adjacent=1)
    g_fd = np.zeros(3)
    for k in range(3):
        xp = x.copy()
        xm = x.copy()
        xp[0, k] += h
        xm[0, k] -= h
        Ep = energy_fair(xp, N, ell, p=p, skip_adjacent=1)
        Em = energy_fair(xm, N, ell, p=p, skip_adjacent=1)
        g_fd[k] = (Ep - Em) / (2.0 * h)
    xp = x.copy()
    xp[0] += np.array([h, -0.5 * h, 0.25 * h])
    Ep = energy_fair(xp, N, ell, p=p, skip_adjacent=1)
    print(
        f"E_fair={E0:.6e}  FD∇x0={g_fd}  |∇|={np.linalg.norm(g_fd):.3e}  "
        f"ΔE_scramble={Ep - E0:.3e}"
    )
    assert np.all(np.isfinite(g_fd))
    assert E0 > 0.0
    assert abs(Ep - E0) > 1e-10


def inv_R_tp(dp: np.ndarray, N: np.ndarray) -> float:
    """Classical 1/R_TP = 2 |N·dp| / |dp|^2 (unsigned)."""
    d2 = float(np.dot(dp, dp))
    if d2 < 1e-30:
        return 0.0
    return 2.0 * abs(float(np.dot(N, dp))) / d2


def check_bar_tp_slice(n: int = 16, p: float = 2.0, eps: float = 1e-12) -> None:
    """At kappa=0, |<Pi,P_j>/<P_i,P_j>| == 1/R_TP pairwise."""
    x, N, _ = discrete_circle(n)
    max_err = 0.0
    for i in range(n):
        P_i, Pi_i = lie_contact(x[i], N[i])
        S_i = Pi_i  # kappa=0
        for j in range(n):
            if i == j:
                continue
            dp = x[j] - x[i]
            if np.linalg.norm(dp) < 1e-14:
                continue
            P_j, _ = lie_contact(x[j], N[j])
            r = abs(pencil_ratio(S_i, P_i, P_j, eps))
            tp = inv_R_tp(dp, N[i])
            max_err = max(max_err, abs(r - tp))
    print(f"kappa=0 |ratio - 1/R_TP| max: {max_err:.3e}")
    assert max_err < 1e-9, "E_bar TP slice failed"


def check_ss_not_tp(n: int = 12) -> None:
    """At kappa=0, |<Pi_i,Pi_j>| is not 1/R_TP."""
    x, N, _ = discrete_circle(n)
    diffs = []
    for i in range(n):
        _, Pi_i = lie_contact(x[i], N[i])
        for j in range(i + 2, n):
            _, Pi_j = lie_contact(x[j], N[j])
            ss = abs(lie_dot(Pi_i, Pi_j))
            tp = inv_R_tp(x[j] - x[i], N[i])
            diffs.append(abs(ss - tp))
    mean_diff = float(np.mean(diffs))
    print(f"kappa=0 mean |<Pi,Pi> - 1/R_TP|: {mean_diff:.3e} (should be O(1))")
    assert mean_diff > 0.1, "E_ss unexpectedly matches TP"


def check_ss_contact_blowup() -> None:
    """Two identical curvature spheres => <S,S> = 0 => E_ss large."""
    p = np.array([0.0, 0.0, 0.0])
    n = np.array([0.0, 0.0, 1.0])
    S = lie_curvature_sphere(p, n, 1.0)
    assert abs(lie_dot(S, S)) < 1e-12
    # Same sphere at two sites with tiny eps
    x = np.stack([p, p + np.array([1e-9, 0, 0])])
    N = np.stack([n, n])
    ell = np.ones(2)
    kappa = np.array([1.0, 1.0])
    # Force no skip
    E_close = energy_ss(x, N, ell, kappa, p=2.0, eps=1e-12, skip_adjacent=0)
    x_far = np.stack([p, p + np.array([2.0, 0, 0])])
    N_far = np.stack([n, np.array([0.0, 0.0, 1.0])])
    E_far = energy_ss(
        x_far, N_far, ell, kappa, p=2.0, eps=1e-12, skip_adjacent=0
    )
    print(f"E_ss close-identical={E_close:.3e}  far={E_far:.3e}")
    assert E_close > 10.0 * E_far


def check_bar_near_collision_blowup() -> None:
    """E_bar rises as two circles approach; E_fair does not act as barrier."""
    gaps = [1.0, 0.2, 0.05]
    bars = []
    fairs = []
    n = 10
    for g in gaps:
        x, N, _ = two_near_circles(n=n, gap=g)
        ell = component_edge_lengths(x, n0=n)
        kappa = np.zeros(len(x))
        bars.append(
            energy_bar(
                x, N, ell, kappa, p=2.0, eps=1e-4, skip_adjacent=1, n0=n
            )
        )
        fairs.append(
            energy_fair(x, N, ell, p=2.0, skip_adjacent=1, n0=n)
        )
    print(f"E_bar gaps {gaps}: {[f'{b:.3e}' for b in bars]}")
    print(f"E_fair gaps {gaps}: {[f'{f:.3e}' for f in fairs]}")
    assert bars[0] < bars[1] < bars[2], "E_bar should rise as gap shrinks"
    print(
        f"fair ratio close/far: {fairs[-1]/fairs[0]:.3f}  "
        f"(barrier is bar, not fair)"
    )


# ---------------------------------------------------------------------------
# Probes
# ---------------------------------------------------------------------------


def probe_envelope(n: int = 16, kappa0: float = 1.0) -> None:
    x, N, _ = discrete_circle(n, radius=1.0)
    kappa = np.full(n, kappa0)
    c, r = envelope_centers_radii(x, N, kappa)
    # Inward normal on unit circle, kappa=1 => centers at origin, r=1 (unit sphere?)
    # c = x + N/kappa = (cos,sin,0) + (-cos,-sin,0)/1 = 0; r=1 — the unit sphere
    # through the circle? Actually canal of radius 1 along unit circle with
    # inward N gives the filled disk's boundary sphere degeneracy: all centers
    # coincide at 0.
    c_finite = c[np.isfinite(c[:, 0])]
    print(
        f"envelope kappa={kappa0}: center spread "
        f"{np.max(np.linalg.norm(c_finite - c_finite.mean(0), axis=1)):.3e}  "
        f"mean r={np.nanmean(r):.4f}"
    )
    if abs(kappa0 - 1.0) < 1e-12:
        assert np.nanmax(np.linalg.norm(c_finite, axis=1)) < 1e-9


def probe_term_split(n: int = 12) -> None:
    x, N, ell = discrete_circle(n)
    for k0, label in [(0.0, "plane"), (1.0, "canal1"), (2.0, "canal2")]:
        kappa = np.full(n, k0)
        parts = energy_total(
            x, N, ell, kappa, w_fair=1, w_bar=1, w_ss=1, p=2.0, eps=1e-4
        )
        print(
            f"circle {label}: fair={parts['fair']:.4e}  "
            f"bar={parts['bar']:.4e}  ss={parts['ss']:.4e}  "
            f"tot={parts['total']:.4e}"
        )


def probe_collision_gradient(gap: float = 0.08, n: int = 10, h: float = 1e-3) -> None:
    """One-sided: move left circle leftward — does E_bar drop (want separation)?"""
    x, N, _ = two_near_circles(n=n, gap=gap)
    ell = component_edge_lengths(x, n0=n)
    kappa = np.zeros(len(x))
    E0 = energy_total(
        x, N, ell, kappa, w_fair=0, w_bar=1, w_ss=1, eps=1e-4, n0=n
    )
    xp = x.copy()
    xp[:n, 0] -= h
    Ep = energy_total(
        xp,
        N,
        component_edge_lengths(xp, n0=n),
        kappa,
        w_fair=0,
        w_bar=1,
        w_ss=1,
        eps=1e-4,
        n0=n,
    )
    xm = x.copy()
    xm[:n, 0] += h
    Em = energy_total(
        xm,
        N,
        component_edge_lengths(xm, n0=n),
        kappa,
        w_fair=0,
        w_bar=1,
        w_ss=1,
        eps=1e-4,
        n0=n,
    )
    print(
        f"collision probe gap={gap}: E_bar+ss={E0['total']:.4e}  "
        f"Δseparate={Ep['total']-E0['total']:.4e}  "
        f"Δapproach={Em['total']-E0['total']:.4e}"
    )
    assert Em["total"] > E0["total"] > Ep["total"], (
        "barrier should prefer separation"
    )


def check_nonsingular_outward_canal(n: int = 12, kappa0: float = 2.0) -> None:
    """Outward N + kappa away from 1/R: spheres are not mutually contacting."""
    x, N, _ = discrete_circle(n, radius=1.0, outward=True)
    kappa = np.full(n, kappa0)
    m = min_ss_abs(x, N, kappa, skip_adjacent=1)
    print(f"outward canal kappa={kappa0}: min|<S_i,S_j>|={m:.4e}")
    assert m > 1e-3, "expected non-singular section (away from contact)"


def _E(
    x: np.ndarray,
    N: np.ndarray,
    kappa: np.ndarray,
    w_fair: float,
    w_bar: float,
    w_ss: float,
    eps: float,
    n0: int | None,
) -> float:
    return energy_total(
        x,
        N,
        component_edge_lengths(x, n0=n0),
        kappa,
        w_fair=w_fair,
        w_bar=w_bar,
        w_ss=w_ss,
        eps=eps,
        n0=n0,
    )["total"]


def fd_grad_x(
    x: np.ndarray,
    N: np.ndarray,
    kappa: np.ndarray,
    w_fair: float,
    w_bar: float,
    w_ss: float,
    eps: float,
    h: float = 1e-4,
    n0: int | None = None,
) -> np.ndarray:
    """Finite-difference ∇_x of total E (frozen N, kappa)."""
    g = np.zeros_like(x)
    for i in range(len(x)):
        for k in range(3):
            xp = x.copy()
            xm = x.copy()
            xp[i, k] += h
            xm[i, k] -= h
            g[i, k] = (
                _E(xp, N, kappa, w_fair, w_bar, w_ss, eps, n0)
                - _E(xm, N, kappa, w_fair, w_bar, w_ss, eps, n0)
            ) / (2.0 * h)
    return g


def fd_grad_kappa(
    x: np.ndarray,
    N: np.ndarray,
    kappa: np.ndarray,
    w_fair: float,
    w_bar: float,
    w_ss: float,
    eps: float,
    h: float = 1e-4,
    n0: int | None = None,
) -> np.ndarray:
    """Finite-difference ∇_kappa of total E (frozen x, N)."""
    g = np.zeros_like(kappa)
    for i in range(len(kappa)):
        kp = kappa.copy()
        km = kappa.copy()
        kp[i] += h
        km[i] -= h
        g[i] = (
            _E(x, N, kp, w_fair, w_bar, w_ss, eps, n0)
            - _E(x, N, km, w_fair, w_bar, w_ss, eps, n0)
        ) / (2.0 * h)
    return g


def refresh_component_normals(
    x: np.ndarray, n0: int, outward: bool = True
) -> np.ndarray:
    N = np.zeros_like(x)
    for c0, c1 in ((0, n0), (n0, 2 * n0)):
        ctr = x[c0:c1].mean(axis=0)
        Ni = x[c0:c1] - ctr
        nn = np.linalg.norm(Ni, axis=1)
        Ni = Ni / np.maximum(nn[:, None], 1e-12)
        if not outward:
            Ni = -Ni
        N[c0:c1] = Ni
    return N


def gauss_linking(x: np.ndarray, n0: int) -> float:
    """Discrete Gauss linking via edge midpoints (two closed polygons)."""
    a = x[:n0]
    b = x[n0:]
    link = 0.0
    for i in range(n0):
        a0, a1 = a[i], a[(i + 1) % n0]
        ma = 0.5 * (a0 + a1)
        da = a1 - a0
        for j in range(len(b)):
            b0, b1 = b[j], b[(j + 1) % len(b)]
            mb = 0.5 * (b0 + b1)
            db = b1 - b0
            r = ma - mb
            nrm = float(np.linalg.norm(r))
            if nrm < 1e-14:
                continue
            link += float(np.dot(da, np.cross(db, r))) / (nrm**3)
    return link / (4.0 * np.pi)


def mean_component_radius(x: np.ndarray, n0: int) -> float:
    r0 = float(np.linalg.norm(x[:n0] - x[:n0].mean(0), axis=1).mean())
    r1 = float(np.linalg.norm(x[n0:] - x[n0:].mean(0), axis=1).mean())
    return 0.5 * (r0 + r1)


def flow_near_circles(
    n: int = 8,
    gap0: float = 0.15,
    steps: int = 25,
    dt: float = 5e-4,
    kappa0: float = 0.0,
    outward: bool = True,
    w_fair: float = 0.0,
    w_bar: float = 1.0,
    w_ss: float = 0.25,
    eps: float = 1e-4,
) -> dict[str, float]:
    """Gradient descent on vertex positions; report gap open/close."""
    x, N, _ = two_near_circles(n=n, gap=gap0, outward=outward)
    kappa = np.full(len(x), kappa0)
    gap_hist = [component_gap(x, n)]
    E_hist = [
        energy_total(
            x,
            N,
            component_edge_lengths(x, n0=n),
            kappa,
            w_fair=w_fair,
            w_bar=w_bar,
            w_ss=w_ss,
            eps=eps,
            n0=n,
        )["total"]
    ]
    ss_hist = [min_ss_abs(x, N, kappa, n0=n)]
    for _ in range(steps):
        g = fd_grad_x(
            x, N, kappa, w_fair, w_bar, w_ss, eps, h=1e-4, n0=n
        )
        gn = float(np.linalg.norm(g))
        if gn < 1e-16:
            break
        x = x - dt * g
        N = refresh_component_normals(x, n, outward=outward)
        gap_hist.append(component_gap(x, n))
        E_hist.append(
            energy_total(
                x,
                N,
                component_edge_lengths(x, n0=n),
                kappa,
                w_fair=w_fair,
                w_bar=w_bar,
                w_ss=w_ss,
                eps=eps,
                n0=n,
            )["total"]
        )
        ss_hist.append(min_ss_abs(x, N, kappa, n0=n))
    return {
        "gap0": gap_hist[0],
        "gap1": gap_hist[-1],
        "E0": E_hist[0],
        "E1": E_hist[-1],
        "ss0": ss_hist[0],
        "ss1": ss_hist[-1],
        "steps": float(len(gap_hist) - 1),
    }


def flow_rigid_separation(
    n: int = 10,
    gap0: float = 0.1,
    steps: int = 20,
    dt: float = 0.02,
) -> dict[str, float]:
    """1-DOF probe: shift component 0 along -x by gradient of E_bar+E_ss."""
    kappa0 = 0.0
    gaps = [gap0]
    Es = []
    for s in range(steps + 1):
        gap = gaps[-1]
        x, N, _ = two_near_circles(n=n, gap=gap, outward=True)
        ell = component_edge_lengths(x, n0=n)
        kappa = np.full(len(x), kappa0)
        E = energy_total(
            x, N, ell, kappa, w_fair=0, w_bar=1, w_ss=0.25, eps=1e-4, n0=n
        )["total"]
        Es.append(E)
        if s == steps:
            break
        h = 1e-3
        xp, Np, _ = two_near_circles(n=n, gap=gap + h, outward=True)
        Ep = energy_total(
            xp,
            Np,
            component_edge_lengths(xp, n0=n),
            kappa,
            w_fair=0,
            w_bar=1,
            w_ss=0.25,
            eps=1e-4,
            n0=n,
        )["total"]
        dE = (Ep - E) / h
        gaps.append(max(1e-4, gap - dt * dE))
    return {
        "gap0": gaps[0],
        "gap1": gaps[-1],
        "E0": Es[0],
        "E1": Es[-1],
    }


def probe_flow() -> None:
    print("--- flow (non-singular section) ---")
    check_nonsingular_outward_canal()
    x_in, N_in, _ = discrete_circle(12, outward=False)
    print(
        f"inward kappa=1 min|<S,S>|={min_ss_abs(x_in, N_in, np.ones(12)):.3e} "
        f"(singularity / contact)"
    )

    # κ=0 + E_ss: parallel planes with equal N have <Pi,Pi>=0 — singularity.
    # Barrier-only (w_ss=0) rigid gap flow is the κ=0 probe.
    rigid = flow_rigid_separation()
    print(
        f"rigid gap flow (bar+ss): gap {rigid['gap0']:.4f}->{rigid['gap1']:.4f}  "
        f"E {rigid['E0']:.4e}->{rigid['E1']:.4e}"
    )
    assert rigid["gap1"] > rigid["gap0"], "rigid flow should open the gap"

    bar_only = flow_near_circles(
        n=8,
        gap0=0.2,
        steps=12,
        dt=5e-4,
        kappa0=0.0,
        outward=True,
        w_fair=0.0,
        w_bar=1.0,
        w_ss=0.0,
    )
    print(
        f"vertex flow kappa=0 bar-only: gap "
        f"{bar_only['gap0']:.4f}->{bar_only['gap1']:.4f}  "
        f"E {bar_only['E0']:.4e}->{bar_only['E1']:.4e}"
    )
    assert bar_only["gap1"] > bar_only["gap0"], (
        "TP-slice barrier flow should open the gap"
    )
    assert bar_only["E1"] < bar_only["E0"]

    # Primary: canal section away from contact singularity
    canal = flow_near_circles(
        n=8,
        gap0=0.25,
        steps=12,
        dt=2e-4,
        kappa0=2.0,
        outward=True,
        w_fair=0.05,
        w_bar=1.0,
        w_ss=0.1,
    )
    print(
        f"vertex flow kappa=2 outward: gap "
        f"{canal['gap0']:.4f}->{canal['gap1']:.4f}  "
        f"E {canal['E0']:.4e}->{canal['E1']:.4e}  "
        f"min|ss| {canal['ss0']:.3e}->{canal['ss1']:.3e}"
    )
    assert canal["ss0"] > 1e-3, "start away from sphere-contact singularity"
    assert canal["gap1"] > canal["gap0"], "canal section flow should open gap"
    assert canal["E1"] < canal["E0"], "canal section flow should lower E"
    assert canal["ss1"] > 1e-3, "flow should stay off the contact singularity"

    probe_link()


def flow_joint_kappa_circles(
    n: int = 8,
    gap0: float = 0.25,
    steps: int = 12,
    dt_x: float = 2e-4,
    dt_k: float = 5e-3,
    kappa0: float = 2.0,
    k_lo: float = 0.5,
    k_hi: float = 5.0,
    w_fair: float = 0.05,
    w_bar: float = 1.0,
    w_ss: float = 0.1,
    eps: float = 1e-4,
) -> dict[str, float]:
    """Near-circles: descend in (x, kappa) jointly."""
    x, N, _ = two_near_circles(n=n, gap=gap0, outward=True)
    kappa = np.full(len(x), kappa0)
    gap0v = component_gap(x, n)
    E0 = _E(x, N, kappa, w_fair, w_bar, w_ss, eps, n)
    ss0 = min_ss_abs(x, N, kappa, n0=n)
    k_mean0 = float(kappa.mean())
    for _ in range(steps):
        gx = fd_grad_x(
            x, N, kappa, w_fair, w_bar, w_ss, eps, n0=n
        )
        gk = fd_grad_kappa(
            x, N, kappa, w_fair, w_bar, w_ss, eps, n0=n
        )
        x = x - dt_x * gx
        kappa = np.clip(kappa - dt_k * gk, k_lo, k_hi)
        N = refresh_component_normals(x, n, outward=True)
    return {
        "gap0": gap0v,
        "gap1": component_gap(x, n),
        "E0": E0,
        "E1": _E(x, N, kappa, w_fair, w_bar, w_ss, eps, n),
        "ss0": ss0,
        "ss1": min_ss_abs(x, N, kappa, n0=n),
        "k0": k_mean0,
        "k1": float(kappa.mean()),
    }


def flow_hopf_link(
    n: int = 8,
    steps: int = 10,
    dt_x: float = 1.5e-4,
    dt_k: float = 3e-3,
    kappa0: float = 2.0,
    joint_kappa: bool = True,
    k_lo: float = 0.5,
    k_hi: float = 5.0,
    w_fair: float = 0.05,
    w_bar: float = 1.0,
    w_ss: float = 0.15,
    eps: float = 1e-4,
) -> dict[str, float]:
    """Hopf link gradient flow. Linked curves cannot untangle without crossing;
    success = E↓, stay off contact singularity, linking ~±1, no gap collapse."""
    x, N, _ = hopf_link_circles(n=n)
    kappa = np.full(len(x), kappa0)
    E0 = _E(x, N, kappa, w_fair, w_bar, w_ss, eps, n)
    ss0 = min_ss_abs(x, N, kappa, n0=n)
    gap0v = component_gap(x, n)
    link0 = gauss_linking(x, n)
    r0 = mean_component_radius(x, n)
    k0 = float(kappa.mean())
    for _ in range(steps):
        gx = fd_grad_x(
            x, N, kappa, w_fair, w_bar, w_ss, eps, n0=n
        )
        x = x - dt_x * gx
        if joint_kappa:
            gk = fd_grad_kappa(
                x, N, kappa, w_fair, w_bar, w_ss, eps, n0=n
            )
            kappa = np.clip(kappa - dt_k * gk, k_lo, k_hi)
        N = refresh_component_normals(x, n, outward=True)
    return {
        "E0": E0,
        "E1": _E(x, N, kappa, w_fair, w_bar, w_ss, eps, n),
        "ss0": ss0,
        "ss1": min_ss_abs(x, N, kappa, n0=n),
        "gap0": gap0v,
        "gap1": component_gap(x, n),
        "link0": link0,
        "link1": gauss_linking(x, n),
        "r0": r0,
        "r1": mean_component_radius(x, n),
        "k0": k0,
        "k1": float(kappa.mean()),
    }


def probe_link() -> None:
    print("--- link / joint-kappa flow ---")
    joint = flow_joint_kappa_circles()
    print(
        f"joint kappa near-circles: gap {joint['gap0']:.4f}->{joint['gap1']:.4f}  "
        f"E {joint['E0']:.4e}->{joint['E1']:.4e}  "
        f"k {joint['k0']:.3f}->{joint['k1']:.3f}  "
        f"min|ss| {joint['ss0']:.3e}->{joint['ss1']:.3e}"
    )
    assert joint["gap1"] > joint["gap0"], "joint-κ flow should open gap"
    assert joint["E1"] < joint["E0"]
    assert joint["ss1"] > 1e-3

    hopf = flow_hopf_link(joint_kappa=True)
    print(
        f"hopf joint-κ: E {hopf['E0']:.4e}->{hopf['E1']:.4e}  "
        f"gap {hopf['gap0']:.4f}->{hopf['gap1']:.4f}  "
        f"r {hopf['r0']:.4f}->{hopf['r1']:.4f}  "
        f"link {hopf['link0']:.3f}->{hopf['link1']:.3f}  "
        f"k {hopf['k0']:.3f}->{hopf['k1']:.3f}  "
        f"min|ss| {hopf['ss0']:.3e}->{hopf['ss1']:.3e}"
    )
    assert hopf["E1"] < hopf["E0"], "hopf flow should lower E"
    assert hopf["ss0"] > 1e-3 and hopf["ss1"] > 1e-3
    assert hopf["gap1"] > 0.05, "hopf gap should not collapse"
    # Linking ~ ±1 for Hopf; allow discretization drift but not unlink to ~0
    assert abs(hopf["link0"]) > 0.7, "initial Hopf geometry should be linked"
    assert abs(hopf["link1"]) > 0.5, "hopf should remain linked (no crossing)"


def run_probes() -> None:
    print("--- probes ---")
    probe_envelope(kappa0=1.0)
    probe_envelope(kappa0=2.0)
    probe_term_split()
    probe_collision_gradient()
    x, N, _ = two_near_circles(n=10, gap=0.05)
    ell = component_edge_lengths(x, n0=10)
    kappa = np.zeros(len(x))
    fair_only = energy_total(
        x, N, ell, kappa, w_fair=1, w_bar=0, w_ss=0, eps=1e-4, n0=10
    )
    print(
        f"near-collision fair-only total={fair_only['total']:.4e} "
        f"(no barrier claim)"
    )


# ---------------------------------------------------------------------------
# Globality ablation: TP-slice (κ=0, bar-only) vs joint (x,κ) Lie section
# ---------------------------------------------------------------------------


def hooked_circles(
    n: int = 8, gap: float = 0.12, hook: float = 0.55
) -> tuple[np.ndarray, np.ndarray, int]:
    """Unlinked rings in a hooked pose: second circle shifted in x and y so
    TP often compresses instead of cleanly separating."""
    x, N, _ = two_near_circles(n=n, gap=gap, outward=True)
    x[n:, 1] += hook
    N = refresh_component_normals(x, n, outward=True)
    return x, N, n


def tight_coil(
    n: int = 24, turns: float = 3.0, R: float = 0.35, r: float = 0.12
) -> tuple[np.ndarray, np.ndarray, None]:
    """Closed helical coil (unknot) — a classic TP local-trap seed."""
    th = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    phase = turns * th
    x = np.stack(
        [
            (R + r * np.cos(phase)) * np.cos(th),
            (R + r * np.cos(phase)) * np.sin(th),
            r * np.sin(phase),
        ],
        axis=1,
    )
    # Discrete Frenet-ish normal: toward coil axis in xy, lifted.
    ctr = x.mean(axis=0)
    N = x - ctr
    N /= np.linalg.norm(N, axis=1)[:, None]
    return x, N, None


def round_unknot(n: int = 24, radius: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    x, N, _ = discrete_circle(n, radius=radius, outward=True)
    return x, N


def flow_state(
    x: np.ndarray,
    N: np.ndarray,
    kappa: np.ndarray,
    n0: int | None,
    steps: int,
    dt_x: float,
    dt_k: float,
    w_fair: float,
    w_bar: float,
    w_ss: float,
    freeze_kappa: bool,
    k_lo: float = 0.5,
    k_hi: float = 5.0,
    eps: float = 1e-4,
    outward: bool = True,
) -> dict[str, float]:
    """Shared explicit flow for ablations."""
    x = x.copy()
    N = N.copy()
    kappa = kappa.copy()
    E0 = _E(x, N, kappa, w_fair, w_bar, w_ss, eps, n0)
    if n0 is not None:
        score0 = component_gap(x, n0)
    else:
        # coil: z-flatness (std z) — planar round unknot wants this ↓
        score0 = float(np.std(x[:, 2]))

    for _ in range(steps):
        gx = fd_grad_x(
            x, N, kappa, w_fair, w_bar, w_ss, eps, n0=n0
        )
        x = x - dt_x * gx
        if not freeze_kappa:
            gk = fd_grad_kappa(
                x, N, kappa, w_fair, w_bar, w_ss, eps, n0=n0
            )
            kappa = np.clip(kappa - dt_k * gk, k_lo, k_hi)
        if n0 is not None:
            N = refresh_component_normals(x, n0, outward=outward)
        else:
            ctr = x.mean(axis=0)
            N = x - ctr
            N /= np.maximum(np.linalg.norm(N, axis=1)[:, None], 1e-12)

    if n0 is not None:
        score1 = component_gap(x, n0)
        higher_better = True
    else:
        score1 = float(np.std(x[:, 2]))
        higher_better = False
    return {
        "E0": E0,
        "E1": _E(x, N, kappa, w_fair, w_bar, w_ss, eps, n0),
        "score0": score0,
        "score1": score1,
        "higher_better": higher_better,
        "ss1": min_ss_abs(x, N, kappa, n0=n0),
        "k1": float(kappa.mean()),
    }


def ablate_fixture(
    name: str,
    x: np.ndarray,
    N: np.ndarray,
    n0: int | None,
    steps: int = 12,
    dt_x: float = 2e-4,
) -> None:
    """A = TP slice (κ=0, bar-only); B = joint Lie section."""
    print(f"--- ablate {name} ---")
    kappa_tp = np.zeros(len(x))
    kappa_lie = np.full(len(x), 2.0)

    A = flow_state(
        x,
        N,
        kappa_tp,
        n0,
        steps=steps,
        dt_x=dt_x,
        dt_k=0.0,
        w_fair=0.0,
        w_bar=1.0,
        w_ss=0.0,
        freeze_kappa=True,
    )
    B = flow_state(
        x,
        N,
        kappa_lie,
        n0,
        steps=steps,
        dt_x=dt_x,
        dt_k=5e-3,
        w_fair=0.0,  # section/barrier only — fairing is a separate story
        w_bar=1.0,
        w_ss=0.1,
        freeze_kappa=False,
    )
    metric = "gap" if A["higher_better"] else "std_z(↓)"
    print(
        f"  TP-slice  A: {metric} {A['score0']:.4f}->{A['score1']:.4f}  "
        f"E {A['E0']:.4e}->{A['E1']:.4e}"
    )
    print(
        f"  Lie-joint B: {metric} {B['score0']:.4f}->{B['score1']:.4f}  "
        f"E {B['E0']:.4e}->{B['E1']:.4e}  k→{B['k1']:.3f}  "
        f"min|ss| {B['ss1']:.3e}"
    )
    if A["higher_better"]:
        # Separation: B should not trail A.
        assert B["score1"] + 1e-6 >= A["score1"] * 0.95, (
            f"{name}: Lie joint fell behind TP-slice on gap"
        )
    else:
        # Coil flattening: report only; both may move slowly in few steps.
        # Require B's energy drop and finite section (no singularity).
        assert B["E1"] < B["E0"]
        assert B["ss1"] > 1e-3


def barrier_homotopy_hooked(n: int = 8, samples: int = 7) -> None:
    """Barrier along γ-homotopy: TP on path vs Lie with κ minimized at each t."""
    print("--- barrier homotopy (hooked → separated) ---")
    x_bad, N_bad, n0 = hooked_circles(n=n, gap=0.1, hook=0.6)
    x_good, N_good, _ = two_near_circles(n=n, gap=1.2, outward=True)

    def tp_E(x: np.ndarray, N: np.ndarray) -> float:
        return _E(x, N, np.zeros(len(x)), 0.0, 1.0, 0.0, 1e-4, n0)

    def lie_E_opt_k(x: np.ndarray, N: np.ndarray) -> float:
        # Coordinate descent on κ from 2.0 (few FD steps); x frozen.
        kappa = np.full(len(x), 2.0)
        for _ in range(8):
            gk = fd_grad_kappa(
                x, N, kappa, 0.0, 1.0, 0.1, 1e-4, n0=n0
            )
            kappa = np.clip(kappa - 0.02 * gk, 0.5, 5.0)
        return _E(x, N, kappa, 0.0, 1.0, 0.1, 1e-4, n0)

    tp_path = []
    lie_path = []
    for s in range(samples):
        t = s / (samples - 1)
        x = (1.0 - t) * x_bad + t * x_good
        N = refresh_component_normals(x, n0, outward=True)
        tp_path.append(tp_E(x, N))
        lie_path.append(lie_E_opt_k(x, N))

    def rel_barrier(path: list[float]) -> float:
        # Height of max above the lower endpoint, relative to start energy.
        return (max(path) - min(path[0], path[-1])) / max(abs(path[0]), 1e-12)

    tp_rel = rel_barrier(tp_path)
    lie_rel = rel_barrier(lie_path)
    print(
        f"  TP path:  E0={tp_path[0]:.4e} E1={tp_path[-1]:.4e} "
        f"max={max(tp_path):.4e} rel_barrier={tp_rel:.4f}"
    )
    print(
        f"  Lie+κ*:   E0={lie_path[0]:.4e} E1={lie_path[-1]:.4e} "
        f"max={max(lie_path):.4e} rel_barrier={lie_rel:.4f}"
    )
    print(
        f"  rel_barrier Lie/TP={lie_rel / max(tp_rel, 1e-12):.3f} "
        f"(<1 favors Lie tunnel; scales differ so this is diagnostic)"
    )
    assert np.isfinite(lie_rel) and np.isfinite(tp_rel)


def basin_census_hooked(
    trials: int = 8, n: int = 8, seed: int = 0, steps: int = 10
) -> None:
    """Random perturbations of hooked pose; success = gap growth > 25%."""
    print(f"--- basin census hooked (trials={trials}) ---")
    rng = np.random.default_rng(seed)
    x0, N0, n0 = hooked_circles(n=n, gap=0.12, hook=0.55)
    succ_A = 0
    succ_B = 0
    for t in range(trials):
        noise = 0.04 * rng.normal(size=x0.shape)
        x = x0 + noise
        N = refresh_component_normals(x, n0, outward=True)
        A = flow_state(
            x,
            N,
            np.zeros(len(x)),
            n0,
            steps=steps,
            dt_x=2e-4,
            dt_k=0.0,
            w_fair=0.0,
            w_bar=1.0,
            w_ss=0.0,
            freeze_kappa=True,
        )
        B = flow_state(
            x,
            N,
            np.full(len(x), 2.0),
            n0,
            steps=steps,
            dt_x=2e-4,
            dt_k=5e-3,
            w_fair=0.0,
            w_bar=1.0,
            w_ss=0.1,
            freeze_kappa=False,
        )
        if A["score1"] > A["score0"] * 1.25:
            succ_A += 1
        if B["score1"] > B["score0"] * 1.25:
            succ_B += 1
    print(f"  TP-slice success {succ_A}/{trials}")
    print(f"  Lie-joint success {succ_B}/{trials}")
    # Lie should win at least as often on this fixture family.
    assert succ_B >= succ_A, "Lie joint lost basin census to TP-slice"


def probe_ablate() -> None:
    print("--- globality ablation (TP-slice vs Lie joint) ---")
    xh, Nh, n0 = hooked_circles()
    ablate_fixture("hooked_circles", xh, Nh, n0, steps=12, dt_x=2e-4)

    xc, Nc, _ = tight_coil(n=20, turns=2.5)
    ablate_fixture("tight_coil", xc, Nc, None, steps=10, dt_x=1.5e-4)

    barrier_homotopy_hooked()
    basin_census_hooked(trials=6, steps=8)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=12, help="circle samples")
    ap.add_argument(
        "--probes", action="store_true", help="run geometric probes"
    )
    ap.add_argument(
        "--flow",
        action="store_true",
        help="gradient-flow investigation (non-singular section)",
    )
    ap.add_argument(
        "--ablate",
        action="store_true",
        help="TP-slice vs Lie joint globality probes",
    )
    args = ap.parse_args()

    check_null_contact()
    check_identity_transport()
    check_group_algebra_on_circle(args.n)
    check_small_ds_expansion(max(args.n * 4, 32))
    check_grad_fd(n=min(args.n, 10))
    check_bar_tp_slice(n=max(args.n, 16))
    check_ss_not_tp(n=args.n)
    check_ss_contact_blowup()
    check_bar_near_collision_blowup()

    x, N, ell = discrete_circle(args.n)
    kappa = np.zeros(args.n)
    parts = energy_total(x, N, ell, kappa, p=2.0, eps=1e-4)
    print(
        f"circle n={args.n} kappa=0  "
        f"fair={parts['fair']:.6e}  bar={parts['bar']:.6e}  "
        f"ss={parts['ss']:.6e}"
    )

    if args.probes:
        run_probes()
    if args.flow:
        probe_flow()
    if args.ablate:
        probe_ablate()

    print("PASS")


if __name__ == "__main__":
    main()
