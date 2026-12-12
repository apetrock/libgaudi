"""Store-free contact rows as projections.

The demo runs `contact_net_gn` with no edge store, so the live rows are the
directed tangency, `|Y| = 1`, and the twist gauge `(conj(Y0) Y)_z`.

Tangency (the C++ `free_tangency`, before the frame-start offset):

    T(d, ni, nj) = ni . d / |d| - k |d| / 2
    k = -(nj - ni) . t / L,   t = dt / L,  dt = d - nbar (d . nbar)
    nbar = (ni + nj) / |ni + nj|

Under unit normals the two directions of an edge are independent. With
A = (ni + nj) . d, B = (nj - ni) . d, M2 = |ni + nj|^2, D2 = |d|^2 and
L2 = D2 - A^2 / M2 (so ni . d = (A - B) / 2 and k = -B / L2),

    T(d, ni, nj)  = (A - B) / (2 |d|) + B |d| / (2 L2)
    T(-d, nj, ni) = -(A + B) / (2 |d|) + B |d| / (2 L2)
    T_ij - T_ji   = A / |d|
    T_ij + T_ji   = B (D2 - L2) / (|d| L2) = B A^2 / (M2 |d| L2)

`T_ij - T_ji` is the mean-normal offset. `T_ij + T_ji` is the curvature
term and vanishes with B, i.e. with k. Neither row is redundant, so one
edge carries two scalar constraints, not one hyperboloid. The local
step is the closest (xi, xj, Yi, Yj) on that set (translation drops out,
because T sees only d). `|Y| = 1` and the gauge are a separate per-vertex
projection: drop the gauge component and normalize.

Gradients are the sympy Jacobian of T, checked against the directional
derivative already in `contact_net_gn.hpp`. No finite differences in the prox.
"""

from __future__ import annotations

import numpy as np
import sympy as sp


def _vec(name):
    return sp.Matrix([sp.symbols(f"{name}{i}", real=True) for i in range(3)])


def tangency_expr(d, ni, nj):
    nsum = ni + nj
    nn = sp.sqrt(nsum.dot(nsum))
    nb = nsum / nn
    dt = d - nb * d.dot(nb)
    L2 = dt.dot(dt)
    k = -(nj - ni).dot(dt) / L2
    leng = sp.sqrt(d.dot(d))
    return ni.dot(d) / leng - sp.Rational(1, 2) * k * leng


def unit_normal_identities():
    """Clear the denominators and prove the two-spoke split. Fast: scalars."""
    A, B, D2, M2 = sp.symbols("A B D2 M2", positive=True)
    L2 = (M2 * D2 - A ** 2) / M2
    # Numerator of 2 |d| L2 M2 T. Forward uses 2 ni.d = A - B.
    # Reverse uses 2 nj.(-d) = -(A + B).
    def num(two_nd):
        return sp.expand(two_nd * (M2 * D2 - A ** 2) + B * D2 * M2)

    Ni = num(A - B)
    Nj = num(-(A + B))
    diff = sp.factor(Ni - Nj - 2 * A * (M2 * D2 - A ** 2))
    sm = sp.factor(Ni + Nj - 2 * B * A ** 2)
    assert diff == 0 and sm == 0
    return Ni, Nj


def sympy_jacobian_at(d, ni, nj):
    sd, sni, snj = _vec("d"), _vec("ni"), _vec("nj")
    T = tangency_expr(sd, sni, snj)
    gens = list(sd) + list(sni) + list(snj)
    J = sp.Matrix([T]).jacobian(gens)
    subs = {gens[i]: v for i, v in enumerate(list(d) + list(ni) + list(nj))}
    return np.array([complex(j.subs(subs)).real for j in J], dtype=float)


def tangency(d, ni, nj):
    d = np.asarray(d, float)
    ni = np.asarray(ni, float)
    nj = np.asarray(nj, float)
    nsum = ni + nj
    nn = np.linalg.norm(nsum)
    leng = np.linalg.norm(d)
    if nn < 1e-14 or leng < 1e-14:
        return 0.0
    nb = nsum / nn
    dt = d - nb * np.dot(d, nb)
    L2 = np.dot(dt, dt)
    if L2 < 1e-18:
        return 0.0
    k = -np.dot(nj - ni, dt) / L2
    return np.dot(ni, d) / leng - 0.5 * k * leng


def tangency_grad(d, ni, nj):
    """∂T/∂(d, ni, nj). Same reduction as `free_tangency_dir`."""
    d = np.asarray(d, float)
    ni = np.asarray(ni, float)
    nj = np.asarray(nj, float)
    nsum = ni + nj
    nn = np.linalg.norm(nsum)
    leng = np.linalg.norm(d)
    z = np.zeros(3)
    if nn < 1e-14 or leng < 1e-14:
        return z, z, z
    uh = d / leng
    nb = nsum / nn
    sproj = np.dot(d, nb)
    dt = d - sproj * nb
    L = np.linalg.norm(dt)
    if L < 1e-14:
        return z, z, z
    t = dt / L
    dn = nj - ni
    k = -np.dot(dn, t) / L

    def dir_at(dd, dni, dnj):
        dlen = np.dot(uh, dd)
        duh = (dd - uh * dlen) / leng
        dnsum = dni + dnj
        dnb = (dnsum - nb * np.dot(nb, dnsum)) / nn
        dsproj = np.dot(dd, nb) + np.dot(d, dnb)
        ddt = dd - dsproj * nb - sproj * dnb
        dL = np.dot(t, ddt)
        dtt = (ddt - t * dL) / L
        ddn = dnj - dni
        dk = -(np.dot(ddn, t) + np.dot(dn, dtt)) / L - k * dL / L
        return np.dot(dni, uh) + np.dot(ni, duh) - 0.5 * (dk * leng + k * dlen)

    def pack(which):
        g = np.zeros(3)
        for c in range(3):
            e = np.zeros(3)
            e[c] = 1.0
            dd = e if which == 0 else z
            dni = e if which == 1 else z
            dnj = e if which == 2 else z
            g[c] = dir_at(dd, dni, dnj)
        return g

    return pack(0), pack(1), pack(2)


def frame_normal(Y):
    """n = Y e3 conj(Y) / |Y|^2, Y = (w, x, y, z), and dn/dY (3, 4)."""
    Y = np.asarray(Y, float)
    w, x, y, z = Y
    l2 = np.dot(Y, Y)
    M = np.array([2 * (x * z + w * y), 2 * (y * z - w * x), w * w - x * x - y * y + z * z])
    if l2 < 1e-18:
        return np.array([0.0, 0.0, 1.0]), np.zeros((3, 4))
    dM = np.array([
        [2 * y, 2 * z, 2 * w, 2 * x],
        [-2 * x, -2 * w, 2 * z, 2 * y],
        [2 * w, -2 * x, -2 * y, 2 * z],
    ], dtype=float)
    dn = dM / l2 - (2.0 / (l2 * l2)) * np.outer(M, Y)
    return M / l2, dn


def gauge_axis(Y0):
    """`(conj(Y0) Y)_z = g · Y`, g = (-z0, y0, -x0, w0)."""
    w, x, y, z = np.asarray(Y0, float)
    return np.array([-z, y, -x, w])


def project_unit_gauge(Y, Y0):
    """Closest Y on |Y| = 1 and g · Y = 0. g is unit when |Y0| = 1."""
    g = gauge_axis(Y0)
    gg = np.dot(g, g)
    if gg < 1e-18:
        n = np.linalg.norm(Y)
        return Y / n if n > 1e-14 else np.array([1.0, 0.0, 0.0, 0.0])
    u = np.asarray(Y, float) - g * (np.dot(g, Y) / gg)
    n = np.linalg.norm(u)
    if n < 1e-14:
        # Pure gauge: any unit vector orthogonal to g. Take a basis vector.
        axis = int(np.argmin(np.abs(g)))
        e = np.zeros(4)
        e[axis] = 1.0
        u = e - g * (g[axis] / gg)
        n = np.linalg.norm(u)
    return u / n


def coupling_jacobian(xi, xj, Yi, Yj, ci, cj, length=None):
    """Rows of the tangency constraints, and |d|^2 - length^2 when asked.

    Unit and gauge are not included: those are the vertex projection. Returns
    `(C, G)` with `G` shaped `(ncon, 14)` on `(xi, xj, Yi, Yj)`.
    """
    xi, xj = np.asarray(xi, float), np.asarray(xj, float)
    Yi, Yj = np.asarray(Yi, float), np.asarray(Yj, float)
    na, dna = frame_normal(Yi)
    nb, dnb = frame_normal(Yj)
    d = xj - xi
    Ti = tangency(d, na, nb) - ci
    Tj = tangency(-d, nb, na) - cj
    gd, gni, gnj = tangency_grad(d, na, nb)
    hd, hnj, hni = tangency_grad(-d, nb, na)
    G = np.zeros((2, 14))
    G[0, 0:3] = -gd
    G[0, 3:6] = gd
    G[0, 6:10] = gni @ dna
    G[0, 10:14] = gnj @ dnb
    G[1, 0:3] = hd
    G[1, 3:6] = -hd
    G[1, 6:10] = hni @ dna
    G[1, 10:14] = hnj @ dnb
    C = [Ti, Tj]
    if length is not None:
        C.append(np.dot(d, d) - length * length)
        gL = np.zeros(14)
        gL[0:3] = -2.0 * d
        gL[3:6] = 2.0 * d
        G = np.vstack([G, gL])
    return np.array(C, dtype=float), G


def project_edge(xi, xj, Yi, Yj, ci, cj, length=None, iters=20):
    """Closest (xi, xj, Yi, Yj) with both directed tangencies at (ci, cj).

    Objective 1/2 |z - z0|^2. Constraints depend on d = xj - xi and the
    normals, so the midpoint does not move. `length` adds |d| = length.
    Full Newton steps; halve only when the trial is non-finite or the edge
    length dies.
    """
    z0 = np.concatenate([xi, xj, Yi, Yj]).astype(float)
    z = z0.copy()
    # Two tangencies, optional length, and unit + gauge on each frame.
    ncon = (3 if length is not None else 2) + 4

    def split(z):
        return z[0:3], z[3:6], z[6:10], z[10:14]

    def constraints(z):
        a, b, Ya, Yb = split(z)
        C, G = coupling_jacobian(a, b, Ya, Yb, ci, cj, length)
        # |Y| = 1 and the twist about the body normal, measured from the
        # incoming frame. Both leave the normal fixed, so tangency does not
        # see them, but they stop the Newton sliding off along its kernel.
        for slot, Ycur, Ystart in ((6, Ya, z0[6:10]), (10, Yb, z0[10:14])):
            C = np.append(C, np.dot(Ycur, Ycur) - 1.0)
            gU = np.zeros(14)
            gU[slot:slot + 4] = 2.0 * Ycur
            gax = gauge_axis(Ystart)
            C = np.append(C, np.dot(gax, Ycur) - np.dot(gax, Ystart))
            gG = np.zeros(14)
            gG[slot:slot + 4] = gax
            G = np.vstack([G, gU, gG])
        return C, G

    for _ in range(iters):
        C, G = constraints(z)
        n = 14 + ncon
        K = np.zeros((n, n))
        K[0:14, 0:14] = np.eye(14)
        K[0:14, 14:] = G.T
        K[14:, 0:14] = G
        rhs = np.zeros(n)
        rhs[0:14] = z0 - z
        rhs[14:] = -C
        try:
            step = np.linalg.solve(K, rhs)[:14]
        except np.linalg.LinAlgError:
            break
        alpha = 1.0
        # A full step along a nearly-vanishing tangential edge sends Y to
        # infinity. Cap the first try and reject a trial that leaves a
        # neighbourhood of the start.
        step_n = np.linalg.norm(step)
        if step_n > 1.0:
            alpha = 1.0 / step_n
        moved = False
        for _ls in range(12):
            trial = z + alpha * step
            a, b, Ya, Yb = split(trial)
            near = (np.linalg.norm(Ya) < 4.0 and np.linalg.norm(Yb) < 4.0
                    and np.linalg.norm(b - a) < 10.0 * max(np.linalg.norm(z0[3:6] - z0[0:3]), 1e-6))
            if (np.all(np.isfinite(trial)) and near and np.linalg.norm(b - a) > 1e-8
                    and np.linalg.norm(Ya) > 1e-8 and np.linalg.norm(Yb) > 1e-8):
                z = trial
                moved = True
                break
            alpha *= 0.5
        if not moved or np.linalg.norm(alpha * step) < 1e-14:
            break
    C, _ = constraints(z)
    if not np.all(np.isfinite(C)) or np.linalg.norm(C) > 1e-6:
        return split(z0), constraints(z0)[0]
    return split(z), C


def check():
    Ni, Nj = unit_normal_identities()
    print("unit-normal numerators", Ni, Nj)

    rng = np.random.default_rng(0)
    d = rng.normal(size=3)
    ni = rng.normal(size=3)
    nj = rng.normal(size=3)
    ni /= np.linalg.norm(ni)
    nj /= np.linalg.norm(nj)
    Js = sympy_jacobian_at(d, ni, nj)
    gd, gni, gnj = tangency_grad(d, ni, nj)
    Jn = np.concatenate([gd, gni, gnj])
    err = np.max(np.abs(Js - Jn))
    print(f"grad vs sympy max {err:.3e}")
    assert err < 1e-9

    # The scalar split, on this unit pair.
    A = np.dot(ni + nj, d)
    B = np.dot(nj - ni, d)
    D2 = np.dot(d, d)
    M2 = np.dot(ni + nj, ni + nj)
    L2 = D2 - A * A / M2
    Ti = tangency(d, ni, nj)
    Tj = tangency(-d, nj, ni)
    pred_diff = A / np.sqrt(D2)
    pred_sum = B * (D2 - L2) / (np.sqrt(D2) * L2)
    print(f"split diff {Ti - Tj:.6e} pred {pred_diff:.6e} sum {Ti + Tj:.6e} pred {pred_sum:.6e}")
    assert abs((Ti - Tj) - pred_diff) < 1e-9
    assert abs((Ti + Tj) - pred_sum) < 1e-9

    # Unit + gauge.
    Y0 = np.array([0.5, 0.5, 0.5, 0.5])
    Y0 /= np.linalg.norm(Y0)
    Y = project_unit_gauge(Y0 + rng.normal(size=4), Y0)
    g = gauge_axis(Y0)
    print(f"unit {np.linalg.norm(Y):.3e} gauge {np.dot(g, Y):.3e}")
    assert abs(np.linalg.norm(Y) - 1) < 1e-12
    assert abs(np.dot(g, Y)) < 1e-12
    Yfix = project_unit_gauge(Y, Y0)
    assert np.linalg.norm(Yfix - Y) < 1e-12

    # Edge prox: a perturbed edge lands on its own tangency targets.
    xi = np.zeros(3)
    xj = np.array([0.4, 0.05, 0.02])
    Yi = np.array([1.0, 0.0, 0.0, 0.0])
    Yj = np.array([0.96, 0.1, 0.2, 0.15])
    Yj /= np.linalg.norm(Yj)
    na, _ = frame_normal(Yi)
    nb, _ = frame_normal(Yj)
    d0 = xj - xi
    ci = tangency(d0, na, nb)
    cj = tangency(-d0, nb, na)
    xi2 = xi + np.array([0.02, -0.03, 0.01])
    xj2 = xj + np.array([-0.01, 0.04, 0.02])
    Yi2 = project_unit_gauge(Yi + np.array([0.0, 0.15, -0.1, 0.05]), Yi)
    Yj2 = project_unit_gauge(Yj + np.array([0.05, -0.1, 0.08, 0.02]), Yj)
    (a, b, Ya, Yb), C = project_edge(xi2, xj2, Yi2, Yj2, ci, cj)
    print(f"edge prox |C| {np.linalg.norm(C):.3e} move {np.linalg.norm(np.concatenate([a, b, Ya, Yb]) - np.concatenate([xi2, xj2, Yi2, Yj2])):.3e}")
    assert np.linalg.norm(C) < 1e-8
    # Already feasible: a fixed point.
    (a2, b2, Ya2, Yb2), C2 = project_edge(a, b, Ya, Yb, ci, cj)
    drift = np.linalg.norm(np.concatenate([a2 - a, b2 - b, Ya2 - Ya, Yb2 - Yb]))
    print(f"fixed point drift {drift:.3e}")
    assert drift < 1e-8
    # Midpoint stays: the constraint does not see a translation.
    mid0 = 0.5 * (xi2 + xj2)
    mid1 = 0.5 * (a + b)
    print(f"midpoint drift {np.linalg.norm(mid1 - mid0):.3e}")
    assert np.linalg.norm(mid1 - mid0) < 1e-8
    L0 = np.linalg.norm(xj2 - xi2)
    (aL, bL, _, _), CL = project_edge(xi2, xj2, Yi2, Yj2, ci, cj, length=L0)
    print(f"length prox |C| {np.linalg.norm(CL):.3e} |d| {np.linalg.norm(bL - aL):.6e}")
    assert np.linalg.norm(CL) < 1e-8
    assert abs(np.linalg.norm(bL - aL) - L0) < 1e-8


if __name__ == "__main__":
    check()
