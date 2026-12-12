"""Shared quaternion / Darboux / FD helpers for quaternionic catalog energies."""

from __future__ import annotations

import numpy as np


def qmul(a, b):
    w1, x1, y1, z1 = a
    w2, x2, y2, z2 = b
    return np.array(
        [
            w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2,
            w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
            w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2,
            w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2,
        ]
    )


def qconj(q):
    return np.array([q[0], -q[1], -q[2], -q[3]])


def qnormalize(q):
    return q / np.linalg.norm(q)


def qexp(v):
    v = np.asarray(v, dtype=float)
    ang = np.linalg.norm(v)
    if ang < 1e-16:
        return np.array([1.0, 0.5 * v[0], 0.5 * v[1], 0.5 * v[2]])
    half = 0.5 * ang
    s = np.sin(half) / ang
    return np.array([np.cos(half), s * v[0], s * v[1], s * v[2]])


def qlog(q):
    q = qnormalize(q)
    if q[0] < 0:
        q = -q
    v = q[1:]
    s = np.linalg.norm(v)
    if s < 1e-16:
        return 2.0 * v
    ang = 2.0 * np.arctan2(s, q[0])
    return ang * v / s


def _hat(w):
    return np.array([[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]])


def Jl_inv(w):
    w = np.asarray(w, dtype=float)
    th = np.linalg.norm(w)
    W = _hat(w)
    if th < 1e-8:
        return np.eye(3) + 0.5 * W + (1.0 / 12.0) * (W @ W)
    a = 0.5 * th / np.tan(0.5 * th)
    uu = np.outer(w, w) / (th * th)
    return a * np.eye(3) + (1.0 - a) * uu - 0.5 * W


def Jr_inv(w):
    return Jl_inv(-np.asarray(w, dtype=float))


def quat_to_R(q):
    """World-from-body rotation matrix; columns are images of e1,e2,e3."""
    w, x, y, z = qnormalize(q)
    return np.array(
        [
            [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
        ]
    )


def omega_body_from_YiYj(Yi, Yj):
    """Body-frame relative rotation log(Yi^{-1} Yj); Lie algebra of left Yi / right Yj perturbs."""
    return qlog(qmul(qconj(qnormalize(Yi)), qnormalize(Yj)))


def omega_from_YiYj(Yi, Yj):
    """World/spatial relative rotation log(Yj Yi^{-1}).

    Pairs with world Darboux (t,b): equals R(Yi) @ omega_body_from_YiYj(Yi, Yj).
    Body log(Yi^{-1} Yj) dotted into world (t,b) is the injection bug (MATH 19.24).
    """
    return qlog(qmul(qnormalize(Yj), qconj(qnormalize(Yi))))


def domega_world_dxi(Yi, Yj):
    """Live ∂ω_world/∂ξ for Yi ← Yi exp(-ξ): R Jr_inv(ω_body) = Jr_inv(ω_world) R."""
    return quat_to_R(Yi) @ Jr_inv(omega_body_from_YiYj(Yi, Yj))


def domega_world_dxi_frozen(Yi, Yj):
    """Frozen-R GN fill ∂ω_world/∂ξ: R Jl_inv(ω_body) (R held with frames)."""
    return quat_to_R(Yi) @ Jl_inv(omega_body_from_YiYj(Yi, Yj))


def domega_world_deta(Yi, Yj):
    """∂ω_world/∂η for Yj ← Yj exp(+η): R Jr_inv(ω_body) (R fixed)."""
    return quat_to_R(Yi) @ Jr_inv(omega_body_from_YiYj(Yi, Yj))


def Yj_from_omega_world(Yi, w_world):
    """Yj with ω_world = log(Yj Yi^{-1}) equal to w_world: Yj = exp(w) Yi."""
    return qnormalize(qmul(qexp(np.asarray(w_world, dtype=float)), Yi))


def perturb_q_left(Yi, Yj, xi):
    return qnormalize(qmul(Yi, qexp(-xi))), Yj


def edge_darboux(Xi, Xj, Ni, Nj):
    """Batch edge Darboux; Xi,Xj,Ni,Nj are (E,3). Returns t,b,L."""
    dx = Xj - Xi
    nb = Ni + Nj
    nn = np.linalg.norm(nb, axis=1, keepdims=True)
    nb = nb / np.maximum(nn, 1e-300)
    dxt = dx - np.sum(dx * nb, axis=1, keepdims=True) * nb
    L = np.linalg.norm(dxt, axis=1)
    t = dxt / np.maximum(L, 1e-300)[:, None]
    b = np.cross(nb, t)
    return t, b, L


def spoke_alpha(T, B, N, t, guide_angle):
    g = np.cos(guide_angle)[:, None] * T + np.sin(guide_angle)[:, None] * B
    return np.arctan2(np.sum(t * np.cross(N, g), axis=1), np.sum(t * g, axis=1))


def tau_g_from_omega(omega, t, l):
    return float(np.dot(omega, t) / max(l, 1e-300))


def fd_check_energy(energy_fn, grad_fn, Yi, Yj, eps=1e-6, tol=1e-5):
    """Central-diff grad vs analytic for Lie-left xi. energy_fn(Yi,Yj)->E."""
    g_an = grad_fn(Yi, Yj)
    g_fd = np.zeros(3)
    for k in range(3):
        xi = np.zeros(3)
        xi[k] = eps
        Yi_p, Yj_p = perturb_q_left(Yi, Yj, xi)
        Yi_m, Yj_m = perturb_q_left(Yi, Yj, -xi)
        g_fd[k] = (energy_fn(Yi_p, Yj_p) - energy_fn(Yi_m, Yj_m)) / (2 * eps)
    err = np.linalg.norm(g_an - g_fd) / max(1.0, np.linalg.norm(g_fd))
    assert err < tol, err
    return err


def frame_axes(Y):
    """World (T, B, N) = R(Y) columns."""
    R = quat_to_R(Y)
    return R[:, 0], R[:, 1], R[:, 2]


def perturb_q_right(Y, eta):
    """Y ← Y exp(+η). Right multiply; pairs with Yi ← Yi exp(−ξ)."""
    return qnormalize(qmul(Y, qexp(np.asarray(eta, dtype=float))))


def immersion_chart(xi, xj, Ni, Nj):
    """Edge Darboux from positions and unit normals. L is the live tangential length."""
    dx = np.asarray(xj, dtype=float) - np.asarray(xi, dtype=float)
    nb = np.asarray(Ni, dtype=float) + np.asarray(Nj, dtype=float)
    s = float(np.linalg.norm(nb))
    n = nb / max(s, 1e-300)
    proj = dx - n * float(np.dot(n, dx))
    L = float(np.linalg.norm(proj))
    t = proj / max(L, 1e-300)
    b = np.cross(n, t)
    return n, t, b, L, s


def immersion_kt(xi, xj, Yi, Yj, L0):
    """Reference-metric Rodrigues (κ, τ). L0 is the baked tangential length.

    κ = −(N_j−N_i)·t / L0,  τ = −(N_j−N_i)·(n̄×t) / L0.
    A uniform scale of (xi, xj) leaves both unchanged.
    """
    _, _, Ni = frame_axes(Yi)
    _, _, Nj = frame_axes(Yj)
    n, t, b, L, _ = immersion_chart(xi, xj, Ni, Nj)
    dn = Nj - Ni
    inv = 1.0 / max(float(L0), 1e-300)
    kappa = -float(np.dot(dn, t)) * inv
    tau = -float(np.dot(dn, b)) * inv
    return kappa, tau, n, t, b, L


def immersion_alpha(xi, xj, Yi, Yj, guide=0.0):
    """Chart angle of t against the guide in Yi's tangent plane."""
    T, B, N = frame_axes(Yi)
    _, _, Nj = frame_axes(Yj)
    _, t, _, _, _ = immersion_chart(xi, xj, N, Nj)
    g = np.cos(guide) * T + np.sin(guide) * B
    return float(np.arctan2(np.dot(t, np.cross(N, g)), np.dot(t, g)))


def _dk_dtau_ddx(n, t, dn, L):
    """∂(−dn·t)/∂dx and ∂(−dn·b)/∂dx with n, dn fixed. Divide by L0 outside."""
    Pn = np.eye(3) - np.outer(n, n)
    Pt = np.eye(3) - np.outer(t, t)
    dt = (Pt @ Pn) / max(L, 1e-300)
    d_neg_dnt = -dn @ dt
    d_neg_dnb = -np.cross(dn, n) @ dt
    return d_neg_dnt, d_neg_dnb


def _dkt_dN(xi, xj, Ni, Nj, L0, dNi, dNj):
    """Directional derivative of (κ, τ) for normal increments."""
    n, t, b, L, s = immersion_chart(xi, xj, Ni, Nj)
    dx = np.asarray(xj, dtype=float) - np.asarray(xi, dtype=float)
    dn_vec = np.asarray(dNj, dtype=float) - np.asarray(dNi, dtype=float)
    dnb = np.asarray(dNi, dtype=float) + np.asarray(dNj, dtype=float)
    Pn = np.eye(3) - np.outer(n, n)
    dnbar = Pn @ dnb / max(s, 1e-300)
    dproj = -(float(np.dot(n, dx)) * dnbar + n * float(np.dot(dx, dnbar)))
    Pt = np.eye(3) - np.outer(t, t)
    dt = Pt @ dproj / max(L, 1e-300)
    db = np.cross(dnbar, t) + np.cross(n, dt)
    dn = Nj - Ni
    inv = 1.0 / max(float(L0), 1e-300)
    dkappa = -(float(np.dot(dn_vec, t)) + float(np.dot(dn, dt))) * inv
    dtau = -(float(np.dot(dn_vec, b)) + float(np.dot(dn, db))) * inv
    return dkappa, dtau


def _dt_ddx(n, t, L):
    Pn = np.eye(3) - np.outer(n, n)
    Pt = np.eye(3) - np.outer(t, t)
    return (Pt @ Pn) / max(L, 1e-300)


def immersion_alpha_state(t, Ni, Ti, Bi, guide):
    g = np.cos(guide) * Ti + np.sin(guide) * Bi
    u = np.cross(Ni, g)
    c = float(np.dot(t, u))
    d = float(np.dot(t, g))
    alpha = float(np.arctan2(c, d))
    return alpha, g, u, c, d


def _dalpha(t, Ni, g, u, c, d, dt, dNi, dg):
    du = np.cross(dNi, g) + np.cross(Ni, dg)
    dc = float(np.dot(dt, u) + np.dot(t, du))
    dd = float(np.dot(dt, g) + np.dot(t, dg))
    return (d * dc - c * dd) / max(c * c + d * d, 1e-300)


def d_immersion_alpha(xi, xj, Yi, Yj, guide=0.0):
    """∂α/∂xi, ∂α/∂xj, ∂α/∂ξ, ∂α/∂η. η does not turn Yi's guide, only the chart t."""
    Ti, Bi, Ni = frame_axes(Yi)
    Tj, Bj, Nj = frame_axes(Yj)
    n, t, _, L, s = immersion_chart(xi, xj, Ni, Nj)
    alpha, g, u, c, d = immersion_alpha_state(t, Ni, Ti, Bi, guide)
    dt_ddx = _dt_ddx(n, t, L)
    g_dx = np.zeros(3)
    for a in range(3):
        g_dx[a] = _dalpha(t, Ni, g, u, c, d, dt_ddx[:, a], np.zeros(3), np.zeros(3))
    # Yi ← Yi exp(−ξ): dT, dB, dN as in d_immersion_readings.
    # ξx: dT=0, dB=−N, dN=B; ξy: dT=N, dB=0, dN=−T; ξz: dT=−B, dB=T, dN=0.
    dT = [np.zeros(3), Ni, -Bi]
    dB = [-Ni, np.zeros(3), Ti]
    dN = [Bi, -Ti, np.zeros(3)]
    g_xi = np.zeros(3)
    cg, sg = np.cos(guide), np.sin(guide)
    dx = np.asarray(xj, dtype=float) - np.asarray(xi, dtype=float)
    Pn = np.eye(3) - np.outer(n, n)
    Pt = np.eye(3) - np.outer(t, t)
    for a in range(3):
        dg = cg * dT[a] + sg * dB[a]
        dnbar = Pn @ dN[a] / max(s, 1e-300)
        dproj = -(float(np.dot(n, dx)) * dnbar + n * float(np.dot(dx, dnbar)))
        dt = Pt @ dproj / max(L, 1e-300)
        g_xi[a] = _dalpha(t, Ni, g, u, c, d, dt, dN[a], dg)
    # Yj ← Yj exp(+η): dNj = (−Bj, Tj, 0), chart t moves, guide fixed.
    dNj = [-Bj, Tj, np.zeros(3)]
    g_eta = np.zeros(3)
    for a in range(3):
        dnbar = Pn @ dNj[a] / max(s, 1e-300)
        dproj = -(float(np.dot(n, dx)) * dnbar + n * float(np.dot(dx, dnbar)))
        dt = Pt @ dproj / max(L, 1e-300)
        g_eta[a] = _dalpha(t, Ni, g, u, c, d, dt, np.zeros(3), np.zeros(3))
    return alpha, -g_dx, g_dx, g_xi, g_eta


def d_immersion_readings(xi, xj, Yi, Yj, L0):
    """Jacobians of (κ, τ) w.r.t. xi, xj (each 2×3) and Lie increments ξ, η (each 2×3).

    ξ: Yi ← Yi exp(−ξ). η: Yj ← Yj exp(+η). Rows are (κ, τ).
    """
    Ti, Bi, Ni = frame_axes(Yi)
    Tj, Bj, Nj = frame_axes(Yj)
    n, t, _, L, _ = immersion_chart(xi, xj, Ni, Nj)
    dn = Nj - Ni
    inv = 1.0 / max(float(L0), 1e-300)
    gk, gt = _dk_dtau_ddx(n, t, dn, L)
    J_xj = np.vstack([gk, gt]) * inv
    J_xi = -J_xj
    # Yi ← Yi exp(−ξ): ∂N/∂ξx = B, ∂N/∂ξy = −T, ∂N/∂ξz = 0.
    dN_xi = [Bi, -Ti, np.zeros(3)]
    # Yj ← Yj exp(+η): ∂N/∂ηx = −B, ∂N/∂ηy = T, ∂N/∂ηz = 0.
    dN_eta = [-Bj, Tj, np.zeros(3)]
    J_xi_lie = np.zeros((2, 3))
    J_eta = np.zeros((2, 3))
    for k in range(3):
        dk, dt_ = _dkt_dN(xi, xj, Ni, Nj, L0, dN_xi[k], np.zeros(3))
        J_xi_lie[:, k] = (dk, dt_)
        dk, dt_ = _dkt_dN(xi, xj, Ni, Nj, L0, np.zeros(3), dN_eta[k])
        J_eta[:, k] = (dk, dt_)
    return J_xi, J_xj, J_xi_lie, J_eta


def verify_immersion_readings(tol=1e-5):
    """FD of reference-metric (κ, τ) against d_immersion_readings, plus the scale mode."""
    xi = np.array([0.1, -0.2, 0.05])
    xj = xi + np.array([0.35, 0.02, -0.01])
    Yi = qnormalize(np.array([0.9, 0.2, -0.1, 0.3]))
    Yj = qnormalize(qmul(qexp(np.array([0.05, -0.08, 0.02])), qnormalize(np.array([0.8, -0.25, 0.15, 0.4]))))
    _, _, Ni = frame_axes(Yi)
    _, _, Nj = frame_axes(Yj)
    _, _, _, L0, _ = immersion_chart(xi, xj, Ni, Nj)
    k0, t0, *_ = immersion_kt(xi, xj, Yi, Yj, L0)
    Jxi, Jxj, Jlie, Jeta = d_immersion_readings(xi, xj, Yi, Yj, L0)

    def kt(xi_, xj_, Yi_, Yj_):
        k, t, *_ = immersion_kt(xi_, xj_, Yi_, Yj_, L0)
        return np.array([k, t])

    eps = 1e-7
    r0 = kt(xi, xj, Yi, Yj)
    for name, J, bump in (
        ("xi", Jxi, lambda e: (xi + e, xj, Yi, Yj)),
        ("xj", Jxj, lambda e: (xi, xj + e, Yi, Yj)),
    ):
        Jfd = np.zeros((2, 3))
        for a in range(3):
            e = np.zeros(3)
            e[a] = eps
            xi_p, xj_p, Yi_p, Yj_p = bump(e)
            Jfd[:, a] = (kt(xi_p, xj_p, Yi_p, Yj_p) - r0) / eps
        err = np.linalg.norm(J - Jfd) / max(1.0, np.linalg.norm(Jfd))
        assert err < tol, (name, err)

    Jfd = np.zeros((2, 3))
    for a in range(3):
        e = np.zeros(3)
        e[a] = eps
        Yi_p, _ = perturb_q_left(Yi, Yj, e)
        Jfd[:, a] = (kt(xi, xj, Yi_p, Yj) - r0) / eps
    err = np.linalg.norm(Jlie - Jfd) / max(1.0, np.linalg.norm(Jfd))
    assert err < tol, ("lie", err)

    Jfd = np.zeros((2, 3))
    for a in range(3):
        e = np.zeros(3)
        e[a] = eps
        Yj_p = perturb_q_right(Yj, e)
        Jfd[:, a] = (kt(xi, xj, Yi, Yj_p) - r0) / eps
    err = np.linalg.norm(Jeta - Jfd) / max(1.0, np.linalg.norm(Jfd))
    assert err < tol, ("eta", err)

    a0, d_a_xi, d_a_xj, d_a_lie, d_a_eta = d_immersion_alpha(xi, xj, Yi, Yj, 0.3)

    def al(xi_, xj_, Yi_, Yj_):
        return immersion_alpha(xi_, xj_, Yi_, Yj_, 0.3)

    for name, g, bump in (
        ("a-xi", d_a_xi, lambda e: (xi + e, xj, Yi, Yj)),
        ("a-xj", d_a_xj, lambda e: (xi, xj + e, Yi, Yj)),
    ):
        gfd = np.zeros(3)
        for a in range(3):
            e = np.zeros(3)
            e[a] = eps
            xi_p, xj_p, Yi_p, Yj_p = bump(e)
            gfd[a] = (al(xi_p, xj_p, Yi_p, Yj_p) - a0) / eps
        err = np.linalg.norm(g - gfd) / max(1.0, np.linalg.norm(gfd))
        assert err < tol, (name, err)
    gfd = np.zeros(3)
    for a in range(3):
        e = np.zeros(3)
        e[a] = eps
        Yi_p, _ = perturb_q_left(Yi, Yj, e)
        gfd[a] = (al(xi, xj, Yi_p, Yj) - a0) / eps
    err = np.linalg.norm(d_a_lie - gfd) / max(1.0, np.linalg.norm(gfd))
    assert err < tol, ("a-lie", err)
    gfd = np.zeros(3)
    for a in range(3):
        e = np.zeros(3)
        e[a] = eps
        Yj_p = perturb_q_right(Yj, e)
        gfd[a] = (al(xi, xj, Yi, Yj_p) - a0) / eps
    err = np.linalg.norm(d_a_eta - gfd) / max(1.0, np.linalg.norm(gfd))
    assert err < tol, ("a-eta", err)

    mid = 0.5 * (xi + xj)
    for s in (0.5, 2.0):
        k, t, *_ = immersion_kt(mid + s * (xi - mid), mid + s * (xj - mid), Yi, Yj, L0)
        assert abs(k - k0) < 1e-12 and abs(t - t0) < 1e-12, (s, k, k0)
    return dict(kappa=k0, tau=t0, lie=err)


def dN_dxi_left(Y):
    """∂N/∂ξ for Y ← Y exp(−ξ). Columns (B, −T, 0): spin does not move N."""
    T, B, N = frame_axes(Y)
    return (B, -T, np.zeros(3))


def order_ring(v, nbrs, X, n):
    """Neighbor indices in angular order around `n`."""
    nbrs = np.asarray(nbrs, dtype=int)
    d = X[nbrs] - X[v]
    a = np.array([1.0, 0.0, 0.0]) if abs(float(n[0])) < 0.9 else np.array([0.0, 1.0, 0.0])
    t1 = np.cross(n, a)
    t1 = t1 / max(np.linalg.norm(t1), 1e-300)
    t2 = np.cross(n, t1)
    ang = np.arctan2(d @ t2, d @ t1)
    return nbrs[np.argsort(ang)]


def closed_rings(m, X, N):
    """Cyclic one-rings of interior vertices. Boundary rings (an open link) are omitted."""
    edges = {(int(min(i, j)), int(max(i, j))) for i, j in m.E}
    nb = [[] for _ in range(m.n)]
    for i, j in m.E:
        nb[int(i)].append(int(j))
        nb[int(j)].append(int(i))
    rings = {}
    for v in range(m.n):
        if len(nb[v]) < 3:
            continue
        n = np.asarray(N[v], dtype=float)
        n = n / max(np.linalg.norm(n), 1e-300)
        ordered = order_ring(v, nb[v], X, n)
        cyc = list(ordered) + [int(ordered[0])]
        if any((min(a, b), max(a, b)) not in edges for a, b in zip(cyc, cyc[1:])):
            continue
        rings[v] = ordered
    return rings


def _tangent_basis(n):
    a = np.array([1.0, 0.0, 0.0]) if abs(float(n[0])) < 0.9 else np.array([0.0, 1.0, 0.0])
    t1 = np.cross(n, a)
    t1 = t1 / max(np.linalg.norm(t1), 1e-300)
    t2 = np.cross(n, t1)
    return t1, t2


def rest_spokes(xv, xr, n):
    """Spoke coordinates in a fixed tangent basis of `n`. Held as the reference metric."""
    t1, t2 = _tangent_basis(n)
    P = np.eye(3) - np.outer(n, n)
    s = (np.asarray(xr, dtype=float) - np.asarray(xv, dtype=float)) @ P
    u = np.column_stack([s @ t1, s @ t2])
    return u, t1, t2


def _ring_prep(xv, xr, nv, nr):
    nv = np.asarray(nv, dtype=float)
    nn = float(np.linalg.norm(nv))
    n = nv / max(nn, 1e-300)
    xr = np.asarray(xr, dtype=float)
    nr = np.asarray(nr, dtype=float)
    m = len(xr)
    P = np.eye(3) - np.outer(n, n)
    W = np.zeros((3, 3))
    A = 0.0
    e = np.zeros((m, 3))
    c = np.zeros((m, 3))
    Mj = np.zeros((m, 3))
    xv = np.asarray(xv, dtype=float)
    for j in range(m):
        j1 = (j + 1) % m
        e[j] = xr[j1] - xr[j]
        c[j] = np.cross(e[j], n)
        Mj[j] = 0.5 * (nr[j] + nr[j1])
        W += np.outer(Mj[j], c[j])
        A += 0.5 * float(np.dot(n, np.cross(xr[j] - xv, xr[j1] - xv)))
    return n, nn, P, A, W, e, c, Mj, xv, xr, nr


def ring_frame(xv, xr, nv, nr, u):
    """Ring shape plus the tight principal direction in world coordinates.

    `k_loose` is the other principal curvature. `e1` is the tight one.
    """
    n, nn, P, A, W, *_ = _ring_prep(xv, xr, nv, nr)
    Sraw = P @ W @ P
    S3 = -0.5 * (Sraw + Sraw.T) / A
    s = (np.asarray(xr, dtype=float) - np.asarray(xv, dtype=float)) @ P
    u = np.asarray(u, dtype=float)
    F = (s.T @ u) @ np.linalg.inv(u.T @ u)
    b = F.T @ S3 @ F
    H = 0.5 * (b[0, 0] + b[1, 1])
    zr = 0.5 * (b[0, 0] - b[1, 1])
    zi = b[0, 1]
    zabs = float(np.hypot(zr, zi))
    theta = 0.5 * float(np.arctan2(zi, zr))
    kp, km = H + zabs, H - zabs
    if abs(kp) >= abs(km):
        k_tight, k_loose, th = kp, km, theta
    else:
        k_tight, k_loose, th = km, kp, theta + 0.5 * np.pi
    e_rest = np.array([np.cos(th), np.sin(th)])
    e1 = F @ e_rest
    ln = float(np.linalg.norm(e1))
    e1 = e1 / max(ln, 1e-300)
    return dict(H=H, zr=zr, zi=zi, k_tight=k_tight, k_loose=k_loose, th=th, F=F, n=n, e1=e1, A=A, zabs=zabs)


def ring_shape(xv, xr, nv, nr, u):
    """One-ring shape operator pulled back to the reference spokes `u`.

    Boundary integral W = Σ (N_j+N_{j+1})/2 ⊗ (e_j × n), S = −sym(P W P) / A,
    F the deformation gradient of the spokes, b = Fᵀ S F. Returns
    H, z_re, z_im and the metric Gram C = Fᵀ F.
    """
    n, nn, P, A, W, *_ = _ring_prep(xv, xr, nv, nr)
    Sraw = P @ W @ P
    S3 = -0.5 * (Sraw + Sraw.T) / A
    s = (np.asarray(xr, dtype=float) - np.asarray(xv, dtype=float)) @ P
    Uinv = np.linalg.inv(np.asarray(u, dtype=float).T @ u)
    F = (s.T @ u) @ Uinv
    b = F.T @ S3 @ F
    C = F.T @ F
    H = 0.5 * (b[0, 0] + b[1, 1])
    return H, 0.5 * (b[0, 0] - b[1, 1]), b[0, 1], C[0, 0], C[1, 1], C[0, 1]


def ring_dir(xv, xr, nv, nr, u, dxv, dxr, dnv, dnr):
    """Exact differential of ring_shape along one tangent. Not a finite difference."""
    n, nn, P, A, W, e, c, Mj, xv, xr, nr = _ring_prep(xv, xr, nv, nr)
    dn = (np.asarray(dnv, dtype=float) - n * float(np.dot(n, dnv))) / max(nn, 1e-300)
    dP = -np.outer(dn, n) - np.outer(n, dn)
    m = len(xr)
    dxv = np.asarray(dxv, dtype=float)
    dxr = np.asarray(dxr, dtype=float)
    dnr = np.asarray(dnr, dtype=float)
    dW = np.zeros((3, 3))
    dA = 0.0
    for j in range(m):
        j1 = (j + 1) % m
        dej = dxr[j1] - dxr[j]
        dc = np.cross(dej, n) + np.cross(e[j], dn)
        dMj = 0.5 * (dnr[j] + dnr[j1])
        dW += np.outer(dMj, c[j]) + np.outer(Mj[j], dc)
        rj, rj1 = xr[j] - xv, xr[j1] - xv
        drj, drj1 = dxr[j] - dxv, dxr[j1] - dxv
        dA += 0.5 * (
            float(np.dot(dn, np.cross(rj, rj1)))
            + float(np.dot(n, np.cross(drj, rj1) + np.cross(rj, drj1)))
        )
    Sraw = P @ W @ P
    dSraw = dP @ W @ P + P @ dW @ P + P @ W @ dP
    Ssym = 0.5 * (Sraw + Sraw.T)
    dSsym = 0.5 * (dSraw + dSraw.T)
    S3 = -Ssym / A
    dS3 = -dSsym / A + Ssym * (dA / (A * A))
    s = (xr - xv) @ P
    ds = (dxr - dxv) @ P + (xr - xv) @ dP
    u = np.asarray(u, dtype=float)
    Uinv = np.linalg.inv(u.T @ u)
    F = (s.T @ u) @ Uinv
    dF = (ds.T @ u) @ Uinv
    dC = dF.T @ F + F.T @ dF
    db = dF.T @ S3 @ F + F.T @ dS3 @ F + F.T @ S3 @ dF
    return (
        0.5 * (db[0, 0] + db[1, 1]),
        0.5 * (db[0, 0] - db[1, 1]),
        db[0, 1],
        dC[0, 0],
        dC[1, 1],
        dC[0, 1],
    )


def verify_ring_operator(tol=1e-5):
    """FD of the ring differential, a zero spin column, and the torus shape operator."""
    rng = np.random.default_rng(1)
    m = 6
    n = np.array([0.1, -0.2, 0.9])
    n = n / np.linalg.norm(n)
    t1, t2 = _tangent_basis(n)
    ang = np.linspace(0, 2 * np.pi, m, endpoint=False) + 0.1
    rad = 0.3 + 0.02 * np.sin(ang)
    xv = np.zeros(3)
    xr = (rad * np.cos(ang))[:, None] * t1 + (rad * np.sin(ang))[:, None] * t2
    xr = xr + 0.02 * np.cos(ang)[:, None] * n
    lift = 0.15 * rad * rad
    xv = xv + np.array([0.0, 0.0, 0.0])
    # Paraboloid-like normal tilt on the ring.
    nr = n + 0.4 * xr
    nr = nr / np.linalg.norm(nr, axis=1)[:, None]
    nv = n.copy()
    u, _, _ = rest_spokes(xv, xr, n)
    base = np.array(ring_shape(xv, xr, nv, nr, u))

    def pack(dxv, dxr, dnv, dnr):
        return np.array(ring_dir(xv, xr, nv, nr, u, dxv, dxr, dnv, dnr))

    eps = 1e-7

    def fd(dxv, dxr, dnv, dnr):
        return (
            np.array(ring_shape(xv + eps * dxv, xr + eps * dxr, nv + eps * dnv, nr + eps * dnr, u))
            - base
        ) / eps

    z3 = np.zeros(3)
    zxr = np.zeros_like(xr)
    znr = np.zeros_like(nr)
    cases = []
    for a in range(3):
        cases.append(("xv", np.eye(3)[a], zxr, z3, znr))
        cases.append(("nv", z3, zxr, np.eye(3)[a], znr))
    for j in range(m):
        for a in range(3):
            dxr = np.zeros_like(xr)
            dxr[j, a] = 1.0
            cases.append(("xr", z3, dxr, z3, znr))
            dnr = np.zeros_like(nr)
            dnr[j, a] = 1.0
            cases.append(("nr", z3, zxr, z3, dnr))
    worst = 0.0
    for name, dxv, dxr, dnv, dnr in cases:
        got = pack(dxv, dxr, dnv, dnr)
        ref = fd(dxv, dxr, dnv, dnr)
        err = np.linalg.norm(got - ref) / max(1.0, np.linalg.norm(ref))
        worst = max(worst, err)
        assert err < tol, (name, err, got, ref)
    # Spin column: a normal increment orthogonal to the variation of N under ξ_z is zero by construction.
    assert np.linalg.norm(dN_dxi_left(np.array([1.0, 0.0, 0.0, 0.0]))[2]) == 0.0

    import cr_ops as ops

    X, F, phi = ops.torus(1.0, 0.35, 48, 24)
    mesh = ops.build_mesh(F, len(X))
    N = np.zeros_like(X)
    a, b, c = X[F[:, 0]], X[F[:, 1]], X[F[:, 2]]
    cr = np.cross(b - a, c - a)
    for k in range(3):
        np.add.at(N, F[:, k], cr)
    N /= np.linalg.norm(N, axis=1)[:, None]
    rings = closed_rings(mesh, X, N)
    v = next(iter(rings))
    idx = rings[v]
    uu, _, _ = rest_spokes(X[v], X[idx], N[v])
    H, zr, zi, *_ = ring_shape(X[v], X[idx], N[v], N[idx], uu)
    # Outward normal: κ = −⟨dN, t⟩, so κ_θ = −1/r and κ_φ = −cos φ / (R + r cos φ).
    R, r = 1.0, 0.35
    ph = float(phi[v])
    k_th = -1.0 / r
    k_ph = -np.cos(ph) / (R + r * np.cos(ph))
    Hs, zs = 0.5 * (k_th + k_ph), 0.5 * abs(k_th - k_ph)
    assert abs(H - Hs) < 0.15, (H, Hs, v)
    assert abs(np.hypot(zr, zi) - zs) < 0.15, (np.hypot(zr, zi), zs)
    return dict(fd=worst, H=H, H_ref=Hs)


def fd_check_residual_J(r_fn, J_an_fn, Yi, Yj, eps=1e-7, tol=5e-5):
    """r_fn(Yi,Yj)->R^n, J_an_fn(Yi,Yj)->(n,3) analytic dr/dxi."""
    r0 = r_fn(Yi, Yj)
    J_an = J_an_fn(Yi, Yj)
    J_fd = np.zeros_like(J_an)
    for k in range(3):
        xi = np.zeros(3)
        xi[k] = eps
        Yi_p, Yj_p = perturb_q_left(Yi, Yj, xi)
        J_fd[:, k] = (r_fn(Yi_p, Yj_p) - r0) / eps
    err = np.linalg.norm(J_an - J_fd) / max(1.0, np.linalg.norm(J_fd))
    assert err < tol, err
    return err
