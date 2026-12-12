"""One-ring shape energies as local projections.

CMC and Armon already have their variation: `ring_dir` is the differential of
`ring_shape`, the same one the Gauss-Newton rows multiply. The projection is
the closest ring on the zero set of that variation.

    CMC:   H = H★
    Armon: H = H0,  z = z0 + i k0 z0/|z0|   (flat: i k0 exp(2 i axis))

The metric penalty of Armon stays soft inside the same step,
E_S = (1/2) |r_S|² with r_S the scaled (FᵀF − I). It is not a hard row.

The objective is (1/2)|x − x_live|² + (β/2)|Y − Y_live|² with β = 4, because
a left step Y ← Y exp(−ξ) has |dY|² = |dN|² / 4. |Y| = 1 and the incoming
twist gauge are constraints of the local Newton, so the spin about N is held
and the normal is what the shape operator sees.

Run: `python3 shape_projection.py`
"""

from __future__ import annotations

import numpy as np

from contact_projection import gauge_axis
from quaternionic_chiral import z_target
from quaternionic_common import frame_axes, qnormalize, ring_dir, ring_shape


def dN_dY(Y):
    """∂N/∂Y for N the third column of quat_to_R, including |Y| normalization."""
    Y = np.asarray(Y, float)
    nrm = float(np.linalg.norm(Y))
    q = Y / nrm
    P = (np.eye(4) - np.outer(q, q)) / nrm
    w, x, y, z = q
    dNdq = np.array(
        [
            [2 * y, 2 * z, 2 * w, 2 * x],
            [-2 * x, -2 * w, 2 * z, 2 * y],
            [0.0, -4 * x, -4 * y, 0.0],
        ],
        dtype=float,
    )
    return dNdq @ P


def shape_jacobian(xv, xr, Yv, Yr, u):
    """∂(H, zr, zi, c00, c11, c01) / ∂(xv, xr, Yv, Yr)."""
    xv = np.asarray(xv, float)
    xr = np.asarray(xr, float)
    Yv = np.asarray(Yv, float)
    Yr = [np.asarray(Y, float) for Y in Yr]
    m = len(xr)
    nv = frame_axes(Yv)[2]
    nr = np.array([frame_axes(Y)[2] for Y in Yr])
    npos = 3 * (1 + m)
    G = np.zeros((6, npos + 4 * (1 + m)))
    z3 = np.zeros(3)
    zxr = np.zeros_like(xr)
    znr = np.zeros_like(nr)

    def put(col, dxv, dxr, dnv, dnr):
        G[:, col] = ring_dir(xv, xr, nv, nr, u, dxv, dxr, dnv, dnr)

    for a in range(3):
        dxv = np.zeros(3)
        dxv[a] = 1.0
        put(a, dxv, zxr, z3, znr)
    for j in range(m):
        for a in range(3):
            dxr = np.zeros_like(xr)
            dxr[j, a] = 1.0
            put(3 + 3 * j + a, z3, dxr, z3, znr)
    dNv = dN_dY(Yv)
    for c in range(4):
        put(npos + c, z3, zxr, dNv[:, c], znr)
    for j in range(m):
        dN = dN_dY(Yr[j])
        for c in range(4):
            dnr = np.zeros_like(nr)
            dnr[j] = dN[:, c]
            put(npos + 4 + 4 * j + c, z3, zxr, z3, dnr)
    vals = np.array(ring_shape(xv, xr, nv, nr, u), dtype=float)
    return vals, G


def project_ring(
    xv,
    xr,
    Yv,
    Yr,
    u,
    hard,
    target,
    w_S=0.0,
    A0=1.0,
    iters=12,
):
    """Closest ring on `hard` rows of (H, zr, zi) equal to `target`.

    `hard` indexes the shape outputs. CMC passes (0,) and target (H★,).
    Armon passes (0, 1, 2) and (H0, z̄.real, z̄.imag). `w_S > 0` adds the
    soft metric penalty; it does not add a constraint.
    """
    xv = np.asarray(xv, float).copy()
    xr = np.asarray(xr, float).copy()
    Yv = np.asarray(Yv, float).copy()
    Yr = np.array(Yr, float).copy()
    hard = tuple(hard)
    target = np.asarray(target, float)
    m = len(xr)
    npos = 3 * (1 + m)
    n = npos + 4 * (1 + m)
    z0 = _pack(xv, xr, Yv, Yr)
    z = z0.copy()
    beta = 4.0
    mass = np.ones(n)
    mass[npos:] = beta
    sS = np.sqrt(max(float(w_S) * max(float(A0), 0.0), 0.0))

    def split(z):
        xv = z[0:3]
        xr = z[3:npos].reshape(m, 3)
        Yv = z[npos : npos + 4]
        Yr = z[npos + 4 :].reshape(m, 4)
        return xv, xr, Yv, Yr

    def constraints(z):
        xv, xr, Yv, Yr = split(z)
        vals, G = shape_jacobian(xv, xr, Yv, Yr, u)
        C = vals[list(hard)] - target
        Gs = G[list(hard)]
        # |Y| = 1 and the incoming twist, per frame. Neither moves N.
        for slot, Ycur, Ystart in _frames(z, z0, npos, m):
            C = np.append(C, np.dot(Ycur, Ycur) - 1.0)
            gU = np.zeros(n)
            gU[slot : slot + 4] = 2.0 * Ycur
            Gs = np.vstack([Gs, gU])
            gax = gauge_axis(Ystart)
            C = np.append(C, np.dot(gax, Ycur - Ystart))
            gG = np.zeros(n)
            gG[slot : slot + 4] = gax
            Gs = np.vstack([Gs, gG])
        rS = Js = None
        if sS > 0.0:
            rS = sS * np.array([vals[3] - 1.0, vals[4] - 1.0, np.sqrt(2.0) * vals[5]])
            Js = sS * np.vstack([G[3], G[4], np.sqrt(2.0) * G[5]])
        return C, Gs, rS, Js

    for _ in range(iters):
        C, G, rS, Js = constraints(z)
        ncon = G.shape[0]
        H = np.diag(mass)
        grad = mass * (z - z0)
        if Js is not None:
            H = H + Js.T @ Js
            grad = grad + Js.T @ rS
        K = np.zeros((n + ncon, n + ncon))
        K[:n, :n] = H
        K[:n, n:] = G.T
        K[n:, :n] = G
        rhs = np.zeros(n + ncon)
        rhs[:n] = -grad
        rhs[n:] = -C
        try:
            step = np.linalg.solve(K, rhs)[:n]
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(K, rhs, rcond=None)[0][:n]
        if not np.all(np.isfinite(step)):
            break
        alpha = 1.0
        step_n = float(np.linalg.norm(step))
        if step_n > 1.0:
            alpha = 1.0 / step_n
        moved = False
        for _ls in range(8):
            trial = z + alpha * step
            _, xr_t, Yv_t, Yr_t = split(trial)
            ok = np.isfinite(trial).all()
            ok = ok and np.linalg.norm(Yv_t) < 4.0
            ok = ok and np.max(np.linalg.norm(Yr_t, axis=1)) < 4.0
            ok = ok and np.max(np.linalg.norm(xr_t - xr_t[0], axis=1)) < 10.0 * (
                1.0 + np.max(np.linalg.norm(xr, axis=1))
            )
            if ok:
                z = trial
                moved = True
                break
            alpha *= 0.5
        if not moved:
            break
        if float(np.linalg.norm(C)) < 1e-10 and float(np.linalg.norm(step)) < 1e-10:
            break

    C, G, _, _ = constraints(z)
    n_hard = len(hard)
    if float(np.linalg.norm(C[:n_hard])) > 1e-6:
        return split(z0), False
    return split(z), True


def _pack(xv, xr, Yv, Yr):
    return np.concatenate([np.asarray(xv, float).ravel(), np.asarray(xr, float).ravel(), np.asarray(Yv, float).ravel(), np.asarray(Yr, float).ravel()])


def _frames(z, z0, npos, m):
    slots = [npos] + [npos + 4 + 4 * j for j in range(m)]
    for s in slots:
        yield s, z[s : s + 4], z0[s : s + 4]


def _sample():
    """A bent ring whose shape is not the target we will ask for."""
    from quaternionic_common import rest_spokes

    m = 6
    n = np.array([0.0, 0.0, 1.0])
    ang = np.linspace(0, 2 * np.pi, m, endpoint=False)
    rad = 0.3
    xv = np.zeros(3)
    xr = np.stack([rad * np.cos(ang), rad * np.sin(ang), 0.04 * np.cos(2 * ang)], axis=1)
    Yv = np.array([1.0, 0.0, 0.0, 0.0])
    # Tilt the ring frames off the vertical so H is nonzero.
    Yr = []
    for j in range(m):
        tilt = 0.15 * np.array([np.cos(ang[j]), np.sin(ang[j]), 0.0])
        Yr.append(qnormalize(np.array([1.0, *(-0.5 * tilt)])))
    nv = frame_axes(Yv)[2]
    u, _, _ = rest_spokes(xv, xr, n)
    return xv, xr, Yv, np.array(Yr), u


def _fd_jacobian():
    xv, xr, Yv, Yr, u = _sample()
    vals, G = shape_jacobian(xv, xr, Yv, Yr, u)
    m = len(xr)
    npos = 3 * (1 + m)
    eps = 1e-7
    z = _pack(xv, xr, Yv, Yr)

    def ev(z):
        xv, xr, Yv, Yr = z[0:3], z[3:npos].reshape(m, 3), z[npos : npos + 4], z[npos + 4 :].reshape(m, 4)
        nv = frame_axes(Yv)[2]
        nr = np.array([frame_axes(Y)[2] for Y in Yr])
        return np.array(ring_shape(xv, xr, nv, nr, u))

    worst = 0.0
    base = ev(z)
    for c in range(z.size):
        zp, zm = z.copy(), z.copy()
        zp[c] += eps
        zm[c] -= eps
        fd = (ev(zp) - ev(zm)) / (2 * eps)
        err = np.linalg.norm(G[:, c] - fd) / max(1.0, np.linalg.norm(fd))
        worst = max(worst, err)
    # β: |dN|² / |dY|² at a unit left step.
    xi = np.array([1e-3, 0.0, 0.0])
    from quaternionic_common import perturb_q_left

    Yp, _ = perturb_q_left(Yv, Yv, xi)
    dY = np.linalg.norm(Yp - Yv)
    dN = np.linalg.norm(frame_axes(Yp)[2] - frame_axes(Yv)[2])
    ratio = (dN * dN) / (dY * dY)
    return worst, ratio, vals


def main():
    worst, ratio, vals = _fd_jacobian()
    print(f"d(shape)/d(x,Y) vs FD  max rel {worst:.3e}")
    print(f"|dN|²/|dY|² = {ratio:.4f}  (β = 4)")
    assert worst < 1e-6, worst
    assert abs(ratio - 4.0) < 1e-2, ratio

    xv, xr, Yv, Yr, u = _sample()
    H0 = float(vals[0])
    (xv2, xr2, Yv2, Yr2), ok = project_ring(xv, xr, Yv, Yr, u, (0,), (H0,))
    assert ok
    nv = frame_axes(Yv2)[2]
    nr = np.array([frame_axes(Y)[2] for Y in Yr2])
    H = ring_shape(xv2, xr2, nv, nr, u)[0]
    move = np.linalg.norm(_pack(xv2, xr2, Yv2, Yr2) - _pack(xv, xr, Yv, Yr))
    print(f"fixed point  |H-H★|={abs(H - H0):.3e}  move={move:.3e}")
    assert abs(H - H0) < 1e-8 and move < 1e-6

    # Push one neighbor and ask for the original H.
    xr_p = xr.copy()
    xr_p[0] = xr_p[0] + np.array([0.0, 0.0, 0.05])
    (xv3, xr3, Yv3, Yr3), ok = project_ring(xv, xr_p, Yv, Yr, u, (0,), (H0,))
    assert ok
    nv = frame_axes(Yv3)[2]
    nr = np.array([frame_axes(Y)[2] for Y in Yr3])
    H = ring_shape(xv3, xr3, nv, nr, u)[0]
    print(f"cmc landing  |H-H★|={abs(H - H0):.3e}")
    assert abs(H - H0) < 1e-6
    for Y, Ys in [(Yv3, Yv)] + list(zip(Yr3, Yr)):
        assert abs(np.linalg.norm(Y) - 1.0) < 1e-6
        g = gauge_axis(Ys)
        assert abs(np.dot(g, Y - Ys)) < 1e-6

    zt = z_target(vals[1] + 1j * vals[2], k0=0.4)
    (xv4, xr4, Yv4, Yr4), ok = project_ring(
        xv, xr, Yv, Yr, u, (0, 1, 2), (H0, zt.real, zt.imag), w_S=1.0, A0=0.2
    )
    assert ok
    nv = frame_axes(Yv4)[2]
    nr = np.array([frame_axes(Y)[2] for Y in Yr4])
    H, zr, zi, *_ = ring_shape(xv4, xr4, nv, nr, u)
    print(f"armon landing |H-H0|={abs(H - H0):.3e} |z-z̄|={abs((zr + 1j * zi) - zt):.3e}")
    assert abs(H - H0) < 1e-6
    assert abs((zr + 1j * zi) - zt) < 1e-6

    # k0 = 0 on the reference ring does not move.
    zt0 = z_target(vals[1] + 1j * vals[2], k0=0.0)
    (xv5, xr5, Yv5, Yr5), ok = project_ring(
        xv, xr, Yv, Yr, u, (0, 1, 2), (H0, zt0.real, zt0.imag), w_S=1.0, A0=0.2
    )
    assert ok
    move = np.linalg.norm(_pack(xv5, xr5, Yv5, Yr5) - _pack(xv, xr, Yv, Yr))
    print(f"armon k0=0 move={move:.3e}")
    assert move < 1e-5
    print("shape projection passed")


if __name__ == "__main__":
    main()
