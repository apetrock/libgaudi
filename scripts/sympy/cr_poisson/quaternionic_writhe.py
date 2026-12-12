"""Writhe as the angle of ∇κ₂ off the tight principal direction (MATH.md 19.24).

On a surface of revolution ∇κ₂ lies along the tight principal direction, so
β★ = 0 is zero there. A nonzero β★ tilts that gradient around the tube.
The residual is the tangent cross product, so a vanishing gradient is a
minimizer rather than an undefined angle. Normals come from Y; the spin
column is zero.

  ê(β) = cos β e1 + sin β e2
  r = √(w A)  n · (∇κ₂ × ê)

Run: `python3 quaternionic_writhe.py`
"""

from __future__ import annotations

import numpy as np

from quaternionic_common import (
    dN_dxi_left,
    frame_axes,
    perturb_q_left,
    ring_dir,
    ring_frame,
)


def _grad(xv, xr, n, k0, kn):
    P = np.eye(3) - np.outer(n, n)
    s = (np.asarray(xr, dtype=float) - np.asarray(xv, dtype=float)) @ P
    M = s.T @ s + np.outer(n, n)
    g = np.linalg.solve(M, s.T @ (np.asarray(kn, dtype=float) - k0))
    return P @ g


def _dk_loose(H, zr, zi, dH, dzr, dzi):
    """Differential of the loose principal curvature, away from |κ1| = |κ2|."""
    zabs = float(np.hypot(zr, zi))
    dz = (zr * dzr + zi * dzi) / max(zabs, 1e-300)
    kp, km = H + zabs, H - zabs
    if abs(kp) >= abs(km):
        return dH - dz
    return dH + dz


def _dtheta(zr, zi, dzr, dzi):
    z2 = zr * zr + zi * zi
    return 0.5 * (zr * dzi - zi * dzr) / max(z2, 1e-300)


def writhe_scalar(xv, xr, nv, nr, u, states_n, beta):
    """states_n: list of ring_frame dicts at the ring vertices, same order as xr."""
    st = ring_frame(xv, xr, nv, nr, u)
    k2 = np.array([s["k_loose"] for s in states_n])
    g = _grad(xv, xr, st["n"], st["k_loose"], k2)
    e2 = np.cross(st["n"], st["e1"])
    ehat = np.cos(beta) * st["e1"] + np.sin(beta) * e2
    cross = float(np.dot(st["n"], np.cross(g, ehat)))
    return cross, st, g, ehat


def writhe_residual(xv, xr, nv, nr, u, nbr_pack, beta, w, A):
    """nbr_pack: list of (xw, xring, nw, nring, u) for each ring vertex."""
    states = [ring_frame(xw, xring, nw, nring, uu) for xw, xring, nw, nring, uu in nbr_pack]
    cross, st, _, _ = writhe_scalar(xv, xr, nv, nr, u, states, beta)
    return np.array([np.sqrt(max(w * abs(A), 0.0)) * cross])


def _apply_state_dir(xv, xr, nv, nr, u, dxv, dxr, dnv, dnr):
    """dk_loose and the pieces of de1 from one tangent, plus dn."""
    st = ring_frame(xv, xr, nv, nr, u)
    dH, dzr, dzi, *_ = ring_dir(xv, xr, nv, nr, u, dxv, dxr, dnv, dnr)
    dk = _dk_loose(st["H"], st["zr"], st["zi"], dH, dzr, dzi)
    dth = _dtheta(st["zr"], st["zi"], dzr, dzi)
    # de1 from dF and dθ. Rebuild dF the same way ring_dir does, via a second pass
    # on the frame: differentiate F @ e_rest.
    n = st["n"]
    nn = float(np.linalg.norm(nv))
    dn = (np.asarray(dnv, dtype=float) - n * float(np.dot(n, dnv))) / max(nn, 1e-300)
    P = np.eye(3) - np.outer(n, n)
    dP = -np.outer(dn, n) - np.outer(n, dn)
    u = np.asarray(u, dtype=float)
    s = (np.asarray(xr, dtype=float) - np.asarray(xv, dtype=float)) @ P
    ds = (np.asarray(dxr, dtype=float) - np.asarray(dxv, dtype=float)) @ P + (
        np.asarray(xr, dtype=float) - np.asarray(xv, dtype=float)
    ) @ dP
    Uinv = np.linalg.inv(u.T @ u)
    dF = (ds.T @ u) @ Uinv
    th = st["th"]
    e_rest = np.array([np.cos(th), np.sin(th)])
    de_rest = dth * np.array([-np.sin(th), np.cos(th)])
    raw = st["F"] @ e_rest
    draw = dF @ e_rest + st["F"] @ de_rest
    ln = float(np.linalg.norm(raw))
    de1 = (draw - st["e1"] * float(np.dot(st["e1"], draw))) / max(ln, 1e-300)
    return dk, de1, dn, st


def writhe_dir(xv, xr, nv, nr, u, nbr, beta, dxv, dxr, dnv, dnr, dnbr):
    """Exact differential of the cross. dnbr[j] is the tangent for neighbor j's star.

    Each entry of dnbr is (dxw, dxring, dnw, dnring) or None.
    """
    states = []
    dks = []
    for j, (pack, tang) in enumerate(zip(nbr, dnbr)):
        xw, xring, nw, nring, uu = pack
        if tang is None:
            states.append(ring_frame(xw, xring, nw, nring, uu))
            dks.append(0.0)
        else:
            dk, _, _, st = _apply_state_dir(xw, xring, nw, nring, uu, *tang)
            states.append(st)
            dks.append(dk)
    dk0, de1, dn, st = _apply_state_dir(xv, xr, nv, nr, u, dxv, dxr, dnv, dnr)
    # Differential of g = P M^{-1} sᵀ (k2 - k0).
    n = st["n"]
    P = np.eye(3) - np.outer(n, n)
    dP = -np.outer(dn, n) - np.outer(n, dn)
    s = (xr - xv) @ P
    ds = (dxr - dxv) @ P + (xr - xv) @ dP
    M = s.T @ s + np.outer(n, n)
    dM = ds.T @ s + s.T @ ds + np.outer(dn, n) + np.outer(n, dn)
    kn = np.array([q["k_loose"] for q in states])
    rhs = s.T @ (kn - st["k_loose"])
    g = np.linalg.solve(M, rhs)
    dkn = np.array(dks) - dk0
    drhs = ds.T @ (kn - st["k_loose"]) + s.T @ dkn
    dg = np.linalg.solve(M, drhs - dM @ g)
    dg = dP @ g + P @ dg
    e2 = np.cross(n, st["e1"])
    de2 = np.cross(dn, st["e1"]) + np.cross(n, de1)
    c, sβ = np.cos(beta), np.sin(beta)
    ehat = c * st["e1"] + sβ * e2
    dehat = c * de1 + sβ * de2
    gxe = np.cross(g, ehat)
    dgxe = np.cross(dg, ehat) + np.cross(g, dehat)
    return float(np.dot(dn, gxe) + np.dot(n, dgxe))


def fd_checks():
    print("writhe FD:")
    import cr_ops as ops

    X, F, phi = ops.torus(1.0, 0.35, 32, 16)
    mesh = ops.build_mesh(F, len(X))
    N = np.zeros_like(X)
    a, b, c = X[F[:, 0]], X[F[:, 1]], X[F[:, 2]]
    cr = np.cross(b - a, c - a)
    for k in range(3):
        np.add.at(N, F[:, k], cr)
    N /= np.linalg.norm(N, axis=1)[:, None]
    from quaternionic_common import closed_rings, rest_spokes

    rings = closed_rings(mesh, X, N)
    # A vertex whose loose curvature is not umbilic.
    v = min(rings, key=lambda i: abs(np.cos(phi[i])))
    idx = rings[v]
    u, _, _ = rest_spokes(X[v], X[idx], N[v])
    nbr = []
    for w in idx:
        iw = rings[w]
        uw, _, _ = rest_spokes(X[w], X[iw], N[w])
        nbr.append((X[w], X[iw], N[w], N[iw], uw, iw, w))

    def pack_of(nbr_):
        return [(a, b, c, d, e) for a, b, c, d, e, *_ in nbr_]

    beta, w, A = 0.4, 1.0, 0.05
    r0 = writhe_residual(X[v], X[idx], N[v], N[idx], u, pack_of(nbr), beta, w, A)[0]
    # β = 0 on this torus is small (a discrete surface of revolution).
    r_rev = writhe_residual(X[v], X[idx], N[v], N[idx], u, pack_of(nbr), 0.0, w, A)[0]
    print(f"   |r| at β=0: {abs(r_rev):.3e}   at β=0.4: {abs(r0):.3e}")
    assert abs(r_rev) < 0.05, r_rev
    assert abs(r0) > 10 * max(abs(r_rev), 1e-8), r0

    eps = 1e-7
    scale = np.sqrt(w * A)
    # Bump the center position and one neighbor normal.
    dxv = np.array([1.0, 0.0, 0.0])
    zxr = np.zeros_like(X[idx])
    znr = np.zeros_like(N[idx])
    dnbr = []
    for item in nbr:
        xw, xring, nw, nring, uu, iw, ww = item
        dxring = np.zeros_like(xring)
        where = np.flatnonzero(iw == v)
        hit = False
        if where.size:
            dxring[int(where[0])] = dxv
            hit = True
        dnbr.append((np.zeros(3), dxring, np.zeros(3), np.zeros_like(nring)) if hit else None)
    got = scale * writhe_dir(X[v], X[idx], N[v], N[idx], u, pack_of(nbr), beta, dxv, zxr, np.zeros(3), znr, dnbr)
    Xp = X.copy()
    Xp[v] = X[v] + eps * dxv
    nbr_p = []
    for item in nbr:
        xw, xring, nw, nring, uu, iw, wj = item
        # rings contain positions by value, so rebuild from Xp
        nbr_p.append((Xp[wj], Xp[iw], N[wj], N[iw], uu))
    r1 = writhe_residual(Xp[v], Xp[idx], N[v], N[idx], u, nbr_p, beta, w, A)[0]
    err = abs(got - (r1 - r0) / eps) / max(1.0, abs((r1 - r0) / eps))
    print(f"   d/dx rel err {err:.3e}")
    assert err < 5e-4, err

    # Spin of the center frame leaves N fixed, so the column is zero.
    # A tangent normal move of a neighbor.
    j = 0
    dnj = np.array([0.0, 1.0, 0.0])
    _, _, _, _, _, _, wj = nbr[j]
    dnbr = []
    for item in nbr:
        xw, xring, nw, nring, uu, iw, ww = item
        dxw = np.zeros(3)
        dxring = np.zeros_like(xring)
        dnw = np.zeros(3)
        dnring = np.zeros_like(nring)
        hit = False
        if ww == wj:
            dnw = dnj
            hit = True
        where = np.flatnonzero(iw == wj)
        if where.size:
            dnring[int(where[0])] = dnj
            hit = True
        dnbr.append((dxw, dxring, dnw, dnring) if hit else None)
    dnr = np.zeros_like(N[idx])
    where = np.flatnonzero(idx == wj)
    if where.size:
        dnr[int(where[0])] = dnj
    got = scale * writhe_dir(
        X[v], X[idx], N[v], N[idx], u, pack_of(nbr), beta, np.zeros(3), zxr, np.zeros(3), dnr, dnbr
    )
    Np = N.copy()
    Np[wj] = N[wj] + eps * dnj
    nbr_p = []
    for item in nbr:
        xw, xring, nw, nring, uu, iw, ww = item
        nbr_p.append((X[ww], X[iw], Np[ww], Np[iw], uu))
    r1 = writhe_residual(X[v], X[idx], Np[v], Np[idx], u, nbr_p, beta, w, A)[0]
    ref = (r1 - r0) / eps
    err = abs(got - ref) / max(1.0, abs(ref))
    print(f"   d/dN rel err {err:.3e}")
    assert err < 5e-4, (err, got, ref)
    print("   FD checks passed.")


def main():
    fd_checks()


if __name__ == "__main__":
    main()
