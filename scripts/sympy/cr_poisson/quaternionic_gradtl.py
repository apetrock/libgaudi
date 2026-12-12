"""Quaternionic traceless Dirichlet (gradtl) on E3 frames (MATH.md 19.24).

Continuum: E_z = (1/2) ∫ |∇z|² dA on the spin-2 field
  z = ½(s11 − s22) + i s12,  S = fit_vertex_tensor(Y, x).

Discrete (e3_native / old frame_rows chart):
  per mesh edge i–j with φ = relative_turn(F_i, F_j),
    r = √w · √(½(A_i+A_j)) · ℓ_hl · (z_i − e^{2iφ} z_j)   as (Re, Im)

GN Jacobian (analytic, no runtime residual FD): freeze φ and per-spoke
geometry (t, b, L, nb); keep live T,B,N so
  a,c → (r1,r2) → M,   κ,τ from dn = Nj−Nv,
  S = M^{-1} rhs,   dS = M^{-1}(drhs − dM S).
Chain through analytic d(T,B,N)/dY. Python FD verifies that chart only.

Run: `python quaternionic_gradtl.py`
"""

from __future__ import annotations

import numpy as np

from quaternionic_common import qnormalize


def z_of(s):
    s = np.asarray(s, dtype=float)
    return 0.5 * (s[0] - s[2]) + 1j * s[1]


def z_real(s):
    z = z_of(s)
    return np.array([z.real, z.imag])


def frame_of(Y):
    q = qnormalize(Y)
    w, x, y, z = q
    T = np.array([1 - 2 * (y * y + z * z), 2 * (x * y + w * z), 2 * (x * z - w * y)])
    B = np.array([2 * (x * y - w * z), 1 - 2 * (x * x + z * z), 2 * (y * z + w * x)])
    N = np.array([2 * (x * z + w * y), 2 * (y * z - w * x), 1 - 2 * (x * x + y * y)])
    return T, B, N


def dframe_dY(Y):
    """Analytic 3×4 Jacobians of unit-quat (T,B,N) vs raw Y."""
    n = float(np.linalg.norm(Y))
    assert n > 0
    q = Y / n
    P = (np.eye(4) - np.outer(q, q)) / n  # ∂q/∂Y
    w, x, y, z = q

    def mul(dF_dq):
        return dF_dq @ P

    # T = (1−2(y²+z²), 2(xy+wz), 2(xz−wy))
    dTdq = np.zeros((3, 4))
    dTdq[:, 0] = np.array([0.0, 2 * z, -2 * y])
    dTdq[:, 1] = np.array([0.0, 2 * y, 2 * z])
    dTdq[:, 2] = np.array([-4 * y, 2 * x, -2 * w])
    dTdq[:, 3] = np.array([-4 * z, 2 * w, 2 * x])

    # B = (2(xy−wz), 1−2(x²+z²), 2(yz+wx))
    dBdq = np.zeros((3, 4))
    dBdq[:, 0] = np.array([-2 * z, 0.0, 2 * x])
    dBdq[:, 1] = np.array([2 * y, -4 * x, 2 * w])
    dBdq[:, 2] = np.array([2 * x, 0.0, 2 * z])
    dBdq[:, 3] = np.array([-2 * w, -4 * z, 2 * y])

    # N = (2(xz+wy), 2(yz−wx), 1−2(x²+y²))
    dNdq = np.zeros((3, 4))
    dNdq[:, 0] = np.array([2 * y, -2 * x, 0.0])
    dNdq[:, 1] = np.array([2 * z, -2 * w, -4 * x])
    dNdq[:, 2] = np.array([2 * w, 2 * z, -4 * y])
    dNdq[:, 3] = np.array([2 * x, 2 * y, 0.0])

    return mul(dTdq), mul(dBdq), mul(dNdq)


def relative_turn(Ti, Bi, Ni, Tj, Nj):
    c = np.cross(Nj, Ni)
    d = float(np.dot(Nj, Ni))
    t = Tj * d + np.cross(c, Tj) + c * np.dot(c, Tj) / max(1.0 + d, 1e-12)
    return float(np.arctan2(np.dot(t, Bi), np.dot(t, Ti)))


def spoke_geom(xv, xj, Nv, Nj):
    dx = xj - xv
    nb = Nv + Nj
    nn = np.linalg.norm(nb)
    if nn < 1e-15:
        return None
    nb = nb / nn
    dxt = dx - nb * np.dot(dx, nb)
    L = np.linalg.norm(dxt)
    if L < 1e-15:
        return None
    t = dxt / L
    b = np.cross(nb, t)
    return dict(t=t, b=b, L=L, nb=nb)


def r1r2(a, c):
    return (
        np.array([a * a, 2 * a * c, c * c]),
        np.array([-a * c, a * a - c * c, a * c]),
    )


def fit_frozen(Tv, Bv, Nv, spokes):
    """Fit S with frozen spoke geom list: each {'t','b','L','Nj'}."""
    M = 1e-12 * np.eye(3)
    rhs = np.zeros(3)
    for g in spokes:
        t, b, L, Nj = g["t"], g["b"], g["L"], g["Nj"]
        dn = Nj - Nv
        k = -np.dot(dn, t) / L
        tau = -np.dot(dn, b) / L
        a = float(np.dot(t, Tv))
        c = float(np.dot(t, Bv))
        r = np.hypot(a, c)
        if r < 1e-15:
            continue
        a, c = a / r, c / r
        r1, r2 = r1r2(a, c)
        M = M + np.outer(r1, r1) + np.outer(r2, r2)
        rhs = rhs + r1 * k + r2 * tau
    S = np.linalg.solve(M, rhs)
    return S, M


def residual_scaled(zi, zj, phi, area_ij, hl, w=1.0):
    s = np.sqrt(max(float(w), 0.0)) * np.sqrt(max(float(area_ij), 0.0)) * float(hl)
    d = zi - zj * np.exp(2j * phi)
    return s * np.array([d.real, d.imag])


def _normalize_ac(a, c):
    r = np.hypot(a, c)
    if r < 1e-15:
        return 0.0, 0.0, 0.0, 0.0, False
    return a / r, c / r, a, c, True  # unit a,c and raw before (unused)


def dz_dY_vertex(Y, Tv, Bv, Nv, S, M, spokes, dT, dB, dN, which="self"):
    """2×4 Jacobian ∂z/∂Y for this vertex's tensor.

    which='self': Y is the fit vertex (T,B,N all move).
    which='nbr': Y is a spoke foot; only that spoke's Nj moves (pass one spoke).
    """
    Minv = np.linalg.inv(M)
    # accumulate dS/dY as 3×4
    dS = np.zeros((3, 4))
    for g in spokes:
        t, b, L, Nj = g["t"], g["b"], g["L"], g["Nj"]
        dn = Nj - Nv
        k = -float(np.dot(dn, t) / L)
        tau = -float(np.dot(dn, b) / L)
        a_raw = float(np.dot(t, Tv))
        c_raw = float(np.dot(t, Bv))
        rr = np.hypot(a_raw, c_raw)
        if rr < 1e-15:
            continue
        a, c = a_raw / rr, c_raw / rr
        r1, r2 = r1r2(a, c)

        # ∂(a,c)_unit / ∂(a_raw,c_raw)
        # u = v/|v|; du = (I − uuᵀ)/|v| dv
        P2 = (np.eye(2) - np.outer([a, c], [a, c])) / rr

        if which == "self":
            # da_raw = t·dT, dc_raw = t·dB  (t frozen)
            dac_raw = np.vstack([t @ dT, t @ dB])  # 2×4
            dac = P2 @ dac_raw  # 2×4 unit a,c
            da, dc = dac[0], dac[1]
            # ∂r1/∂a = (2a, 2c, 0), ∂r1/∂c = (0, 2a, 2c)
            dr1 = np.outer(np.array([2 * a, 2 * c, 0.0]), da) + np.outer(
                np.array([0.0, 2 * a, 2 * c]), dc
            )
            # ∂r2/∂a = (−c, 2a, c), ∂r2/∂c = (−a, −2c, a)
            dr2 = np.outer(np.array([-c, 2 * a, c]), da) + np.outer(
                np.array([-a, -2 * c, a]), dc
            )
            # dM = dr1 r1ᵀ + r1 dr1ᵀ + dr2 r2ᵀ + r2 dr2ᵀ  (applied to S later)
            # dk: ∂κ/∂Nv = t/L → dk_dY = (t/L)·dN
            dk = (t / L) @ dN  # 1×4
            dtau = (b / L) @ dN
            # Nj frozen for self
        else:
            dr1 = np.zeros((3, 4))
            dr2 = np.zeros((3, 4))
            # only Nj moves: ∂κ/∂Nj = −t/L
            dk = -(t / L) @ dN
            dtau = -(b / L) @ dN

        # drhs = dr1 k + r1 dk + dr2 tau + r2 dtau
        drhs = dr1 * k + np.outer(r1, dk) + dr2 * tau + np.outer(r2, dtau)
        # dM S = dr1 (r1·S) + r1 (dr1ᵀ S) + …
        r1S = float(np.dot(r1, S))
        r2S = float(np.dot(r2, S))
        dMS = dr1 * r1S + np.outer(r1, (dr1.T @ S)) + dr2 * r2S + np.outer(r2, (dr2.T @ S))
        dS += Minv @ (drhs - dMS)

    # z = (½(s0−s2), s1)
    dz = np.zeros((2, 4))
    dz[0] = 0.5 * (dS[0] - dS[2])
    dz[1] = dS[1]
    return dz


def analytic_J_edge(Yi, Yj, geom_i, geom_j, Si, Mi, Sj, Mj, phi, area_ij, hl, w=1.0):
    """2×8 Jacobian of scaled residual wrt (Yi, Yj) under frozen spoke geom + φ."""
    Ti, Bi, Ni = frame_of(Yi)
    Tj, Bj, Nj = frame_of(Yj)
    dTi, dBi, dNi = dframe_dY(Yi)
    dTj, dBj, dNj = dframe_dY(Yj)
    scale = np.sqrt(max(w, 0.0)) * np.sqrt(max(area_ij, 0.0)) * hl
    rot = np.exp(2j * phi)
    R = np.array([[rot.real, -rot.imag], [rot.imag, rot.real]])

    # ∂zi/∂Yi (self) and ∂zi/∂Yj (nbr on edge spoke only)
    dzi_i = dz_dY_vertex(Yi, Ti, Bi, Ni, Si, Mi, geom_i, dTi, dBi, dNi, "self")
    # nbr contribution: only the edge spoke whose Nj is Yj's N
    edge_spoke_i = [g for g in geom_i if g.get("tag") == "edge"]
    dzi_j = (
        dz_dY_vertex(Yj, Ti, Bi, Ni, Si, Mi, edge_spoke_i, dTj, dBj, dNj, "nbr")
        if edge_spoke_i
        else np.zeros((2, 4))
    )

    dzj_j = dz_dY_vertex(Yj, Tj, Bj, Nj, Sj, Mj, geom_j, dTj, dBj, dNj, "self")
    edge_spoke_j = [g for g in geom_j if g.get("tag") == "edge"]
    dzj_i = (
        dz_dY_vertex(Yi, Tj, Bj, Nj, Sj, Mj, edge_spoke_j, dTi, dBi, dNi, "nbr")
        if edge_spoke_j
        else np.zeros((2, 4))
    )

    # r = scale * (zi − R zj) as real 2-vector; zi,zj as R²
    # ∂r/∂Yi = scale (dzi_i − R dzj_i)
    Jr_i = scale * (dzi_i - R @ dzj_i)
    Jr_j = scale * (dzi_j - R @ dzj_j)
    return np.concatenate([Jr_i, Jr_j], axis=1)


def continuum():
    print("1. continuum gradtl (traceless Dirichlet):")
    print("   E_z = (1/2) ∫ |∇z|² dA,  z = ½(s11−s22)+i s12")
    print("   discrete: r = √(w A_ij) ℓ_hl (z_i − e^{2iφ} z_j)")
    print("   CoV: freeze φ,(t,b,L,nb); analytic d(T,B,N)/dY → dM,drhs → dz")


def fd_checks():
    print("2. FD checks (frozen-chart analytic J vs FD of same chart):")
    Yi = qnormalize(np.array([0.9, 0.2, -0.1, 0.3]))
    Yj = qnormalize(np.array([0.8, -0.25, 0.15, 0.4]))
    Yf = qnormalize(np.array([0.7, 0.1, 0.2, -0.4]))
    Ti, Bi, Ni = frame_of(Yi)
    Tj, Bj, Nj = frame_of(Yj)
    _, _, Nf = frame_of(Yf)
    xi = np.zeros(3)
    xj = np.array([0.4, 0.1, -0.05])
    xf = np.array([-0.2, 0.35, 0.1])

    gi_edge = spoke_geom(xi, xj, Ni, Nj)
    gi_foot = spoke_geom(xi, xf, Ni, Nf)
    gj_edge = spoke_geom(xj, xi, Nj, Ni)
    gj_foot = spoke_geom(xj, xf, Nj, Nf)
    assert gi_edge and gi_foot and gj_edge and gj_foot

    def bake(Nv, Nj_, Nf_, edge, foot, tag_edge=True):
        e = dict(edge)
        e["Nj"] = Nj_
        if tag_edge:
            e["tag"] = "edge"
        f = dict(foot)
        f["Nj"] = Nf_
        f["tag"] = "foot"
        return [e, f]

    geom_i0 = bake(Ni, Nj, Nf, gi_edge, gi_foot)
    geom_j0 = bake(Nj, Ni, Nf, gj_edge, gj_foot)
    # freeze geom directions from base frames
    for g in geom_i0 + geom_j0:
        for k in ("t", "b", "L", "nb"):
            g[k] = np.array(g[k], copy=True) if k != "L" else g[k]

    Si, Mi = fit_frozen(Ti, Bi, Ni, geom_i0)
    Sj, Mj = fit_frozen(Tj, Bj, Nj, geom_j0)
    phi = relative_turn(Ti, Bi, Ni, Tj, Nj)
    area_ij, hl, w = 0.35, 0.4, 1.7
    r0 = residual_scaled(z_of(Si), z_of(Sj), phi, area_ij, hl, w)
    print(f"   E={0.5 * np.dot(r0, r0):.6e}  |r|={np.linalg.norm(r0):.6e}")

    J = analytic_J_edge(Yi, Yj, geom_i0, geom_j0, Si, Mi, Sj, Mj, phi, area_ij, hl, w)

    def r_chart(Yi_, Yj_):
        Ti_, Bi_, Ni_ = frame_of(Yi_)
        Tj_, Bj_, Nj_ = frame_of(Yj_)
        # same frozen (t,b,L); update Nj labels only
        gi = [dict(g) for g in geom_i0]
        gj = [dict(g) for g in geom_j0]
        gi[0]["Nj"] = Nj_
        gi[1]["Nj"] = Nf
        gj[0]["Nj"] = Ni_
        gj[1]["Nj"] = Nf
        Si_, _ = fit_frozen(Ti_, Bi_, Ni_, gi)
        Sj_, _ = fit_frozen(Tj_, Bj_, Nj_, gj)
        return residual_scaled(z_of(Si_), z_of(Sj_), phi, area_ij, hl, w)

    h = 1e-7
    J_fd = np.zeros((2, 8))
    for c in range(4):
        Yip, Yim = Yi.copy(), Yi.copy()
        Yip[c] += h
        Yim[c] -= h
        J_fd[:, c] = (r_chart(qnormalize(Yip), Yj) - r_chart(qnormalize(Yim), Yj)) / (2 * h)
        Yjp, Yjm = Yj.copy(), Yj.copy()
        Yjp[c] += h
        Yjm[c] -= h
        J_fd[:, 4 + c] = (r_chart(Yi, qnormalize(Yjp)) - r_chart(Yi, qnormalize(Yjm))) / (2 * h)

    err = np.linalg.norm(J - J_fd) / max(1.0, np.linalg.norm(J_fd))
    print(f"   analytic J vs chart FD rel err {err:.3e}")
    assert err < 1e-5, err

    r_flat = residual_scaled(z_of(Si), z_of(Si) * np.exp(-2j * phi), phi, area_ij, hl, w)
    print(f"   transported-constant |r|={np.linalg.norm(r_flat):.3e} (expect 0)")
    assert np.linalg.norm(r_flat) < 1e-12

    # Projection onto z_i = e^{2iφ} z_j. The chart freezes the spoke and the turn.
    from contact_projection import gauge_axis

    def project_pair(Yi0, Yj0):
        z0 = np.concatenate([Yi0, Yj0])
        z = z0.copy()
        beta = 4.0
        for _ in range(12):
            Ya, Yb = z[0:4], z[4:8]
            Ti_, Bi_, Ni_ = frame_of(Ya)
            Tj_, Bj_, Nj_ = frame_of(Yb)
            gi = [dict(g) for g in geom_i0]
            gj = [dict(g) for g in geom_j0]
            gi[0]["Nj"] = Nj_
            gj[0]["Nj"] = Ni_
            Si_, Mi_ = fit_frozen(Ti_, Bi_, Ni_, gi)
            Sj_, Mj_ = fit_frozen(Tj_, Bj_, Nj_, gj)
            r = residual_scaled(z_of(Si_), z_of(Sj_), phi, area_ij, hl, w)
            # Geometric rows: the weight scale is a row weight, not part of the constraint.
            scale = np.sqrt(max(w, 0.0)) * np.sqrt(max(area_ij, 0.0)) * hl
            J = analytic_J_edge(Ya, Yb, gi, gj, Si_, Mi_, Sj_, Mj_, phi, area_ij, hl, w) / max(scale, 1e-30)
            C = r / max(scale, 1e-30)
            for slot, Ycur, Ystart in ((0, Ya, z0[0:4]), (4, Yb, z0[4:8])):
                C = np.append(C, np.dot(Ycur, Ycur) - 1.0)
                gU = np.zeros(8)
                gU[slot : slot + 4] = 2.0 * Ycur
                J = np.vstack([J, gU])
                gax = gauge_axis(Ystart)
                C = np.append(C, np.dot(gax, Ycur - Ystart))
                gG = np.zeros(8)
                gG[slot : slot + 4] = gax
                J = np.vstack([J, gG])
            n, ncon = 8, J.shape[0]
            K = np.zeros((n + ncon, n + ncon))
            mass = beta * np.ones(n)
            K[:n, :n] = np.diag(mass)
            K[:n, n:] = J.T
            K[n:, :n] = J
            rhs = np.zeros(n + ncon)
            rhs[:n] = mass * (z0 - z)
            rhs[n:] = -C
            step = np.linalg.solve(K, rhs)[:n]
            if np.linalg.norm(step) > 1.0:
                step = step / np.linalg.norm(step)
            z = z + step
        return z

    z_land = project_pair(Yi, Yj)
    Ti_, Bi_, Ni_ = frame_of(z_land[0:4])
    Tj_, Bj_, Nj_ = frame_of(z_land[4:8])
    gi = [dict(g) for g in geom_i0]
    gj = [dict(g) for g in geom_j0]
    gi[0]["Nj"] = Nj_
    gj[0]["Nj"] = Ni_
    Si_, _ = fit_frozen(Ti_, Bi_, Ni_, gi)
    Sj_, _ = fit_frozen(Tj_, Bj_, Nj_, gj)
    r_land = residual_scaled(z_of(Si_), z_of(Sj_), phi, 1.0, 1.0, 1.0)
    print(f"   gradtl prox |z_i - R z_j|={np.linalg.norm(r_land):.3e}")
    assert np.linalg.norm(r_land) < 1e-6
    print("   FD / identity checks passed.")


def main():
    continuum()
    print()
    fd_checks()


if __name__ == "__main__":
    main()
