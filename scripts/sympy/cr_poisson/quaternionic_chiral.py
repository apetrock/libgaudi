"""Armon energy on the one-ring shape operator (MATH.md 19.24).

The residual lives in shape space (H, z). Positions and quaternions enter
only through the ring operator: N = Y e3 Y-bar. The reference (H0, z0) is
held fixed. A flat reference (z0 = 0) takes the saddle about `axis`; a curved
one adds i k0 times the rest principal direction.

  z-bar = z0 + i h k0 z0/|z0|     (|z0| > 0)
  z-bar = i k0 exp(2 i axis)      (flat)

Run: `python3 quaternionic_chiral.py`
"""

from __future__ import annotations

import numpy as np

from quaternionic_common import (
    dN_dxi_left,
    frame_axes,
    perturb_q_left,
    qexp,
    qmul,
    qnormalize,
    rest_spokes,
    ring_dir,
    ring_shape,
)


def weights_from_teff(w_bend, teff, hl):
    """w_S so t_eff = hl √(w_B / w_S)."""
    teff = max(float(teff), 1e-12)
    hl = max(float(hl), 1e-12)
    w_B = float(w_bend)
    w_S = w_B * (hl / teff) ** 2
    return w_B, w_S


def z_target(z0, k0, handedness=1.0, axis=0.0):
    """Reference traceless curvature plus the Armon saddle. `z0` is complex."""
    z0 = complex(z0)
    if abs(z0) > 1e-8:
        ehat = z0 / abs(z0) * np.exp(2j * axis)
        return z0 + 1j * handedness * k0 * ehat
    return 1j * k0 * np.exp(2j * axis)


def ring_residual(xv, xr, nv, nr, u, H0, z0, A0, k0, w_B, w_S, handedness=1.0, axis=0.0):
    """r = (r_B, r_S), E = 1/2 |r|^2. Reference data is held fixed."""
    H, zr, zi, c00, c11, c01 = ring_shape(xv, xr, nv, nr, u)
    zt = z_target(z0, k0, handedness, axis)
    sB = np.sqrt(max(w_B * A0, 0.0) * 2.0)
    sS = np.sqrt(max(w_S * A0, 0.0))
    rB = sB * np.array([H - H0, zr - zt.real, zi - zt.imag])
    rS = sS * np.array([c00 - 1.0, c11 - 1.0, np.sqrt(2.0) * c01])
    return np.concatenate([rB, rS])


def ring_jacobian(xv, xr, Yv, Yr, u, H0, z0, A0, k0, w_B, w_S, handedness=1.0, axis=0.0):
    """∂r/∂xv, ∂r/∂xr[j], ∂r/∂ξ_v, ∂r/∂ξ_j. ξ is Y ← Y exp(−ξ). Spin columns are 0."""
    nv = frame_axes(Yv)[2]
    nr = np.array([frame_axes(Y)[2] for Y in Yr])
    zt = z_target(z0, k0, handedness, axis)
    sB = np.sqrt(max(w_B * A0, 0.0) * 2.0)
    sS = np.sqrt(max(w_S * A0, 0.0))
    m = len(xr)
    z3 = np.zeros(3)
    zxr = np.zeros_like(xr)
    znr = np.zeros_like(nr)

    def column(dxv, dxr, dnv, dnr):
        dH, dzr, dzi, dc00, dc11, dc01 = ring_dir(xv, xr, nv, nr, u, dxv, dxr, dnv, dnr)
        rB = sB * np.array([dH, dzr, dzi])
        rS = sS * np.array([dc00, dc11, np.sqrt(2.0) * dc01])
        return np.concatenate([rB, rS])

    Jv = np.column_stack([column(np.eye(3)[a], zxr, z3, znr) for a in range(3)])
    Jr = [np.column_stack([column(z3, _one(xr, j, a), z3, znr) for a in range(3)]) for j in range(m)]
    dNv = dN_dxi_left(Yv)
    Jyv = np.column_stack([column(z3, zxr, dNv[a], znr) for a in range(3)])
    Jy = []
    for j in range(m):
        dN = dN_dxi_left(Yr[j])
        Jy.append(np.column_stack([column(z3, zxr, z3, _one(nr, j, 0) * 0 + _put(nr, j, dN[a])) for a in range(3)]))
    return Jv, Jr, Jyv, Jy, zt


def _one(arr, j, a):
    d = np.zeros_like(arr)
    d[j, a] = 1.0
    return d


def _put(arr, j, vec):
    d = np.zeros_like(arr)
    d[j] = vec
    return d


def _sample_ring(seed=2, k0=1.4):
    rng = np.random.default_rng(seed)
    m = 6
    n = np.array([0.0, 0.0, 1.0])
    t1 = np.array([1.0, 0.0, 0.0])
    t2 = np.array([0.0, 1.0, 0.0])
    ang = np.linspace(0, 2 * np.pi, m, endpoint=False)
    rad = 0.28
    xv = np.zeros(3)
    xr = (rad * np.cos(ang))[:, None] * t1 + (rad * np.sin(ang))[:, None] * t2
    xr = xr + (0.04 * rad) * np.cos(2 * ang)[:, None] * n
    Yv = qnormalize(np.array([1.0, 0.0, 0.0, 0.0]))
    Yr = [qnormalize(qmul(Yv, qexp(0.02 * rng.normal(size=3)))) for _ in range(m)]
    nv = frame_axes(Yv)[2]
    nr = np.array([frame_axes(Y)[2] for Y in Yr])
    u, _, _ = rest_spokes(xv, xr, n)
    H0, zr0, zi0, *_ = ring_shape(xv, xr, nv, nr, u)
    A0 = 0.5 * m * rad * rad * np.sin(2 * np.pi / m)
    # Signed fan area, so the weight matches the operator's A.
    A0 = 0.0
    for j in range(m):
        A0 += 0.5 * float(np.dot(n, np.cross(xr[j] - xv, xr[(j + 1) % m] - xv)))
    A0 = abs(A0)
    return dict(xv=xv, xr=xr, Yv=Yv, Yr=Yr, u=u, H0=H0, z0=zr0 + 1j * zi0, A0=A0, k0=k0, n=n)


def fd_checks():
    print("2. FD checks (ring Armon, ∂/∂x and ∂/∂Y):")
    s = _sample_ring()
    wB, wS = 1.3, 4.0
    args = (s["u"], s["H0"], s["z0"], s["A0"], s["k0"], wB, wS)

    def rval(xv, xr, Yv, Yr):
        nv = frame_axes(Yv)[2]
        nr = np.array([frame_axes(Y)[2] for Y in Yr])
        return ring_residual(xv, xr, nv, nr, *args)

    r0 = rval(s["xv"], s["xr"], s["Yv"], s["Yr"])
    Jv, Jr, Jyv, Jy, zt = ring_jacobian(s["xv"], s["xr"], s["Yv"], s["Yr"], *args)
    eps = 1e-7

    def check(name, J, bumped):
        Jfd = np.zeros_like(J)
        for a in range(3):
            Jfd[:, a] = (bumped(a) - r0) / eps
        err = np.linalg.norm(J - Jfd) / max(1.0, np.linalg.norm(Jfd))
        print(f"   J_{name} rel err {err:.3e}")
        assert err < 5e-5, (name, err)

    check("xv", Jv, lambda a: rval(s["xv"] + eps * np.eye(3)[a], s["xr"], s["Yv"], s["Yr"]))
    check("xr0", Jr[0], lambda a: rval(s["xv"], s["xr"] + eps * _one(s["xr"], 0, a), s["Yv"], s["Yr"]))
    check(
        "Yv",
        Jyv,
        lambda a: rval(s["xv"], s["xr"], perturb_q_left(s["Yv"], s["Yv"], eps * np.eye(3)[a])[0], s["Yr"]),
    )
    Yr1 = list(s["Yr"])

    def bump_y0(a):
        Y = list(s["Yr"])
        Y[0] = perturb_q_left(Y[0], Y[0], eps * np.eye(3)[a])[0]
        return rval(s["xv"], s["xr"], s["Yv"], Y)

    check("Y0", Jy[0], bump_y0)
    assert np.linalg.norm(Jyv[:, 2]) < 1e-12, np.linalg.norm(Jyv[:, 2])
    assert np.linalg.norm(Jy[0][:, 2]) < 1e-12
    print("   spin column = 0")

    # k0 = 0 at the baked state is the zero residual.
    r_idle = ring_residual(
        s["xv"], s["xr"], frame_axes(s["Yv"])[2],
        np.array([frame_axes(Y)[2] for Y in s["Yr"]]),
        s["u"], s["H0"], s["z0"], s["A0"], 0.0, wB, wS,
    )
    assert np.linalg.norm(r_idle) < 1e-8, np.linalg.norm(r_idle)
    print("   idle at rest: |r|=0")

    # Scale mode of the energy: dE/dλ = 0 at λ = 1 (saddle ⟂ b0).
    def energy(lam):
        xv = lam * s["xv"]
        xr = lam * s["xr"]
        return 0.5 * np.dot(rval(xv, xr, s["Yv"], s["Yr"]), rval(xv, xr, s["Yv"], s["Yr"]))

    dE = (energy(1.0 + eps) - energy(1.0 - eps)) / (2 * eps)
    print(f"   scale mode dE/dλ = {dE:.3e}")
    assert abs(dE) < 1e-4 * max(1.0, energy(1.0)), dE

    hl, teff = 0.15, 0.0375
    wB2, wS2 = weights_from_teff(1.0, teff, hl)
    assert abs(hl * np.sqrt(wB2 / wS2) - teff) < 1e-12
    print("   FD checks passed.")
    return zt


def continuum():
    print("1. continuum Armon on the one-ring shape operator:")
    print("   E = E_S(FᵀF − I) + E_B(b − b̄),  b = Fᵀ S F")
    print("   H̄ = H0,  z̄ = z0 + i h k0 z0/|z0|")
    print("   cite: armon2011-chiral-seed-pods.pdf")


def main():
    continuum()
    print()
    fd_checks()


if __name__ == "__main__":
    main()
