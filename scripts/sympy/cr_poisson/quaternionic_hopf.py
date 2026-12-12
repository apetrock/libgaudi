"""Quaternionic Hopf-torus energy on E3 edge Darboux omega (MATH.md 19.24).

Pinkall / Clifford spirit: pin (kappa_n, tau_g) to a Hopf structure with
explicit mean curvature H0 and anisotropy |z| = zabs, phase 2(alpha - psi):

    r0 = l ((kappa_n - H0) - zabs sin 2(alpha-psi))
    r1 = l (tau_g - zabs cos 2(alpha-psi))
    E = (1/2) sum |r|^2 / l

Not the baked loxodrome N2 switch — targets are knobs. Clifford torus uses
H0, zabs from the analytic (R±r) principals.

Run: `python quaternionic_hopf.py`
"""

from __future__ import annotations

import numpy as np

from quaternionic_common import (
    Yj_from_omega_world,
    domega_world_dxi,
    fd_check_energy,
    fd_check_residual_J,
    omega_from_YiYj,
    qnormalize,
)


def _f(x):
    return float(np.asarray(x).reshape(-1)[0])


def darboux_readings(omega, t, b, l):
    inv = 1.0 / max(_f(l), 1e-300)
    omega = np.asarray(omega, dtype=float).reshape(3)
    t = np.asarray(t, dtype=float).reshape(3)
    b = np.asarray(b, dtype=float).reshape(3)
    tau_g = float(omega @ t) * inv
    kappa_n = float(-(omega @ b)) * inv
    return kappa_n, tau_g


def hopf_omega_bar(l, H0, zabs, alpha, psi, t, b):
    """Target omega^tan = tau_g l t - kappa_n l b for Hopf readings."""
    phase = 2.0 * (_f(alpha) - _f(psi))
    kn = _f(H0) + _f(zabs) * np.sin(phase)
    tg = _f(zabs) * np.cos(phase)
    t = np.asarray(t, dtype=float).reshape(3)
    b = np.asarray(b, dtype=float).reshape(3)
    return _f(l) * (tg * t - kn * b)


def residual_geom(omega, t, b, l, H0, zabs, alpha, psi):
    kn, tg = darboux_readings(omega, t, b, l)
    phase = 2.0 * (_f(alpha) - _f(psi))
    lf, H, z = _f(l), _f(H0), _f(zabs)
    out = np.zeros(3)
    out[0] = lf * ((kn - H) - z * np.sin(phase))
    out[1] = lf * (tg - z * np.cos(phase))
    return out


def edge_energy(Yi, Yj, l, t, b, H0, zabs, alpha, psi):
    w = omega_from_YiYj(Yi, Yj)
    r = residual_geom(w, t, b, l, H0, zabs, alpha, psi)
    return 0.5 * np.dot(r, r) / l, r, w


def analytic_grad_xi(Yi, Yj, l, t, b, H0, zabs, alpha, psi):
    w = omega_from_YiYj(Yi, Yj)
    r = residual_geom(w, t, b, l, H0, zabs, alpha, psi)
    # dr/domega rows: (-b^T, t^T); dE = (r/l)·dr => grad = (dω/dξ)^T (Jr.T (r/l))
    Jr = np.zeros((3, 3))
    Jr[0, :] = -b
    Jr[1, :] = t
    return domega_world_dxi(Yi, Yj).T @ (Jr.T @ (r / l))


def analytic_J_xi(Yi, Yj, l, t, b, H0, zabs, alpha, psi):
    w = omega_from_YiYj(Yi, Yj)
    Jr = np.zeros((3, 3))
    Jr[0, :] = -b
    Jr[1, :] = t
    return Jr @ domega_world_dxi(Yi, Yj), residual_geom(w, t, b, l, H0, zabs, alpha, psi)


def clifford_Hz(R=0.75, r=0.25):
    """H,|z| at the outer equator of a torus of revolution (u=0)."""
    k_tube = 1.0 / r
    k_ring = 1.0 / (R + r)
    H = 0.5 * (k_tube + k_ring)
    zabs = 0.5 * abs(k_tube - k_ring)
    return H, zabs


def continuum():
    print("1. continuum Hopf structure target:")
    print("   kappa_n -> H0 + zabs sin 2(alpha-psi)")
    print("   tau_g   -> zabs cos 2(alpha-psi)")
    print("   r = l (delta_kn, delta_tg, 0);  E = (1/2) sum |r|^2 / l")
    H, z = clifford_Hz()
    print(f"   Clifford-style outer-equator (R=0.75,r=0.25): H0={H:.4f} zabs={z:.4f}")


def fd_checks():
    print("2. FD checks:")
    t = np.array([1.0, 0.0, 0.0])
    n = np.array([0.0, 0.0, 1.0])
    b = np.cross(n, t)
    l, alpha, psi = 0.35, 0.4, 0.25 * np.pi
    H0, zabs = 0.5, 1.2
    Yi = qnormalize(np.array([0.9, 0.2, -0.1, 0.3]))
    Yj = qnormalize(np.array([0.8, -0.25, 0.15, 0.4]))

    E, r, w = edge_energy(Yi, Yj, l, t, b, H0, zabs, alpha, psi)
    print(f"   E={E:.6e}  |r|={np.linalg.norm(r):.6e}")

    w_bar = hopf_omega_bar(l, H0, zabs, alpha, psi, t, b)
    Yj_ex = Yj_from_omega_world(Yi, w_bar)
    E0, r0, _ = edge_energy(Yi, Yj_ex, l, t, b, H0, zabs, alpha, psi)
    print(f"   exact target edge: E={E0:.3e}  |r|={np.linalg.norm(r0):.3e}")
    assert np.linalg.norm(r0) < 1e-12, r0

    def Efn(Yi_, Yj_):
        return edge_energy(Yi_, Yj_, l, t, b, H0, zabs, alpha, psi)[0]

    def Gfn(Yi_, Yj_):
        return analytic_grad_xi(Yi_, Yj_, l, t, b, H0, zabs, alpha, psi)

    err_g = fd_check_energy(Efn, Gfn, Yi, Yj)
    print(f"   grad_xi E rel err {err_g:.3e}")

    def Rfn(Yi_, Yj_):
        return residual_geom(omega_from_YiYj(Yi_, Yj_), t, b, l, H0, zabs, alpha, psi)

    def Jfn(Yi_, Yj_):
        return analytic_J_xi(Yi_, Yj_, l, t, b, H0, zabs, alpha, psi)[0]

    err_J = fd_check_residual_J(Rfn, Jfn, Yi, Yj)
    print(f"   J residual rel err {err_J:.3e}")
    print("   FD checks passed.")


def main():
    continuum()
    print()
    fd_checks()


if __name__ == "__main__":
    main()
