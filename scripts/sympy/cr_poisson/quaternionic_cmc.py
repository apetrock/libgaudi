"""Quaternionic CMC / surface-tension on E3 edge Darboux omega (MATH.md 19.24).

    H = κ_n = −(ω · b) / L
    E_γ = (1/2) Σ L (H − H★)²

H★ modes: constant (H0) or mean (mesh-mean κ_n, CMC fairing).

Residual: r_geom = (H − H★, 0, 0), scale √(w L).

Run: `python quaternionic_cmc.py`
"""

from __future__ import annotations

import numpy as np

from quaternionic_common import (
    domega_world_dxi,
    fd_check_energy,
    fd_check_residual_J,
    omega_from_YiYj,
    qnormalize,
)
from quaternionic_hopf import darboux_readings

MODES = ("constant", "mean")


def residual_geom(omega, t, b, l, H_star):
    kn, _ = darboux_readings(omega, t, b, l)
    out = np.zeros(3)
    out[0] = kn - float(H_star)
    return out


def edge_energy(Yi, Yj, l, t, b, H_star):
    w = omega_from_YiYj(Yi, Yj)
    kn, _ = darboux_readings(w, t, b, l)
    d = kn - float(H_star)
    return 0.5 * l * d * d, w, kn


def residual_scaled(Yi, Yj, l, t, b, H_star):
    w = omega_from_YiYj(Yi, Yj)
    return np.sqrt(max(l, 1e-300)) * residual_geom(w, t, b, l, H_star)


def analytic_grad_xi(Yi, Yj, l, t, b, H_star):
    w = omega_from_YiYj(Yi, Yj)
    kn, _ = darboux_readings(w, t, b, l)
    d = kn - float(H_star)
    g_omega = -d * np.asarray(b, dtype=float).reshape(3)
    return domega_world_dxi(Yi, Yj).T @ g_omega


def analytic_J_xi(Yi, Yj, l, t, b, H_star):
    inv = 1.0 / max(float(l), 1e-300)
    scale = np.sqrt(max(l, 1e-300))
    Jr = np.zeros((3, 3))
    Jr[0, :] = -np.asarray(b, dtype=float).reshape(3) * inv
    return scale * Jr @ domega_world_dxi(Yi, Yj), residual_scaled(Yi, Yj, l, t, b, H_star)


def continuum():
    print("1. continuum CMC / surface tension:")
    print("   H = κ_n;  E = (1/2) Σ L (H − H★)²")
    print("   modes: constant (H0) | mean (mesh-mean κ_n)")


def fd_checks():
    print("2. FD checks:")
    t = np.array([1.0, 0.0, 0.0])
    b = np.array([0.0, 1.0, 0.0])
    l = 0.35
    Yi = qnormalize(np.array([0.9, 0.2, -0.1, 0.3]))
    Yj = qnormalize(np.array([0.8, -0.25, 0.15, 0.4]))

    for H_star in (0.0, 1.5, -0.7):
        print(f"   --- H★={H_star} ---")

        def Efn(Yi_, Yj_, H_star=H_star):
            return edge_energy(Yi_, Yj_, l, t, b, H_star)[0]

        def Gfn(Yi_, Yj_, H_star=H_star):
            return analytic_grad_xi(Yi_, Yj_, l, t, b, H_star)

        err_g = fd_check_energy(Efn, Gfn, Yi, Yj)
        print(f"   grad_xi E rel err {err_g:.3e}")

        def Rfn(Yi_, Yj_, H_star=H_star):
            return residual_scaled(Yi_, Yj_, l, t, b, H_star)

        def Jfn(Yi_, Yj_, H_star=H_star):
            return analytic_J_xi(Yi_, Yj_, l, t, b, H_star)[0]

        err_J = fd_check_residual_J(Rfn, Jfn, Yi, Yj)
        print(f"   J residual rel err {err_J:.3e}")

        E, w, kn = edge_energy(Yi, Yj, l, t, b, H_star)
        r = residual_scaled(Yi, Yj, l, t, b, H_star)
        half = 0.5 * np.dot(r, r)
        print(f"   E={E:.6e}  1/2|r|^2={half:.6e}  kn={kn:.4f}")
        assert abs(E - half) / max(1.0, abs(E)) < 1e-10

    print("   FD checks passed.")


def main():
    continuum()
    print()
    fd_checks()


if __name__ == "__main__":
    main()
