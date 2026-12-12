"""Quaternionic Dupin energy on E3 frames (MATH.md 19.24, catalog item 8).

Continuum (Bobenko–Huhnen-Venedey / principal contact nets):
  E_D = (1/2) ∫ ((D_{e1} κ1)² + (D_{e2} κ2)²) dA
E_D = 0 recovers discrete Dupin (curvature lines → circles) as a critical set.

Discrete (matches e3_native / gradtl √A·ℓ chart):
  per directed spoke v→w with frozen frame-start principals e1,e2,
    r = √(A_v) ℓ_hl ( g1 (κ1_w − κ1_v), g2 (κ2_w − κ2_v) )
    g_i = û · e_i,  û = (x_w − x_v)/|·|
  κ_i from fit_vertex_tensor + along. Scale √w outside.
  ½|r|² ≡ spoke contribution to E_D (sa * hk chart; C++ multiplies ℓ_hl).

CoV: κ(Y) through the ring fit — analytic J is FD on Y (as CMC C++).
This module checks residual↔energy identity and numeric dE consistency on a
synthetic spoke; mesh ADMM is e3_dupin_admm.py.

Run: `python quaternionic_dupin.py`
"""

from __future__ import annotations

import numpy as np


def residual_geom(k1v, k1w, k2v, k2w, g1, g2):
    out = np.zeros(3)
    out[0] = g1 * (k1w - k1v)
    out[1] = g2 * (k2w - k2v)
    return out


def spoke_energy(k1v, k1w, k2v, k2w, g1, g2, area):
    r = np.sqrt(max(float(area), 1e-300)) * residual_geom(k1v, k1w, k2v, k2w, g1, g2)
    return 0.5 * float(np.dot(r, r)), r


def continuum():
    print("1. continuum Dupin:")
    print("   E_D = (1/2) ∫ ((D_e1 κ1)² + (D_e2 κ2)²) dA")
    print("   E_D=0 ⇔ curvature lines are circles (Dupin cyclide critical set)")
    print("   cite: Bobenko–Huhnen-Venedey cyclidic / principal contact nets")


def fd_checks():
    print("2. residual ↔ energy + FD on synthetic κ:")
    rng = np.random.default_rng(0)
    area = 0.42
    g1, g2 = 0.7, -0.3
    k1v, k1w = 1.2, 1.5
    k2v, k2w = -0.4, -0.1
    E, r = spoke_energy(k1v, k1w, k2v, k2w, g1, g2, area)
    half = 0.5 * float(np.dot(r, r))
    print(f"   E={E:.6e}  1/2|r|^2={half:.6e}")
    assert abs(E - half) / max(1.0, abs(E)) < 1e-12

    # Treat (k1v,k1w,k2v,k2w) as DOF; analytic grad of E vs FD.
    def E_of(ks):
        return spoke_energy(ks[0], ks[1], ks[2], ks[3], g1, g2, area)[0]

    ks0 = np.array([k1v, k1w, k2v, k2w], dtype=float)
    # dE/dκ = r · dr/dκ; r = √A (g1(k1w-k1v), g2(k2w-k2v), 0)
    sA = np.sqrt(area)
    r0 = sA * residual_geom(*ks0, g1, g2)
    g_analytic = np.array(
        [
            -sA * g1 * r0[0],
            +sA * g1 * r0[0],
            -sA * g2 * r0[1],
            +sA * g2 * r0[1],
        ]
    )
    h = 1e-6
    g_fd = np.zeros(4)
    for i in range(4):
        kp, km = ks0.copy(), ks0.copy()
        kp[i] += h
        km[i] -= h
        g_fd[i] = (E_of(kp) - E_of(km)) / (2 * h)
    err = np.linalg.norm(g_analytic - g_fd) / max(1.0, np.linalg.norm(g_fd))
    print(f"   grad_κ E rel err {err:.3e}")
    assert err < 1e-5

    # Zero energy when κ constant along e_i (Dupin critical).
    E0, _ = spoke_energy(1.0, 1.0, -0.5, -0.5, g1, g2, area)
    print(f"   Dupin-flat spoke E={E0:.3e} (expect 0)")
    assert E0 < 1e-30
    print("   FD checks passed.")


def main():
    continuum()
    print()
    fd_checks()


if __name__ == "__main__":
    main()
