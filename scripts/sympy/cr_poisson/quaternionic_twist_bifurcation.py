"""Quaternionic pitchfork on an edge Darboux reading (MATH.md 19.24).

Geometry-aware Michell / Goriely spirit for E3:

    a = mu * c**2 * (1 - drive**2)     # c = local geometric threshold (frozen)
    V(s) = (a/2) s**2 + (lam/4) s**4   # lam > 0

`drive` dimensionless load: |drive|<1 subcritical, |drive|>1 supercritical.
`c` per edge from local |κ| (Michell γ·|κ|); not a second global scalar.

Channel `s` by kind:
  michell    — s = tau_g = (omega · t) / l
  perversion — s = tau_g (same local V; domain wall is mesh-level)
  von_karman — s = kappa_n = (omega · b) / l
  pearling   — s = kappa_n - H0   (H0 local mean H, frozen)

GN residual (padded R^3) so (1/2)|r|^2 ~ l (V - V_min):
  a >= 0: r0 = sqrt(a) s, r1 = sqrt(lam/2) s**2
  a <  0: r0 = sqrt(lam/2) (s**2 - |a|/lam)

Run: `python quaternionic_twist_bifurcation.py`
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

KINDS = ("michell", "perversion", "von_karman", "pearling")
MICHELL_GAMMA = float(np.sqrt(3.0))


def pitchfork_a(mu, c, drive):
    """a = μ c² (1 − drive²). Equivalent to μ(c² − (drive·c)²)."""
    c = float(c)
    d = float(drive)
    return float(mu) * c * c * (1.0 - d * d)


def V_s(s, a, lam):
    return 0.5 * a * s * s + 0.25 * lam * s**4


def V_min(a, lam):
    if a >= 0 or lam <= 0:
        return 0.0
    seq2 = -a / lam
    return V_s(np.sqrt(seq2), a, lam)


def channel(kind, omega, t, b, l, H0=0.0):
    """Return (s, u) with u = ds/domega."""
    inv = 1.0 / max(float(l), 1e-300)
    omega = np.asarray(omega, dtype=float).reshape(3)
    if kind in ("von_karman", "pearling"):
        u = np.asarray(b, dtype=float).reshape(3) * inv
        s = float(omega @ b) * inv
        if kind == "pearling":
            s -= float(H0)
        return s, u
    u = np.asarray(t, dtype=float).reshape(3) * inv
    return float(omega @ t) * inv, u


def residual_geom(omega, t, b, l, mu, c, drive, lam, kind="michell", H0=0.0):
    s, _ = channel(kind, omega, t, b, l, H0)
    a = pitchfork_a(mu, c, drive)
    out = np.zeros(3)
    if a >= 0:
        out[0] = np.sqrt(max(a, 0.0)) * s
        out[1] = np.sqrt(0.5 * lam) * s * s
    else:
        seq2 = -a / lam
        out[0] = np.sqrt(0.5 * lam) * (s * s - seq2)
    return out, s, a


def edge_energy(Yi, Yj, l, t, b, mu, c, drive, lam, kind="michell", H0=0.0):
    w = omega_from_YiYj(Yi, Yj)
    s, _ = channel(kind, w, t, b, l, H0)
    a = pitchfork_a(mu, c, drive)
    return l * (V_s(s, a, lam) - V_min(a, lam)), w, s, a


def residual_scaled(Yi, Yj, l, t, b, mu, c, drive, lam, kind="michell", H0=0.0):
    w = omega_from_YiYj(Yi, Yj)
    geom, _, _ = residual_geom(w, t, b, l, mu, c, drive, lam, kind, H0)
    return np.sqrt(max(l, 1e-300)) * geom


def analytic_grad_xi(Yi, Yj, l, t, b, mu, c, drive, lam, kind="michell", H0=0.0):
    w = omega_from_YiYj(Yi, Yj)
    s, u = channel(kind, w, t, b, l, H0)
    a = pitchfork_a(mu, c, drive)
    dV = a * s + lam * s**3
    return domega_world_dxi(Yi, Yj).T @ (dV * (l * u))


def analytic_J_xi(Yi, Yj, l, t, b, mu, c, drive, lam, kind="michell", H0=0.0):
    w = omega_from_YiYj(Yi, Yj)
    geom, s, a = residual_geom(w, t, b, l, mu, c, drive, lam, kind, H0)
    _, u = channel(kind, w, t, b, l, H0)
    scale = np.sqrt(max(l, 1e-300))
    dr_ds = np.zeros(3)
    if a >= 0:
        dr_ds[0] = np.sqrt(max(a, 0.0))
        dr_ds[1] = np.sqrt(0.5 * lam) * 2.0 * s
    else:
        dr_ds[0] = np.sqrt(0.5 * lam) * 2.0 * s
    Jr = scale * np.outer(dr_ds, u)
    return Jr @ domega_world_dxi(Yi, Yj), scale * geom


def continuum():
    print("1. continuum pitchfork (geometry-aware):")
    print("   V = (a/2) s^2 + (lam/4) s^4,  a = mu c^2 (1 - drive^2)")
    print("   c = local |κ| threshold (frozen); drive = dimensionless load")
    print("   michell/perversion: s = tau_g")
    print("   von_karman:         s = kappa_n")
    print("   pearling:           s = kappa_n - H0_local")


def fd_checks():
    print("2. FD checks (c, drive frozen in chart):")
    t = np.array([1.0, 0.0, 0.0])
    b = np.array([0.0, 1.0, 0.0])
    l = 0.35
    mu, lam = 1.0, 1.0
    Yi = qnormalize(np.array([0.9, 0.2, -0.1, 0.3]))
    Yj = qnormalize(np.array([0.8, -0.25, 0.15, 0.4]))

    for kind in KINDS:
        H0 = 0.4 if kind == "pearling" else 0.0
        for label, c, drive in (("subcritical", 2.0, 0.5), ("supercritical", 2.0, 1.5)):
            print(f"   --- {kind} {label} c={c} drive={drive} H0={H0} ---")

            def Efn(Yi_, Yj_, kind=kind, H0=H0, c=c, drive=drive):
                return edge_energy(Yi_, Yj_, l, t, b, mu, c, drive, lam, kind, H0)[0]

            def Gfn(Yi_, Yj_, kind=kind, H0=H0, c=c, drive=drive):
                return analytic_grad_xi(Yi_, Yj_, l, t, b, mu, c, drive, lam, kind, H0)

            err_g = fd_check_energy(Efn, Gfn, Yi, Yj)
            print(f"   grad_xi E rel err {err_g:.3e}")
            assert err_g < 1e-5, err_g

            def Rfn(Yi_, Yj_, kind=kind, H0=H0, c=c, drive=drive):
                return residual_scaled(Yi_, Yj_, l, t, b, mu, c, drive, lam, kind, H0)

            def Jfn(Yi_, Yj_, kind=kind, H0=H0, c=c, drive=drive):
                return analytic_J_xi(Yi_, Yj_, l, t, b, mu, c, drive, lam, kind, H0)[0]

            err_J = fd_check_residual_J(Rfn, Jfn, Yi, Yj)
            print(f"   J residual rel err {err_J:.3e}")
            assert err_J < 1e-5, err_J

            E, w, s, a = edge_energy(Yi, Yj, l, t, b, mu, c, drive, lam, kind, H0)
            r = residual_scaled(Yi, Yj, l, t, b, mu, c, drive, lam, kind, H0)
            half_r2 = 0.5 * np.dot(r, r)
            print(f"   E={E:.6e}  1/2|r|^2={half_r2:.6e}  s={s:.4f} a={a:.4f}")
            if a < 0:
                assert abs(E - half_r2) / max(1.0, abs(E)) < 1e-10, (E, half_r2)

    a = pitchfork_a(1.0, 2.0, 1.5)
    assert a < 0
    seq = np.sqrt(-a / 1.0)
    assert abs(V_s(seq, a, 1.0) - V_min(a, 1.0)) < 1e-14
    # Local c scales the well: larger c → larger |s_eq| under same drive.
    a_lo = pitchfork_a(1.0, 1.0, 1.5)
    a_hi = pitchfork_a(1.0, 3.0, 1.5)
    assert abs(a_hi / a_lo - 9.0) < 1e-12
    print("   well identity + c-scaling ok")
    print("   FD checks passed.")


def main():
    continuum()
    print()
    fd_checks()


if __name__ == "__main__":
    main()
