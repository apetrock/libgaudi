"""Quaternionic Willmore proxy on E3 edge Darboux omega (MATH.md 19.24).

Closed-surface identity: ∫|A|² = 2W − 4πχ, so

    E_W = (1/2) Σ_e L φ(s),   s = √(κ_n² + τ_g²)

tracks Willmore up to topology. Pinch modes (C++ `willmore_pinch`):
  huber — φ = ½s² for s≤κ_max, else κ_max(s−½κ_max); residual κ_max û
  cross — hard CETM/LCR (Soliman); not in this sympy yet → plain ½s²

Readings: τ_g = (ω · t) / L, κ_n = −(ω · b) / L
Residual: r_geom = (κ_n, τ_g, 0) or Huber-saturated; scale √(w L).

Run: `python quaternionic_willmore.py`
"""

from __future__ import annotations

import numpy as np

from quaternionic_common import (
    domega_world_deta,
    domega_world_dxi,
    fd_check_energy,
    fd_check_residual_J,
    omega_from_YiYj,
    qmul,
    qnormalize,
    Yj_from_omega_world,
)
from quaternionic_hopf import darboux_readings


def residual_geom(omega, t, b, l, kappa_max=0.0):
    kn, tg = darboux_readings(omega, t, b, l)
    out = np.zeros(3)
    out[0] = kn
    out[1] = tg
    kmax = float(kappa_max)
    if kmax > 0.0:
        s = float(np.sqrt(kn * kn + tg * tg))
        if s > kmax:
            out[0] = kmax * kn / s
            out[1] = kmax * tg / s
    return out


def huber_phi(s, kappa_max):
    s = float(s)
    kmax = float(kappa_max)
    if not (kmax > 0.0) or s <= kmax:
        return 0.5 * s * s
    return kmax * (s - 0.5 * kmax)


def edge_energy(Yi, Yj, l, t, b, kappa_max=0.0):
    w = omega_from_YiYj(Yi, Yj)
    kn, tg = darboux_readings(w, t, b, l)
    s = float(np.sqrt(kn * kn + tg * tg))
    return 0.5 * l * (2.0 * huber_phi(s, kappa_max)), w, kn, tg


def residual_scaled(Yi, Yj, l, t, b, kappa_max=0.0):
    w = omega_from_YiYj(Yi, Yj)
    return np.sqrt(max(l, 1e-300)) * residual_geom(w, t, b, l, kappa_max=kappa_max)


def analytic_grad_xi(Yi, Yj, l, t, b):
    w = omega_from_YiYj(Yi, Yj)
    kn, tg = darboux_readings(w, t, b, l)
    # E = (L/2)(kn²+tg²); dE/dω = kn (−b) + tg t
    g_omega = -kn * np.asarray(b, dtype=float).reshape(3) + tg * np.asarray(t, dtype=float).reshape(3)
    return domega_world_dxi(Yi, Yj).T @ g_omega


def analytic_J_xi(Yi, Yj, l, t, b):
    inv = 1.0 / max(float(l), 1e-300)
    scale = np.sqrt(max(l, 1e-300))
    Jr = np.zeros((3, 3))
    Jr[0, :] = -np.asarray(b, dtype=float).reshape(3) * inv
    Jr[1, :] = np.asarray(t, dtype=float).reshape(3) * inv
    return scale * Jr @ domega_world_dxi(Yi, Yj), residual_scaled(Yi, Yj, l, t, b)


def project_omega(omega, t, b, l, kappa_max=0.0):
    """Closest ω with the tangential twist on the Willmore set.

    Quadratic energy: ω^tan = 0. Huber: s = √(κ_n²+τ_g²) ≤ κ_max, by scaling
    the tangential part and leaving the normal component. `t` and `b` are the
    edge Darboux axes.
    """
    t = np.asarray(t, float).reshape(3)
    b = np.asarray(b, float).reshape(3)
    w = np.asarray(omega, float).reshape(3)
    tn = t / max(float(np.linalg.norm(t)), 1e-300)
    bn = b / max(float(np.linalg.norm(b)), 1e-300)
    wt = float(np.dot(w, tn)) * tn + float(np.dot(w, bn)) * bn
    kmax = float(kappa_max)
    if kmax > 0.0:
        kn, tg = darboux_readings(w, tn, bn, l)
        s = float(np.hypot(kn, tg))
        if not (s > kmax):
            return w
        return w - wt + (kmax / s) * wt
    return w - wt


def project_edge(Yi, Yj, t, b, l, kappa_max=0.0):
    """Hold Yi. Yj = exp(ω) Yi with ω on the Willmore set."""
    w = project_omega(omega_from_YiYj(Yi, Yj), t, b, l, kappa_max)
    return np.asarray(Yi, float), Yj_from_omega_world(Yi, w)


def _dY_dxi(Y):
    """∂(Y exp(−ξ))/∂ξ at ξ = 0. Columns are qmul(Y, (0, −e_a/2))."""
    B = np.zeros((4, 3))
    for a in range(3):
        e = np.zeros(3)
        e[a] = -0.5
        B[:, a] = qmul(Y, np.array([0.0, e[0], e[1], e[2]]))
    return B


def _dY_deta(Y):
    """∂(Y exp(+η))/∂η at η = 0."""
    B = np.zeros((4, 3))
    for a in range(3):
        e = np.zeros(3)
        e[a] = 0.5
        B[:, a] = qmul(Y, np.array([0.0, e[0], e[1], e[2]]))
    return B


def readings_jacobian(Yi, Yj, t, b, l):
    """∂(κ_n, τ_g)/∂(Yi, Yj), 2×8. Lie derivative lifted by the quaternion chart."""
    inv = 1.0 / max(float(l), 1e-300)
    t = np.asarray(t, float).reshape(3)
    b = np.asarray(b, float).reshape(3)
    dr = np.vstack([-b * inv, t * inv])
    Ji = dr @ domega_world_dxi(Yi, Yj)
    Jj = dr @ domega_world_deta(Yi, Yj)
    Bi = _dY_dxi(np.asarray(Yi, float))
    Bj = _dY_deta(np.asarray(Yj, float))
    Gi = Ji @ np.linalg.pinv(Bi)
    Gj = Jj @ np.linalg.pinv(Bj)
    return np.concatenate([Gi, Gj], axis=1)


def _projection_checks():
    print("3. projection:")
    t = np.array([1.0, 0.0, 0.0])
    b = np.array([0.0, 1.0, 0.0])
    l = 0.35
    Yi = qnormalize(np.array([0.9, 0.2, -0.1, 0.3]))
    Yj = qnormalize(np.array([0.8, -0.25, 0.15, 0.4]))
    w = omega_from_YiYj(Yi, Yj)
    kn, tg = darboux_readings(w, t, b, l)
    Yi2, Yj2 = project_edge(Yi, Yj, t, b, l)
    w2 = omega_from_YiYj(Yi2, Yj2)
    kn2, tg2 = darboux_readings(w2, t, b, l)
    print(f"   landing  s {np.hypot(kn, tg):.4f} -> {np.hypot(kn2, tg2):.3e}")
    assert np.hypot(kn2, tg2) < 1e-8

    w_flat = np.array([0.0, 0.0, 0.2])
    Yf = Yj_from_omega_world(Yi, w_flat)
    _, Yf2 = project_edge(Yi, Yf, t, b, l)
    drift = np.linalg.norm(Yf2 - Yf)
    print(f"   fixed point |ΔYj|={drift:.3e}")
    assert drift < 1e-8

    kmax = 0.5 * float(np.hypot(kn, tg))
    _, Yh = project_edge(Yi, Yj, t, b, l, kappa_max=kmax)
    wh = omega_from_YiYj(Yi, Yh)
    sh = float(np.hypot(*darboux_readings(wh, t, b, l)))
    print(f"   huber s={sh:.6f}  κ_max={kmax:.6f}")
    assert abs(sh - kmax) < 1e-6

    G = readings_jacobian(Yi, Yj, t, b, l)
    eps = 1e-7

    def readings(Ya, Yb):
        return np.array(darboux_readings(omega_from_YiYj(Ya, Yb), t, b, l))

    base = readings(Yi, Yj)
    Jfd = np.zeros((2, 8))
    for c in range(4):
        dp, dm = Yi.copy(), Yi.copy()
        dp[c] += eps
        dm[c] -= eps
        Jfd[:, c] = (readings(dp, Yj) - readings(dm, Yj)) / (2 * eps)
        dp, dm = Yj.copy(), Yj.copy()
        dp[c] += eps
        dm[c] -= eps
        Jfd[:, 4 + c] = (readings(Yi, dp) - readings(Yi, dm)) / (2 * eps)
    err = np.linalg.norm(G - Jfd) / max(1.0, np.linalg.norm(Jfd))
    print(f"   d(κ_n,τ_g)/dY vs FD rel {err:.3e}")
    assert err < 1e-5, err
    print("   projection checks passed.")


def continuum():
    print("1. continuum Willmore proxy:")
    print("   E_W = (1/2) Σ L (κ_n² + τ_g²)   [∝ Willmore mod topology]")
    print("   r = √L (κ_n, τ_g, 0)")


def fd_checks():
    print("2. FD checks:")
    t = np.array([1.0, 0.0, 0.0])
    b = np.array([0.0, 1.0, 0.0])
    l = 0.35
    Yi = qnormalize(np.array([0.9, 0.2, -0.1, 0.3]))
    Yj = qnormalize(np.array([0.8, -0.25, 0.15, 0.4]))

    def Efn(Yi_, Yj_):
        return edge_energy(Yi_, Yj_, l, t, b)[0]

    def Gfn(Yi_, Yj_):
        return analytic_grad_xi(Yi_, Yj_, l, t, b)

    err_g = fd_check_energy(Efn, Gfn, Yi, Yj)
    print(f"   grad_xi E rel err {err_g:.3e}")

    def Rfn(Yi_, Yj_):
        return residual_scaled(Yi_, Yj_, l, t, b)

    def Jfn(Yi_, Yj_):
        return analytic_J_xi(Yi_, Yj_, l, t, b)[0]

    err_J = fd_check_residual_J(Rfn, Jfn, Yi, Yj)
    print(f"   J residual rel err {err_J:.3e}")

    E, w, kn, tg = edge_energy(Yi, Yj, l, t, b)
    r = residual_scaled(Yi, Yj, l, t, b)
    half = 0.5 * np.dot(r, r)
    print(f"   E={E:.6e}  1/2|r|^2={half:.6e}  kn={kn:.4f} tg={tg:.4f}")
    assert abs(E - half) / max(1.0, abs(E)) < 1e-10
    print("   FD checks passed.")
    print()
    _projection_checks()


def main():
    continuum()
    print()
    fd_checks()


if __name__ == "__main__":
    main()
