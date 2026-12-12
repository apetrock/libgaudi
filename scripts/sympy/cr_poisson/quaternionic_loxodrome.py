"""Quaternionic loxodrome energy on E3 edge Darboux omega (MATH.md 19.24).

Continuous target (spin-2): for an edge of length `l` at chart angle `alpha`
to a guide field, with loxodrome offset `psi` (default pi/4) and amplitude
`kappa0`,

    omega_bar = l * kappa0 * (cos(2*(alpha - psi)) * t - sin(2*(alpha - psi)) * b)

in the edge Darboux frame R = [t, b, n]. Soft energy on the tangential
Darboux reading omega^tan = (omega.t) t + (omega.b) b of omega = 2 log(Yi^{-1} Yj):

    E = (1/2) sum_e |omega_e^tan - omega_bar_e|^2 / l_e

(Lie-left trivialized: vary Yi by exp(eps xi/2) on the left). Discrete residual
per edge `r = omega^tan - omega_bar`; FD checks on dE and the GN Jacobian of r.

Run: `python quaternionic_loxodrome.py`
"""

from __future__ import annotations

import numpy as np
import sympy as sp


# ---------------------------------------------------------------- sympy


def continuum_and_target():
    l, kappa0, alpha, psi = sp.symbols("l kappa0 alpha psi", real=True)
    t = sp.Matrix(sp.symbols("t1:4", real=True))
    b = sp.Matrix(sp.symbols("b1:4", real=True))
    n = sp.Matrix(sp.symbols("n1:4", real=True))
    # Assume orthonormal Darboux frame symbolically via replacements later.
    phase = 2 * (alpha - psi)
    omega_bar = l * kappa0 * (sp.cos(phase) * t - sp.sin(phase) * b)
    print("1. continuum loxodrome target (Darboux frame R = [t, b, n]):")
    print("   omega_bar = l * kappa0 * (cos(2*(alpha-psi)) t - sin(2*(alpha-psi)) b)")
    print("   default psi = pi/4  =>  phase = 2*alpha - pi/2, cos=sin(2a), sin=-cos(2a)")
    psi_def = sp.pi / 4
    ob45 = sp.simplify(omega_bar.subs(psi, psi_def))
    print("   at psi=pi/4:", ob45)
    # Normal curvature / twist split: omega = tau_g l t - kappa_n l b + ...
    # so omega_bar matches kappa_n = kappa0 sin(2(alpha-psi)), tau_g = kappa0 cos(2(alpha-psi)).
    tau_g = kappa0 * sp.cos(phase)
    kappa_n = kappa0 * sp.sin(phase)
    print("   reading: tau_g = kappa0 cos(2(alpha-psi)),  kappa_n = kappa0 sin(2(alpha-psi))")
    print("            (omega = tau_g l t - kappa_n l b  on the tangential plane)")
    E_dens = sp.Rational(1, 2) * sp.symbols("r", real=True) ** 2  # placeholder density
    print("   energy density (1/2)|omega^tan - omega_bar|^2 / l  (integrated as sum over edges)")
    return omega_bar, tau_g, kappa_n


def lie_variation_one_edge():
    """Variation of |omega^tan - omega_bar|^2 for omega = 2 log(Yi^{-1} Yj)."""
    print("2. Lie variation (relative quaternion left-multiplied):")
    print("   q = Yi^{-1} Yj,  omega = 2 log q.")
    print("   q <- exp(eps xi/2) q   (equiv. Yi <- Yi exp(-eps xi/2), right multiply)")
    print("   =>  d omega / d eps = J_l(omega)^{-1} xi")
    print("   with J_l^{-1}(w) = (θ/2)cot(θ/2) I + (1-(θ/2)cot(θ/2)) uu^T - (1/2)[w]×")
    print("   Tangential projection P = t t^T + b b^T:  d omega^tan = P d omega.")
    print("   dE = (omega^tan - omega_bar) . (P d omega) / l")
    print("   small-|omega|: J_l^{-1}~I+(1/2)[w]×, at 0: d omega = xi,")
    print("   grad_xi E = P^T (omega^tan - omega_bar) / l")


# ---------------------------------------------------------------- numpy quaternions / FD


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
    """Unit quaternion exp(v/2) for v in R^3 (rotation vector)."""
    v = np.asarray(v, dtype=float)
    ang = np.linalg.norm(v)
    if ang < 1e-16:
        return np.array([1.0, 0.5 * v[0], 0.5 * v[1], 0.5 * v[2]])
    half = 0.5 * ang
    s = np.sin(half) / ang
    return np.array([np.cos(half), s * v[0], s * v[1], s * v[2]])


def qlog(q):
    """Rotation vector omega = 2 log q (shortest)."""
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
    """Left SO(3) Jacobian inverse: d(2 log)/dε for q(ε)=exp(ε ξ/2) q at ε=0 is Jl_inv(w) ξ."""
    w = np.asarray(w, dtype=float)
    th = np.linalg.norm(w)
    W = _hat(w)
    if th < 1e-8:
        return np.eye(3) + 0.5 * W + (1.0 / 12.0) * (W @ W)
    # J_l^{-1} = (θ/2)cot(θ/2) I + (1 - (θ/2)cot(θ/2)) uu^T - (θ/2)[u]×
    #         = a I + (1-a) uu^T - (1/2) W   with a=(θ/2)cot(θ/2), u=w/θ, W=[w]×
    a = 0.5 * th / np.tan(0.5 * th)
    uu = np.outer(w, w) / (th * th)
    return a * np.eye(3) + (1.0 - a) * uu - 0.5 * W


def Jr_inv(w):
    """Right Jacobian inverse = J_l^{-1}(-w)."""
    return Jl_inv(-np.asarray(w, dtype=float))


def omega_body_from_YiYj(Yi, Yj):
    return qlog(qmul(qconj(qnormalize(Yi)), qnormalize(Yj)))


def quat_to_R(q):
    w, x, y, z = qnormalize(q)
    return np.array(
        [
            [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
        ]
    )


def omega_from_YiYj(Yi, Yj):
    """World/spatial log(Yj Yi^{-1}); pairs with world Darboux (t,b)."""
    return qlog(qmul(qnormalize(Yj), qconj(qnormalize(Yi))))


def Yj_from_omega_world(Yi, w_world):
    return qnormalize(qmul(qexp(np.asarray(w_world, dtype=float)), Yi))


def domega_world_dxi(Yi, Yj):
    """Live ∂ω_world/∂ξ for Yi ← Yi exp(-ξ)."""
    return quat_to_R(Yi) @ Jr_inv(omega_body_from_YiYj(Yi, Yj))


def loxodrome_omega_bar(l, kappa0, alpha, psi, t, b):
    phase = 2.0 * (alpha - psi)
    return l * kappa0 * (np.cos(phase) * t - np.sin(phase) * b)


def darboux_readings(omega, t, b, l):
    """kappa_n, tau_g from omega = tau_g l t - kappa_n l b (+ ...)."""
    inv = 1.0 / max(l, 1e-300)
    tau_g = float(np.dot(omega, t) * inv)
    kappa_n = float(-np.dot(omega, b) * inv)
    return kappa_n, tau_g


def residual_B0(omega, t, b, l, alpha, psi, kappa0):
    """Absolute amplitude (current energy). Returns R^3, scale later by 1/sqrt(l)."""
    P = np.outer(t, t) + np.outer(b, b)
    return P @ omega - loxodrome_omega_bar(l, kappa0, alpha, psi, t, b)


def residual_N1(omega, t, b, l, alpha, psi):
    """Phase-only chart-null: sin(atan2(kappa_n, tau_g) - 2(alpha-psi)).

    Matches B0's (kappa_n, tau_g) = (|z| sin phi, |z| cos phi), phi = 2(alpha-psi).
    Returns R^1.
    """
    kn, tg = darboux_readings(omega, t, b, l)
    gap = np.arctan2(kn, tg) - 2.0 * (alpha - psi)
    return np.array([np.sin(gap)])


def residual_N2(omega, t, b, l, alpha, psi, H0, zabs0):
    """Traceless Hopf vs frame-0 |z|,H. Returns R^2 in curvature units, times l."""
    kn, tg = darboux_readings(omega, t, b, l)
    phase = 2.0 * (alpha - psi)
    dkn = (kn - H0) - zabs0 * np.sin(phase)
    dtg = tg - zabs0 * np.cos(phase)
    return l * np.array([dkn, dtg])


def residual_N3(omega, t, b, l, alpha, psi):
    """Trace projector: P0(omega^tan - omega_struct), P0 kills ||b; struct phase-aligned."""
    P = np.outer(t, t) + np.outer(b, b)
    w_tan = P @ omega
    mag = np.linalg.norm(w_tan)
    phase = 2.0 * (alpha - psi)
    dhat = np.cos(phase) * t - np.sin(phase) * b
    dn = np.linalg.norm(dhat)
    if dn > 1e-300:
        dhat = dhat / dn
    w_struct = mag * dhat
    r = w_tan - w_struct
    return r - b * np.dot(r, b)


def dr_domega_N1(omega, t, b, l, alpha, psi):
    """∂r/∂ω for phase residual padded to (3,3): only row 0 live."""
    kn, tg = darboux_readings(omega, t, b, l)
    gap = np.arctan2(kn, tg) - 2.0 * (alpha - psi)
    denom = kn * kn + tg * tg
    J = np.zeros((3, 3))
    if denom < 1e-30 or l < 1e-300:
        return J
    # d atan2(kn,tg)/dω = (tg dkn - kn dtg)/(kn²+tg²), dkn=-b/l, dtg=t/l
    d_atan = -(tg * b + kn * t) / (l * denom)
    J[0, :] = np.cos(gap) * d_atan
    return J


def dr_domega_N2(t, b):
    """∂r/∂ω for hopf residual padded to (3,3): rows (-b^T, t^T, 0)."""
    J = np.zeros((3, 3))
    J[0, :] = -b
    J[1, :] = t
    return J


def dr_domega_N3(omega, t, b, alpha, psi):
    """∂r/∂ω for trace_free: P_b (Pt - dhat u^T) with u = w_tan/|w_tan|."""
    Pt = np.outer(t, t) + np.outer(b, b)
    Pb = np.eye(3) - np.outer(b, b)
    w_tan = Pt @ omega
    mag = np.linalg.norm(w_tan)
    phase = 2.0 * (alpha - psi)
    dhat = np.cos(phase) * t - np.sin(phase) * b
    dn = np.linalg.norm(dhat)
    if dn > 1e-300:
        dhat = dhat / dn
    if mag < 1e-30:
        return Pb @ Pt
    u = w_tan / mag
    return Pb @ (Pt - np.outer(dhat, u))


def dr_domega(variant, omega, t, b, l, alpha, psi, kappa0=0.0):
    if variant == "B0":
        return np.outer(t, t) + np.outer(b, b)
    if variant == "N1":
        return dr_domega_N1(omega, t, b, l, alpha, psi)
    if variant == "N2":
        return dr_domega_N2(t, b)
    if variant == "N3":
        return dr_domega_N3(omega, t, b, alpha, psi)
    raise ValueError(variant)


def scale_residual(variant, r_geom, l, w_lox):
    """Match soft ADMM weight: B0/N2/N3 use sqrt(w/l); N1 uses sqrt(w*l) on angle."""
    if not (w_lox > 0):
        return np.zeros(0)
    if variant == "N1":
        return np.sqrt(w_lox * max(l, 1e-300)) * r_geom
    return np.sqrt(w_lox / max(l, 1e-300)) * r_geom


def edge_residual(variant, Yi, Yj, l, alpha, psi, t, b, kappa0=0.0, H0=0.0, zabs0=0.0):
    w = omega_from_YiYj(Yi, Yj)
    if variant == "B0":
        return residual_B0(w, t, b, l, alpha, psi, kappa0)
    if variant == "N1":
        return residual_N1(w, t, b, l, alpha, psi)
    if variant == "N2":
        return residual_N2(w, t, b, l, alpha, psi, H0, zabs0)
    if variant == "N3":
        return residual_N3(w, t, b, l, alpha, psi)
    raise ValueError(variant)


def edge_energy(Yi, Yj, l, kappa0, alpha, psi, t, b, n):
    w = omega_from_YiYj(Yi, Yj)
    P = np.outer(t, t) + np.outer(b, b)
    w_tan = P @ w
    w_bar = loxodrome_omega_bar(l, kappa0, alpha, psi, t, b)
    r = w_tan - w_bar
    return 0.5 * np.dot(r, r) / l, r, w, w_tan, w_bar


def perturb_q_left(Yi, Yj, xi):
    """Yi <- Yi exp(-xi/2) so q <- exp(xi/2) q (xi is the full rotation vector)."""
    return qnormalize(qmul(Yi, qexp(-xi))), Yj


def analytic_grad_xi(Yi, Yj, l, kappa0, alpha, psi, t, b):
    """dE / d xi for Yi <- Yi exp(-xi) with live world ω."""
    w = omega_from_YiYj(Yi, Yj)
    P = np.outer(t, t) + np.outer(b, b)
    r = P @ w - loxodrome_omega_bar(l, kappa0, alpha, psi, t, b)
    return domega_world_dxi(Yi, Yj).T @ (P.T @ (r / l))


def residual_jacobian_xi(Yi, Yj, l, kappa0, alpha, psi, t, b, eps=1e-7):
    """GN Jacobian of r (3) w.r.t. xi (3), FD and analytic (live R)."""
    P = np.outer(t, t) + np.outer(b, b)
    w0 = omega_from_YiYj(Yi, Yj)
    r0 = P @ w0 - loxodrome_omega_bar(l, kappa0, alpha, psi, t, b)
    J_an = P @ domega_world_dxi(Yi, Yj)
    J_fd = np.zeros((3, 3))
    for k in range(3):
        xi = np.zeros(3)
        xi[k] = eps
        Yi_p, Yj_p = perturb_q_left(Yi, Yj, xi)
        wp = omega_from_YiYj(Yi_p, Yj_p)
        rp = P @ wp - loxodrome_omega_bar(l, kappa0, alpha, psi, t, b)
        J_fd[:, k] = (rp - r0) / eps
    return J_an, J_fd, r0



def fd_checks():
    print("3. discrete residual + FD checks (random edge):")
    rng = np.random.default_rng(0)
    # Orthonormal Darboux frame
    t = np.array([1.0, 0.0, 0.0])
    n = np.array([0.0, 0.0, 1.0])
    b = np.cross(n, t)
    l = 0.35
    kappa0 = 1.7
    alpha = 0.4
    psi = 0.25 * np.pi
    Yi = qnormalize(np.array([0.9, 0.2, -0.1, 0.3]))
    Yj = qnormalize(np.array([0.8, -0.25, 0.15, 0.4]))
    E, r, w, w_tan, w_bar = edge_energy(Yi, Yj, l, kappa0, alpha, psi, t, b, n)
    print(f"   E={E:.6e}  |r|={np.linalg.norm(r):.6e}  |w|={np.linalg.norm(w):.6e}")
    print(f"   |w_tan-w_bar|={np.linalg.norm(w_tan - w_bar):.6e}  (r)")

    # Idle: if omega^tan = omega_bar, E=0
    # Build Yj from Yi and omega_bar via exp
    w_bar = loxodrome_omega_bar(l, kappa0, alpha, psi, t, b)
    Yj_exact = Yj_from_omega_world(Yi, w_bar)
    E0, r0, *_ = edge_energy(Yi, Yj_exact, l, kappa0, alpha, psi, t, b, n)
    print(f"   exact target edge: E={E0:.3e}  |r|={np.linalg.norm(r0):.3e}  (expect ~0)")

    g_an = analytic_grad_xi(Yi, Yj, l, kappa0, alpha, psi, t, b)
    g_fd = np.zeros(3)
    eps = 1e-6
    for k in range(3):
        xi = np.zeros(3)
        xi[k] = eps
        Yi_p, Yj_p = perturb_q_left(Yi, Yj, xi)
        Yi_m, Yj_m = perturb_q_left(Yi, Yj, -xi)
        Ep, *_ = edge_energy(Yi_p, Yj_p, l, kappa0, alpha, psi, t, b, n)
        Em, *_ = edge_energy(Yi_m, Yj_m, l, kappa0, alpha, psi, t, b, n)
        g_fd[k] = (Ep - Em) / (2 * eps)
    err_g = np.linalg.norm(g_an - g_fd) / max(1.0, np.linalg.norm(g_fd))
    print(f"   grad_xi E  analytic vs FD rel err {err_g:.3e}")
    assert err_g < 1e-5, err_g

    J_an, J_fd, _ = residual_jacobian_xi(Yi, Yj, l, kappa0, alpha, psi, t, b)
    err_J = np.linalg.norm(J_an - J_fd) / max(1.0, np.linalg.norm(J_fd))
    print(f"   J of residual r  analytic vs FD rel err {err_J:.3e}")
    assert err_J < 5e-5, err_J

    # psi = pi/4 double-angle identity
    phase = 2 * (alpha - psi)
    assert abs(psi - 0.25 * np.pi) < 1e-15
    wb = loxodrome_omega_bar(l, kappa0, alpha, psi, t, b)
    wb2 = l * kappa0 * (np.sin(2 * alpha) * t + np.cos(2 * alpha) * b)
    # psi=pi/4: cos(2a - pi/2)=sin(2a), sin(2a - pi/2)=-cos(2a)
    # omega_bar = l k0 (sin(2a) t - (-cos(2a)) b) = l k0 (sin(2a) t + cos(2a) b)
    err_id = np.linalg.norm(wb - wb2)
    print(f"   psi=pi/4 identity |wb - l k0 (sin(2a)t + cos(2a)b)| = {err_id:.3e}")
    assert err_id < 1e-14

    print("   FD checks passed.")


def fd_checks_nullspace():
    """Analytic ∂r/∂ω · Jl⁻¹ vs left-ξ FD for N1/N2/N3 (padded R^3)."""
    print("4. chart-null residuals N1/N2/N3 analytic J vs FD:")
    t = np.array([1.0, 0.0, 0.0])
    n = np.array([0.0, 0.0, 1.0])
    b = np.cross(n, t)
    l, alpha, psi = 0.35, 0.4, 0.25 * np.pi
    Yi = qnormalize(np.array([0.9, 0.2, -0.1, 0.3]))
    Yj = qnormalize(np.array([0.8, -0.25, 0.15, 0.4]))
    H0, zabs0 = 0.3, 1.1
    eps = 1e-7

    def r_pad(variant, Yi_, Yj_):
        r = edge_residual(variant, Yi_, Yj_, l, alpha, psi, t, b, H0=H0, zabs0=zabs0)
        out = np.zeros(3)
        out[: r.size] = r
        return out

    for variant in ("N1", "N2", "N3"):
        w0 = omega_from_YiYj(Yi, Yj)
        r0 = r_pad(variant, Yi, Yj)
        J_an = dr_domega(variant, w0, t, b, l, alpha, psi) @ domega_world_dxi(Yi, Yj)
        J_fd = np.zeros((3, 3))
        for k in range(3):
            xi = np.zeros(3)
            xi[k] = eps
            Yi_p, _ = perturb_q_left(Yi, Yj, xi)
            J_fd[:, k] = (r_pad(variant, Yi_p, Yj) - r0) / eps
        err = np.linalg.norm(J_an - J_fd) / max(1.0, np.linalg.norm(J_fd))
        print(f"   {variant}: |r|={np.linalg.norm(r0):.6e}  J rel err {err:.3e}")
        assert err < 5e-5, (variant, err)

    phase = 2.0 * (alpha - psi)
    w_bar = l * (np.cos(phase) * t - np.sin(phase) * b)
    Yj_ph = Yj_from_omega_world(Yi, w_bar)
    r_ph = residual_N1(omega_from_YiYj(Yi, Yj_ph), t, b, l, alpha, psi)
    print(f"   N1 on phase-exact edge: |r|={np.linalg.norm(r_ph):.3e} (expect ~0)")
    assert np.linalg.norm(r_ph) < 1e-9, r_ph
    print("   nullspace analytic J checks passed.")


def main():
    continuum_and_target()
    print()
    lie_variation_one_edge()
    print()
    fd_checks()
    print()
    fd_checks_nullspace()


if __name__ == "__main__":
    main()
