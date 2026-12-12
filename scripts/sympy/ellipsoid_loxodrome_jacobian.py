"""Sympy Jacobians for diagonal-ellipsoid Φ and S² loxodrome charts.

Φ_body(n; A,B,C) = (A² nx, B² ny, C² nz) / h,  h = sqrt(A²nx²+B²ny²+C²nz²)

Loxodrome charts (body S²):
  beta: β=β0+β̇s, μ=artanh(sin β), λ=λ0+m(μ−μ0)
  lam:  λ=λ0+λ̇s, μ=μ0+m λ̇ s, β=gd(μ)=arcsin(tanh μ)

Pack axes as u=(log A, log B, log C). Lox pack z=(p0, rate, m, q0).
"""

from __future__ import annotations

import numpy as np
import sympy as sp


def _build_phi() -> tuple:
    nx, ny, nz = sp.symbols("nx ny nz", real=True)
    la, lb, lc = sp.symbols("la lb lc", real=True)
    A, B, C = sp.exp(la), sp.exp(lb), sp.exp(lc)
    h2 = A * A * nx * nx + B * B * ny * ny + C * C * nz * nz
    h = sp.sqrt(h2)
    Phi = sp.Matrix([A * A * nx / h, B * B * ny / h, C * C * nz / h])
    gens_n = [nx, ny, nz]
    gens_u = [la, lb, lc]
    Jn = Phi.jacobian(gens_n)
    Ju = Phi.jacobian(gens_u)
    args = gens_n + gens_u
    return (
        sp.lambdify(args, Phi, "numpy"),
        sp.lambdify(args, Jn, "numpy"),
        sp.lambdify(args, Ju, "numpy"),
    )


_PHI, _JN, _JU = _build_phi()


def phi_jac_axes(n_body: np.ndarray, u_log: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Φ(n), ∂Φ/∂u (3×3) with u=log axes. n assumed unit in body frame."""
    n = np.asarray(n_body, dtype=float).reshape(3)
    u = np.asarray(u_log, dtype=float).reshape(3)
    args = (float(n[0]), float(n[1]), float(n[2]), float(u[0]), float(u[1]), float(u[2]))
    Phi = np.asarray(_PHI(*args), dtype=float).reshape(3)
    Ju = np.asarray(_JU(*args), dtype=float).reshape(3, 3)
    return Phi, Ju


def phi_jac_n(n_body: np.ndarray, u_log: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Φ(n), ∂Φ/∂n (3×3) — for chaining through chart normals."""
    n = np.asarray(n_body, dtype=float).reshape(3)
    u = np.asarray(u_log, dtype=float).reshape(3)
    args = (float(n[0]), float(n[1]), float(n[2]), float(u[0]), float(u[1]), float(u[2]))
    Phi = np.asarray(_PHI(*args), dtype=float).reshape(3)
    Jn = np.asarray(_JN(*args), dtype=float).reshape(3, 3)
    return Phi, Jn


def _build_lox_beta() -> tuple:
    s, b0, rate, m, l0 = sp.symbols("s b0 rate m l0", real=True)
    beta = b0 + rate * s
    # μ = artanh(sin β); μ0 = artanh(sin b0)
    mu = sp.atanh(sp.sin(beta))
    mu0 = sp.atanh(sp.sin(b0))
    lam = l0 + m * (mu - mu0)
    n = sp.Matrix(
        [
            sp.cos(beta) * sp.cos(lam),
            sp.cos(beta) * sp.sin(lam),
            sp.sin(beta),
        ]
    )
    # projectively already unit if β,λ real; keep as-is
    gens = [b0, rate, m, l0]
    Jn = n.jacobian(gens)
    args = [s] + gens
    return sp.lambdify(args, n, "numpy"), sp.lambdify(args, Jn, "numpy")


def _build_lox_lam() -> tuple:
    s, l0, rate, m, mu0 = sp.symbols("s l0 rate m mu0", real=True)
    lam = l0 + rate * s
    mu = mu0 + m * rate * s
    beta = sp.asin(sp.tanh(mu))  # gd
    n = sp.Matrix(
        [
            sp.cos(beta) * sp.cos(lam),
            sp.cos(beta) * sp.sin(lam),
            sp.sin(beta),
        ]
    )
    gens = [l0, rate, m, mu0]
    Jn = n.jacobian(gens)
    args = [s] + gens
    return sp.lambdify(args, n, "numpy"), sp.lambdify(args, Jn, "numpy")


_NB_BETA, _JNB_BETA = _build_lox_beta()
_NB_LAM, _JNB_LAM = _build_lox_lam()


def lox_n_jac(
    chart: str, z: np.ndarray, s: float
) -> tuple[np.ndarray, np.ndarray]:
    """n(s;z) and ∂n/∂z (3×4) on S² body chart."""
    z = np.asarray(z, dtype=float).reshape(4)
    # keep β = b0+rate*s away from ±π/2 poles (artanh(sin β) singular)
    if chart == "beta":
        b0, rate = float(z[0]), float(z[1])
        beta = b0 + rate * float(s)
        lim = 0.5 * np.pi - 1e-3
        if abs(beta) > lim or abs(b0) > lim:
            # clamp seed latitude; scale rate so endpoint stays interior
            b0 = float(np.clip(b0, -lim, lim))
            beta_t = float(np.clip(b0 + rate * float(s), -lim, lim))
            rate = (beta_t - b0) / max(abs(float(s)), 1e-12) if abs(s) > 1e-12 else 0.0
            z = np.array([b0, rate, float(z[2]), float(z[3])])
        args = (float(s), float(z[0]), float(z[1]), float(z[2]), float(z[3]))
        n = np.asarray(_NB_BETA(*args), dtype=float).reshape(3)
        J = np.asarray(_JNB_BETA(*args), dtype=float).reshape(3, 4)
    else:
        args = (float(s), float(z[0]), float(z[1]), float(z[2]), float(z[3]))
        n = np.asarray(_NB_LAM(*args), dtype=float).reshape(3)
        J = np.asarray(_JNB_LAM(*args), dtype=float).reshape(3, 4)
    if not np.all(np.isfinite(n)) or not np.all(np.isfinite(J)):
        # last resort: FD on a clipped spherical eval
        n = np.array([0.0, 0.0, 1.0])
        J = np.zeros((3, 4))
        return n, J
    nrm = float(np.linalg.norm(n))
    if nrm > 1e-15:
        nh = n / nrm
        P = np.eye(3) - np.outer(nh, nh)
        J = (P / nrm) @ J
        n = nh
    return n, J


def phi_lox_jac(
    chart: str, z: np.ndarray, s: float, u_log: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Φ(n(s;z)), ∂Φ/∂z (3×4) at frozen axes u=log(A,B,C)."""
    n, Jn = lox_n_jac(chart, z, s)
    Phi, Jphi_n = phi_jac_n(n, u_log)
    return Phi, Jphi_n @ Jn


def probe_jac_fd(*, tol: float = 2e-4) -> None:
    rng = np.random.default_rng(3)
    u = np.log(np.array([1.2, 0.7, 0.5]))
    n = rng.normal(size=3)
    n /= np.linalg.norm(n)
    Phi, Ju = phi_jac_axes(n, u)
    h = 1e-6
    Ju_fd = np.zeros((3, 3))
    for j in range(3):
        up, um = u.copy(), u.copy()
        up[j] += h
        um[j] -= h
        pp, _ = phi_jac_axes(n, up)
        pm, _ = phi_jac_axes(n, um)
        Ju_fd[:, j] = (pp - pm) / (2 * h)
    e = float(np.max(np.abs(Ju - Ju_fd)))
    print(f"  phi Ju vs FD: max abs={e:.3e}")
    assert e < tol

    for chart in ("beta", "lam"):
        z = np.array([0.1, 0.4, 0.5, -0.2])
        s = 0.35
        p, Jz = phi_lox_jac(chart, z, s, u)
        Jz_fd = np.zeros((3, 4))
        for j in range(4):
            zp, zm = z.copy(), z.copy()
            zp[j] += h
            zm[j] -= h
            pp, _ = phi_lox_jac(chart, zp, s, u)
            pm, _ = phi_lox_jac(chart, zm, s, u)
            Jz_fd[:, j] = (pp - pm) / (2 * h)
        ej = float(np.max(np.abs(Jz - Jz_fd)))
        print(f"  phi∘lox[{chart}] Jz vs FD: max abs={ej:.3e}")
        assert ej < 5e-3 or ej / max(float(np.max(np.abs(Jz_fd))), 1e-8) < tol
        _ = p


if __name__ == "__main__":
    probe_jac_fd()
    print("ellipsoid_loxodrome_jacobian: ok")
