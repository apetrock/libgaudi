"""Capsule surface projection Jacobians (sympy → lambdify).

Cylinder (|t| ≤ L):

    a = (cos el cos az, cos el sin az, sin el)
    t = (p − c) · a
    v = p − c − t a
    Π = c + t a + r v/|v|

Spherical cap (|t| > L):

    s = c + sign(t) L a
    Π = s + r (p − s)/|p − s|

Pack m = (c0, c1, c2, el, az, log r, log L) matching CapsuleM.pack/unpack.
Region switch is piecewise in the numeric wrapper (nonsmooth at the seam).
"""

from __future__ import annotations

import numpy as np
import sympy as sp


def _vec(name: str) -> sp.Matrix:
    return sp.Matrix([sp.symbols(f"{name}{i}", real=True) for i in range(3)])


def _axis(el: sp.Symbol, az: sp.Symbol) -> sp.Matrix:
    return sp.Matrix(
        [
            sp.cos(el) * sp.cos(az),
            sp.cos(el) * sp.sin(az),
            sp.sin(el),
        ]
    )


def _build_cylinder() -> tuple:
    px, py, pz = sp.symbols("px py pz", real=True)
    c0, c1, c2 = sp.symbols("c0 c1 c2", real=True)
    el, az = sp.symbols("el az", real=True)
    lr, lL = sp.symbols("lr lL", real=True)
    p = sp.Matrix([px, py, pz])
    c = sp.Matrix([c0, c1, c2])
    a = _axis(el, az)
    r = sp.exp(lr)
    t = (p - c).dot(a)
    v = p - c - t * a
    nrm = sp.sqrt(v.dot(v))
    Pi = c + t * a + r * (v / nrm)
    gens_p = [px, py, pz]
    gens_m = [c0, c1, c2, el, az, lr, lL]
    Jp = Pi.jacobian(gens_p)
    Jm = Pi.jacobian(gens_m)
    args = gens_p + gens_m
    f_pi = sp.lambdify(args, Pi, modules="numpy")
    f_jp = sp.lambdify(args, Jp, modules="numpy")
    f_jm = sp.lambdify(args, Jm, modules="numpy")
    return f_pi, f_jp, f_jm


def _build_cap(sign: int) -> tuple:
    """sign = +1 or −1 for the end-cap center s = c ± L a."""
    px, py, pz = sp.symbols("px py pz", real=True)
    c0, c1, c2 = sp.symbols("c0 c1 c2", real=True)
    el, az = sp.symbols("el az", real=True)
    lr, lL = sp.symbols("lr lL", real=True)
    p = sp.Matrix([px, py, pz])
    c = sp.Matrix([c0, c1, c2])
    a = _axis(el, az)
    r = sp.exp(lr)
    L = sp.exp(lL)
    s = c + (sp.Integer(sign) * L) * a
    w = p - s
    nrm = sp.sqrt(w.dot(w))
    Pi = s + r * (w / nrm)
    gens_p = [px, py, pz]
    gens_m = [c0, c1, c2, el, az, lr, lL]
    Jp = Pi.jacobian(gens_p)
    Jm = Pi.jacobian(gens_m)
    args = gens_p + gens_m
    f_pi = sp.lambdify(args, Pi, modules="numpy")
    f_jp = sp.lambdify(args, Jp, modules="numpy")
    f_jm = sp.lambdify(args, Jm, modules="numpy")
    return f_pi, f_jp, f_jm


_CYL_PI, _CYL_JP, _CYL_JM = _build_cylinder()
_CAP_P_PI, _CAP_P_JP, _CAP_P_JM = _build_cap(+1)
_CAP_M_PI, _CAP_M_JP, _CAP_M_JM = _build_cap(-1)


def _args(p: np.ndarray, z: np.ndarray) -> tuple:
    return (
        float(p[0]),
        float(p[1]),
        float(p[2]),
        float(z[0]),
        float(z[1]),
        float(z[2]),
        float(z[3]),
        float(z[4]),
        float(z[5]),
        float(z[6]),
    )


def _as33(M) -> np.ndarray:
    return np.asarray(M, dtype=float).reshape(3, 3)


def _as37(M) -> np.ndarray:
    return np.asarray(M, dtype=float).reshape(3, 7)


def axis_from_pack(z: np.ndarray) -> np.ndarray:
    el, az = float(z[3]), float(z[4])
    return np.array(
        [np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)],
        dtype=float,
    )


def project_and_jac(
    p: np.ndarray, z: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Π_m(p), Jp (3×3), Jm (3×7) for pack z."""
    p = np.asarray(p, dtype=float).reshape(3)
    z = np.asarray(z, dtype=float).reshape(7)
    cen = z[0:3]
    a = axis_from_pack(z)
    half = float(np.exp(z[6]))  # match sympy gens (unpack clip applied by caller)
    t = float(np.dot(p - cen, a))
    args = _args(p, z)
    if abs(t) <= half:
        Pi = np.asarray(_CYL_PI(*args), dtype=float).reshape(3)
        Jp = _as33(_CYL_JP(*args))
        Jm = _as37(_CYL_JM(*args))
        return Pi, Jp, Jm
    if t > 0.0:
        Pi = np.asarray(_CAP_P_PI(*args), dtype=float).reshape(3)
        Jp = _as33(_CAP_P_JP(*args))
        Jm = _as37(_CAP_P_JM(*args))
        return Pi, Jp, Jm
    Pi = np.asarray(_CAP_M_PI(*args), dtype=float).reshape(3)
    Jp = _as33(_CAP_M_JP(*args))
    Jm = _as37(_CAP_M_JM(*args))
    return Pi, Jp, Jm


def project_curve_jac(
    x: np.ndarray, z: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """y (n×3), Jp (n×3×3), Jm (n×3×7)."""
    x = np.asarray(x, dtype=float)
    z = np.asarray(z, dtype=float).reshape(7)
    n = len(x)
    y = np.zeros((n, 3))
    Jp = np.zeros((n, 3, 3))
    Jm = np.zeros((n, 3, 7))
    for i in range(n):
        yi, Jpi, Jmi = project_and_jac(x[i], z)
        y[i] = yi
        Jp[i] = Jpi
        Jm[i] = Jmi
    return y, Jp, Jm


def energy_m_grad_pack(z: np.ndarray) -> np.ndarray:
    """∇_m of E_M = ½ (L/r)² with r=exp(lr), L=exp(lL). Only lr, lL nonzero."""
    z = np.asarray(z, dtype=float).reshape(7)
    ratio = float(np.exp(z[6] - z[5]))  # L/r
    g = np.zeros(7)
    # E_M = ½ exp(2(lL−lr)); ∂/∂lr = −exp(2Δ) = −2 E_M; ∂/∂lL = +2 E_M
    two_em = ratio * ratio  # = 2 E_M
    g[5] = -two_em
    g[6] = +two_em
    return g


def length_grad_true(y: np.ndarray) -> np.ndarray:
    """True ∇ Length of a closed polyline: g_i = û_{i−1} − û_i."""
    n = len(y)
    g = np.zeros_like(y)
    for i in range(n):
        im, ip = (i - 1) % n, (i + 1) % n
        e0 = y[i] - y[im]
        e1 = y[ip] - y[i]
        l0 = max(float(np.linalg.norm(e0)), 1e-15)
        l1 = max(float(np.linalg.norm(e1)), 1e-15)
        g[i] = e0 / l0 - e1 / l1
    return g


def chain_grad_xm(
    x: np.ndarray,
    z: np.ndarray,
    g_y: np.ndarray,
    *,
    mu_attach: float = 0.5,
    lam_m: float = 0.25,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Chain g_y = ∂E/∂y through Π: returns (g_x, g_m, y).

    Attach μ½‖x−y‖² and λ E_M(m) folded in. g_y should already include
    Length + w_mob Möbius gradients w.r.t. projected positions.
    """
    y, Jp, Jm = project_curve_jac(x, z)
    n = len(x)
    g_x = np.zeros_like(x)
    g_m = lam_m * energy_m_grad_pack(z)
    for i in range(n):
        # Length/Möbius: g_y[i] · ∂y_i/∂x_i  →  Jp^T g_y
        # Attach: μ(x−y) + μ Jp^T (−(x−y)) = μ (I − Jp^T)(x−y)
        diff = x[i] - y[i]
        gy = g_y[i] - mu_attach * diff
        g_x[i] = Jp[i].T @ gy + mu_attach * diff
        g_m += Jm[i].T @ gy
    return g_x, g_m, y


# ---------------------------------------------------------------------------
# Probes
# ---------------------------------------------------------------------------


def _fd_jac_p(p: np.ndarray, z: np.ndarray, h: float = 1e-6) -> np.ndarray:
    Jp = np.zeros((3, 3))
    for j in range(3):
        pp, pm = p.copy(), p.copy()
        pp[j] += h
        pm[j] -= h
        yp, _, _ = project_and_jac(pp, z)
        ym, _, _ = project_and_jac(pm, z)
        Jp[:, j] = (yp - ym) / (2.0 * h)
    return Jp


def _fd_jac_m(p: np.ndarray, z: np.ndarray, h: float = 1e-6) -> np.ndarray:
    Jm = np.zeros((3, 7))
    for j in range(7):
        zp, zm = z.copy(), z.copy()
        zp[j] += h
        zm[j] -= h
        yp, _, _ = project_and_jac(p, zp)
        ym, _, _ = project_and_jac(p, zm)
        Jm[:, j] = (yp - ym) / (2.0 * h)
    return Jm


def _fd_pi_only(p: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Π without jac — same piecewise as project_and_jac."""
    Pi, _, _ = project_and_jac(p, z)
    return Pi


def probe_jac_matches_fd(*, tol: float = 2e-4) -> None:
    """Cylinder + both caps: sympy J vs central FD."""
    rng = np.random.default_rng(7)
    cases = []
    # cylinder: |t| < L
    z = np.array([0.1, -0.2, 0.05, 0.3, -0.4, np.log(0.4), np.log(0.8)])
    a = axis_from_pack(z)
    c = z[0:3]
    # pick p with small axial, nonzero radial
    p_cyl = c + 0.2 * a + 0.7 * np.array([a[1], -a[0], 0.0])
    if np.linalg.norm(p_cyl - c - np.dot(p_cyl - c, a) * a) < 1e-8:
        p_cyl = c + 0.1 * a + 0.5 * np.array([1.0, 0.0, 0.0])
    cases.append(("cyl", p_cyl, z))
    # +cap
    L = float(np.exp(z[6]))
    p_cap_p = c + (L + 0.5) * a + 0.3 * np.array([a[1], -a[0], 0.1])
    cases.append(("cap+", p_cap_p, z))
    p_cap_m = c - (L + 0.5) * a + 0.3 * np.array([a[1], -a[0], 0.1])
    cases.append(("cap-", p_cap_m, z))
    # random extras
    for k in range(4):
        zz = np.array(
            [
                *rng.normal(size=3),
                float(rng.uniform(-0.8, 0.8)),
                float(rng.uniform(-np.pi, np.pi)),
                float(rng.uniform(-1.0, 0.5)),
                float(rng.uniform(-1.0, 0.5)),
            ]
        )
        aa = axis_from_pack(zz)
        cc = zz[0:3]
        LL = float(np.exp(zz[6]))
        # mix cyl / cap
        if k % 2 == 0:
            pp = cc + float(rng.uniform(-0.5 * LL, 0.5 * LL)) * aa
            # push off axis
            helper = np.array([1.0, 0.0, 0.0]) if abs(aa[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
            rad = np.cross(aa, helper)
            rad /= np.linalg.norm(rad)
            pp = pp + 0.6 * rad
            cases.append((f"rand-cyl{k}", pp, zz))
        else:
            sgn = 1.0 if k % 4 == 1 else -1.0
            helper = np.array([1.0, 0.0, 0.0]) if abs(aa[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
            rad = np.cross(aa, helper)
            rad /= np.linalg.norm(rad)
            pp = cc + sgn * (LL + 0.4) * aa + 0.35 * rad
            cases.append((f"rand-cap{k}", pp, zz))

    worst_p, worst_m = 0.0, 0.0
    for tag, p, z in cases:
        _, Jp, Jm = project_and_jac(p, z)
        Jp_fd = _fd_jac_p(p, z)
        Jm_fd = _fd_jac_m(p, z)
        ep = float(np.max(np.abs(Jp - Jp_fd)))
        em = float(np.max(np.abs(Jm - Jm_fd)))
        # relative-ish
        ep_rel = ep / max(float(np.max(np.abs(Jp_fd))), 1e-8)
        em_rel = em / max(float(np.max(np.abs(Jm_fd))), 1e-8)
        worst_p = max(worst_p, ep_rel)
        worst_m = max(worst_m, em_rel)
        assert ep_rel < tol or ep < 1e-5, f"{tag} Jp rel={ep_rel:.3e} abs={ep:.3e}"
        assert em_rel < tol or em < 1e-5, f"{tag} Jm rel={em_rel:.3e} abs={em:.3e}"
    print(
        f"  capsule jac FD-match: worst Jp rel={worst_p:.3e}  Jm rel={worst_m:.3e}"
    )


def probe_chain_grad_fd(*, tol: float = 5e-3) -> None:
    """Chain-rule g_x, g_m vs FD of Length(Π)+μ attach + λ E_M."""
    rng = np.random.default_rng(11)
    n = 8
    z = np.array([0.0, 0.0, 0.0, 0.2, 0.5, np.log(0.5), np.log(0.7)])
    a = axis_from_pack(z)
    c = z[0:3]
    L = float(np.exp(z[6]))
    r = float(np.exp(z[5]))
    # closed polyline near cylinder
    ts = np.linspace(-0.6 * L, 0.6 * L, n, endpoint=False)
    ph = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    helper = np.array([1.0, 0.0, 0.0]) if abs(a[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = np.cross(a, helper)
    u /= np.linalg.norm(u)
    v = np.cross(a, u)
    x = np.stack(
        [c + ts[i] * a + 1.1 * r * (np.cos(ph[i]) * u + np.sin(ph[i]) * v) for i in range(n)],
        0,
    )
    mu, lam = 0.5, 0.25
    y, _, _ = project_curve_jac(x, z)
    g_y = length_grad_true(y)
    g_x, g_m, _ = chain_grad_xm(x, z, g_y, mu_attach=mu, lam_m=lam)

    def E(xx, zz):
        yy, _, _ = project_curve_jac(xx, zz)
        Llen = float(np.sum(np.linalg.norm(yy - np.roll(yy, -1, axis=0), axis=1)))
        att = 0.5 * float(np.sum((xx - yy) ** 2))
        ratio = float(np.exp(zz[6] - zz[5]))
        em = 0.5 * ratio * ratio
        return Llen + mu * att + lam * em

    h = 1e-6
    g_x_fd = np.zeros_like(x)
    for i in range(n):
        for j in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, j] += h
            xm[i, j] -= h
            g_x_fd[i, j] = (E(xp, z) - E(xm, z)) / (2.0 * h)
    g_m_fd = np.zeros(7)
    for j in range(7):
        zp, zm = z.copy(), z.copy()
        zp[j] += h
        zm[j] -= h
        g_m_fd[j] = (E(x, zp) - E(x, zm)) / (2.0 * h)

    ex = float(np.max(np.abs(g_x - g_x_fd)))
    em = float(np.max(np.abs(g_m - g_m_fd)))
    ex_rel = ex / max(float(np.max(np.abs(g_x_fd))), 1e-8)
    em_rel = em / max(float(np.max(np.abs(g_m_fd))), 1e-8)
    print(
        f"  chain grad FD-match: gx rel={ex_rel:.3e} abs={ex:.3e}  "
        f"gm rel={em_rel:.3e} abs={em:.3e}"
    )
    assert ex_rel < tol or ex < 1e-5, f"gx mismatch rel={ex_rel}"
    assert em_rel < tol or em < 1e-5, f"gm mismatch rel={em_rel}"
    _ = rng


if __name__ == "__main__":
    probe_jac_matches_fd()
    probe_chain_grad_fd()
    print("capsule_projection_jacobian: ok")
