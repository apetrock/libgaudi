#!/usr/bin/env python3
"""Joint least-squares (K, k): tangent-point energy in Lie sphere form.

Canal section Σ_k(s) = k(s) p(K) + π(K, N). Fit / geodesic residuals plus an
optional sphere–sphere contact residual. Identity (k = k*):

  TP_{2,β}  =  Σ_s W_s (k*_s)²  +  Σ_{s,t} w (κ_N − k*_s)²  +  Σ_{s,t} w κ_B²

with κ_N = 2 N_s·d/|d|², κ_B = 2 B_s·d/|d|², w = |d|^{4−β} |K'_s||K'_t|,
W_s = Σ_t w(s,t). Residual stack → LM / JᵀJ on (x, k). MATH.md §18.9.5.

Run:
  python3 scripts/sympy/lie_tp_joint_ls.py --probes
  python3 scripts/sympy/lie_tp_joint_ls.py --flow
  python3 scripts/sympy/lie_tp_joint_ls.py --lm
"""

from __future__ import annotations

import argparse

import numpy as np

from lie_contact_lift_energy import lie_curvature_sphere, lie_dot
from lie_gagliardo_ab import _ring_dist, discrete_frenet
from mobius_knot_energy import (
    component_gap,
    discrete_circle,
    edge_weights,
    tangents,
    two_near_circles,
)


# ---------------------------------------------------------------------------
# Frames / kernels
# ---------------------------------------------------------------------------


def frenet_TNB(
    x: np.ndarray, n0: int = 0, kappa_floor: float = 1e-4
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return (kappa, T, N, B) with B = T × N."""
    kappa, N = discrete_frenet(x, n0=n0, kappa_floor=kappa_floor)
    T = tangents(x, n0)
    B = np.cross(T, N)
    for i in range(len(x)):
        bn = float(np.linalg.norm(B[i]))
        if bn > 1e-14:
            B[i] /= bn
        else:
            # Degenerate: complete T,N to a right frame.
            helper = np.array([0.0, 0.0, 1.0])
            if abs(float(np.dot(T[i], helper))) > 0.9:
                helper = np.array([0.0, 1.0, 0.0])
            B[i] = np.cross(T[i], helper)
            B[i] /= max(float(np.linalg.norm(B[i])), 1e-15)
            N[i] = np.cross(B[i], T[i])
    return kappa, T, N, B


def pair_weight(d2: float, ws: float, wt: float, beta: float) -> float:
    """w = |d|^{4−β} |K'_s||K'_t|.

    Floor d² instead of returning 0: a zero weight at coincidence dropped
    colliding pairs from E (a false well). Match C++ `lie_tp_d2_floor`.
    """
    d2s = max(d2, 1e-24)
    return (d2s ** (0.5 * (4.0 - beta))) * ws * wt


def kappa_N_B(
    Ns: np.ndarray, Bs: np.ndarray, d: np.ndarray, d2: float
) -> tuple[float, float]:
    if d2 < 1e-30:
        return 0.0, 0.0
    return float(2.0 * np.dot(Ns, d) / d2), float(2.0 * np.dot(Bs, d) / d2)


def G_contact(
    ks: float,
    kt: float,
    Ns: np.ndarray,
    Nt: np.ndarray,
    d: np.ndarray,
) -> float:
    """−⟨Σ_k(s), Σ_k(t)⟩ = ½ ks kt |d|² + ks Nt·d − kt Ns·d + 1 − Ns·Nt."""
    d2 = float(np.dot(d, d))
    return (
        0.5 * ks * kt * d2
        + ks * float(np.dot(Nt, d))
        - kt * float(np.dot(Ns, d))
        + 1.0
        - float(np.dot(Ns, Nt))
    )


def contact_weight(d2: float, ws: float, wt: float) -> float:
    """w̃ = |K'_s||K'_t| / |d|²."""
    d2s = max(d2, 1e-24)
    return ws * wt / d2s


# ---------------------------------------------------------------------------
# Energies / residuals
# ---------------------------------------------------------------------------


def accumulate_pair_sums(
    x: np.ndarray,
    k: np.ndarray,
    *,
    n0: int = 0,
    beta: float = 4.0,
    skip_adjacent: int = 1,
    mu: float = 1.0,
    lam: float = 0.0,
) -> dict[str, float | np.ndarray]:
    """Accumulate fit / geodesic / local / contact / TP pair sums."""
    n = len(x)
    _, T, N, B = frenet_TNB(x, n0=n0)
    ell = edge_weights(x, n0)
    W = np.zeros(n)
    fit = 0.0
    geo = 0.0
    tp_pair = 0.0  # Σ w (κ_N² + κ_B²)
    contact = 0.0
    # For k*: numerator Σ w κ_N
    num = np.zeros(n)

    for s in range(n):
        for t in range(n):
            if s == t:
                continue
            if _ring_dist(s, t, n, n0) <= skip_adjacent:
                continue
            d = x[t] - x[s]
            d2 = float(np.dot(d, d))
            w = pair_weight(d2, ell[s], ell[t], beta)
            if w <= 0.0:
                continue
            kN, kB = kappa_N_B(N[s], B[s], d, d2)
            W[s] += w
            num[s] += w * kN
            fit += w * (kN - k[s]) ** 2
            geo += w * kB * kB
            tp_pair += w * (kN * kN + kB * kB)
            if lam != 0.0:
                G = G_contact(k[s], k[t], N[s], N[t], d)
                wt = contact_weight(d2, ell[s], ell[t])
                contact += wt * G * G

    local = float(np.sum(W * k * k))
    k_star = np.zeros(n)
    for s in range(n):
        k_star[s] = num[s] / W[s] if W[s] > 1e-30 else 0.0

    L = float(np.sum(ell))
    scale = L ** (beta - 4.0) if L > 1e-15 else 1.0
    E = scale * (fit + mu * geo) + lam * contact

    return {
        "fit": fit,
        "geo": geo,
        "local": local,
        "tp_pair": tp_pair,
        "contact": contact,
        "E": E,
        "W": W,
        "k_star": k_star,
        "scale": scale,
        "ell": ell,
        "N": N,
        "B": B,
        "T": T,
    }


def energy_joint(
    x: np.ndarray,
    k: np.ndarray,
    *,
    n0: int = 0,
    beta: float = 4.0,
    skip_adjacent: int = 1,
    mu: float = 1.0,
    lam: float = 0.0,
) -> dict[str, float]:
    a = accumulate_pair_sums(
        x, k, n0=n0, beta=beta, skip_adjacent=skip_adjacent, mu=mu, lam=lam
    )
    return {
        "E": float(a["E"]),
        "fit": float(a["fit"]),
        "geo": float(a["geo"]),
        "local": float(a["local"]),
        "tp_pair": float(a["tp_pair"]),
        "contact": float(a["contact"]),
        "scale": float(a["scale"]),
    }


def best_fit_k(
    x: np.ndarray,
    *,
    n0: int = 0,
    beta: float = 4.0,
    skip_adjacent: int = 1,
) -> np.ndarray:
    dummy = np.zeros(len(x))
    a = accumulate_pair_sums(
        x, dummy, n0=n0, beta=beta, skip_adjacent=skip_adjacent, mu=1.0, lam=0.0
    )
    return a["k_star"]  # type: ignore[return-value]


# ---------------------------------------------------------------------------
# Probes
# ---------------------------------------------------------------------------


def probe_tp_identity(beta: float = 4.0, n: int = 24) -> None:
    """At k = k*: tp_pair = local + fit + geo."""
    rng = np.random.default_rng(0)
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    x = np.stack([np.cos(th), np.sin(th), 0.15 * np.sin(2 * th)], axis=1)
    x += 0.02 * rng.standard_normal(x.shape)
    k_star = best_fit_k(x, beta=beta)
    a = accumulate_pair_sums(x, k_star, beta=beta)
    lhs = float(a["tp_pair"])
    rhs = float(a["local"]) + float(a["fit"]) + float(a["geo"])
    err = abs(lhs - rhs) / max(lhs, 1e-15)
    print(
        f"TP identity (perturbed circle, β={beta}): "
        f"tp_pair={lhs:.6e}  local+fit+geo={rhs:.6e}  rel={err:.3e}"
    )
    assert err < 1e-10, f"TP identity failed: rel err {err}"


def probe_circle_zero(n: int = 32, beta: float = 4.0) -> None:
    """Round circle: κ_N≡1, κ_B≡0, k≡1 ⇒ fit=geo=contact=0."""
    x = discrete_circle(n)
    k = np.ones(n)
    a = accumulate_pair_sums(x, k, beta=beta, lam=1.0)
    print(
        f"circle residuals: fit={a['fit']:.3e} geo={a['geo']:.3e} "
        f"contact={a['contact']:.3e} k*mean={float(np.mean(a['k_star'])):.6f}"
    )
    assert float(a["fit"]) < 1e-8
    assert float(a["geo"]) < 1e-8
    assert float(a["contact"]) < 1e-8
    assert abs(float(np.mean(a["k_star"])) - 1.0) < 1e-5


def probe_G_matches_lie_dot(n: int = 16) -> None:
    """G_contact equals −⟨Σ_s, Σ_t⟩ for canal spheres."""
    x = discrete_circle(n)
    _, _, N, _ = frenet_TNB(x)
    k = np.full(n, 1.2)
    s, t = 0, 5
    d = x[t] - x[s]
    G = G_contact(k[s], k[t], N[s], N[t], d)
    Ss = lie_curvature_sphere(x[s], N[s], k[s])
    St = lie_curvature_sphere(x[t], N[t], k[t])
    G_lie = -lie_dot(Ss, St)
    err = abs(G - G_lie)
    print(f"G vs −⟨Σ,Σ⟩: G={G:.8f} lie={G_lie:.8f} err={err:.3e}")
    assert err < 1e-10


def probe_near_circles_barrier(beta: float = 4.0) -> None:
    """Fit residual rises as unlinked circles approach (N-half of TP)."""
    gaps = (1.0, 0.35, 0.12)
    Es = []
    for g in gaps:
        x, n0 = two_near_circles(n=12, gap=g)
        # slight out-of-plane so κ_B not identically structured
        th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
        x[:n0, 2] += 0.08 * np.sin(2 * th)
        k = best_fit_k(x, n0=n0, beta=beta)
        e = energy_joint(x, k, n0=n0, beta=beta, mu=1.0, lam=0.0)
        Es.append(e["E"])
        print(
            f"  gap={g:.2f} E={e['E']:.4e} fit={e['fit']:.4e} "
            f"geo={e['geo']:.4e}"
        )
    assert Es[0] < Es[1] < Es[2], "barrier should rise as gap shrinks"


# ---------------------------------------------------------------------------
# Flow
# ---------------------------------------------------------------------------


def fd_grad_x(
    x: np.ndarray,
    k: np.ndarray,
    *,
    n0: int = 0,
    beta: float = 4.0,
    mu: float = 1.0,
    lam: float = 0.0,
    h: float = 1e-6,
) -> np.ndarray:
    g = np.zeros_like(x)
    for i in range(len(x)):
        for a in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, a] += h
            xm[i, a] -= h
            Ep = energy_joint(xp, k, n0=n0, beta=beta, mu=mu, lam=lam)["E"]
            Em = energy_joint(xm, k, n0=n0, beta=beta, mu=mu, lam=lam)["E"]
            g[i, a] = (Ep - Em) / (2.0 * h)
    return g


def fd_grad_k(
    x: np.ndarray,
    k: np.ndarray,
    *,
    n0: int = 0,
    beta: float = 4.0,
    mu: float = 1.0,
    lam: float = 0.0,
    h: float = 1e-6,
) -> np.ndarray:
    g = np.zeros_like(k)
    for i in range(len(k)):
        kp, km = k.copy(), k.copy()
        kp[i] += h
        km[i] -= h
        Ep = energy_joint(x, kp, n0=n0, beta=beta, mu=mu, lam=lam)["E"]
        Em = energy_joint(x, km, n0=n0, beta=beta, mu=mu, lam=lam)["E"]
        g[i] = (Ep - Em) / (2.0 * h)
    return g


def grad_k_analytic(
    x: np.ndarray,
    k: np.ndarray,
    *,
    n0: int = 0,
    beta: float = 4.0,
    skip_adjacent: int = 1,
    mu: float = 1.0,
    lam: float = 0.0,
) -> np.ndarray:
    """∂E/∂k from residuals: fit (−2 s w (κ_N−k)) + contact (2 λ w̃ G ∂G/∂k)."""
    n = len(x)
    _, _, N, B = frenet_TNB(x, n0=n0)
    ell = edge_weights(x, n0)
    L = float(np.sum(ell))
    scale = L ** (beta - 4.0) if L > 1e-15 else 1.0
    g = np.zeros(n)
    for s in range(n):
        for t in range(n):
            if s == t or _ring_dist(s, t, n, n0) <= skip_adjacent:
                continue
            d = x[t] - x[s]
            d2 = float(np.dot(d, d))
            w = pair_weight(d2, ell[s], ell[t], beta)
            if w <= 0.0:
                continue
            kN, _kB = kappa_N_B(N[s], B[s], d, d2)
            g[s] += scale * w * (-2.0) * (kN - k[s])
            if lam != 0.0:
                wt = contact_weight(d2, ell[s], ell[t])
                G = G_contact(k[s], k[t], N[s], N[t], d)
                dG_dks = 0.5 * k[t] * d2 + float(np.dot(N[t], d))
                dG_dkt = 0.5 * k[s] * d2 - float(np.dot(N[s], d))
                g[s] += 2.0 * lam * wt * G * dG_dks
                g[t] += 2.0 * lam * wt * G * dG_dkt
    return g


def jacobian_k_analytic(
    x: np.ndarray,
    k: np.ndarray,
    *,
    n0: int = 0,
    beta: float = 4.0,
    skip_adjacent: int = 1,
    mu: float = 1.0,
    lam: float = 0.0,
    scale: float | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Analytic ∂r/∂k (m×n) in the same residual order as `stack_residuals`."""
    n = len(x)
    _, _, N, B = frenet_TNB(x, n0=n0)
    ell = edge_weights(x, n0)
    L = float(np.sum(ell))
    if scale is None:
        scale = L ** (beta - 4.0) if L > 1e-15 else 1.0
    rows: list[np.ndarray] = []
    rs: list[float] = []
    for s in range(n):
        for t in range(n):
            if s == t or _ring_dist(s, t, n, n0) <= skip_adjacent:
                continue
            d = x[t] - x[s]
            d2 = float(np.dot(d, d))
            w = pair_weight(d2, ell[s], ell[t], beta)
            if w <= 0.0:
                continue
            kN, kB = kappa_N_B(N[s], B[s], d, d2)
            sw = np.sqrt(max(scale * w, 0.0))
            # fit
            row = np.zeros(n)
            row[s] = -sw
            rows.append(row)
            rs.append(sw * (kN - k[s]))
            # geo (no k)
            rows.append(np.zeros(n))
            rs.append(sw * np.sqrt(mu) * kB)
            if lam != 0.0:
                wt = contact_weight(d2, ell[s], ell[t])
                cg = np.sqrt(max(lam * wt, 0.0))
                G = G_contact(k[s], k[t], N[s], N[t], d)
                row = np.zeros(n)
                row[s] = cg * (0.5 * k[t] * d2 + float(np.dot(N[t], d)))
                row[t] = cg * (0.5 * k[s] * d2 - float(np.dot(N[s], d)))
                rows.append(row)
                rs.append(cg * G)
    if not rows:
        return np.zeros(0), np.zeros((0, n))
    return np.asarray(rs), np.stack(rows, axis=0)


def run_flow(
    x0: np.ndarray,
    *,
    n0: int = 0,
    beta: float = 4.0,
    mu: float = 1.0,
    lam: float = 0.25,
    steps: int = 20,
    dt_x: float = 2e-3,
    dt_k: float = 5e-3,
    k_lo: float = 0.2,
    k_hi: float = 5.0,
    refit_every: int = 1,
) -> dict:
    x = x0.copy()
    k = best_fit_k(x, n0=n0, beta=beta)
    e0 = energy_joint(x, k, n0=n0, beta=beta, mu=mu, lam=lam)
    g0 = component_gap(x, n0) if n0 > 0 else float("nan")

    for s in range(steps):
        if refit_every > 0 and s % refit_every == 0:
            # Warm-start k toward k* then take contact-aware step.
            k = 0.5 * k + 0.5 * best_fit_k(x, n0=n0, beta=beta)

        def E_at(xx: np.ndarray, kk: np.ndarray) -> float:
            return energy_joint(xx, kk, n0=n0, beta=beta, mu=mu, lam=lam)["E"]

        E_cur = E_at(x, k)
        gk = grad_k_analytic(x, k, n0=n0, beta=beta, mu=mu, lam=lam)
        step_k = dt_k
        best_k = k
        E_best = E_cur
        for _ in range(8):
            trial_k = np.clip(k - step_k * gk, k_lo, k_hi)
            Et = E_at(x, trial_k)
            if Et < E_best:
                best_k = trial_k
                E_best = Et
                break
            step_k *= 0.5
        k = best_k

        gx = fd_grad_x(x, k, n0=n0, beta=beta, mu=mu, lam=lam)
        step_x = dt_x
        best_x = x
        E_cur = E_at(x, k)
        E_best = E_cur
        for _ in range(8):
            trial = x - step_x * gx
            trial -= np.mean(trial, axis=0, keepdims=True)
            Et = E_at(trial, k)
            if Et < E_best:
                best_x = trial
                E_best = Et
                break
            step_x *= 0.5
        x = best_x

    e1 = energy_joint(x, k, n0=n0, beta=beta, mu=mu, lam=lam)
    g1 = component_gap(x, n0) if n0 > 0 else float("nan")
    return {
        "x": x,
        "k": k,
        "E0": e0["E"],
        "E1": e1["E"],
        "parts0": e0,
        "parts1": e1,
        "gap0": g0,
        "gap1": g1,
    }


def probe_flow_opens_gap() -> None:
    x0, n0 = two_near_circles(n=10, gap=0.3)
    th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
    x0[:n0, 2] += 0.12 * np.sin(2 * th)
    r = run_flow(
        x0,
        n0=n0,
        beta=4.0,
        mu=1.0,
        lam=0.0,  # pure TP-Lie (fit+geo); contact optional
        steps=25,
        dt_x=3e-3,
        dt_k=8e-3,
    )
    print(
        f"flow (lam=0): gap {r['gap0']:.4f}->{r['gap1']:.4f}  "
        f"E {r['E0']:.4e}->{r['E1']:.4e}  "
        f"fit {r['parts0']['fit']:.3e}->{r['parts1']['fit']:.3e}"
    )
    assert r["gap1"] > r["gap0"]
    assert r["E1"] < r["E0"]


def probe_flow_with_contact() -> None:
    x0, n0 = two_near_circles(n=10, gap=0.28)
    th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
    x0[:n0, 2] += 0.1 * np.sin(2 * th)
    r = run_flow(
        x0,
        n0=n0,
        beta=4.0,
        mu=1.0,
        lam=0.35,
        steps=20,
        dt_x=2.5e-3,
        dt_k=6e-3,
    )
    print(
        f"flow (lam>0): gap {r['gap0']:.4f}->{r['gap1']:.4f}  "
        f"E {r['E0']:.4e}->{r['E1']:.4e}  "
        f"contact {r['parts0']['contact']:.3e}->{r['parts1']['contact']:.3e}"
    )
    assert r["E1"] < r["E0"]
    assert r["gap1"] > r["gap0"] * 0.95


def hopf_link(n: int = 16) -> tuple[np.ndarray, int]:
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    a = np.stack([np.cos(th), np.sin(th), np.zeros(n)], axis=1)
    b = np.stack([1.0 + np.cos(th), np.zeros(n), np.sin(th)], axis=1)
    return np.vstack([a, b]), n


def probe_hopf_flow() -> None:
    x0, n0 = hopf_link(n=14)
    r = run_flow(
        x0,
        n0=n0,
        beta=4.0,
        mu=1.0,
        lam=0.2,
        steps=15,
        dt_x=1.5e-3,
        dt_k=5e-3,
    )
    print(
        f"Hopf flow: gap {r['gap0']:.4f}->{r['gap1']:.4f}  "
        f"E {r['E0']:.4e}->{r['E1']:.4e}"
    )
    assert r["E1"] < r["E0"]
    # Linked: gap should not explode to unlinked scale.
    assert r["gap1"] < 2.5


# ---------------------------------------------------------------------------
# Residual stack → LM / JᵀJ
# ---------------------------------------------------------------------------


def pack_state(x: np.ndarray, k: np.ndarray) -> np.ndarray:
    return np.concatenate([x.reshape(-1), k])


def unpack_state(u: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray]:
    x = u[: 3 * n].reshape(n, 3).copy()
    k = u[3 * n :].copy()
    return x, k


def stack_residuals(
    x: np.ndarray,
    k: np.ndarray,
    *,
    n0: int = 0,
    beta: float = 4.0,
    skip_adjacent: int = 1,
    mu: float = 1.0,
    lam: float = 0.0,
    scale: float | None = None,
) -> np.ndarray:
    """Weighted residuals with E = ||r||² (lagged `scale` optional)."""
    n = len(x)
    _, _, N, B = frenet_TNB(x, n0=n0)
    ell = edge_weights(x, n0)
    L = float(np.sum(ell))
    if scale is None:
        scale = L ** (beta - 4.0) if L > 1e-15 else 1.0
    rs: list[float] = []
    for s in range(n):
        for t in range(n):
            if s == t or _ring_dist(s, t, n, n0) <= skip_adjacent:
                continue
            d = x[t] - x[s]
            d2 = float(np.dot(d, d))
            w = pair_weight(d2, ell[s], ell[t], beta)
            if w <= 0.0:
                continue
            kN, kB = kappa_N_B(N[s], B[s], d, d2)
            sw = np.sqrt(max(scale * w, 0.0))
            rs.append(sw * (kN - k[s]))
            rs.append(sw * np.sqrt(mu) * kB)
            if lam != 0.0:
                wt = contact_weight(d2, ell[s], ell[t])
                G = G_contact(k[s], k[t], N[s], N[t], d)
                rs.append(np.sqrt(max(lam * wt, 0.0)) * G)
    return np.asarray(rs, dtype=float)


def residual_energy(
    x: np.ndarray,
    k: np.ndarray,
    *,
    n0: int = 0,
    beta: float = 4.0,
    skip_adjacent: int = 1,
    mu: float = 1.0,
    lam: float = 0.0,
) -> float:
    r = stack_residuals(
        x, k, n0=n0, beta=beta, skip_adjacent=skip_adjacent, mu=mu, lam=lam
    )
    return float(np.dot(r, r))


def fd_jacobian(
    x: np.ndarray,
    k: np.ndarray,
    *,
    n0: int = 0,
    beta: float = 4.0,
    skip_adjacent: int = 1,
    mu: float = 1.0,
    lam: float = 0.0,
    h: float = 1e-6,
    analytic_k: bool = True,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Jacobian of residual stack; FD on x, analytic ∂r/∂k when `analytic_k`."""
    n = len(x)
    ell = edge_weights(x, n0)
    L = float(np.sum(ell))
    scale = L ** (beta - 4.0) if L > 1e-15 else 1.0
    r0 = stack_residuals(
        x,
        k,
        n0=n0,
        beta=beta,
        skip_adjacent=skip_adjacent,
        mu=mu,
        lam=lam,
        scale=scale,
    )
    nd = 4 * n
    J = np.zeros((len(r0), nd))
    u0 = pack_state(x, k)
    # Position columns: FD
    for j in range(3 * n):
        up = u0.copy()
        um = u0.copy()
        up[j] += h
        um[j] -= h
        xp, kp = unpack_state(up, n)
        xm, km = unpack_state(um, n)
        rp = stack_residuals(
            xp,
            kp,
            n0=n0,
            beta=beta,
            skip_adjacent=skip_adjacent,
            mu=mu,
            lam=lam,
            scale=scale,
        )
        rm = stack_residuals(
            xm,
            km,
            n0=n0,
            beta=beta,
            skip_adjacent=skip_adjacent,
            mu=mu,
            lam=lam,
            scale=scale,
        )
        m_use = min(len(r0), len(rp), len(rm))
        J[:m_use, j] = (rp[:m_use] - rm[:m_use]) / (2.0 * h)
    if analytic_k:
        _rk, Jk = jacobian_k_analytic(
            x,
            k,
            n0=n0,
            beta=beta,
            skip_adjacent=skip_adjacent,
            mu=mu,
            lam=lam,
            scale=scale,
        )
        m_use = min(len(r0), Jk.shape[0])
        J[:m_use, 3 * n :] = Jk[:m_use, :]
    else:
        for j in range(3 * n, nd):
            up = u0.copy()
            um = u0.copy()
            up[j] += h
            um[j] -= h
            xp, kp = unpack_state(up, n)
            xm, km = unpack_state(um, n)
            rp = stack_residuals(
                xp,
                kp,
                n0=n0,
                beta=beta,
                skip_adjacent=skip_adjacent,
                mu=mu,
                lam=lam,
                scale=scale,
            )
            rm = stack_residuals(
                xm,
                km,
                n0=n0,
                beta=beta,
                skip_adjacent=skip_adjacent,
                mu=mu,
                lam=lam,
                scale=scale,
            )
            m_use = min(len(r0), len(rp), len(rm))
            J[:m_use, j] = (rp[:m_use] - rm[:m_use]) / (2.0 * h)
    return r0, J, scale


# ---------------------------------------------------------------------------
# Barnes–Hut energy gather (Euclidean point tree; fit/geo monopole at COM)
# ---------------------------------------------------------------------------


def _bh_build_median(x: np.ndarray, ids: np.ndarray, depth: int = 0):
    """Tiny median-split AABB tree: node = (lo, hi, ids, left, right)."""
    pts = x[ids]
    lo = pts.min(axis=0)
    hi = pts.max(axis=0)
    if len(ids) <= 1 or depth > 12:
        return {"lo": lo, "hi": hi, "ids": ids, "left": None, "right": None}
    axis = int(np.argmax(hi - lo))
    order = np.argsort(pts[:, axis])
    mid = len(ids) // 2
    left_ids = ids[order[:mid]]
    right_ids = ids[order[mid:]]
    if len(left_ids) == 0 or len(right_ids) == 0:
        return {"lo": lo, "hi": hi, "ids": ids, "left": None, "right": None}
    return {
        "lo": lo,
        "hi": hi,
        "ids": ids,
        "left": _bh_build_median(x, left_ids, depth + 1),
        "right": _bh_build_median(x, right_ids, depth + 1),
    }


def _bh_open(node, query: np.ndarray, bh_eps: float) -> bool:
    if bh_eps <= 0.0 or node["left"] is None:
        return False
    de = node["hi"] - node["lo"]
    size = float(np.linalg.norm(de))
    com = 0.5 * (node["lo"] + node["hi"])
    dist = float(np.linalg.norm(com - query))
    return size < bh_eps * max(dist, 1e-15)


def energy_bh(
    x: np.ndarray,
    k: np.ndarray,
    *,
    n0: int = 0,
    beta: float = 4.0,
    skip_adjacent: int = 1,
    mu: float = 1.0,
    lam: float = 0.0,
    bh_eps: float = 0.0,
) -> dict[str, float]:
    """BH gather of fit+geo (+ dense contact). `bh_eps<=0` → dense exact."""
    if bh_eps <= 0.0:
        return energy_joint(
            x, k, n0=n0, beta=beta, skip_adjacent=skip_adjacent, mu=mu, lam=lam
        )
    n = len(x)
    _, _, N, B = frenet_TNB(x, n0=n0)
    ell = edge_weights(x, n0)
    L = float(np.sum(ell))
    scale = L ** (beta - 4.0) if L > 1e-15 else 1.0
    root = _bh_build_median(x, np.arange(n))
    fit = 0.0
    geo = 0.0
    contact = 0.0

    def accum_partner(s: int, xt: np.ndarray, wt: float, kt: float, Nt: np.ndarray):
        nonlocal fit, geo, contact
        d = xt - x[s]
        d2 = float(np.dot(d, d))
        w = pair_weight(d2, ell[s], wt, beta)
        if w <= 0.0:
            return
        kN, kB = kappa_N_B(N[s], B[s], d, d2)
        fit += w * (kN - k[s]) ** 2
        geo += w * kB * kB
        if lam != 0.0:
            wtc = contact_weight(d2, ell[s], wt)
            G = G_contact(k[s], kt, N[s], Nt, d)
            contact += wtc * G * G

    def walk(s: int, node):
        if _bh_open(node, x[s], bh_eps):
            ids = node["ids"]
            M = float(np.sum(ell[ids]))
            if M <= 0.0:
                return
            com = np.sum(ell[ids, None] * x[ids], axis=0) / M
            k_mean = float(np.sum(ell[ids] * k[ids]) / M)
            N_mean = np.sum(ell[ids, None] * N[ids], axis=0)
            nn = float(np.linalg.norm(N_mean))
            if nn > 1e-15:
                N_mean /= nn
            accum_partner(s, com, M, k_mean, N_mean)
            return
        if node["left"] is None:
            for t in node["ids"]:
                t = int(t)
                if t == s or _ring_dist(s, t, n, n0) <= skip_adjacent:
                    continue
                accum_partner(s, x[t], ell[t], k[t], N[t])
            return
        walk(s, node["left"])
        walk(s, node["right"])

    for s in range(n):
        walk(s, root)

    E = scale * (fit + mu * geo) + lam * contact
    return {"E": E, "fit": fit, "geo": geo, "contact": contact, "scale": scale}


def lm_step(
    x: np.ndarray,
    k: np.ndarray,
    *,
    n0: int = 0,
    beta: float = 4.0,
    skip_adjacent: int = 1,
    mu: float = 1.0,
    lam: float = 0.0,
    lm_lambda: float = 1e-2,
    k_lo: float = 0.2,
    k_hi: float = 5.0,
    h: float = 1e-6,
) -> dict:
    """One damped Gauss–Newton step on (x,k) with Armijo on the LM direction."""
    n = len(x)
    E0 = energy_joint(x, k, n0=n0, beta=beta, skip_adjacent=skip_adjacent, mu=mu, lam=lam)[
        "E"
    ]
    r, J, _ = fd_jacobian(
        x,
        k,
        n0=n0,
        beta=beta,
        skip_adjacent=skip_adjacent,
        mu=mu,
        lam=lam,
        h=h,
    )
    JTJ = J.T @ J
    # Relative damping on the diagonal (Levenberg).
    diag = np.diag(JTJ).copy()
    damp = lm_lambda * np.maximum(diag, 1e-8)
    JTJ = JTJ + np.diag(damp)
    rhs = -(J.T @ r)
    try:
        delta = np.linalg.solve(JTJ, rhs)
    except np.linalg.LinAlgError:
        delta = np.linalg.lstsq(JTJ, rhs, rcond=None)[0]

    u0 = pack_state(x, k)
    best_x, best_k = x.copy(), k.copy()
    E_best = E0
    alpha = 1.0
    accepted = False
    for _ in range(10):
        u1 = u0 + alpha * delta
        x1, k1 = unpack_state(u1, n)
        x1 -= np.mean(x1, axis=0, keepdims=True)
        k1 = np.clip(k1, k_lo, k_hi)
        E1 = energy_joint(
            x1, k1, n0=n0, beta=beta, skip_adjacent=skip_adjacent, mu=mu, lam=lam
        )["E"]
        if E1 < E_best:
            best_x, best_k = x1, k1
            E_best = E1
            accepted = True
            break
        alpha *= 0.5

    return {
        "x": best_x,
        "k": best_k,
        "E0": E0,
        "E1": E_best,
        "accepted": accepted,
        "alpha": alpha if accepted else 0.0,
        "ndof": 4 * n,
        "nres": len(r),
    }


def run_lm_flow(
    x0: np.ndarray,
    *,
    n0: int = 0,
    beta: float = 4.0,
    mu: float = 1.0,
    lam: float = 0.0,
    steps: int = 8,
    lm_lambda: float = 1e-2,
    k_lo: float = 0.2,
    k_hi: float = 5.0,
    refit_every: int = 1,
) -> dict:
    x = x0.copy()
    k = best_fit_k(x, n0=n0, beta=beta)
    e0 = energy_joint(x, k, n0=n0, beta=beta, mu=mu, lam=lam)
    g0 = component_gap(x, n0) if n0 > 0 else float("nan")
    accepts = 0
    for s in range(steps):
        if refit_every > 0 and s % refit_every == 0:
            k = 0.5 * k + 0.5 * best_fit_k(x, n0=n0, beta=beta)
        step = lm_step(
            x,
            k,
            n0=n0,
            beta=beta,
            mu=mu,
            lam=lam,
            lm_lambda=lm_lambda,
            k_lo=k_lo,
            k_hi=k_hi,
        )
        x, k = step["x"], step["k"]
        if step["accepted"]:
            accepts += 1
    e1 = energy_joint(x, k, n0=n0, beta=beta, mu=mu, lam=lam)
    g1 = component_gap(x, n0) if n0 > 0 else float("nan")
    return {
        "x": x,
        "k": k,
        "E0": e0["E"],
        "E1": e1["E"],
        "parts0": e0,
        "parts1": e1,
        "gap0": g0,
        "gap1": g1,
        "accepts": accepts,
        "steps": steps,
    }


def probe_grad_k_matches_fd(beta: float = 4.0) -> None:
    x, n0 = two_near_circles(n=8, gap=0.35)
    th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
    x[:n0, 2] += 0.1 * np.sin(2 * th)
    # Offset from k* so ∂E/∂k is not ~0 (FD noise floor).
    k = best_fit_k(x, n0=n0, beta=beta) + 0.35
    for lam in (0.0, 0.3):
        ga = grad_k_analytic(x, k, n0=n0, beta=beta, mu=1.0, lam=lam)
        gf = fd_grad_k(x, k, n0=n0, beta=beta, mu=1.0, lam=lam)
        err = float(np.linalg.norm(ga - gf) / max(np.linalg.norm(gf), 1e-15))
        print(f"grad_k analytic vs FD (lam={lam}): rel={err:.3e}")
        assert err < 1e-5
    # At k*, fit stationarity ⇒ analytic ≈ 0.
    k_star = best_fit_k(x, n0=n0, beta=beta)
    g0 = grad_k_analytic(x, k_star, n0=n0, beta=beta, mu=1.0, lam=0.0)
    print(f"grad_k at k*: |g|={float(np.linalg.norm(g0)):.3e}")
    assert float(np.linalg.norm(g0)) < 1e-10


def probe_jacobian_k_matches_fd(beta: float = 4.0) -> None:
    x, n0 = two_near_circles(n=6, gap=0.4)
    th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
    x[:n0, 2] += 0.08 * np.sin(2 * th)
    k = best_fit_k(x, n0=n0, beta=beta)
    lam = 0.25
    r0, J_fd, scale = fd_jacobian(
        x, k, n0=n0, beta=beta, mu=1.0, lam=lam, analytic_k=False
    )
    _r, Jk = jacobian_k_analytic(
        x, k, n0=n0, beta=beta, mu=1.0, lam=lam, scale=scale
    )
    n = len(x)
    Jk_fd = J_fd[:, 3 * n :]
    m = min(Jk.shape[0], Jk_fd.shape[0])
    err = float(
        np.linalg.norm(Jk[:m] - Jk_fd[:m])
        / max(np.linalg.norm(Jk_fd[:m]), 1e-15)
    )
    print(f"∂r/∂k analytic vs FD: rel={err:.3e}  m={m}")
    assert err < 1e-5
    # 2 J_k^T r ≈ ∂E/∂k
    g_from_J = 2.0 * (Jk[:m].T @ r0[:m])
    g_e = grad_k_analytic(x, k, n0=n0, beta=beta, mu=1.0, lam=lam)
    err2 = float(np.linalg.norm(g_from_J - g_e) / max(np.linalg.norm(g_e), 1e-15))
    print(f"2 J_k^T r vs ∂E/∂k: rel={err2:.3e}")
    assert err2 < 1e-6


def probe_bh_eps_zero_matches_dense(beta: float = 4.0) -> None:
    x, n0 = two_near_circles(n=10, gap=0.3)
    th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
    x[:n0, 2] += 0.1 * np.sin(2 * th)
    k = best_fit_k(x, n0=n0, beta=beta)
    dense = energy_joint(x, k, n0=n0, beta=beta, mu=1.0, lam=0.2)
    bh0 = energy_bh(x, k, n0=n0, beta=beta, mu=1.0, lam=0.2, bh_eps=0.0)
    rel = abs(dense["E"] - bh0["E"]) / max(dense["E"], 1e-15)
    print(f"BH bh_eps=0 vs dense: rel={rel:.3e}")
    assert rel < 1e-14
    bh = energy_bh(x, k, n0=n0, beta=beta, mu=1.0, lam=0.0, bh_eps=0.5)
    rel_far = abs(bh["E"] - dense["E"]) / max(dense["E"], 1e-15)
    print(
        f"BH bh_eps=0.5 vs dense (lam=0): E_bh={bh['E']:.4e} "
        f"E_dense={dense['E']:.4e} rel={rel_far:.3e}"
    )
    assert rel_far < 0.35  # coarse monopole; ballpark only


def probe_residual_matches_energy(beta: float = 4.0) -> None:
    x, n0 = two_near_circles(n=8, gap=0.35)
    th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
    x[:n0, 2] += 0.1 * np.sin(2 * th)
    k = best_fit_k(x, n0=n0, beta=beta)
    for lam in (0.0, 0.25):
        E = energy_joint(x, k, n0=n0, beta=beta, mu=1.0, lam=lam)["E"]
        Er = residual_energy(x, k, n0=n0, beta=beta, mu=1.0, lam=lam)
        rel = abs(E - Er) / max(E, 1e-15)
        print(f"residual≡E (lam={lam}): E={E:.6e} ||r||²={Er:.6e} rel={rel:.3e}")
        assert rel < 1e-10


def probe_lm_circle_fixed() -> None:
    x = discrete_circle(16)
    k = np.ones(16)
    step = lm_step(x, k, n0=0, beta=4.0, mu=1.0, lam=1.0, lm_lambda=1e-2)
    dx = float(np.linalg.norm(step["x"] - x))
    dk = float(np.linalg.norm(step["k"] - k))
    print(
        f"LM circle fixed: E0={step['E0']:.3e} E1={step['E1']:.3e} "
        f"|dx|={dx:.3e} |dk|={dk:.3e}"
    )
    assert step["E0"] < 1e-8
    assert step["E1"] <= step["E0"] + 1e-12
    assert dx < 1e-5
    assert dk < 1e-5


def probe_lm_opens_gap() -> None:
    x0, n0 = two_near_circles(n=10, gap=0.3)
    th = np.linspace(0, 2 * np.pi, n0, endpoint=False)
    x0[:n0, 2] += 0.12 * np.sin(2 * th)
    r_lm = run_lm_flow(
        x0, n0=n0, beta=4.0, mu=1.0, lam=0.0, steps=6, lm_lambda=5e-2
    )
    r_gd = run_flow(
        x0,
        n0=n0,
        beta=4.0,
        mu=1.0,
        lam=0.0,
        steps=6,
        dt_x=3e-3,
        dt_k=8e-3,
    )
    print(
        f"LM vs GD (6 steps): "
        f"LM E {r_lm['E0']:.4e}->{r_lm['E1']:.4e} gap {r_lm['gap0']:.4f}->{r_lm['gap1']:.4f}; "
        f"GD E {r_gd['E0']:.4e}->{r_gd['E1']:.4e} gap {r_gd['gap0']:.4f}->{r_gd['gap1']:.4f}"
    )
    assert r_lm["E1"] < r_lm["E0"]
    assert r_lm["gap1"] > r_lm["gap0"]
    # LM should beat plain Armijo GD on energy drop in the same step budget.
    assert r_lm["E1"] <= r_gd["E1"] * 1.05


def probe_lm_hopf() -> None:
    x0, n0 = hopf_link(n=12)
    r = run_lm_flow(
        x0, n0=n0, beta=4.0, mu=1.0, lam=0.2, steps=5, lm_lambda=8e-2
    )
    print(
        f"LM Hopf: gap {r['gap0']:.4f}->{r['gap1']:.4f}  "
        f"E {r['E0']:.4e}->{r['E1']:.4e}  accepts={r['accepts']}/{r['steps']}"
    )
    assert r["E1"] < r["E0"]
    assert r["gap1"] < 2.5
    assert r["accepts"] >= 1


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--flow", action="store_true")
    ap.add_argument("--lm", action="store_true")
    ap.add_argument("--beta", type=float, default=4.0)
    args = ap.parse_args()
    if not args.probes and not args.flow and not args.lm:
        args.probes = True
        args.flow = True
        args.lm = True

    if args.probes:
        print("--- probes ---")
        probe_G_matches_lie_dot()
        probe_circle_zero(beta=args.beta)
        probe_tp_identity(beta=args.beta)
        print("near-circles barrier:")
        probe_near_circles_barrier(beta=args.beta)
        print("probes OK")

    if args.flow:
        print("--- flow ---")
        probe_flow_opens_gap()
        probe_flow_with_contact()
        probe_hopf_flow()
        print("flow OK")

    if args.lm:
        print("--- lm ---")
        probe_residual_matches_energy(beta=args.beta)
        probe_grad_k_matches_fd(beta=args.beta)
        probe_jacobian_k_matches_fd(beta=args.beta)
        probe_bh_eps_zero_matches_dense(beta=args.beta)
        probe_lm_circle_fixed()
        probe_lm_opens_gap()
        probe_lm_hopf()
        print("lm OK")


if __name__ == "__main__":
    main()
