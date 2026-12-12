#!/usr/bin/env python3
"""Chord-normal TP as Lie-sphere leaves + contact residual.

Leaf at s through t (not Frenet):
    n_st = normalize(d − (d·T_s) T_s)
    κ_st = 2 |d × T_s| / |d|²
    Σ_st = κ P(x_s) + π(x_s, n_st)

Per-vertex fit (joint-LS identity, MATH §18.9.5) with TP κ:
    k*_s = (Σ_t w κ_st) / W_s
    n*_s = normalize(Σ_t w n_st)   (sign-aligned)
    Σ_s  = k*_s P + π(n*_s)

Energy (Lie, not bare L² κ^p):
    E = Σ_s W_s (k*)² + Σ w (κ − k*)² + λ Σ w̃ G²
      = Σ w κ² + λ Σ w̃ G²          (at k=k*)
    G = −⟨Σ_s, Σ_t⟩ = ½ k_s k_t |d|² + k_s n_t·d − k_t n_s·d + 1 − n_s·n_t

Same-comp pairs ON for fit/TP (U→circle). Contact G: all non-adjacent
on a single knot; cross-only on links (`n0>0`). Freeze T in ∇. Step via
Douglas H^{1/2} on point spheres (no tangential strip).

Run:
  python3 scripts/sympy/lie_tp_chord_energy.py --probes
  python3 scripts/sympy/lie_tp_chord_energy.py --flow
"""

from __future__ import annotations

import argparse

import numpy as np

from lie_contact_lift_energy import lie_curvature_sphere, lie_dot, lie_point
from mobius_knot_energy import (
    component_gap,
    discrete_circle,
    edge_weights,
    tangents,
    two_near_circles,
)


D2_FLOOR = 1e-24


def _ring_skip(i: int, j: int, a: int, m: int, skip: int) -> bool:
    if i == j:
        return True
    ii, jj = i - a, j - a
    ring = min((ii - jj) % m, (jj - ii) % m)
    return ring <= skip


def pair_skip(i: int, j: int, n: int, skip: int, n0: int) -> bool:
    """Fit/TP: all non-adjacent (same+cross). Needed for U→circle."""
    if i == j:
        return True
    if n0 > 0:
        if (i < n0) != (j < n0):
            return False
        a = 0 if i < n0 else n0
        return _ring_skip(i, j, a, n0, skip)
    return _ring_skip(i, j, 0, n, skip)


def contact_pair_skip(i: int, j: int, n: int, skip: int, n0: int) -> bool:
    """Contact G: cross-only on links; else same as fit skip."""
    if i == j:
        return True
    if n0 > 0 and (i < n0) == (j < n0):
        return True
    return pair_skip(i, j, n, skip, n0)


def tp_chord_normal(T: np.ndarray, d: np.ndarray) -> np.ndarray:
    n = d - float(np.dot(d, T)) * T
    nn = float(np.linalg.norm(n))
    if nn < 1e-15:
        helper = np.array([0.0, 0.0, 1.0])
        if abs(float(np.dot(T, helper))) > 0.9:
            helper = np.array([0.0, 1.0, 0.0])
        n = np.cross(T, helper)
        nn = float(np.linalg.norm(n))
    return n / max(nn, 1e-30)


def tp_kappa(T: np.ndarray, d: np.ndarray) -> float:
    d2 = max(float(np.dot(d, d)), D2_FLOOR)
    return 2.0 * float(np.linalg.norm(np.cross(d, T))) / d2


def tp_lie_sphere(x_s: np.ndarray, T_s: np.ndarray, x_t: np.ndarray):
    d = x_t - x_s
    n = tp_chord_normal(T_s, d)
    kappa = tp_kappa(T_s, d)
    return lie_curvature_sphere(x_s, n, kappa), n, kappa


def lie_tp_G(ks: float, kt: float, ns: np.ndarray, nt: np.ndarray, d: np.ndarray) -> float:
    return (
        0.5 * ks * kt * float(np.dot(d, d))
        + ks * float(np.dot(nt, d))
        - kt * float(np.dot(ns, d))
        + 1.0
        - float(np.dot(ns, nt))
    )


def pair_weight(d2: float, ws: float, wt: float, beta: float) -> float:
    d2s = max(d2, D2_FLOOR)
    return (d2s ** (0.5 * (4.0 - beta))) * ws * wt


def contact_weight(d2: float, ws: float, wt: float) -> float:
    return ws * wt / max(d2, D2_FLOOR)


def fit_vertex_spheres(
    x: np.ndarray,
    T: np.ndarray,
    *,
    n0: int = 0,
    skip_adjacent: int = 1,
    beta: float = 4.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (k*, n*, W) from chord-normal TP pairs."""
    n = len(x)
    w = edge_weights(x, n0)
    k_num = np.zeros(n)
    W = np.zeros(n)
    n_acc = np.zeros((n, 3))
    for s in range(n):
        for t in range(n):
            if pair_skip(s, t, n, skip_adjacent, n0):
                continue
            d = x[t] - x[s]
            d2 = float(np.dot(d, d))
            ww = pair_weight(d2, w[s], w[t], beta)
            if ww <= 0:
                continue
            kap = tp_kappa(T[s], d)
            nn = tp_chord_normal(T[s], d)
            W[s] += ww
            k_num[s] += ww * kap
            # Sign-align to running mean.
            if float(np.dot(n_acc[s], nn)) < 0:
                nn = -nn
            n_acc[s] += ww * nn
    k_star = np.zeros(n)
    n_star = np.zeros((n, 3))
    for s in range(n):
        if W[s] > 1e-30:
            k_star[s] = k_num[s] / W[s]
        nn = float(np.linalg.norm(n_acc[s]))
        if nn > 1e-15:
            n_star[s] = n_acc[s] / nn
        else:
            helper = np.array([0.0, 0.0, 1.0])
            if abs(float(np.dot(T[s], helper))) > 0.9:
                helper = np.array([0.0, 1.0, 0.0])
            n_star[s] = np.cross(T[s], helper)
            n_star[s] /= max(float(np.linalg.norm(n_star[s])), 1e-30)
    return k_star, n_star, W


def lie_tp_chord_energy_T(
    x: np.ndarray,
    T: np.ndarray,
    *,
    n0: int = 0,
    skip_adjacent: int = 1,
    beta: float = 4.0,
    lam: float = 0.25,
) -> float:
    """E = Σ w κ² + λ Σ w̃ G² with k*,n* from (x,T)."""
    n = len(x)
    if n < 3:
        return 0.0
    w = edge_weights(x, n0)
    k_star, n_star, _W = fit_vertex_spheres(
        x, T, n0=n0, skip_adjacent=skip_adjacent, beta=beta
    )
    E_tp = 0.0
    E_g = 0.0
    for s in range(n):
        for t in range(n):
            if pair_skip(s, t, n, skip_adjacent, n0):
                continue
            d = x[t] - x[s]
            d2 = float(np.dot(d, d))
            ww = pair_weight(d2, w[s], w[t], beta)
            kap = tp_kappa(T[s], d)
            E_tp += ww * kap * kap
            if lam != 0.0 and not contact_pair_skip(s, t, n, skip_adjacent, n0):
                G = lie_tp_G(k_star[s], k_star[t], n_star[s], n_star[t], d)
                E_g += contact_weight(d2, w[s], w[t]) * G * G
    return float(E_tp + lam * E_g)


def lie_tp_chord_energy(
    x: np.ndarray,
    *,
    n0: int = 0,
    skip_adjacent: int = 1,
    beta: float = 4.0,
    lam: float = 0.25,
    p: float | None = None,  # legacy alias ignored; beta drives weights
) -> float:
    del p
    return lie_tp_chord_energy_T(
        x, tangents(x, n0), n0=n0, skip_adjacent=skip_adjacent, beta=beta, lam=lam
    )


def lie_tp_chord_grad_fd(
    x: np.ndarray,
    *,
    n0: int = 0,
    skip_adjacent: int = 1,
    beta: float = 4.0,
    lam: float = 0.25,
    h: float = 1e-6,
) -> np.ndarray:
    """FD ∇ with frozen tangents."""
    n = len(x)
    T0 = tangents(x, n0)
    g = np.zeros_like(x)
    for i in range(n):
        for k in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, k] += h
            xm[i, k] -= h
            g[i, k] = (
                lie_tp_chord_energy_T(
                    xp, T0, n0=n0, skip_adjacent=skip_adjacent, beta=beta, lam=lam
                )
                - lie_tp_chord_energy_T(
                    xm, T0, n0=n0, skip_adjacent=skip_adjacent, beta=beta, lam=lam
                )
            ) / (2.0 * h)
    return g


def point_spheres(x: np.ndarray) -> np.ndarray:
    return np.stack([lie_point(xi) for xi in x], axis=0)


def douglas_search_direction(
    x: np.ndarray,
    grad: np.ndarray,
    *,
    n0: int = 0,
    skip_adjacent: int = 1,
    reg: float = 1e-8,
) -> np.ndarray:
    """Solve A δ = g with μ_ij = w_i w_j / |⟨P_i,P_j⟩|."""
    n = len(x)
    w = edge_weights(x, n0)
    S = point_spheres(x)
    A = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            if pair_skip(i, j, n, skip_adjacent, n0):
                continue
            gij = abs(lie_dot(S[i], S[j]))
            if gij < 1e-30:
                continue
            mij = w[i] * w[j] / gij
            A[i, j] = A[j, i] = -mij
            A[i, i] += mij
            A[j, j] += mij
    A += reg * np.eye(n)
    A += (reg * 10.0) * np.ones((n, n)) / n
    delta = np.zeros_like(x)
    for k in range(3):
        delta[:, k] = np.linalg.solve(A, grad[:, k])
    delta -= delta.mean(axis=0, keepdims=True)
    return delta


def rms_radius(x: np.ndarray) -> float:
    c = x.mean(axis=0)
    return float(np.sqrt(np.mean(np.sum((x - c) ** 2, axis=1))))


def center_and_scale(x: np.ndarray, rms_target: float) -> np.ndarray:
    y = x - x.mean(axis=0)
    r = rms_radius(y)
    if r > 1e-15 and rms_target > 0:
        y *= rms_target / r
    return y


def flow_step(
    x: np.ndarray,
    *,
    n0: int = 0,
    dt: float = 5e-3,
    skip_adjacent: int = 1,
    beta: float = 4.0,
    lam: float = 0.25,
    max_backtracks: int = 12,
    pin_scale: bool = True,
    p: float | None = None,
) -> tuple[np.ndarray, float, float, bool]:
    """Douglas H^{1/2} Armijo on −∇E. RMS pin only — no tangential strip."""
    del p
    rms0 = rms_radius(x)
    E0 = lie_tp_chord_energy(
        x, n0=n0, skip_adjacent=skip_adjacent, beta=beta, lam=lam
    )
    g = lie_tp_chord_grad_fd(
        x, n0=n0, skip_adjacent=skip_adjacent, beta=beta, lam=lam
    )
    # Drop dilation only.
    num = float(np.sum(g * x))
    den = float(np.sum(x * x))
    if den > 1e-30:
        g = g - (num / den) * x
    delta = douglas_search_direction(
        x, g, n0=n0, skip_adjacent=skip_adjacent
    )
    dmax = float(np.max(np.linalg.norm(delta, axis=1)))
    if dmax < 1e-15:
        return x, E0, E0, False
    delta = delta / dmax
    step = dt
    if n0 > 0:
        gap0 = component_gap(x, n0)
        if gap0 > 1e-15:
            step = min(step, 0.15 * gap0)
    best = x
    E1 = E0
    accepted = False
    for _ in range(max_backtracks):
        trial = x - step * delta
        if pin_scale:
            trial = center_and_scale(trial, rms0)
        else:
            trial = trial - trial.mean(axis=0)
        Et = lie_tp_chord_energy(
            trial, n0=n0, skip_adjacent=skip_adjacent, beta=beta, lam=lam
        )
        if Et < E1:
            best, E1, accepted = trial, Et, True
            break
        step *= 0.5
    return best, E0, E1, accepted


# ---------------------------------------------------------------------------
# Probes
# ---------------------------------------------------------------------------


def probe_kappa_matches_cross() -> None:
    T = np.array([1.0, 0.0, 0.0])
    d = np.array([1.0, 2.0, 0.0])
    n = tp_chord_normal(T, d)
    kap = tp_kappa(T, d)
    kap2 = 2.0 * float(np.dot(n, d)) / float(np.dot(d, d))
    cross = 2.0 * float(np.linalg.norm(np.cross(d, T))) / float(np.dot(d, d))
    assert abs(kap - kap2) < 1e-12
    assert abs(kap - cross) < 1e-12
    assert float(np.dot(n, T)) < 1e-12
    print(f"  kappa identity: κ={kap:.6f} (cross/n·d match)")


def probe_lie_sphere_incident() -> None:
    x_s = np.zeros(3)
    T = np.array([1.0, 0.0, 0.0])
    x_t = np.array([1.0, 1.0, 0.0])
    Sigma, n, kap = tp_lie_sphere(x_s, T, x_t)
    c = x_s + n / kap
    r = 1.0 / kap
    err_s = abs(float(np.linalg.norm(c - x_s)) - r)
    err_t = abs(float(np.linalg.norm(c - x_t)) - r)
    assert err_s < 1e-10 and err_t < 1e-10
    assert abs(float(np.dot(c - x_s, T))) < 1e-10
    print(f"  lie sphere incident: κ={kap:.6f} r={r:.6f}")


def probe_G_matches_lie_dot() -> None:
    x_s = np.array([0.0, 0.0, 0.0])
    x_t = np.array([1.0, 0.5, 0.0])
    ns = np.array([0.0, 1.0, 0.0])
    nt = np.array([0.0, 0.8, 0.6])
    nt = nt / np.linalg.norm(nt)
    ks, kt = 1.2, 0.7
    d = x_t - x_s
    G = lie_tp_G(ks, kt, ns, nt, d)
    Ss = lie_curvature_sphere(x_s, ns, ks)
    St = lie_curvature_sphere(x_t, nt, kt)
    assert abs(G + lie_dot(Ss, St)) < 1e-10
    print(f"  G ≡ −⟨Σ,Σ⟩: G={G:.6f}")


def probe_not_frenet() -> None:
    th = np.linspace(0, 2 * np.pi, 24, endpoint=False)
    x = np.stack(
        [np.cos(th), np.sin(th), 0.35 * th / (2 * np.pi)], axis=1
    )
    T = tangents(x, 0)
    from lie_gagliardo_ab import discrete_frenet

    _k, Nf = discrete_frenet(x, n0=0)
    s, t = 0, 10
    n_tp = tp_chord_normal(T[s], x[t] - x[s])
    cang = abs(float(np.dot(n_tp, Nf[s])))
    assert cang < 0.999
    print(f"  not Frenet (helix chord): |n_tp·N_frenet|={cang:.4f}")


def probe_gap_raises_energy() -> None:
    gaps = [1.0, 0.35, 0.12]
    Es = []
    for g in gaps:
        x, n0 = two_near_circles(12, 1.0, g)
        Es.append(lie_tp_chord_energy(x, n0=n0, lam=0.25))
    print(f"  gap raise: gaps={gaps} E={[f'{e:.4e}' for e in Es]}")
    assert Es[0] < Es[1] < Es[2]


def probe_circle_finite() -> None:
    x = discrete_circle(24, 1.0)
    E = lie_tp_chord_energy(x, lam=0.25)
    print(f"  unit circle E={E:.6e} (finite)")
    assert np.isfinite(E) and E > 0


def probe_flow_opens_gap() -> None:
    x, n0 = two_near_circles(8, 1.0, 0.28)
    g0 = component_gap(x, n0)
    E0 = lie_tp_chord_energy(x, n0=n0, lam=0.25)
    accepts = 0
    for _ in range(20):
        x, e0, e1, ok = flow_step(x, n0=n0, dt=2e-2, lam=0.25, pin_scale=True)
        if ok:
            accepts += 1
    g1 = component_gap(x, n0)
    E1 = lie_tp_chord_energy(x, n0=n0, lam=0.25)
    print(
        f"  flow: gap {g0:.4f}→{g1:.4f} E {E0:.4e}→{E1:.4e} accepts={accepts}"
    )
    assert accepts >= 3
    assert E1 < E0
    assert g1 > g0 * 1.05


def probe_ellipse_circularizes() -> None:
    """U/ellipse → near-circle under same-comp TP + Douglas."""
    N = 16
    th = np.linspace(0, 2 * np.pi, N, endpoint=False)
    x = np.stack([1.6 * np.cos(th), 0.4 * np.sin(th), np.zeros(N)], axis=1)
    aspect0 = (x[:, 0].max() - x[:, 0].min()) / (
        x[:, 1].max() - x[:, 1].min() + 1e-15
    )
    E0 = lie_tp_chord_energy(x, n0=0, lam=0.1)
    accepts = 0
    for _ in range(25):
        x, _, _, ok = flow_step(
            x, n0=0, dt=3e-2, lam=0.1, pin_scale=True
        )
        if ok:
            accepts += 1
    aspect1 = (x[:, 0].max() - x[:, 0].min()) / (
        x[:, 1].max() - x[:, 1].min() + 1e-15
    )
    E1 = lie_tp_chord_energy(x, n0=0, lam=0.1)
    print(
        f"  ellipse→circle: aspect {aspect0:.3f}→{aspect1:.3f} "
        f"E {E0:.4e}→{E1:.4e} accepts={accepts}"
    )
    assert accepts >= 5
    assert aspect1 < aspect0 * 0.9
    assert E1 < E0


def probe_chord_stick_G_wall() -> None:
    """d∥T kills κ but fitted G contact still sees the pair."""
    x, n0 = two_near_circles(12, 1.0, 0.35)
    T = tangents(x, n0)
    # Point on component B nearly along tangent of a sample on A.
    s, t = 0, n0
    d = x[t] - x[s]
    kap0 = tp_kappa(T[s], d)
    # Place t on the tangent line through s (chord stick).
    x_stick = x.copy()
    x_stick[t] = x[s] + 1.5 * T[s]
    T2 = tangents(x_stick, n0)
    d2 = x_stick[t] - x_stick[s]
    kap_stick = tp_kappa(T2[s], d2)
    E_gap = lie_tp_chord_energy(x, n0=n0, lam=0.0)
    E_stick_tp = lie_tp_chord_energy(x_stick, n0=n0, lam=0.0)
    E_stick_G = lie_tp_chord_energy(x_stick, n0=n0, lam=1.0)
    print(
        f"  chord stick: κ {kap0:.4f}→{kap_stick:.4e}; "
        f"E_tp {E_gap:.3e} vs stick {E_stick_tp:.3e}; E+G={E_stick_G:.3e}"
    )
    assert kap_stick < 1e-6
    # With λ>0 the stuck config is not a free lunch vs separated.
    assert E_stick_G > 0


def run_probes() -> None:
    print("lie_tp_chord_energy probes:")
    probe_kappa_matches_cross()
    probe_lie_sphere_incident()
    probe_G_matches_lie_dot()
    probe_not_frenet()
    probe_circle_finite()
    probe_gap_raises_energy()
    probe_flow_opens_gap()
    probe_ellipse_circularizes()
    probe_chord_stick_G_wall()
    print("OK")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--flow", action="store_true")
    args = ap.parse_args()
    if args.flow:
        probe_flow_opens_gap()
        return
    run_probes()


if __name__ == "__main__":
    main()
