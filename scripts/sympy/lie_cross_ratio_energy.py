#!/usr/bin/env python3
"""Lie four-sphere cross-ratio energy (Doyle–Schramm / fit+contact unification).

A single product ⟨σ,τ⟩ is not geometric (rescaling either vector changes it).
The basic Lie invariant of *four* spheres is the cross-ratio

    X(σ₁,σ₂;σ₃,σ₄) = ⟨σ₁,σ₂⟩⟨σ₃,σ₄⟩ / (⟨σ₁,σ₃⟩⟨σ₂,σ₄⟩)

Each sphere appears once in num and once in den ⇒ scale-free and O(4,2)-invariant.

Doyle–Schramm: both continuum integrand pieces are cross-ratios of the four
spheres σ(s), σ(s+ds), σ(t), σ(t+dt). The reverse-pair energy E_N / cosine
is the cheap collapse S(s,t) vs S(t,s). Full S(s,t) vs S(s′,t′) is O(n⁴).

Finite fit+contact form (handoff): point spheres p_s, p_t and fitted
curvature spheres Σ_s, Σ_t

    X = ⟨Σ_s,Σ_t⟩⟨p_s,p_t⟩ / (⟨Σ_s,p_t⟩⟨Σ_t,p_s⟩)

packs sphere–sphere contact, point–point barrier, and fit residuals into
one ratio. On a perfect circle every factor vanishes (0/0); the energy is
a *log / difference* of the two bilinears, not raw X:

    δ = ⟨Σ_s,Σ_t⟩⟨p_s,p_t⟩ − ⟨Σ_s,p_t⟩⟨Σ_t,p_s⟩
    E = Σ w_s w_t  δ² / (⟨Σ_s,Σ_t⟩²⟨p_s,p_t⟩² + ⟨Σ_s,p_t⟩²⟨Σ_t,p_s⟩² + ε)

(equivalent to |X−1|² with scale-invariant measure when den≠0).

Also: infinitesimal-style chain form on consecutive fitted spheres
σ_i, σ_{i+1}, σ_j, σ_{j+1} (discrete ∂∂ log G proxy).

Run:
  python3 scripts/sympy/lie_cross_ratio_energy.py --probes
  python3 scripts/sympy/lie_cross_ratio_energy.py --flow
"""

from __future__ import annotations

import argparse

import numpy as np

from lie_contact_lift_energy import (
    lie_curvature_sphere,
    lie_dot,
    lie_point,
    lie_rotation,
    lie_translation,
)
from lie_gagliardo_ab import discrete_frenet
from lie_tp_chord_energy import tp_lie_sphere, tangents as tp_tangents
from mobius_knot_energy import discrete_circle, edge_weights, two_near_circles


EPS = 1e-14


def lie_cross_ratio(
    s1: np.ndarray, s2: np.ndarray, s3: np.ndarray, s4: np.ndarray
) -> float:
    """X(σ1,σ2;σ3,σ4) = ⟨σ1,σ2⟩⟨σ3,σ4⟩ / (⟨σ1,σ3⟩⟨σ2,σ4⟩)."""
    num = lie_dot(s1, s2) * lie_dot(s3, s4)
    den = lie_dot(s1, s3) * lie_dot(s2, s4)
    if abs(den) < EPS:
        return float("nan")
    return num / den


def lie_cross_ratio_parts(
    s1: np.ndarray, s2: np.ndarray, s3: np.ndarray, s4: np.ndarray
) -> tuple[float, float]:
    """Return (num, den) of X without dividing (for 0/0-safe energies)."""
    num = lie_dot(s1, s2) * lie_dot(s3, s4)
    den = lie_dot(s1, s3) * lie_dot(s2, s4)
    return float(num), float(den)


def fit_contact_parts(
    S_s: np.ndarray, S_t: np.ndarray, P_s: np.ndarray, P_t: np.ndarray
) -> tuple[float, float]:
    """Fit+contact bilinears: num=⟨Σ_s,Σ_t⟩⟨p_s,p_t⟩, den=⟨Σ_s,p_t⟩⟨Σ_t,p_s⟩.

    Same as `lie_cross_ratio_parts(Σ_s, Σ_t, p_t, p_s)` — points crossed so
    incidence ⟨Σ_s,p_s⟩ does not sit in the denominator.
    """
    return lie_cross_ratio_parts(S_s, S_t, P_t, P_s)


def cross_ratio_defect(num: float, den: float, eps: float = 1e-18) -> float:
    """Scale-invariant |X−1|-style defect: (num−den)² / (num²+den²+eps).

    Finite when both vanish (perfect circle); zero iff num=den (incl. 0=0).
    """
    d = num - den
    return (d * d) / (num * num + den * den + eps)


def log_cross_ratio_defect(num: float, den: float, eps: float = 1e-12) -> float:
    """(log|num+iε| − log|den+iε|)² — DS ∂∂log G spirit; soft at 0."""
    return (np.log(abs(num) + eps) - np.log(abs(den) + eps)) ** 2


def fitted_curvature_spheres(
    x: np.ndarray, *, n0: int = 0, kappa_floor: float = 1e-4
) -> np.ndarray:
    """Σ_i = κ_i P(x_i) + π(x_i, N_i) from discrete Frenet."""
    kappa, N = discrete_frenet(x, n0=n0, kappa_floor=kappa_floor)
    n = len(x)
    S = np.zeros((n, 6))
    for i in range(n):
        S[i] = lie_curvature_sphere(x[i], N[i], float(kappa[i]))
    return S


def pair_skip(i: int, j: int, n: int, skip: int, n0: int) -> bool:
    if i == j:
        return True
    if n0 > 0:
        if (i < n0) != (j < n0):
            return False
        a = 0 if i < n0 else n0
        m = n0
        ii, jj = i - a, j - a
        ring = min((ii - jj) % m, (jj - ii) % m)
        return ring <= skip
    ring = min((i - j) % n, (j - i) % n)
    return ring <= skip


def energy_fit_contact_xratio(
    x: np.ndarray,
    *,
    n0: int = 0,
    skip_adjacent: int = 1,
    eps: float = 1e-18,
    kind: str = "defect",
) -> float:
    """Σ_{s<t} w_s w_t · defect(⟨Σ_s,Σ_t⟩⟨p_s,p_t⟩, ⟨Σ_s,p_t⟩⟨Σ_t,p_s⟩)."""
    n = len(x)
    S = fitted_curvature_spheres(x, n0=n0)
    P = np.stack([lie_point(xi) for xi in x], axis=0)
    w = edge_weights(x, n0)
    E = 0.0
    for s in range(n):
        for t in range(s + 1, n):
            if pair_skip(s, t, n, skip_adjacent, n0):
                continue
            num2, den2 = fit_contact_parts(S[s], S[t], P[s], P[t])
            if kind == "log":
                d = log_cross_ratio_defect(num2, den2)
            else:
                d = cross_ratio_defect(num2, den2, eps=eps)
            E += w[s] * w[t] * d
    return float(E)


def energy_chain_xratio(
    x: np.ndarray,
    *,
    n0: int = 0,
    skip_adjacent: int = 1,
    eps: float = 1e-18,
    kind: str = "defect",
) -> float:
    """Discrete ∂∂log G proxy: X(σ_i,σ_{i+1}; σ_j,σ_{j+1})."""
    n = len(x)
    S = fitted_curvature_spheres(x, n0=n0)
    w = edge_weights(x, n0)

    def nxt(i: int) -> int:
        if n0 > 0:
            a = 0 if i < n0 else n0
            return a + (i - a + 1) % n0
        return (i + 1) % n

    E = 0.0
    for i in range(n):
        ip = nxt(i)
        for j in range(i + 1, n):
            if pair_skip(i, j, n, skip_adjacent, n0):
                continue
            jp = nxt(j)
            # Skip if either edge coincides (same component adjacency).
            if ip == j or jp == i or ip == jp:
                continue
            num, den = lie_cross_ratio_parts(S[i], S[ip], S[j], S[jp])
            if kind == "log":
                d = log_cross_ratio_defect(num, den)
            else:
                d = cross_ratio_defect(num, den, eps=eps)
            E += w[i] * w[j] * d
    return float(E)


def energy_tp_pair_xratio(
    x: np.ndarray,
    *,
    n0: int = 0,
    skip_adjacent: int = 1,
    eps: float = 1e-18,
) -> float:
    """Reverse-pair TP spheres S(s,t), S(t,s) with points — den factors vanish
    by construction (t∈S_st), so use ⟨S_st,S_ts⟩⟨p_s,p_t⟩ defect vs 0.

    That is: minimize |⟨S_st,S_ts⟩⟨p_s,p_t⟩| in a scale-free way against a
    reference built from neighbor speeds — here defect(num, 0) = 1 when
    num≠0 after normalizing by num²+eps … actually defect(num,0)=num²/(num²+eps)→1.
    Better: angle proxy |⟨S_st,S_ts⟩| / (|⟨S_st,S_st⟩_ref|) — use
    defect(⟨S_st,S_ts⟩, ⟨p_s,p_t⟩) after noting both transform.
    """
    n = len(x)
    T = tp_tangents(x, n0)
    P = np.stack([lie_point(xi) for xi in x], axis=0)
    w = edge_weights(x, n0)
    E = 0.0
    for s in range(n):
        for t in range(s + 1, n):
            if pair_skip(s, t, n, skip_adjacent, n0):
                continue
            S_st, _, _ = tp_lie_sphere(x[s], T[s], x[t])
            S_ts, _, _ = tp_lie_sphere(x[t], T[t], x[s])
            # Incidence: ⟨S_st, p_t⟩ ≈ 0, ⟨S_ts, p_s⟩ ≈ 0.
            # DS angle lives in ⟨S_st, S_ts⟩; chord in ⟨p_s,p_t⟩.
            # Cross-ratio with a third pair from edge spheres collapses;
            # use defect(⟨S_st,S_ts⟩⟨p_s,p_t⟩, ⟨S_st,p_s⟩⟨S_ts,p_t⟩):
            # ⟨S_st,p_s⟩=0 and ⟨S_ts,p_t⟩=0 by tangency at own point —
            # den=0. So compare num to neighbor-scale via
            # defect(⟨S_st,S_ts⟩, −⟨p_s,p_t⟩)  (G vs chord product).
            g = lie_dot(S_st, S_ts)
            pp = lie_dot(P[s], P[t])  # = −½ |x_s−x_t|²
            # On a round circle with correct TP spheres, G ∝ pp (angle 0
            # family). defect(G, c*pp) — use c=1 in Lie gauge of our reps.
            E += w[s] * w[t] * cross_ratio_defect(g, pp, eps=eps)
    return float(E)


def rms_radius(x: np.ndarray) -> float:
    c = x.mean(axis=0)
    return float(np.sqrt(np.mean(np.sum((x - c) ** 2, axis=1))))


def center_and_scale(x: np.ndarray, rms: float) -> np.ndarray:
    y = x - x.mean(axis=0)
    r = rms_radius(y)
    if r > 1e-15 and rms > 0:
        y *= rms / r
    return y


def energy_grad_fd(
    x: np.ndarray,
    energy_fn,
    *,
    h: float = 1e-6,
    **kw,
) -> np.ndarray:
    n = len(x)
    g = np.zeros_like(x)
    for i in range(n):
        for k in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, k] += h
            xm[i, k] -= h
            g[i, k] = (energy_fn(xp, **kw) - energy_fn(xm, **kw)) / (2.0 * h)
    return g


def flow_step(
    x: np.ndarray,
    *,
    energy_fn=energy_fit_contact_xratio,
    n0: int = 0,
    dt: float = 2e-2,
    max_bt: int = 12,
    pin_scale: bool = True,
    **ekw,
) -> tuple[np.ndarray, float, float, bool]:
    rms0 = rms_radius(x)
    E0 = energy_fn(x, n0=n0, **ekw)
    g = energy_grad_fd(x, energy_fn, n0=n0, **ekw)
    num = float(np.sum(g * x))
    den = float(np.sum(x * x))
    if den > 1e-30:
        g = g - (num / den) * x
    dmax = float(np.max(np.linalg.norm(g, axis=1)))
    if dmax < 1e-15:
        return x, E0, E0, False
    delta = g / dmax
    step = dt
    best, E1, ok = x, E0, False
    for _ in range(max_bt):
        trial = x - step * delta
        if pin_scale:
            trial = center_and_scale(trial, rms0)
        else:
            trial = trial - trial.mean(axis=0)
        Et = energy_fn(trial, n0=n0, **ekw)
        if Et < E1:
            best, E1, ok = trial, Et, True
            break
        step *= 0.5
    return best, E0, E1, ok


# ---------------------------------------------------------------------------
# Probes
# ---------------------------------------------------------------------------


def probe_scale_invariance() -> None:
    s1 = lie_curvature_sphere(np.array([0.0, 0.0, 0.0]), np.array([0.0, 0.0, 1.0]), 1.0)
    s2 = lie_curvature_sphere(np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]), 0.5)
    s3 = lie_point(np.array([0.2, 0.3, 0.0]))
    s4 = lie_point(np.array([0.8, -0.1, 0.2]))
    X0 = lie_cross_ratio(s1, s2, s3, s4)
    X1 = lie_cross_ratio(2.5 * s1, -0.3 * s2, 7.0 * s3, 0.1 * s4)
    assert abs(X0 - X1) < 1e-10
    print(f"  scale invariance: X={X0:.6f} (rescaled match)")


def probe_lie_invariance() -> None:
    """X unchanged under a global rigid Lie map (rotation+translation).

    Circles are all 0/0 (one common curvature sphere through every point), so
    use an ellipse pair with finite X.
    """
    th = np.linspace(0, 2 * np.pi, 16, endpoint=False)
    x = np.stack([1.4 * np.cos(th), 0.6 * np.sin(th), np.zeros(16)], axis=1)
    S = fitted_curvature_spheres(x)
    P = np.stack([lie_point(xi) for xi in x], axis=0)
    R = np.array(
        [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]], dtype=float
    )
    A = lie_translation(np.array([0.3, -0.2, 0.1])) @ lie_rotation(R)

    def map6(v: np.ndarray) -> np.ndarray:
        return A @ v

    X0 = X1 = float("nan")
    for s in range(16):
        for t in range(s + 3, 16):
            # Points crossed: X(Σ_s,Σ_t; p_t,p_s).
            X0 = lie_cross_ratio(S[s], S[t], P[t], P[s])
            X1 = lie_cross_ratio(
                map6(S[s]), map6(S[t]), map6(P[t]), map6(P[s])
            )
            if np.isfinite(X0) and np.isfinite(X1) and abs(X0) > 1e-3:
                break
        else:
            continue
        break
    assert np.isfinite(X0) and abs(X0 - X1) / max(abs(X0), 1e-15) < 1e-8
    print(f"  Lie rigid invariance: X={X0:.6f}")


def probe_circle_defect_vanishes() -> None:
    x = discrete_circle(24, 1.0)
    E_d = energy_fit_contact_xratio(x, kind="defect")
    E_l = energy_fit_contact_xratio(x, kind="log")
    E_c = energy_chain_xratio(x, kind="defect")
    print(
        f"  unit circle: fit-contact defect={E_d:.3e} log={E_l:.3e} "
        f"chain={E_c:.3e}"
    )
    assert E_d < 1e-6
    assert E_c < 1e-4


def probe_ellipse_raises() -> None:
    th = np.linspace(0, 2 * np.pi, 24, endpoint=False)
    circ = discrete_circle(24, 1.0)
    ell = np.stack([1.5 * np.cos(th), 0.5 * np.sin(th), np.zeros(24)], axis=1)
    Ec = energy_fit_contact_xratio(circ)
    Ee = energy_fit_contact_xratio(ell)
    print(f"  circle vs ellipse: E={Ec:.3e} vs {Ee:.3e}")
    assert Ee > Ec * 10


def probe_gap_raises() -> None:
    gaps = [1.0, 0.35, 0.12]
    Es = []
    for g in gaps:
        x, n0 = two_near_circles(12, 1.0, g)
        Es.append(energy_fit_contact_xratio(x, n0=n0))
    print(f"  gap raise: {gaps} → {[f'{e:.3e}' for e in Es]}")
    assert Es[0] < Es[1] < Es[2]


def probe_tp_pair_finite() -> None:
    """Reverse-pair TP form is exploratory; just check finite + nonzero."""
    x = discrete_circle(20, 1.0)
    E = energy_tp_pair_xratio(x)
    th = np.linspace(0, 2 * np.pi, 20, endpoint=False)
    ell = np.stack([1.4 * np.cos(th), 0.55 * np.sin(th), np.zeros(20)], axis=1)
    Ee = energy_tp_pair_xratio(ell)
    print(f"  TP-pair defect: circle={E:.3e} ellipse={Ee:.3e}")
    assert np.isfinite(E) and np.isfinite(Ee) and E > 0 and Ee > 0


def probe_incidence_of_fit() -> None:
    """⟨Σ_s, p_s⟩ ≈ 0 for curvature spheres."""
    x = discrete_circle(16, 1.0)
    S = fitted_curvature_spheres(x)
    P = np.stack([lie_point(xi) for xi in x], axis=0)
    err = max(abs(lie_dot(S[i], P[i])) for i in range(len(x)))
    print(f"  fit incidence max|⟨Σ,p⟩|={err:.2e}")
    assert err < 1e-9


def probe_flow_lowers_ellipse() -> None:
    th = np.linspace(0, 2 * np.pi, 16, endpoint=False)
    x = np.stack([1.5 * np.cos(th), 0.5 * np.sin(th), np.zeros(16)], axis=1)
    E0 = energy_fit_contact_xratio(x)
    accepts = 0
    for _ in range(20):
        x, _, _, ok = flow_step(
            x, energy_fn=energy_fit_contact_xratio, dt=3e-2, pin_scale=True
        )
        if ok:
            accepts += 1
    E1 = energy_fit_contact_xratio(x)
    aspect = (x[:, 0].ptp()) / max(x[:, 1].ptp(), 1e-15)
    print(
        f"  flow ellipse: E {E0:.3e}→{E1:.3e} aspect→{aspect:.3f} "
        f"accepts={accepts}"
    )
    assert accepts >= 3
    assert E1 < E0


def run_probes() -> None:
    print("lie_cross_ratio_energy probes:")
    probe_scale_invariance()
    probe_lie_invariance()
    probe_incidence_of_fit()
    probe_circle_defect_vanishes()
    probe_ellipse_raises()
    probe_gap_raises()
    probe_tp_pair_finite()
    probe_flow_lowers_ellipse()
    print("OK")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--probes", action="store_true")
    ap.add_argument("--flow", action="store_true")
    args = ap.parse_args()
    if args.flow:
        probe_flow_lowers_ellipse()
        return
    run_probes()


if __name__ == "__main__":
    main()
