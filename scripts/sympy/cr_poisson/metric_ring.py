"""One ring projection onto a grown rest.

Material spokes lie in a tangent frame (u, v), the tight and loose
directions. A rest map G, ln G = d_g I + a_g σz + s_g σx, is applied as
G^{1/2}. Each frame G gains a stretch of (1 + tangent) along a direction
`angle` from the tight axis and (1 + bitangent) along the bitangent, plus a
skew that is written only into σx. The projection is the Procrustes rotation
of those grown spokes. Python accept: python3 check_metric_ring.py
"""

from __future__ import annotations

import numpy as np

SIGMA_Z = np.array([[1.0, 0.0], [0.0, -1.0]])
SIGMA_X = np.array([[0.0, 1.0], [1.0, 0.0]])


def hencky_exp(d, a, s):
    """exp(d I + a σz + s σx)."""
    r = float(np.hypot(a, s))
    dev = a * SIGMA_Z + s * SIGMA_X
    if r < 1e-12:
        series = np.eye(2) + dev + 0.5 * (dev @ dev)
    else:
        series = np.cosh(r) * np.eye(2) + (np.sinh(r) / r) * dev
    return np.exp(d) * series


def hencky_log(S):
    """(d, a, s) with ln S = d I + a σz + s σx."""
    S = 0.5 * (np.asarray(S, float) + np.asarray(S, float).T)
    det = float(np.linalg.det(S))
    if det <= 0.0:
        raise ValueError("stretch is not positive definite")
    d = 0.5 * np.log(det)
    S0 = S / np.exp(d)
    dev = S0 - (np.trace(S0) / 2.0) * np.eye(2)
    nrm = float(np.linalg.norm(dev))
    sh = nrm / np.sqrt(2.0)
    r = float(np.arcsinh(max(sh, 0.0)))
    scale = 1.0 if r < 1e-12 else r / np.sinh(r)
    a = scale * float(dev[0, 0])
    s = scale * float(dev[0, 1])
    return float(d), float(a), float(s)


def growth_step(tangent, bitangent, angle, skew):
    """Amount added to stored ln G for one frame.

    Lengths scale by (1 + tangent) and (1 + bitangent). The stored metric log
    is twice the Hencky strain of that stretch. `skew` is a Hencky increment
    of the applied stretch and lands only in the σx slot.
    """
    lam = 1.0 + float(tangent)
    mu = 1.0 + float(bitangent)
    if lam <= 1e-8 or mu <= 1e-8:
        raise ValueError("stretch fraction collapses a length")
    log_l = float(np.log(lam))
    log_m = float(np.log(mu))
    diff = log_l - log_m
    d = log_l + log_m
    a = diff * float(np.cos(2.0 * angle))
    s = diff * float(np.sin(2.0 * angle)) + 2.0 * float(skew)
    return d, a, s


def polar_rotation(M):
    """Nearest rotation to M."""
    U, _, Vt = np.linalg.svd(M)
    R = U @ Vt
    if np.linalg.det(R) < 0.0:
        U = U.copy()
        U[:, -1] *= -1.0
        R = U @ Vt
    return R


def project_grown(d_live, tang, normal, grown, weights):
    """Procrustes of the live spokes onto `grown` embedded in `tang`.

    grown is (n, 2), already G^{1/2} applied. Returns the rotated targets
    and the rotation.
    """
    n = len(d_live)
    w = np.asarray(weights, float)
    frame = np.asarray(tang, float)
    c = np.zeros((n, 3))
    for k in range(n):
        uv = grown[k]
        c[k] = uv[0] * frame[0] + uv[1] * frame[1] + normal[k]
    M = np.zeros((3, 3))
    for k in range(n):
        M += (w[k] * w[k]) * np.outer(d_live[k], c[k])
    R = polar_rotation(M)
    return (R @ c.T).T, R


def term_energy(d_live, targets, weights):
    w = np.asarray(weights, float)
    e = 0.0
    for k in range(len(d_live)):
        e += (w[k] * w[k]) * float(np.sum((d_live[k] - targets[k]) ** 2))
    return 0.5 * e


def envelope_gradient(d_live, targets, weights):
    """∂E/∂(live spokes) with the rotation held, by the envelope theorem."""
    w = np.asarray(weights, float)
    g = np.zeros_like(d_live)
    for k in range(len(d_live)):
        g[k] = (w[k] * w[k]) * (d_live[k] - targets[k])
    return g
