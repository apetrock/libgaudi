"""Triangle shear as a hard-area prox.

min_F  1/2 |F - F0|^2 + (w/2) |F - R U|^2
s.t.   det F = 1

R = polar(F U^T) is eliminated by the envelope theorem: at that polar,
d/dF of the min over R is the partial holding R fixed.
U = σ a a^T + σ^{-1} b b^T, det U = 1 for a unit axis.
w = 0 is the closest area-preserving map. Larger w moves the singular-value
ratio toward σ and leaves det F = 1.
"""

import numpy as np
import sympy as sp


def grad_det(F):
    """∂ det / ∂F, same layout as F. sympy: det = F00 F11 - F01 F10."""
    return np.array([[F[1, 1], -F[1, 0]], [-F[0, 1], F[0, 0]]])


def polar(M):
    U, _, Vt = np.linalg.svd(M)
    R = U @ Vt
    if np.linalg.det(R) < 0:
        U = U.copy()
        U[:, 1] *= -1
        R = U @ Vt
    return R


def stretch(a, sigma):
    b = np.array([-a[1], a[0]])
    return sigma * np.outer(a, a) + (1.0 / sigma) * np.outer(b, b)


def prox(F0, U, w, iters=16):
    F = F0.copy()
    eye = np.eye(4)
    for _ in range(iters):
        R = polar(F @ U.T)
        G = (F - F0) + w * (F - R @ U)
        C = grad_det(F)
        c = np.array([C[0, 0], C[0, 1], C[1, 0], C[1, 1]])
        g = np.array([G[0, 0], G[0, 1], G[1, 0], G[1, 1]])
        K = np.zeros((5, 5))
        K[:4, :4] = (1.0 + w) * eye
        K[:4, 4] = c
        K[4, :4] = c
        rhs = np.zeros(5)
        rhs[:4] = -g
        rhs[4] = 1.0 - np.linalg.det(F)
        step = np.linalg.solve(K, rhs)
        if not np.all(np.isfinite(step)):
            break
        phi = lambda M: (
            0.5 * np.sum((M - F0) ** 2)
            + 0.5 * w * np.sum((M - polar(M @ U.T) @ U) ** 2)
            + 1e3 * abs(np.linalg.det(M) - 1.0)
        )
        base = phi(F)
        alpha = 1.0
        moved = False
        for _bt in range(12):
            trial = F + alpha * np.array(
                [[step[0], step[1]], [step[2], step[3]]]
            )
            if np.all(np.isfinite(trial)) and phi(trial) < base:
                F = trial
                moved = True
                break
            alpha *= 0.5
        if not moved:
            break
        if abs(np.linalg.det(F) - 1.0) < 1e-12 and np.linalg.norm(step[:4]) < 1e-12:
            break
    return F


def ratio(F):
    s = np.linalg.svd(F, compute_uv=False)
    return max(s) / min(s)


def main():
    th = sp.symbols("th", real=True)
    F = sp.Matrix(2, 2, lambda i, j: sp.symbols(f"F{i}{j}", real=True))
    U = sp.Matrix(2, 2, lambda i, j: sp.symbols(f"U{i}{j}", real=True))
    c, s = sp.cos(th), sp.sin(th)
    R = sp.Matrix([[c, -s], [s, c]])
    D = F - R * U
    dE = sp.diff(sp.trace(D.T * D), th)
    M = F * U.T
    skew = (R.T * M)[1, 0] - (R.T * M)[0, 1]
    scale = sp.simplify(dE / skew)
    assert th not in scale.free_symbols
    assert scale != 0
    print("dE/dth =", scale, "* skew(R^T F U^T); critical point is the polar")

    det = F[0, 0] * F[1, 1] - F[0, 1] * F[1, 0]
    got = [sp.diff(det, F[0, 0]), sp.diff(det, F[0, 1]), sp.diff(det, F[1, 0]), sp.diff(det, F[1, 1])]
    assert got == [F[1, 1], -F[1, 0], -F[0, 1], F[0, 0]]
    print("sympy d(det)/dF = [[F11, -F10], [-F01, F00]]")

    a1, a2, sigma = sp.symbols("a1 a2 sigma", real=True)
    a = sp.Matrix([a1, a2])
    b = sp.Matrix([-a2, a1])
    Us = sigma * (a * a.T) + (1 / sigma) * (b * b.T)
    assert sp.factor(sp.simplify(Us.det())) == (a1 ** 2 + a2 ** 2) ** 2
    print("det U = |a|^4")

    axis = np.array([1.0, 0.3])
    axis = axis / np.linalg.norm(axis)
    sig = np.sqrt((1.0 + 0.125) / (1.0 - 0.125))
    Um = stretch(axis, sig)
    F0 = np.array([[0.4, -0.7], [1.1, 0.2]])
    bare = prox(F0, Um, 0.0)
    held = prox(F0, Um, 40.0)
    print(f"w=0 det {np.linalg.det(bare):.3e} ratio {ratio(bare):.6f}")
    print(f"w=40 det {np.linalg.det(held):.3e} ratio {ratio(held):.6f} target {sig:.6f}")
    assert abs(np.linalg.det(bare) - 1.0) < 1e-8
    assert abs(np.linalg.det(held) - 1.0) < 1e-8
    assert abs(ratio(held) - sig) < abs(ratio(bare) - sig)


if __name__ == "__main__":
    main()
