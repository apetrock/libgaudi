"""Cross-ratio prox with hard rest areas.

min_x  1/2 (x - xcur)^T (H ⊗ I) (x - xcur) + (w/2) (log c - log(scale c0))^2
s.t.   area of each triangle equals its rest area.

sympy: d(log c)/dx is the wing gradient, and d(area)/dx is
((c-a) × n̂)/2 on b, (n̂ × (b-a))/2 on c, and the negative sum on a.
w = 0 lands on the two rest areas. Larger w moves c toward scale c0
without leaving those areas.
"""

import numpy as np
import sympy as sp


def symbols_X():
    return sp.Matrix(4, 3, lambda i, j: sp.symbols(f"x_{i}_{j}", real=True))


def log_c(X):
    wings = [(0, 3, 1), (1, 2, 1), (1, 3, -1), (0, 2, -1)]
    e = 0
    for a, b, s in wings:
        d2 = sum((X[b, k] - X[a, k]) ** 2 for k in range(3))
        e += s * sp.log(sp.sqrt(d2))
    return e


def wing_gradient(X):
    wings = [(0, 3, 1), (1, 2, 1), (1, 3, -1), (0, 2, -1)]
    G = sp.zeros(4, 3)
    for a, b, s in wings:
        d = sp.Matrix(1, 3, lambda _, k: X[b, k] - X[a, k])
        n2 = sum(d[k] ** 2 for k in range(3))
        for k in range(3):
            G[b, k] += s * d[k] / n2
            G[a, k] -= s * d[k] / n2
    return G


def area_expr(X, a, b, c):
    ab = [X[b, k] - X[a, k] for k in range(3)]
    ac = [X[c, k] - X[a, k] for k in range(3)]
    n = [
        ab[1] * ac[2] - ab[2] * ac[1],
        ab[2] * ac[0] - ab[0] * ac[2],
        ab[0] * ac[1] - ab[1] * ac[0],
    ]
    return sp.sqrt(sum(t ** 2 for t in n)) / 2


def area_grad_formula(X, a, b, c):
    """((c-a) × n̂)/2 on b, (n̂ × (b-a))/2 on c, minus both on a."""
    ab = sp.Matrix(3, 1, lambda i, _: X[b, i] - X[a, i])
    ac = sp.Matrix(3, 1, lambda i, _: X[c, i] - X[a, i])
    n = sp.Matrix([
        ab[1] * ac[2] - ab[2] * ac[1],
        ab[2] * ac[0] - ab[0] * ac[2],
        ab[0] * ac[1] - ab[1] * ac[0],
    ])
    nh = n / sp.sqrt(n.dot(n))
    gb = ac.cross(nh) / 2
    gc = nh.cross(ab) / 2
    ga = -(gb + gc)
    G = sp.zeros(4, 3)
    for k, g in ((a, ga), (b, gb), (c, gc)):
        for t in range(3):
            G[k, t] = g[t]
    return G


def cross_ratio(X):
    i, j, k, l = X
    return np.linalg.norm(l - i) * np.linalg.norm(k - j) / (
        np.linalg.norm(l - j) * np.linalg.norm(k - i)
    )


def tri_area(X, a, b, c):
    return 0.5 * np.linalg.norm(np.cross(X[b] - X[a], X[c] - X[a]))


def cot_laplacian(X):
    H = np.zeros((4, 4))

    def add(a, b, c):
        u, v = X[b] - X[a], X[c] - X[a]
        area2 = np.linalg.norm(np.cross(u, v))
        cot = float(np.dot(u, v) / max(area2, 1e-16))
        H[b, b] += cot
        H[c, c] += cot
        H[b, c] -= cot
        H[c, b] -= cot

    add(2, 0, 1)
    add(0, 1, 2)
    add(1, 2, 0)
    add(3, 0, 1)
    add(0, 1, 3)
    add(1, 3, 0)
    H += 1e-6 * np.eye(4)
    return H


def metric(H):
    M = np.zeros((12, 12))
    for a in range(4):
        for b in range(4):
            for c in range(3):
                M[3 * a + c, 3 * b + c] = H[a, b]
    return M


def wing(X):
    G = np.zeros(12)
    wings = [((X[3] - X[0]), 0, 3, 1.0), ((X[2] - X[1]), 1, 2, 1.0),
             ((X[3] - X[1]), 1, 3, -1.0), ((X[2] - X[0]), 0, 2, -1.0)]
    for d, a, b, s in wings:
        n2 = float(np.dot(d, d))
        G[3 * b:3 * b + 3] += s * d / n2
        G[3 * a:3 * a + 3] -= s * d / n2
    return G


def area_grad(X, a, b, c):
    ab = X[b] - X[a]
    ac = X[c] - X[a]
    n = np.cross(ab, ac)
    nn = np.linalg.norm(n)
    G = np.zeros(12)
    if nn < 1e-16:
        return G
    nh = n / nn
    gb = np.cross(ac, nh) * 0.5
    gc = np.cross(nh, ab) * 0.5
    ga = -(gb + gc)
    G[3 * a:3 * a + 3] = ga
    G[3 * b:3 * b + 3] = gb
    G[3 * c:3 * c + 3] = gc
    return G


def project(Xcur, H, Xrest, log_star, w, iters=12):
    """SQP: metric + soft log-c, two hard areas. Areas are the rest triangles."""
    X = Xcur.copy()
    M = metric(H)
    A0 = tri_area(Xrest, 0, 1, 2)
    A1 = tri_area(Xrest, 0, 3, 1)
    for _ in range(iters):
        e = np.log(cross_ratio(X)) - log_star
        glog = wing(X)
        dlt = (X - Xcur).reshape(12)
        grad = M @ dlt + w * e * glog
        g1 = area_grad(X, 0, 1, 2)
        g2 = area_grad(X, 0, 3, 1)
        c1 = tri_area(X, 0, 1, 2) - A0
        c2 = tri_area(X, 0, 3, 1) - A1
        K = np.zeros((14, 14))
        K[:12, :12] = M + w * np.outer(glog, glog)
        K[:12, 12] = g1
        K[:12, 13] = g2
        K[12, :12] = g1
        K[13, :12] = g2
        rhs = np.zeros(14)
        rhs[:12] = -grad
        rhs[12] = -c1
        rhs[13] = -c2
        step = np.linalg.solve(K, rhs)
        if not np.all(np.isfinite(step)):
            break
        # Full Newton steps. A merit that prices the area misses rejects the
        # first step, which must leave the area set along the tangent and
        # come back. Halve only when the step leaves the reals.
        alpha = 1.0
        moved = False
        for _bt in range(12):
            trial = X + (alpha * step[:12]).reshape(4, 3)
            cr = cross_ratio(trial)
            if np.all(np.isfinite(trial)) and cr > 1e-8:
                X = trial
                moved = True
                break
            alpha *= 0.5
        if not moved:
            break
        if abs(tri_area(X, 0, 1, 2) - A0) < 1e-12 and abs(tri_area(X, 0, 3, 1) - A1) < 1e-12 and np.linalg.norm(step[:12]) < 1e-12:
            break
    return X


def main():
    X = symbols_X()
    got = sp.simplify(sp.Matrix(4, 3, lambda i, j: sp.diff(log_c(X), X[i, j])) - wing_gradient(X))
    assert got == sp.zeros(4, 3)
    scale, c0s = sp.symbols("scale c0", positive=True)
    target = log_c(X) - sp.log(scale * c0s)
    got_s = sp.simplify(sp.Matrix(4, 3, lambda i, j: sp.diff(target, X[i, j])) - wing_gradient(X))
    assert got_s == sp.zeros(4, 3)
    print("sympy d(log c - log(scale c0)) matches the wing gradient")

    for tri in ((0, 1, 2), (0, 3, 1)):
        expr = area_expr(X, *tri)
        diff = sp.Matrix(4, 3, lambda i, j: sp.diff(expr, X[i, j])) - area_grad_formula(X, *tri)
        assert sp.simplify(diff) == sp.zeros(4, 3)
    print("sympy d(area) matches the cross-product gradient on both triangles")

    X0 = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.1], [0.2, 0.8, 0.0], [0.3, -0.7, 0.15]])
    c0 = cross_ratio(X0)
    H = cot_laplacian(X0)
    rng = np.random.default_rng(0)
    Xcur = X0 + 0.05 * rng.normal(size=X0.shape)
    bare = project(Xcur, H, X0, np.log(c0), 0.0)
    aerr = abs(tri_area(bare, 0, 1, 2) - tri_area(X0, 0, 1, 2)) + abs(
        tri_area(bare, 0, 3, 1) - tri_area(X0, 0, 3, 1)
    )
    print(f"w=0 area error {aerr:.3e}")
    assert aerr < 1e-8

    start = abs(np.log(c0) - np.log(2 * c0))
    soft = project(X0, H, X0, np.log(2 * c0), 0.2)
    held = project(X0, H, X0, np.log(2 * c0), 40.0)
    e_soft = abs(np.log(cross_ratio(soft)) - np.log(2 * c0))
    e_held = abs(np.log(cross_ratio(held)) - np.log(2 * c0))
    a_held = abs(tri_area(held, 0, 1, 2) - tri_area(X0, 0, 1, 2)) + abs(
        tri_area(held, 0, 3, 1) - tri_area(X0, 0, 3, 1)
    )
    print(f"scale 2 |log c - log 2 c0| start {start:.3e} w=0.2 {e_soft:.3e} w=40 {e_held:.3e}")
    print(f"scale 2 area error at w=40 {a_held:.3e}")
    assert a_held < 1e-8
    assert e_held < e_soft < start


if __name__ == "__main__":
    main()
