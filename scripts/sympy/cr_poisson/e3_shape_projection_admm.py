"""Projection ADMM for CMC and Armon on the one-ring.

Each closed ring is one projection row. A is the constraint gradient at the
step start. The global step is (M + AᵀA) q = M s + Aᵀ(p − u), then
u += A q − p. A state that already meets every ring target is a fixed point.

Run: `python3 e3_shape_projection_admm.py`
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import cr_ops as ops
import dupin_poisson as dp
from quat_store import quat_from_normal
from quaternionic_chiral import z_target
from quaternionic_common import closed_rings, frame_axes, rest_spokes, ring_shape
from shape_projection import project_ring, shape_jacobian


def pack(X, Y):
    return np.concatenate([X.reshape(-1), Y.reshape(-1)])


def unpack(q, n):
    return q[: 3 * n].reshape(n, 3), q[3 * n :].reshape(n, 4)


def area_of(m, X):
    a, b, c = X[m.F[:, 0]], X[m.F[:, 1]], X[m.F[:, 2]]
    return 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1).sum()


def _normals(Y):
    return np.array([frame_axes(q)[2] for q in Y])


class ShapeADMM:
    def __init__(self, m, X, Y, kind, H_star=None, k0=0.0, w=1.0, w_S=0.0, mass=1e-2):
        self.m = m
        self.n = m.n
        self.kind = kind
        self.k0 = float(k0)
        self.w = float(w)
        self.w_S = float(w_S)
        self.s = pack(X, Y)
        N = _normals(Y)
        rings = closed_rings(m, X, N)
        self.rings = []
        rows, cols, vals = [], [], []
        r = 0
        for v, idx in rings.items():
            nv = N[v]
            u, _, _ = rest_spokes(X[v], X[idx], nv)
            sh = ring_shape(X[v], X[idx], nv, N[idx], u)
            A0 = 0.0
            for j in range(len(idx)):
                A0 += 0.5 * float(np.dot(nv, np.cross(X[idx[j]] - X[v], X[idx[(j + 1) % len(idx)]] - X[v])))
            A0 = abs(A0)
            if kind == "cmc":
                target = np.array([float(H_star[v])])
                hard = (0,)
            else:
                zt = z_target(sh[1] + 1j * sh[2], self.k0)
                target = np.array([sh[0], zt.real, zt.imag])
                hard = (0, 1, 2)
            _, Gfull = shape_jacobian(X[v], X[idx], Y[v], Y[idx], u)
            G = self.w * np.sqrt(max(A0, 1e-12)) * Gfull[list(hard)]
            loc = np.array(
                [3 * v + a for a in range(3)]
                + [3 * int(j) + a for j in idx for a in range(3)]
                + [3 * m.n + 4 * v + a for a in range(4)]
                + [3 * m.n + 4 * int(j) + a for j in idx for a in range(4)],
                dtype=int,
            )
            self.rings.append(dict(v=v, idx=np.asarray(idx, int), u=u, target=target, hard=hard, A0=A0, G=G, loc=loc, row=r))
            for a in range(G.shape[0]):
                for b in range(G.shape[1]):
                    if G[a, b] != 0.0:
                        rows.append(r + a)
                        cols.append(int(loc[b]))
                        vals.append(G[a, b])
            r += G.shape[0]
        self.nrow = r
        self.u = [np.zeros(rg["G"].shape[0]) for rg in self.rings]
        A = sp.coo_matrix((vals, (rows, cols)), shape=(max(r, 1), 7 * m.n)).tocsr()
        self.A = A
        self.factor = spla.factorized((mass * sp.eye(7 * m.n, format="csc") + (A.T @ A)).tocsc())
        self.M_s = mass * self.s

    def miss(self, X, Y):
        N = _normals(Y)
        acc = []
        for rg in self.rings:
            v, idx = rg["v"], rg["idx"]
            sh = ring_shape(X[v], X[idx], N[v], N[idx], rg["u"])
            acc.extend(np.array(sh)[list(rg["hard"])] - rg["target"])
        a = np.array(acc) if acc else np.zeros(1)
        return float(np.sqrt(np.mean(a * a)))

    def project(self, X, Y):
        p = np.zeros(self.nrow)
        q = pack(X, Y)
        for e, rg in enumerate(self.rings):
            G, loc = rg["G"], rg["loc"]
            delta = np.linalg.lstsq(G, self.u[e], rcond=None)[0] if G.size else np.zeros(loc.size)
            z = q[loc] + delta
            m = len(rg["idx"])
            npos = 3 * (1 + m)
            xv, xr = z[0:3], z[3:npos].reshape(m, 3)
            Yv, Yr = z[npos : npos + 4], z[npos + 4 :].reshape(m, 4)
            (xv, xr, Yv, Yr), _ = project_ring(
                xv, xr, Yv, Yr, rg["u"], rg["hard"], rg["target"], w_S=self.w_S, A0=rg["A0"]
            )
            landed = np.concatenate([xv, xr.ravel(), Yv, Yr.ravel()])
            p[rg["row"] : rg["row"] + G.shape[0]] = G @ landed
        return p

    def step(self, X, Y):
        p = self.project(X, Y)
        u = np.zeros(self.nrow)
        for rg, ue in zip(self.rings, self.u):
            u[rg["row"] : rg["row"] + ue.size] = ue
        qn = self.factor(self.M_s + self.A.T @ (p - u))
        resid = self.A @ qn - p
        for rg, ue in zip(self.rings, self.u):
            ue += resid[rg["row"] : rg["row"] + ue.size]
        return unpack(qn, self.n)


def run(which="all"):
    X, F, _ = ops.torus(1.0, 0.35, 8, 4)
    m = ops.build_mesh(F, len(X))
    Y = quat_from_normal(dp.vertex_normals(m, X))
    N = _normals(Y)
    rings = closed_rings(m, X, N)
    H = np.zeros(m.n)
    for v, idx in rings.items():
        u, _, _ = rest_spokes(X[v], X[idx], N[v])
        H[v] = ring_shape(X[v], X[idx], N[v], N[idx], u)[0]
    a0 = area_of(m, X)

    if which not in ("all", "cmc"):
        hold = None
    else:
        hold = ShapeADMM(m, X, Y, "cmc", H_star=H)
    if hold is not None:
        X1, Y1 = hold.step(X, Y)
        drift = np.linalg.norm(pack(X1, Y1) - pack(X, Y))
        print(f"cmc feasible drift {drift:.3e}  rings {len(hold.rings)}")
        assert drift < 1e-6, drift

        rng = np.random.default_rng(1)
        Xp = X + 0.02 * rng.normal(size=X.shape)
        drive = ShapeADMM(m, Xp, Y, "cmc", H_star=H, mass=1e-2)
        miss0 = drive.miss(Xp, Y)
        Xd, Yd = Xp, Y
        for _ in range(6):
            Xd, Yd = drive.step(Xd, Yd)
        miss1 = drive.miss(Xd, Yd)
        af = area_of(m, Xd)
        print(f"cmc drive  |H-H★| {miss0:.4f} -> {miss1:.4f}  area {af / a0:.3f}")
        assert af > 0.65 * a0, (af, a0)
        assert miss1 < miss0 * 0.5, (miss1, miss0)

    if which not in ("all", "armon"):
        print("shape projection ADMM passed")
        return

    arm = ShapeADMM(m, X, Y, "armon", k0=0.0, w_S=1.0)
    Xa, Ya = arm.step(X, Y)
    drift = np.linalg.norm(pack(Xa, Ya) - pack(X, Y))
    print(f"armon k0=0 drift {drift:.3e}")
    assert drift < 1e-6, drift

    arm = ShapeADMM(m, X, Y, "armon", k0=0.15, w_S=4.0, mass=1e-2)
    miss0 = arm.miss(X, Y)
    Xd, Yd = X, Y
    for _ in range(4):
        Xd, Yd = arm.step(Xd, Yd)
    miss1 = arm.miss(Xd, Yd)
    af = area_of(m, Xd)
    print(f"armon k0=0.15  |C| {miss0:.4f} -> {miss1:.4f}  area {af / a0:.3f}")
    assert af > 0.65 * a0, (af, a0)
    assert miss1 < miss0, (miss1, miss0)
    print("shape projection ADMM passed")


if __name__ == "__main__":
    import sys

    run(sys.argv[1] if len(sys.argv) > 1 else "all")
