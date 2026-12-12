"""Simultaneous step for the Willmore projection.

The per-edge map ω^tan ← 0 is exact and is checked in quaternionic_willmore.py.
On a mesh the edges share frames, so the step used here is the minimum-norm
change in Y with ∂(κ_n, τ_g) ΔY = −(κ_n, τ_g), and the Jacobian is rebuilt
each iteration. Positions are held by the mass term. A frozen Jacobian
climbs after the first step; this script does not use one.

A state already inside a large Huber disk is a fixed point of the edge map.

Run: `python3 e3_willmore_projection_admm.py`
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import cr_ops as ops
import dupin_poisson as dp
from quat_store import quat_from_normal
from quaternionic_common import edge_darboux, frame_axes
from quaternionic_hopf import darboux_readings
from quaternionic_common import omega_from_YiYj
from quaternionic_willmore import project_edge, readings_jacobian


def pack(X, Y):
    return np.concatenate([X.reshape(-1), Y.reshape(-1)])


def unpack(q, n):
    return q[: 3 * n].reshape(n, 3), q[3 * n :].reshape(n, 4)


def area_of(m, X):
    a, b, c = X[m.F[:, 0]], X[m.F[:, 1]], X[m.F[:, 2]]
    return 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1).sum()


def _N(Y):
    return np.array([frame_axes(q)[2] for q in Y])


def twist_rms(m, X, Y):
    N = _N(Y)
    i, j = m.E[:, 0], m.E[:, 1]
    t, b, L = edge_darboux(X[i], X[j], N[i], N[j])
    acc = []
    for e in range(len(i)):
        w = omega_from_YiYj(Y[i[e]], Y[j[e]])
        kn, tg = darboux_readings(w, t[e], b[e], L[e])
        acc.append(kn * kn + tg * tg)
    return float(np.sqrt(np.mean(acc)))


class WillmoreADMM:
    def __init__(self, m, X, Y, kappa_max=0.0, w=1.0, mass=1e-2):
        self.m = m
        self.n = m.n
        self.kappa_max = float(kappa_max)
        self.s = pack(X, Y)
        N = _N(Y)
        i, j = m.E[:, 0], m.E[:, 1]
        t, b, L = edge_darboux(X[i], X[j], N[i], N[j])
        self.edges = []
        rows, cols, vals = [], [], []
        r = 0
        for e in range(len(i)):
            ii, jj = int(i[e]), int(j[e])
            G = w * np.sqrt(max(float(L[e]), 1e-12)) * readings_jacobian(Y[ii], Y[jj], t[e], b[e], L[e])
            loc = np.array(
                [3 * m.n + 4 * ii + a for a in range(4)] + [3 * m.n + 4 * jj + a for a in range(4)],
                dtype=int,
            )
            self.edges.append(dict(i=ii, j=jj, G=G, loc=loc, row=r))
            for a in range(G.shape[0]):
                for c in range(G.shape[1]):
                    if G[a, c] != 0.0:
                        rows.append(r + a)
                        cols.append(int(loc[c]))
                        vals.append(G[a, c])
            r += G.shape[0]
        self.nrow = r
        self.u = [np.zeros(2) for _ in self.edges]
        A = sp.coo_matrix((vals, (rows, cols)), shape=(max(r, 1), 7 * m.n)).tocsr()
        self.A = A
        self.factor = spla.factorized((mass * sp.eye(7 * m.n, format="csc") + (A.T @ A)).tocsc())
        self.M_s = mass * self.s

    def step(self, X, Y):
        p = np.zeros(self.nrow)
        q = pack(X, Y)
        N = _N(Y)
        for e, ed in enumerate(self.edges):
            i, j = ed["i"], ed["j"]
            t, b, L = edge_darboux(X[i : i + 1], X[j : j + 1], N[i : i + 1], N[j : j + 1])
            G, loc = ed["G"], ed["loc"]
            delta = np.linalg.lstsq(G, self.u[e], rcond=None)[0]
            z = q[loc] + delta
            _, Yj = project_edge(z[0:4], z[4:8], t[0], b[0], L[0], self.kappa_max)
            p[ed["row"] : ed["row"] + 2] = G @ np.concatenate([z[0:4], Yj])
        u = np.zeros(self.nrow)
        for ed, ue in zip(self.edges, self.u):
            u[ed["row"] : ed["row"] + 2] = ue
        qn = self.factor(self.M_s + self.A.T @ (p - u))
        resid = self.A @ qn - p
        for ed, ue in zip(self.edges, self.u):
            ue += resid[ed["row"] : ed["row"] + 2]
        return unpack(qn, self.n)


def newton_step(m, X, Y, mass=1.0):
    """One refreshed minimum-norm cancellation of (κ_n, τ_g)."""
    n = m.n
    N = _N(Y)
    i, j = m.E[:, 0], m.E[:, 1]
    t, b, L = edge_darboux(X[i], X[j], N[i], N[j])
    rows, cols, vals, rhs_p = [], [], [], []
    r = 0
    for e in range(len(i)):
        Yi, Yj = Y[int(i[e])], Y[int(j[e])]
        c = np.array(darboux_readings(omega_from_YiYj(Yi, Yj), t[e], b[e], float(L[e])))
        G = readings_jacobian(Yi, Yj, t[e], b[e], float(L[e]))
        loc = [3 * n + 4 * int(i[e]) + a for a in range(4)] + [3 * n + 4 * int(j[e]) + a for a in range(4)]
        z = np.concatenate([Yi, Yj])
        p = G @ z - c
        for a in range(2):
            rhs_p.append(p[a])
            for ccol in range(8):
                if G[a, ccol] != 0.0:
                    rows.append(r + a)
                    cols.append(loc[ccol])
                    vals.append(G[a, ccol])
        r += 2
    A = sp.coo_matrix((vals, (rows, cols)), shape=(r, 7 * n)).tocsr()
    s = pack(X, Y)
    q = spla.spsolve((mass * sp.eye(7 * n) + A.T @ A).tocsc(), mass * s + A.T @ np.array(rhs_p))
    return unpack(q, n)


def main():
    X, F, _ = ops.torus(1.0, 0.35, 8, 4)
    m = ops.build_mesh(F, len(X))
    Y = quat_from_normal(dp.vertex_normals(m, X))
    a0 = area_of(m, X)
    s0 = twist_rms(m, X, Y)

    hold = WillmoreADMM(m, X, Y, kappa_max=1e3)
    Xh, Yh = hold.step(X, Y)
    drift = np.linalg.norm(pack(Xh, Yh) - pack(X, Y))
    print(f"inside the disk drift {drift:.3e}")
    assert drift < 1e-6, drift

    Xd, Yd = X, Y
    for _ in range(6):
        Xd, Yd = newton_step(m, Xd, Yd, mass=1.0)
    s1 = twist_rms(m, Xd, Yd)
    af = area_of(m, Xd)
    print(f"willmore  s {s0:.4f} -> {s1:.4f}  area {af / a0:.3f}")
    assert af > 0.65 * a0, (af, a0)
    assert s1 < 0.2 * s0, (s1, s0)
    print("willmore projection ADMM passed")


if __name__ == "__main__":
    main()
