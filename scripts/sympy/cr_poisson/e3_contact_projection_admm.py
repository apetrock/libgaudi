"""Local-global loop for the store-free contact projections.

One edge projection holds both directed tangencies and the rest length.
One vertex projection holds |Y| = 1 and the twist gauge. The global step is
the projection solver's: (M + A^T A) q = M s + A^T (p - u), then
u += A q - p. A feasible state is a fixed point. A perturbed torus is
compared with Gauss-Newton on the same residuals.

Run: `python3 e3_contact_projection_admm.py`
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import cr_ops as ops
import dupin_poisson as dp
from contact_projection import (
    coupling_jacobian,
    frame_normal,
    gauge_axis,
    project_edge,
    project_unit_gauge,
    tangency,
    tangency_grad,
)
from quat_store import quat_from_normal


def build(nu=8, nv=4):
    X, F, _ = ops.torus(1.0, 0.35, nu, nv)
    m = ops.build_mesh(F, len(X))
    Y = quat_from_normal(dp.vertex_normals(m, X))
    return m, X, Y


def levels(m, X, Y):
    """(ci, cj, length) per edge. ci is T(d, ni, nj) at this state."""
    out = []
    for i, j in m.E:
        na, _ = frame_normal(Y[i])
        nb, _ = frame_normal(Y[j])
        d = X[j] - X[i]
        out.append((tangency(d, na, nb), tangency(-d, nb, na), np.linalg.norm(d)))
    return out


def tangency_rms(m, X, Y, lev):
    acc = []
    for e, (i, j) in enumerate(m.E):
        na, _ = frame_normal(Y[i])
        nb, _ = frame_normal(Y[j])
        d = X[j] - X[i]
        ci, cj, _ = lev[e]
        acc.append(tangency(d, na, nb) - ci)
        acc.append(tangency(-d, nb, na) - cj)
    a = np.array(acc)
    return float(np.sqrt(np.mean(a * a)))


def pack(X, Y):
    return np.concatenate([X.reshape(-1), Y.reshape(-1)])


def unpack(q, n):
    return q[: 3 * n].reshape(n, 3), q[3 * n :].reshape(n, 4)


class ContactADMM:
    """Gradient rows for tangency and length, identity rows for the frame.

    `A` is frozen at the step start, as in `projection_solver`. An edge row
    is `G z = G z*` with `G = dC` at that start and `z*` the local projection
    of the dual-shifted stencil. A vertex row is `Y = Y*` on the unit gauge
    circle. Identity rows on the whole stencil overconstrain the frames, so
    the edge does not pin `Y`, only its constraint gradient.
    """

    def __init__(self, m, X, Y, lev, Y_ref, mass=1e-2, hold=None):
        self.m = m
        self.n = m.n
        self.lev = lev
        self.Y_ref = np.array(Y_ref, float)
        self.s = pack(X, Y) if hold is None else hold
        n, nE = m.n, len(m.E)
        self.local = []
        rows, cols, vals = [], [], []
        r = 0
        self.edge_row0 = []
        self.n_edge = []
        for e, (i, j) in enumerate(m.E):
            ci, cj, L = lev[e]
            _, G = coupling_jacobian(X[i], X[j], Y[i], Y[j], ci, cj, length=L)
            loc = np.array(
                [3 * i + a for a in range(3)]
                + [3 * j + a for a in range(3)]
                + [3 * n + 4 * i + a for a in range(4)]
                + [3 * n + 4 * j + a for a in range(4)],
                dtype=int,
            )
            self.local.append((i, j, G, loc))
            self.edge_row0.append(r)
            self.n_edge.append(G.shape[0])
            for a in range(G.shape[0]):
                for b in range(14):
                    if G[a, b] != 0.0:
                        rows.append(r + a)
                        cols.append(int(loc[b]))
                        vals.append(G[a, b])
            r += G.shape[0]
        self.vert_row0 = r
        for v in range(n):
            for a in range(4):
                rows.append(r)
                cols.append(3 * n + 4 * v + a)
                vals.append(1.0)
                r += 1
        self.nrow = r
        self.u_edge = [np.zeros(k) for k in self.n_edge]
        self.u_vert = np.zeros((n, 4))
        A = sp.coo_matrix((vals, (rows, cols)), shape=(r, 7 * n)).tocsr()
        self.A = A
        self.factor = spla.factorized((mass * sp.eye(7 * n) + A.T @ A).tocsc())
        self.M_s = mass * self.s

    def project(self, X, Y):
        p = np.zeros(self.nrow)
        q = pack(X, Y)
        for e, (i, j, G, loc) in enumerate(self.local):
            u = self.u_edge[e]
            delta = np.linalg.lstsq(G, u, rcond=None)[0]
            z = q[loc] + delta
            ci, cj, L = self.lev[e]
            (ai, aj, Yi, Yj), _ = project_edge(z[0:3], z[3:6], z[6:10], z[10:14], ci, cj, length=L)
            r = self.edge_row0[e]
            p[r : r + G.shape[0]] = G @ np.concatenate([ai, aj, Yi, Yj])
        for v in range(self.n):
            Yv = project_unit_gauge(Y[v] + self.u_vert[v], self.Y_ref[v])
            r = self.vert_row0 + 4 * v
            p[r : r + 4] = Yv
        return p

    def step(self, X, Y):
        p = self.project(X, Y)
        q = pack(X, Y)
        b = self.M_s + self.A.T @ (p - self._u_vec())
        qn = self.factor(b)
        self._scatter_dual(self.A @ qn - p)
        return unpack(qn, self.n)

    def _u_vec(self):
        u = np.zeros(self.nrow)
        for e, k in enumerate(self.n_edge):
            r = self.edge_row0[e]
            u[r : r + k] = self.u_edge[e]
        u[self.vert_row0 :] = self.u_vert.reshape(-1)
        return u

    def _scatter_dual(self, resid):
        for e, k in enumerate(self.n_edge):
            r = self.edge_row0[e]
            self.u_edge[e] += resid[r : r + k]
        self.u_vert += resid[self.vert_row0 :].reshape(self.n, 4)


def gn(m, X, Y, lev, Y_ref, mass=1e-2, iters=8):
    """Gauss-Newton on the same residuals the projections enforce."""
    n = m.n
    q = pack(X, Y)
    s = q.copy()
    for _ in range(iters):
        X, Y = unpack(q, n)
        rows, cols, vals, rhs = [], [], [], []
        r = 0
        for e, (i, j) in enumerate(m.E):
            na, dna = frame_normal(Y[i])
            nb, dnb = frame_normal(Y[j])
            d = X[j] - X[i]
            ci, cj, L = lev[e]
            for sign, ni, nj, dni, dnj, ca in (
                (1, na, nb, dna, dnb, ci),
                (-1, nb, na, dnb, dna, cj),
            ):
                gd, gni, gnj = tangency_grad(sign * d, ni, nj)
                # ∂/∂d_forward = sign * ∂/∂(sign d)
                gdf = sign * gd
                g = np.zeros(7 * n)
                g[3 * i : 3 * i + 3] = -gdf
                g[3 * j : 3 * j + 3] = gdf
                base = 3 * n
                # For sign == 1, ni is vertex i. For sign == -1, ni is vertex j.
                if sign == 1:
                    g[base + 4 * i : base + 4 * i + 4] = gni @ dni
                    g[base + 4 * j : base + 4 * j + 4] = gnj @ dnj
                else:
                    g[base + 4 * j : base + 4 * j + 4] = gni @ dni
                    g[base + 4 * i : base + 4 * i + 4] = gnj @ dnj
                for c in np.flatnonzero(g):
                    rows.append(r)
                    cols.append(int(c))
                    vals.append(g[c])
                rhs.append(tangency(sign * d, ni, nj) - ca)
                r += 1
            # length, (|d| - L) / L
            leng = np.linalg.norm(d)
            if leng > 1e-8:
                uh = d / leng
                gl = np.zeros(7 * n)
                gl[3 * i : 3 * i + 3] = -uh / L
                gl[3 * j : 3 * j + 3] = uh / L
                for c in range(3):
                    rows += [r, r]
                    cols += [3 * i + c, 3 * j + c]
                    vals += [-uh[c] / L, uh[c] / L]
                rhs.append((leng - L) / L)
                r += 1
        for v in range(n):
            yv = Y[v]
            leng = np.linalg.norm(yv)
            base = 3 * n + 4 * v
            if leng > 1e-8:
                for a in range(4):
                    rows.append(r)
                    cols.append(base + a)
                    vals.append(yv[a] / leng)
                rhs.append(leng - 1.0)
                r += 1
            gax = gauge_axis(Y_ref[v])
            for a in range(4):
                rows.append(r)
                cols.append(base + a)
                vals.append(gax[a])
            rhs.append(np.dot(gax, yv))
            r += 1
        J = sp.coo_matrix((vals, (rows, cols)), shape=(r, 7 * n)).tocsr()
        rhs = np.array(rhs)
        H = (J.T @ J + mass * sp.eye(7 * n)).tocsc()
        dz = spla.spsolve(H, -J.T @ rhs + mass * (s - q))
        q = q + dz
    return unpack(q, n)


def run():
    m, X0, Y0 = build()
    lev = levels(m, X0, Y0)
    # Rest is a fixed point of one dual-free step.
    admm = ContactADMM(m, X0, Y0, lev, Y0)
    X1, Y1 = admm.step(X0, Y0)
    drift = np.linalg.norm(X1 - X0) + np.linalg.norm(Y1 - Y0)
    print(f"rest drift {drift:.3e} tangency {tangency_rms(m, X1, Y1, lev):.3e}")
    assert drift < 1e-8

    rng = np.random.default_rng(1)
    scale = 0.02 * np.linalg.norm(X0[m.E[:, 1]] - X0[m.E[:, 0]], axis=1).mean()
    Xp = X0 + rng.normal(size=X0.shape) * scale
    Yp = Y0 + rng.normal(size=Y0.shape) * 0.05
    Yp /= np.linalg.norm(Yp, axis=1)[:, None]
    start = tangency_rms(m, Xp, Yp, lev)
    admm = ContactADMM(m, Xp, Yp, lev, Y0)
    X, Y = Xp, Yp
    hist = [start]
    for _ in range(16):
        X, Y = admm.step(X, Y)
        hist.append(tangency_rms(m, X, Y, lev))
    Xg, Yg = gn(m, Xp, Yp, lev, Y0)
    g = tangency_rms(m, Xg, Yg, lev)
    lengths = np.linalg.norm(X[m.E[:, 1]] - X[m.E[:, 0]], axis=1)
    L0 = np.array([L for _, _, L in lev])
    ynorm = np.linalg.norm(Y, axis=1)
    gauge = np.array([abs(np.dot(gauge_axis(Y0[v]), Y[v])) for v in range(m.n)])
    print("admm tangency " + " ".join(f"{h:.3e}" for h in hist))
    print(f"gn tangency {g:.3e} length rms {(np.linalg.norm((lengths - L0) / L0) / np.sqrt(len(L0))):.3e}")
    print(f"|Y|-1 max {np.max(np.abs(ynorm - 1)):.3e} gauge max {gauge.max():.3e}")
    assert hist[-1] < hist[0] * 0.2
    assert np.max(np.abs(ynorm - 1)) < 1e-3
    assert gauge.max() < 1e-3
    assert np.max(np.abs(lengths - L0) / L0) < 0.05


if __name__ == "__main__":
    run()
