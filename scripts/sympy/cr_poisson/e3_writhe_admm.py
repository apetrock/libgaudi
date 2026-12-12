"""E3 writhe cross on the one-ring shape operator (MATH.md 19.24).

β★ = 0 holds a torus of revolution (∇κ₂ along the tight principal).
A nonzero β★ tilts that gradient and lifts the core out of its plane.

Run: `python3 e3_writhe_admm.py [hold|coil|all]`
"""

from __future__ import annotations

import numpy as np

import cr_ops as ops
import e3_native as e3
from e3_chiral_admm import quat_from_frame
from quaternionic_common import closed_rings, frame_axes, rest_spokes, ring_frame
from quaternionic_writhe import _grad


def torus(R=1.0, r=0.35, nu=12, nv=6):
    X, F, phi = ops.torus(R, r, nu, nv)
    return X, ops.build_mesh(F, len(X)), phi, nu, nv


def core_plane_rms(X, nu, nv):
    """Tube centers (one per major step) and their distance to a best-fit plane."""
    centers = np.array([X[i * nv:(i + 1) * nv].mean(axis=0) for i in range(nu)])
    c = centers.mean(axis=0)
    _, _, vt = np.linalg.svd(centers - c, full_matrices=False)
    normal = vt[-1]
    return float(np.sqrt(np.mean(np.dot(centers - c, normal) ** 2))), float(
        np.mean(np.linalg.norm(centers - c, axis=1))
    )


class WritheADMM(e3.E3):
    def __init__(self, m, X, beta=0.0, w=1.0, rho=1.0, rho_max=40.0, **cfg):
        cfg = dict(cfg)
        cfg.setdefault("coupling", 4.0)
        cfg.setdefault("unit", 0.0)
        cfg.setdefault("memory_len", 1.0)
        cfg.setdefault("inertia", 1e-3)
        cfg.setdefault("gauge", 1e-3)
        super().__init__(m, X, cfg)
        self.beta = float(beta)
        self.w = float(w)
        self.rho = float(rho)
        self.rho_max = float(rho_max)
        N = e3.unit(np.asarray(__import__("dupin_poisson").vertex_normals(m, X)))
        T = np.zeros_like(X)
        T[:, 0] = 1.0
        T = e3.unit(T - e3.dot(T, N)[:, None] * N)
        self.Y = quat_from_frame(T, np.cross(N, T), N)
        self._bake(X, N)
        self.lam_tan = np.zeros(len(self.tp.sv))
        self.lam_unit = np.zeros(m.n)

    def _bake(self, X, N):
        rings = closed_rings(self.m, X, N)
        self.rest = {}
        for v, idx in rings.items():
            nv = N[v] / max(np.linalg.norm(N[v]), 1e-300)
            u, _, _ = rest_spokes(X[v], X[idx], nv)
            A = 0.0
            for j in range(len(idx)):
                A += 0.5 * float(np.dot(nv, np.cross(X[idx[j]] - X[v], X[idx[(j + 1) % len(idx)]] - X[v])))
            self.rest[v] = (np.asarray(idx, int), u, abs(A))

    def hard_C(self, X, Y):
        T, B, N = e3.qframe(Y)
        t, k, tau = e3.spoke_curvature(self.tp, X, N)
        d = X[self.tp.sj] - X[self.tp.sv]
        Ls = np.linalg.norm(d, axis=1)
        C_tan = e3.dot(N[self.tp.sv], d) / Ls - 0.5 * k * Ls - self.c0
        C_unit = np.linalg.norm(Y, axis=1) - 1.0
        return C_tan, C_unit

    def soft(self, X, Y):
        if not (self.w > 0) or not self.rest:
            return np.zeros(0)
        N = np.array([frame_axes(q)[2] for q in Y])
        st = {}
        for v, (idx, u, A) in self.rest.items():
            st[v] = ring_frame(X[v], X[idx], N[v], N[idx], u)
        scale = np.sqrt(self.w)
        rs = np.empty(len(self.rest))
        for k, (v, (idx, u, A)) in enumerate(self.rest.items()):
            g = _grad(X[v], X[idx], st[v]["n"], st[v]["k_loose"], np.array([st[int(w)]["k_loose"] for w in idx]))
            e2 = np.cross(st[v]["n"], st[v]["e1"])
            ehat = np.cos(self.beta) * st[v]["e1"] + np.sin(self.beta) * e2
            rs[k] = scale * np.sqrt(max(A, 0.0)) * float(np.dot(st[v]["n"], np.cross(g, ehat)))
        return rs

    def residual(self, z):
        base = super().residual(z)
        X, Y = self.unpack(z)
        parts = [base, self.soft(X, Y)]
        C_tan, C_unit = self.hard_C(X, Y)
        parts.append(np.sqrt(self.rho) * (C_tan + self.lam_tan / max(self.rho, 1e-12)))
        parts.append(np.sqrt(self.rho) * (C_unit + self.lam_unit / max(self.rho, 1e-12)))
        return np.concatenate(parts)

    def step_admm(self, iterations=4):
        self.pattern = None
        st = self.step(iterations=iterations)
        C_tan, C_unit = self.hard_C(self.X, self.Y)
        self.lam_tan = self.lam_tan + self.rho * C_tan
        self.lam_unit = self.lam_unit + self.rho * C_unit
        self.rho = min(self.rho_max, self.rho * 1.05)
        return st


def run(name, beta, frames=2):
    X, m, phi, nu, nv = torus()
    sol = WritheADMM(m, X, beta=beta, w=2.0)
    h0, rad0 = core_plane_rms(sol.X, nu, nv)
    print(f"=== {name} ===")
    print(f"  start plane-rms={h0:.4e} radius={rad0:.3f}")
    for f in range(frames):
        sol.step_admm(2)
        h, rad = core_plane_rms(sol.X, nu, nv)
        print(f"  f{f} plane-rms={h:.4e} radius={rad:.3f}")
    return h0, core_plane_rms(sol.X, nu, nv)[0]


def main():
    import sys

    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("all", "hold"):
        h0, h1 = run("hold β=0", 0.0)
        assert h1 < max(5e-3, 20 * h0), (h0, h1)
        print("  PASS hold")
    if which in ("all", "coil"):
        h0, h1 = run("coil β=0.5", 0.5)
        print(f"  core plane {h0:.3e} -> {h1:.3e}")
        assert h1 > h0, (h0, h1)
        print("  PASS coil lifts the core")
    print("done")


if __name__ == "__main__":
    main()
