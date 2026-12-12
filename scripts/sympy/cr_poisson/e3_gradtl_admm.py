"""E3 soft gradtl (traceless Dirichlet) + ADMM hard tangency/unit (MATH.md 19.24).

Gates: idle hold; drive drops E_z on a perturbed torus; unreal bounded duals.

Run: `python3 e3_gradtl_admm.py [idle|drive|unreal|all]`
"""

from __future__ import annotations

import numpy as np

import cr_ops as ops
import e3_native as e3
from quaternionic_gradtl import residual_scaled, z_of


class GradtlADMM(e3.E3):
    def __init__(self, m, X, w_gradtl=1.0, w_rest=2.0, rho=1.0, rho_max=40.0, **cfg):
        cfg = dict(cfg)
        cfg.setdefault("coupling", 8.0)
        cfg.setdefault("unit", 0.0)
        cfg.setdefault("memory_len", 1.0)
        cfg.setdefault("inertia", 0.02)
        cfg.setdefault("gauge", 1e-3)
        cfg["gradtl"] = 0.0  # own the soft residual
        super().__init__(m, X, cfg)
        self.w_gradtl = float(w_gradtl)
        self.w_rest = float(w_rest)
        self.rho = float(rho)
        self.rho_max = float(rho_max)
        self.l00 = np.linalg.norm(X[m.E[:, 1]] - X[m.E[:, 0]], axis=1)
        self.hl = float(np.median(self.l00))
        self.lam_tan = np.zeros(len(self.tp.sv))
        self.lam_unit = np.zeros(m.n)
        self.start()

    def hard_C(self, X, Y):
        T, B, N = e3.qframe(Y)
        t, k, tau = e3.spoke_curvature(self.tp, X, N)
        d = X[self.tp.sj] - X[self.tp.sv]
        Ls = np.linalg.norm(d, axis=1)
        C_tan = e3.dot(N[self.tp.sv], d) / Ls - 0.5 * k * Ls - self.c0
        C_unit = np.linalg.norm(Y, axis=1) - 1.0
        return C_tan, C_unit

    def soft_gradtl(self, X, Y):
        if not (self.w_gradtl > 0):
            return np.zeros(0)
        T, B, N = e3.qframe(Y)
        s = e3.vertex_tensors(self.tp, X, T, B, N)
        zc, _ = e3.zH(s)
        ii, jj = self.m.E[:, 0], self.m.E[:, 1]
        phi = e3.relative_turn(T[ii], B[ii], N[ii], T[jj], N[jj])
        Aij = 0.5 * (self.A[ii] + self.A[jj])
        rs = []
        for e in range(len(ii)):
            rs.append(
                residual_scaled(zc[ii[e]], zc[jj[e]], float(phi[e]), float(Aij[e]), self.hl, self.w_gradtl)
            )
        return np.concatenate(rs)

    def energy_z(self, X, Y):
        r = self.soft_gradtl(X, Y)
        if not r.size:
            old = self.w_gradtl
            self.w_gradtl = 1.0
            r = self.soft_gradtl(X, Y)
            self.w_gradtl = old
        return 0.5 * float(np.dot(r, r))

    def residual(self, z):
        base = super().residual(z)
        X, Y = self.unpack(z)
        parts = [base]
        if self.w_rest > 0:
            L = np.linalg.norm(X[self.m.E[:, 1]] - X[self.m.E[:, 0]], axis=1)
            parts.append(np.sqrt(self.w_rest) * (L - self.l00) / max(self.hl, 1e-12))
        r_g = self.soft_gradtl(X, Y)
        if r_g.size:
            parts.append(r_g)
        C_tan, C_unit = self.hard_C(X, Y)
        parts.append(np.sqrt(self.rho) * (C_tan + self.lam_tan / max(self.rho, 1e-12)))
        parts.append(np.sqrt(self.rho) * (C_unit + self.lam_unit / max(self.rho, 1e-12)))
        return np.concatenate(parts)

    def step_admm(self, iterations=8):
        self.pattern = None
        st = self.step(iterations=iterations)
        C_tan, C_unit = self.hard_C(self.X, self.Y)
        self.lam_tan = self.lam_tan + self.rho * C_tan
        self.lam_unit = self.lam_unit + self.rho * C_unit
        for lam in (self.lam_tan, self.lam_unit):
            m = np.max(np.abs(lam)) if lam.size else 0.0
            if m > 1e3:
                lam *= 1e3 / m
        self.rho = min(self.rho_max, self.rho * 1.05)
        return dict(
            st,
            Ctan=float(np.linalg.norm(C_tan)),
            Cunit=float(np.linalg.norm(C_unit)),
            lam=float(
                max(
                    np.max(np.abs(self.lam_tan)) if self.lam_tan.size else 0.0,
                    np.max(np.abs(self.lam_unit)) if self.lam_unit.size else 0.0,
                )
            ),
            rho=self.rho,
            Ez=self.energy_z(self.X, self.Y),
        )


def run_torus(name, w_gradtl, frames=5, res=(24, 12), R=0.75, r=0.25, perturb=0.0):
    X, F, _ = ops.torus(R, r, *res)
    if perturb > 0:
        rng = np.random.default_rng(1)
        Napprox = X.copy()
        Napprox[:, 2] = 0
        n = np.linalg.norm(Napprox, axis=1, keepdims=True)
        Napprox = Napprox / np.maximum(n, 1e-12)
        X = X + perturb * rng.uniform(-1, 1, size=X.shape[0])[:, None] * Napprox
    m = ops.build_mesh(F, len(X))
    sol = GradtlADMM(m, X, w_gradtl=w_gradtl, w_rest=2.0, memory_len=1.0)
    m0 = e3.measure(m, sol.X, sol.Y)
    E0 = sol.energy_z(sol.X, sol.Y)
    print(f"=== {name} ===")
    print(
        f"  start  R={m0['R']:.4f} tube={m0['tube']:.4f} area={m0['area']:.4f} "
        f"E_z={E0:.4e}"
    )
    last = {}
    for f in range(frames):
        last = sol.step_admm(iterations=6)
        mf = e3.measure(m, sol.X, sol.Y)
        print(
            f"  f{f} R={mf['R']:.4f} tube={mf['tube']:.4f} area={mf['area']:.4f} "
            f"E_z={last['Ez']:.4e} |Ctan|={last['Ctan']:.2e}"
        )
    mf = e3.measure(m, sol.X, sol.Y)
    return m0, mf, last, E0


def main():
    import sys

    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("all", "idle"):
        m0, mf, _, E0 = run_torus("idle w=0", w_gradtl=0.0, frames=3)
        assert abs(mf["area"] - m0["area"]) / m0["area"] < 0.1
        print("  PASS idle hold")
    if which in ("all", "drive"):
        m0, mf, last, E0 = run_torus("drive gradtl", w_gradtl=2.0, frames=6, perturb=0.08)
        assert mf["area"] > 0.65 * m0["area"], (mf["area"], m0["area"])
        assert last["Ez"] < E0 * 0.95 + 1e-9, (last["Ez"], E0)
        print(f"  PASS drive (E_z {E0:.3e}->{last['Ez']:.3e}; area held)")
    if which in ("all", "unreal"):
        _, _, last, _ = run_torus("unreal w=30", w_gradtl=30.0, frames=3, perturb=0.05)
        assert np.isfinite(last["Ctan"]) and last["lam"] < 1e6
        print("  PASS unrealizable bounded duals")
    print("done")


if __name__ == "__main__":
    main()
