"""E3 soft Hopf structure + ADMM hard tangency/unit (MATH.md 19.24).

Run: `python3 e3_hopf_admm.py [idle|drive|unreal|all]`
"""

from __future__ import annotations

import numpy as np

import cr_ops as ops
import e3_native as e3
from quaternionic_common import edge_darboux as _edge_L0
from quaternionic_common import immersion_alpha, immersion_kt
from quaternionic_hopf import clifford_Hz


class HopfADMM(e3.E3):
    def __init__(self, m, X, H0=0.0, zabs=0.0, psi=0.25 * np.pi, w_hopf=1.0, w_rest=2.0,
                 rho=1.0, rho_max=40.0, guide_angle=0.0, **cfg):
        cfg = dict(cfg)
        cfg.setdefault("coupling", 8.0)
        cfg.setdefault("unit", 0.0)
        cfg.setdefault("memory_len", 1.0)
        cfg.setdefault("inertia", 0.02)
        cfg.setdefault("gauge", 1e-3)
        super().__init__(m, X, cfg)
        self.H0 = float(H0)
        self.zabs = float(zabs)
        self.psi = float(psi)
        self.w_hopf = float(w_hopf)
        self.w_rest = float(w_rest)
        self.rho = float(rho)
        self.rho_max = float(rho_max)
        self.guide = np.full(m.n, float(guide_angle))
        self.l00 = np.linalg.norm(X[m.E[:, 1]] - X[m.E[:, 0]], axis=1)
        _, _, N = e3.qframe(self.Y)
        ii, jj = m.E[:, 0], m.E[:, 1]
        _, _, self.L0 = _edge_L0(self.X[ii], self.X[jj], N[ii], N[jj])
        self.hl = float(np.median(self.l00))
        self.lam_tan = np.zeros(len(self.tp.sv))
        self.lam_unit = np.zeros(m.n)

    def hard_C(self, X, Y):
        T, B, N = e3.qframe(Y)
        t, k, tau = e3.spoke_curvature(self.tp, X, N)
        d = X[self.tp.sj] - X[self.tp.sv]
        Ls = np.linalg.norm(d, axis=1)
        C_tan = e3.dot(N[self.tp.sv], d) / Ls - 0.5 * k * Ls - self.c0
        C_unit = np.linalg.norm(Y, axis=1) - 1.0
        return C_tan, C_unit

    def soft_hopf(self, X, Y):
        if not (self.w_hopf > 0):
            return np.zeros(0)
        i, j = self.m.E[:, 0], self.m.E[:, 1]
        rs = []
        for e in range(len(i)):
            L0 = float(self.L0[e])
            kn, tg, *_ = immersion_kt(X[i[e]], X[j[e]], Y[i[e]], Y[j[e]], L0)
            alpha = immersion_alpha(X[i[e]], X[j[e]], Y[i[e]], Y[j[e]], float(self.guide[i[e]]))
            phase = 2.0 * (alpha - self.psi)
            geom = np.zeros(3)
            geom[0] = (kn - self.H0) - self.zabs * np.sin(phase)
            geom[1] = tg - self.zabs * np.cos(phase)
            rs.append(np.sqrt(max(self.w_hopf * L0, 0.0)) * geom)
        return np.concatenate(rs)

    def residual(self, z):
        base = super().residual(z)
        X, Y = self.unpack(z)
        parts = [base]
        if self.w_rest > 0:
            L = np.linalg.norm(X[self.m.E[:, 1]] - X[self.m.E[:, 0]], axis=1)
            parts.append(np.sqrt(self.w_rest) * (L - self.l00) / max(self.hl, 1e-12))
        r_h = self.soft_hopf(X, Y)
        if r_h.size:
            parts.append(r_h)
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
            lam=float(max(np.max(np.abs(self.lam_tan)) if self.lam_tan.size else 0.0,
                          np.max(np.abs(self.lam_unit)) if self.lam_unit.size else 0.0)),
            rho=self.rho,
        )


def run_case(name, H0, zabs, w_hopf, frames=4, res=(24, 12)):
    X, F, _ = ops.torus(0.75, 0.25, *res)
    m = ops.build_mesh(F, len(X))
    sol = HopfADMM(m, X, H0=H0, zabs=zabs, w_hopf=w_hopf, w_rest=2.0, memory_len=1.0)
    m0 = e3.measure(m, sol.X, sol.Y)
    print(f"=== {name} ===")
    print(f"  start  R={m0['R']:.4f} tube={m0['tube']:.4f} area={m0['area']:.4f}")
    last = {}
    for f in range(frames):
        last = sol.step_admm(iterations=6)
        mf = e3.measure(m, sol.X, sol.Y)
        print(f"  f{f} R={mf['R']:.4f} tube={mf['tube']:.4f} area={mf['area']:.4f} "
              f"|Ctan|={last['Ctan']:.2e} |lam|={last['lam']:.2e}")
    return m0, e3.measure(m, sol.X, sol.Y), last


def main():
    import sys

    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    Hc, zc = clifford_Hz()
    if which in ("all", "idle"):
        m0, mf, _ = run_case("idle w=0", Hc, zc, 0.0)
        assert abs(mf["area"] - m0["area"]) / m0["area"] < 0.1
        print("  PASS idle hold")
    if which in ("all", "drive"):
        m0, mf, _ = run_case(f"drive Clifford H={Hc:.3f} z={zc:.3f}", Hc, zc, 1.0)
        assert mf["area"] > 0.65 * m0["area"], (mf["area"], m0["area"])
        print("  PASS drive without area collapse")
    if which in ("all", "unreal"):
        _, _, st = run_case("unreal H=20 z=20", 20.0, 20.0, 4.0, frames=3)
        assert np.isfinite(st["Ctan"]) and st["lam"] < 1e6
        print("  PASS unrealizable bounded duals")
    print("done")


if __name__ == "__main__":
    main()
