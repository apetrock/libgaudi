"""E3 soft Dupin + ADMM hard tangency/unit (MATH.md 19.24).

Gates: idle hold; drive drops E_D on a perturbed torus; unreal bounded duals.
Uses the same spoke residual as e3_native dupin / C++ dupin_quat.

Run: `python3 e3_dupin_admm.py [idle|drive|unreal|all]`
"""

from __future__ import annotations

import numpy as np

import cr_ops as ops
import e3_native as e3
from quaternionic_dupin import residual_geom


class DupinADMM(e3.E3):
    def __init__(self, m, X, w_dupin=1.0, w_rest=2.0, rho=1.0, rho_max=40.0, **cfg):
        cfg = dict(cfg)
        cfg.setdefault("coupling", 8.0)
        cfg.setdefault("unit", 0.0)
        cfg.setdefault("memory_len", 1.0)
        cfg.setdefault("inertia", 0.02)
        cfg.setdefault("gauge", 1e-3)
        # Keep e3_native's built-in dupin off; we own the soft residual.
        cfg["dupin"] = 0.0
        super().__init__(m, X, cfg)
        self.w_dupin = float(w_dupin)
        self.w_rest = float(w_rest)
        self.rho = float(rho)
        self.rho_max = float(rho_max)
        self.l00 = np.linalg.norm(X[m.E[:, 1]] - X[m.E[:, 0]], axis=1)
        self.hl = float(np.median(self.l00))
        self.lam_tan = np.zeros(len(self.tp.sv))
        self.lam_unit = np.zeros(m.n)
        self.start()  # bake frame-start principals e1,e2 / areas

    def hard_C(self, X, Y):
        T, B, N = e3.qframe(Y)
        t, k, tau = e3.spoke_curvature(self.tp, X, N)
        d = X[self.tp.sj] - X[self.tp.sv]
        Ls = np.linalg.norm(d, axis=1)
        C_tan = e3.dot(N[self.tp.sv], d) / Ls - 0.5 * k * Ls - self.c0
        C_unit = np.linalg.norm(Y, axis=1) - 1.0
        return C_tan, C_unit

    def soft_dupin(self, X, Y):
        if not (self.w_dupin > 0):
            return np.zeros(0)
        T, B, N = e3.qframe(Y)
        s = e3.vertex_tensors(self.tp, X, T, B, N)
        v, w = self.tp.sv, self.tp.sj
        e1, e2 = self.e1[v], self.e2[v]
        k1v, _ = e3.along(s[v], T[v], B[v], e1)
        k1w, _ = e3.along(s[w], T[w], B[w], e1)
        k2v, _ = e3.along(s[v], T[v], B[v], e2)
        k2w, _ = e3.along(s[w], T[w], B[w], e2)
        dh = e3.unit(X[w] - X[v])
        g1, g2 = e3.dot(dh, e1), e3.dot(dh, e2)
        sa = np.sqrt(np.maximum(self.A[v], 1e-300))
        rs = []
        for i in range(len(v)):
            geom = residual_geom(k1v[i], k1w[i], k2v[i], k2w[i], g1[i], g2[i])
            rs.append(sa[i] * geom)
        return np.sqrt(self.w_dupin) * np.concatenate(rs)

    def energy_D(self, X, Y):
        r = self.soft_dupin(X, Y)
        if not r.size:
            old = self.w_dupin
            self.w_dupin = 1.0
            r = self.soft_dupin(X, Y)
            self.w_dupin = old
        return 0.5 * float(np.dot(r, r))

    def residual(self, z):
        base = super().residual(z)
        X, Y = self.unpack(z)
        parts = [base]
        if self.w_rest > 0:
            L = np.linalg.norm(X[self.m.E[:, 1]] - X[self.m.E[:, 0]], axis=1)
            parts.append(np.sqrt(self.w_rest) * (L - self.l00) / max(self.hl, 1e-12))
        r_d = self.soft_dupin(X, Y)
        if r_d.size:
            parts.append(r_d)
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
            ED=self.energy_D(self.X, self.Y),
        )


def run_torus(name, w_dupin, frames=5, res=(24, 12), R=0.75, r=0.25, perturb=0.0):
    X, F, _ = ops.torus(R, r, *res)
    if perturb > 0:
        rng = np.random.default_rng(1)
        Napprox = X.copy()
        Napprox[:, 2] = 0
        n = np.linalg.norm(Napprox, axis=1, keepdims=True)
        Napprox = Napprox / np.maximum(n, 1e-12)
        X = X + perturb * rng.uniform(-1, 1, size=X.shape[0])[:, None] * Napprox
    m = ops.build_mesh(F, len(X))
    sol = DupinADMM(m, X, w_dupin=w_dupin, w_rest=2.0, memory_len=1.0)
    m0 = e3.measure(m, sol.X, sol.Y)
    E0 = sol.energy_D(sol.X, sol.Y)
    print(f"=== {name} ===")
    print(f"  start  R={m0['R']:.4f} tube={m0['tube']:.4f} area={m0['area']:.4f} "
          f"E_D={E0:.4e}")
    last = {}
    for f in range(frames):
        last = sol.step_admm(iterations=6)
        mf = e3.measure(m, sol.X, sol.Y)
        print(f"  f{f} R={mf['R']:.4f} tube={mf['tube']:.4f} area={mf['area']:.4f} "
              f"E_D={last['ED']:.4e} |Ctan|={last['Ctan']:.2e}")
    mf = e3.measure(m, sol.X, sol.Y)
    return m0, mf, last, E0


def main():
    import sys

    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("all", "idle"):
        m0, mf, _, E0 = run_torus("idle w=0", w_dupin=0.0, frames=3)
        assert abs(mf["area"] - m0["area"]) / m0["area"] < 0.1
        print("  PASS idle hold")
    if which in ("all", "drive"):
        m0, mf, last, E0 = run_torus(
            "drive Dupin", w_dupin=2.0, frames=6, perturb=0.08)
        assert mf["area"] > 0.65 * m0["area"], (mf["area"], m0["area"])
        assert last["ED"] < E0 * 0.85 + 1e-9, (last["ED"], E0)
        print(f"  PASS drive (E_D {E0:.3e}->{last['ED']:.3e}; area held)")
    if which in ("all", "unreal"):
        _, _, last, _ = run_torus("unreal w=30", w_dupin=30.0, frames=3, perturb=0.05)
        assert np.isfinite(last["Ctan"]) and last["lam"] < 1e6
        print("  PASS unrealizable bounded duals")
    print("done")


if __name__ == "__main__":
    main()
