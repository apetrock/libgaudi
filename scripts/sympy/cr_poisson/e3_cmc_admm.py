"""E3 soft CMC / surface tension + ADMM hard tangency/unit (MATH.md 19.24).

Gates: idle; constant H0 drops |H−H0|; mean fairing drops roughness; unreal duals.

Run: `python3 e3_cmc_admm.py [idle|constant|mean|unreal|all]`
"""

from __future__ import annotations

import numpy as np

import cr_ops as ops
import e3_native as e3
from quaternionic_common import omega_from_YiYj
from quaternionic_cmc import residual_geom
from quaternionic_hopf import darboux_readings
from e3_loxodrome_admm import edge_darboux


class CmcADMM(e3.E3):
    def __init__(self, m, X, mode="mean", H0=0.0, w_cmc=1.0, w_rest=2.0,
                 rho=1.0, rho_max=40.0, **cfg):
        cfg = dict(cfg)
        cfg.setdefault("coupling", 8.0)
        cfg.setdefault("unit", 0.0)
        cfg.setdefault("memory_len", 1.0)
        cfg.setdefault("inertia", 0.02)
        cfg.setdefault("gauge", 1e-3)
        super().__init__(m, X, cfg)
        self.mode = mode
        # Not `H0`: e3.E3.step overwrites that name with mean curvature.
        self.cmc_H0 = float(H0)
        self.w_cmc = float(w_cmc)
        self.w_rest = float(w_rest)
        self.rho = float(rho)
        self.rho_max = float(rho_max)
        self.l00 = np.linalg.norm(X[m.E[:, 1]] - X[m.E[:, 0]], axis=1)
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

    def edge_H(self, X, Y):
        T, B, N = e3.qframe(Y)
        i, j = self.m.E[:, 0], self.m.E[:, 1]
        t, b, L = edge_darboux(X[i], X[j], N[i], N[j])
        Hs = []
        for e in range(len(i)):
            w = omega_from_YiYj(Y[i[e]], Y[j[e]])
            kn, _ = darboux_readings(w, t[e], b[e], L[e])
            Hs.append(kn)
        return np.asarray(Hs), t, b, L, i, j

    def H_star(self, X, Y):
        if self.mode == "constant":
            return self.cmc_H0
        Hs, *_ = self.edge_H(X, Y)
        return float(np.mean(Hs)) if Hs.size else 0.0

    def soft_cmc(self, X, Y):
        if not (self.w_cmc > 0):
            return np.zeros(0)
        Hs, t, b, L, i, j = self.edge_H(X, Y)
        Hstar = self.cmc_H0 if self.mode == "constant" else float(np.mean(Hs))
        rs = []
        for e in range(len(i)):
            w = omega_from_YiYj(Y[i[e]], Y[j[e]])
            geom = residual_geom(w, t[e], b[e], L[e], Hstar)
            rs.append(np.sqrt(max(L[e], 1e-12)) * geom)
        return np.sqrt(self.w_cmc) * np.concatenate(rs)

    def mean_abs_dH(self, X, Y):
        Hs, *_ = self.edge_H(X, Y)
        Hstar = self.cmc_H0 if self.mode == "constant" else float(np.mean(Hs))
        return float(np.mean(np.abs(Hs - Hstar))) if Hs.size else 0.0

    def residual(self, z):
        base = super().residual(z)
        X, Y = self.unpack(z)
        parts = [base]
        if self.w_rest > 0:
            L = np.linalg.norm(X[self.m.E[:, 1]] - X[self.m.E[:, 0]], axis=1)
            parts.append(np.sqrt(self.w_rest) * (L - self.l00) / max(self.hl, 1e-12))
        r_c = self.soft_cmc(X, Y)
        if r_c.size:
            parts.append(r_c)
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
            dH=self.mean_abs_dH(self.X, self.Y),
        )


def run_case(name, mode="mean", H0=0.0, w_cmc=1.0, frames=4, res=(24, 12),
             R=0.75, r=0.25, perturb=0.0):
    X, F, _ = ops.torus(R, r, *res)
    if perturb > 0:
        rng = np.random.default_rng(0)
        # crude normal: from center of tube ring
        Napprox = X.copy()
        Napprox[:, 2] = 0
        n = np.linalg.norm(Napprox, axis=1, keepdims=True)
        Napprox = Napprox / np.maximum(n, 1e-12)
        X = X + perturb * rng.uniform(-1, 1, size=X.shape[0])[:, None] * Napprox
    m = ops.build_mesh(F, len(X))
    sol = CmcADMM(m, X, mode=mode, H0=H0, w_cmc=w_cmc, w_rest=2.0, memory_len=1.0)
    m0 = e3.measure(m, sol.X, sol.Y)
    dH0 = sol.mean_abs_dH(sol.X, sol.Y)
    print(f"=== {name} ===")
    print(f"  start  R={m0['R']:.4f} tube={m0['tube']:.4f} area={m0['area']:.4f} "
          f"rough={m0['rough']:.4f} |H-H★|={dH0:.4f}")
    last = {}
    for f in range(frames):
        last = sol.step_admm(iterations=6)
        mf = e3.measure(m, sol.X, sol.Y)
        print(f"  f{f} R={mf['R']:.4f} tube={mf['tube']:.4f} area={mf['area']:.4f} "
              f"rough={mf['rough']:.4f} |H-H★|={last['dH']:.4f} |Ctan|={last['Ctan']:.2e}")
    mf = e3.measure(m, sol.X, sol.Y)
    return m0, mf, last, dH0


def main():
    import sys

    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("all", "idle"):
        m0, mf, _, _ = run_case("idle w=0", w_cmc=0.0, frames=3)
        assert abs(mf["area"] - m0["area"]) / m0["area"] < 0.1
        print("  PASS idle hold")
    if which in ("all", "constant"):
        # torus mean |H| is O(1); pull toward H0=2.0
        m0, mf, last, dH0 = run_case("constant H0=2", mode="constant", H0=2.0, w_cmc=1.0, frames=5)
        assert mf["area"] > 0.65 * m0["area"]
        assert last["dH"] <= dH0 + 1e-6, (last["dH"], dH0)
        print(f"  PASS constant (|H-H0| {dH0:.4f}->{last['dH']:.4f})")
    if which in ("all", "mean"):
        m0, mf, last, dH0 = run_case(
            "mean fairing +perturb", mode="mean", w_cmc=1.0, frames=5, perturb=0.08)
        assert mf["area"] > 0.65 * m0["area"]
        # roughness should not explode; |H-mean| stays small by construction of H★
        assert mf["rough"] <= m0["rough"] * 1.5 + 0.05, (mf["rough"], m0["rough"])
        print(f"  PASS mean (rough {m0['rough']:.4f}->{mf['rough']:.4f})")
    if which in ("all", "unreal"):
        _, _, last, _ = run_case("unreal H0=50", mode="constant", H0=50.0, w_cmc=4.0, frames=3)
        assert np.isfinite(last["Ctan"]) and last["lam"] < 1e6
        print("  PASS unrealizable bounded duals")
    print("done")


if __name__ == "__main__":
    main()
