"""E3 geometry-aware pitchfork + ADMM hard tangency/unit (MATH.md 19.24).

Per-edge τ_c = γ · max(ε, ½(|κ_n,i|+|κ_n,j|)) from frame-start fits.
drive dimensionless: |drive|<1 sub, |drive|>1 super. Pearling H0_e = ½(H_i+H_j).

Run: `python3 e3_twist_bifurcation_admm.py [idle|sub|super|unreal|all|michell|…]`
"""

from __future__ import annotations

import numpy as np

import cr_ops as ops
import e3_native as e3
from quaternionic_common import edge_darboux as _edge_L0
from quaternionic_common import immersion_kt
from quaternionic_twist_bifurcation import KINDS, MICHELL_GAMMA


def bake_edge_thresholds(m, tp, X, Y, gamma=MICHELL_GAMMA, eps=1e-3):
    """Frozen per-edge τ_c and H0 from start fits."""
    T, B, N = e3.qframe(Y)
    S = e3.vertex_tensors(tp, X, T, B, N)
    _, H = e3.zH(S)
    i, j = m.E[:, 0], m.E[:, 1]
    t, b, L = _edge_L0(X[i], X[j], N[i], N[j])
    kn_i, _ = e3.along(S[i], T[i], B[i], t)
    kn_j, _ = e3.along(S[j], T[j], B[j], t)
    kappa = 0.5 * (np.abs(kn_i) + np.abs(kn_j))
    tau_c = gamma * np.maximum(eps, kappa)
    H0 = 0.5 * (H[i] + H[j])
    return tau_c, H0


class BifurADMM(e3.E3):
    def __init__(self, m, X, drive=1.0, mu=1.0, lam=1.0, w_bifur=1.0, w_rest=2.0,
                 kind="michell", michell_gamma=MICHELL_GAMMA, rho=1.0, rho_max=40.0, **cfg):
        cfg = dict(cfg)
        cfg.setdefault("coupling", 8.0)
        cfg.setdefault("unit", 0.0)
        cfg.setdefault("memory_len", 1.0)
        cfg.setdefault("inertia", 0.02)
        cfg.setdefault("gauge", 1e-3)
        super().__init__(m, X, cfg)
        self.drive = float(drive)
        self.mu = float(mu)
        self.lam = float(lam)
        self.w_bifur = float(w_bifur)
        self.w_rest = float(w_rest)
        self.kind = kind
        self.michell_gamma = float(michell_gamma)
        self.rho = float(rho)
        self.rho_max = float(rho_max)
        self.l00 = np.linalg.norm(X[m.E[:, 1]] - X[m.E[:, 0]], axis=1)
        _, _, N = e3.qframe(self.Y)
        ii, jj = m.E[:, 0], m.E[:, 1]
        _, _, self.L0 = _edge_L0(self.X[ii], self.X[jj], N[ii], N[jj])
        self.hl = float(np.median(self.l00))
        self.lam_tan = np.zeros(len(self.tp.sv))
        self.lam_unit = np.zeros(m.n)
        self.tau_c, self.H0e = bake_edge_thresholds(m, self.tp, self.X, self.Y, self.michell_gamma)

    def hard_C(self, X, Y):
        T, B, N = e3.qframe(Y)
        t, k, tau = e3.spoke_curvature(self.tp, X, N)
        d = X[self.tp.sj] - X[self.tp.sv]
        Ls = np.linalg.norm(d, axis=1)
        C_tan = e3.dot(N[self.tp.sv], d) / Ls - 0.5 * k * Ls - self.c0
        C_unit = np.linalg.norm(Y, axis=1) - 1.0
        return C_tan, C_unit

    def soft_bifur(self, X, Y):
        if not (self.w_bifur > 0):
            return np.zeros(0)
        i, j = self.m.E[:, 0], self.m.E[:, 1]
        rs = []
        for e in range(len(i)):
            L0 = float(self.L0[e])
            kn, tg, *_ = immersion_kt(X[i[e]], X[j[e]], Y[i[e]], Y[j[e]], L0)
            H0 = float(self.H0e[e]) if self.kind == "pearling" else 0.0
            if self.kind in ("von_karman", "pearling"):
                s = kn - (H0 if self.kind == "pearling" else 0.0)
            else:
                s = tg
            a = self.mu * float(self.tau_c[e]) ** 2 * (1.0 - self.drive ** 2)
            geom = np.zeros(3)
            if a >= 0:
                geom[0] = np.sqrt(max(a, 0.0)) * s
                geom[1] = np.sqrt(0.5 * self.lam) * s * s
            else:
                geom[0] = np.sqrt(0.5 * self.lam) * (s * s + a / self.lam)
            rs.append(np.sqrt(max(self.w_bifur * L0, 0.0)) * geom)
        return np.concatenate(rs)

    def mean_abs_s(self, X, Y):
        i, j = self.m.E[:, 0], self.m.E[:, 1]
        vals = []
        for e in range(len(i)):
            kn, tg, *_ = immersion_kt(X[i[e]], X[j[e]], Y[i[e]], Y[j[e]], float(self.L0[e]))
            if self.kind == "pearling":
                s = kn - float(self.H0e[e])
            elif self.kind == "von_karman":
                s = kn
            else:
                s = tg
            vals.append(abs(s))
        return float(np.mean(vals)) if vals else 0.0

    def residual(self, z):
        base = super().residual(z)
        X, Y = self.unpack(z)
        parts = [base]
        if self.w_rest > 0:
            L = np.linalg.norm(X[self.m.E[:, 1]] - X[self.m.E[:, 0]], axis=1)
            parts.append(np.sqrt(self.w_rest) * (L - self.l00) / max(self.hl, 1e-12))
        r_b = self.soft_bifur(X, Y)
        if r_b.size:
            parts.append(r_b)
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
            s=self.mean_abs_s(self.X, self.Y),
            tc=float(np.mean(self.tau_c)),
        )


def run_case(name, drive, w_bifur, kind="michell", frames=4, res=(24, 12)):
    X, F, _ = ops.torus(0.75, 0.25, *res)
    m = ops.build_mesh(F, len(X))
    sol = BifurADMM(m, X, drive=drive, w_bifur=w_bifur, w_rest=2.0, kind=kind, memory_len=1.0)
    m0 = e3.measure(m, sol.X, sol.Y)
    s0 = sol.mean_abs_s(sol.X, sol.Y)
    print(f"=== {name} ===")
    print(f"  start  R={m0['R']:.4f} tube={m0['tube']:.4f} area={m0['area']:.4f} "
          f"|s|={s0:.4f} mean τ_c={np.mean(sol.tau_c):.4f}")
    last = {}
    for f in range(frames):
        last = sol.step_admm(iterations=6)
        mf = e3.measure(m, sol.X, sol.Y)
        print(f"  f{f} R={mf['R']:.4f} tube={mf['tube']:.4f} area={mf['area']:.4f} "
              f"|s|={last['s']:.4f} |Ctan|={last['Ctan']:.2e} |lam|={last['lam']:.2e}")
    return m0, e3.measure(m, sol.X, sol.Y), last, s0


def run_kind_suite(kind):
    m0, mf, _, _ = run_case(f"{kind} idle", drive=0.5, w_bifur=0.0, kind=kind)
    assert abs(mf["area"] - m0["area"]) / m0["area"] < 0.1
    print(f"  PASS {kind} idle hold")
    m0, mf, _, _ = run_case(f"{kind} sub", drive=0.5, w_bifur=1.0, kind=kind)
    assert mf["area"] > 0.65 * m0["area"]
    print(f"  PASS {kind} subcritical no collapse")
    m0, mf, _, _ = run_case(f"{kind} super", drive=1.2, w_bifur=1.0, kind=kind, frames=5)
    assert mf["area"] > 0.65 * m0["area"], (mf["area"], m0["area"])
    print(f"  PASS {kind} supercritical no collapse")
    _, _, st, _ = run_case(f"{kind} unreal", drive=5.0, w_bifur=4.0, kind=kind, frames=3)
    assert np.isfinite(st["Ctan"]) and st["lam"] < 1e6
    print(f"  PASS {kind} unrealizable bounded duals")


def main():
    import sys

    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which == "all":
        for kind in KINDS:
            run_kind_suite(kind)
    elif which in KINDS:
        run_kind_suite(which)
    elif which == "idle":
        run_case("idle w=0", drive=0.5, w_bifur=0.0)
    elif which == "sub":
        run_case("subcritical", drive=0.5, w_bifur=1.0)
    elif which == "super":
        run_case("supercritical", drive=1.2, w_bifur=1.0, frames=5)
    elif which == "unreal":
        run_case("unreal", drive=5.0, w_bifur=4.0, frames=3)
    else:
        raise SystemExit(f"unknown case {which!r}")
    print("done")


if __name__ == "__main__":
    main()
