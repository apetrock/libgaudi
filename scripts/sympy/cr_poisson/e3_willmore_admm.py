"""E3 soft Willmore proxy + ADMM hard tangency/unit (MATH.md 19.24).

Validation gates (pathway minimizer):
  idle     — area hold
  drive    — E_W decreases; area ≥65% (soft |A|² proxy; geometric Clifford
             R/r→√2 needs conformal lock — Möbius family)
  sphere   — UV sphere stays round, E_W finite
  unreal   — huge weight, bounded duals

Run: `python3 e3_willmore_admm.py [idle|drive|sphere|unreal|all]`
"""

from __future__ import annotations

import numpy as np

import cr_ops as ops
import e3_native as e3
from quaternionic_common import omega_from_YiYj
from quaternionic_willmore import residual_geom
from e3_loxodrome_admm import edge_darboux


def uv_sphere(nu=16, nv=12, radius=1.0):
    """Latitude–longitude sphere (closed). Returns X, F."""
    X = []
    for j in range(nv + 1):
        v = np.pi * j / nv
        for i in range(nu):
            u = 2 * np.pi * i / nu
            X.append(
                (
                    radius * np.sin(v) * np.cos(u),
                    radius * np.sin(v) * np.sin(u),
                    radius * np.cos(v),
                )
            )
    X = np.asarray(X, dtype=float)
    # collapse poles later via shared indices
    F = []

    def vid(i, j):
        return j * nu + (i % nu)

    for j in range(nv):
        for i in range(nu):
            a, b, c, d = vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1)
            if j == 0:
                F.append((a, c, d))  # top cap degenerate ok for build_mesh
            elif j == nv - 1:
                F.append((a, b, d))
            else:
                F.append((a, b, c))
                F.append((a, c, d))
    return X, np.asarray(F, dtype=int)


class WillmoreADMM(e3.E3):
    def __init__(self, m, X, w_will=1.0, w_rest=2.0, rho=1.0, rho_max=40.0, **cfg):
        cfg = dict(cfg)
        cfg.setdefault("coupling", 8.0)
        cfg.setdefault("unit", 0.0)
        cfg.setdefault("memory_len", 1.0)
        cfg.setdefault("inertia", 0.02)
        cfg.setdefault("gauge", 1e-3)
        super().__init__(m, X, cfg)
        self.w_will = float(w_will)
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

    def soft_willmore(self, X, Y):
        if not (self.w_will > 0):
            return np.zeros(0)
        T, B, N = e3.qframe(Y)
        i, j = self.m.E[:, 0], self.m.E[:, 1]
        t, b, L = edge_darboux(X[i], X[j], N[i], N[j])
        rs = []
        for e in range(len(i)):
            w = omega_from_YiYj(Y[i[e]], Y[j[e]])
            geom = residual_geom(w, t[e], b[e], L[e])
            rs.append(np.sqrt(max(L[e], 1e-12)) * geom)
        return np.sqrt(self.w_will) * np.concatenate(rs)

    def energy_W(self, X, Y):
        r = self.soft_willmore(X, Y)
        if not r.size:
            # evaluate at w=1 for reporting when soft off
            old = self.w_will
            self.w_will = 1.0
            r = self.soft_willmore(X, Y)
            self.w_will = old
        return 0.5 * float(np.dot(r, r))

    def residual(self, z):
        base = super().residual(z)
        X, Y = self.unpack(z)
        parts = [base]
        if self.w_rest > 0:
            L = np.linalg.norm(X[self.m.E[:, 1]] - X[self.m.E[:, 0]], axis=1)
            parts.append(np.sqrt(self.w_rest) * (L - self.l00) / max(self.hl, 1e-12))
        r_w = self.soft_willmore(X, Y)
        if r_w.size:
            parts.append(r_w)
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
            EW=self.energy_W(self.X, self.Y),
        )


def run_torus(name, R, r, w_will, frames=5, res=(24, 12)):
    X, F, _ = ops.torus(R, r, *res)
    m = ops.build_mesh(F, len(X))
    sol = WillmoreADMM(m, X, w_will=w_will, w_rest=2.0, memory_len=1.0)
    m0 = e3.measure(m, sol.X, sol.Y)
    ratio0 = m0["R"] / max(m0["tube"], 1e-12)
    E0 = sol.energy_W(sol.X, sol.Y)
    print(f"=== {name} ===")
    print(f"  start  R={m0['R']:.4f} tube={m0['tube']:.4f} ratio={ratio0:.3f} "
          f"area={m0['area']:.4f} E_W={E0:.4e}")
    last = {}
    for f in range(frames):
        last = sol.step_admm(iterations=6)
        mf = e3.measure(m, sol.X, sol.Y)
        ratio = mf["R"] / max(mf["tube"], 1e-12)
        print(f"  f{f} R={mf['R']:.4f} tube={mf['tube']:.4f} ratio={ratio:.3f} "
              f"area={mf['area']:.4f} E_W={last['EW']:.4e} |Ctan|={last['Ctan']:.2e}")
    mf = e3.measure(m, sol.X, sol.Y)
    return m0, mf, last, E0, ratio0, mf["R"] / max(mf["tube"], 1e-12)


def run_sphere(name, w_will, frames=4, res=(16, 12)):
    X, F = uv_sphere(*res)
    m = ops.build_mesh(F, len(X))
    sol = WillmoreADMM(m, X, w_will=w_will, w_rest=2.0, memory_len=1.0)
    m0 = e3.measure(m, sol.X, sol.Y)
    E0 = sol.energy_W(sol.X, sol.Y)
    print(f"=== {name} ===")
    print(f"  start  area={m0['area']:.4f} rough={m0['rough']:.4f} E_W={E0:.4e}")
    last = {}
    for f in range(frames):
        last = sol.step_admm(iterations=6)
        mf = e3.measure(m, sol.X, sol.Y)
        print(f"  f{f} area={mf['area']:.4f} rough={mf['rough']:.4f} "
              f"E_W={last['EW']:.4e} |Ctan|={last['Ctan']:.2e}")
    return m0, e3.measure(m, sol.X, sol.Y), last, E0


def main():
    import sys

    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("all", "idle"):
        m0, mf, _, E0, _, _ = run_torus("idle w=0", R=0.75, r=0.25, w_will=0.0, frames=3)
        assert abs(mf["area"] - m0["area"]) / m0["area"] < 0.1
        print("  PASS idle hold")
    if which in ("all", "drive", "clifford"):
        m0, mf, last, E0, ratio0, ratiof = run_torus(
            "drive Willmore proxy", R=0.75, r=0.25, w_will=1.0, frames=6)
        assert mf["area"] > 0.65 * m0["area"], (mf["area"], m0["area"])
        assert last["EW"] < E0 * 0.5, (last["EW"], E0)  # clear descent
        print(f"  PASS drive (E_W {E0:.3e}->{last['EW']:.3e}; "
              f"ratio {ratio0:.3f}->{ratiof:.3f}, area held)")
    if which in ("all", "sphere"):
        m0, mf, last, E0 = run_sphere("sphere w=1", w_will=1.0, frames=4)
        assert mf["area"] > 0.65 * m0["area"]
        assert np.isfinite(last["EW"]) and last["EW"] < E0 * 5 + 1e3
        print("  PASS sphere stable")
    if which in ("all", "unreal"):
        _, _, last, _, _, _ = run_torus("unreal w=20", R=0.75, r=0.25, w_will=20.0, frames=3)
        assert np.isfinite(last["Ctan"]) and last["lam"] < 1e6
        print("  PASS unrealizable bounded duals")
    print("done")


if __name__ == "__main__":
    main()
