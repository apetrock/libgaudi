"""Chart-null loxodrome A/B: B0 vs N1/N2/N3 under the same ADMM shell.

Scorecard: soft energy drop vs area/volume/tube (MATH.md 19.24 nullspace A/B).
Winner heuristic: max E drop among variants with area and tube ratios >= 0.9.

Soft residuals (foot Darboux, quaternionic_loxodrome.py):
  B0  absolute |omega^tan - l kappa0 (cos 2(a-psi) t - sin 2(a-psi) b)|
  N1  phase-only sin(atan2(tau,kappa) - 2(a-psi))
  N2  traceless Hopf vs frame-0 H,|z|
  N3  P0(omega^tan - phase-aligned |omega^tan|), P0 kills ||b

Hard: AL tangency + |Y|-1; memory_len=2 (same as drive accept).

Run: `python3 e3_loxodrome_nullspace_ab.py [all|B0|N1|N2|N3|idle]`
"""

from __future__ import annotations

import numpy as np

import cr_ops as ops
import e3_native as e3
from e3_loxodrome_admm import LoxADMM, edge_darboux, spoke_alpha
from quaternionic_loxodrome import edge_residual, omega_from_YiYj, scale_residual


class LoxNullADMM(LoxADMM):
    def __init__(self, m, X, variant="B0", kappa0=2.0, psi=0.25 * np.pi, w_lox=1.0,
                 w_volume=0.0, **cfg):
        cfg = dict(cfg)
        cfg.setdefault("memory_len", 2.0)
        cfg.setdefault("coupling", 8.0)
        super().__init__(m, X, kappa0=kappa0, psi=psi, w_lox=w_lox, **cfg)
        self.variant = variant
        self.w_volume = float(w_volume)
        self.V0 = float(e3.volume(m, X))
        T, B, N = e3.qframe(self.Y)
        s0 = e3.vertex_tensors(self.tp, self.X, T, B, N)
        z0, H0 = e3.zH(s0)
        self.H0 = np.real(H0)
        self.zabs0 = np.abs(z0)

    def soft_lox(self, X, Y):
        if not (self.w_lox > 0):
            return np.zeros(0)
        # B0 still gates on kappa0; nullspace variants always on when w_lox > 0.
        if self.variant == "B0" and not (abs(self.kappa0) > 0):
            return np.zeros(0)
        T, B, N = e3.qframe(Y)
        i, j = self.m.E[:, 0], self.m.E[:, 1]
        t, b, L = edge_darboux(X[i], X[j], N[i], N[j])
        alpha = spoke_alpha(T[i], B[i], N[i], t, self.guide[i])
        parts = []
        for e in range(len(i)):
            ii = int(i[e])
            r = edge_residual(
                self.variant,
                Y[ii],
                Y[int(j[e])],
                float(L[e]),
                float(alpha[e]),
                self.psi,
                t[e],
                b[e],
                kappa0=self.kappa0,
                H0=float(self.H0[ii]),
                zabs0=float(self.zabs0[ii]),
            )
            parts.append(scale_residual(self.variant, r, float(L[e]), self.w_lox))
        if not parts:
            return np.zeros(0)
        return np.concatenate(parts)

    def soft_energy(self, X, Y):
        r = self.soft_lox(X, Y)
        return 0.5 * float(np.dot(r, r)) if r.size else 0.0

    def residual(self, z):
        # Parent LoxADMM.residual + optional soft enclosed volume.
        r = LoxADMM.residual(self, z)
        if self.w_volume > 0:
            X, _ = self.unpack(z)
            r = np.concatenate(
                [r, np.array([np.sqrt(self.w_volume) * (e3.volume(self.m, X) - self.V0)])]
            )
        return r


def run_variant(variant, frames=5, res=(24, 12), kappa0=2.0, w_lox=1.0, w_volume=0.0, idle=False):
    X, F, _ = ops.torus(0.75, 0.25, *res)
    m = ops.build_mesh(F, len(X))
    k0 = 0.0 if idle and variant == "B0" else kappa0
    w = 0.0 if idle and variant == "B0" else w_lox
    # Idle for nullspace: soft on but target matches live phase (N3) / bake (N2) /
    # or turn soft off for N1 by setting w=0 when idle flag and we only check hold
    # via w_lox=0 for all idle holds of the outer metric.
    if idle:
        w = 0.0
        k0 = 0.0
    sol = LoxNullADMM(m, X, variant=variant, kappa0=k0, w_lox=w, w_volume=w_volume, memory_len=2.0)
    m0 = e3.measure(m, sol.X, sol.Y)
    E0 = sol.soft_energy(sol.X, sol.Y)
    # For drive, re-enable soft after baking H0,|z|
    if not idle:
        sol.w_lox = w_lox
        sol.kappa0 = kappa0
        E0 = sol.soft_energy(sol.X, sol.Y)
    print(f"=== {variant} {'idle' if idle else 'drive'} ===")
    print(
        f"  start  E={E0:.6e} R={m0['R']:.4f} tube={m0['tube']:.4f} "
        f"area={m0['area']:.4f} vol={m0['vol']:.4f}"
    )
    for f in range(frames):
        last = sol.step_admm(iterations=6)
        mf = e3.measure(m, sol.X, sol.Y)
        Ef = sol.soft_energy(sol.X, sol.Y)
        print(
            f"  f{f} E={Ef:.6e} R={mf['R']:.4f} tube={mf['tube']:.4f} "
            f"area={mf['area']:.4f} vol={mf['vol']:.4f} rough={mf['rough']:.4f} "
            f"|Ctan|={last['Ctan']:.2e}"
        )
    mf = e3.measure(m, sol.X, sol.Y)
    Ef = sol.soft_energy(sol.X, sol.Y)
    return dict(
        variant=variant,
        idle=idle,
        E0=E0,
        E1=Ef,
        area0=m0["area"],
        area1=mf["area"],
        vol0=m0["vol"],
        vol1=mf["vol"],
        tube0=m0["tube"],
        tube1=mf["tube"],
        rough0=m0["rough"],
        rough1=mf["rough"],
    )


def scorecard(rows):
    print()
    print("SCORECARD (drive) — no auto-winner; compare vol/R yourself")
    print(f"{'variant':8s} {'E1/E0':>10s} {'area1/0':>10s} {'vol1/0':>10s} {'tube1/0':>10s} {'rough1/0':>10s}")
    for r in rows:
        if r["idle"]:
            continue
        e_ratio = r["E1"] / r["E0"] if r["E0"] > 1e-30 else float("nan")
        a = r["area1"] / r["area0"]
        v = r["vol1"] / r["vol0"]
        t = r["tube1"] / r["tube0"]
        rg = r["rough1"] / max(r["rough0"], 1e-30)
        print(f"{r['variant']:8s} {e_ratio:10.4f} {a:10.4f} {v:10.4f} {t:10.4f} {rg:10.4f}")


def main():
    import sys

    args = sys.argv[1:]
    which = args[0] if args else "all"
    w_volume = 0.0
    for a in args[1:]:
        if a.startswith("wvol="):
            w_volume = float(a.split("=", 1)[1])
    variants = ("B0", "N1", "N2", "N3") if which == "all" else (which,)
    if which == "idle":
        for v in ("B0", "N1", "N2", "N3"):
            r = run_variant(v, idle=True, frames=3, w_volume=w_volume)
            assert abs(r["area1"] - r["area0"]) / r["area0"] < 0.1
            assert abs(r["tube1"] - r["tube0"]) / r["tube0"] < 0.1
            print(f"  PASS idle hold {v}")
        print("done")
        return
    rows = []
    for v in variants:
        rows.append(run_variant(v, idle=False, w_volume=w_volume))
    if which == "all":
        scorecard(rows)
    print("done")


if __name__ == "__main__":
    main()
