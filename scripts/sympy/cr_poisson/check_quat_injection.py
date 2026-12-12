"""Framework tests: ω-chart vs contact dn-chart, and self-pin fixed point.

E3 has vertex quats Y; edge field ω = 2 log(Yi^{-1} Yj). Contact tangency
reads curvature from dn = Nj − Ni. Catalog energies read (κ_n, τ_g) from ω.
If those charts disagree, or pinning ω to itself moves the mesh, injection
is wrong — no catalog residual can be trusted.

Tests:
  1. chart_agreement — same edge Darboux (t,b,L):
       ω-readings:  κ_n = −(ω·b)/L,  τ_g = (ω·t)/L
       dn-readings: k    = −(dn·t)/L, τ   = −(dn·b)/L
     Report RMS / relative error on torus and sphere.
  2. fixed_point — soft pin (κ_n,τ_g) → baked frame-0 values; ADMM steps
     must hold area and |ΔX| small (energy should be idle at the start).

Run: `python3 check_quat_injection.py [chart|fixed|all]`
"""

from __future__ import annotations

import numpy as np

import cr_ops as ops
import e3_native as e3
from quaternionic_common import omega_from_YiYj
from quaternionic_hopf import darboux_readings
from e3_loxodrome_admm import edge_darboux


# --------------------------------------------------------------------------- mesh helpers


def uv_sphere(nu=16, nv=12, radius=1.0):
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
    F = []

    def vid(i, j):
        return j * nu + (i % nu)

    for j in range(nv):
        for i in range(nu):
            a, b, c, d = vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1)
            if j == 0:
                F.append((a, c, d))
            elif j == nv - 1:
                F.append((a, b, d))
            else:
                F.append((a, b, c))
                F.append((a, c, d))
    return X, np.asarray(F, dtype=int)


def edge_charts(X, Y, E):
    """Per mesh edge: ω-readings and dn-readings in the same Darboux frame."""
    T, B, N = e3.qframe(Y)
    i, j = E[:, 0], E[:, 1]
    t, b, L = edge_darboux(X[i], X[j], N[i], N[j])
    dn = N[j] - N[i]
    kn_w = np.zeros(len(i))
    tg_w = np.zeros(len(i))
    k_dn = np.zeros(len(i))
    tau_dn = np.zeros(len(i))
    for e in range(len(i)):
        if not (L[e] > 1e-14):
            continue
        w = omega_from_YiYj(Y[i[e]], Y[j[e]])
        kn_w[e], tg_w[e] = darboux_readings(w, t[e], b[e], L[e])
        inv = 1.0 / L[e]
        k_dn[e] = -float(dn[e] @ t[e]) * inv
        tau_dn[e] = -float(dn[e] @ b[e]) * inv
    return dict(L=L, kn_w=kn_w, tg_w=tg_w, k_dn=k_dn, tau_dn=tau_dn, t=t, b=b)


def chart_report(name, X, Y, E, tol_rel=0.15):
    c = edge_charts(X, Y, E)
    mask = c["L"] > 1e-14
    d_k = c["kn_w"][mask] - c["k_dn"][mask]
    d_t = c["tg_w"][mask] - c["tau_dn"][mask]
    scale_k = max(1e-6, float(np.sqrt(np.mean(c["k_dn"][mask] ** 2))))
    scale_t = max(1e-6, float(np.sqrt(np.mean(c["tau_dn"][mask] ** 2))))
    rms_k = float(np.sqrt(np.mean(d_k ** 2)))
    rms_t = float(np.sqrt(np.mean(d_t ** 2)))
    rel_k = rms_k / scale_k
    rel_t = rms_t / scale_t
    print(f"=== chart {name} ===")
    print(f"  edges {mask.sum()}  RMS Δκ={rms_k:.4e} (rel {rel_k:.3f})  "
          f"RMS Δτ={rms_t:.4e} (rel {rel_t:.3f})")
    print(f"  |κ|_dn RMS={scale_k:.4e}  |τ|_dn RMS={scale_t:.4e}")
    print(f"  mean κ_ω={c['kn_w'][mask].mean():+.4f} κ_dn={c['k_dn'][mask].mean():+.4f}  "
          f"mean τ_ω={c['tg_w'][mask].mean():+.4f} τ_dn={c['tau_dn'][mask].mean():+.4f}")
    ok = rel_k < tol_rel and rel_t < tol_rel
    # Also report if they are merely opposite-sign (systematic chart bug)
    corr_k = float(np.corrcoef(c["kn_w"][mask], c["k_dn"][mask])[0, 1]) if mask.sum() > 2 else 0.0
    corr_t = float(np.corrcoef(c["tg_w"][mask], c["tau_dn"][mask])[0, 1]) if mask.sum() > 2 else 0.0
    print(f"  corr(κ_ω,κ_dn)={corr_k:+.3f}  corr(τ_ω,τ_dn)={corr_t:+.3f}")
    # Contact rotation identity: for an adapted frame, ω^{tan} ≈ n × dn.
    # quat_from_normal gauge can break this; Darboux readings already ignore ω·n.
    T, B, N = e3.qframe(Y)
    i, j = E[:, 0], E[:, 1]
    t, b, L = edge_darboux(X[i], X[j], N[i], N[j])
    dn = N[j] - N[i]
    nb = N[i] + N[j]
    nb = nb / np.maximum(np.linalg.norm(nb, axis=1)[:, None], 1e-15)
    om = np.array([omega_from_YiYj(Y[i[e]], Y[j[e]]) for e in range(len(i))])
    cross = np.cross(nb, dn)
    m = mask
    scale_x = max(1e-6, float(np.sqrt(np.mean(np.sum(cross[m] ** 2, axis=1)))))
    rms_x = float(np.sqrt(np.mean(np.sum((om[m] - cross[m]) ** 2, axis=1))))
    print(f"  |ω − n×dn| RMS={rms_x:.4e} (rel {rms_x / scale_x:.3f})")
    if ok:
        print(f"  PASS chart agreement (rel < {tol_rel})")
    else:
        print(f"  FAIL chart agreement (rel ≥ {tol_rel})")
    return ok, dict(
        rel_k=rel_k, rel_t=rel_t, corr_k=corr_k, corr_t=corr_t,
        rms_k=rms_k, rms_t=rms_t, rms_omega_nxdn=rms_x, rel_omega_nxdn=rms_x / scale_x,
    )


# --------------------------------------------------------------------------- fixed point


class SelfPinADMM(e3.E3):
    """Soft pin of (κ_n, τ_g) to frame-0 ω-readings on each mesh edge."""

    def __init__(self, m, X, w_pin=1.0, w_rest=2.0, rho=1.0, rho_max=40.0, **cfg):
        cfg = dict(cfg)
        cfg.setdefault("coupling", 8.0)
        cfg.setdefault("unit", 0.0)
        cfg.setdefault("memory_len", 1.0)
        cfg.setdefault("inertia", 0.02)
        cfg.setdefault("gauge", 1e-3)
        super().__init__(m, X, cfg)
        self.w_pin = float(w_pin)
        self.w_rest = float(w_rest)
        self.rho = float(rho)
        self.rho_max = float(rho_max)
        self.l00 = np.linalg.norm(X[m.E[:, 1]] - X[m.E[:, 0]], axis=1)
        self.hl = float(np.median(self.l00))
        self.lam_tan = np.zeros(len(self.tp.sv))
        self.lam_unit = np.zeros(m.n)
        # Bake targets from the start immersion / frames
        ch = edge_charts(self.X, self.Y, m.E)
        self.kn0 = ch["kn_w"].copy()
        self.tg0 = ch["tg_w"].copy()

    def hard_C(self, X, Y):
        T, B, N = e3.qframe(Y)
        t, k, tau = e3.spoke_curvature(self.tp, X, N)
        d = X[self.tp.sj] - X[self.tp.sv]
        Ls = np.linalg.norm(d, axis=1)
        C_tan = e3.dot(N[self.tp.sv], d) / Ls - 0.5 * k * Ls - self.c0
        C_unit = np.linalg.norm(Y, axis=1) - 1.0
        return C_tan, C_unit

    def soft_pin(self, X, Y):
        if not (self.w_pin > 0):
            return np.zeros(0)
        ch = edge_charts(X, Y, self.m.E)
        rs = []
        for e in range(len(ch["L"])):
            L = max(ch["L"][e], 1e-12)
            geom = np.array([ch["kn_w"][e] - self.kn0[e], ch["tg_w"][e] - self.tg0[e], 0.0])
            rs.append(np.sqrt(L) * geom)
        return np.sqrt(self.w_pin) * np.concatenate(rs)

    def residual(self, z):
        base = super().residual(z)
        X, Y = self.unpack(z)
        parts = [base]
        if self.w_rest > 0:
            L = np.linalg.norm(X[self.m.E[:, 1]] - X[self.m.E[:, 0]], axis=1)
            parts.append(np.sqrt(self.w_rest) * (L - self.l00) / max(self.hl, 1e-12))
        r_p = self.soft_pin(X, Y)
        if r_p.size:
            parts.append(r_p)
        C_tan, C_unit = self.hard_C(X, Y)
        parts.append(np.sqrt(self.rho) * (C_tan + self.lam_tan / max(self.rho, 1e-12)))
        parts.append(np.sqrt(self.rho) * (C_unit + self.lam_unit / max(self.rho, 1e-12)))
        return np.concatenate(parts)

    def step_admm(self, iterations=6):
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
            lam=float(max(np.max(np.abs(self.lam_tan)) if self.lam_tan.size else 0.0,
                          np.max(np.abs(self.lam_unit)) if self.lam_unit.size else 0.0)),
        )


def fixed_point_case(name, X, F, frames=4, res_label=""):
    m = ops.build_mesh(F, len(X))
    sol = SelfPinADMM(m, X, w_pin=1.0, w_rest=2.0, memory_len=1.0)
    X0 = sol.X.copy()
    m0 = e3.measure(m, sol.X, sol.Y)
    # Soft residual should be ~0 at start
    r0 = sol.soft_pin(sol.X, sol.Y)
    e0 = 0.5 * float(np.dot(r0, r0)) if r0.size else 0.0
    print(f"=== fixed_point {name} {res_label} ===")
    print(f"  start  area={m0['area']:.4f}  pin_E={e0:.3e}")
    last = {}
    for f in range(frames):
        last = sol.step_admm(iterations=6)
        mf = e3.measure(m, sol.X, sol.Y)
        dX = float(np.sqrt(np.mean((sol.X - X0) ** 2)))
        print(f"  f{f} area={mf['area']:.4f} |ΔX|_rms={dX:.3e} "
              f"|Ctan|={last['Ctan']:.2e} |lam|={last['lam']:.2e}")
    mf = e3.measure(m, sol.X, sol.Y)
    dX = float(np.sqrt(np.mean((sol.X - X0) ** 2)))
    area_ok = abs(mf["area"] - m0["area"]) / max(m0["area"], 1e-12) < 0.05
    # hl scale: motion should be << mean edge
    hl = sol.hl
    still = dX < 0.05 * hl
    ok = area_ok and still
    if ok:
        print(f"  PASS fixed point (|ΔX|_rms={dX:.3e} < 0.05 hl={hl:.3e})")
    else:
        print(f"  FAIL fixed point (area_ok={area_ok} still={still} "
              f"|ΔX|_rms={dX:.3e} hl={hl:.3e})")
    return ok, dict(dX=dX, area0=m0["area"], areaf=mf["area"], pin_E0=e0)


# --------------------------------------------------------------------------- main


def run_chart():
    oks = []
    X, F, _ = ops.torus(0.75, 0.25, 24, 12)
    m = ops.build_mesh(F, len(X))
    sol = e3.E3(m, X, dict(coupling=8.0, memory_len=1.0, unit=1.0, gauge=1e-3))
    ok, _ = chart_report("torus R=0.75 r=0.25", sol.X, sol.Y, m.E)
    oks.append(ok)

    Xs, Fs = uv_sphere(16, 12)
    ms = ops.build_mesh(Fs, len(Xs))
    sols = e3.E3(ms, Xs, dict(coupling=8.0, memory_len=1.0, unit=1.0, gauge=1e-3))
    ok, _ = chart_report("uv_sphere r=1", sols.X, sols.Y, ms.E)
    oks.append(ok)
    return all(oks)


def run_fixed():
    oks = []
    X, F, _ = ops.torus(0.75, 0.25, 24, 12)
    ok, _ = fixed_point_case("torus", X, F)
    oks.append(ok)
    Xs, Fs = uv_sphere(16, 12)
    ok, _ = fixed_point_case("sphere", Xs, Fs)
    oks.append(ok)
    return all(oks)


def main():
    import sys

    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    results = {}
    if which in ("all", "chart"):
        results["chart"] = run_chart()
    if which in ("all", "fixed"):
        results["fixed"] = run_fixed()
    print("---")
    for k, v in results.items():
        print(f"{k}: {'PASS' if v else 'FAIL'}")
    if not all(results.values()):
        raise SystemExit(1)
    print("done")


if __name__ == "__main__":
    main()
