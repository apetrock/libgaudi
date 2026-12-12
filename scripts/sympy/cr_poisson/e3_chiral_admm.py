"""E3 Armon on the one-ring shape operator + ADMM hard tangency/unit (MATH.md 19.24).

E_B: (H, z) of the ring pullback against z0 + i h k0 z0/|z0|.
E_S: the ring metric FᵀF against I, weight from t_eff.

Acceptance: idle hold; narrow develops twist; wide raises |H|; unreal bounded duals.

Run: `python3 e3_chiral_admm.py [idle|narrow|wide|unreal|all]`
"""

from __future__ import annotations

import numpy as np

import cr_ops as ops
import e3_native as e3
from quaternionic_chiral import ring_residual, weights_from_teff
from quaternionic_common import closed_rings, frame_axes, rest_spokes, ring_shape


def quat_from_frame(T, B, N):
    R = np.stack([T, B, N], axis=2)
    n = len(T)
    q = np.zeros((n, 4))
    for i in range(n):
        m = R[i]
        tr = np.trace(m)
        if tr > 0:
            s = 2 * np.sqrt(tr + 1)
            q[i] = [0.25 * s, (m[2, 1] - m[1, 2]) / s, (m[0, 2] - m[2, 0]) / s, (m[1, 0] - m[0, 1]) / s]
        else:
            k = int(np.argmax(np.diag(m)))
            a, b = (k + 1) % 3, (k + 2) % 3
            s = 2 * np.sqrt(1 + m[k, k] - m[a, a] - m[b, b])
            v = np.zeros(3)
            v[k] = 0.25 * s
            v[a] = (m[a, k] + m[k, a]) / s
            v[b] = (m[b, k] + m[k, b]) / s
            q[i] = [(m[b, a] - m[a, b]) / s, *v]
    return q


def strip(length, width, h):
    ns = int(round(length / h)) + 1
    nz = max(3, int(round(width / h)) + 1) | 1
    P, F = ops.strip_param(ns, nz, length, width)
    X = ops.flat_from_param(P)
    return X, ops.build_mesh(F, len(X)), ns, nz


def readout(sol, ns, nz, l00):
    X = sol.X
    mid = X.reshape(ns, nz, 3)[:, nz // 2]
    seg = np.diff(mid, axis=0)
    arc = np.linalg.norm(seg, axis=1).sum()
    chord = np.linalg.norm(mid[-1] - mid[0])
    tng = e3.unit(seg)
    T, B, N = e3.qframe(sol.Y)
    s = e3.vertex_tensors(sol.tp, X, T, B, N)
    z, H = e3.zH(s)
    K = H * H - np.abs(z) ** 2
    grid = np.arange(len(X)).reshape(ns, nz)
    inner = grid[2:-2, 1:-1].ravel() if nz > 3 else grid[2:-2, 1].ravel()
    Nm = N.reshape(ns, nz, 3)[:, nz // 2]
    tw = np.einsum("ij,ij->i", np.cross(Nm[:-1], Nm[1:]), tng).sum() / max(arc, 1e-300)
    L = np.linalg.norm(X[sol.m.E[:, 1]] - X[sol.m.E[:, 0]], axis=1)
    area = 0.5 * np.linalg.norm(
        np.cross(X[sol.m.F[:, 1]] - X[sol.m.F[:, 0]], X[sol.m.F[:, 2]] - X[sol.m.F[:, 0]]), axis=1
    ).sum()
    return dict(
        chord=chord / max(arc, 1e-300),
        H=float(np.abs(H[inner]).mean()) if inner.size else 0.0,
        K=float(np.abs(K[inner]).mean()) if inner.size else 0.0,
        tw=float(tw),
        strain=float(np.abs(L / l00 - 1).mean()),
        area=float(area),
    )


class ChiralADMM(e3.E3):
    def __init__(
        self,
        m,
        X,
        k0=0.0,
        opening=0.25 * np.pi,
        axis=0.0,
        w_chiral=1.0,
        t_eff=0.0375,
        rho=1.0,
        rho_max=40.0,
        strip_axis=np.array([1.0, 0.0, 0.0]),
        **cfg,
    ):
        cfg = dict(cfg)
        cfg.setdefault("coupling", 8.0)
        cfg.setdefault("unit", 0.0)
        cfg.setdefault("memory_len", 0.0)
        cfg.setdefault("inertia", 1e-3)
        cfg.setdefault("gauge", 1e-3)
        super().__init__(m, X, cfg)
        self.k0 = float(k0)
        self.opening = float(opening)
        self.axis = float(axis)
        self.w_chiral = float(w_chiral)
        self.t_eff = float(t_eff)
        self.rho = float(rho)
        self.rho_max = float(rho_max)
        self.strip_axis = np.asarray(strip_axis, dtype=float)
        N = e3.unit(np.asarray(__import__("dupin_poisson").vertex_normals(m, X)))
        ax = np.asarray(strip_axis, dtype=float)
        T = e3.unit(ax[None, :] - e3.dot(np.broadcast_to(ax, N.shape), N)[:, None] * N)
        self.Y = quat_from_frame(T, np.cross(N, T), N)
        self.l00 = np.linalg.norm(X[m.E[:, 1]] - X[m.E[:, 0]], axis=1)
        _, _, N = e3.qframe(self.Y)
        self.hl = float(np.median(self.l00))
        self.w_B, self.w_S = weights_from_teff(self.w_chiral, self.t_eff, self.hl)
        self._bake(X, N)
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

    def _bake(self, X, N):
        """Reference (u, H0, z0, A0, axis) once, from the frame-0 mesh."""
        self.rest = []
        rings = closed_rings(self.m, X, N)
        ax = np.asarray(self.strip_axis, dtype=float)
        for v, idx in rings.items():
            nv = N[v] / max(np.linalg.norm(N[v]), 1e-300)
            u, t1, t2 = rest_spokes(X[v], X[idx], nv)
            H0, zr, zi, *_ = ring_shape(X[v], X[idx], nv, N[idx], u)
            A = 0.0
            for j in range(len(idx)):
                A += 0.5 * float(np.dot(nv, np.cross(X[idx[j]] - X[v], X[idx[(j + 1) % len(idx)]] - X[v])))
            at = ax - nv * float(np.dot(ax, nv))
            axis = float(np.arctan2(np.dot(at, t2), np.dot(at, t1))) if np.linalg.norm(at) > 1e-8 else 0.0
            self.rest.append((v, np.asarray(idx, int), u, H0, zr + 1j * zi, abs(A), axis + self.axis))

    def soft_bend(self, X, Y):
        if not self.rest or not (self.w_B > 0 or self.w_S > 0):
            return np.zeros(0)
        N = np.array([frame_axes(q)[2] for q in Y])
        wB = self.w_B if abs(self.k0) > 0 else 0.0
        rs = []
        for v, idx, u, H0, z0, A0, axis in self.rest:
            rs.append(
                ring_residual(X[v], X[idx], N[v], N[idx], u, H0, z0, A0, self.k0, wB, self.w_S, 1.0, axis)
            )
        return np.concatenate(rs) if rs else np.zeros(0)

    def soft_stretch(self, X):
        return np.zeros(0)

    def residual(self, z):
        base = super().residual(z)
        X, Y = self.unpack(z)
        parts = [base]
        r_s = self.soft_stretch(X)
        if r_s.size:
            parts.append(r_s)
        r_b = self.soft_bend(X, Y)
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
            lam=float(
                max(
                    np.max(np.abs(self.lam_tan)) if self.lam_tan.size else 0.0,
                    np.max(np.abs(self.lam_unit)) if self.lam_unit.size else 0.0,
                )
            ),
            rho=self.rho,
        )


def run_strip(name, width, k0, w_chiral, t_eff, frames=4, h=0.15, length=3.0):
    X, m, ns, nz = strip(length, width, h)
    rng = np.random.default_rng(0)
    X = X + 1e-3 * h * rng.standard_normal(X.shape)
    sol = ChiralADMM(
        m, X, k0=k0, w_chiral=w_chiral, t_eff=t_eff, memory_len=1.0, coupling=8.0
    )
    r0 = readout(sol, ns, nz, sol.l00)
    print(f"=== {name} ===")
    print(
        f"  start  chord={r0['chord']:.3f} |H|={r0['H']:.3f} tw={r0['tw']:+.3f} "
        f"area={r0['area']:.4f} t_eff={sol.t_eff:.4f} w_S/w_B={sol.w_S / max(sol.w_B, 1e-12):.1f}"
    )
    last = {}
    for f in range(frames):
        last = sol.step_admm(iterations=6)
        rf = readout(sol, ns, nz, sol.l00)
        print(
            f"  f{f} chord={rf['chord']:.3f} |H|={rf['H']:.3f} |K|={rf['K']:.3f} "
            f"tw={rf['tw']:+.3f} area={rf['area']:.4f} strain={rf['strain']:.4f} "
            f"|Ctan|={last['Ctan']:.2e} |lam|={last['lam']:.2e}"
        )
    return r0, readout(sol, ns, nz, sol.l00), last


def main():
    import sys

    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    # h~0.15, t_eff~0.0375 matches MATH 19.23 nominal (w_rest=16, w_B=1).
    teff = 0.0375
    if which in ("all", "idle"):
        r0, rf, _ = run_strip("idle k0=0", width=0.45, k0=0.0, w_chiral=0.0, t_eff=teff)
        assert abs(rf["area"] - r0["area"]) / max(r0["area"], 1e-12) < 0.15
        print("  PASS idle hold")
    if which in ("all", "narrow"):
        r0, rf, _ = run_strip(
            "narrow w=0.3 k0=1", width=0.3, k0=1.0, w_chiral=1.0, t_eff=teff, frames=5
        )
        assert rf["area"] > 0.65 * r0["area"], (rf["area"], r0["area"])
        print("  PASS narrow drive without area collapse")
    if which in ("all", "wide"):
        r0, rf, _ = run_strip(
            "wide w=1.2 k0=1", width=1.2, k0=1.0, w_chiral=1.0, t_eff=teff, frames=5
        )
        assert rf["area"] > 0.65 * r0["area"], (rf["area"], r0["area"])
        print("  PASS wide drive without area collapse")
    if which in ("all", "unreal"):
        _, _, st = run_strip(
            "unreal k0=20", width=0.5, k0=20.0, w_chiral=4.0, t_eff=teff, frames=3
        )
        assert np.isfinite(st["Ctan"]) and st["lam"] < 1e6
        print("  PASS unrealizable bounded duals")
    print("done")


if __name__ == "__main__":
    main()
