"""Accept checks for the ring metric projection. Run: python3 check_metric_ring.py"""

from __future__ import annotations

import numpy as np

from metric_ring import (
    envelope_gradient,
    growth_step,
    hencky_exp,
    hencky_log,
    project_grown,
    term_energy,
)

PASS = []
FAIL = []


def check(name, ok, detail=""):
    (PASS if ok else FAIL).append(name)
    print(("PASS " if ok else "FAIL ") + name + (("  " + detail) if detail else ""))


def ring(n=6, seed=1):
    rng = np.random.default_rng(seed)
    ang = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    ang += 0.15 * rng.standard_normal(n)
    rad = 1.0 + 0.2 * rng.standard_normal(n)
    rest = np.stack([rad * np.cos(ang), rad * np.sin(ang)], axis=1)
    u = np.array([1.0, 0.0, 0.0])
    v = np.array([0.0, 1.0, 0.0])
    frame = np.stack([u, v])
    normal = np.zeros((n, 3))
    weights = np.ones(n)
    return rest, frame, normal, weights


def embed(coords, frame, normal):
    out = np.zeros((len(coords), 3))
    for k, uv in enumerate(coords):
        out[k] = uv[0] * frame[0] + uv[1] * frame[1] + normal[k]
    return out


def main():
    d, a, s = hencky_log(hencky_exp(0.2, -0.15, 0.3))
    check("log exp roundtrip", max(abs(d - 0.2), abs(a + 0.15), abs(s - 0.3)) < 1e-9,
          f"({d:.3e}, {a:.3e}, {s:.3e})")

    d0, a0, s0 = growth_step(0.1, -0.1, 0.0, 0.0)
    diff = np.log(1.1) - np.log(0.9)
    check("stretch along the principals sets the aspect",
          abs(a0 - diff) < 1e-9 and abs(s0) < 1e-9 and abs(d0 - (np.log(1.1) + np.log(0.9))) < 1e-9,
          f"({d0:.4f}, {a0:.4f}, {s0:.4f})")

    d45, a45, s45 = growth_step(0.1, -0.1, 0.25 * np.pi, 0.0)
    check("stretch at 45 degrees is skew, aspect unchanged",
          abs(a45) < 1e-9 and abs(s45 - diff) < 1e-9 and abs(d45 - d0) < 1e-9,
          f"({d45:.4f}, {a45:.4f}, {s45:.4f})")

    ds, as_, ss = growth_step(0.1, -0.1, 0.0, 0.2)
    check("extra skew does not change the aspect",
          abs(as_ - a0) < 1e-9 and abs(ds - d0) < 1e-9 and abs(ss - 0.4) < 1e-9,
          f"s {ss:.4f}")

    rest, frame, normal, weights = ring()
    live = embed(rest, frame, normal)
    targets, _ = project_grown(live, frame, normal, rest, weights)
    check("identity rest is a fixed point", np.linalg.norm(targets - live) < 1e-8,
          f"|p-x| {np.linalg.norm(targets - live):.2e}")

    g = growth_step(0.0, 0.0, 0.0, 0.35)
    grown = (hencky_exp(0.5 * g[0], 0.5 * g[1], 0.5 * g[2]) @ rest.T).T
    slid = embed(grown, frame, normal)
    targets, _ = project_grown(slid, frame, normal, grown, weights)
    check("a pure skew rest is a fixed point", term_energy(slid, targets, weights) < 1e-10,
          f"E {term_energy(slid, targets, weights):.2e}")

    R = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    spun = slid @ R.T
    targets, _ = project_grown(spun, frame, normal, grown, weights)
    check("rotation is free", term_energy(spun, targets, weights) < 1e-10,
          f"E {term_energy(spun, targets, weights):.2e}")

    # The applied stretch at 45° has no aspect, so the grown spokes' log
    # (half of stored G) has a = 0.
    g45 = growth_step(0.2, -0.05, 0.25 * np.pi, 0.0)
    applied = hencky_exp(0.5 * g45[0], 0.5 * g45[1], 0.5 * g45[2])
    _, aa, _ = hencky_log(applied)
    check("applied 45-degree growth has no aspect", abs(aa) < 1e-9, f"a {aa:.2e}")

    rng = np.random.default_rng(3)
    x = slid + 0.02 * rng.standard_normal(slid.shape)
    targets, _ = project_grown(x, frame, normal, grown, weights)
    grad = envelope_gradient(x, targets, weights)
    v = rng.standard_normal(x.shape)
    v /= np.linalg.norm(v)
    eps = 1e-6
    xp = x + eps * v
    tp, _ = project_grown(xp, frame, normal, grown, weights)
    dE = term_energy(xp, tp, weights) - term_energy(x, targets, weights)
    pred = eps * float(np.sum(grad * v))
    check("envelope gradient matches a step", abs(dE - pred) < 1e-8 * max(1.0, abs(dE) / eps),
          f"dE {dE:.3e} pred {pred:.3e}")

    print(f"\n{len(PASS)} pass, {len(FAIL)} fail")
    return 0 if not FAIL else 1


if __name__ == "__main__":
    raise SystemExit(main())
