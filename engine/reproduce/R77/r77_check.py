"""R77 check (not part of the proof): slab face flux Q_f(x) of the rate law W1 and of two concave controls.

Q_f(x) is the face flux of U'' = f(U) on (-x, x), U(+-x) = 1. With centre value c:
  x(c) = int_c^1 du / sqrt(2 (G(u) - G(c))),   Q(c) = sqrt(2 (G(1) - G(c))),   G' = f.
Substituting u = c + (1 - c) s^2 removes the endpoint singularity; G(u) - G(c) is integrated cumulatively in s.
The script prints, for each law, the h-window where the discrete slope of Q increases (non-concavity) and, for W1,
the thin-body Jensen excess E Q(H) / Q(E H) - 1 for H uniform on [0.456, 2.523] (the trapezoid of the
H-SLAB-KINETICS counterexample, phi = 1). Pure numpy; a few seconds.
"""
import numpy as np

A, NH = 0.9, 32
H1 = 1.0 / (A**NH + 1.0)

def w1(u):
    u = np.maximum(u, 0.0)
    return 0.3 * 101 * u / (1 + 100 * u) + 0.7 * (u**NH / (A**NH + u**NH)) / H1

LAWS = {
    "W1": w1,
    "u^2": lambda u: np.maximum(u, 0.0) ** 2,
    "LH10": lambda u: 11 * np.maximum(u, 0.0) / (1 + 10 * np.maximum(u, 0.0)),
}

S = np.linspace(0.0, 1.0, 20001)

def x_and_q(f, c):
    u = c + (1 - c) * S**2
    integrand = f(u) * 2 * (1 - c) * S
    dG = np.concatenate([[0.0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(S))])
    with np.errstate(divide="ignore", invalid="ignore"):
        g = 2 * (1 - c) * S / np.sqrt(2 * dG)
    g[0] = 2 * (1 - c) / np.sqrt(2 * f(np.array(c)) * (1 - c))
    x = np.sum(0.5 * (g[1:] + g[:-1]) * np.diff(S))
    return x, np.sqrt(2 * dG[-1])

def table(f):
    cs = np.concatenate([np.logspace(-6, -1, 150), np.linspace(0.1, 0.99, 500), 1 - np.logspace(-2, -6, 150)])
    cs = np.unique(cs)
    xq = np.array([x_and_q(f, c) for c in cs])
    o = np.argsort(xq[:, 0])
    return xq[o, 0], xq[o, 1]

def convex_window(x, q, lo=0.05, hi=4.0, n=800, tol=1e-6):
    grid = np.linspace(lo, hi, n)
    Q = np.interp(grid, x, q)
    d2 = Q[2:] - 2 * Q[1:-1] + Q[:-2]
    bad = grid[1:-1][d2 > tol * (grid[1] - grid[0])]
    return (bad.min(), bad.max(), len(bad)) if len(bad) else None

print("law   convex window of Q (h-range, grid points)")
tabs = {}
for name, f in LAWS.items():
    x, q = table(f)
    tabs[name] = (x, q)
    cw = convex_window(x, q)
    print("%-5s %s" % (name, "none (concave on the grid)" if cw is None else "[%.2f, %.2f], %d points" % cw))

x, q = tabs["W1"]
h = np.linspace(0.456, 2.523, 4001)
Qh = np.interp(h, x, q)
wts = np.ones_like(h); wts[0] = wts[-1] = 0.5; wts /= wts.sum()
EH = float((wts * h).sum()); EQ = float((wts * Qh).sum()); QE = float(np.interp(EH, x, q))
print("W1 thin-body Jensen: E[H] = %.4f, E Q(H) = %.6f, Q(E H) = %.6f, excess = %+.3f%%" % (EH, EQ, QE, 100 * (EQ / QE - 1)))
print("reported 2-D margin (H-SLAB-KINETICS counterexample folder): +1.4259% at Aris modulus 1.4051")
print("CHECK DONE")
