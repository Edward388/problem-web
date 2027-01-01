#!/usr/bin/env python3
"""Standalone re-check for H-RESERVE-SEASONS (consolidating families of dispersal kernels).

Python 3 + numpy. Runs in a few seconds. It re-checks:
 1. the (C0) thresholds of the named families from the closed forms and from a finite-difference
    second symmetric difference of the round-trip law r(u) = k(u) l(-u) at u = 0;
 2. the two-point (small-reserve) test: Perron root of M_l M_k versus 4 k(0) l(0);
 3. a few judged cells of the first case: Lambda of the reported best configuration divided by
    Lambda of the interval of the same total length (word W0: T = K_l K_k, s = 0), by a Nystrom
    discretisation with composite Gauss-Legendre panels at two resolutions;
 4. the interval value for the Gaussian reversal c = 0.5 at a = 1 (reported 0.11346131038);
 5. a symmetric control (k = l = standard Gaussian): random networks never beat the interval.
"""
import math
import numpy as np

SQ2PI = math.sqrt(2 * math.pi)
def phi(u): return np.exp(-np.asarray(u, float) ** 2 / 2) / SQ2PI
def lap(u): return np.exp(-np.abs(np.asarray(u, float))) / 2
def sch(u): return 1.0 / np.cosh(np.asarray(u, float)) ** 2 / 2
def cau(u): return 1.0 / (math.pi * (1 + np.asarray(u, float) ** 2))

def family(fid, c):
    if fid == "GREV": return (lambda u: phi(u - c)), (lambda u: phi(u + c))
    if fid == "GSAME": return (lambda u: phi(u)), (lambda u: phi(u - c))
    if fid == "SREV": return (lambda u: sch(u - c)), (lambda u: sch(u + c))
    if fid == "LREV": return (lambda u: lap(u - c)), (lambda u: lap(u + c))
    if fid == "LSAME": return (lambda u: lap(u - c)), (lambda u: lap(u - 2 * c))
    if fid == "CREV": return (lambda u: cau(u - c)), (lambda u: cau(u + c))
    raise ValueError(fid)

# ---- 1. thresholds ----
print("1. (C0) thresholds: closed form, and sign of S(m)/m^2 = (r(m)+r(-m)-2r(0))/m^2 at m = 1e-3")
closed = {"GREV": 1 / math.sqrt(2), "GSAME": math.sqrt(2), "SREV": math.asinh(0.5), "CREV": 1 / math.sqrt(5)}
def S_over_m2(k, l, m=1e-3):
    r = lambda u: float(k(u) * l(-u))
    return (r(m) + r(-m) - 2 * r(0.0)) / m ** 2
for fid, cstar in closed.items():
    vals = []
    for c in (0.98 * cstar, 1.02 * cstar):
        k, l = family(fid, c)
        s = max(S_over_m2(k, l), S_over_m2(l, k), S_over_m2(k, k), S_over_m2(l, l))
        vals.append("c = %.5f: max S/m^2 = %+.3e (%s)" % (c, s, "(C0) holds" if s <= 0 else "(C0) fails"))
    print("  %-5s c* = %.6f ; %s ; %s" % (fid, cstar, vals[0], vals[1]))
for c in (0.05, 0.5):
    k, l = family("LREV", c)
    print("  LREV  c = %.2f: S/m^2 = %+.3e ((C0) fails for every c > 0)" % (c, S_over_m2(k, l)))
print("  check: sigma/sqrt 2 = %.10f, sqrt 2 = %.10f, asinh(1/2) = %.10f, 1/sqrt 5 = %.10f"
      % (1 / math.sqrt(2), math.sqrt(2), math.asinh(0.5), 1 / math.sqrt(5)))

# ---- 2. two-point test ----
print("2. two tiny pieces at distance m (point limit): lambda(M_l M_k) / (4 k(0) l(0))")
def two_point(k, l, m):
    Mk = np.array([[k(0.0), k(-m)], [k(m), k(0.0)]], float)
    Ml = np.array([[l(0.0), l(-m)], [l(m), l(0.0)]], float)
    lam = max(abs(np.linalg.eigvals(Ml @ Mk)))
    return lam / (4 * float(k(0.0)) * float(l(0.0)))
for fid, c in (("GREV", 0.70), ("GREV", 0.72), ("GREV", 1.0), ("GSAME", 1.40), ("GSAME", 1.43), ("SREV", 0.45), ("SREV", 0.5)):
    k, l = family(fid, c)
    best = max(two_point(k, l, m) for m in np.linspace(1e-3, 3.0, 3000))
    print("  %-5s c = %.2f: best over m in (0, 3] = %.6f (%s)" % (fid, c, best, "network wins" if best > 1 + 1e-12 else "interval not beaten"))

# ---- 3. judged cells ----
def nodes(lengths, gaps, n):
    g, w = np.polynomial.legendre.leggauss(n)
    xs, ws, x0 = [], [], 0.0
    for i, L in enumerate(lengths):
        npan = max(1, int(math.ceil(L / 0.05)))
        h = L / npan
        for p in range(npan):
            a0 = x0 + p * h
            xs.append(a0 + (g + 1) * h / 2); ws.append(w * h / 2)
        x0 += L + (gaps[i] if i < len(gaps) else 0.0)
    return np.concatenate(xs), np.concatenate(ws)
def Lam(k, l, lengths, gaps, n):
    x, w = nodes(lengths, gaps, n)
    D = x[:, None] - x[None, :]
    Kk = k(D) * w[None, :]; Kl = l(D) * w[None, :]
    return max(abs(np.linalg.eigvals(Kl @ Kk)))
print("3. judged cells (word W0): ratio = Lambda(best network reported) / Lambda(interval); two resolutions")
cells = [
    ("GREV", 1.0, 0.05, [0.024999998998877157, 0.025000001001122853], [0.8902685074090971], 1.1744217897947284),
    ("GREV", 1.0, 0.2, [0.09999999416063704, 0.10000000583936297], [0.8139652253603523], 1.1669188401716803),
    ("GREV", 0.72, 0.05, [0.024999922164537454, 0.023518500102496967, 0.0014815777329655782], [0.17331511115798579, 0.0], 1.0003432308456732),
    ("SREV", 0.5, 0.05, [0.02499999978748059, 0.02500000021251941], [0.16094512436190725], 1.0010939202946287),
    ("GSAME", 1.43, 0.05, [0.024999932112517453, 0.025000067887482547], [0.12994651674531915], 1.0001252479867244),
]
for fid, c, a, Ls, Gs, rep in cells:
    k, l = family(fid, c)
    out = []
    for n in (8, 16):
        out.append(Lam(k, l, Ls, Gs, n) / Lam(k, l, [a], [], n))
    print("  %-5s c = %.2f a = %.2f: ratio %.9f (n=8), %.9f (n=16); reported %.9f; %s"
          % (fid, c, a, out[0], out[1], rep, "network wins" if out[1] > 1 + 1e-7 else "not beaten"))

# ---- 4. interval value ----
k, l = family("GREV", 0.5)
v = [Lam(k, l, [1.0], [], n) for n in (8, 16)]
print("4. GREV c = 0.5, W0, interval a = 1: Lambda = %.11f (n=8), %.11f (n=16); reported 0.11346131038" % tuple(v))

# ---- 5. symmetric control ----
rng = np.random.default_rng(1)
k = l = phi
worst = 0.0
lam_int = Lam(k, l, [1.0], [], 12)
for _ in range(20):
    p = int(rng.integers(2, 5))
    Ls = list(rng.dirichlet(np.ones(p)) * 1.0); Gs = list(rng.uniform(0, 4, p - 1))
    worst = max(worst, Lam(k, l, Ls, Gs, 12) / lam_int)
print("5. symmetric control k = l = standard Gaussian, a = 1, 20 random networks: max ratio = %.12f (must be <= 1)" % worst)
print("DONE")
