#!/usr/bin/env python3
"""R74 numerical sanity check (not part of the proof).

Standard library only. Checks
  (i)  the exact counterexamples for claims 2-5 of engine/results/R74.md (both sets: reading and maker side),
       by a generic equilibrium-yield routine for piecewise-constant life histories compared with the closed forms;
  (ii) a random check of the bound S(F*) <= S_0/2 under (H1), (H2).
Last line: ALL PASS or FAIL.
"""
import math, random

OK = True
def check(name, cond, info=""):
    global OK
    OK = OK and bool(cond)
    print(("PASS " if cond else "FAIL ") + name + ("  " + info if info else ""))

# ---------- generic model: pieces = list of (length, M, w, m, s) ----------
def phi_N(pieces, F):
    L = 1.0; phi = 0.0; N = 0.0
    for (h, M, w, m, s) in pieces:
        c = M + F * s
        I = L * h if c == 0 else L * (-math.expm1(-c * h)) / c
        phi += m * w * I
        N += s * w * I
        L *= math.exp(-c * h)
    return phi, N

def Y_of(pieces, Sinv, F):
    phi, N = phi_N(pieces, F)
    if phi <= 0:
        return 0.0, 0.0
    S = Sinv(math.log(phi))
    return F * S * N / phi, S

def maximise(pieces, Sinv, Fmax=1e3, n=3000):
    grid = [0.0] + [1e-4 * (Fmax / 1e-4) ** (k / (n - 1)) for k in range(n)]
    vals = [Y_of(pieces, Sinv, F)[0] for F in grid]
    k = max(range(len(grid)), key=lambda i: vals[i])
    if k == len(grid) - 1:
        return None
    a, b = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
    g = (math.sqrt(5) - 1) / 2
    for _ in range(200):
        c, d = b - g * (b - a), a + g * (b - a)
        if Y_of(pieces, Sinv, c)[0] >= Y_of(pieces, Sinv, d)[0]:
            b = d
        else:
            a = c
    F = (a + b) / 2
    return F, Y_of(pieces, Sinv, F)

def BH(alpha, b=1.0):      # R = alpha S/(1+bS): u = ln((1+bS)/alpha)
    return lambda lp: max((alpha * math.exp(lp) - 1) / b, 0.0)
def Ricker(alpha, b=1.0):  # R = alpha S e^{-bS}: u = bS - ln alpha
    return lambda lp: max((lp + math.log(alpha)) / b, 0.0)
def Shepherd(alpha, delta, b=1.0):  # R = alpha S/(1+(bS)^delta): u = ln((1+(bS)^delta)/alpha), concave for delta <= 1
    return lambda lp: (max(alpha * math.exp(lp) - 1, 0.0)) ** (1 / delta) / b

print("== (i) exact counterexamples ==")
# Claim 2, reading: A=1, M=0, m=1; w=4,s=0 on [0,1/2); w=1,s=1 on [1/2,1]; alpha=1/2
L2 = [(0.5, 0, 4, 1, 0), (0.5, 0, 1, 1, 1)]
F, (Y, S) = maximise(L2, BH(0.5))
S0 = BH(0.5)(math.log(phi_N(L2, 0)[0]))
z = F / 2
check("claim 2 (reading) S0 = 1/4", abs(S0 - 0.25) < 1e-12)
check("claim 2 (reading) closed form Y = k(z)/2", abs(Y - (-math.expm1(-z)) ** 2 / (4 * z - math.expm1(-z)) / 2) < 1e-12)
check("claim 2 (reading) e^{-3/2} < 0.2243", math.exp(-1.5) < 0.2243)
check("claim 2 (reading) maximiser z* < 3/2 and S/S0 > 1/2", z < 1.5 and S / S0 > 0.5, "z*=%.6f S/S0=%.6f" % (z, S / S0))
# Claim 2, maker: A=2, M=0, w=1, m=1, s=1 on [1.5,2]; alpha=1.2
L2m = [(1.5, 0, 1, 1, 0), (0.5, 0, 1, 1, 1)]
r = maximise(L2m, BH(1.2), Fmax=1e4, n=6000)
S0m = BH(1.2)(math.log(phi_N(L2m, 0)[0]))
check("claim 2 (maker) S0 = 1.4", abs(S0m - 1.4) < 1e-12)
check("claim 2 (maker) finite maximiser with S > S0/2", r is not None and r[1][1] > 0.7 and r[1][0] > 0.8 / 1.5,
      "F*=%.4f S/S0=%.4f Y*=%.6f limit=%.6f" % (r[0], r[1][1] / S0m, r[1][0], 0.8 / 1.5) if r else "")

# Claim 3, reading: A=1, M=0, w=1; s=1 on [0,1/2], m=1 on [1/2,1]; piecewise u
L3 = [(0.5, 0, 1, 0, 1), (0.5, 0, 1, 1, 0)]
def Sinv3(lp):
    if lp <= -2 * math.log(2): return 0.0
    if lp <= -math.log(2): return 1 - (math.exp(-math.log(2) - lp) - 1) ** 2
    return 1 + lp + math.log(2)
F, (Y, S) = maximise(L3, Sinv3)
Fstar = 2 * math.log(1 + 1 / math.sqrt(3))
check("claim 3 (reading) unique maximiser F* = 2 ln(1+1/sqrt3), S* = 2/3", abs(F - Fstar) < 1e-6 and abs(S - 2 / 3) < 1e-9,
      "F*=%.8f S*=%.8f Y*=%.8f (4/(3 sqrt3)=%.8f)" % (F, S, Y, 4 / (3 * math.sqrt(3))))
check("claim 3 (reading) u not concave: (1+1/(2 sqrt2))^2 > 3/2", (1 + 1 / (2 * math.sqrt(2))) ** 2 > 1.5)
# Claim 3, maker: A=2, M=0, w=1; s=1 on [0,1], m=1 on (1,2]; u(S) = 10(S^10 - 1)
L3m = [(1.0, 0, 1, 0, 1), (1.0, 0, 1, 1, 0)]
Sinv3m = lambda lp: (1 + lp / 10) ** 0.1 if lp > -10 else 0.0
F, (Y, S) = maximise(L3m, Sinv3m, Fmax=10.0, n=6000)
lo, hi = 9.0, 10.0   # unique root of 1 - F/10 = 0.01 (1 - e^{-F})
for _ in range(100):
    mid = (lo + hi) / 2
    if 1 - mid / 10 - 0.01 * (1 - math.exp(-mid)) > 0: lo = mid
    else: hi = mid
check("claim 3 (maker) maximiser = root of 1 - F/10 = 0.01(1-e^{-F}); S*/S0 > 1/2",
      abs(F - lo) < 1e-5 and S > 0.5, "F*=%.9f (9.9 + %.2e), S*=%.6f, bound (0.0099)^0.1=%.6f" % (lo, lo - 9.9, S, 0.0099 ** 0.1))

# Claim 4, reading: A=1, M=0, w=m=s=1, alpha = max(2, e^{2/eps})
for eps in (0.5, 0.2, 0.1):
    al = max(2.0, math.exp(2 / eps))
    Lc = [(1.0, 0, 1, 1, 1)]
    F, (Y, S) = maximise(Lc, BH(al), Fmax=200)
    check("claim 4 (reading) eps=%g: F*=ln alpha, S*/S0 < eps" % eps,
          abs(F - math.log(al)) < 1e-3 and S / (al - 1) < eps, "S*/S0=%.6f formula=%.6f" % (S / (al - 1), 1 / math.log(al) - 1 / (al - 1)))
# Claims 4, 5, maker: life history L3m with Beverton-Holt alpha: S*/S0 = 1/(1+sqrt(alpha))
for al in (1.01, 1.5, 4.0, 100.0, 1e4):
    F, (Y, S) = maximise(L3m, BH(al), Fmax=50)
    check("claims 4-5 (maker) alpha=%g: S*/S0 = 1/(1+sqrt alpha)" % al,
          abs(S / (al - 1) - 1 / (1 + math.sqrt(al))) < 1e-6, "S*/S0=%.6f" % (S / (al - 1)))
# Claim 5, reading: life history L3 with Ricker alpha = 2 e^eta
for eps in (0.3, 0.1, 0.01):
    eta = eps if eps < 0.5 else 1.0
    F, (Y, S) = maximise(L3, Ricker(2 * math.exp(eta)), Fmax=50)
    x = F / 2
    check("claim 5 (reading) eps=%g: S* = 1 - e^{-x*}, S*/S0 > 1/2 - eps" % eps,
          abs(S - (1 - math.exp(-x))) < 1e-6 and S / eta > 0.5 - eps, "S*/S0=%.6f" % (S / eta))

print("== (ii) random check of S(F*) <= S0/2 under (H1), (H2) ==")
random.seed(74)
worst = 0.0; tried = 0; skipped = 0
for trial in range(300):
    n = random.randint(2, 7)
    k0 = random.randint(0, n - 1)            # leading immature pieces (m = 0), selectivity arbitrary
    r = sorted([random.uniform(0.05, 3) for _ in range(n - k0)], reverse=True)   # s/m nonincreasing
    pieces = []
    for j in range(n):
        h = random.uniform(0.2, 2); M = random.uniform(0, 0.8); w = random.uniform(0.1, 3)
        if j < k0:
            m, s = 0.0, random.uniform(0, 1)
        else:
            m = random.uniform(0.05, 1); s = r[j - k0] * m
        pieces.append([h, M, w, m, s])
    smax = max(p[4] for p in pieces)
    for p in pieces: p[4] /= smax
    # (H2) check on the pieces: s(a) m(b) <= s(b) m(a) for b <= a
    h2 = all(pieces[a][4] * pieces[b][3] <= pieces[b][4] * pieces[a][3] + 1e-12 for a in range(n) for b in range(a + 1))
    if not h2 or sum(p[2] * p[3] for p in pieces) == 0:
        skipped += 1; continue
    phi0 = phi_N(pieces, 0)[0]
    kind = trial % 3
    if kind == 0: rec = BH(random.uniform(1.05, 50) / phi0, random.uniform(0.2, 5))
    elif kind == 1: rec = Ricker(math.exp(random.uniform(0.05, 4)) / phi0, random.uniform(0.2, 5))
    else: rec = Shepherd(random.uniform(1.05, 50) / phi0, random.uniform(0.3, 1.0), random.uniform(0.2, 5))
    S0 = rec(math.log(phi0))
    res = maximise(pieces, rec, Fmax=1e3, n=1500)
    if res is None or S0 <= 0:
        skipped += 1; continue
    tried += 1
    worst = max(worst, res[1][1] / S0)
check("random: %d life histories with an interior maximiser (%d skipped), max S*/S0 <= 1/2" % (tried, skipped),
      worst <= 0.5 + 1e-6 and tried >= 200, "max S*/S0 = %.6f" % worst)
print("ALL PASS" if OK else "FAIL")
