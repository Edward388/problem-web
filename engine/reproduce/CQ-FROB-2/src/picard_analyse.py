#!/usr/bin/env python3
"""Analyse out/picard/p_*.txt (RES lines): p*d0 by residue class, Poisson fit d0 = c p^-beta per class (profile 95% range)."""
import sys, re, glob, math
rows = []
for f in glob.glob(sys.argv[1] + "/p_*.txt"):
    for line in open(f):
        m = re.match(r"RES p=(\d+) mod3=(\d) N=(\d+) hist=(\{.*\}) d0=", line)
        if m:
            p, r, N = int(m.group(1)), int(m.group(2)), int(m.group(3)); h = eval(m.group(4))
            rows.append((p, r, N, h.get(0, 0)))
rows.sort()
for r in (2, 1):
    sel = [x for x in rows if x[1] == r and x[0] >= 11]
    print("class p = %d mod 3: %d primes" % (r, len(sel)))
    for lo, hi in [(11, 100), (100, 200), (200, 400), (400, 700)]:
        s = [x for x in sel if lo <= x[0] < hi]
        if s:
            v = [x[0]*x[3]/x[2] for x in s]
            print("  p in [%d,%d): mean p*d0 = %.3f over %d primes, hits %d" % (lo, hi, sum(v)/len(v), len(s), sum(x[3] for x in s)))
    def nll(beta):
        num = sum(x[3] for x in sel); den = sum(x[2]*x[0]**(-beta) for x in sel)
        c = num/den
        return -sum(x[3]*math.log(c*x[2]*x[0]**(-beta)) - c*x[2]*x[0]**(-beta) for x in sel)
    grid = [0.5 + 0.005*i for i in range(401)]
    vals = [nll(b) for b in grid]; i0 = min(range(len(grid)), key=lambda i: vals[i])
    ok = [grid[i] for i in range(len(grid)) if vals[i] - vals[i0] <= 1.92]
    print("  MLE beta = %.3f, 95%% profile range [%.3f, %.3f]" % (grid[i0], min(ok), max(ok)))
