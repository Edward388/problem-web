#!/usr/bin/env python3
"""XCHK: Code A vs Code B exactly (N = 7), Code A vs Code C (float) on larger K_{a,b}."""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import graph_full as B, lumped_kab as A, float_kab as C
T0 = time.time(); bad = 0; n = 0
r = Fr(11, 10)
for lam in (Fr(1, 2), Fr(0), Fr(1)):
    for (a, b) in ((1, 6), (3, 4), (2, 5)):
        if time.time() - T0 > 20: print("BUDGET STOP exact N=7"); break
        x = B.fixation_uniform(B.complete_bipartite(a, b), r, lam); y = A.rho_kab(a, b, r, lam); n += 1
        if x != y: bad += 1; print("MISMATCH", a, b, lam)
    Kn = B.simple_graph(7, [(i, j) for i in range(7) for j in range(i + 1, 7)])
    if time.time() - T0 < 20:
        n += 1
        if B.fixation_uniform(Kn, r, lam) != A.rho_kn(7, r, lam): bad += 1; print("MISMATCH K7", lam)
print("XCHK exact N=7 compared", n, "mismatches", bad)
worst = 0.0; m = 0
for (a, b) in ((4, 12), (5, 20), (10, 12), (7, 14)):
    for rr in (Fr(1001, 1000), Fr(11, 10)):
        for lam in (Fr(1, 2), Fr(3, 5)):
            ex = A.rho_kab(a, b, rr, lam); fl = C.rho_float(a, b, float(rr), float(lam)); m += 1
            worst = max(worst, abs(fl - float(ex)) / float(ex))
print("XCHK float compared", m, "worst relative error", worst)
