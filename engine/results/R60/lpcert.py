#!/usr/bin/env python3
"""Pair-correlation LP for tilings by B(n,t,k,0), general equation set V, with an exact Farkas certificate.
Equations (valid one by one for every tiling, see FAMILY.md Lemma 1): for v in V: sum_{b in B} f(v - b) = 1.
Constraints: f(0) = 1, f(d) = 0 for d in (B - B) minus 0, 0 <= f <= 1, f invariant under S_n x {+-1}.
V = S_n-orbit representatives v with entries in [lo, hi], at most S nonzero, at most m entries outside {-1,0,1}.
If the LP is infeasible, a Farkas vector y (one rational per equation) is found from the phase-1 duals, rounded,
and checked in exact rational arithmetic: sum_v y_v > sum_j max over the allowed interval of (A^T y)_j f_j.
Writes the certificate to OUT (if given): lines 'EQ <v-multiset> <y>'.
Usage: lpcert.py n t k lo hi S m [OUT]"""
import sys, itertools
from fractions import Fraction
from scipy.optimize import linprog
import numpy as np

def canon(entries):
    nz = sorted(x for x in entries if x)
    return min(tuple(nz), tuple(sorted(-x for x in nz)))

def ballsparse(n,t,k):
    Bs = [()]
    for s in range(1, t+1):
        for idx in itertools.combinations(range(n), s):
            for vals in itertools.product(range(1,k+1), repeat=s):
                Bs.append(tuple(zip(idx, vals)))
    return Bs

def build(n,t,k,lo,hi,S,m):
    Bs = ballsparse(n,t,k)
    vals = [x for x in range(lo, hi+1) if x != 0]
    reps = []
    for s in range(0, min(S,n)+1):
        for ms in itertools.combinations_with_replacement(vals, s):
            if sum(1 for x in ms if abs(x) >= 2) <= m: reps.append(ms)
    var = {}; rows = []
    for ms in reps:
        v = list(ms) + [0]*(n-len(ms)); row = {}
        for b in Bs:
            d = list(v)
            for (i,x) in b: d[i] -= x
            c = canon(d)
            if c not in var: var[c] = len(var)
            row[var[c]] = row.get(var[c],0)+1
        rows.append(row)
    zero = set()
    for b in Bs:
        for c in Bs:
            if b == c: continue
            d = [0]*n
            for (i,x) in b: d[i] += x
            for (i,x) in c: d[i] -= x
            cc = canon(d)
            if cc: zero.add(cc)
    lob = {}; hib = {}
    for c,j in var.items():
        if c == (): lob[j] = hib[j] = 1
        elif c in zero: lob[j] = hib[j] = 0
        else: lob[j], hib[j] = 0, 1
    return reps, var, rows, lob, hib, len(Bs)

def exact_check(rows, y, lob, hib):
    # rhs: sum y ; max of y^T A f over box
    N = len(lob); c = [Fraction(0)]*N
    for yi, row in zip(y, rows):
        if yi == 0: continue
        for j,a in row.items(): c[j] += yi*a
    mx = sum((cj*hib[j] if cj > 0 else cj*lob[j]) for j,cj in enumerate(c))
    return sum(y) - mx

def main():
    n,t,k,lo,hi,S,m = map(int, sys.argv[1:8]); out = sys.argv[8] if len(sys.argv) > 8 else None
    reps, var, rows, lob, hib, nb = build(n,t,k,lo,hi,S,m)
    N = len(var); M = len(rows)
    A = np.zeros((M,N))
    for i,r in enumerate(rows):
        for j,v in r.items(): A[i,j] = v
    # phase 1: min sum(sp + sm) s.t. A f + sp - sm = 1
    Af = np.hstack([A, np.eye(M), -np.eye(M)])
    cost = np.concatenate([np.zeros(N), np.ones(2*M)])
    bounds = [(lob[j], hib[j]) for j in range(N)] + [(0,None)]*(2*M)
    res = linprog(cost, A_eq=Af, b_eq=np.ones(M), bounds=bounds, method='highs')
    head = f'B({n},{t},{k},0) |B|={nb} V: entries [{lo},{hi}] supp<={S} big<={m}  vars={N} eqs={M}'
    if res.status != 0: print(head, 'LP error', res.message); return
    if res.fun < 1e-9: print(head, f'FEASIBLE (phase-1 value {res.fun:.2e})'); return
    yd = res.eqlin.marginals
    best = None
    for den in (1, 2, 4, 8, 16, 64, 256, 1024, 4096, 65536, 10**6):
        y = [Fraction(round(v*den), den) for v in yd]
        g = exact_check(rows, y, lob, hib)
        if g > 0: best = (den, y, g); break
    if best is None:
        print(head, f'INFEASIBLE (float, phase-1 value {res.fun:.4g}); exact rounding FAILED'); return
    den, y, g = best
    used = sum(1 for v in y if v != 0)
    print(head, f'INFEASIBLE (phase-1 value {res.fun:.4g}); EXACT Farkas certificate: gap {g} = {float(g):.4g}, denominator {den}, {used} equations used')
    if out:
        with open(out,'w') as fh:
            fh.write(f'# {head}\n# Farkas certificate for the pair-correlation LP; gap {g}\n')
            for ms, yi in zip(reps, y):
                if yi != 0: fh.write('EQ ' + ','.join(map(str,ms)) + ' ' + str(yi) + '\n')
main()
