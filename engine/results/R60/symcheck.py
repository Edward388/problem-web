#!/usr/bin/env python3
"""Third check of a pair-correlation certificate WITHOUT the coordinate-permutation averaging (results writer, 2026-12-29).
Uses only the lemma as proved for one tiling T (f(0)=1; f=0 on (B-B)-0; f(-d)=f(d); 0<=f<=1; sum_b f(v-b)=1 for every v):
one variable per pair {d,-d} of vectors (no identification under S_n). Each certificate equation at v with multiplier y is
replaced by the equations at all distinct coordinate permutations p of v, each with multiplier y/(number of permutations).
Valid iff sum y > sum over pairs of max over the allowed interval of (coefficient * f).
Usage: symcheck.py n t k CERTFILE"""
import sys, itertools
from fractions import Fraction
from collections import Counter
n,t,k = map(int, sys.argv[1:4]); path = sys.argv[4]
B = [b for b in itertools.product(range(k+1), repeat=n) if sum(1 for x in b if x) <= t]
def perms(v):
    v = sorted(v); out = []; used = [False]*len(v); cur = []
    def rec():
        if len(cur) == len(v): out.append(tuple(cur)); return
        prev = None
        for i,x in enumerate(v):
            if used[i] or x == prev: continue
            prev = x; used[i] = True; cur.append(x); rec(); cur.pop(); used[i] = False
    rec(); return out
def key(d):
    m = tuple(-x for x in d)
    return d if d <= m else m
def in_diff(d):
    return all(abs(x) <= k for x in d) and sum(1 for x in d if x > 0) <= t and sum(1 for x in d if x < 0) <= t
coef = {}; rhs = Fraction(0); neq = 0; nrows = 0
for line in open(path):
    if not line.startswith('EQ'): continue
    parts = line.split()
    vs, ys = (parts[1], parts[2]) if len(parts) == 3 else ('', parts[1])
    a = [int(x) for x in vs.split(',') if x != '']
    v = a + [0]*(n-len(a)); y = Fraction(ys); rhs += y; neq += 1
    P = perms(v); nrows += len(P); cnt = Counter()
    for p in P:
        for b in B:
            cnt[key(tuple(p[i]-b[i] for i in range(n)))] += 1
    w = y / len(P)
    for kk, c in cnt.items(): coef[kk] = coef.get(kk, Fraction(0)) + w*c
mx = Fraction(0)
for kk, c in coef.items():
    if all(x == 0 for x in kk): mx += c
    elif in_diff(kk): pass
    elif c > 0: mx += c
gap = rhs - mx
print(f'B({n},{t},{k},0) {path.split("/")[-1]}: certificate equations {neq}, expanded equations {nrows}, pair variables {len(coef)}, gap = {gap} -> {"VALID (no tiling)" if gap > 0 else "NOT VALID"}')
