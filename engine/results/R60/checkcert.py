#!/usr/bin/env python3
"""Independent exact checker for pair-correlation LP certificates (second code; does not import lpcert.py).
Certificate lines 'EQ a1,a2,...,as y' mean: the equation at v = (a1,...,as,0,...,0) in Z^n,
  sum_{b in B} f(v - b) = 1, is taken with multiplier y (a rational).
Valid constraints on f (FAMILY.md Lemma 1): f(0) = 1; f(d) = 0 if d != 0 and d in B - B; 0 <= f(d) <= 1;
f(sigma d) = f(d) = f(-d). B - B membership is tested directly: |d_i| <= k for all i, at most t positive and at most
t negative entries. The certificate is valid iff sum y > sum over orbits of max_{f in its interval} (coefficient * f).
B is enumerated as all vectors in {0..k}^n with at most t nonzero entries (full product, no sparse tricks).
Usage: checkcert.py n t k CERTFILE"""
import sys, itertools
from fractions import Fraction
n,t,k = map(int, sys.argv[1:4]); path = sys.argv[4]
B = [b for b in itertools.product(range(k+1), repeat=n) if sum(1 for x in b if x != 0) <= t]
def key(d):
    a = tuple(sorted(d)); m = tuple(sorted(-x for x in d))
    return a if a <= m else m
def in_diff(d):
    return all(abs(x) <= k for x in d) and sum(1 for x in d if x > 0) <= t and sum(1 for x in d if x < 0) <= t
coef = {}; rhs = Fraction(0); neq = 0
for line in open(path):
    if not line.startswith('EQ'): continue
    parts = line.split()
    vs, ys = (parts[1], parts[2]) if len(parts) == 3 else ('', parts[1])
    a = [int(x) for x in vs.split(',') if x != '']
    v = a + [0]*(n-len(a)); y = Fraction(ys); rhs += y; neq += 1
    for b in B:
        d = tuple(v[i]-b[i] for i in range(n)); kk = key(d)
        coef[kk] = coef.get(kk, Fraction(0)) + y
mx = Fraction(0)
for kk, c in coef.items():
    if all(x == 0 for x in kk): mx += c
    elif in_diff(kk): pass
    else: mx += c if c > 0 else 0
gap = rhs - mx
print(f'B({n},{t},{k},0) |B|={len(B)} {path.split("/")[-1]}: equations {neq}, orbits touched {len(coef)}, sum y = {rhs}, max = {mx}, gap = {gap} -> {"VALID (no tiling)" if gap > 0 else "NOT VALID"}')
