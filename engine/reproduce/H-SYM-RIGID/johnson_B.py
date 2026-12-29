#!/usr/bin/env python3
"""Code B (H-SYM-RIGID step 2): independent verifier of code A's claimed decompositions.
Reads code A JSON lines, takes ONLY (n, k, c, d, s) as the certificate, rebuilds M and S from
symmetric differences |X ^ Y| = 2i (not intersection sizes), counts changed entries by comparing
the two matrices entrywise, and computes exact rank over Q by Fraction Gauss-Jordan on the row-
reduced form (a different algorithm from code A's Bareiss). Predictions recomputed by its own formula
(sum of multiplicities C(n,j) - C(n,j-1) over j < k-s; changes = N * sum of valencies counted from rows).
Usage: python3 johnson_B.py < A.jsonl"""
import sys, json, itertools
from fractions import Fraction

def rank_frac(rows):
    rows = [r[:] for r in rows]; rk = 0; ncol = len(rows[0])
    for col in range(ncol):
        piv = None
        for i in range(rk, len(rows)):
            if rows[i][col] != 0: piv = i; break
        if piv is None: continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = 1 / rows[rk][col]
        rows[rk] = [x*inv for x in rows[rk]]
        for i in range(len(rows)):
            if i != rk and rows[i][col] != 0:
                f = rows[i][col]
                rows[i] = [x - f*y for x, y in zip(rows[i], rows[rk])]
        rk += 1
    return rk

def binom(a, b):
    if b < 0 or b > a: return 0
    r = 1
    for t in range(b): r = r*(a-t)//(t+1)
    return r

for line in sys.stdin:
    a = json.loads(line); n, k, s = a['n'], a['k'], a['s']
    c = [Fraction(x) for x in a['c']]; d = [Fraction(x) for x in a['d']]
    X = [frozenset(t) for t in itertools.combinations(range(n), k)]; N = len(X)
    Mm = [[c[len(x ^ y)//2] for y in X] for x in X]
    Sm = [[(d[len(x ^ y)//2] if len(x ^ y)//2 <= s else Fraction(0)) for y in X] for x in X]
    L = [[Mm[i][j] - Sm[i][j] for j in range(N)] for i in range(N)]
    changes = sum(1 for i in range(N) for j in range(N) if L[i][j] != Mm[i][j])
    rk = rank_frac(L)
    pr = sum(binom(n, j) - binom(n, j-1) for j in range(0, k-s))
    pc = sum(sum(1 for y in X if len(X[0] ^ y)//2 <= s) for _ in [0]) * N
    print(json.dumps(dict(code='B', n=n, k=k, seed=a['seed'], s=s, N=N, rank=rk, changes=changes, pred_rank=pr, pred_changes=pc)), flush=True)
