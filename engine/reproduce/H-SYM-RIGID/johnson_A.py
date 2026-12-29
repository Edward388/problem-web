#!/usr/bin/env python3
"""Code A (H-SYM-RIGID step 2): Johnson scheme J(n,k) decompositions D_s, exact over Q.
Builds relations from intersection sizes, solves for d with Eberlein values (Fractions),
exact rank of the integer-scaled M - S by fraction-free Bareiss elimination.
Usage: python3 johnson_A.py k seed n [n2 ...]   -> JSON lines on stdout."""
import sys, json, random, itertools
from fractions import Fraction
from math import comb, lcm

def eberlein(n, k, i, j):
    return sum((-1)**t * comb(j, t) * comb(k-j, i-t) * comb(n-k-j, i-t) for t in range(i+1))

def solve(Ain, b):
    m = len(b); A = [[Fraction(x) for x in row] + [Fraction(bb)] for row, bb in zip(Ain, b)]
    for c in range(m):
        p = next(r for r in range(c, m) if A[r][c] != 0)  # StopIteration = singular
        A[c], A[p] = A[p], A[c]
        for r in range(m):
            if r != c and A[r][c] != 0:
                f = A[r][c] / A[c][c]
                A[r] = [x - f*y for x, y in zip(A[r], A[c])]
    return [A[i][m] / A[i][i] for i in range(m)]

def bareiss_rank(M):
    M = [row[:] for row in M]; n = len(M); m = len(M[0]); r = 0; prev = 1
    for c in range(m):
        p = next((i for i in range(r, n) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        for i in range(r+1, n):
            for jj in range(c+1, m):
                M[i][jj] = (M[i][jj]*M[r][c] - M[i][c]*M[r][jj]) // prev
            M[i][c] = 0
        prev = M[r][c]; r += 1
        if r == n: break
    return r

def run(k, n, seed):
    rng = random.Random(1000003*seed + 97*n + k)
    c = [rng.randint(-1000, 1000) or 1 for _ in range(k+1)]
    X = list(itertools.combinations(range(n), k)); N = len(X)
    rel = [[k - len(set(a) & set(b)) for b in X] for a in X]
    theta = [sum(c[i]*eberlein(n, k, i, j) for i in range(k+1)) for j in range(k+1)]
    out = []
    for s in range(k):
        js = list(range(k-s, k+1))
        d = solve([[eberlein(n, k, i, j) for i in range(s+1)] for j in js], [theta[j] for j in js])
        den = 1
        for x in d: den = lcm(den, x.denominator)
        coef = [Fraction(c[i]) - (d[i] if i <= s else 0) for i in range(k+1)]
        L = [[int(coef[rel[a][b]]*den) for b in range(N)] for a in range(N)]
        changes = sum(1 for a in range(N) for b in range(N) if rel[a][b] <= s and d[rel[a][b]] != 0)
        rk = bareiss_rank(L)
        out.append(dict(code='A', n=n, k=k, seed=seed, s=s, N=N, c=c, d=[str(x) for x in d], rank=rk, changes=changes,
                        pred_rank=comb(n, k-s-1), pred_changes=N*sum(comb(k, i)*comb(n-k, i) for i in range(s+1))))
    return out

if __name__ == '__main__':
    k = int(sys.argv[1]); seed = int(sys.argv[2])
    for n in map(int, sys.argv[3:]):
        for rec in run(k, n, seed):
            print(json.dumps(rec), flush=True)
