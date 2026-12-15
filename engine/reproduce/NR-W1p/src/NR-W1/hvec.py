#!/usr/bin/env python3
"""For M = N*, N = U_{m,k} with parallel classes of sizes a_1..a_k (same family as whitney.py):
compute the h-vector of the independence complex of M (from T_M(x,1) = T_N(1,x)) and the
Whitney numbers of the second kind, and test
  - Dawson's conjecture: h-vector of a matroid independence complex is log-concave;
  - Rota's conjecture: Whitney numbers of the second kind W_i are unimodal;
  - Mason/ALOV theorem (control): independent-set numbers I_k are ultra-log-concave.
Exact integer arithmetic throughout."""
import itertools, sys
from math import comb
from whitney import whitney, polymul

def hvector(a, m):
    k = len(a); n = sum(a); r = n - m
    deg = n
    f = []
    for aj in a:
        p = [comb(aj, s) for s in range(aj+1)]; p[0] -= 1; f.append(p)
    # A_sigma = # { S : #classes met >= m, |S| = sigma }
    A = [0]*(n+1)
    for T in range(m, k+1):
        for sub in itertools.combinations(range(k), T):
            p = [1]
            for j in sub: p = polymul(p, f[j], deg)
            for s, v in enumerate(p):
                if v: A[s] += v
    # P(x) = sum_sigma A_sigma (x-1)^{sigma-m}
    P = [0]*(r+1)
    for sigma in range(m, n+1):
        if not A[sigma]: continue
        e = sigma - m
        for t in range(e+1):
            P[t] += A[sigma]*comb(e, t)*((-1)**(e-t))
    h = [P[r-i] for i in range(r+1)]
    return h, r

def ivector(h, r):
    """independent-set numbers from the h-vector: f_{i-1} = sum_j h_j C(r-j, i-j)."""
    I = [0]*(r+1)
    for i in range(r+1):
        I[i] = sum(h[j]*comb(r-j, i-j) for j in range(i+1))
    return I

def lcfail(v):
    return [i for i in range(1, len(v)-1) if v[i-1] and v[i+1] and v[i]*v[i] < v[i-1]*v[i+1]]
def ulcfail(v, n):
    """ULC with the ground-set normalisation C(n,k), n = size of the ground set."""
    out = []
    for i in range(1, len(v)-1):
        l = v[i]*v[i]*comb(n,i-1)*comb(n,i+1)
        rgt = v[i-1]*v[i+1]*comb(n,i)*comb(n,i)
        if l < rgt: out.append(i)
    return out
def unimodalfail(v):
    w = [x for x in v if x != 0]
    up = True; out = []
    for i in range(1, len(w)):
        if w[i] > w[i-1]:
            if not up: out.append(i)
        elif w[i] < w[i-1]: up = False
    return out

if __name__ == '__main__':
    for a, m in [((26,26,26,1), 3), ((26,26,26,26,1), 4), ((26,26,42,1), 3), ((3,3,3,1), 3), ((2,2,2,2), 3)]:
        h, r = hvector(a, m)
        W, r2 = whitney(a, m)
        I = ivector(h, r)
        print("a=%s m=%d r=%d" % (a, m, r))
        print("   h-vector LC failures (Dawson):", lcfail(h)[:10], " len h =", len(h))
        print("   W unimodality failures (Rota):", unimodalfail(W)[:10], "  W LC failures:", lcfail(W)[:10])
        print("   I ULC failures (Mason, theorem - control, must be empty):", ulcfail(I, sum(a))[:10])
