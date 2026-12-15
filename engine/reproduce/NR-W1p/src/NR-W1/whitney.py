#!/usr/bin/env python3
"""Whitney numbers of the second kind W_i for the duals of parallel extensions of uniform matroids.

Setting (following M. Larson, arXiv:2607.02208, Example 2.2 / Theorem 2.3):
  N = uniform matroid U_{m,k} with its k elements replaced by parallel classes of sizes a_1..a_k.
  M = N* has rank r = (sum a_j) - m, and
      W_{r-i}(M) = #{ cyclic sets S of N with |S| - rk_N(S) = i }.
  A set S with profile (s_1..s_k), s_j = |S cap class j|, T = #{j : s_j > 0}, has
      rk_N(S) = min(m, T),
  and S is cyclic (a union of circuits) iff  T >= m+1  or  every nonzero s_j is >= 2.
Everything below is exact integer arithmetic.

Verification: k=4, m=3, a=(26,26,26,1) reproduces Larson's W_75=18551, W_74=983775, W_73=52954525.
"""
import sys, itertools
from math import comb

def polymul(p, q, cap):
    out = [0]*(min(len(p)+len(q)-1, cap+1))
    for i, pi in enumerate(p):
        if pi == 0 or i > cap: continue
        for j, qj in enumerate(q):
            if i+j > cap: break
            out[i+j] += pi*qj
    return out

def whitney(a, m, cap=None):
    """Return list W[0..r] of Whitney numbers of the second kind of M = N*, N = U_{m,k} with
    parallel classes of sizes a (len k).  cap limits the nullity range computed (default: all)."""
    k = len(a); n = sum(a); r = n - m
    assert 1 <= m < k
    maxnull = r if cap is None else min(r, cap)
    deg = maxnull + k + 2
    # f_j = (1+x)^{a_j} - 1  (class nonempty), g_j = (1+x)^{a_j} - 1 - a_j x (class with s_j >= 2)
    f = [[comb(aj, s) for s in range(min(aj, deg)+1)] for aj in a]
    for j in range(k):
        f[j] = f[j][:]; f[j][0] -= 1
    g = [f[j][:] for j in range(k)]
    for j in range(k):
        if len(g[j]) > 1: g[j][1] -= a[j]
    cnt = [0]*(maxnull+1)
    cnt[0] = 1                      # S = empty set, nullity 0
    for A in itertools.chain.from_iterable(itertools.combinations(range(k), t) for t in range(1, k+1)):
        t = len(A)
        if t >= m+1:
            p = [1]
            for j in A: p = polymul(p, f[j], deg)
            for i in range(0, maxnull+1):
                e = i + m
                if e < len(p): cnt[i] += p[e]
        else:
            p = [1]
            for j in A: p = polymul(p, g[j], deg)
            for i in range(0, maxnull+1):
                e = i + t
                if e < len(p): cnt[i] += p[e]
    # W_{r-i} = cnt[i]
    W = [0]*(r+1)
    for i in range(maxnull+1): W[r-i] = cnt[i]
    return W, r

def lc_failures(W, r, lo=0):
    """Indices i with W_i^2 < W_{i-1}W_{i+1} (log-concavity failures), 1<=i<=r-1, W_i all > 0."""
    out = []
    for i in range(max(1, lo), r):
        if W[i-1] and W[i] and W[i+1] and W[i]*W[i] < W[i-1]*W[i+1]:
            out.append(i)
    return out

if __name__ == '__main__':
    W, r = whitney((26,26,26,1), 3)
    print("check Larson Example 2.2: r =", r, "W_75 =", W[75], "W_74 =", W[74], "W_73 =", W[73])
    print("  W_74^2 < W_73*W_75 ?", W[74]**2 < W[73]*W[75])
