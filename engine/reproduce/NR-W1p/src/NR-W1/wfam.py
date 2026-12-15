#!/usr/bin/env python3
"""NR-W1 hardening: closed-form families (exact integers). Runs in about a second.

Checks log-concavity of the Whitney numbers of the second kind W_i, both on the lower half (i <= r/2, clause (a))
and on the whole range (Mason's original form), for
  PG(r-1,q):  W_i = [r choose i]_q                                    (r <= 40, q in Q)
  AG(r-1,q):  W_0 = 1, W_i = q^(r-i) [r-1 choose i-1]_q  (i >= 1)    (r <= 40, q in Q)
  Dowling Q_n(G), |G| = m:  W_{n-k} = sum_i C(n,i) m^(i-k) S(i,k)    (n <= 40, m <= 12; m = 1 is M(K_{n+1}))
  Boolean B_r and uniform U_{r,n}:  W_i = C(n,i) (i < r), W_r = 1    (r <= 40, n <= 60)
  direct sums (Whitney sequences convolve) of Larson's G_t (t = 26..30) with B_s, PG(s-1,q), and q-lifts
    (Divoux-Lowen-Wang Lemma 4.1: W_i(M') = q^i W_i(M) + W_{i-1}(M)), reporting the lowest failure index i
    and its excess i - r/2 (clause (a) asks that every failure have i > r/2).
"""
import sys, os
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from whitney import whitney

def gauss(n, k, q):
    if k < 0 or k > n: return 0
    num = den = 1
    for j in range(k):
        num *= q**(n-j) - 1; den *= q**(j+1) - 1
    return num // den

def stirling2_table(N):
    S = [[0]*(N+1) for _ in range(N+1)]; S[0][0] = 1
    for i in range(1, N+1):
        for k in range(1, i+1): S[i][k] = k*S[i-1][k] + S[i-1][k-1]
    return S
S2 = stirling2_table(45)

def fails(W):
    r = len(W)-1
    return [i for i in range(1, r) if W[i]*W[i] < W[i-1]*W[i+1]]

def conv(A, B):
    out = [0]*(len(A)+len(B)-1)
    for i, x in enumerate(A):
        for j, y in enumerate(B): out[i+j] += x*y
    return out

def report(name, cases):
    nlow = nall = 0; ex = []
    for label, W in cases:
        f = fails(W); r = len(W)-1
        if f: nall += 1; ex.append((label, f, r))
        if any(2*i <= r for i in f): nlow += 1
    print(f"{name}: {len(cases)} matroids; with a failure anywhere: {nall}; with a failure at i <= r/2: {nlow}")
    for e in ex[:6]: print("   failure", e)

Q = [2, 3, 4, 5, 7, 8, 9, 11, 13, 16]
report("PG(r-1,q), r<=40", [((r, q), [gauss(r, i, q) for i in range(r+1)]) for r in range(2, 41) for q in Q])
report("AG(r-1,q), r<=40", [((r, q), [1]+[q**(r-i)*gauss(r-1, i-1, q) for i in range(1, r+1)])
                            for r in range(2, 41) for q in Q])
def dowling(n, m):
    W = [0]*(n+1)
    for k in range(n+1): W[n-k] = sum(comb(n, i)*m**(i-k)*S2[i][k] for i in range(k, n+1))
    return W
report("Dowling Q_n(G), n<=40, |G|<=12", [((n, m), dowling(n, m)) for n in range(2, 41) for m in range(1, 13)])
report("U_{r,n}, r<=40, n<=60", [((r, n), [comb(n, i) for i in range(r)]+[1]) for r in range(2, 41) for n in range(r, 61)])

print("\nDirect sums and q-lifts of Larson's G_t (lowest failure index i, rank r, excess i - r/2):")
for t in (26, 28, 30):
    G, r = whitney((t, t, t, 1), 3)
    f = fails(G); print(f"  G_{t}: r={r}, failures at {f}, excess {min(f)-r/2:+.1f}")
    for s in (10, 40, 80, 160):
        B = [comb(s, i) for i in range(s+1)]
        W = conv(G, B); f = fails(W); R = len(W)-1
        print(f"  G_{t} + B_{s}: R={R}, failures {f[:4]}{'...' if len(f)>4 else ''}, excess {(min(f)-R/2) if f else 'none'}")
    for s, q in ((9, 1009), (21, 10007), (41, 2**61-1)):
        P = [gauss(s, i, q) for i in range(s+1)]
        W = conv(G, P); f = fails(W); R = len(W)-1
        print(f"  G_{t} + PG({s-1},{q}): R={R}, failures {f[:4]}, excess {(min(f)-R/2) if f else 'none'}")
    W = G[:]
    for q in (2, 3, 5, 7):          # iterated q-lift formula (realizability over F_q is not needed for the count test)
        W = [W[0]] + [q**i*W[i] + W[i-1] for i in range(1, len(W))] + [W[-1]]
        f = fails(W); R = len(W)-1
        print(f"  G_{t} after q-lifts up to q={q}: R={R}, failures {f}, excess {(min(f)-R/2) if f else 'none'}")
