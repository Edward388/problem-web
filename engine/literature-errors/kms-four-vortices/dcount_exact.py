#!/usr/bin/env python3
"""dcount_exact.py - exact rational computation of the symmetry count
d = 2N - 2 rank dJ + rank B for N point vortices on the round S^2 (G = SO(3), J = sum Gamma_i x_i), at rational points.
Phase space (S^2)^N, symplectic form sum Gamma_i sigma_i, sigma_i(u, v) = x_i . (u x v). B_ab = {J_a, J_b} = dJ_a W^-1 dJ_b^T in a tangent basis.
Exact arithmetic (fractions.Fraction); no floating point. Usage: python3 -I dcount_exact.py"""
from fractions import Fraction as F
import random, itertools
def cross(a, b): return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
def dot(a, b): return sum(p*q for p, q in zip(a, b))
def sphere_pt(p, q):  # inverse stereographic projection of rational (p, q): rational unit vector
    s = p*p + q*q
    return [2*p/(1+s), 2*q/(1+s), (s-1)/(1+s)]
def rank(M):
    M = [row[:] for row in M]; r = 0; cols = len(M[0]) if M else 0
    for c in range(cols):
        piv = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]; M[i] = [a - f*b for a, b in zip(M[i], M[r])]
        r += 1
    return r
def inv(M):
    n = len(M); A = [row[:] + [F(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for c in range(n):
        piv = next(i for i in range(c, n) if A[i][c] != 0); A[c], A[piv] = A[piv], A[c]
        p = A[c][c]; A[c] = [a / p for a in A[c]]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c]; A[i] = [a - f*b for a, b in zip(A[i], A[c])]
    return [row[n:] for row in A]
def dcount(G, X):
    N = len(G); T = []
    for x in X:
        e = [F(1), F(0), F(0)] if abs(x[0]) < F(9, 10) else [F(0), F(1), F(0)]
        t1 = cross(e, x); t2 = cross(x, t1); T.append((t1, t2))
    # dJ_a in the tangent basis: d(J_a)(t) = Gamma_i e_a . t
    dJ = [[G[i]*T[i][k][a] for i in range(N) for k in range(2)] for a in range(3)]
    W = [[F(0)]*(2*N) for _ in range(2*N)]
    for i in range(N):
        s = G[i]*dot(X[i], cross(T[i][0], T[i][1])); W[2*i][2*i+1] = s; W[2*i+1][2*i] = -s
    Wi = inv(W)
    B = [[sum(dJ[a][p]*Wi[p][q]*dJ[b][q] for p in range(2*N) for q in range(2*N)) for b in range(3)] for a in range(3)]
    L = [sum(G[i]*X[i][a] for i in range(N)) for a in range(3)]
    return 2*N - 2*rank(dJ) + rank(B), rank(dJ), rank(B), L, B
random.seed(20261228)
def rq(): return F(random.randint(-9, 9), random.randint(1, 7))
def rG(): return F(random.randint(1, 20), random.randint(1, 5))
def report(name, G, X):
    d, rj, rb, L, B = dcount(G, X)
    print(name, '| sum Gamma =', sum(G), '| L == 0:', all(c == 0 for c in L), '| rank dJ =', rj, '| rank B =', rb, '| d =', d)
    # check B_ab = +- eps_abc L_c exactly
    eps_ok = all(B[a][b] == sum(s*L[c] for c in range(3) for s in [((a-b)*(b-c)*(c-a))//2]) or B[a][b] == -sum(s*L[c] for c in range(3) for s in [((a-b)*(b-c)*(c-a))//2]) for a in range(3) for b in range(3))
    print('   B equals +-(eps_abc L_c) entrywise:', eps_ok)
    return d
res = {}
for k in range(5):  # (a) N = 4, generic positive strengths
    res.setdefault('a', []).append(report('(a) N=4 generic Gamma>0', [rG() for _ in range(4)], [sphere_pt(rq(), rq()) for _ in range(4)]))
for k in range(5):  # (b) N = 4, zero total circulation, generic positions (KMS literal reading)
    g = [rG(), rG(), -rG()]; g.append(-sum(g))
    if g[3] == 0: continue
    res.setdefault('b', []).append(report('(b) N=4 sum Gamma = 0', g, [sphere_pt(rq(), rq()) for _ in range(4)]))
# (c) N = 4, L = 0 (MV Theorem 2): choose Gamma_1..3, x_1..3 rational with |v| rational, v = sum_{i<4} Gamma_i x_i; x_4 = -v/|v|, Gamma_4 = |v|
found = 0
for trial in range(200000):
    g = [F(random.randint(1, 6)) for _ in range(3)]; X = [sphere_pt(F(random.randint(-4, 4), random.randint(1, 3)), F(random.randint(-4, 4), random.randint(1, 3))) for _ in range(3)]
    v = [sum(g[i]*X[i][a] for i in range(3)) for a in range(3)]; n2 = dot(v, v)
    if n2 == 0: continue
    num, den = n2.numerator, n2.denominator
    rn, rd = int(round(num**0.5)), int(round(den**0.5))
    if rn*rn != num or rd*rd != den: continue
    n = F(rn, rd); x4 = [-c/n for c in v]
    if len({tuple(x) for x in X + [x4]}) < 4: continue
    res.setdefault('c', []).append(report('(c) N=4 L = 0', g + [n], X + [x4])); found += 1
    if found >= 3: break
for k in range(3):  # (d) N = 3 generic (control)
    res.setdefault('d', []).append(report('(d) N=3 generic Gamma>0', [rG() for _ in range(3)], [sphere_pt(rq(), rq()) for _ in range(3)]))
print('SUMMARY d values:', {k: sorted(set(v)) for k, v in res.items()})
print('PRED KMS-1 (b) sum Gamma = 0, L != 0 gives d = 4 =', 'HELD' if res.get('b') and set(res['b']) == {4} else 'FAILED/MISSING')
print('PRED KMS-2 (c) L = 0 gives d = 2 =', 'HELD' if res.get('c') and set(res['c']) == {2} else 'FAILED/MISSING')
