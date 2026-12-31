#!/usr/bin/env python3
"""LE-20: exact check of Theorem 5 of L. Zhao, arXiv:2607.28168v1 (leader selection for strong structural
controllability, SSC, in matrix-weighted networks). Eq. (5) defines the SSC dimension as the MINIMUM of the
controllable-subspace dimension over all admissible nonzero weights; Theorem 5 says Phase I + Phase II give full SSC (= n d).
Instance (conventions of the paper's Section 6): d = 2, A = [[0,1],[-1,-2]], undirected path 1-2-3-4, every edge block
w_ij (B1 + B2) = w_ij [[1,1],[-1,1]] in both directions, leader {2}. System x' = ((I_4 kron A) - L) x + M y.
Standard library only (fractions). Run: python3 le20_check.py   (exit code 0 when every check reproduces)
"""
import sys
from fractions import Fraction as Fr

A = [[0, 1], [-1, -2]]
W = [[1, 1], [-1, 1]]            # B1 + B2
n, d = 4, 2
EDGES = [(0, 1), (1, 2), (2, 3)]
LEADER = 1                       # node 2 (0-based index 1)

def system(w):
    N = n * d
    Lb = [[Fr(0)] * N for _ in range(N)]
    for i in range(n):          # I_n kron A
        for a in range(d):
            for b in range(d):
                Lb[i*d+a][i*d+b] += A[a][b]
    for (i, j), wij in zip(EDGES, w):   # minus block Laplacian: L = D - Adj
        for a in range(d):
            for b in range(d):
                v = Fr(wij) * W[a][b]
                Lb[i*d+a][i*d+b] -= v; Lb[j*d+a][j*d+b] -= v
                Lb[i*d+a][j*d+b] += v; Lb[j*d+a][i*d+b] += v
    B = [[Fr(int(r == LEADER*d + c)) for c in range(d)] for r in range(N)]
    return Lb, B

def mul(X, Y): return [[sum(X[i][k] * Y[k][j] for k in range(len(Y))) for j in range(len(Y[0]))] for i in range(len(X))]

def rank(M):
    M = [row[:] for row in M]; r = 0
    for c in range(len(M[0])):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]; M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
    return r

def ctrb_rank(w):
    Lb, B = system(w); K = B; cols = [row[:] for row in B]
    for _ in range(n * d - 1):
        K = mul(Lb, K); cols = [c + k for c, k in zip(cols, K)]
    return rank(cols)

ok = True
def check(name, cond):
    global ok
    print(("OK   " if cond else "FAIL ") + name); ok &= bool(cond)

# Phase II: 1-dimensional WL colour refinement on the path with the leader individualised
nbr = {i: [j for e in EDGES for j in e if i in e and j != i] for i in range(n)}
col = {i: (1 if i == LEADER else 0) for i in range(n)}
for _ in range(n):
    sig = {i: (col[i], tuple(sorted(col[j] for j in nbr[i]))) for i in range(n)}
    keys = sorted(set(sig.values())); col = {i: keys.index(sig[i]) for i in range(n)}
check("Phase II: WL partition with leader {2} is discrete (4 cells)", len(set(col.values())) == n)
seen = {LEADER}; stack = [LEADER]
while stack:
    u = stack.pop()
    for v2 in nbr[u]:
        if v2 not in seen: seen.add(v2); stack.append(v2)
check("Phase I: each layer is the connected undirected path (one source component, containing the leader)", len(seen) == n)
r = ctrb_rank((1, 3, 2))
print("rank of controllability matrix at w = (1,3,2):", r)
check("w = (1,3,2): rank 6 < n d = 8 (so the SSC dimension of eq. (5) is at most 6)", r == 6)
check("control: w = (1,1,1) gives rank 8 (generic weights are fine)", ctrb_rank((1, 1, 1)) == 8)
# certificate: v = (-3,0,1,2) is an eigenvector (eigenvalue 1) of the weighted scalar path Laplacian, zero at the leader
Ls = [[1, -1, 0, 0], [-1, 4, -3, 0], [0, -3, 5, -2], [0, 0, -2, 2]]
v = [-3, 0, 1, 2]
check("L_s v = v and v(leader) = 0", [sum(Ls[i][j] * v[j] for j in range(4)) for i in range(4)] == v and v[LEADER] == 0)
Lb, B = system((1, 3, 2))
Z = [[Fr(v[i]) * int(a == e) for i in range(n) for a in range(d)] for e in range(d)]   # rows z_e = v kron e_e
check("z^T M = 0 for both certificate vectors", all(sum(z[k] * B[k][c] for k in range(n*d)) == 0 for z in Z for c in range(d)))
ZL = mul(Z, Lb)
check("span{v kron e1, v kron e2} is left-invariant under the system matrix", rank(Z + ZL) == 2)
print("ALL CHECKS REPRODUCED" if ok else "SOME CHECK FAILED")
sys.exit(0 if ok else 1)
