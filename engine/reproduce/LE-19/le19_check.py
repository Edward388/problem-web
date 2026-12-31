#!/usr/bin/env python3
"""LE-19: exact check of Theorem 3 (eq. (17)) of
Y. Zhang, J.-Y. Peng, B.-Z. Li, arXiv:2605.26180v1 (graph fractional Fourier transform sampling).

Theorem 3 says a bandlimited x with samples on S (|S| >= |F|, perfect recovery possible) is exactly
reconstructed by x_R = T_{VS} (T_S)^+ x_S, where T = F^{-a} h(Delta^a) F^a and h only has to make T Hermitian.
Instance: a = 1 (the GFRFT is then the ordinary graph Fourier transform), path on 3 vertices,
h(lambda) = 1 - lambda/4 (so T = I - L/4), F = the eigenvalues 0 and 1, S = {1, 2}.
Standard library only (fractions). Run: python3 le19_check.py   (exit code 0 when every check reproduces)
"""
import sys
from fractions import Fraction as Fr

L = [[1, -1, 0], [-1, 2, -1], [0, -1, 1]]
V = [(1, 1, 1), (1, 0, -1), (1, -2, 1)]          # Laplacian eigenvectors (unnormalised)
LAM = [0, 1, 3]

def matvec(M, x): return [sum(Fr(M[i][j]) * x[j] for j in range(len(x))) for i in range(len(M))]
def dot(a, b): return sum(Fr(p) * q for p, q in zip(a, b))

def T_of(h):
    # T = sum_k h(lambda_k) v_k v_k^T / |v_k|^2, exact
    return [[sum(Fr(h(LAM[k])) * V[k][i] * V[k][j] / dot(V[k], V[k]) for k in range(3)) for j in range(3)] for i in range(3)]

def recon(T, x, S=(0, 1)):
    TS = [[T[i][j] for j in S] for i in S]
    det = TS[0][0] * TS[1][1] - TS[0][1] * TS[1][0]
    assert det != 0
    inv = [[TS[1][1] / det, -TS[0][1] / det], [-TS[1][0] / det, TS[0][0] / det]]
    xs = [Fr(x[i]) for i in S]
    c = matvec(inv, xs)
    return [sum(T[i][S[j]] * c[j] for j in range(2)) for i in range(3)]

ok = True
def check(name, cond):
    global ok
    print(("OK   " if cond else "FAIL ") + name); ok &= bool(cond)

for k in range(3):
    check(f"L v{k} = {LAM[k]} v{k}", matvec(L, V[k]) == [LAM[k] * t for t in V[k]])
h = lambda lam: 1 - Fr(lam, 4)
T = T_of(h)
check("T = I - L/4 (spectral form equals the polynomial)", T == [[Fr(int(i == j)) - Fr(L[i][j], 4) for j in range(3)] for i in range(3)])
check("T is symmetric (Hermitian)", all(T[i][j] == T[j][i] for i in range(3) for j in range(3)))
check("S = {1,2} allows perfect recovery: det of [v0 v1] on rows S is nonzero", V[0][0] * V[1][1] - V[0][1] * V[1][0] != 0)
x = (1, 0, -1)
check("x = (1,0,-1) is bandlimited (orthogonal to v2)", dot(x, V[2]) == 0)
xr = recon(T, x)
print("eq. (17) gives x_R =", [str(t) for t in xr])
check("x_R = (1, 0, -1/5), not x", xr == [1, 0, Fr(-1, 5)])
check("(1,1,1) -> (1, 1, 2/5)", recon(T, (1, 1, 1)) == [1, 1, Fr(2, 5)])
check("(2,1,0) -> (2, 1, 1/5)", recon(T, (2, 1, 0)) == [2, 1, Fr(1, 5)])
# control: ideal low-pass filter (h = 1 on F, 0 off F) makes eq. (17) exact
Ti = T_of(lambda lam: 1 if lam in (0, 1) else 0)
check("control: ideal filter recovers (1,0,-1), (1,1,1), (2,1,0) exactly",
      all(recon(Ti, y) == [Fr(t) for t in y] for y in [(1, 0, -1), (1, 1, 1), (2, 1, 0)]))
print("ALL CHECKS REPRODUCED" if ok else "SOME CHECK FAILED")
sys.exit(0 if ok else 1)
