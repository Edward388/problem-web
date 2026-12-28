#!/usr/bin/env python3
"""Diagnosis: partial products alpha_N of MS eq. (2.2) (spectral radii) and of MS eq. (8.x) 'traces' version,
for the first few N, to see whether a printed value matches a truncated product. Standard library only."""
import sys
from decimal import Decimal, getcontext
getcontext().prec = 120

def mat(w):
    a, b, c, d = 1, 0, 0, 1
    for x in w:
        if x == 0: a, b, c, d = a + c, b + d, c, d
        else:      a, b, c, d = a, b, a + c, b + d
    return (a, b, c, d)

def mul(X, Y):
    a, b, c, d = X; e, f, g, h = Y
    return (a*e + b*g, a*f + b*h, c*e + d*g, c*f + d*h)

def cf(g, n):
    out = []
    for _ in range(n):
        g = 1 / g; a = int(g); out.append(a); g -= a
    return out

def run(name, g, printed, n=9):
    a = cf(g, n + 2)
    B = {-1: mat([1]), 0: mat([0])}; B[1] = mat([0] * (a[0] - 1) + [1])
    q = {-1: 1, 0: 1, 1: a[0]}
    for k in range(1, n + 1):
        M = B[k - 1]
        for _ in range(a[k]):
            M = mul(B[k], M)   # product of B_n^a and B_{n-1}; trace does not depend on the cyclic order
        B[k + 1] = M; q[k + 1] = a[k] * q[k] + q[k - 1]
    s = B
    tr = {k: Decimal(B[k][0] + B[k][3]) for k in B}
    rho = {k: (tr[k] + (tr[k] ** 2 - 4).sqrt()) / 2 for k in s}
    print(name, "cf", a[:n], "printed", printed)
    for N in range(0, n):
        sg = (-1) ** N
        aN = (sg * (q[N + 1] * rho[N].ln() - q[N] * rho[N + 1].ln())).exp()
        tN = (sg * (q[N + 1] * tr[N].ln() - q[N] * tr[N + 1].ln())).exp()
        print("  N=%d q_N=%d q_N+1=%d  rho-version %s  trace-version %s" % (N, q[N], q[N + 1], str(aN)[:16], str(tN)[:16]))

e = Decimal(1).exp()
run("8.11", Decimal(5).sqrt() - 2, "0.4596704785", 7)
run("8.12", Decimal(2) ** (Decimal(1) / 3) - 1, "0.5587336687", 7)
run("8.13", (e - 2) / (e - 1), "0.7904851693", 7)
