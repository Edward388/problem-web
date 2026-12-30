#!/usr/bin/env python3
"""LE-12 reproduce: common roots of generalised Hermite polynomials H_{m,n}
(Noumi-Yamada normalisation, as printed in arXiv:2606.30357v3, Sec. 4.2).

Two independent constructions, exact rational arithmetic (pure Python):
  (A) the Toda-type recurrences of Sec. 4.2 started from
      H_{0,0}=H_{1,0}=H_{0,1}=1, H_{1,1}=2t;
  (B) Wronskians Wr(He_m, He_{m+1}, ..., He_{m+n-1}) of physicists' Hermite
      polynomials (known to agree with H_{m,n} up to a nonzero constant).
Checks: (A) and (B) proportional; degree m*n; value at t=0; for every pair
(m,n) != (m',n') in the range, gcd over Q (Euclid) and gcd after removing
the factor t (i.e. common NONZERO roots).
Usage: python3 le_gr.py MAX   (all 0 <= m,n <= MAX)
"""
import sys
from fractions import Fraction as F

def trim(p):
    while len(p) > 1 and p[-1] == 0: p = p[:-1]
    return p
def add(p, q):
    r = [F(0)] * max(len(p), len(q))
    for i, c in enumerate(p): r[i] += c
    for i, c in enumerate(q): r[i] += c
    return trim(r)
def sc(p, c): return trim([c * x for x in p])
def mul(p, q):
    r = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q): r[i + j] += a * b
    return trim(r)
def der(p): return trim([i * p[i] for i in range(1, len(p))] or [F(0)])
def divexact(p, q):
    p = list(p); out = [F(0)] * (len(p) - len(q) + 1)
    for k in range(len(out) - 1, -1, -1):
        c = p[k + len(q) - 1] / q[-1]; out[k] = c
        for j, b in enumerate(q): p[k + j] -= c * b
    assert all(x == 0 for x in p), "non-exact division"
    return trim(out)
def pmod(p, q):
    p = list(p)
    while len(p) >= len(q) and any(p):
        c = p[-1] / q[-1]; s = len(p) - len(q)
        for j, b in enumerate(q): p[s + j] -= c * b
        p = trim(p[:-1]) if len(p) > 1 else [F(0)]
    return trim(p)
def gcd(p, q):
    while any(q): p, q = q, pmod(p, q)
    return [x / p[-1] for x in p]
def deg(p): return -1 if p == [0] else len(p) - 1
def strip_t(p):
    k = 0
    while k < len(p) - 1 and p[k] == 0: k += 1
    return trim(p[k:]), k

def build_A(M):
    # (A) recurrences of Sec. 4.2 (the printed "H_{m,n}(x)", "H_{m,n}(tt)" read as H_{m,n}(t))
    H = {(0, 0): [F(1)], (1, 0): [F(1)], (0, 1): [F(1)], (1, 1): [F(0), F(2)]}
    # first column / row from the m- and n-recurrence started at the seeds
    N = 2 * M + 2
    for m in range(1, N):            # n = 1 column via m-recurrence
        h = H[(m, 1)]
        rhs = add(add(mul(h, der(der(h))), sc(mul(der(h), der(h)), F(-1))), sc(mul(h, h), F(2 * m)))
        H[(m + 1, 1)] = divexact(sc(rhs, F(1, 2 * m)), H[(m - 1, 1)])
    for m in range(0, N + 1): H.setdefault((m, 0), [F(1)])
    # n-recurrence: 2n H_{m,n+1} H_{m,n-1} = -H H'' + H'^2 + 2n H^2
    for n in range(1, M + 1):
        for m in range(0, N - n + 1):
            if (m, n) not in H: continue
            h = H[(m, n)]
            rhs = add(add(sc(mul(h, der(der(h))), F(-1)), mul(der(h), der(h))), sc(mul(h, h), F(2 * n)))
            H[(m, n + 1)] = divexact(sc(rhs, F(1, 2 * n)), H[(m, n - 1)])
    return {k: v for k, v in H.items() if k[0] <= M and k[1] <= M}

def det(Mx):
    n = len(Mx)
    if n == 1: return Mx[0][0]
    r = [F(0)]
    for j in range(n):
        minor = [row[:j] + row[j + 1:] for row in Mx[1:]]
        r = add(r, sc(mul(Mx[0][j], det(minor)), F((-1) ** j)))
    return r
def build_B(M):
    He = [[F(1)], [F(0), F(2)]]
    for k in range(1, 2 * M + 2): He.append(add(sc([F(0)] + He[k], F(2)), sc(He[k - 1], F(-2 * k))))
    G = {}
    for m in range(0, M + 1):
        for n in range(0, M + 1):
            if n == 0: G[(m, n)] = [F(1)]; continue
            rows = [[He[m + i] for i in range(n)]]
            for _ in range(1, n): rows.append([der(p) for p in rows[-1]])
            G[(m, n)] = det(rows)
    return G

def proportional(p, q):
    if len(p) != len(q): return False
    c = p[-1] / q[-1]
    return all(a == c * b for a, b in zip(p, q))

if __name__ == "__main__":
    M = int(sys.argv[1])
    A = build_A(M); B = build_B(M)
    keys = sorted(A)
    assert keys == sorted(B)
    okprop = all(proportional(A[k], B[k]) for k in keys)
    okdeg = all(deg(A[k]) == k[0] * k[1] for k in keys)
    print("range 0<=m,n<=%d, polynomials %d" % (M, len(keys)))
    print("A ~ B (proportional) for all:", okprop)
    print("deg H_{m,n} = mn for all:", okdeg)
    zA = sorted(k for k in keys if A[k][0] == 0)
    zB = sorted(k for k in keys if B[k][0] == 0)
    print("H(0)=0 (A):", zA)
    print("H(0)=0 (B):", zB)
    print("H(0)=0 iff mn odd (A,B):", zA == zB == sorted(k for k in keys if (k[0] * k[1]) % 2 == 1))
    print("order of t-factor at 0 (A):", {k: strip_t(A[k])[1] for k in zA})
    simple = all(deg(gcd(A[k], der(A[k]))) == 0 for k in keys if deg(A[k]) > 0)
    print("all roots simple (gcd(H,H')=1):", simple)
    shared, shared_nz = [], []
    for i in range(len(keys)):
        for j in range(i):
            a, b = keys[i], keys[j]
            if deg(A[a]) < 1 or deg(A[b]) < 1: continue
            g = gcd(A[a], A[b])
            if deg(g) > 0: shared.append((b, a, deg(g)))
            g2 = gcd(strip_t(A[a])[0], strip_t(A[b])[0])
            if deg(g2) > 0: shared_nz.append((b, a, deg(g2)))
    # second implementation of the pair test: from (B), only via value at 0 and nonzero gcd
    shared_B0 = sorted((b, a) for i, a in enumerate(keys) for b in keys[:i] if B[a][0] == 0 and B[b][0] == 0 and deg(B[a]) > 0 and deg(B[b]) > 0)
    nzB = []
    for i in range(len(keys)):
        for j in range(i):
            a, b = keys[i], keys[j]
            if deg(B[a]) < 1 or deg(B[b]) < 1: continue
            if deg(gcd(strip_t(B[a])[0], strip_t(B[b])[0])) > 0: nzB.append((b, a))
    print("pairs (both nonconstant) with a common root (A, gcd):", len(shared))
    print("  all such gcds equal t:", all(d == 1 for (_, _, d) in shared))
    print("  list:", [(x, y) for (x, y, _) in shared])
    print("pairs sharing t=0 (B, value at 0):", len(shared_B0), "same set as A:", sorted((x, y) for (x, y, _) in shared) == shared_B0)
    print("pairs with a common NONZERO root (A):", shared_nz)
    print("pairs with a common NONZERO root (B):", nzB)
    print("ALL DONE")
