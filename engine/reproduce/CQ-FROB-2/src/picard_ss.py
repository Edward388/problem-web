#!/usr/bin/env python3
"""Supersingular / p-rank-0 Picard curves y^3 = x^4 + a x^2 + b x + c over F_p (FROB round 13).
Hasse-Witt matrix by the Stohr-Voloch formula for the plane quartic F = y^3 z - (x^4 + a x^2 z^2 + b x z^3 + c z^4):
A[u][v] = coefficient of x^(p u1 - v1) y^(p u2 - v2) z^(p u3 - v3) in F^(p-1), u, v in {(2,1,1),(1,2,1),(1,1,2)}.
p-rank = rank of A^3 over F_p (A has entries in F_p).  Usage:
  picard_ss.py validate P1,P2,...      # trace check against brute-force point counts
  picard_ss.py run P N SEED            # N random smooth curves at p, prints RES line
"""
import sys, time, random
import numpy as np
from math import comb

U = [(2,1,1),(1,2,1),(1,1,2)]

def disc_ok(a,b,c,p):
    # smooth iff f = x^4 + a x^2 + b x + c squarefree over F_p (p != 3, p != 2)
    f = [c % p, b % p, a % p, 0, 1]
    df = [(i*f[i]) % p for i in range(1,5)]
    def trim(g):
        g = list(g)
        while g and g[-1] % p == 0: g.pop()
        return g
    def pmod(g, h):
        g = trim(g); h = trim(h)
        inv = pow(h[-1], p-2, p)
        while len(g) >= len(h):
            q = g[-1]*inv % p; s = len(g)-len(h)
            for i in range(len(h)): g[s+i] = (g[s+i] - q*h[i]) % p
            g = trim(g)
        return g
    g, h = trim(f), trim(df)
    while h:
        g, h = h, pmod(g, h)
    return len(g) == 1

def fpow_coeffs(a,b,c,p,ms):
    """coefficients of f^m mod p (list index = power of x) for each m in ms (sorted)."""
    out = {}
    cur = np.array([1], dtype=np.int64)
    f = np.array([c % p, b % p, a % p, 0, 1], dtype=np.int64)
    m = 0
    for target in sorted(ms):
        while m < target:
            cur = np.convolve(cur, f) % p
            m += 1
        out[target] = cur.copy()
    return out

def hw(a,b,c,p):
    need = {}
    for u in U:
        for v in U:
            e = [p*u[i]-v[i] for i in range(3)]
            if e[1] % 3: continue
            k = e[1]//3
            m = p-1-k
            need[(u,v)] = (e, k, m)
    pw = fpow_coeffs(a,b,c,p,set(t[2] for t in need.values()))
    A = np.zeros((3,3), dtype=np.int64)
    for i,u in enumerate(U):
        for j,v in enumerate(U):
            if (u,v) not in need: continue
            e, k, m = need[(u,v)]
            # term C(p-1,k) (y^3 z)^k (-F4)^m ; need x^e0 z^(e2' ) with z-exponent e[2]-k, total 4m
            if e[0] + e[2] - k != 4*m: continue
            arr = pw[m]
            coef = int(arr[e[0]]) if e[0] < len(arr) else 0
            A[i,j] = (comb(p-1,k) * (-1)**m * coef) % p
    return A

def rank_mod(M, p):
    M = [list(map(int,r)) for r in M]; r = 0; n = len(M); cols = len(M[0])
    for c in range(cols):
        piv = next((i for i in range(r,n) if M[i][c] % p), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], p-2, p)
        M[r] = [x*inv % p for x in M[r]]
        for i in range(n):
            if i != r and M[i][c] % p:
                t = M[i][c]; M[i] = [(x - t*y) % p for x,y in zip(M[i], M[r])]
        r += 1
    return r

def prank(a,b,c,p):
    A = hw(a,b,c,p)
    A3 = (A @ A % p) @ A % p
    return rank_mod(A3, p), A

def count_points(a,b,c,p):
    cubes = [0]*p
    for y in range(p): cubes[y**3 % p] += 1
    return 1 + sum(cubes[(x**4 + a*x*x + b*x + c) % p] for x in range(p))

def validate(primes):
    t0 = time.time(); rng = random.Random(1); mm = {+1:0, -1:0}; n = 0
    for p in primes:
        for _ in range(25):
            a,b,c = rng.randrange(p), rng.randrange(p), rng.randrange(p)
            if not disc_ok(a,b,c,p): continue
            A = hw(a,b,c,p); tr = int(np.trace(A)) % p; N = count_points(a,b,c,p)
            n += 1
            if (N - (1 - tr)) % p: mm[+1] += 1
            if (N - (1 + tr)) % p: mm[-1] += 1
    print("VALIDATE pairs=%d mismatches(N=1-tr)=%d mismatches(N=1+tr)=%d elapsed=%.2fs" % (n, mm[+1], mm[-1], time.time()-t0))

def run(p, N, seed):
    t0 = time.time(); rng = random.Random(seed); hits = 0; done = 0; hist = {}
    while done < N:
        a,b,c = rng.randrange(p), rng.randrange(p), rng.randrange(p)
        if not disc_ok(a,b,c,p): continue
        r,_ = prank(a,b,c,p); done += 1; hist[r] = hist.get(r,0)+1
    d0 = hist.get(0,0)/done
    print("RES p=%d mod3=%d N=%d hist=%s d0=%.5f p*d0=%.3f elapsed=%.2fs" % (p, p%3, done, dict(sorted(hist.items())), d0, p*d0, time.time()-t0))

if __name__ == "__main__":
    if sys.argv[1] == "validate":
        validate([int(x) for x in sys.argv[2].split(",")])
    else:
        run(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
