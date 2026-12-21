#!/usr/bin/env python3
"""P13-3: p-rank of y^2 = x^5 + 1 (CM by Q(zeta_5)) for 7 <= p < 400 via the Cartier-Manin matrix (coefficients of f^((p-1)/2)); compare with p != 1 mod 5.
Also: machine check of L10 (codim(ss) - kappa(ss)/2 = g(g+1)/4) for g <= 12."""
import time
from math import comb, ceil, floor
t0 = time.time()
def isprime(n): return n > 1 and all(n % d for d in range(2, int(n**0.5)+1))
bad = 0; n = 0
for p in [q for q in range(7, 400) if isprime(q)]:
    m = (p-1)//2
    def c(e):  # coefficient of x^e in (x^5+1)^m
        return comb(m, e//5) % p if e % 5 == 0 and 0 <= e//5 <= m else 0
    M = [[c(i*p - j) for j in (1,2)] for i in (1,2)]
    # p-rank = rank of M M^(p) = rank M^2 (entries in F_p)
    M2 = [[sum(M[i][k]*M[k][j] for k in range(2)) % p for j in range(2)] for i in range(2)]
    det = (M2[0][0]*M2[1][1] - M2[0][1]*M2[1][0]) % p
    r = 2 if det else (1 if any(x % p for row in M2 for x in row) else 0)
    n += 1
    if (r == 0) != (p % 5 != 1): bad += 1; print("MISMATCH", p, r)
print("P13-3 primes=%d mismatches=%d" % (n, bad))
for g in range(1, 13):
    codim = g*(g+1)//2 - (g*g)//4          # dim A_g - dim(ss locus) (Li-Oort dimension floor(g^2/4))
    kappa = sum(1 for i in range(1, g+1) if i % 2 == 1)   # L3: odd i with ceil(i/2) > i/2
    assert codim - kappa/2 == g*(g+1)/4, g
print("L10 identity codim(ss) - kappa/2 = g(g+1)/4 = dim A_g / 2 holds for g = 1..12")
print("elapsed %.2fs" % (time.time()-t0))
