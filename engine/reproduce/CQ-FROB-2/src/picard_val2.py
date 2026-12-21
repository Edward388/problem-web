#!/usr/bin/env python3
"""Second check of picard_ss.hw at inert and split p: #C(F_{p^2}) = 1 - tr(A^2) mod p (Cartier-Manin over F_{p^2}); brute force in F_{p^2}."""
import sys, time, random
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__file__))
from picard_ss import hw, disc_ok

def nonres(p):
    return next(n for n in range(2,p) if pow(n,(p-1)//2,p) == p-1)

def count_p2(a,b,c,p):
    n = nonres(p)
    def mul(u,v): return ((u[0]*v[0] + n*u[1]*v[1]) % p, (u[0]*v[1] + u[1]*v[0]) % p)
    def pw(u,e):
        r = (1,0)
        while e:
            if e & 1: r = mul(r,u)
            u = mul(u,u); e >>= 1
        return r
    e3 = (p*p-1)//3; N = 1
    for x0 in range(p):
        for x1 in range(p):
            x = (x0,x1); x2 = mul(x,x); x4 = mul(x2,x2)
            f = ((x4[0] + a*x2[0] + b*x[0] + c) % p, (x4[1] + a*x2[1] + b*x[1]) % p)
            if f == (0,0): N += 1
            elif pw(f,e3) == (1,0): N += 3
    return N

t0 = time.time(); rng = random.Random(2); n = 0; mism = 0; rows = []
for p in [5, 7, 11, 13, 17, 19, 23]:
    k = 0
    while k < 6:
        a,b,c = rng.randrange(p), rng.randrange(p), rng.randrange(p)
        if not disc_ok(a,b,c,p): continue
        A = hw(a,b,c,p); A2 = A @ A % p
        N2 = count_p2(a,b,c,p); ok = (N2 - (1 - int(np.trace(A2)))) % p == 0
        n += 1; k += 1; mism += (not ok)
print("VALIDATE2 F_{p^2} pairs=%d mismatches=%d elapsed=%.2fs" % (n, mism, time.time()-t0))
