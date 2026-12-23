#!/usr/bin/env python3
"""FROB delta_c sanity check (predictions D1-D4; see PROOFS.md, delta_c).
Usage: r17_delta_c_check.py r15_curves.json"""
import sys, json, math, time
import numpy as np
t0 = time.time()
cur = {c['id']: c for c in json.load(open(sys.argv[1]))}
E = [tuple(z) for z in cur[82]['e']]; Ep = [tuple(z) for z in cur[83]['e']]
E0 = [(0, 0), (1, 0), (-2, 0)]
def conj(e): return [(a, -b) for a, b in e]
def primes(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b'\x00\x00'
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]
def bad(e):
    b = 2
    for i in range(3):
        for j in range(i + 1, 3):
            d = (e[i][0] - e[j][0], e[i][1] - e[j][1]); b *= d[0]**2 + d[1]**2
    return b
def a_inert(e, p):
    sq = np.zeros(p, dtype=bool); sq[(np.arange(1, p, dtype=np.int64) ** 2) % p] = True
    A, Bm = np.meshgrid(np.arange(p, dtype=np.int64), np.arange(p, dtype=np.int64)); A = A.ravel(); Bm = Bm.ravel()
    re = np.ones_like(A); im = np.zeros_like(A)
    for (u, v) in e:
        xr = (A - u) % p; xi = (Bm - v) % p
        re, im = (re * xr - im * xi) % p, (re * xi + im * xr) % p
    nm = (re * re + im * im) % p
    chi = np.where(nm == 0, 0, np.where(sq[nm], 1, -1))
    return -int(chi.sum())
def a_split(e, p, r):
    sq = np.zeros(p, dtype=bool); sq[(np.arange(1, p, dtype=np.int64) ** 2) % p] = True
    x = np.arange(p, dtype=np.int64); v = np.ones(p, dtype=np.int64)
    for (u, w) in e: v = v * ((x - (u + w * r)) % p) % p
    return -int(np.where(v == 0, 0, np.where(sq[v], 1, -1)).sum())
def sqrtm1(p):
    for g in range(2, p):
        r = pow(g, (p - 1) // 4, p)
        if r * r % p == p - 1: return r
def issq(n): return n >= 0 and math.isqrt(n) ** 2 == n
bb = bad(E) * bad(Ep) * bad(E0)
# D2 split certificates
cert = {}
for p in primes(2000):
    if p <= 50 or p % 4 != 1 or bb % p == 0: continue
    r = sqrtm1(p)
    aE, aEb = a_split(E, p, r), a_split(E, p, p - r)
    aF, aFb = a_split(Ep, p, r), a_split(Ep, p, p - r)
    for k, ok in (('E_not_Qcurve', abs(aE) != abs(aEb)), ('Ep_not_Qcurve', abs(aF) != abs(aFb)),
                  ('Ep_not_Ec', abs(aF) != abs(aEb) or abs(aFb) != abs(aE)), ('Ep_not_E', abs(aF) != abs(aE))):
        if ok and k not in cert: cert[k] = p
    if len(cert) == 4: break
print('D2 certificates (first split p):', cert)
# inert data
rows = []
for p in primes(800):
    if p <= 50 or p % 4 != 3 or bb % p == 0: continue
    rows.append((p, a_inert(E, p), a_inert(Ep, p), a_inert(E0, p)))
print('inert P:', len(rows), 'elapsed', round(time.time() - t0, 1))
d1 = all(a % 4 == 2 and b % 4 == 2 and abs(a) <= 2*p and abs(b) <= 2*p for p, a, b, c in rows)
print('D1 a=2 mod 4 and Hasse, E and E\':', d1, ' (E0 a mod 4 values:', sorted(set(c % 4 for p, a, b, c in rows)), ')')
def share(i): return sum(1 for r in rows if issq(2*r[0] + r[i]) or issq(2*r[0] - r[i])) / len(rows)
print('D3 square share E %.3f  Ep %.3f  E0(control) %.3f' % (share(1), share(2), share(3)))
x = np.array([a / (2*p) for p, a, b, c in rows]); y = np.array([b / (2*p) for p, a, b, c in rows])
c1 = float(np.corrcoef(x, y)[0, 1]); c2 = float(np.corrcoef(abs(x), abs(y))[0, 1])
eq = sum(1 for p, a, b, c in rows if abs(a) == abs(b))
print('D4 corr(x,y) %.3f  corr(|x|,|y|) %.3f  #(|a|=|a\'|) %d' % (c1, c2, eq))
print('distinct a_P/2 values E %d Ep %d over %d primes; sample' % (len(set(r[1] for r in rows)), len(set(r[2] for r in rows)), len(rows)), rows[:6])
print('elapsed', round(time.time() - t0, 1))
