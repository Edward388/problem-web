#!/usr/bin/env python3
"""Round 16 task 1 (the engine's notes, sec. 16.0, P16-1a..e): explicit pair E, E' over Q(i) with full 2-torsion; K' = K(sqrt(1+2i)).
Usage: r16_l16_pair.py CURVES.json X1"""
import sys, json
import numpy as np
cur = json.load(open(sys.argv[1])); X1 = int(sys.argv[2])
def nrm(z): return z[0]*z[0] + z[1]*z[1]
def sub(a, b): return (a[0]-b[0], a[1]-b[1])
def diffs(c):
    e = [tuple(x) for x in c['e']]; return [sub(e[0], e[1]), sub(e[0], e[2]), sub(e[1], e[2])]
gts = [c for c in cur if c['cls'] == 'GT' and c['d'] == -1]
ok = [c for c in gts if all(nrm(z) % 5 for z in diffs(c))]
def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b'\x00\x00'
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]
def sqrtm1(p):
    for g in range(2, p):
        r = pow(g, (p - 1) // 4, p)
        if r * r % p == p - 1: return r
def red(z, r, p): return (z[0] + z[1] * r) % p
def leg(a, p):
    a %= p
    if a == 0: return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1
def ap(e, r, p, sq):
    x = np.arange(p, dtype=np.int64); v = np.ones(p, dtype=np.int64)
    for z in e: v = v * ((x - red(z, r, p)) % p) % p
    chi = np.where(v == 0, 0, np.where(sq[v], 1, -1))
    return -int(chi.sum())
PR = [p for p in primes_upto(X1) if p > 50 and p % 4 == 1]
# pick the pair: first two in id order, non-isogenous certified
rows = {}
def compute(c):
    out = []
    E = [tuple(z) for z in c['e']]
    bad = 1
    for z in diffs(c): bad *= nrm(z)
    for p in PR:
        if bad % p == 0: continue
        r0 = sqrtm1(p)
        sq = np.zeros(p, dtype=bool); sq[(np.arange(1, p, dtype=np.int64) ** 2) % p] = True
        for r in (r0, p - r0):
            out.append((p, r, ap(E, r, p, sq)))
    return out
E1 = ok[0]; data1 = compute(E1)
pair = None
for c in ok[1:]:
    d2 = compute(c)
    m1 = {(p, r): a for p, r, a in data1}
    cert = [(p, r) for p, r, a in d2 if (p, r) in m1 and abs(m1[(p, r)]) != abs(a)]
    if cert: pair = (c, d2, cert[0]); break
E2, data2, cert = pair
print('pair ids', E1['id'], E2['id'], 'e', E1['e'], E2['e'], 'non-isogeny certificate (p, r)', cert)
print('diff norms E', [nrm(z) for z in diffs(E1)], "E'", [nrm(z) for z in diffs(E2)])
m2 = {(p, r): a for p, r, a in data2}
J = [(p, r, a, m2[(p, r)]) for p, r, a in data1 if (p, r) in m2]
print('X1', X1, 'degree-1 P computed:', len(J))
# 1a
bad1a = [(p, r, a, b) for p, r, a, b in J if a % 4 != 2 or b % 4 != 2]
print('P16-1a violations (a_P or a\'_P != 2 mod 4):', len(bad1a), bad1a[:3])
# 1b supersingular over K' at P' above degree-1 P: split in K' -> a_P = 0 both; inert -> a_{P'} = a^2-2p in {0, +-p, +-2p} for both
def ssK2(a, p, inert):
    if not inert: return a == 0
    t = a * a - 2 * p; return t in (0, p, -p, 2 * p, -2 * p)
ss = [(p, r) for p, r, a, b in J if ssK2(a, p, leg(1 + 2 * r, p) == -1) and ssK2(b, p, leg(1 + 2 * r, p) == -1)]
ss1 = [(p, r) for p, r, a, b in J if ssK2(a, p, leg(1 + 2 * r, p) == -1) or ssK2(b, p, leg(1 + 2 * r, p) == -1)]
print('P16-1b supersingular P\' of A over K\' above degree-1 P:', len(ss), '; of E or E\' alone:', len(ss1))
# 1c witness
def W(a, b, p, M): return (a * a - 4 * p) % M == 0 and (b * b - 4 * p) % M == 0
inert = [(p, r, a, b) for p, r, a, b in J if leg(1 + 2 * r, p) == -1]
split = [(p, r, a, b) for p, r, a, b in J if leg(1 + 2 * r, p) == 1]
print('tau\' (inert in K\') P:', len(inert), ' split in K\':', len(split))
for M in (8, 16, 32, 64, 3, 9, 27, 5, 25, 480, 1440):
    wi = sum(W(a, b, p, M) for p, r, a, b in inert); ws = sum(W(a, b, p, M) for p, r, a, b in split)
    si, ss_ = wi / len(inert), ws / len(split)
    print('  M=%4d  witness share inert %.4f (%d)  split %.4f (%d)  ratio %s' % (M, si, wi, ss_, ws, '%.2f' % (si / ss_) if ws else '-'))
print('  K-shape a_P = 0 mod 4 among all degree-1 P:', sum(1 for p, r, a, b in J if a % 4 == 0 or b % 4 == 0))
# 1d: (1+2i) * products of subsets of six differences times units {1, i} (squares absorb -1 = i^2): nonsquare test
D6 = diffs(E1) + diffs(E2)
import itertools
def zmul(x, y): return (x[0]*y[0] - x[1]*y[1], x[0]*y[1] + x[1]*y[0])
Pl = [(p, r) for p, r, a, b in J][:400]
nonsq_all = True; worst = None
for mask in range(64):
    for u in ((1, 0), (0, 1)):
        z = zmul((1, 2), u)
        for k in range(6):
            if mask >> k & 1: z = zmul(z, D6[k])
        if not any(leg(red(z, r, p), p) == -1 for p, r in Pl): nonsq_all = False; worst = (mask, u)
print('P16-1d: every (1+2i)*unit*subset product is a non-square at some P:', nonsq_all, worst)
# also test whether sqrt(1+2i) correlates with traces mod 16 jointly (class table)
from collections import defaultdict
tab = defaultdict(lambda: [0, 0])
for p, r, a, b in J:
    tab[(p % 16, a % 16, b % 16)][0 if leg(1 + 2 * r, p) == -1 else 1] += 1
det = sum(1 for v in tab.values() if min(v) == 0 and sum(v) >= 8)
print('  classes (p, a, a\') mod 16 with >= 8 P that are pure inert or pure split:', det, 'of', sum(1 for v in tab.values() if sum(v) >= 8))
# 1e Serre criterion mod 5 for each curve and projective comparison
for name, idx in (('E', 2), ("E'", 3)):
    us = set(); sqs = set()
    for t in J:
        p, a = t[0], t[idx]
        if p % 5 == 0: continue
        u = a * a * pow(p, -1, 5) % 5; us.add(u)
        dsc = (a * a - 4 * p) % 5
        if dsc: sqs.add(leg(dsc, 5))
    print('P16-1e %s: u values mod 5 seen %s (need 3); disc square classes seen %s (need both)' % (name, sorted(us), sorted(sqs)))
diffu = sum(1 for p, r, a, b in J if p % 5 and (a * a - b * b) % 5)
print("  P with u(E) != u(E') mod 5:", diffu)
