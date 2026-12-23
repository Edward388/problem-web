#!/usr/bin/env python3
"""Analyse S16 (the engine's notes, sec. 16.0, P16-G1..G4). Usage: r16_analyse_g2.py DIR [CURVES.json]"""
import sys, os, json, glob, math
import numpy as np
D = sys.argv[1]; res = {}
for f in sorted(glob.glob(os.path.join(D, '*.out'))):
    for line in open(f):
        if line.startswith('RES '): o = json.loads(line[4:]); res[o['id']] = o
cur = {c['id']: c for c in json.load(open(sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(__file__), 'r16_curves_public.json')))}
print('curves with results', len(res), 'of', len(cur))
print('G1: hw mismatches', sum(len(o['hw_mismatch']) for o in res.values()), 'over', sum(o['hw_checked'] for o in res.values()), 'pairs;',
      'elliptic mismatches', sum(len(o['ell_mismatch']) for o in res.values()), 'over', sum(o['ell_checked'] for o in res.values()))
ex = [(i, p) for i, o in res.items() if cur[i].get('kind') == 'x5+c' for p in range(7, o['X'] + 1) if False]
for i, o in res.items():
    if cur[i].get('kind') == 'x5+c':
        s = set(o['pr0']); bad = [p for p in s if p % 5 == 1]
        print('G1 x^5+%d: pr0 %d, at p = 1 mod 5: %d' % (cur[i]['F'][0], len(s), len(bad)))
X = max(o['X'] for o in res.values())
def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]
PR = primes_upto(X)
def mle(L, lo, hi):
    hits = []; w = 0.0; lp = np.log(PR[(PR > lo) & (PR <= hi)].astype(float)); n = 0
    for o in L:
        hits += [p for p in o['pr0'] if lo < p <= hi]; n += 1
    if not hits: return None
    sk = sum(1 for o in L for p in o['skip'] if lo < p <= hi)
    lh = np.log(np.array(hits, dtype=float)); prof = []
    for k in range(-50, 301):
        b = k / 100; S = n * float(np.exp(-b * lp).sum()); c = len(hits) / S
        if c * (lo + 1) ** -b >= 1: continue
        prof.append((len(hits) * math.log(c) - b * lh.sum() - c * S, b))
    m = max(prof); ok = [b for ll, b in prof if ll >= m[0] - 1.92]
    return m[1], min(ok), max(ok), len(hits)
cls = {}
for o in res.values(): cls.setdefault(o['cls'], []).append(o)
cls['D2'] = cls.get('D2a', []) + cls.get('D2b', [])
for c in ('D0', 'D1', 'D2a', 'D2b', 'D2', 'D3'):
    L = cls.get(c, [])
    if not L: continue
    out = []
    for lo, hi in ((100, X), (100, 20000), (20000, X), (1000, 20000)):
        r = mle(L, lo, hi); out.append('(%d,%d]: %s' % (lo, hi, 'beta %.2f [%.2f, %.2f] hits %d' % r if r else 'no hits'))
    w1 = sum(1 for o in L for p in o['pr0'] if 1000 < p <= 20000); w2 = sum(1 for o in L for p in o['pr0'] if 20000 < p <= X)
    print('%-4s n=%3d  %s | counts (1e3,2e4] %d (2e4,X] %d ratio %s | nonord/curve %.1f' % (c, len(L), ' ; '.join(out), w1, w2, '%.2f' % (w2 / w1) if w1 else '-',
          sum(o['nnonord'] for o in L) / len(L)))
