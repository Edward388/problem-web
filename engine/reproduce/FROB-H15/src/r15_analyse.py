#!/usr/bin/env python3
"""Analyse the S15 search (the engine's notes, sec. 14.0 predictions P15-1..P15-6). Usage: r15_analyse.py DIR_WITH_unit.out_FILES [CURVES.json]
Reads every 'RES {json}' line; prints per class and field: curves, mean split / inert supersingular counts, P15 verdict lines, MLE exponents."""
import sys, os, json, math, glob
from collections import defaultdict
D = sys.argv[1]
res = {}
for f in sorted(glob.glob(os.path.join(D, '*.out'))):
    for line in open(f):
        if line.startswith('RES '):
            o = json.loads(line[4:]); res[o['id']] = o
print('curves with results:', len(res))
bad = [o['id'] for o in res.values() if o['mismatch']]
print('MISMATCH curves (must be empty):', bad)
# B23 three-way counting (2026-12-23): curves without a RES line (needs CURVES.json) and MISMATCH curves are undecided, never counted as
# zero hits; they are removed from every mean and listed per class. An empty class gives "undecided", not a mean of 0.
expected = {}
if len(sys.argv) > 2:
    for c in json.load(open(sys.argv[2])): expected[c['id']] = c['cls']
else:
    # holds side (2026-12-23): without the planned curve list a curve with no RES line is invisible, and P15-1 ("0 split hits in GT") would read a
    # missing GT curve as agreeing. Use the default list next to this file; if there is none, judge nothing.
    dflt = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'r15_curves.json')
    if os.path.exists(dflt):
        print('no CURVES.json given: using', dflt)
        for c in json.load(open(dflt)): expected[c['id']] = c['cls']
    else:
        print('NOT JUDGED: no CURVES.json (planned curve list) given or found; curves without RES lines cannot be counted as undecided')
        for p in ('P15-1', 'P15-2', 'P15-3', 'P15-4', 'P15-5', 'P15-6'): print('UNDECIDED %s = -1' % p)
        sys.exit(2)
for o in res.values(): expected.setdefault(o['id'], o['cls'])
undec = defaultdict(list)
for i, c in expected.items():
    if i not in res: undec[c].append((i, 'no RES'))
for i in bad: undec[res[i]['cls']].append((i, 'mismatch'))
res = {i: o for i, o in res.items() if not o['mismatch']}
print('undecided curves per class (no RES / mismatch):', {c: len(v) for c, v in sorted(undec.items())}, dict(undec))
def nund(*cs): return sum(len(undec.get(c, [])) for c in cs)
if not res:
    print('no usable curves: nothing judged')
    for p in ('P15-1', 'P15-2', 'P15-3', 'P15-4', 'P15-5', 'P15-6'): print('UNDECIDED %s = %d' % (p, len(expected)))
    sys.exit(0)
X = max(o['X'] for o in res.values())
def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b'\x00\x00'
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]
PR = [p for p in primes_upto(X) if p > 50]
def legendre(a, p): return pow(a % p, (p - 1) // 2, p)
by = defaultdict(list)
for o in res.values(): by[(o['cls'], o['d'])].append(o)
cls_all = defaultdict(list)
for o in res.values(): cls_all[o['cls']].append(o)
print('\nclass  d   n   split_ss/curve  inert_ss/curve   (good split p, good inert p per curve)')
for k in sorted(by):
    L = by[k]; n = len(L)
    s = sum(len(o['ss_split']) for o in L) / n; i = sum(len(o['ss_inert']) for o in L) / n
    print('%-4s %3d %3d   %8.2f        %8.3f        (%d, %d)' % (k[0], k[1], n, s, i, L[0]['n_split'], L[0]['n_inert']))
print('\npooled by class:')
for c in sorted(cls_all):
    L = cls_all[c]; n = len(L)
    ts = sum(len(o['ss_split']) for o in L); ti = sum(len(o['ss_inert']) for o in L)
    print('%-4s n=%3d split total %6d (%.2f/curve)  inert total %6d (%.3f/curve)' % (c, n, ts, ts / n, ti, ti / n))
# P15-1
gt_split = sum(len(o['ss_split']) for o in cls_all.get('GT', []))
tbad = [(o['id'], q) for c in ('GN', 'GT') for o in cls_all.get(c, []) for q in o['ss_inert'] if 2 not in q[1]]
print('\nP15-1: GT split supersingular total =', gt_split if cls_all.get('GT') else 'undecided (no GT curve)', '(prediction 0); GN/GT inert hits without t = +-2p class:', tbad)
print('UNDECIDED P15-1 = %d' % (nund('GT', 'GN') + (0 if cls_all.get('GT') else 1)))
def mean_inert(c): L = cls_all.get(c, []); return sum(len(o['ss_inert']) for o in L) / len(L) if L else None
def f(v, fmt): return fmt % v if v is not None else 'undecided'
bc, qt, gn, gt = (mean_inert(c) for c in ('BC', 'QT', 'GN', 'GT'))
ratio = None if None in (bc, qt, gn, gt) else (min(bc, qt) / max(gn, gt) if max(gn, gt) > 0 else None)
print('P15-2: inert means BC %s QT %s GN %s GT %s; min(BC,QT)/max(GN,GT) = %s (HELD if >= 10, FAILED if < 3); ranges BC,QT in [8,120], GN,GT < 1' % (f(bc, '%.2f'), f(qt, '%.2f'), f(gn, '%.3f'), f(gt, '%.3f'), f(ratio, '%.1f') if ratio is not None else 'undefined (empty class or GN = GT = 0; ratio part not judged)'))
print('UNDECIDED P15-2 = %d' % (nund('BC', 'QT', 'GN', 'GT') + sum(1 for v in (bc, qt, gn, gt) if v is None)))
# P15-3: MLE beta for GN split: P(p ss) = c p^-beta over good split p (pooled curves); profile likelihood over beta grid
import numpy as np
PRA = np.array(PR, dtype=float); PRN = np.array(PR)
SPL = {d: np.array([legendre(d, p) == 1 and d % p != 0 for p in PR]) for d in (-1, -2, -7)}
def mle(L, kind):
    """Poisson profile likelihood for P(p supersingular) = c p^-beta over good p of the given kind, pooled over curves (bad primes ignored: few)."""
    hits = []; w = np.zeros(len(PR))
    for o in L:
        m = SPL[o['d']] if kind == 'split' else (~SPL[o['d']]) & (PRN != -o['d'])
        w += m
        hits += [q[0] for q in o['ss_' + kind]]
    if not hits: return None
    lh = np.log(np.array(hits, dtype=float)); lp = np.log(PRA); prof = []
    for k in range(0, 301):
        b = k / 100; S = float((w * np.exp(-b * lp)).sum()); c = len(hits) / S
        if c * 51 ** -b >= 1: continue
        prof.append((len(hits) * math.log(c) - b * lh.sum() - c * S, b, c))
    m = max(prof); ok = [b for ll, b, c in prof if ll >= m[0] - 1.92]
    return m[1], min(ok), max(ok), m[2], len(hits), int(w.sum())
for c, kind in (('GN', 'split'), ('BC', 'split'), ('QT', 'split'), ('BC', 'inert'), ('QT', 'inert'), ('GN', 'inert'), ('GT', 'inert')):
    r = mle(cls_all.get(c, []), kind)
    if r: print('MLE %s %s: beta %.2f [%.2f, %.2f] c %.3f hits %d trials %d' % (c, kind, *r))
gnsplit = sum(len(o['ss_split']) for o in cls_all['GN']) / len(cls_all['GN']) if cls_all.get('GN') else None
print('P15-3: GN split mean per curve %s (prediction [8, 150]); GN split beta in [0.35, 0.65] (see MLE line)' % f(gnsplit, '%.2f'))
print('UNDECIDED P15-3 = %d' % (nund('GN') + (1 if gnsplit is None else 0)))
tg = sum(len(o['ss_inert']) for o in cls_all.get('GT', [])); tn = sum(len(o['ss_inert']) for o in cls_all.get('GN', []))
print('P15-4: inert totals GT %d (pred [12, 110]) GN %d (pred [1, 25]); ratio GT/GN %s (pred >= 2, point 6)' % (tg, tn, ('%.2f' % (tg / tn)) if tn else 'undefined (GN total 0; ratio part not judged)'))
print('UNDECIDED P15-4 = %d' % (nund('GT', 'GN') + (0 if tn else 1) + (0 if cls_all.get('GT') and cls_all.get('GN') else 1)))
# kappa estimates: total hits / sum over trials of 1/p
for c in ('GN', 'GT'):
    L = cls_all.get(c, []); S = 0.0
    for o in L:
        S += float((((~SPL[o['d']]) & (PRN != -o['d'])) / PRA).sum())
    if L and S: print('kappa_%s = %.3f (hits %d / sum 1/p %.2f)' % (c, sum(len(o['ss_inert']) for o in L) / S, sum(len(o['ss_inert']) for o in L), S))
print('\nP15-5 CM proportions (ss p / good p):')
for c in ('CM4', 'CM3'):
    for o in sorted(cls_all.get(c, []), key=lambda o: o['d']):
        nss = len(o['ss_split']) + len(o['ss_inert']); ng = o['n_split'] + o['n_inert']
        print('  %s d=%d %s (m1only %d, m2 checked %d)' % (c, o['d'], ('%.3f' % (nss / ng)) if ng else 'undecided (no good p)', o['m1only'], o['m2_checked']))
print('UNDECIDED P15-5 = %d' % (nund('CM4', 'CM3') + sum(1 for c in ('CM4', 'CM3') for o in cls_all.get(c, []) if not (o['n_split'] + o['n_inert']))))
print('\nP15-6 per-field means (split / inert):')
for c in ('BC', 'QT', 'GN', 'GT'):
    row = []
    for d in (-1, -2, -7):
        L = by.get((c, d), [])
        row.append('d=%d %.2f/%.3f' % (d, sum(len(o['ss_split']) for o in L) / len(L), sum(len(o['ss_inert']) for o in L) / len(L)) if L else 'd=%d undecided (no curve)' % d)
    print('  %s: %s' % (c, '  '.join(row)))
print('UNDECIDED P15-6 = %d' % (nund('BC', 'QT', 'GN', 'GT') + sum(1 for c in ('BC', 'QT', 'GN', 'GT') for d in (-1, -2, -7) if not by.get((c, d)))))
print('m1 false positives total', sum(o['m1_false_pos'] for o in res.values()), '; seconds per curve max', max(o.get('sec', 0) for o in res.values()))
