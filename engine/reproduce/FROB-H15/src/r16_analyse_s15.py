#!/usr/bin/env python3
"""Round 16, P16-2a/b/d/e on the S15 RES lines. Usage: r16_analyse_s15.py DIR"""
import sys, os, json, glob
from collections import defaultdict, Counter
D = sys.argv[1]; res = {}
for f in sorted(glob.glob(os.path.join(D, '*.out'))):
    for line in open(f):
        if line.startswith('RES '):
            o = json.loads(line[4:]); res[o['id']] = o
print('curves', len(res))
F_GL = {1: 1.0, 3: 4/3, 5: 1.0, 7: 2.0}; F_G2 = {1: 0.0, 3: 2.0, 5: 0.0, 7: 6.0}
R = {-1: 0.0, -2: 6/7, -7: 1.5}
for d in (-1, -2, -7):
    L = {c: [o for o in res.values() if o['d'] == d and o['cls'] == c] for c in ('GN', 'GT')}
    gn = sum(len(o['ss_split']) for o in L['GN']) / len(L['GN']); gt = sum(len(o['ss_split']) for o in L['GT']) / len(L['GT'])
    pred = R[d] * gn
    ratio = gt / pred if pred else float('nan')
    print('d=%d GN split mean %.2f  GT split mean %.2f  predicted %.2f  obs/pred %s  -> %s' % (d, gn, gt, pred, '%.3f' % ratio if pred else '-',
          ('HELD' if (pred == 0 and gt == 0) or (pred and 0.5 <= ratio <= 2) else 'FAILED')))
    for c in ('GN', 'GT'):
        cnt = Counter(q[0] % 8 for o in L[c] for q in o['ss_split'])
        tot = sum(cnt.values()) or 1
        print('   %s split hits by p mod 8: %s  shares %s' % (c, dict(sorted(cnt.items())), {k: round(v / tot, 3) for k, v in sorted(cnt.items())}))
    bad = [(o['id'], q[0]) for o in L['GT'] for q in o['ss_split'] if q[0] % 4 != 3]
    print('   P16-2a GT split hits with p != 3 mod 4:', len(bad), bad[:5])
    ib = [(o['id'], q) for o in L['GT'] for q in o['ss_inert'] if (2 not in q[1]) or (d == -1 and q[0] % 4 != 3)]
    print('   P16-2d GT inert hits violating t=+-2p / residue:', ib)
    ci = Counter(q[0] % 4 for o in L['GT'] for q in o['ss_inert']); print('   GT inert hits by p mod 4:', dict(ci))
