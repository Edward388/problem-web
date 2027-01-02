"""Committed judging rule (PREDICTION.md, unchanged) applied to first/out/points.jsonl with the rerun points of the 5 UNDECIDED
cells replacing the original points at the same (law, body, code, Phi) (both codes rerun). Usage: python3 judge2.py RERUN_DIR
RERUN_DIR holds the unit .out files (one JSON line each). A missing or failed rerun leaves the original point (UNRESOLVED)."""
import json, os, sys, glob
here = os.path.dirname(os.path.abspath(__file__))
PHIS = [0.2, 0.4, 0.55, 0.6, 0.65, 0.8, 1.0, 1.5, 2.5, 5.0]
LAWS = ['u^2', 'LH10', 'LHm0.9', 'W0.006', 'W0.005', 'u^0.2']
BODIES = ['triangle', 'sector60', 'sector90', 'sector120', 'disc', 'square', 'hybrid3', 'hybrid6', 'hybrid12']
UND = [('W0.006', 'hybrid6'), ('W0.005', 'sector120'), ('W0.005', 'hybrid3'), ('u^0.2', 'hybrid6'), ('u^0.2', 'hybrid12')]
tol = 1e-4; P = {}
for l in open(os.path.join(here, '..', 'first', 'out', 'points.jsonl')):
    d = json.loads(l); P[(d['law'], d['body'], d['code'], d['Phi'])] = d
nre = 0
for fn in sorted(glob.glob(os.path.join(sys.argv[1], '*.out'))):
    for l in open(fn):
        if l.startswith('{'):
            d = json.loads(l)
            if d.get('smoke'): continue
            P[(d['law'], d['body'], d['code'], d['Phi'])] = d; nre += 1
            print('RERUN', d['law'], d['body'], d['code'], d['Phi'], 'D=%s e=%s' % (d.get('D'), d.get('e')), 'steps', d.get('steps'), 'failed', d.get('failed_steps'))
def st(d):
    if d is None or 'D' not in d: return 'U'
    if d['D']+d['e'] <= tol: return 'B'
    if d['D']-d['e'] > tol: return 'A'
    return 'U'
cnt = {'YES': 0, 'NO': 0, 'UNDECIDED': 0}; ver = {}
for L in LAWS:
    for B in BODIES:
        sa = [st(P.get((L, B, 'A', x))) for x in PHIS]; sb = [st(P.get((L, B, 'B', x))) for x in PHIS]
        v = 'YES' if all(a == 'B' and b == 'B' for a, b in zip(sa, sb)) else ('NO' if any(a == 'A' and b == 'A' for a, b in zip(sa, sb)) else 'UNDECIDED')
        cnt[v] += 1; ver[(L, B)] = v
        if (L, B) in UND: print('CELL', L, B, v, ''.join(sa), ''.join(sb))
print('RERUN points read:', nre, 'of 14')
for L, B in UND: print('PRED cell_%s_%s = %s' % (L, B, ver[(L, B)]))
print('PRED cells_YES = %d' % cnt['YES']); print('PRED cells_NO = %d' % cnt['NO']); print('PRED cells_UNDECIDED = %d' % cnt['UNDECIDED'])
print('YES total = %d' % cnt['YES']); print('NO total = %d' % cnt['NO']); print('UNDECIDED total = %d' % cnt['UNDECIDED'])
