"""Apply the committed judging rule (PREDICTION.md) to out/points.jsonl. tol = 1e-4.
point BELOW in a code: D + e <= tol; ABOVE: D - e > tol; else UNRESOLVED (also: failed solve or missing point).
cell YES: every Phi BELOW in both codes; NO: some Phi ABOVE in both codes; else UNDECIDED."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
PHIS = [0.2, 0.4, 0.55, 0.6, 0.65, 0.8, 1.0, 1.5, 2.5, 5.0]
LAWS = ['u^2', 'LH10', 'LHm0.9', 'W0.006', 'W0.005', 'u^0.2']
BODIES = ['triangle', 'sector60', 'sector90', 'sector120', 'disc', 'square', 'hybrid3', 'hybrid6', 'hybrid12']
tol = 1e-4
P = {}
for l in open(os.path.join(here, 'out', 'points.jsonl')):
    d = json.loads(l); P[(d['law'], d['body'], d['code'], d['Phi'])] = d
def st(d):
    if d is None or 'D' not in d: return 'U'
    if d['D']+d['e'] <= tol: return 'B'
    if d['D']-d['e'] > tol: return 'A'
    return 'U'
counts = {'YES': 0, 'NO': 0, 'UNDECIDED': 0}; rows = []
for L in LAWS:
    for B in BODIES:
        sa = [st(P.get((L, B, 'A', x))) for x in PHIS]; sb = [st(P.get((L, B, 'B', x))) for x in PHIS]
        if all(a == 'B' and b == 'B' for a, b in zip(sa, sb)): v = 'YES'
        elif any(a == 'A' and b == 'A' for a, b in zip(sa, sb)): v = 'NO'
        else: v = 'UNDECIDED'
        counts[v] += 1
        Ds = [(x, P[(L, B, c, x)]['D'], P[(L, B, c, x)]['e']) for x in PHIS for c in 'AB' if (L, B, c, x) in P and 'D' in P[(L, B, c, x)]]
        mx = max(Ds, key=lambda t: t[1]) if Ds else None
        dis = max((abs(P[(L, B, 'A', x)]['D']-P[(L, B, 'B', x)]['D']) for x in PHIS if 'D' in P.get((L, B, 'A', x), {}) and 'D' in P.get((L, B, 'B', x), {})), default=None)
        rows.append((L, B, v, ''.join(sa), ''.join(sb), mx, dis))
print('| law | body | verdict | A (per Phi) | B (per Phi) | largest D (Phi, D, e) | max |D_A - D_B| |')
print('|---|---|---|---|---|---|---|')
for L, B, v, sa, sb, mx, dis in rows:
    m = '(%.2f, %.2e, %.1e)' % mx if mx else '-'
    print('| %s | %s | %s | %s | %s | %s | %s |' % (L, B, v, sa, sb, m, '%.1e' % dis if dis is not None else '-'))
print(counts)
