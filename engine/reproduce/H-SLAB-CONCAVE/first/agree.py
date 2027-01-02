import json, os
here = os.path.dirname(os.path.abspath(__file__))
P = {}
for l in open(os.path.join(here, 'out', 'points.jsonl')):
    d = json.loads(l); P[(d['law'], d['body'], d['code'], d['Phi'])] = d
from collections import defaultdict
dis = defaultdict(float); emax = defaultdict(float); ratio = []
for (L, B, c, x), d in P.items():
    if c != 'A' or 'D' not in d: continue
    e = P.get((L, B, 'B', x))
    if not e or 'D' not in e: continue
    g = abs(d['D']-e['D']); dis[x] = max(dis[x], g); emax[x] = max(emax[x], d['e'], e['e'])
    ratio.append((g/(d['e']+e['e']), L, B, x, g, d['e'], e['e']))
for x in sorted(dis): print('Phi %.2f  max|D_A-D_B| %.1e  max e %.1e' % (x, dis[x], emax[x]))
ratio.sort(reverse=True); print('largest disagreement / (e_A + e_B):'); [print('  %.2f %s %s %.2f gap %.1e eA %.1e eB %.1e' % r) for r in ratio[:6]]
