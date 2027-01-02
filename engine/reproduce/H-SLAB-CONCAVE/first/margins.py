import json, os
here = os.path.dirname(os.path.abspath(__file__))
P = {}
for l in open(os.path.join(here, 'out', 'points.jsonl')):
    d = json.loads(l); P[(d['law'], d['body'], d['code'], d['Phi'])] = d
for k in [('W0.006','hybrid6','A',1.5),('W0.005','sector120','B',2.5),('W0.005','hybrid3','A',1.5)]:
    print(k, P.get(k))
PHIS = [0.2, 0.4, 0.55, 0.6, 0.65, 0.8, 1.0, 1.5, 2.5, 5.0]
BODIES = ['triangle', 'sector60', 'sector90', 'sector120', 'disc', 'square', 'hybrid3', 'hybrid6', 'hybrid12']
for L in ['u^2','LH10','LHm0.9','W0.006','W0.005','u^0.2']:
    print(L)
    for x in PHIS:
        row = []
        for B in BODIES:
            d = P.get((L,B,'A',x)); row.append('%.2e' % d['D'] if d and 'D' in d else '   -    ')
        best = max([(P[(L,B,'A',x)]['D'], B) for B in BODIES if (L,B,'A',x) in P and 'D' in P[(L,B,'A',x)]])
        print('  Phi=%.2f' % x, ' '.join(row), ' closest:', best[1])
