import json, math, glob, sys
od = sys.argv[1]
d = {}
for f in sorted(glob.glob(od + '/slab_A_*.json')):
    d.update(json.load(open(f)))
json.dump(d, open(od + '/slab_A.json', 'w'), indent=1)
for law, v in d.items():
    print(law, [(k, round(x['eta_max'], 6), x['n_states']) for k, x in v.items() if k in ('0.1', '1.0', '3.0', '10.0')])
if 'LIN' in d: print('lin check', max(abs(d['LIN'][k]['eta_max'] - math.tanh(float(k)) / float(k)) for k in d['LIN']))
if 'Z' in d: print('Z check', max(abs(d['Z'][k]['eta_max'] - min(1, math.sqrt(2) / float(k))) for k in d['Z']))
print('multi', [(law, k, x['all']) for law, v in d.items() for k, x in v.items() if x['n_states'] != 1])
