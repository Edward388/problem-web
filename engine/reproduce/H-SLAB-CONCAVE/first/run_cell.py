"""One (law, body, code) cell of the H-SLAB-CONCAVE first case: Phi points in increasing order with continuation; two levels.
Level k: h = L/(k * max(1, min(Phi, 2.5))), k = 10 (coarse) and 20 (fine). Writes one JSON line per Phi point to out/points.jsonl
(flushed; finished points are skipped on restart). Usage: python3 run_cell.py LAW BODY CODE"""
import sys, os, json, time, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import laws, bodies, femA, fdB
from slab1d import Slab
PHIS = [0.2, 0.4, 0.55, 0.6, 0.65, 0.8, 1.0, 1.5, 2.5, 5.0]
law, bname, code = sys.argv[1:4]
out = os.path.join(here, 'out'); os.makedirs(out, exist_ok=True); fn = os.path.join(out, 'points.jsonl')
done = set()
if os.path.exists(fn):
    for l in open(fn):
        d = json.loads(l); done.add((d['law'], d['body'], d['code'], d['Phi']))
sfn = os.path.join(out, 'slab_%s.json' % law)
f, fp = laws.get(law)
if os.path.exists(sfn): slab = json.load(open(sfn))
else:
    S = Slab(f, deadcore=(law == 'u^0.2')); slab = {repr(P): S.eta(P) for P in PHIS}; json.dump(slab, open(sfn, 'w'))
b = {x.name: x for x in bodies.all_bodies()}[bname]
Sol = femA.Solver if code == 'A' else fdB.Solver
solvers = {}
for Phi in PHIS:
    if (law, bname, code, Phi) in done: continue
    t = time.time(); phi = Phi/b.L; res = {}
    for k in (10, 20):
        h = b.L/(k*max(1.0, min(Phi, 2.5)))
        key = (k, round(h, 12))
        if key not in solvers: solvers[key] = Sol(b, h)
        if law == 'u^0.2':
            # dead core: Lipschitz regularisation with continuation delta = 1e-3 ... 1e-9; keep the last two
            seq = []
            for dl in (1e-3, 1e-5, 1e-7, 1e-9):
                fd, fpd = laws.power(0.2, dl); seq.append(solvers[key].solve(fd, fpd, phi))
                if seq[-1] is None: break
            res[k] = seq[-1]; res[('dlt', k)] = (abs(seq[-1]-seq[-2]) if len(seq) == 4 and None not in seq else None)
        else:
            res[k] = solvers[key].solve(f, fp, phi)
    es = slab[repr(Phi)]
    rec = dict(law=law, body=bname, code=code, Phi=Phi, eta_slab=es, eta_c=res[10], eta_f=res[20], sec=round(time.time()-t, 2))
    if res[10] is not None and res[20] is not None:
        rec['D'] = (res[20]-es)/es; rec['e'] = abs(res[20]-res[10])/es
        if law == 'u^0.2':
            # conservative: the delta-continuation change (1e-7 -> 1e-9) at the fine level is added to e
            if res[('dlt', 20)] is None: rec.pop('D'); rec.pop('e')
            else: rec['e_delta'] = res[('dlt', 20)]/es; rec['e'] += rec['e_delta']
    with open(fn, 'a') as fh: fh.write(json.dumps(rec)+'\n')
    print(json.dumps(rec), flush=True)
print('CELL DONE', law, bname, code, flush=True)
