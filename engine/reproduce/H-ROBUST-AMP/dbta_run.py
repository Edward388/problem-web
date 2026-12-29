#!/usr/bin/env python3
"""dBTA driver (decision rule of PREDICTION_DBTA.md Sec. 2, steps a, b; step c is dbta_sturm.py).
usage: dbta_run.py h n m clique(0/1) eps R      R = rational r or 'w' (weak selection d/dr at r = 1). Prints one JSON line."""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import dbta_lumped as L, bridge_lumped as A
from lumped_kab import Dual
h, n, m, cl, eps, R = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4] == '1', Fr(sys.argv[5]), sys.argv[6]
t0 = time.time(); N = h + n * m; weak = R == 'w'; r = Dual(1, 1) if weak else Fr(R)
def D(lam):
    g, _, ns = L.solve(h, n, m, cl, eps, r, lam); k, _, _ = A.solve(*A.complete(N), r, lam)
    return (g.d - k.d) if weak else (g - k), ns
grid = [Fr(1), Fr(1, 2), Fr(3, 4), Fr(1, 4)] + [Fr(k, 16) for k in range(1, 16) if Fr(k, 16) not in (Fr(1, 2), Fr(3, 4), Fr(1, 4))]
d0, ns = D(Fr(0))
out = dict(h=h, n=n, m=m, clique=cl, eps=str(eps), N=N, R=R, n_states=ns, D0=str(d0), D0_f=float(d0))
if d0 <= 0:
    out['verdict'] = 'NOT_GATED'
else:
    vals = []
    for lam in grid:
        v, _ = D(lam); vals.append((str(lam), float(v)))
        if v <= 0:
            out.update(verdict='DOES_NOT_REFUTE', lam0=str(lam), D_lam0=str(v), D_lam0_f=float(v)); break
        if time.time() - t0 > 25:
            out.update(verdict='UNDECIDED_TIME'); break
    else:
        out['verdict'] = 'POSITIVE_ON_GRID_NEEDS_STURM'
    out['grid_vals'] = vals
out['sec'] = round(time.time() - t0, 1)
print(json.dumps(out))
