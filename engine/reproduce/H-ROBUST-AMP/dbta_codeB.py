#!/usr/bin/env python3
"""usage: dbta_codeB.py h n m clique eps R lam : Code B (graph_full.py unlumped 2^N exact + lumped_kab.rho_kn) for the dBTA
units; compares D with Code A3 (dbta_lumped.py + bridge_lumped.complete) by exact equality. R = rational or 'w'."""
import sys, os, time, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import graph_full as B, dbta_lumped as L, bridge_lumped as A
from lumped_kab import rho_kn, Dual
h, n, m, cl, eps, R, lam = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4] == '1', Fr(sys.argv[5]), sys.argv[6], Fr(sys.argv[7])
t = time.time(); N = h + n * m; weak = R == 'w'; r = Dual(1, 1) if weak else Fr(R)
W = L.edges_weighted(h, n, m, cl, eps)
DB = B.fixation_uniform(W, r, lam) - rho_kn(N, r, lam)
DA = L.solve(h, n, m, cl, eps, r, lam)[0] - A.solve(*A.complete(N), r, lam)[0]
if weak: DB, DA = DB.d, DA.d
print(json.dumps(dict(h=h, n=n, m=m, eps=str(eps), R=R, lam=str(lam), DB_f=float(DB), equal=(DA == DB), sec=round(time.time() - t, 1))))
