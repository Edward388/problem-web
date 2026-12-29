#!/usr/bin/env python3
"""usage: dbta_g12.py eps lam : Fig 2 graph of Allen et al. 2020 (3-regular, N = 12, edge (5,7) weight 1 - eps; edge list read from
the PLoS figure and checked: tau_5 = 18.29 max, N_eff(1) = 12.03). Prints exact D'(lam) = rho'_G - rho'_K12 by Code C."""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import dbta_weakpair as C
from lumped_kab import Dual, rho_kn
E = [(0,1),(1,5),(1,3),(0,2),(0,4),(2,4),(2,3),(3,4),(5,6),(5,7),(6,7),(6,11),(7,8),(8,9),(8,10),(9,10),(9,11),(10,11)]
eps, lam = Fr(sys.argv[1]), Fr(sys.argv[2]); t = time.time()
W = [dict() for _ in range(12)]
for u, v in E:
    x = 1 - eps if (u, v) == (5, 7) else Fr(1)
    if x: W[u][v] = x; W[v][u] = x
d = C.rho_prime(W, lam) - rho_kn(12, Dual(1, 1), lam).d
print(json.dumps(dict(unit='G2', eps=str(eps), lam=str(lam), Dw=str(d), Dw_f=float(d), sec=round(time.time() - t, 1))))
