#!/usr/bin/env python3
"""usage: bridge_codeB_check.py lam r : Code B (graph_full.py, unlumped 2^7 exact, rho_kn for K_7) on G7 = K_3 -bridge- K_4;
compares with Code A2 (bridge_lumped.py) exactly."""
import sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import graph_full as B, bridge_lumped as A
from lumped_kab import rho_kn
lam, r = Fr(sys.argv[1]), Fr(sys.argv[2]); t = time.time()
e = [(0, 1), (0, 2), (1, 2), (2, 6), (3, 4), (3, 5), (3, 6), (4, 5), (4, 6), (5, 6)]
DB = B.fixation_uniform(B.simple_graph(7, e), r, lam) - rho_kn(7, r, lam)
DA = A.solve(*A.bridged(3, 4), r, lam)[0] - A.solve(*A.complete(7), r, lam)[0]
print('lam', lam, 'r', r, 'codeB D =', float(DB), 'sign', (DB > 0) - (DB < 0), 'equal to code A:', DA == DB, round(time.time() - t, 1), 's')
