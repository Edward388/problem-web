#!/usr/bin/env python3
"""usage: bridge_family.py a b : Code A2 exact values on K_a -bridge- K_b: weak-selection D'(1) at lambda = 0, 1/2, 1 and
D at r = 101/100 for lambda = 0, 1/2, 1. One JSON line (floats + signs; exact fractions for lambda = 0)."""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import bridge_lumped as A
from lumped_kab import Dual
a, b = int(sys.argv[1]), int(sys.argv[2]); t = time.time(); N = a + b
G, K = A.bridged(a, b), A.complete(N); o = dict(a=a, b=b)
for lam in (Fr(0), Fr(1, 2), Fr(1)):
    d = A.solve(*G, Dual(1, 1), lam)[0].d - A.solve(*K, Dual(1, 1), lam)[0].d
    o['w%s' % lam] = float(d)
    if lam == 0: o['w0_exact'] = str(d)
for lam in (Fr(0), Fr(1, 2), Fr(1)):
    d = A.solve(*G, Fr(101, 100), lam)[0] - A.solve(*K, Fr(101, 100), lam)[0]
    o['r1.01_%s' % lam] = float(d)
    if lam == 0: o['r1.01_0_sign'] = (d > 0) - (d < 0)
o['sec'] = round(time.time() - t, 1); print(json.dumps(o))
