#!/usr/bin/env python3
"""FC-2 unit U0: separated-limit formula vs the exact whole graph (Code B, all 2^N states) at growing t; smallest instance.
usage: fc2_validate.py uB vF lam r  (lam, r as fractions)"""
import sys, os, json
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import fc2_core as C, graph_full as GB, fc2_fullfloat as F0
uB, vF = sys.argv[1], sys.argv[2]; lam = Fr(sys.argv[3]); r = Fr(sys.argv[4])
B = (2, 1, 2, True, Fr(1, 10)); F = (1, 2, 2, False, Fr(1, 10))
n1 = 2 + 2; n2 = 1 + 4; N = n1 + n2
lim = C.limit_rho(B, F, uB, vF, r, lam)
K = C.kn_exact(N, r, lam)
out = {"uB": uB, "vF": vF, "lam": str(lam), "r": str(r), "rho_inf": float(lim), "K": float(K)}
for t in sys.argv[5:]:
    W, _ = C.whole_graph(B, F, uB, vF, Fr(t))
    Wf = [{y: float(w) for y, w in d.items()} for d in W]
    rho = F0.fixation_uniform_float(Wf, float(r), float(lam))
    out["t=" + t] = rho; out["diff t=" + t] = rho - float(lim)
print(json.dumps(out))
