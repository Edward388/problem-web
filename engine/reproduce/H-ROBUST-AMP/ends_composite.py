#!/usr/bin/env python3
"""H-TWO-ENDS: try a small two-chunk weighted graph in the spirit of Svoboda et al. 2024 Thm 3 (dB-amplifier chunk = Allen et al. Fan
F_{n,m} with hub-blade weight eps; Bd-amplifier chunk = star K_{1,k}; one connecting edge of weight eta), weak selection only:
exact D'(lam) = d/dr [rho(G) - rho(K_N)] at r = 1 for lam = 0 and 1 (Code C, dbta_weakpair). Both > 0 = amplifier at both ends
for r in (1, 1 + eps(G)). Run: work/tools/mac30.sh python3 ends_composite.py n m eps k eta attach"""
import sys, os, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
from lumped_kab import rho_kn, Dual
import dbta_weakpair as C
from dbta_lumped import edges_weighted
n, m, eps, k, eta, att = int(sys.argv[1]), int(sys.argv[2]), Fr(sys.argv[3]), int(sys.argv[4]), Fr(sys.argv[5]), sys.argv[6]
W = edges_weighted(1, n, m, False, eps); NF = len(W)
c = NF; W += [dict() for _ in range(k + 1)]
for i in range(1, k + 1): W[c][c + i] = Fr(1); W[c + i][c] = Fr(1)
u = 0 if att[0] == "h" else 1          # Fan hub or a blade vertex
v = c if att[1] == "h" else c + 1      # star centre or a leaf
W[u][v] = eta; W[v][u] = eta
N = len(W); out = {"n": n, "m": m, "eps": str(eps), "k": k, "eta": str(eta), "attach": att, "N": N}
for lam in (Fr(0), Fr(1)):
    D = C.rho_prime(W, lam) - rho_kn(N, Dual(1, 1), lam).d
    out["D'(%s)" % lam] = str(D); out["s%s" % lam] = (D > 0) - (D < 0); out["f%s" % lam] = float(D)
print(json.dumps(out))
