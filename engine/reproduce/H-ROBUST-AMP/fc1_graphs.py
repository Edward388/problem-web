#!/usr/bin/env python3
"""FC-1 and U0b (Code B values, Code A only for the 1-D K_N reference which Code B reproduces in XCHK):
all connected simple graphs on N <= Nmax vertices, lambda = 1/2, exact D at the given r and exact weak-selection D'(1)."""
import sys, os, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import graph_full as B
from lumped_kab import rho_kn, Dual

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out"); os.makedirs(OUT, exist_ok=True)
Nmax = int(sys.argv[1]); rs = sys.argv[2].split(","); lam = Fr(sys.argv[3]) if len(sys.argv) > 3 else Fr(1, 2)
path = os.path.join(OUT, "FC1_U0b.jsonl"); done = set()
if os.path.exists(path):
    for l in open(path): o = json.loads(l); done.add((o["N"], o["edges"], o["r"], o["lam"]))
T0 = time.time()
L = B.all_graphs(Nmax)
with open(path, "a") as f:
    for N in range(3, Nmax + 1):
        for g in L[N]:
            if not B.connected(N, g): continue
            es = str(list(g))
            W = B.simple_graph(N, g)
            for rr in rs:
                if (N, es, rr, str(lam)) in done: continue
                if time.time() - T0 > float(os.environ.get("BUDGET", "25")): print("BUDGET STOP", N, es, rr); sys.exit(0)
                if rr == "w":
                    v = B.fixation_uniform(W, Dual(1, 1), lam); k = rho_kn(N, Dual(1, 1), lam)
                    assert v.v == Fr(1, N)
                    D = v.d - k.d
                else:
                    r = Fr(rr); D = B.fixation_uniform(W, r, lam) - rho_kn(N, r, lam)
                o = {"N": N, "edges": es, "m": len(g), "r": rr, "lam": str(lam), "sign": (D > 0) - (D < 0), "D": str(D), "Df": float(D)}
                f.write(json.dumps(o) + "\n"); f.flush()
print("UNIT COMPLETE FC1_U0b", Nmax)
