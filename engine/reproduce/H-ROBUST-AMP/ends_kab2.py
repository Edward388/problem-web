#!/usr/bin/env python3
"""H-TWO-ENDS check: exact signs of D(0) and D(1) on the cluster-computed lambda = 1/2 family (every K_{a,b}, 22 <= a + b <= 30, and
K_{7,42}, K_{8,56}, K_{10,90}) at r = 1001/1000, 101/100, 11/10. Code A. Resumable. Run: work/tools/mac30.sh python3 ends_kab2.py"""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
from lumped_kab import rho_kab, rho_kn
OUT = os.path.join(HERE, "out", "ENDS_kab2.jsonl"); done = set()
if os.path.exists(OUT):
    for l in open(OUT): o = json.loads(l); done.add((o["a"], o["b"], o["r"], o["lam"]))
units = [(a, s - a) for s in range(22, 31) for a in range(1, s // 2 + 1)] + [(7, 42), (8, 56), (10, 90)]
T0 = time.time(); BUD = float(os.environ.get("BUDGET", "25"))
with open(OUT, "a") as f:
    for a, b in units:
        for rr in ["1001/1000", "101/100", "11/10"]:
            for lam in (Fr(0), Fr(1)):
                if (a, b, rr, str(lam)) in done: continue
                if time.time() - T0 > BUD: print("BUDGET STOP"); sys.exit(0)
                r = Fr(rr); D = rho_kab(a, b, r, lam) - rho_kn(a + b, r, lam)
                f.write(json.dumps({"a": a, "b": b, "r": rr, "lam": str(lam), "sign": (D > 0) - (D < 0), "Df": float(D)}) + "\n"); f.flush()
print("UNIT COMPLETE ENDS_kab2")
