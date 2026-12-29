#!/usr/bin/env python3
"""H-TWO-ENDS check: exact sign of D(0) (pure dB) for every K_{a,b} unit of LSTAR_M1..M6 (where D(1) > 0 was recorded).
Code A (lumped_kab). Resumable, BUDGET seconds. Run: work/tools/mac30.sh python3 ends_kab.py"""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
from lumped_kab import rho_kab, rho_kn, Dual
OUT = os.path.join(HERE, "out", "ENDS_kab.jsonl"); done = set()
if os.path.exists(OUT):
    for l in open(OUT): o = json.loads(l); done.add((o["a"], o["b"], o["r"]))
units = []
for k in range(1, 7):
    for l in open(os.path.join(HERE, "out", "LSTAR_M%d.jsonl" % k)):
        o = json.loads(l)
        if "a" in o and "b" in o and "r" in o: units.append((o["a"], o["b"], o["r"], o.get("s_one")))
units = sorted(set(units), key=lambda u: (u[0] + u[1], u))
T0 = time.time(); BUD = float(os.environ.get("BUDGET", "25"))
with open(OUT, "a") as f:
    for a, b, rr, s1 in units:
        if (a, b, rr) in done: continue
        if (a + 1) * (b + 1) > 700: continue
        if time.time() - T0 > BUD: print("BUDGET STOP"); sys.exit(0)
        N = a + b; lam = Fr(0)
        if rr == "w":
            D = rho_kab(a, b, Dual(1, 1), lam).d - rho_kn(N, Dual(1, 1), lam).d
        else:
            r = Fr(rr); D = rho_kab(a, b, r, lam) - rho_kn(N, r, lam)
        f.write(json.dumps({"a": a, "b": b, "r": rr, "sign0": (D > 0) - (D < 0), "sign1_recorded": s1, "D0f": float(D)}) + "\n"); f.flush()
print("UNIT COMPLETE ENDS_kab")
