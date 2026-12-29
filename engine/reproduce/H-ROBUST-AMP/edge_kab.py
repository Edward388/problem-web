#!/usr/bin/env python3
"""U3c / U0c: amplification edge lambda* for K_{a,b} by exact bisection on dyadic rationals (Code A values).
Mode r = 'w' uses the weak-selection derivative D'(1) (dual numbers). Requires D(1/2) < 0 < D(1); reports the bracket
[lo, hi] of width 2^-k with D(lo) < 0 < D(hi) (exact signs). Uniqueness of the crossing is NOT certified here
(certified by Sturm only for a + b <= 10 in U3d)."""
import sys, os, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from lumped_kab import rho_kab, rho_kn, Dual

def Dsign(a, b, r, lam):
    if r == "w":
        g = rho_kab(a, b, Dual(1, 1), lam); k = rho_kn(a + b, Dual(1, 1), lam); v = g.d - k.d
    else:
        v = rho_kab(a, b, r, lam) - rho_kn(a + b, r, lam)
    return (v > 0) - (v < 0)

def edge(a, b, r, k=10):
    lo, hi = Fr(1, 2), Fr(1)
    s_lo, s_hi = Dsign(a, b, r, lo), Dsign(a, b, r, hi)
    if not (s_lo < 0 < s_hi): return {"a": a, "b": b, "r": str(r), "s_half": s_lo, "s_one": s_hi, "bracket": None}
    for _ in range(k):
        m = (lo + hi) / 2; s = Dsign(a, b, r, m)
        if s == 0: lo = hi = m; break
        if s < 0: lo = m
        else: hi = m
    return {"a": a, "b": b, "r": str(r), "s_half": s_lo, "s_one": s_hi, "bracket": [str(lo), str(hi), float(lo), float(hi)]}

if __name__ == "__main__":
    OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out"); os.makedirs(OUT, exist_ok=True)
    name = sys.argv[1]; pairs = [tuple(map(int, p.split("x"))) for p in sys.argv[2].split(",")]
    rs = [x if x == "w" else Fr(x) for x in sys.argv[3].split(",")]
    k = int(sys.argv[4]) if len(sys.argv) > 4 else 10
    path = os.path.join(OUT, name + ".jsonl"); done = set()
    if os.path.exists(path):
        for l in open(path): o = json.loads(l); done.add((o["a"], o["b"], o["r"]))
    T0 = time.time()
    with open(path, "a") as f:
        for (a, b) in pairs:
            for r in rs:
                if (a, b, str(r)) in done: continue
                if time.time() - T0 > float(os.environ.get("BUDGET", "25")): print("BUDGET STOP", a, b, r); sys.exit(0)
                t = time.time(); o = edge(a, b, r, k); o["sec"] = round(time.time() - t, 2)
                f.write(json.dumps(o) + "\n"); f.flush()
    print("UNIT COMPLETE", name)
