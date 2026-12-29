#!/usr/bin/env python3
"""lstar_mac.py UNIT -- r70 H-ROBUST-AMP strong selection / lambda* units M1, M2, M3 (PREDICTION_LSTAR.md Sec. 4).
Exact signs (Code A values via edge_kab.Dsign); resumable jsonl in out/; BUDGET seconds per run (default 25)."""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from edge_kab import Dsign, edge
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
unit = sys.argv[1]
if unit == "M1":
    jobs = [(a, b, Fr(r), 8) for r in ("2", "3", "5", "10") for (a, b) in ((1,3),(1,5),(1,8),(2,4),(2,6),(3,5),(3,6),(4,6))]
elif unit == "M2":
    pairs = [(1, b) for b in list(range(2, 13)) + [16, 20, 25, 30, 40]]
    for a in (2, 3, 4): pairs += [(a, b) for b in (a + 1, 2 * a, 4 * a, 8 * a, 10 * a)]
    jobs = [(a, b, "w", 11) for (a, b) in pairs]
elif unit == "M3":
    jobs = [(a, b, Fr(r), 10) for (a, b) in ((5,6),(6,7),(4,16)) for r in ("101/100", "11/10", "3/2")]
elif unit == "M4":
    jobs = [(a, a + 1, Fr(r), 9) for r in ("11/10", "3/2", "2") for a in range(2, 13)]
elif unit == "M5":
    jobs = [(1, b, "w", 11) for b in (60, 80, 120, 160, 200)]
elif unit == "M6":
    jobs = [(a, b, "w", 12) for (a, b) in ((2, 80), (2, 160), (3, 60), (3, 120), (4, 80), (4, 160))]
else: sys.exit("unit?")
path = os.path.join(OUT, "LSTAR_" + unit + ".jsonl"); done = set()
if os.path.exists(path):
    for l in open(path): o = json.loads(l); done.add((o["a"], o["b"], o["r"]))
T0 = time.time(); B = float(os.environ.get("BUDGET", "25"))
with open(path, "a") as f:
    for (a, b, r, k) in jobs:
        if (a, b, str(r)) in done: continue
        if time.time() - T0 > B: print("BUDGET STOP", a, b, r); sys.exit(0)
        t = time.time(); o = edge(a, b, r, k); o["sec"] = round(time.time() - t, 2); o["k"] = k
        f.write(json.dumps(o) + "\n"); f.flush()
print("UNIT COMPLETE", unit)
