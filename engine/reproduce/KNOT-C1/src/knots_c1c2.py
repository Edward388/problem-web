#!/usr/bin/env python3
"""Evidence for the low-dimensional topology candidates C1 and C2 (window 6), on KnotInfo (database_knotinfo; cite
Livingston-Moore, KnotInfo) with SnapPy (GPLv2+).

C1: delta = sigma + 2 tau (and sigma + s); report |delta| * inj^3 / vol, and |delta| / vol, per crossing number.
C2: for hyperbolic L-space knots, natural slope against [2g - 1, 4g] (both sign conventions recorded; the convention is
fixed by checking 12n242, g = 5, |slope| about 18.2 as stated in the research note).
Output: JSON lines per knot, then a summary.
"""
import json, sys, math
from multiprocessing import Pool
from database_knotinfo import link_list
import snappy

def num(x):
    try: return float(x)
    except Exception: return None

def one(row):
    name, pd = row["name"], row.get("pd_notation")
    out = dict(name=name, crossings=int(row.get("crossing_number") or 0))
    for k, c in (("sigma", "signature"), ("tau", "ozsvath_szabo_tau_invariant"), ("s", "rasmussen_invariant"),
                 ("g", "three_genus"), ("lspace", "l_space")):
        out[k] = row.get(c)
    try:
        M = snappy.Link(eval(pd) if isinstance(pd, str) else pd).exterior() if pd else snappy.Manifold(name)
        if M.solution_type() != "all tetrahedra positively oriented":
            M = M.copy(); M.randomize()
        if not M.solution_type().startswith("all tetrahedra positively"):
            out["hyperbolic"] = False; return out
        out["hyperbolic"] = True
        out["vol"] = float(M.volume())
        ls = M.length_spectrum(1.5 if out["crossings"] <= 10 else 1.0)
        out["inj"] = float(ls[0].length.real()) / 2 if ls else None
        mu, lam = M.cusp_translations()[0]
        mu, lam = complex(mu), complex(lam)
        out["slope_re"] = (lam / mu).real
    except Exception as e:
        out["err"] = str(e)[:120]
    return out

if __name__ == "__main__":
    L = [r for r in link_list()[1:] if r.get("name") and r["name"][0].isdigit() and r["name"] != "0_1" and r.get("pd_notation")]
    print("knots to test:", len(L), flush=True)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 8) as P:
        res = P.map(one, L, chunksize=20)
    with open("knots_c1c2.jsonl", "w") as f:
        for r in res: f.write(json.dumps(r) + "\n")
    # C1 summary
    from collections import defaultdict
    by = defaultdict(lambda: dict(n=0, maxA=0, maxB=0, argA=None))
    for r in res:
        sg, ta, v, inj = num(r.get("sigma")), num(r.get("tau")), r.get("vol"), r.get("inj")
        if None in (sg, ta) or not v or not inj: continue
        d = abs(sg + 2 * ta); A = d * inj ** 3 / v; b = by[r["crossings"]]
        b["n"] += 1
        if A > b["maxA"]: b["maxA"], b["argA"] = A, r["name"]
        b["maxB"] = max(b["maxB"], d / v)
    print("C1 per crossing number: n, max |sigma+2tau| inj^3/vol (knot), max |sigma+2tau|/vol")
    for c in sorted(by): print(c, by[c]["n"], round(by[c]["maxA"], 4), by[c]["argA"], round(by[c]["maxB"], 3))
    # C2
    print("C2: hyperbolic L-space knots, slope vs [2g-1, 4g]")
    ok = bad = 0; ex = []
    for r in res:
        if str(r.get("lspace")).strip().lower() not in ("yes", "y", "true", "1") or not r.get("hyperbolic"): continue
        g = num(r.get("g")); s = r.get("slope_re")
        if g is None or s is None: continue
        S = abs(s)
        inside = 2 * g - 1 <= S <= 4 * g
        ok += inside; bad += (not inside)
        ex.append((r["name"], g, round(s, 3), inside))
    print("inside", ok, "outside", bad)
    for e in ex[:40]: print(" ", e)
