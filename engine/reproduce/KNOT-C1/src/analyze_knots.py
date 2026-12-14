#!/usr/bin/env python3
"""Held-out check for KNOT-C1 / KNOT-C2 (user rule: constants fitted on data are checked on knots left out).
Fit: C = max over hyperbolic knots with crossings <= 12 of |delta| * inj^3 / vol (delta = sigma + 2 tau, and sigma + s).
Held out: crossings = 13; report how many exceed C, the largest ratio, and the ratio to C.
KNOT-C2: hyperbolic L-space knots, |slope| against [2g - 1, 4g].
  python analyze_knots.py knots_c1c2.jsonl
"""
import json, sys
def f(x):
    try: return float(x)
    except Exception: return None
R=[json.loads(l) for l in open(sys.argv[1])]
H=[r for r in R if r.get("hyperbolic") and r.get("vol") and r.get("inj")]
print("knots", len(R), "hyperbolic with vol, inj", len(H), "errors", sum(1 for r in R if r.get("err")))
for lab, other in (("sigma+2tau", "tau"), ("sigma+s", "s")):
    rows=[]
    for r in H:
        sg, o = f(r.get("sigma")), f(r.get(other))
        if sg is None or o is None: continue
        d = sg + (2*o if other == "tau" else o)
        rows.append((r["crossings"], r["name"], abs(d)*r["inj"]**3/r["vol"], abs(d)/r["vol"]))
    fit=[x for x in rows if x[0] <= 12]; held=[x for x in rows if x[0] == 13]
    C=max(fit, key=lambda x: x[2]); A=max(fit, key=lambda x: x[3])
    print(f"KNOT-C1 [{lab}] fit on <=12 crossings ({len(fit)} knots): C = {C[2]:.4f} at {C[1]}; plain |delta|/vol max {A[3]:.4f} at {A[1]}")
    if held:
        mh=max(held, key=lambda x: x[2]); ex=[x for x in held if x[2] > C[2]]
        print(f"   held out 13 crossings ({len(held)} knots): max {mh[2]:.4f} at {mh[1]} (= {mh[2]/C[2]:.3f} C); exceed C: {len(ex)}", [x[1] for x in ex[:10]])
L=[r for r in H if str(r.get("lspace")).strip().lower() in ("y","yes","true","1") and r.get("slope_re") is not None and f(r.get("g"))]
inside=[r for r in L if 2*f(r["g"])-1 <= abs(r["slope_re"]) <= 4*f(r["g"])]
print(f"KNOT-C2: hyperbolic L-space knots {len(L)}; |slope| in [2g-1,4g]: {len(inside)}; outside:",
      [(r['name'], round(r['slope_re'],3), r['g']) for r in L if r not in inside][:20])
