"""Well FROB round 10: control sample for CQ-FROB-2 (End != Z genus-2 Jacobians).
(R) RM: LMFDB g2c_curves API records with geom_end_alg = RM (file given as argv[1], fetched 2026-12-18; 'reported in LMFDB').
(E) E x E': bielliptic y^2 = g(x^2), g = X^3 + a X^2 + b X + c (constructed here, not from LMFDB); E1: Y^2 = g(X), E2: Y^2 = X^3 + b X^2 + a c X + c^2 (monic form of X^3 g(1/X)).
    Kept: both E nonsingular, j(E1), j(E2) not CM j-invariants, |a_l(E1)| != |a_l(E2)| for some prime l <= 50 of good reduction (=> not isogenous over Qbar, as both are non-CM).
Output: control_curves.json in the frob_q.py format (eqn = [f, h], cond = product of bad primes bound used only to skip primes)."""
import sys, json, glob, itertools, random
from fractions import Fraction
CMJ = {0, 1728, -3375, 8000, -32768, 54000, 287496, -884736, -12288000, 16581375, -884736000, -147197952000, -262537412640768000}
def jinv(a, b, c):
    disc = -4*a**3*c + a**2*b**2 + 18*a*b*c - 4*b**3 - 27*c**2  # discriminant of the cubic
    if disc == 0: return None
    c4 = 16*(a*a - 3*b); Delta = 16*disc
    return Fraction(c4**3, Delta) if True else None
def ap(a, b, c, l):
    s = 0
    for x in range(l):
        v = (x**3 + a*x*x + b*x + c) % l
        if v: s += 1 if pow(v, (l-1)//2, l) == 1 else -1
    return -s
def disc3(a, b, c): return -4*a**3*c + a**2*b**2 + 18*a*b*c - 4*b**3 - 27*c**2
SMALL = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]
out = []
rm = []
for f in sorted(glob.glob(sys.argv[1])):
    rm += json.load(open(f))["data"]
seen = set()
for r in rm:
    cls = r["label"].rsplit(".", 2)[0]
    if cls in seen: continue
    seen.add(cls); out.append({"label": r["label"], "eqn": r["eqn"], "cond": r["cond"], "type": "RM", "end_alg": r["end_alg"]})
nrm = len(out)
random.seed(10)
cands = [(a, b, c) for a in range(-3, 4) for b in range(-4, 5) for c in range(-4, 5) if c != 0]
random.shuffle(cands)
ne = 0
for a, b, c in cands:
    if ne >= 120: break
    d1, d2 = disc3(a, b, c), disc3(b, a*c, c*c)
    if d1 == 0 or d2 == 0: continue
    j1, j2 = jinv(a, b, c), jinv(b, a*c, c*c)
    if j1 in CMJ or j2 in CMJ: continue
    bad = 2 * abs(d1) * abs(d2) * abs(c)
    ok = any(bad % l and abs(ap(a, b, c, l)) != abs(ap(b, a*c, c*c, l)) for l in SMALL)
    if not ok: continue
    if j1 == j2: continue
    f = [c, 0, b, 0, a, 0, 1]
    out.append({"label": f"BE[{a},{b},{c}]", "eqn": json.dumps([f, []]).replace(" ", ""), "cond": bad, "type": "ExE", "E1": [a, b, c], "E2": [b, a*c, c*c]})
    ne += 1
json.dump({"source": "RM: LMFDB g2c_curves API geom_end_alg=RM (fetched 2026-12-18, one curve per isogeny class); ExE: bielliptic, constructed by make_control.py (seed 10)",
           "data": out}, open("control_curves.json", "w"))
print("RM classes", nrm, "ExE curves", ne)
