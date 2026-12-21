"""P-C3 validation: for the constructed E x E' curves, genus-2 p-rank 0 (Hasse-Witt, frob_q.hw) iff both elliptic factors are supersingular
(a_p = 0 by direct point count, 5 <= p <= PMAX). Usage: python3 ctl_check.py control_curves.json PMAX. Output: ECHECK lines on mismatch, then CHECK DONE n_pairs n_mismatch n_both_ss."""
import sys, json
import numpy as np
from m1_ss import primes_upto, model, good
from frob_q import hw
def ap(a, b, c, p):
    x = np.arange(p, dtype=np.int64); v = (x*x % p * x + a*x*x + b*x + c) % p
    e = pow_vec(v, (p-1)//2, p); s = np.where(v == 0, 0, np.where(e == 1, 1, -1)).sum()
    return -int(s)
def pow_vec(v, e, p):
    r = np.ones_like(v); b = v.copy()
    while e:
        if e & 1: r = r * b % p
        b = b * b % p; e >>= 1
    return r
data = [c for c in json.load(open(sys.argv[1]))["data"] if c["type"] == "ExE"]; P = int(sys.argv[2])
n = mm = both = 0
for cv in data:
    F = model(json.loads(cv["eqn"])); (a1, b1, c1), (a2, b2, c2) = cv["E1"], cv["E2"]
    for p in primes_upto(P):
        if p < 5 or cv["cond"] % p == 0 or not good(F, p): continue
        r0 = hw(F, p)[1]; ss = ap(a1, b1, c1, p) % p == 0 and ap(a2, b2, c2, p) % p == 0
        n += 1; both += ss
        if r0 != ss: mm += 1; print("ECHECK", cv["label"], p, r0, ss, flush=True)
print("CHECK DONE", n, mm, both, flush=True)
