#!/usr/bin/env python3
"""usage: bridge_run.py a b R   (R a rational r > 1, or 'w' for the weak-selection derivative at r = 1).
Recovers the sign polynomial S(lambda) = D(lambda) * detG(lambda) * detK(lambda)  (R rational)
          or S'(lambda) = D'(lambda) * detG(lambda)^2 * detK(lambda)^2  (R = 'w', dets at r = 1)
by exact interpolation (degree bound + 6 extra check points), certifies detG, detK > 0 on [0,1] by Sturm, and counts/isolates the
roots of S in [0,1]. Prints one JSON line."""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import bridge_lumped as A
from lumped_kab import Dual
a, b, R = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
t0 = time.time()
G = A.bridged(a, b); N = a + b; K = A.complete(N)
weak = (R == 'w'); r = Dual(1, 1) if weak else Fr(R)
nG = None
def point(lam):
    global nG
    g, dg, nG = A.solve(*G, r, lam); k, dk, _ = A.solve(*K, r, lam)
    if weak:
        DG, DK = dg.v, dk.v
        return (g.d - k.d) * DG * DG * DK * DK, DG, DK, g.d - k.d
    return (g - k) * dg * dk, dg, dk, g - k
point(Fr(1, 2)); nK = N - 1
deg = (2 * nG + 2 * nK) if weak else (nG + nK)
xs = [Fr(k, deg + 7) for k in range(deg + 8)]           # deg + 8 points in [0, 1)
xs[-1] = Fr(1)
import pickle
cache = os.environ.get('BRIDGE_CACHE')   # optional: resumable point stage (Mac 30 s rule)
store = {}
if cache and os.path.exists(cache): store = pickle.load(open(cache, 'rb'))
for x in xs:
    if x not in store:
        store[x] = point(x)
        if cache and time.time() - t0 > 18:
            pickle.dump(store, open(cache, 'wb')); print(json.dumps(dict(partial=len(store), of=len(xs)))); sys.exit(0)
if cache: pickle.dump(store, open(cache, 'wb'))
vals = [store[x] for x in xs]
fit = list(range(0, deg + 1)); chk = list(range(deg + 1, len(xs)))
S = A.interp([xs[i] for i in fit], [vals[i][0] for i in fit])
dG = A.interp([xs[i] for i in fit[:nG + 1]], [vals[i][1] for i in fit[:nG + 1]])
dK = A.interp([xs[i] for i in fit[:nK + 1]], [vals[i][2] for i in fit[:nK + 1]])
ok = all(A.ev(S, xs[i]) == vals[i][0] for i in chk) and all(A.ev(dG, x) == v[1] for x, v in zip(xs, vals)) \
     and all(A.ev(dK, x) == v[2] for x, v in zip(xs, vals))
assert ok, 'interpolation check failed'
rootsG = A.roots_in(dG, Fr(-1, 10**9), Fr(1)); rootsK = A.roots_in(dK, Fr(-1, 10**9), Fr(1))
D0, D1 = vals[0][3], vals[-1][3]
half = store[Fr(1, 2)][3] if Fr(1, 2) in store else point(Fr(1, 2))[3]
seqc = (cache + '.seq') if cache else None
if seqc and os.path.exists(seqc): seq = pickle.load(open(seqc, 'rb'))
else:
    seq = A.sturm_seq(S)
    if seqc: pickle.dump(seq, open(seqc, 'wb')); print(json.dumps(dict(partial='sturm saved'))); sys.exit(0)
nr = A.var(seq, Fr(0)) - A.var(seq, Fr(1)) + (1 if A.ev(S, Fr(0)) == 0 else 0)
iso = A.isolate(S, Fr(0), Fr(1), Fr(1, 10**6), seq) if nr else []
out = dict(a=a, b=b, N=N, R=R, n_states=nG, deg_bound=deg, deg_S=len(S) - 1, interp_check=ok,
           detG_roots_in_0_1=rootsG, detK_roots_in_0_1=rootsK, detG0_pos=A.ev(dG, Fr(0)) > 0, detK0_pos=A.ev(dK, Fr(0)) > 0,
           D_lam0=str(D0), D_lam0_f=float(D0), D_half=str(half), D_half_f=float(half), D_lam1=str(D1), D_lam1_f=float(D1),
           S_roots_in_0_1=nr, roots=[[str(x), str(y), float((x + y) / 2)] for x, y in iso],
           sec=round(time.time() - t0, 1))
print(json.dumps(out))
