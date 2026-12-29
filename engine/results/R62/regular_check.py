"""Independent cross-check without the seminormal irreps: D_5 as 1920 signed permutations, B(w) on the
regular representation (float, numpy eigvalsh on the symmetric matrix sum w_t (I - P_t)), for cand12.json.
Expect: eigenvalue 0 once, smallest positive ~ m12 with multiplicity 10 (simple root in the c=12 block, which has dim 10 and so appears 10 times).
Also checks sum_chi d_chi chi(t) = 0 for every reflection t using the seminormal blocks."""
import numpy as np, itertools, json, os, sys
from fractions import Fraction as F
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
n = 5
els = []
for perm in itertools.permutations(range(n)):
    for signs in itertools.product((1, -1), repeat=n):
        if np.prod(signs) == 1: els.append(tuple(s * (p + 1) for p, s in zip(perm, signs)))
idx = {g: k for k, g in enumerate(els)}; N = len(els); assert N == 1920
def compose(a, b):  # (a*b)(x) = a(b(x)), elements as images of 1..n
    return tuple((1 if b[i] > 0 else -1) * a[abs(b[i]) - 1] for i in range(n))
cand = json.load(open(os.path.join(here, 'cand12.json')))
B = np.zeros((N, N))
for (s, i, j), x in zip(cand['names'], cand['w']):
    t = list(range(1, n + 1))
    if s == '+': t[i - 1], t[j - 1] = j, i
    else: t[i - 1], t[j - 1] = -j, -i
    t = tuple(t); wt = float(F(x))
    for g in els:
        B[idx[compose(t, g)], idx[g]] -= wt
    B += wt * np.eye(N)
assert np.allclose(B, B.T)
ev = np.sort(np.linalg.eigvalsh(B))
print("lowest eigenvalues:", np.round(ev[:3], 6), "...")
m = ev[1]; mult = int(np.sum(np.abs(ev - m) < 1e-6))
nxt = ev[ev > m + 1e-6][0]
print("smallest positive %.6f multiplicity %d; next %.6f" % (m, mult, nxt))
from irreps import Irrep, D_irreps
tot = None
for lam, mu in D_irreps(n):
    I = Irrep(lam, mu, n); R = I.reflections_D()
    tr = {t: sum(M[k][k] for k in range(I.d)) * I.d for t, M in R.items()}
    tot = tr if tot is None else {t: tot[t] + tr[t] for t in tot}
print("sum_chi d_chi chi(t) over reflections all zero:", all(v == 0 for v in tot.values()))
