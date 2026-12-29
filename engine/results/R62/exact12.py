"""EXACT verification (rational arithmetic) for the candidate weights in cand12.json:
for each non-trivial irreducible of D_5, characteristic polynomial of rho(B(w)) over Q, and Sturm counts of roots
in (-1, q] for a rational separator q. Proves: smallest eigenvalue of the c=12 block <= q < every eigenvalue of
every other non-trivial block. Usage: python3 -I exact12.py [q]"""
import json, sys, os
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from irreps import Irrep, D_irreps, c_chi

def charpoly(A):
    """Faddeev-LeVerrier: coefficients of det(xI - A), highest first."""
    n = len(A)
    M = [[F(0)] * n for _ in range(n)]; c = [F(1)]
    I = [[F(int(i == j)) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        # M_k = A M_{k-1} + c_{k-1} I ; c_k = -tr(A M_k)/k
        AM = [[sum(A[i][l] * M[l][j] for l in range(n) if A[i][l] and M[l][j]) for j in range(n)] for i in range(n)]
        M = [[AM[i][j] + (c[-1] if i == j else 0) for j in range(n)] for i in range(n)]
        AM = [[sum(A[i][l] * M[l][j] for l in range(n) if A[i][l] and M[l][j]) for j in range(n)] for i in range(n)]
        c.append(-sum(AM[i][i] for i in range(n)) / k)
    return c

def ev(p, x):
    r = F(0)
    for a in p: r = r * x + a
    return r
def trim(p):
    while len(p) > 1 and p[0] == 0: p = p[1:]
    return p
def deriv(p):
    n = len(p) - 1
    return trim([a * (n - i) for i, a in enumerate(p[:-1])]) if n > 0 else [F(0)]
def prem(a, b):
    a = trim(list(a)); b = trim(b)
    while len(a) >= len(b) and any(a):
        f = a[0] / b[0]
        for i in range(len(b)): a[i] -= f * b[i]
        a = trim(a[1:]) if len(a) > 1 else [F(0)]
        if len(a) < len(b): break
    return a
def sturm(p):
    S = [trim(p), deriv(p)]
    while any(S[-1]) and len(S[-1]) > 1:
        r = prem(S[-2], S[-1])
        if not any(r): break
        S.append([-x for x in r])
    return S
def changes(S, x):
    v = [ev(s, x) for s in S]; v = [a for a in v if a != 0]
    return sum(1 for a, b in zip(v, v[1:]) if (a > 0) != (b > 0))
def count(p, a, b):
    """distinct real roots in (a, b]"""
    S = sturm(p); return changes(S, a) - changes(S, b)

here = os.path.dirname(os.path.abspath(__file__))
cand = json.load(open(os.path.join(here, sys.argv[2] if len(sys.argv) > 2 else 'cand12.json')))
w = {tuple([n[0], n[1], n[2]]): F(x) for n, x in zip(cand['names'], cand['w'])}
assert all(x >= 0 for x in w.values()) and len(w) == 20
print('all weights positive:', all(x > 0 for x in w.values()))
q = F(sys.argv[1]) if len(sys.argv) > 1 else F(9)
print("weights (all > 0):", {"%s%d%d" % k: str(v) for k, v in sorted(w.items())})
print("separator q =", q)
ok = True; res = []
for lam, mu in D_irreps(5):
    I = Irrep(lam, mu, 5); R = I.reflections_D(); c = c_chi(I, R)
    if c == 0: continue
    d = I.d
    B = [[F(0)] * d for _ in range(d)]
    for t, M in R.items():
        wt = w[t]
        for i in range(d):
            for j in range(d):
                B[i][j] += wt * ((1 if i == j else 0) - M[i][j])
    p = charpoly(B)
    p0 = ev(p, F(0))
    nbelow = count(p, F(-1), q)
    nzero = count(p, F(-1), F(0))
    res.append((str(lam), str(mu), d, int(c), nzero, nbelow))
    print("block %s %s dim %d c=%s : roots in (-1,0]: %d, roots in (-1,q]: %d, p(0)!=0: %s" % (lam, mu, d, c, nzero, nbelow, p0 != 0), flush=True)
    if c == 12:
        ok &= (nbelow >= 1 and nzero == 0)
    else:
        ok &= (nbelow == 0)
print("RESULT:", "HOLDS (c=12 block alone has an eigenvalue <= q; all other non-trivial blocks have all eigenvalues > q)" if ok else "NOT VERIFIED")
