"""Exact irreducible representations of B_n (hyperoctahedral group) in Young/Hoefsmit seminormal form,
restricted to D_n (n odd), and the D_n reflection matrices. Independent check of Q9.3 (Chapuy-Douvropoulos sec. 9.3).
Exact arithmetic with fractions.Fraction. Usage: python3 -I irreps.py  (self-test)."""
from fractions import Fraction as F
from itertools import combinations
import sys

def partitions(n, maxp=None):
    if maxp is None: maxp = n
    if n == 0:
        yield (); return
    for k in range(min(n, maxp), 0, -1):
        for p in partitions(n - k, k):
            yield (k,) + p

def bitableaux(lam, mu, n):
    """All standard bitableaux: dict letter -> (comp, row, col)."""
    shapes = (lam, mu)
    res = []
    def rec(m, rows, T):
        if m > n:
            if all(tuple(rows[c]) == tuple(x for x in shapes[c]) for c in (0, 1)):
                res.append(dict(T))
            return
        for c in (0, 1):
            sh = shapes[c]; r = rows[c]
            for i in range(len(sh)):
                if r[i] < sh[i] and (i == 0 or r[i - 1] > r[i]):
                    T[m] = (c, i, r[i]); r[i] += 1
                    rec(m + 1, rows, T)
                    r[i] -= 1; del T[m]
    rec(1, [[0] * len(lam), [0] * len(mu)], {})
    return res

def key(T, n):
    return tuple(T[m] for m in range(1, n + 1))

def zeros(d): return [[F(0)] * d for _ in range(d)]
def eye(d):
    M = zeros(d)
    for i in range(d): M[i][i] = F(1)
    return M
def mul(A, B):
    d = len(A); m = len(B[0]); k = len(B)
    out = [[F(0)] * m for _ in range(d)]
    for i in range(d):
        Ai = A[i]; oi = out[i]
        for l in range(k):
            a = Ai[l]
            if a:
                Bl = B[l]
                for j in range(m):
                    if Bl[j]: oi[j] += a * Bl[j]
    return out

class Irrep:
    def __init__(self, lam, mu, n):
        self.lam, self.mu, self.n = lam, mu, n
        self.T = bitableaux(lam, mu, n)
        self.d = len(self.T)
        self.idx = {key(T, n): k for k, T in enumerate(self.T)}
        self.s = {i: self._s(i) for i in range(1, n)}
        self.t1 = self._t(1)
        # t_j, transpositions (i j), D-reflections
        self.tj = {1: self.t1}
        for j in range(2, n + 1):
            S = self.s[j - 1]
            self.tj[j] = mul(mul(S, self.tj[j - 1]), S)
        self.tr = {}
        for i in range(1, n):
            self.tr[(i, i + 1)] = self.s[i]
        for gap in range(2, n):
            for i in range(1, n - gap + 1):
                j = i + gap
                S = self.s[j - 1]
                self.tr[(i, j)] = mul(mul(S, self.tr[(i, j - 1)]), S)

    def _s(self, i):
        d = self.d; M = zeros(d)   # column k = image of basis vector k
        for k, T in enumerate(self.T):
            ci, ri, coi = T[i]; cj, rj, coj = T[i + 1]
            if ci != cj:
                T2 = dict(T); T2[i], T2[i + 1] = T[i + 1], T[i]
                M[self.idx[key(T2, self.n)]][k] = F(1)
                continue
            r = (coj - rj) - (coi - ri)
            M[k][k] = F(1, r)
            if abs(r) == 1:
                continue
            T2 = dict(T); T2[i], T2[i + 1] = T[i + 1], T[i]
            k2 = self.idx[key(T2, self.n)]
            M[k2][k] = F(1) if r > 0 else (1 - F(1, r * r))
        return M

    def _t(self, j):
        M = zeros(self.d)
        for k, T in enumerate(self.T):
            M[k][k] = F(1) if T[j][0] == 0 else F(-1)
        return M

    def reflections_D(self):
        """dict name -> matrix, for the n(n-1) reflections of D_n: ('+',i,j)=(i j), ('-',i,j)=(i -j)."""
        out = {}
        for (i, j), P in self.tr.items():
            out[('+', i, j)] = P
            out[('-', i, j)] = mul(mul(self.tj[i], self.tj[j]), P)
        return out

    def check_relations(self):
        n, I = self.n, eye(self.d)
        S = self.s
        ok = all(mul(S[i], S[i]) == I for i in S) and mul(self.t1, self.t1) == I
        for i in range(1, n - 1):
            X = mul(S[i], S[i + 1]); ok &= mul(mul(X, X), X) == I
        for i in range(1, n):
            for j in range(i + 2, n):
                X = mul(S[i], S[j]); ok &= mul(X, X) == I
        if n >= 2:
            X = mul(self.t1, S[1]); X2 = mul(X, X); ok &= mul(X2, X2) == I
        for i in range(2, n):
            ok &= mul(self.t1, S[i]) == mul(S[i], self.t1)
        for j in range(1, n + 1):
            ok &= self.tj[j] == self._t(j)
        return ok

def size(p): return sum(p)

def D_irreps(n):
    """n odd: one representative (lam, mu) with |lam| > |mu| per irreducible of D_n."""
    assert n % 2 == 1
    out = []
    for a in range(n, -1, -1):
        b = n - a
        if a < b: break
        for lam in partitions(a):
            for mu in partitions(b):
                out.append((lam, mu))
    return out

def c_chi(irr, refl):
    d = irr.d
    s = sum(sum(M[k][k] for k in range(d)) for M in refl.values())
    return len(refl) - F(s, d) if not isinstance(s, F) else len(refl) - s / d

if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    tot = 0; allok = True
    for lam in [p for a in range(n + 1) for p in partitions(a)]:
        for mu in partitions(n - size(lam)):
            I = Irrep(lam, mu, n); tot += I.d * I.d
            allok &= I.check_relations()
    print("B_%d: sum d^2 =" % n, tot, "(expect", 2 ** n * __import__('math').factorial(n), ") relations ok:", allok)
    totD = 0
    for lam, mu in D_irreps(n):
        I = Irrep(lam, mu, n); R = I.reflections_D(); totD += I.d ** 2
        print(lam, mu, "dim", I.d, "c_chi", c_chi(I, R))
    print("D_%d: sum d^2 =" % n, totD, "#irreps", len(D_irreps(n)))
