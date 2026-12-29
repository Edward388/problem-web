#!/usr/bin/env python3
"""Code A (r70 H-ROBUST-AMP): lumped exact solver for the lambda-mixed Bd/dB Moran process on complete bipartite
graphs K_{a,b} and the 1-D chain on K_N (no self-loops). Arithmetic is generic: Fraction (exact values) or Dual
(exact value + exact d/dr, for weak selection at r = 1). Uniform initialisation.
State (i, j): i mutants in part A (size a), j mutants in part B (size b)."""
from fractions import Fraction as Fr

class Dual:
    __slots__ = ("v", "d")
    def __init__(s, v, d=0):
        s.v = v if isinstance(v, Fr) else Fr(v); s.d = d if isinstance(d, Fr) else Fr(d)
    @staticmethod
    def c(x): return x if isinstance(x, Dual) else Dual(x, 0)
    def __add__(s, o): o = Dual.c(o); return Dual(s.v + o.v, s.d + o.d)
    __radd__ = __add__
    def __sub__(s, o): o = Dual.c(o); return Dual(s.v - o.v, s.d - o.d)
    def __rsub__(s, o): return Dual.c(o) - s
    def __neg__(s): return Dual(-s.v, -s.d)
    def __mul__(s, o): o = Dual.c(o); return Dual(s.v * o.v, s.v * o.d + s.d * o.v)
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = Dual.c(o); return Dual(s.v / o.v, (s.d * o.v - s.v * o.d) / (o.v * o.v))
    def __rtruediv__(s, o): return Dual.c(o) / s
    def __pow__(s, n):
        out = Dual(1, 0)
        for _ in range(n): out = out * s
        return out
    def iszero(s): return s.v == 0 and s.d == 0
    def __repr__(s): return "Dual(%s, %s)" % (s.v, s.d)

def iszero(x): return x.iszero() if isinstance(x, Dual) else x == 0

def kab_transitions(a, b, r, lam):
    """dict (i,j) -> list of ((i',j'), step probability) for every non-absorbing state."""
    N = a + b; one = 1 - lam
    T = {}
    for i in range(a + 1):
        for j in range(b + 1):
            if (i, j) in ((0, 0), (a, b)): continue
            F = r * (i + j) + (N - i - j)
            out = []
            # Bd: u chosen proportional to fitness, v a uniform neighbour of u (A-vertices see all of B and vice versa)
            if i < a and j > 0: out.append(((i + 1, j), lam * (r * j) / F * Fr(a - i, a)))
            if i > 0 and j < b: out.append(((i - 1, j), lam * Fr(b - j) / F * Fr(i, a)))
            if j < b and i > 0: out.append(((i, j + 1), lam * (r * i) / F * Fr(b - j, b)))
            if j > 0 and i < a: out.append(((i, j - 1), lam * Fr(a - i) / F * Fr(j, b)))
            # dB: v uniform among N; its neighbours compete proportional to fitness
            if i < a and j > 0: out.append(((i + 1, j), one * Fr(a - i, N) * (r * j) / (r * j + (b - j))))
            if i > 0 and j < b: out.append(((i - 1, j), one * Fr(i, N) * Fr(b - j) / (r * j + (b - j))))
            if j < b and i > 0: out.append(((i, j + 1), one * Fr(b - j, N) * (r * i) / (r * i + (a - i))))
            if j > 0 and i < a: out.append(((i, j - 1), one * Fr(j, N) * Fr(a - i) / (r * i + (a - i))))
            agg = {}
            for t, p in out: agg[t] = agg[t] + p if t in agg else p
            T[(i, j)] = [(t, p) for t, p in agg.items() if not iszero(p)]
    return T

def solve_absorb(T, full, order, want_det=False):
    """phi(s) = P(hit 'full' before the other absorbing state). Elimination with sparse dict rows in the given order,
    no pivoting (rows of a nonsingular M-matrix; pivots stay positive). Optionally returns det of the system."""
    idx = {s: k for k, s in enumerate(order)}
    n = len(order)
    rows = []; rhs = []
    for s in order:
        row = {}; c = 0; tot = 0
        for t, p in T[s]:
            tot = tot + p
            if t == full: c = c + p
            elif t in idx: row[idx[t]] = (row[idx[t]] - p) if idx[t] in row else -p
        k = idx[s]; row[k] = row[k] + tot if k in row else tot
        rows.append(row); rhs.append(c)
    below = [set() for _ in range(n)]
    for i, row in enumerate(rows):
        for k in row:
            if k < i: below[k].add(i)
    det = 1
    for k in range(n):
        pk = rows[k][k]
        if want_det: det = det * pk
        for i in sorted(below[k]):
            f = rows[i].pop(k) / pk
            for c2, v in rows[k].items():
                if c2 <= k: continue
                rows[i][c2] = (rows[i][c2] - f * v) if c2 in rows[i] else (-f * v)
                if c2 < i: below[c2].add(i)
            rhs[i] = rhs[i] - f * rhs[k]
    x = [None] * n
    for k in range(n - 1, -1, -1):
        s = rhs[k]
        for c2, v in rows[k].items():
            if c2 > k: s = s - v * x[c2]
        x[k] = s / rows[k][k]
    res = {s: x[idx[s]] for s in order}
    return (res, det) if want_det else res

def rho_kab(a, b, r, lam, want_det=False):
    if a > b: a, b = b, a
    T = kab_transitions(a, b, r, lam)
    order = [(i, j) for j in range(b + 1) for i in range(a + 1) if (i, j) not in ((0, 0), (a, b))]
    out = solve_absorb(T, (a, b), order, want_det)
    phi, det = out if want_det else (out, None)
    N = a + b
    rho = Fr(a, N) * phi[(1, 0)] + Fr(b, N) * phi[(0, 1)]
    return (rho, det) if want_det else rho

def kn_rates(N, r, lam):
    """up/down step probabilities of the mutant count k = 1..N-1 on K_N without self-loops."""
    one = 1 - lam; ups = []; dns = []
    for k in range(1, N):
        F = r * k + (N - k)
        u = lam * (r * k) / F * Fr(N - k, N - 1) + one * Fr(N - k, N) * (r * k) / (r * k + (N - k - 1))
        dn = lam * Fr(N - k) / F * Fr(k, N - 1) + one * Fr(k, N) * Fr(N - k) / (r * (k - 1) + (N - k))
        ups.append(u); dns.append(dn)
    return ups, dns

def rho_kn(N, r, lam):
    """rho_1 = 1 / (1 + sum_{j=1}^{N-1} prod_{k=1}^{j} d_k/u_k)."""
    ups, dns = kn_rates(N, r, lam)
    s = 1; p = 1
    for k in range(N - 1):
        p = p * (dns[k] / ups[k]); s = s + p
    return 1 / s

def rho1(N, r):
    """complete graph WITH self-loops (C_N): Moran value at every lambda."""
    if not isinstance(r, Dual) and r == 1: return Fr(1, N)
    if isinstance(r, Dual) and r.v == 1:   # 0/0 at r = 1: series rho_1(1 + e) = 1/N + (N - 1)/(2N) e + O(e^2)
        return Dual(Fr(1, N), Fr(N - 1, 2 * N) * r.d)
    return (1 - 1 / r) / (1 - 1 / r ** N)
