#!/usr/bin/env python3
"""Code A2 (r70 H-ROBUST-AMP bridge check, 2026-12-29): class-lumped exact solver for the lambda-mixed Bd/dB Moran process
on graphs whose vertices split into classes with complete (or empty) adjacency between classes and complete or empty
adjacency inside a class. Covers K_a -bridge- K_b (classes: A interior, bridge end x, bridge end y, B interior) and K_N
(one class). lambda = probability of a Bd step; K_N without self-loops; uniform initialisation.
Written independently of graph_full.py (Code B) and lumped_kab.py. Generic arithmetic: Fraction, or Dual (value, d/dr).
Also: exact polynomial interpolation in lambda and Sturm root counting."""
import sys, os, json
from fractions import Fraction as Fr
from itertools import product
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lumped_kab import Dual   # plain forward-mode (value, derivative) number; no solver code is shared

def bridged(a, b):
    # sizes, inside-clique flags, inter-class adjacency
    sizes = [a - 1, 1, 1, b - 1]
    clique = [True, False, False, True]
    adj = {(0, 1), (1, 2), (2, 3)}
    return sizes, clique, adj

def complete(N):
    return [N], [True], set()

def nbr_classes(k, clique, adj):
    out = [k] if clique[k] else []
    for (p, q) in adj:
        if p == k: out.append(q)
        if q == k: out.append(p)
    return out

def transitions(sizes, clique, adj, r, lam):
    C = len(sizes); N = sum(sizes)
    nb = [nbr_classes(k, clique, adj) for k in range(C)]
    deg = [sum(sizes[q] - (1 if q == k else 0) for q in nb[k]) for k in range(C)]
    full = tuple(sizes); zero = tuple(0 for _ in sizes)
    T = {}
    for m in product(*[range(s + 1) for s in sizes]):
        if m == full or m == zero: continue
        F = r * sum(m) + (N - sum(m))
        out = {}
        def add(k, dlt, p):
            t = list(m); t[k] += dlt; t = tuple(t)
            out[t] = out[t] + p if t in out else p
        for k in range(C):
            if deg[k] == 0: continue
            for q in nb[k]:
                # Bd: a mutant of class k reproduces onto a resident neighbour in class q
                res_q = (sizes[q] - m[q]) if q != k else (sizes[k] - m[k])
                if m[k] > 0 and res_q > 0: add(q, +1, lam * r * m[k] / F * Fr(res_q, deg[k]))
                # Bd: a resident of class k reproduces onto a mutant neighbour in class q
                mut_q = m[q]
                if sizes[k] - m[k] > 0 and mut_q > 0: add(q, -1, lam * (sizes[k] - m[k]) / F * Fr(mut_q, deg[k]))
            # dB: a resident v in class k dies
            if sizes[k] - m[k] > 0:
                M = sum(m[q] for q in nb[k]); R = deg[k] - M
                if M > 0: add(k, +1, (1 - lam) * Fr(sizes[k] - m[k], N) * (r * M) / (r * M + R))
            # dB: a mutant v in class k dies
            if m[k] > 0:
                M = sum(m[q] for q in nb[k]) - (1 if clique[k] else 0); R = deg[k] - M
                if R > 0: add(k, -1, (1 - lam) * Fr(m[k], N) * R / (r * M + R))
        T[m] = out
    return T, full, zero

def isz(x): return x.iszero() if isinstance(x, Dual) else x == 0

def solve(sizes, clique, adj, r, lam):
    """returns (rho_uniform, det) of the system  tot_s phi_s - sum_t p_st phi_t = p_s,full ."""
    T, full, zero = transitions(sizes, clique, adj, r, lam)
    states = sorted(T); idx = {s: i for i, s in enumerate(states)}; n = len(states)
    A = []
    for s in states:
        row = [0] * (n + 1); tot = 0
        for t, p in T[s].items():
            tot = tot + p
            if t == full: row[n] = row[n] + p
            elif t != zero: row[idx[t]] = row[idx[t]] - p
        row[idx[s]] = row[idx[s]] + tot
        A.append(row)
    det = 1
    for c in range(n):
        piv = next(i for i in range(c, n) if not isz(A[i][c]))
        if piv != c: A[c], A[piv] = A[piv], A[c]; det = -det
        pv = A[c][c]; det = det * pv
        rc = A[c]
        nz = [j for j in range(c + 1, n + 1) if not isz(rc[j])]
        for i in range(c + 1, n):
            if not isz(A[i][c]):
                f = A[i][c] / pv; Ai = A[i]
                for j in nz: Ai[j] = Ai[j] - f * rc[j]
                Ai[c] = 0
    x = [0] * n
    for c in range(n - 1, -1, -1):
        s = A[c][n]
        for j in range(c + 1, n):
            if not isz(A[c][j]): s = s - A[c][j] * x[j]
        x[c] = s / A[c][c]
    N = sum(sizes); rho = 0
    for k in range(len(sizes)):
        e = tuple(1 if q == k else 0 for q in range(len(sizes)))
        rho = rho + sizes[k] * x[idx[e]]
    return rho / N, det, n

# ---------- exact polynomials over Q ----------
def interp(xs, ys):
    """Newton interpolation -> coefficient list (low to high)."""
    n = len(xs); c = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            c[i] = (c[i] - c[i - 1]) / (xs[i] - xs[i - j])
    p = [Fr(0)]
    for i in range(n - 1, -1, -1):
        # p = p*(x - xs[i]) + c[i]
        q = [Fr(0)] * (len(p) + 1)
        for k, a in enumerate(p):
            q[k + 1] += a; q[k] -= a * xs[i]
        q[0] += c[i]; p = q
    while len(p) > 1 and p[-1] == 0: p.pop()
    return p

def ev(p, x):
    s = Fr(0)
    for a in reversed(p): s = s * x + a
    return s

def deriv(p): return [k * p[k] for k in range(1, len(p))] or [Fr(0)]

def prem(a, b):
    a = list(a)
    while len(a) >= len(b) and any(a):
        f = a[-1] / b[-1]; sh = len(a) - len(b)
        for k in range(len(b)): a[sh + k] -= f * b[k]
        a.pop()
        while len(a) > 1 and a[-1] == 0: a.pop()
    while len(a) > 1 and a[-1] == 0: a.pop()
    return a

def _prim(p):
    """Fraction coeffs -> primitive integer coeffs, same sign of leading coefficient."""
    from math import gcd, lcm
    L = 1
    for x in p: L = lcm(L, x.denominator)
    q = [int(x * L) for x in p]
    g = 0
    for x in q: g = gcd(g, x)
    g = g or 1
    return [x // g for x in q]

def _iprem(a, b):
    """integer pseudo-remainder lc(b)^k * a mod b with k = deg a - deg b + 1 (lc(b)^k > 0 when k even; we use abs(lc)
    multiplier to keep the sign of the true remainder)."""
    a = list(a); lb = b[-1]; m = abs(lb)
    while len(a) >= len(b) and any(a):
        la = a[-1]; sh = len(a) - len(b)
        a = [x * m for x in a]
        f = la * (1 if lb > 0 else -1)
        for k in range(len(b)): a[sh + k] -= f * b[k]
        a.pop()
        while len(a) > 1 and a[-1] == 0: a.pop()
    return a

def sturm_seq_int(p):
    from math import gcd
    p0 = _prim(p); seq = [p0, _prim(deriv([Fr(x) for x in p0]))]
    while len(seq[-1]) > 1:
        r = _iprem(seq[-2], seq[-1])
        if not any(r): break
        g = 0
        for x in r: g = gcd(g, x)
        seq.append([-(x // g) for x in r])
    return [[Fr(x) for x in q] for q in seq]

def sturm_seq_frac(p):
    seq = [p, deriv(p)]
    while len(seq[-1]) > 1 or seq[-1][0] != 0:
        r = prem(seq[-2], seq[-1])
        if len(r) == 1 and r[0] == 0: break
        r = [-x for x in r]
        m = max(abs(x) for x in r); r = [x / m for x in r]   # positive rescale keeps signs
        seq.append(r)
        if len(r) == 1: break
    return seq

sturm_seq = sturm_seq_int

def var(seq, x):
    sg = [v for v in (ev(q, x) for q in seq) if v != 0]
    return sum(1 for i in range(1, len(sg)) if (sg[i] > 0) != (sg[i - 1] > 0))

def roots_in(p, lo, hi, seq=None):
    """number of distinct real roots in (lo, hi]."""
    seq = seq or sturm_seq(p)
    return var(seq, lo) - var(seq, hi)

def isolate(p, lo=Fr(0), hi=Fr(1), width=Fr(1, 10**6), seq=None):
    seq = seq or sturm_seq(p); out = []; stack = [(lo, hi)]
    while stack:
        a, b = stack.pop(); k = var(seq, a) - var(seq, b)
        if k == 0: continue
        if k == 1 and b - a <= width: out.append((a, b)); continue
        m = (a + b) / 2; stack += [(m, b), (a, m)]
    return sorted(out)
