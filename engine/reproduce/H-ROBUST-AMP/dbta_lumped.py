#!/usr/bin/env python3
"""Code A3 (r70 H-ROBUST-AMP, dBTA test, 2026-12-29): orbit-lumped exact solver for the lambda-mixed Bd/dB Moran process on
"hub group + n identical cliques" graphs of Allen et al. 2020 (PLoS CB e1007529): h hubs (a clique K_h of weight 1 if
hub_clique, else independent), n blades K_m (weight 1 inside), every hub joined to every blade vertex with weight eps.
Fan F_{n,m} = (h = 1, independent); Separated Hubs SH_{n,m,h} = (independent); Star of Islands SI_{n,m,h} = (clique).
lambda = probability of a Bd step; uniform initialisation; reference K_N without self-loops (bridge_lumped.complete).
State (k, c): k mutant hubs, c[j] = number of blades with j mutants (orbit lumping under hub and blade permutations).
Arithmetic generic: Fraction or Dual (value, d/dr)."""
import sys, os
from fractions import Fraction as Fr
from itertools import combinations_with_replacement
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lumped_kab import Dual

def isz(x): return x.iszero() if isinstance(x, Dual) else x == 0

def states(h, n, m):
    out = []
    for k in range(h + 1):
        for comb in combinations_with_replacement(range(m + 1), n):
            c = [0] * (m + 1)
            for j in comb: c[j] += 1
            out.append((k, tuple(c)))
    return out

def mv(c, j, d):
    c = list(c); c[j] -= 1; c[j + d] += 1; return tuple(c)

def transitions(h, n, m, clique, eps, r, lam):
    N = h + n * m; eps = Fr(eps)
    hh = 1 if clique else 0
    wH = hh * (h - 1) + n * m * eps; wB = (m - 1) + h * eps
    full = (h, tuple([0] * m + [n])); zero = (0, tuple([n] + [0] * m))
    T = {}
    for s in states(h, n, m):
        if s in (full, zero): continue
        k, c = s
        MB = sum(j * c[j] for j in range(m + 1)); RB = n * m - MB; M = k + MB
        F = r * M + (N - M)
        out = {}
        def add(t, p):
            if isz(p): return
            out[t] = out[t] + p if t in out else p
        # ---- Bd (lam) ----
        if k > 0:                       # mutant hub reproduces
            pr = lam * r * k / F
            if hh and h - k > 0: add((k + 1, c), pr * (h - k) / wH)
            for j in range(m):
                if c[j]: add((k, mv(c, j, +1)), pr * eps * c[j] * (m - j) / wH)
        if h - k > 0:                   # resident hub reproduces
            pr = lam * (h - k) / F
            if hh and k > 0: add((k - 1, c), pr * k / wH)
            for j in range(1, m + 1):
                if c[j]: add((k, mv(c, j, -1)), pr * eps * c[j] * j / wH)
        for j in range(m + 1):
            if not c[j]: continue
            if j > 0:                   # mutant blade vertex in a j-blade reproduces
                pr = lam * r * c[j] * j / F
                if j < m: add((k, mv(c, j, +1)), pr * (m - j) / wB)
                if h - k > 0: add((k + 1, c), pr * eps * (h - k) / wB)
            if j < m:                   # resident blade vertex in a j-blade reproduces
                pr = lam * c[j] * (m - j) / F
                if j > 0: add((k, mv(c, j, -1)), pr * j / wB)
                if k > 0: add((k - 1, c), pr * eps * k / wB)
        # ---- dB (1 - lam) ----
        one = 1 - lam
        if h - k > 0:                   # resident hub dies
            mut = r * (hh * k + eps * MB); res = hh * (h - k - 1) + eps * RB
            add((k + 1, c), one * Fr(h - k, N) * mut / (mut + res))
        if k > 0:                       # mutant hub dies
            mut = r * (hh * (k - 1) + eps * MB); res = hh * (h - k) + eps * RB
            add((k - 1, c), one * Fr(k, N) * res / (mut + res))
        for j in range(m + 1):
            if not c[j]: continue
            if j < m:                   # resident blade vertex dies
                mut = r * (j + eps * k); res = (m - j - 1) + eps * (h - k)
                add((k, mv(c, j, +1)), one * Fr(c[j] * (m - j), N) * mut / (mut + res))
            if j > 0:                   # mutant blade vertex dies
                mut = r * (j - 1 + eps * k); res = (m - j) + eps * (h - k)
                add((k, mv(c, j, -1)), one * Fr(c[j] * j, N) * res / (mut + res))
        T[s] = out
    return T, full, zero

def solve(h, n, m, clique, eps, r, lam):
    """returns (rho_uniform, det, n_states)."""
    T, full, zero = transitions(h, n, m, clique, eps, r, lam)
    st = sorted(T); idx = {s: i for i, s in enumerate(st)}; nn = len(st)
    A = []
    for s in st:
        row = [0] * (nn + 1); tot = 0
        for t, p in T[s].items():
            tot = tot + p
            if t == full: row[nn] = row[nn] + p
            elif t != zero: row[idx[t]] = row[idx[t]] - p
        row[idx[s]] = row[idx[s]] + tot
        A.append(row)
    det = 1
    for col in range(nn):
        piv = next(i for i in range(col, nn) if not isz(A[i][col]))
        if piv != col: A[col], A[piv] = A[piv], A[col]; det = -det
        pv = A[col][col]; det = det * pv; rc = A[col]
        nz = [j for j in range(col + 1, nn + 1) if not isz(rc[j])]
        for i in range(col + 1, nn):
            if not isz(A[i][col]):
                f = A[i][col] / pv; Ai = A[i]
                for j in nz: Ai[j] = Ai[j] - f * rc[j]
                Ai[col] = 0
    x = [0] * nn
    for col in range(nn - 1, -1, -1):
        s = A[col][nn]
        for j in range(col + 1, nn):
            if not isz(A[col][j]): s = s - A[col][j] * x[j]
        x[col] = s / A[col][col]
    N = h + n * m
    hubstart = (1, tuple([n] + [0] * m))
    bl = [0] * (m + 1); bl[0] = n - 1; bl[1] = 1; bladestart = (0, tuple(bl))
    phi = lambda s: (1 if s == full else 0) if s not in idx else x[idx[s]]
    rho = (h * phi(hubstart) + n * m * phi(bladestart)) / N
    return rho, det, nn

def edges_weighted(h, n, m, clique, eps):
    """explicit weighted graph (list of dicts) for Code B: hubs 0..h-1, blade b vertex i = h + b*m + i."""
    N = h + n * m; W = [dict() for _ in range(N)]; eps = Fr(eps)
    def e(u, v, w): W[u][v] = w; W[v][u] = w
    if clique:
        for a in range(h):
            for b in range(a + 1, h): e(a, b, Fr(1))
    for b in range(n):
        vs = [h + b * m + i for i in range(m)]
        for i in range(m):
            for j in range(i + 1, m): e(vs[i], vs[j], Fr(1))
            for a in range(h): e(a, vs[i], eps)
    return W
