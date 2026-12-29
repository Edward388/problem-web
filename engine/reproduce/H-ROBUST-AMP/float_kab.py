#!/usr/bin/env python3
"""Code C (float cross-check, written separately): lumped K_{a,b} chain built from scratch with numpy, solved with
scipy.sparse.linalg.spsolve; returns rho_G in double precision."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl

def rho_float(a, b, r, lam):
    N = a + b
    idx = {}
    for i in range(a + 1):
        for j in range(b + 1):
            if (i, j) not in ((0, 0), (a, b)): idx[(i, j)] = len(idx)
    n = len(idx); rows = []; cols = []; vals = []; rhs = np.zeros(n)
    for (i, j), k in idx.items():
        mut = r * (i + j); res = N - i - j; F = mut + res
        moves = {}
        # A-vertex gains a mutant: Bd (B-mutant reproduces onto a resident A vertex) or dB (resident A dies, B mutant wins)
        moves[(i + 1, j)] = lam * (r * j / F) * ((a - i) / a) + (1 - lam) * ((a - i) / N) * (r * j / (r * j + b - j)) if j > 0 else 0.0
        moves[(i - 1, j)] = lam * ((b - j) / F) * (i / a) + (1 - lam) * (i / N) * ((b - j) / (r * j + b - j)) if i > 0 and (r * j + b - j) > 0 else 0.0
        moves[(i, j + 1)] = lam * (r * i / F) * ((b - j) / b) + (1 - lam) * ((b - j) / N) * (r * i / (r * i + a - i)) if i > 0 else 0.0
        moves[(i, j - 1)] = lam * ((a - i) / F) * (j / b) + (1 - lam) * (j / N) * ((a - i) / (r * i + a - i)) if j > 0 and (r * i + a - i) > 0 else 0.0
        tot = 0.0
        for t, p in moves.items():
            if p <= 0 or not (0 <= t[0] <= a and 0 <= t[1] <= b): continue
            tot += p
            if t == (a, b): rhs[k] += p
            elif t in idx: rows.append(k); cols.append(idx[t]); vals.append(-p)
        rows.append(k); cols.append(k); vals.append(tot)
    M = sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
    x = spl.spsolve(M, rhs)
    return (a / N) * x[idx[(1, 0)]] + (b / N) * x[idx[(0, 1)]]
