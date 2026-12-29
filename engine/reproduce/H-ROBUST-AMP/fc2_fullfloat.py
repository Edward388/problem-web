#!/usr/bin/env python3
"""Code F0 (FC-2): float full-state solver (all 2^N mutant sets), numpy dense solve; lambda-mixed Bd/dB, uniform start.
Independent of graph_full.py (written separately, same model). W: list of dicts with float weights."""
import numpy as np
def fixation_uniform_float(W, r, lam):
    N = len(W); full = (1 << N) - 1; n = full - 1
    deg = [sum(W[u].values()) for u in range(N)]
    A = np.zeros((n, n)); b = np.zeros(n)
    for S in range(1, full):
        k = S - 1
        fit = [r if (S >> x) & 1 else 1.0 for x in range(N)]; F = sum(fit)
        def go(T, p):
            if T == S or p == 0: return
            A[k, k] += p
            if T == full: b[k] += p
            elif T != 0: A[k, T - 1] -= p
        for u in range(N):
            mu = (S >> u) & 1
            for v, w in W[u].items():
                T = (S | (1 << v)) if mu else (S & ~(1 << v))
                go(T, lam * fit[u] / F * w / deg[u])
        for v in range(N):
            tot = sum(fit[u] * w for u, w in W[v].items())
            for u, w in W[v].items():
                mu = (S >> u) & 1
                T = (S | (1 << v)) if mu else (S & ~(1 << v))
                go(T, (1 - lam) / N * fit[u] * w / tot)
    x = np.linalg.solve(A, b)
    return sum(x[(1 << v) - 1] for v in range(N)) / N
