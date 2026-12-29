#!/usr/bin/env python3
"""Code B (r70 H-ROBUST-AMP), written independently of Code A: unlumped exact solver over all 2^N mutant sets for an
arbitrary weighted undirected graph (no self-loops), lambda-mixed Bd/dB, uniform initialisation. Dense Gauss-Jordan
with partial (first nonzero) pivoting over Fraction, or over (value, derivative) pairs for weak selection.
Also: enumeration of connected simple graphs up to isomorphism (N <= 6) by vertex extension + canonical form."""
from fractions import Fraction as Fr
from itertools import permutations, combinations

def step_probs(W, S, r, lam):
    """W: list of dicts (neighbour -> weight). S: bitmask of mutants. Returns dict newS -> probability (S excluded)."""
    N = len(W)
    fit = [r if (S >> v) & 1 else 1 for v in range(N)]
    F = sum(fit)
    res = {}
    def add(T, p):
        if T != S: res[T] = res.get(T, 0) + p
    for u in range(N):                      # Bd
        du = sum(W[u].values())
        for v, w in W[u].items():
            p = lam * fit[u] / F * Fr(w) / du
            mu = (S >> u) & 1
            T = (S | (1 << v)) if mu else (S & ~(1 << v))
            add(T, p)
    for v in range(N):                      # dB
        tot = sum(fit[u] * W[v][u] for u in W[v])
        for u, w in W[v].items():
            p = (1 - lam) * Fr(1, N) * (fit[u] * w) / tot
            mu = (S >> u) & 1
            T = (S | (1 << v)) if mu else (S & ~(1 << v))
            add(T, p)
    return res

def fixation_uniform(W, r, lam):
    N = len(W); full = (1 << N) - 1
    states = list(range(1, full))
    pos = {s: k for k, s in enumerate(states)}
    n = len(states)
    A = [[0] * (n + 1) for _ in range(n)]
    for s in states:
        k = pos[s]
        for T, p in step_probs(W, s, r, lam).items():
            A[k][k] = A[k][k] + p
            if T == full: A[k][n] = A[k][n] + p
            elif T != 0: A[k][pos[T]] = A[k][pos[T]] - p
    # Gauss-Jordan
    for c in range(n):
        piv = next(i for i in range(c, n) if not _z(A[i][c]))
        if piv != c: A[c], A[piv] = A[piv], A[c]
        pv = A[c][c]
        rowc = [x / pv for x in A[c]]; A[c] = rowc
        nzc = [j for j in range(c + 1, n + 1) if not _z(rowc[j])]
        for i in range(n):
            if i != c and not _z(A[i][c]):
                f = A[i][c]; Ai = A[i]
                for j in nzc: Ai[j] = Ai[j] - f * rowc[j]
                Ai[c] = 0
    phi = {s: A[pos[s]][n] for s in states}
    return sum(phi[1 << v] for v in range(N)) / N

def _z(x):
    return (x.v == 0 and x.d == 0) if hasattr(x, "v") else x == 0

def simple_graph(N, edges):
    W = [dict() for _ in range(N)]
    for u, v in edges: W[u][v] = 1; W[v][u] = 1
    return W

def complete_bipartite(a, b):
    return simple_graph(a + b, [(i, a + j) for i in range(a) for j in range(b)])

def canon(N, edges):
    best = None
    for p in permutations(range(N)):
        key = tuple(sorted(tuple(sorted((p[u], p[v]))) for u, v in edges))
        if best is None or key < best: best = key
    return best

def connected(N, edges):
    adj = {v: set() for v in range(N)}
    for u, v in edges: adj[u].add(v); adj[v].add(u)
    seen = {0}; st = [0]
    while st:
        x = st.pop()
        for y in adj[x]:
            if y not in seen: seen.add(y); st.append(y)
    return len(seen) == N

def all_graphs(Nmax):
    """all graphs (not only connected) up to iso, by adding a vertex with every neighbour set; returns dict N -> list."""
    layer = {1: [()]}
    for N in range(2, Nmax + 1):
        seen = set(); out = []
        for g in layer[N - 1]:
            for k in range(N):
                for nb in combinations(range(N - 1), k):
                    e = list(g) + [(x, N - 1) for x in nb]
                    c = canon(N, e)
                    if c not in seen: seen.add(c); out.append(c)
        layer[N] = out
    return layer
