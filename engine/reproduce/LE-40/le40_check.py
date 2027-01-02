#!/usr/bin/env python3
"""LE-40 check: the counting rule eta = 2 alpha - N (de Oteyza and Frederiksen, arXiv:2206.12981v1,
Sec. 3.2, Eq. (18)) for the nullity eta of the nearest-neighbour tight-binding (adjacency) matrix.

alpha = independence number (maximum set of mutually non-adjacent sites), N = number of sites.
Exact rank over Q (Fractions) for every value printed; alpha by exhaustive search or branching.
Python 3 standard library only.
"""
import itertools
from fractions import Fraction

fails = 0
def check(ok, msg):
    global fails
    print(("PASS " if ok else "FAIL ") + msg)
    if not ok:
        fails += 1

def rank_q(M):
    M = [[Fraction(x) for x in r] for r in M]
    n = len(M); m = len(M[0]) if M else 0; r = 0
    for c in range(m):
        p = next((i for i in range(r, n) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        for i in range(r + 1, n):
            if M[i][c] != 0:
                f = M[i][c] / M[r][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
        if r == n:
            break
    return r

def nullity(n, edges):
    M = [[0] * n for _ in range(n)]
    for u, v in edges:
        M[u][v] = M[v][u] = 1
    return n - rank_q(M)

def alpha(n, edges):
    nb = [set() for _ in range(n)]
    for u, v in edges:
        nb[u].add(v); nb[v].add(u)
    def best(cand):
        if not cand:
            return 0
        v = min(cand)
        rest = cand - {v}
        return max(best(rest), 1 + best(rest - nb[v]))  # without v / with v
    return best(frozenset(range(n)))

def cycle(n):
    return [(i, (i + 1) % n) for i in range(n)]

print("== 1. Rings C_N (annulenes), 3 <= N <= 13")
holds = []
for n in range(3, 14):
    e = cycle(n); z = nullity(n, e); a = alpha(n, e)
    want_z = 2 if n % 4 == 0 else 0
    ok = z == want_z and a == n // 2
    check(ok, f"C{n}: alpha = {a}, 2 alpha - N = {2 * a - n}, eta = {z}" + ("" if z == 2 * a - n else "  -> Eq. (18) fails"))
    if z == 2 * a - n:
        holds.append(n)
check(holds == [6, 10], f"Eq. (18) holds only for N in {holds} in this range; C4, C8, C12 have eta = 2 but 2 alpha - N = 0; odd rings give a negative right side")

print("== 2. All labelled bipartite graphs on N <= 6 vertices: smallest counterexample")
first = None; counts = {}
for n in range(1, 7):
    pairs = list(itertools.combinations(range(n), 2))
    nbip = nbad = 0; bad_example = None
    for mask in range(1 << len(pairs)):
        e = [pairs[k] for k in range(len(pairs)) if mask >> k & 1]
        col = [-1] * n; bip = True
        adj = [[] for _ in range(n)]
        for u, v in e:
            adj[u].append(v); adj[v].append(u)
        for s in range(n):
            if col[s] >= 0:
                continue
            col[s] = 0; st = [s]
            while st and bip:
                u = st.pop()
                for w in adj[u]:
                    if col[w] < 0:
                        col[w] = 1 - col[u]; st.append(w)
                    elif col[w] == col[u]:
                        bip = False
        if not bip:
            continue
        nbip += 1
        z = nullity(n, e); a = alpha(n, e)
        if z < 2 * a - n:
            check(False, f"inequality eta >= 2 alpha - N violated: N = {n}, edges {e}")
        if z != 2 * a - n:
            nbad += 1
            if bad_example is None:
                bad_example = e
    counts[n] = (nbip, nbad)
    print(f"     N = {n}: labelled bipartite graphs {nbip}, failures of Eq. (18) {nbad}" + (f", e.g. edges {bad_example}" if bad_example else ""))
    if nbad and first is None:
        first = (n, nbad)
check([counts[n][0] for n in range(1, 7)] == [1, 2, 7, 41, 376, 5177], "bipartite graph counts 1, 2, 7, 41, 376, 5177")
check(first == (4, 3), "smallest bipartite counterexample has N = 4: the 4-cycle K_{2,2} (its 3 labellings), eta = 2, 2 alpha - N = 0")
check(all(counts[n][1] == 0 for n in range(1, 4)), "no counterexample with N <= 3 among bipartite graphs")

print("== 3. Carbon-type examples")
# honeycomb cluster: phenalenyl minus its central site = induced 12-cycle (see LE-39)
e = cycle(12); z = nullity(12, e); a = alpha(12, e)
check((z, 2 * a - 12) == (2, 0), f"one-vacancy honeycomb cluster (induced 12-cycle): eta = {z}, 2 alpha - N = {2 * a - 12}  -> Eq. (18) fails")
# C20 fullerene = dodecahedron graph: outer 5-cycle, spokes to a 10-cycle, inner 5-cycle
dod = [(i, (i + 1) % 5) for i in range(5)]
dod += [(i, 5 + 2 * i) for i in range(5)]
dod += [(5 + j, 5 + (j + 1) % 10) for j in range(10)]
dod += [(6 + 2 * i, 15 + i) for i in range(5)]
dod += [(15 + i, 15 + (i + 1) % 5) for i in range(5)]
deg = [0] * 20
for u, v in dod:
    deg[u] += 1; deg[v] += 1
check(len(dod) == 30 and deg == [3] * 20, "dodecahedron graph: 20 vertices, 30 edges, 3-regular")
z = nullity(20, dod); a = alpha(20, dod)
check((z, a) == (4, 8), f"C20 fullerene: alpha = {a}, 2 alpha - N = {2 * a - 20}, eta = {z}  -> Eq. (18) fails")
# a benzenoid where the rule is true: naphthalene
naph = cycle(6) + [(0, 6), (6, 7), (7, 8), (8, 9), (9, 1)]
z = nullity(10, naph); a = alpha(10, naph)
check(z == 2 * a - 10 == 0, f"control, naphthalene: eta = {z} = 2 alpha - N = {2 * a - 10}")

print("ALL PASS" if fails == 0 else f"{fails} FAILED")
