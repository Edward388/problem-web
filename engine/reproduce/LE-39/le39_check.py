#!/usr/bin/env python3
"""LE-39 check: zero modes of the uniform nearest-neighbour hopping matrix on honeycomb clusters and tori
versus the equality zeta = N - 2 N_db (Weik et al., Phys. Rev. B 94, 064204 (2016), Eq. (2)).

G bipartite with biadjacency matrix B (rows: sublattice A, columns: sublattice B).
H = [[0, B], [B^T, 0]], so rank H = 2 rank B and zeta = N - 2 rank B.
N_db = maximum matching nu (augmenting paths). Always rank B <= nu (term rank), so zeta >= N - 2 N_db.
Every reported failure uses the exact rank over Q (Fractions). A 'no failure' verdict uses the rank
mod p = 2^61 - 1; this is rigorous in that direction (rank mod p <= rank over Q <= nu, so rank mod p = nu
forces rank over Q = nu). Python 3 standard library only.
"""
import sys
from fractions import Fraction

P = (1 << 61) - 1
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

def rank_p(M):
    M = [[x % P for x in r] for r in M]
    n = len(M); m = len(M[0]) if M else 0; r = 0
    for c in range(m):
        p = next((i for i in range(r, n) if M[i][c]), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = pow(M[r][c], P - 2, P)
        for i in range(r + 1, n):
            if M[i][c]:
                f = M[i][c] * inv % P
                M[i] = [(a - f * b) % P for a, b in zip(M[i], M[r])]
        r += 1
        if r == n:
            break
    return r

def analyse(A, B, nbrs, exact):
    """A, B: lists of sites; nbrs(a) -> neighbours of a in B. Returns (N, nu, zeta)."""
    bi = {v: i for i, v in enumerate(B)}
    adj = {a: [w for w in nbrs(a) if w in bi] for a in A}
    mate = {}
    def aug(u, seen):
        for w in adj[u]:
            if w in seen:
                continue
            seen.add(w)
            if w not in mate or aug(mate[w], seen):
                mate[w] = u
                return True
        return False
    nu = sum(1 for a in A if aug(a, set()))
    N = len(A) + len(B)
    if not A or not B:
        return N, nu, N
    M = [[0] * len(B) for _ in A]
    for i, a in enumerate(A):
        for w in adj[a]:
            M[i][bi[w]] = 1
    r = rank_q(M) if exact else rank_p(M)
    return N, nu, N - 2 * r

# Honeycomb lattice as a brick wall: sites (x, y); bonds (x,y)-(x+1,y), and (x,y)-(x,y+1) iff x+y even.
# Sublattice A: x+y even.
def hc_nbrs(v):
    x, y = v
    yield (x - 1, y); yield (x + 1, y)
    yield (x, y + 1) if (x + y) % 2 == 0 else (x, y - 1)

def cluster(S, exact=True):
    S = set(S)
    A = sorted(v for v in S if (v[0] + v[1]) % 2 == 0)
    B = sorted(v for v in S if (v[0] + v[1]) % 2 == 1)
    return analyse(A, B, lambda a: [w for w in hc_nbrs(a) if w in S], exact)

def hexagon(x, y):  # x+y even: lower-left corner
    return [(x, y), (x + 1, y), (x + 2, y), (x, y + 1), (x + 1, y + 1), (x + 2, y + 1)]

print("== 1. Smallest counterexample: phenalenyl (13 sites, three hexagons around one site) minus its central site")
h1, h2, h3 = set(hexagon(0, 0)), set(hexagon(2, 0)), set(hexagon(1, 1))
centre = h1 & h2 & h3
phen = h1 | h2 | h3
check(len(centre) == 1 and len(phen) == 13, "phenalenyl has 13 sites and one site common to its three hexagons")
C12 = phen - centre
deg = sorted(sum(1 for w in hc_nbrs(v) if w in C12) for v in C12)
check(deg == [2] * 12, "the 12 remaining sites induce a 12-cycle (all degrees 2)")
N, nu, z = cluster(phen)
check((N, nu, z) == (13, 6, 1), f"control, phenalenyl: N = {N}, N_db = {nu}, N - 2 N_db = {N - 2 * nu}, zeta = {z} (equality holds)")
N, nu, z = cluster(C12)
check((N, nu, z) == (12, 6, 2), f"one-vacancy cluster: N = {N}, N_db = {nu}, N - 2 N_db = {N - 2 * nu}, zeta = {z} (exact rank over Q): Eq. (2) fails")

print("== 2. Exhaustive: all connected induced honeycomb clusters (fixed site animals) with n <= NMAX sites")
nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 13
def norm(S):
    mx = min(x for x, y in S); my = min(y for x, y in S)
    if (mx + my) % 2:
        mx -= 1
    return frozenset((x - mx, y - my) for x, y in S)
level = {norm({(0, 0)})}
expected = {1: 1, 2: 3, 3: 6, 4: 14, 5: 36, 6: 94, 7: 250, 8: 675, 9: 1838, 10: 5053, 11: 14016, 12: 39169, 13: 110194}
first_fail = None
for n in range(1, nmax + 1):
    if n > 1:
        nxt = set()
        for S in level:
            for v in S:
                for w in hc_nbrs(v):
                    if w not in S:
                        nxt.add(norm(S | {w}))
        level = nxt
    bad = []
    for S in level:
        N, nu, z = cluster(S, exact=False)
        if z != N - 2 * nu:
            N, nu, z = cluster(S, exact=True)
            if z != N - 2 * nu:
                bad.append(S)
    is_c12 = all(len(S) == 12 and sorted(sum(1 for w in hc_nbrs(v) if w in S) for v in S) == [2] * 12 for S in bad)
    print(f"     n = {n}: fixed site animals {len(level)}, failures {len(bad)}" + (" (all are 12-cycles)" if bad and is_c12 else ""))
    if n in expected:
        check(len(level) == expected[n], f"n = {n}: animal count {len(level)} agrees with the two independent enumerations")
    if bad and first_fail is None:
        first_fail = (n, len(bad), is_c12)
check(first_fail == (12, 2, True), "smallest failing cluster size is 12; the only failures there are the two orientations of the 12-cycle")

print("== 3. Pristine honeycomb tori, m x m unit cells (A_ij ~ B_ij, B_{i-1,j}, B_{i,j-1}), exact rank over Q")
def torus(m, vacA=(), vacB=(), exact=True):
    A = [(i, j) for i in range(m) for j in range(m) if (i, j) not in vacA]
    B = [(i, j) for i in range(m) for j in range(m) if (i, j) not in vacB]
    def nb(a):
        i, j = a
        return [(i, j), ((i - 1) % m, j), (i, (j - 1) % m)]
    Bset = set(B)
    return analyse(A, B, lambda a: [w for w in nb(a) if w in Bset], exact)
for m in range(2, 10):
    N, nu, z = torus(m)
    want = 4 if m % 3 == 0 else 0
    check(N - 2 * nu == 0 and z == want, f"torus {m}x{m}: N = {N}, N - 2 N_db = {N - 2 * nu}, zeta = {z}" + (" : Eq. (2) fails" if z else ""))

print("== 4. Tori with balanced vacancies (two per sublattice), 3 not dividing m, exact rank over Q")
examples = [
    (4, [(0, 0), (0, 2)], [(1, 2), (3, 1)]),
    (4, [(0, 0), (3, 3)], [(2, 1), (2, 2)]),
    (5, [(3, 2), (3, 3)], [(0, 3), (2, 4)]),
    (7, [(4, 2), (6, 3)], [(0, 6), (2, 6)]),
]
for m, vA, vB in examples:
    N, nu, z = torus(m, set(vA), set(vB))
    check(N - 2 * nu == 0 and z == 2, f"torus {m}x{m}, vacancies A {vA}, B {vB}: N = {N}, N_db = {nu}, N - 2 N_db = 0, zeta = {z}: Eq. (2) fails")

print("== 5. Sanity: benzenoids (hole-free unions of hexagons) up to 7 hexagons (edge set = union of the hexagons), where the cited theorem applies")
hmax = 7
def hnb(c):
    x, y = c
    return [(x - 2, y), (x + 2, y), (x - 1, y - 1), (x + 1, y - 1), (x - 1, y + 1), (x + 1, y + 1)]
def hnorm(S):
    mx = min(x for x, y in S); my = min(y for x, y in S)
    if (mx + my) % 2:
        mx -= 1
    return frozenset((x - mx, y - my) for x, y in S)
lev = {hnorm({(0, 0)})}
bexp = {1: 1, 2: 3, 3: 11, 4: 44, 5: 186, 6: 813, 7: 3640}
for h in range(1, hmax + 1):
    if h > 1:
        nxt = set()
        for S in lev:
            for c in S:
                for d in hnb(c):
                    if d not in S:
                        nxt.add(hnorm(S | {d}))
        lev = nxt
    nb = nf = 0
    for S in lev:
        edges = set()
        for c in S:
            a = hexagon(*c)
            for u, w in ((a[0], a[1]), (a[1], a[2]), (a[3], a[4]), (a[4], a[5]), (a[0], a[3]), (a[2], a[5])):
                edges.add(frozenset((u, w)))
        sites = set(v for e in edges for v in e)
        if len(edges) - len(sites) + 1 - h != 0:
            continue  # independent cycles beyond the h hexagons: the polyhex has a hole
        nb += 1
        eset = edges
        A = sorted(v for v in sites if (v[0] + v[1]) % 2 == 0)
        B = sorted(v for v in sites if (v[0] + v[1]) % 2 == 1)
        N, nu, z = analyse(A, B, lambda a: [w for w in hc_nbrs(a) if frozenset((a, w)) in eset], False)
        if z != N - 2 * nu:
            nf += 1
    check(nb == bexp[h] and nf == 0, f"h = {h}: {nb} fixed benzenoids, zeta = N - 2 N_db for all of them")

print("ALL PASS" if fails == 0 else f"{fails} FAILED")
