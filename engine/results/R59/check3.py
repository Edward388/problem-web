#!/usr/bin/env python3
"""Third check of a box certificate (window 6, H-DOWNSET-LATTICE balls, 2026-12-28): a different search path from
balls.c and recheck/verify_box.py. Exact cover of W = prod [0,L_i) by pairwise disjoint translates of B(d,t,k,0)
(disjointness also outside W). Branch cell = uncovered W cell with the fewest options, ties broken by the LAST such
cell; options tried in reverse order. Usage: check3.py d t k L1,..,Ld [root_branch]"""
import sys, itertools
d, t, k = map(int, sys.argv[1:4]); L = list(map(int, sys.argv[4].split(',')))
B = [x for x in itertools.product(range(k + 1), repeat=d) if sum(1 for v in x if v) <= t]
W = list(itertools.product(*[range(l) for l in L])); Wi = {c: i for i, c in enumerate(W)}
ids = dict(Wi)
def cid(p):
    if p not in ids: ids[p] = len(ids)
    return ids[p]
T = sorted({tuple(c[i] - b[i] for i in range(d)) for c in W for b in B})
masks = []
for tr in T:
    m = 0
    for b in B: m |= 1 << cid(tuple(tr[i] + b[i] for i in range(d)))
    masks.append(m)
nW = len(W); full = (1 << nW) - 1
opts = [[m for m in masks if m >> c & 1][::-1] for c in range(nW)]
nodes = 0
def dfs(occ):
    global nodes
    nodes += 1
    if occ & full == full: return True
    best = None
    for c in range(nW):
        if occ >> c & 1: continue
        l = [m for m in opts[c] if not m & occ]
        if best is None or len(l) <= len(best):
            best = l
            if not l: return False
    return any(dfs(occ | m) for m in best)
fb = int(sys.argv[5]) if len(sys.argv) > 5 else None
if fb is None:
    r = dfs(0)
else:
    # root branch only (the union over all root branches is the full search); prints the root branching size
    best = None
    for c in range(nW):
        l = opts[c]
        if best is None or len(l) <= len(best): best = l
    print("ROOT_BRANCHES", len(best))
    r = fb < len(best) and dfs(best[fb])
print("BALL", d, t, k, "size", len(B), "box", L, "RESULT", "covered" if r else "impossible", "nodes", nodes)
