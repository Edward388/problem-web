#!/usr/bin/env python3
"""Second, independent check of a box non-tiling certificate (window 6 recheck). Pure Python, bitmask placements.
Usage: verify_box.py "x1,..,xd;x1,..,xd;..." L1,..,Ld [first_branch]
Claim checked: no family of pairwise disjoint translates t + D (t in Z^d) covers every cell of W = prod [0, L_i)
exactly once. Exhaustive: pick the uncovered cell of W with fewest compatible placements, branch over all of them.
If first_branch is given, only that branch (index into the root cell's placement list) is searched, so the proof can be
split over several runs of at most 30 s; the union of all branches is the full search.
Prints RESULT covered / RESULT impossible, and node count."""
import sys, itertools
D = [tuple(map(int, s.split(','))) for s in sys.argv[1].split(';')]
L = list(map(int, sys.argv[2].split(',')))
d = len(L)
W = list(itertools.product(*[range(l) for l in L]))
Wset = set(W)
# all translates meeting W
T = set()
for c in W:
    for x in D:
        T.add(tuple(c[i] - x[i] for i in range(d)))
cells = {}
def cid(p):
    if p not in cells: cells[p] = len(cells)
    return cells[p]
for c in W: cid(c)
plc = []
for t in sorted(T):
    m = 0
    for x in D:
        m |= 1 << cid(tuple(t[i] + x[i] for i in range(d)))
    plc.append(m)
nW = len(W)
Wmask = (1 << nW) - 1
by_cell = [[m for m in plc if (m >> k) & 1] for k in range(nW)]
import os
# optional: ORDER=rev picks the first uncovered cell in reverse lexicographic order (no MRV), a different search path
ORDER = list(range(nW))[::-1] if os.environ.get('ORDER') == 'rev' else None
nodes = 0
def dfs(occ, restrict=None):
    global nodes
    nodes += 1
    if occ & Wmask == Wmask: return True
    best = None; bl = None
    for k in (ORDER if ORDER else range(nW)):
        if (occ >> k) & 1: continue
        lst = [m for m in by_cell[k] if not (m & occ)]
        if ORDER:
            best, bl = k, lst
            break
        if best is None or len(lst) < len(bl):
            best, bl = k, lst
            if not lst: return False
    if restrict is not None: bl = [bl[restrict]] if restrict < len(bl) else []
    for m in bl:
        if dfs(occ | m): return True
    return False
fb = int(sys.argv[3]) if len(sys.argv) > 3 else None
if fb is not None:
    # report root branching size too
    pass
r = dfs(0, fb)
print("RESULT", "covered" if r else "impossible", "nodes", nodes, "placements", len(plc), "branch", fb)
