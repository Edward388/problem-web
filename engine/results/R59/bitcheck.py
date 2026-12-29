#!/usr/bin/env python3
"""Second, separate implementation (bitmask DFS, fixed cell order, no Algorithm X) of the same local-cover test.
Usage: bitcheck.py n t k supp_p  -- window {-1,0,1}^n with support <= p; origin translate fixed up to S_n."""
import sys, itertools
n, t, k, p = map(int, sys.argv[1:5])
B = [x for x in itertools.product(range(k+1), repeat=n) if sum(1 for v in x if v) <= t]
W = [x for x in itertools.product((-1,0,1), repeat=n) if sum(1 for v in x if v) <= p]
W.sort(key=lambda x: (sum(1 for v in x if v), x))
T = {tuple(w[i]-b[i] for i in range(n)) for w in W for b in B}
cells = {}
def idx(c):
    if c not in cells: cells[c] = len(cells)
    return cells[c]
for w in W: idx(w)
rowmask = {tt: sum(1 << idx(tuple(tt[i]+b[i] for i in range(n))) for b in B) for tt in T}
Wbits = [1 << cells[w] for w in W]
by_cell = [[m for tt, m in rowmask.items() if m & wb] for wb in Wbits]
nodes = 0
MRV = len(sys.argv) > 6 and sys.argv[6] == 'mrv'
def dfs(occ, start):
    global nodes
    nodes += 1
    if MRV:
        best = None; bc = None
        for j in range(len(W)):
            if occ & Wbits[j]: continue
            c = [m for m in by_cell[j] if not (m & occ)]
            if best is None or len(c) < len(bc):
                best, bc = j, c
                if not c: break
        if best is None: return True
        for m in bc:
            if dfs(occ | m, 0): return True
        return False
    i = start
    while i < len(W) and occ & Wbits[i]: i += 1
    if i == len(W): return True
    for m in by_cell[i]:
        if not (m & occ):
            if dfs(occ | m, i + 1): return True
    return False
sys.setrecursionlimit(10000)
reps = sorted({tuple(sorted(b)) for b in B})
ok = False
only = int(sys.argv[5]) if len(sys.argv) > 5 else None
for ci, r in enumerate(reps):
    if only is not None and ci != only: continue
    tt = tuple(-v for v in r)
    found = dfs(rowmask[tt], 0)
    print('case origin-translate', tt, 'cover' if found else 'none')
    if found: ok = True; break
print('RESULT', 'COVERABLE' if ok else 'INFEASIBLE', 'nodes', nodes, '|W|', len(W), 'rows', len(rowmask))
