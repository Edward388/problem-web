#!/usr/bin/env python3
"""Third independent check: does a finite window W admit an exact local cover by translates of B?
Cells of W: exactly once. Cells outside W: at most once (secondary). Rows: translates t+B meeting W.
No local cover => B does not tile Z^n. Standard library only. Usage:
  tilecover.py n t k window_kind param [sym]
window_kind: 'supp' (x in {-1,0,1}^n with at most param nonzero coords), 'cube' ({-param..param}^n),
             'l1' (sum |x_i| <= param).
sym=1: fix the translate covering the origin up to S_n (one case per S_n-orbit of B)."""
import sys, itertools, time

def ball(n, t, k):
    return [x for x in itertools.product(range(k+1), repeat=n) if sum(1 for v in x if v) <= t]

def window(n, kind, p):
    if kind == 'supp':
        return [x for x in itertools.product((-1,0,1), repeat=n) if sum(1 for v in x if v) <= p]
    if kind == 'cube':
        return list(itertools.product(range(-p, p+1), repeat=n))
    if kind == 'l1':
        return [x for x in itertools.product(range(-p, p+1), repeat=n) if sum(abs(v) for v in x) <= p]
    raise SystemExit('bad kind')

def add(a, b): return tuple(u+v for u, v in zip(a, b))
def sub(a, b): return tuple(u-v for u, v in zip(a, b))

class X:
    def __init__(self, primary, rows):
        self.primary = set(primary)
        self.Y = rows
        self.Xc = {}
        for r, cells in rows.items():
            for c in cells:
                self.Xc.setdefault(c, set()).add(r)
        for c in primary:
            self.Xc.setdefault(c, set())
        self.nodes = 0
    def select(self, r):
        cols = []
        for j in self.Y[r]:
            for i in self.Xc[j]:
                for k in self.Y[i]:
                    if k != j:
                        self.Xc[k].remove(i)
            cols.append(self.Xc.pop(j))
        return cols
    def deselect(self, r, cols):
        for j in reversed(self.Y[r]):
            self.Xc[j] = cols.pop()
            for i in self.Xc[j]:
                for k in self.Y[i]:
                    if k != j:
                        self.Xc[k].add(i)
    def solve(self, sol):
        self.nodes += 1
        best = None; bl = None
        for c in self.primary:
            if c in self.Xc:
                l = len(self.Xc[c])
                if bl is None or l < bl:
                    best, bl = c, l
                    if l == 0: break
        if best is None:
            return list(sol)
        if bl == 0:
            return None
        for r in list(self.Xc[best]):
            sol.append(r)
            cols = self.select(r)
            res = self.solve(sol)
            if res is not None: return res
            self.deselect(r, cols)
            sol.pop()
        return None

def main():
    n, t, k = map(int, sys.argv[1:4]); kind = sys.argv[4]; p = int(sys.argv[5])
    sym = len(sys.argv) > 6 and sys.argv[6] == '1'
    only_case = int(sys.argv[7]) if len(sys.argv) > 7 else None
    only_branch = int(sys.argv[8]) if len(sys.argv) > 8 else None
    sys.setrecursionlimit(100000)
    B = ball(n, t, k); W = window(n, kind, p); Wset = set(W)
    T = sorted({sub(w, b) for w in W for b in B})
    rows = {tt: [add(tt, b) for b in B] for tt in T}
    nsec = len({c for cs in rows.values() for c in cs} - Wset)
    print(f'B(n={n},t={t},k+={k},0): |B|={len(B)}  window {kind} {p}: |W|={len(W)}  rows={len(rows)}  secondary cells={nsec}')
    origin = tuple([0]*n)
    if sym:
        reps = sorted({tuple(sorted(b)) for b in B})
        cases = [sub(origin, b) for b in reps]
    else:
        cases = [None]
    t0 = time.time(); total = 0; found = None
    print(f'  cases (S_n-orbits of the translate covering the origin): {len(cases)}')
    for ci, case in enumerate(cases):
        if only_case is not None and ci != only_case: continue
        S = X(W, rows)
        sol = []
        if case is not None:
            sol.append(case); S.select(case)
        if only_branch is None:
            res = S.solve(sol)
        else:
            # split one level further: branch on the MRV primary column, run only one branch
            best = min((c for c in S.primary if c in S.Xc), key=lambda c: (len(S.Xc[c]), c))
            br = sorted(S.Xc[best])
            print(f'  split column {best}: {len(br)} branches; running branch {only_branch}')
            res = None
            if only_branch < len(br):
                r = br[only_branch]; sol.append(r); S.select(r); S.nodes += 1
                res = S.solve(sol)
        total += S.nodes
        print(f'  case {ci} origin-translate {case}: nodes={S.nodes} -> {"COVER FOUND" if res else "NO COVER"}')
        if res:
            found = res
            # independent verification of the cover
            seen = {}
            for tt in res:
                for b in B:
                    c = add(tt, b)
                    assert c not in seen, 'overlap'
                    seen[c] = tt
            assert all(w in seen for w in W), 'uncovered'
            print('  cover verified: disjoint translates, every window cell covered;', len(res), 'translates')
            break
    print(f'RESULT {"COVERABLE" if found else "INFEASIBLE"} total_nodes={total} time={time.time()-t0:.2f}s')

main()
