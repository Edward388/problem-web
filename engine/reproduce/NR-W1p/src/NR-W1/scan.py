#!/usr/bin/env python3
"""Scan duals of parallel extensions of uniform matroids for log-concavity failures of the
Whitney numbers of the second kind, and record the POSITION of every failure relative to the rank."""
import sys, itertools
from whitney import whitney, lc_failures

sizes = [int(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1 else "1,2,3,5,8,13,21,26,34".split(','))]
kmax  = int(sys.argv[2]) if len(sys.argv) > 2 else 6
tot = 0; fam_fail = 0; worst = None
minratio_pos = None
for k in range(3, kmax+1):
    for a in itertools.combinations_with_replacement(sizes, k):
        if sum(a) > 140: continue
        for m in range(1, k):
            tot += 1
            W, r = whitney(a, m)
            F = lc_failures(W, r)
            if F:
                fam_fail += 1
                lo, hi = min(F), max(F)
                print("FAIL a=%s m=%d r=%d  failures at i=%s  (i/r in [%.3f,%.3f])" %
                      (a, m, r, F if len(F) <= 8 else "%d..%d (%d)" % (lo, hi, len(F)), lo/r, hi/r))
                if minratio_pos is None or lo/r < minratio_pos[0]:
                    minratio_pos = (lo/r, a, m, r, lo)
print("families scanned: %d, with at least one LC failure: %d" % (tot, fam_fail))
print("lowest failure position seen (i/r, a, m, r, i):", minratio_pos)
