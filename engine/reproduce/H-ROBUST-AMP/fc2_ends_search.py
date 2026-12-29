#!/usr/bin/env python3
"""FC-2: search small designs (separated limit) whose BOTH ends amplify: D_inf(0) > 0 and D_inf(1) > 0 (Code F, float)."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fc2_scan as S, fc2_core as C
eps = float(sys.argv[1]); Nmax = int(sys.argv[2])
rs = [float(x) for x in sys.argv[3].split(',')]
found = []
for hB in (10, 15, 20, 25):
    for nB in (5, 10, 15, 20, 25):
        for nF in (30, 45, 60, 75, 90):
            N = hB + 2 * nB + 1 + 2 * nF
            if N > Nmax: continue
            B = (hB, nB, 2, True, eps); F = (1, nF, 2, False, eps)
            for r in rs:
                d1 = C.limit_rho(B, F, 'blade', 'blade', r, 1.0, chunk=S.cf) - S.kn_float(N, r, 1.0)
                if d1 <= 0: continue
                d0 = C.limit_rho(B, F, 'blade', 'blade', r, 0.0, chunk=S.cf) - S.kn_float(N, r, 0.0)
                if d0 > 0: found.append((N, hB, nB, nF, r, d0, d1))
found.sort()
for f in found[:15]: print(json.dumps(f))
print("n_found", len(found))
