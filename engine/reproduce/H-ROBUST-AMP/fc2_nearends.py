#!/usr/bin/env python3
"""FC-2: D_inf near the ends (lambda = 1e-4 .. 1e-1 and 1 - same), design S331, blade-blade, Code F."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fc2_scan as S, fc2_core as C
B = (30, 30, 2, True, 1e-5); F = (1, 120, 2, False, 1e-5); N = 331; r = float(sys.argv[1])
for lam in (0.0, 1e-4, 1e-3, 1e-2, 0.03, 0.97, 0.99, 0.999, 0.9999, 1.0):
    print(json.dumps({"r": r, "lam": lam, "D": C.limit_rho(B, F, 'blade', 'blade', r, lam, chunk=S.cf) - S.kn_float(N, r, lam)}), flush=True)
