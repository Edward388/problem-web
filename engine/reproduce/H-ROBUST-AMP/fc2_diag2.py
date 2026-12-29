#!/usr/bin/env python3
"""FC-2: chunk amplification ratios at pure ends over a parameter grid (Code F)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fc2_scan as S, fc2_chunkf as CF
r = float(sys.argv[1]); which = sys.argv[2]
if which == 'F':
    for n in (30, 60, 120):
        for eps in (1e-3, 1e-4, 1e-5, 1e-6):
            phi = CF.chunk_float(1, n, False, eps, r, 0.0)
            print('F n', n, 'eps', eps, 'dB ratio %.4f' % (phi[0] / S.kn_float(1 + 2 * n, r, 0.0)), 'resid %.1e' % phi[5], flush=True)
else:
    for (h, n) in ((10, 25), (20, 25), (30, 30), (10, 50)):
        for eps in (1e-3, 1e-4, 1e-5, 1e-6):
            phi = CF.chunk_float(h, n, True, eps, r, 1.0)
            print('B h', h, 'n', n, 'eps', eps, 'Bd ratio %.4f' % (phi[0] / S.kn_float(h + 2 * n, r, 1.0)), 'resid %.1e' % phi[5], flush=True)
