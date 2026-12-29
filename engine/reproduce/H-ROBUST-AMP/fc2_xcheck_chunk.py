#!/usr/bin/env python3
"""FC-2 cross-check: Code F (float, fc2_chunkf) vs exact Fraction chunk solver (fc2_core.chunk_exact) on small embedded chunks."""
import sys, os
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import fc2_core as C, fc2_chunkf as CF
mx = 0; n = 0
for (h, nb, cl, eps) in [(1, 3, False, Fr(1, 10)), (3, 3, True, Fr(1, 20)), (2, 4, False, Fr(1, 7)), (4, 2, True, Fr(1, 3))]:
    for r in [Fr(11, 10), Fr(10, 11), Fr(3, 2)]:
        for lam in [Fr(0), Fr(1, 3), Fr(1, 2), Fr(1)]:
            for (nbg, fbg) in [(0, 1), (7, 1), (5, r)]:
                e = C.chunk_exact(h, nb, 2, cl, eps, r, lam, nbg, fbg)
                f = CF.chunk_float(h, nb, cl, eps, r, lam, nbg, fbg)
                d = max(abs(float(e[i]) - f[i]) for i in range(5)); mx = max(mx, d); n += 1
print("cases", n, "max abs diff", mx)
