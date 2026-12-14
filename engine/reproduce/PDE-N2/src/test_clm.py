import numpy as np, sys
from ladder import *
N = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
g = Grid(N, 100.0)
for beta in [0.6, 1.0, 2.0, 3.5]:
    W = clm_exact(g, beta)
    r = np.exp(g.xi / beta); phi = np.pi / (2 * beta)
    Hex = 2 * (1 + r * np.cos(phi)) / (1 + 2 * r * np.cos(phi) + r * r)
    HW = g.Hil(W)
    R = residual(g, W, 0.0, beta)[0]
    print(beta, 'Herr', np.abs(HW - Hex).max(), 'res', np.abs(R).max(), 'k', kexp(g, W, 0, beta), 1 / beta)
