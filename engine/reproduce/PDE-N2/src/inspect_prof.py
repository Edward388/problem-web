import numpy as np, sys
from ladder import Grid, residual
f = sys.argv[1]; key = sys.argv[2]; a = float(sys.argv[3]); N = int(sys.argv[4]); L = float(sys.argv[5])
d = np.load(f); W = d['k' + key]; b = float(d['b' + key]); g = Grid(N, L)
HW = g.Hil(W)
print('beta', b, 'U1', g.U1(W), 'res', np.abs(residual(g, W, a, b)[0]).max())
for xi in [-70, -40, -20, -10, -5, -2, 0, 2, 5, 10, 20, 40, 70]:
    i = np.argmin(abs(g.xi - xi)); print('%6.1f W=% .3e HW=% .3e' % (g.xi[i], W[i], HW[i]))
# local slopes
lw = np.log(np.abs(W) + 1e-300)
for xi in [-60, -30, -10, 10, 30, 60]:
    i = np.argmin(abs(g.xi - xi)); print('slope at', xi, (lw[i + 1] - lw[i - 1]) / (2 * g.h))
print('sign changes', np.sum(np.diff(np.sign(W[np.abs(W) > 1e-14])) != 0))
