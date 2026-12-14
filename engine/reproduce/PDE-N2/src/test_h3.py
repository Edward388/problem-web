import numpy as np
from ladder import Grid
g = Grid(2048, 100.0)
x = np.exp(g.xi)
W = (4*x**3 - 4*x)/(1 + x*x)**4 + 4*x/(1 + x*x)**2
Hex = (x**4 - 6*x*x + 1)/(1 + x*x)**4 + 2*(x*x - 1)/(1 + x*x)**2
print('k=3 test: max|H err| =', np.abs(g.Hil(W) - Hex).max())
