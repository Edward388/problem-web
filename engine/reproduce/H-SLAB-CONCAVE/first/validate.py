import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scipy.special import iv
import bodies, femA, fdB
f = lambda u: np.maximum(u, 0); fp = lambda u: np.ones_like(u)
b = bodies.disc()
for Phi in [0.5, 2.5, 5.0]:
    phi = Phi/b.L; ex = 2*iv(1, phi)/(phi*iv(0, phi))
    for k in [12, 24]:
        h = b.L/(k*max(1, Phi)); t = time.time()
        A = femA.Solver(b, h).solve(f, fp, phi); B = fdB.Solver(b, h).solve(f, fp, phi)
        print(Phi, k, 'exact', ex, 'A err', A-ex, 'B err', B-ex, 'time', round(time.time()-t, 2), flush=True)
