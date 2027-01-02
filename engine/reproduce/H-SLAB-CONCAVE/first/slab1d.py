"""1-D slab flux Q_f(x) (phi = 1) by quadrature in the centre value c (window 6, r88 SLAB2).
x(c) = int_c^1 du / sqrt(2 (G(u) - G(c))), Q(c) = sqrt(2 (G(1) - G(c))). Substitution u = c + (1-c) t^2 removes the
endpoint singularity. Dead core (c = 0 reached at finite x*): Q = sqrt(2 G(1)) for x >= x*.
eta_slab(Phi) = Q(Phi)/Phi."""
import numpy as np
from scipy.optimize import brentq
xg, wg = np.polynomial.legendre.leggauss(48)
def intf(f, a, b, P=24):
    a = np.asarray(a, float)[..., None]; b = np.asarray(b, float)[..., None]; tot = 0
    for p in range(P):
        lo = a+(b-a)*p/P; hi = a+(b-a)*(p+1)/P
        tot = tot+((hi-lo)/2*(wg*f((hi+lo)/2+(hi-lo)/2*xg))).sum(-1)
    return tot
tp, tw = np.polynomial.legendre.leggauss(32)
NP = 24
Tn = np.concatenate([(k+(tp+1)/2)/NP for k in range(NP)]); TW = np.concatenate([tw/2/NP]*NP)
def xQ(f, c):
    u = c+(1-c)*Tn*Tn
    d = intf(f, np.full_like(u, c), u)
    x = np.sum(TW*2*(1-c)*Tn/np.sqrt(2*d))
    return x, float(np.sqrt(2*intf(f, c, 1.0)))
class Slab:
    def __init__(self, f, deadcore=False):
        """deadcore=True only for laws with int_0 du/sqrt(G(u)) < inf (u^m, m < 1); otherwise x* = inf."""
        self.f = f; self.G1 = float(intf(f, 0.0, 1.0))
        self.xstar = xQ(f, 0.0)[0] if deadcore else np.inf
    def Q(self, x):
        if x >= self.xstar: return np.sqrt(2*self.G1)
        g = lambda lc: xQ(self.f, np.exp(lc))[0]-x   # c = exp(lc); x decreasing in c
        lo = -1.0
        while g(lo) < 0: lo *= 2
        lc = brentq(g, lo, np.log(1-1e-5), xtol=1e-14, rtol=1e-14)
        return xQ(self.f, np.exp(lc))[1]
    def eta(self, Phi): return self.Q(Phi)/Phi
