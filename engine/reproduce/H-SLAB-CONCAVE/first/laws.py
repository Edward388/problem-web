"""Rate laws for the H-SLAB-CONCAVE first case (window 6, r88 SLAB2). All satisfy f(0)=0, f(1)=1, nondecreasing.
W_theta(u) = (1-theta)*101u/(1+100u) + theta*Hill(u)/Hill(1), Hill(u) = u^32/(0.9^32+u^32); W1 = W_0.7 (the refuted-head law)."""
import numpy as np
A, NH = 0.9, 32
H1 = 1.0/(A**NH + 1.0)
def W(theta):
    def f(u):
        u = np.maximum(np.asarray(u, float), 0.0)
        return (1-theta)*101*u/(1+100*u) + theta*(u**NH/(A**NH+u**NH))/H1
    def fp(u):
        u = np.maximum(np.asarray(u, float), 0.0)
        return (1-theta)*101/(1+100*u)**2 + theta/H1*NH*u**(NH-1)*A**NH/(A**NH+u**NH)**2
    return f, fp
def power(m, delta=0.0):
    """u^m; for m < 1 and delta > 0 the Lipschitz regularisation f_delta = u^m (u >= delta), delta^(m-1) u (u < delta)
    (used only by the 2-D solvers, with delta -> 0 continuation; f_delta <= f)."""
    def f(u):
        u = np.maximum(np.asarray(u, float), 0.0)
        return np.where(u >= delta, u**m, delta**(m-1)*u) if delta > 0 else u**m
    def fp(u):
        u = np.maximum(np.asarray(u, float), 0.0)
        if delta > 0: return np.where(u >= delta, m*np.maximum(u, delta)**(m-1), delta**(m-1))
        return m*np.maximum(u, 1e-300)**(m-1)
    return f, fp
def LH(K):
    def f(u):
        u = np.maximum(np.asarray(u, float), 0.0); return (1+K)*u/(1+K*u)
    def fp(u):
        u = np.maximum(np.asarray(u, float), 0.0); return (1+K)/(1+K*u)**2
    return f, fp
def get(name):
    if name.startswith('W'): return W(float(name[1:]))
    if name == 'u^0.2': return power(0.2)
    if name == 'u^2': return power(2.0)
    if name == 'LH10': return LH(10.0)
    if name == 'LHm0.9': return LH(-0.9)
    raise KeyError(name)
