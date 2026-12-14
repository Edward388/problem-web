import numpy as np
from ladder import Grid, clm_exact, newton, residual, kexp
from strip import strip_width

def shifted_grid(N, Ll, Lr):
    g = Grid(N, (Ll + Lr) / 2); sh = (Lr - Ll) / 2
    g.xi = g.xi + sh; x = g.xi
    g.rho = 0.5 / np.cosh(x) ** 2; g.step = (1 + np.tanh(x)) / 2; g.s = (1 - np.tanh(x)) / 2
    g.Vs = np.exp(-x) * np.arctan(np.exp(x)); g.i0 = int(np.argmin(np.abs(x)))
    return g

def p0(a, N0=1024):
    """k = 1 profile at a by continuation from CLM (a = 0, beta = 1) on a symmetric grid."""
    g0 = Grid(N0, 60.0)
    W = clm_exact(g0, 1.0); beta = 1.0; aa = 0.0
    while abs(aa - a) > 1e-12:
        st = 0.05
        while True:
            an = max(a, aa - st) if a < 0 else min(a, aa + st)
            Wn, bn, nr, ok = newton(g0, W, an, beta, kfix=1.0)
            if ok: break
            st /= 2
            if st < 1e-4: raise RuntimeError('a-continuation failed at %g' % aa)
        W, beta, aa = Wn, bn, an
    return g0, W, beta

def solveA(g, W, a, beta, maxit=20, tol=1e-12):
    Hm, Vm, Dm, u1row = g.mats()
    hist = []
    for it in range(maxit):
        R, HW, V = residual(g, W, a, beta)
        DW = g.D(W)
        F = np.concatenate([R[1:], [DW[g.i0]]])
        nr = np.abs(F).max(); hist.append(nr)
        if nr < tol or (it > 3 and nr < 1e-9 and nr > 0.3 * hist[-2]): return W, nr, True
        if not np.isfinite(nr) or (it > 6 and nr > 1e3 * min(hist)): break
        J = (beta + a * V)[:, None] * Dm + a * DW[:, None] * Vm - np.diag(HW - 1) - W[:, None] * Hm
        M = np.vstack([J[1:], Dm[g.i0][None, :]])
        W = W + np.linalg.solve(M, -F)
    return W, hist[-1], False

def diag(g, W):
    """tails at each end, location of the extremum, strip"""
    nL = max(1, len(W) // 50)
    return dict(tailL=float(np.abs(W[:nL]).max()), tailR=float(np.abs(W[-nL:]).max()),
                ximin=float(g.xi[np.argmin(W)]), Wmin=float(W.min()), Wmax=float(W.max()),
                strip=float(strip_width(W, g.h)))
