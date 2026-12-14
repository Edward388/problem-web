"""PDE-D2 check, part 1: beta_0(a) of the stable smooth (k = 1) gCLM profile on an asymmetric log grid [-Ll, Lr]
with N points; square mode-B system (unknowns W, beta; rows: residual except first, phase W_xi(0) = 0, k = 1).
Start: CLM exact (a = 0) continued in a on a coarse grid, then interpolated.  Reports beta, residual, tails,
far-field log-slope of W (should be -1/beta).  usage: d2prof.py a N Ll Lr"""
import numpy as np, sys, json, os
from ladder import Grid, clm_exact, newton, residual, kexp

a = float(sys.argv[1]); N = int(sys.argv[2]); Ll = float(sys.argv[3]); Lr = float(sys.argv[4])
os.makedirs('d2', exist_ok=True)
tag = 'a%+.3f_N%d_L%g_%g' % (a, N, Ll, Lr)
g0 = Grid(1536, 90.0)
W = clm_exact(g0, 1.0); beta = 1.0; aa = 0.0
while abs(aa - a) > 1e-12:
    st = 0.05
    while True:
        an = max(a, aa - st) if a < 0 else min(a, aa + st)
        Wn, bn, nr, ok = newton(g0, W, an, beta, kfix=1.0)
        if ok: break
        st /= 2
        if st < 1e-3: print(json.dumps(dict(tag=tag, fail=aa))); sys.exit()
    W, beta, aa = Wn, bn, an
g = Grid(N, (Ll + Lr) / 2); sh = (Lr - Ll) / 2
g.xi = g.xi + sh; x = g.xi
g.rho = 0.5 / np.cosh(x) ** 2; g.step = (1 + np.tanh(x)) / 2; g.s = (1 - np.tanh(x)) / 2
g.Vs = np.exp(-x) * np.arctan(np.exp(x)); g.i0 = int(np.argmin(np.abs(x)))
# extend the coarse profile with its far-field power law beyond the coarse grid
Wc = W
W = np.interp(x, g0.xi, Wc)
m = x > 80
if m.any():
    W[m] = Wc[np.argmin(np.abs(g0.xi - 80))] * np.exp(-(x[m] - 80) / beta)
W[x < -85] = 0.0
Hm, Vm, Dm, u1row = g.mats()
hist = []
for it in range(30):
    R, HW, V = residual(g, W, a, beta)
    DW = g.D(W); u1 = g.U1(W)
    F = np.concatenate([R[1:], [DW[g.i0]], [(u1 - 1) - (beta + a * u1)]])
    nr = np.abs(F).max(); hist.append(nr)
    if nr < 1e-13 or (it > 3 and nr > 0.3 * hist[-2] and nr < 1e-10): break
    J = (beta + a * V)[:, None] * Dm + a * DW[:, None] * Vm - np.diag(HW - 1) - W[:, None] * Hm
    M = np.zeros((N + 1, N + 1))
    M[:N - 1, :N] = J[1:]; M[:N - 1, N] = DW[1:]
    M[N - 1, :N] = Dm[g.i0]
    M[N, :N] = (1 - a) * u1row; M[N, N] = -1.0
    dx = np.linalg.solve(M, -F)
    W = W + dx[:N]; beta = beta + dx[N]
sel = (x > 15) & (x < Lr - 10)
slope = np.polyfit(x[sel], np.log(np.abs(W[sel])), 1)[0] if sel.sum() > 5 else None
rec = dict(a=a, N=N, Ll=Ll, Lr=Lr, h=g.h, beta=repr(beta), mu=repr(1 - 1 / beta), res=nr, hist=hist,
           tailL=float(abs(W[0])), tailR=float(abs(W[-1])), U1=float(g.U1(W)), k=kexp(g, W, a, beta),
           farslope=slope, minus_inv_beta=-1 / beta)
print(json.dumps(rec), flush=True)
open('d2/prof_%s.json' % tag, 'w').write(json.dumps(rec))
np.save('d2/W_%s.npy' % tag, np.vstack([x, W]))
