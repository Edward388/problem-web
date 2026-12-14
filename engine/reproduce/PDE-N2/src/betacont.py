"""Follow the gCLM Hoelder self-similar family in beta (mode A: beta fixed, W unknown, phase W_xi(0) = 0),
from the smooth k = 1 profile downward in beta, recording the local exponent k(beta), the analyticity strip, and the
crossings k = 1 (smooth profiles).  Square system: residual rows except the first, plus the phase row.
usage: betacont.py a N Ll Lr beta_end dbeta"""
import numpy as np, sys, json, os
from ladder import Grid, clm_exact, newton, residual, kexp
from strip import strip_width

a = float(sys.argv[1]); N = int(sys.argv[2]); Ll = float(sys.argv[3]); Lr = float(sys.argv[4])
bend = float(sys.argv[5]); db = float(sys.argv[6])
os.makedirs('bcont', exist_ok=True)
tag = 'a%+.3f_N%d_L%g_%g' % (a, N, Ll, Lr)
out = open('bcont/bc_%s.jsonl' % tag, 'w')
# k = 1 profile at a on a symmetric grid first (cheap N), then interpolate to the target grid
g0 = Grid(1024, 60.0)
W = clm_exact(g0, 1.0); beta = 1.0; aa = 0.0
while abs(aa - a) > 1e-12:
    aa = max(a, aa - 0.05) if a < 0 else min(a, aa + 0.05)
    W, beta, nr, ok = newton(g0, W, aa, beta, kfix=1.0)
g = Grid(N, (Ll + Lr) / 2); sh = (Lr - Ll) / 2
g.xi = g.xi + sh; x = g.xi
g.rho = 0.5 / np.cosh(x) ** 2; g.step = (1 + np.tanh(x)) / 2; g.s = (1 - np.tanh(x)) / 2
g.Vs = np.exp(-x) * np.arctan(np.exp(x)); g.i0 = int(np.argmin(np.abs(x)))
W = np.interp(x, g0.xi, W, left=0.0, right=0.0)
Hm, Vm, Dm, u1row = g.mats()

def solveA(W, beta, maxit=20):
    hist = []
    for it in range(maxit):
        R, HW, V = residual(g, W, a, beta)
        DW = g.D(W)
        F = np.concatenate([R[1:], [DW[g.i0]]])
        nr = np.abs(F).max(); hist.append(nr)
        if nr < 1e-12 or (it > 3 and nr < 1e-9 and nr > 0.3 * hist[-2]): return W, nr, True
        if not np.isfinite(nr) or (it > 6 and nr > 1e3 * min(hist)): break
        J = (beta + a * V)[:, None] * Dm + a * DW[:, None] * Vm - np.diag(HW - 1) - W[:, None] * Hm
        M = np.vstack([J[1:], Dm[g.i0][None, :]])
        W = W + np.linalg.solve(M, -F)
    return W, hist[-1], False

W, nr, ok = solveA(W, beta)
print(json.dumps(dict(start=True, a=a, beta=beta, res=nr, ok=ok, k=kexp(g, W, a, beta))), file=out, flush=True)
prev = []
kprev = None
step = db
while beta > bend:
    bn = beta - step
    Wg = W if len(prev) < 1 else W + (W - prev[-1][0]) * (step / (prev[-1][1] - beta))
    Wn, nr, ok = solveA(Wg.copy(), bn)
    if not ok:
        step /= 2
        if step < 1e-5:
            print(json.dumps(dict(stop=True, beta=beta)), file=out, flush=True); break
        continue
    prev = [(W, beta)]
    W, beta = Wn, bn
    k = kexp(g, W, a, beta)
    rec = dict(a=a, N=N, beta=beta, k=k, res=nr, strip=strip_width(W, g.h), Wmin=float(W.min()),
               tail=float(abs(W[0]) + abs(W[-1])), U1=float(g.U1(W)))
    print(json.dumps(rec), file=out, flush=True)
    if kprev is not None and (kprev - 1) * (k - 1) < 0:
        # refine the crossing k = 1 by secant in beta
        b1, k1, W1 = prev[0][1], kprev, prev[0][0]; b2, k2, W2 = beta, k, W.copy()
        for _ in range(30):
            b3 = b2 - (k2 - 1) * (b2 - b1) / (k2 - k1)
            W3, nr3, ok3 = solveA(W2 + (W2 - W1) * (b3 - b2) / (b2 - b1), b3)
            if not ok3: break
            k3 = kexp(g, W3, a, b3)
            b1, k1, W1, b2, k2, W2 = b2, k2, W2, b3, k3, W3
            if abs(k3 - 1) < 1e-12: break
        print(json.dumps(dict(crossing=True, a=a, N=N, beta=b2, k=k2, res=nr3, strip=strip_width(W2, g.h))), file=out, flush=True)
        np.save('bcont/Wcross_%s_b%.8f.npy' % (tag, b2), W2)
    kprev = k
    step = min(step * 1.3, db)
