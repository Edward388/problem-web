"""Pseudo-arclength continuation of the gCLM profile family in the (beta, k) plane (handles folds).
Unknowns (W, beta, k); equations: profile residual, phase W_xi(0)=0, k-relation (U1-1) - k (beta + a U1) = 0,
arclength row in (beta, k)."""
import numpy as np, sys, json, os
from ladder import *

ACC = 1e-8
def solve_arc(g, W, beta, k, a, prev, tang, ds, maxit=25):
    Hm, Vm, Dm, u1row = g.mats()
    N = g.N
    hist = []
    for it in range(maxit):
        R, HW, V = residual(g, W, a, beta)
        DW = g.D(W)
        u1 = g.U1(W)
        F = np.concatenate([R, [DW[g.i0]], [(u1 - 1) - k * (beta + a * u1)],
                            [(beta - prev[0]) * tang[0] + (k - prev[1]) * tang[1] - ds]])
        nr = np.abs(F).max(); hist.append(nr)
        if nr < 1e-11 or (it > 3 and nr < ACC and nr > 0.3 * hist[-2]):
            return W, beta, k, nr, True
        if not np.isfinite(nr) or (it > 6 and nr > 1e3 * min(hist)):
            break
        J = (beta + a * V)[:, None] * Dm + a * DW[:, None] * Vm - np.diag(HW - 1) - W[:, None] * Hm
        M = np.zeros((N + 3, N + 2))
        M[:N, :N] = J; M[:N, N] = DW
        M[N, :N] = Dm[g.i0]
        M[N + 1, :N] = (1 - k * a) * u1row; M[N + 1, N] = -k; M[N + 1, N + 1] = -(beta + a * u1)
        M[N + 2, N] = tang[0]; M[N + 2, N + 1] = tang[1]
        dx = np.linalg.lstsq(M, -F, rcond=None)[0]
        W = W + dx[:N]; beta += dx[N]; k += dx[N + 1]
    return W, beta, k, hist[-1] if hist else np.inf, False

def run(a, N, L, k0, beta0, Winit, out, nsteps=400, ds0=0.02, direction=+1, kmax=40):
    g = Grid(N, L)
    W, beta, k = Winit, beta0, k0
    pts = [(beta, k)]
    tang = np.array([0.0, float(direction)])  # start by increasing k
    ds = ds0
    for step in range(nsteps):
        pred_b, pred_k = beta + ds * tang[0], k + ds * tang[1]
        Wn, bn, kn, nr, ok = solve_arc(g, W.copy(), pred_b, pred_k, a, (beta, k), tang, ds)
        if not ok:
            ds /= 2
            if ds < 1e-5:
                print(json.dumps(dict(a=a, stop_k=k, beta=beta, N=N, L=L, reason='arc')), file=out, flush=True); break
            continue
        newt = np.array([bn - beta, kn - k]); newt /= np.linalg.norm(newt)
        W, beta, k, tang = Wn, bn, kn, newt
        HW = g.Hil(W); V = g.V(W, HW)
        if step % 10 == 0:
            np.save('arcout/W_a%+.3f_N%d_k%.3f.npy' % (a, N, k), W)
        rec = dict(a=a, k=k, beta=beta, U1=g.U1(W), nu=beta + a * g.U1(W), minvel=float((beta + a * V).min()),
                   res=nr, N=N, L=L, tail=float(abs(W[0]) + abs(W[-1])), Wmin=float(W.min()),
                   ximin=float(g.xi[np.argmin(W)]))
        print(json.dumps(rec), file=out, flush=True)
        if rec['tail'] > 1e-6 or k > kmax or k < 0.05:
            print(json.dumps(dict(a=a, stop_k=k, beta=beta, N=N, L=L, reason='tail/kbounds')), file=out, flush=True); break
        ds = min(ds * 1.3, 0.2)
    return W, beta, k

if __name__ == '__main__':
    a = float(sys.argv[1]); N = int(sys.argv[2]); L = float(sys.argv[3])
    if len(sys.argv) > 4: ACC = float(sys.argv[4])
    tag = '_acc%g' % ACC if len(sys.argv) > 4 else ''
    os.makedirs('arcout', exist_ok=True)
    g = Grid(N, L)
    W = clm_exact(g, 1.0); beta = 1.0; aa = 0.0
    da = 0.05 * np.sign(a)
    while abs(aa - a) > 1e-12:
        step = da
        while True:
            an = aa + step
            if (an - a) * np.sign(da) > 0: an = a
            Wn, bn, nr, ok = newton(g, W, an, beta, kfix=1.0)
            if ok: break
            step /= 2
            if abs(step) < 1e-4: sys.exit('fail a-continuation at %g' % aa)
        W, beta, aa = Wn, bn, an
    with open('arcout/arc_a%+.3f_N%d%s.jsonl' % (a, N, tag), 'w') as out:
        print(json.dumps(dict(a=a, k=1.0, beta=beta, U1=g.U1(W), N=N, L=L, start=True)), file=out, flush=True)
        run(a, N, L, 1.0, beta, W, out, direction=+1)
