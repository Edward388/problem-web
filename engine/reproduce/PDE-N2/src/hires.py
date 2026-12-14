"""High-resolution arclength continuation from k=1 with strip-width monitor; or mode-C search for odd k.
usage: hires.py arc a N L     |   hires.py search a N L k"""
import numpy as np, sys, json, os
from ladder import *
from strip import strip_width
import arc as A
mode = sys.argv[1]; a = float(sys.argv[2]); N = int(sys.argv[3]); L = float(sys.argv[4])
os.makedirs('hires', exist_ok=True)
g = Grid(N, L)
if mode == 'arc':
    A.ACC = 1e-9
    W = clm_exact(g, 1.0); beta = 1.0; aa = 0.0
    while abs(aa - a) > 1e-12:
        aa = max(a, aa - 0.05) if a < 0 else min(a, aa + 0.05)
        W, beta, nr, ok = newton(g, W, aa, beta, kfix=1.0)
    out = open('hires/arc_a%+.3f_N%d.jsonl' % (a, N), 'w')
    k = 1.0; tang = np.array([0.0, 1.0]); ds = 0.02
    for step in range(400):
        Wn, bn, kn, nr, ok = A.solve_arc(g, W.copy(), beta + ds * tang[0], k + ds * tang[1], a, (beta, k), tang, ds)
        if not ok:
            ds /= 2
            if ds < 1e-5: print(json.dumps(dict(stop_k=k, beta=beta)), file=out, flush=True); break
            continue
        t = np.array([bn - beta, kn - k]); tang = t / np.linalg.norm(t)
        W, beta, k = Wn, bn, kn
        rec = dict(a=a, N=N, L=L, k=k, beta=beta, U1=g.U1(W), res=nr, strip=strip_width(W, g.h),
                   Wmin=float(W.min()), tail=float(abs(W[0]) + abs(W[-1])))
        print(json.dumps(rec), file=out, flush=True)
        if step % 5 == 0: np.save('hires/W_a%+.3f_N%d_k%.4f.npy' % (a, N, k), W)
        ds = min(ds * 1.3, 0.05)
else:
    kfix = float(sys.argv[5])
    out = open('hires/search_a%+.3f_k%g_N%d.jsonl' % (a, kfix, N), 'w')
    x = np.exp(g.xi)
    for b0 in ([0.25, 0.2816, 0.32] if a > 0 else [1.35, 1.45, 1.55, 1.6057, 1.65, 1.75, 1.9, 2.1]):
        for shape in range(4):
            r = np.exp(g.xi)
            base = -r ** kfix / (1 + r * r) ** ((kfix + 1 / b0) / 2)
            if shape == 1: base = base * (1 - 2 * r * r / (1 + r * r))      # one sign change
            if shape == 2: base = base * (1 + r * r) ** ((kfix - 1) / 2) / (1 + r) ** 0  # slower start
            if shape == 3: base = -r ** kfix * np.exp(-r)                     # fast decay guess
            base = base / abs(base[g.i0]) * 0.1
            try:
                W, b, nr, ok = newton(g, base, a, b0, kfix=kfix, wfix=-0.1 if base[g.i0] < 0 else 0.1, maxit=40)
            except Exception as e:
                continue
            lw = np.log(np.abs(W) + 1e-300)
            iL = np.argmin(abs(g.xi + 15)); iR = np.argmin(abs(g.xi - 15))
            rec = dict(a=a, k=kfix, b0=b0, shape=shape, beta=b, res=nr, ok=bool(ok), tail=float(abs(W[0]) + abs(W[-1])),
                       slopeL=float((lw[iL + 1] - lw[iL - 1]) / (2 * g.h)), slopeR=float((lw[iR + 1] - lw[iR - 1]) / (2 * g.h)),
                       nsign=int(np.sum(np.diff(np.sign(W[np.abs(W) > 1e-10 * np.abs(W).max()])) != 0)),
                       strip=strip_width(W, g.h))
            print(json.dumps(rec), file=out, flush=True)
            if ok and rec['tail'] < 1e-8 and rec['nsign'] < 6:
                np.save('hires/Wsearch_a%+.3f_k%g_b%.5f_s%d.npy' % (a, kfix, b, shape), W)
