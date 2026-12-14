"""Drivers for rung.py.
  rung_run.py ladder k N Ll Lr        : find the smooth rung-k profile at a = -1 (CCF) from guesses, continue in a
  rung_run.py vis k a N Ll Lr smax    : inviscid rung-k profile at a, then dissipation-balanced branch in s (beta = 1/s)"""
import numpy as np, sys, json, os
from rung import Rung
os.makedirs('rung', exist_ok=True)

def find_at(o, a, guesses):
    sols = []
    for b0 in guesses:
        for A in (0.25, 1.0, 4.0, 16.0):
            # initial guess: W = -A B_k * (1+x^2)^{(1 - 1/b0)/2}-type far field handled by r = 0
            c, r, b, nu, nr, ok = o.newton(-A, np.zeros(o.N), a, b0, 0.0, 1.0, 'inv', maxit=40)
            if ok and np.isfinite(b):
                W = c * o.B + r
                sols.append(dict(b0=b0, A=A, beta=b, c=c, res=nr, Wmin=float(W.min()), Wmax=float(W.max()),
                                 tail=float(abs(W[-1])), nsign=int(np.sum(np.diff(np.sign(W[np.abs(W) > 1e-9 * np.abs(W).max()])) != 0))))
                if not any(abs(s['beta'] - b) < 1e-6 for s in sols[:-1]):
                    np.save('rung/W_k%d_a%+.3f_b%.6f_N%d.npy' % (o.k, a, b, o.N), W)
    return sols

def cont_a(o, c, r, b, a0, a1, out, da=0.05):
    a = a0; step = da * np.sign(a1 - a0)
    while abs(a - a1) > 1e-12:
        an = a + step
        if (an - a1) * np.sign(step) > 0: an = a1
        cn, rn, bn, _, nr, ok = o.newton(c, r.copy(), an, b, 0.0, 1.0, 'inv')
        if not ok or not np.isfinite(bn):
            step /= 2
            if abs(step) < 2e-4: print(json.dumps(dict(stop_a=a, beta=b)), file=out, flush=True); return
            continue
        c, r, b, a = cn, rn, bn, an
        W = c * o.B + r
        print(json.dumps(dict(k=o.k, a=a, beta=b, c=c, U1=float(c * o.U1B + o.g.U1(r)), res=nr, Wmin=float(W.min()),
                              Wmax=float(W.max()), nsign=int(np.sum(np.diff(np.sign(W[np.abs(W) > 1e-9 * np.abs(W).max()])) != 0)))),
              file=out, flush=True)
        step = np.sign(step) * min(abs(step) * 1.5, da)

if sys.argv[1] == 'ladder':
    k = int(sys.argv[2]); N = int(sys.argv[3]); Ll = float(sys.argv[4]); Lr = float(sys.argv[5])
    o = Rung(k, N, Ll, Lr)
    guesses = {1: [2.2, 2.0], 3: [1.6057, 1.5, 1.7, 1.9, 1.3], 5: [1.4703, 1.4, 1.55, 1.3, 1.7], 7: [1.40, 1.35, 1.45, 1.3, 1.5]}[k]
    sols = find_at(o, -1.0, guesses)
    out = open('rung/ladder_k%d_N%d.jsonl' % (k, N), 'w')
    for s_ in sols: print(json.dumps(dict(find=True, **s_)), file=out, flush=True)
    good = [s_ for s_ in sols if s_['tail'] < 1e-6]
    seen = []
    for s_ in good:
        if any(abs(s_['beta'] - t) < 1e-6 for t in seen): continue
        seen.append(s_['beta'])
        c, r, b, nu, nr, ok = o.newton(-s_['A'], np.zeros(N), -1.0, s_['b0'], 0.0, 1.0, 'inv', maxit=40)
        print(json.dumps(dict(branch_start=b)), file=out, flush=True)
        cont_a(o, c, r, b, -1.0, 0.0, out)
        cont_a(o, c, r, b, -1.0, -1.5, out)
elif sys.argv[1] == 'ladder2':
    k = int(sys.argv[2]); a0 = float(sys.argv[3]); b0 = float(sys.argv[4]); a1 = float(sys.argv[5]); N = int(sys.argv[6])
    o = Rung(k, N, 12, 60)
    sols = find_at(o, a0, [b0, b0 * 0.9, b0 * 1.1])
    out = open('rung/ladder2_k%d_a%+.2f_N%d.jsonl' % (k, a0, N), 'w')
    for s_ in sols: print(json.dumps(dict(find=True, **s_)), file=out, flush=True)
    good = [s_ for s_ in sols if s_['tail'] < 1e-6 and abs(s_['Wmin']) > 1e-6]
    if good:
        s_ = min(good, key=lambda t: abs(t['beta'] - b0))
        c, r, b, nu, nr, ok = o.newton(-s_['A'], np.zeros(N), a0, s_['b0'], 0.0, 1.0, 'inv', maxit=40)
        print(json.dumps(dict(branch_start=b, a=a0)), file=out, flush=True)
        cont_a(o, c, r, b, a0, a1, out, da=0.02)
elif sys.argv[1] == 'vis':
    k = int(sys.argv[2]); a = float(sys.argv[3]); N = int(sys.argv[4]); Ll = float(sys.argv[5]); Lr = float(sys.argv[6]); smax = float(sys.argv[7])
    o = Rung(k, N, Ll, Lr)
    out = open('rung/vis_k%d_a%+.3f_N%d.jsonl' % (k, a, N), 'w')
    if k == 1:
        c, r, b = -2.0, np.zeros(N), 1.0; aa = 0.0
        while abs(aa - a) > 1e-12:
            an = aa + 0.05 * np.sign(a - aa)
            if (an - a) * np.sign(a - aa) > 0: an = a
            c, r, b, _, nr, ok = o.newton(c, r, an, b, 0.0, 1.0, 'inv'); aa = an
    else:
        guesses = {3: [1.6057, 1.5, 1.7], 5: [1.4703, 1.4, 1.55]}[k]
        best = None
        for b0 in guesses:
            for A in (0.5, 1.0, 2.0, 4.0):
                c, r, b, nu, nr, ok = o.newton(-A, np.zeros(N), -1.0, b0, 0.0, 1.0, 'inv', maxit=40)
                if ok and abs((c * o.B + r)[-1]) < 1e-6: best = (c, r, b); break
            if best: break
        c, r, b = best
        aa = -1.0
        while abs(aa - a) > 1e-12:
            an = aa + 0.05 * np.sign(a - aa)
            if (an - a) * np.sign(a - aa) > 0: an = a
            c, r, b, _, nr, ok = o.newton(c, r, an, b, 0.0, 1.0, 'inv'); aa = an
    s0 = 1 / b
    print(json.dumps(dict(k=k, a=a, N=N, inviscid_beta=b, s0=s0)), file=out, flush=True)
    s, nu, ds = s0, 0.0, 0.002; hist = [(s, nu)]
    while s < smax:
        sn = s + ds
        nu_pred = nu if len(hist) < 2 else nu + (hist[-1][1] - hist[-2][1]) / (hist[-1][0] - hist[-2][0]) * ds
        cn, rn, _, nun, nr, ok = o.newton(c, r.copy(), a, 1 / sn, nu_pred, sn, 'vis')
        if not ok or not np.isfinite(nun):
            ds /= 2
            if ds < 1e-6: print(json.dumps(dict(stop=True, s=s, nu=nu)), file=out, flush=True); break
            continue
        c, r, s, nu = cn, rn, sn, nun; hist.append((s, nu))
        W = c * o.B + r
        print(json.dumps(dict(k=k, a=a, N=N, s=s, nu=nu, c=c, res=nr, Wmin=float(W.min()), ximin=float(o.xi[np.argmin(W)]),
                              tail=float(abs(W[-1])))), file=out, flush=True)
        ds = min(ds * 1.4, 0.01)
        if abs(nu) > 1e8: break
    np.save('rung/Wvis_k%d_a%+.3f_N%d_s%.4f.npy' % (k, a, N, s), c * o.B + r)
