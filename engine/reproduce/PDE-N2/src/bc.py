"""beta-continuation of the Hoelder continuum (mode A) from P0(a) to beta_end, recording k, strip, tails, and
k = 1 crossings (refined by secant, profile saved).  usage: bc.py a N Ll Lr beta_end dbeta [tag]"""
import sys, json, os, numpy as np
from common import *
a = float(sys.argv[1]); N = int(sys.argv[2]); Ll = float(sys.argv[3]); Lr = float(sys.argv[4])
bend = float(sys.argv[5]); db = float(sys.argv[6])
os.makedirs('out', exist_ok=True)
tag = 'a%+.3f_N%d_L%g_%g' % (a, N, Ll, Lr)
out = open('out/bc_%s.jsonl' % tag, 'w')
g0, W0, beta = p0(a)
g = shifted_grid(N, Ll, Lr)
W = np.interp(g.xi, g0.xi, W0, left=0.0, right=0.0)
W, nr, ok = solveA(g, W, a, beta)
print(json.dumps(dict(start=True, a=a, beta=beta, res=nr, ok=ok, k=kexp(g, W, a, beta))), file=out, flush=True)
np.save('out/Wcross_%s_n0.npy' % tag, W)
prev = None; kprev = None; step = db; ncross = 0; kext = []
ks = []
while (beta - bend) * np.sign(db) > 0:
    bn = beta - step
    Wg = W if prev is None else W + (W - prev[0]) * (step / (prev[1] - beta))
    Wn, nr, ok = solveA(g, Wg.copy(), a, bn)
    if not ok:
        step /= 2
        if abs(step) < 1e-6:
            print(json.dumps(dict(stop=True, beta=beta, k=ks[-1] if ks else None)), file=out, flush=True); break
        continue
    prev = (W, beta); W, beta = Wn, bn
    k = kexp(g, W, a, beta); ks.append(k)
    rec = dict(a=a, N=N, beta=beta, k=k, res=nr, U1=float(g.U1(W)), **diag(g, W))
    print(json.dumps(rec), file=out, flush=True)
    if len(ks) >= 3 and (ks[-2] - ks[-3]) * (ks[-1] - ks[-2]) < 0:
        print(json.dumps(dict(extremum=True, beta=prev[1], k=ks[-2], kind='max' if ks[-2] > ks[-1] else 'min')), file=out, flush=True)
    if kprev is not None and (kprev - 1) * (k - 1) < 0:
        b1, k1, W1 = prev[1], kprev, prev[0]; b2, k2, W2 = beta, k, W.copy(); nr3 = nr
        for _ in range(30):
            b3 = b2 - (k2 - 1) * (b2 - b1) / (k2 - k1)
            W3, nr3, ok3 = solveA(g, W2 + (W2 - W1) * (b3 - b2) / (b2 - b1), a, b3)
            if not ok3: break
            k3 = kexp(g, W3, a, b3)
            b1, k1, W1, b2, k2, W2 = b2, k2, W2, b3, k3, W3
            if abs(k3 - 1) < 1e-12: break
        ncross += 1
        print(json.dumps(dict(crossing=True, n=ncross, a=a, N=N, beta=b2, k=k2, res=nr3, **diag(g, W2))), file=out, flush=True)
        np.save('out/Wcross_%s_n%d.npy' % (tag, ncross), W2)
        np.save('out/beta_%s_n%d.npy' % (tag, ncross), np.array([b2]))
    kprev = k
    step = db if abs(step * 1.3) > abs(db) else step * 1.3
