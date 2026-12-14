"""For each a: continue the k=1 profile from CLM (a=0, beta=1) to a, then continue in k (mode B) up and down.
Output JSON lines: a, k, beta, U1, minvel = min(beta + a V), res, N, L, tail."""
import numpy as np, sys, json, os
from ladder import *

def run(a_target, N, L, kmax, out):
    g = Grid(N, L)
    W = clm_exact(g, 1.0); beta = 1.0; a = 0.0
    da = 0.05 * np.sign(a_target) if a_target != 0 else 0
    while abs(a - a_target) > 1e-12:
        step = da
        while True:
            an = a + step
            if (an - a_target) * np.sign(da) > 0: an = a_target
            Wn, bn, nr, ok = newton(g, W, an, beta, kfix=1.0)
            if ok: break
            step /= 2
            if abs(step) < 1e-4:
                print(json.dumps(dict(a=a_target, fail_a=a, beta=beta, N=N, L=L)), file=out, flush=True); return
        W, beta, a = Wn, bn, an
    rec = lambda W, b, k, nr: dict(a=a, k=k, beta=b, U1=g.U1(W),
                                 minvel=float((b + a * g.V(W)).min()), res=nr, N=N, L=L,
                                 tail=float(abs(W[0]) + abs(W[-1])))
    W1, b1 = W.copy(), beta
    prof = {'k1': W1.copy(), 'b1': b1}
    for direction, kend, dk0 in [(+1, kmax, 0.1), (-1, 0.1, 0.05)]:
        W, beta, k = W1.copy(), b1, 1.0
        print(json.dumps(rec(W, beta, k, 0.0)), file=out, flush=True)
        dk = dk0
        while (kend - k) * direction > 1e-9:
            kn = k + direction * dk
            if (kn - kend) * direction > 0: kn = kend
            # snap to odd integers
            for m in range(1, int(kmax) + 2, 2):
                if (k - m) * (kn - m) < 0: kn = float(m)
            Wn, bn, nr, ok = newton(g, W, a, beta, kfix=kn)
            if not ok or not np.isfinite(bn):
                dk /= 2
                if dk < 1e-3:
                    print(json.dumps(dict(a=a, stop_k=k, beta=beta, N=N, L=L)), file=out, flush=True); break
                continue
            W, beta, k = Wn, bn, kn
            r = rec(W, beta, k, nr)
            print(json.dumps(r), file=out, flush=True)
            if abs(k - round(k)) < 1e-9 and round(k) % 2 == 1:
                prof['k%d' % round(k)] = W.copy(); prof['b%d' % round(k)] = beta
            if r['tail'] > 1e-6:
                print(json.dumps(dict(a=a, stop_k=k, reason='tail', beta=beta, N=N, L=L)), file=out, flush=True); break
            dk = min(dk * 1.5, dk0 if k < 10 else 0.5)
    np.savez('prof/prof_a%+.3f_N%d.npz' % (a, N), xi=g.xi, **prof)

if __name__ == '__main__':
    a = float(sys.argv[1]); N = int(sys.argv[2]); L = float(sys.argv[3]); kmax = float(sys.argv[4])
    os.makedirs('out', exist_ok=True); os.makedirs('prof', exist_ok=True)
    with open('out/k_a%+.3f_N%d.jsonl' % (a, N), 'w') as out:
        run(a, N, L, kmax, out)
