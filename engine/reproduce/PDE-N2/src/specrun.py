"""spectrum at the saved k=1 crossings of a bc.py run, for several sponge settings.  usage: specrun.py a N Ll Lr"""
import sys, json, glob, numpy as np
from common import *; import spec
a = float(sys.argv[1]); N = int(sys.argv[2]); Ll = float(sys.argv[3]); Lr = float(sys.argv[4])
tag = 'a%+.3f_N%d_L%g_%g' % (a, N, Ll, Lr)
g = shifted_grid(N, Ll, Lr); x = g.xi
out = open('out/spec_%s.jsonl' % tag, 'w')
st = json.loads(open('out/bc_%s.jsonl' % tag).readline())
for f in sorted(glob.glob('out/Wcross_%s_n*.npy' % tag)):
    n = int(f.split('_n')[-1][:-4]); W = np.load(f)
    beta = st['beta'] if n == 0 else float(np.load('out/beta_%s_n%d.npy' % (tag, n))[0])
    for A, wl in [(4, 10), (10, 15)]:
        sponge = A * np.clip((x - (x[-1] - 10)) / 10, 0, 1) ** 2 + A * np.clip((x[0] + wl - x) / wl, 0, 1) ** 2
        L = spec.lin_matrix(g, W, a, beta, sponge); ev, V = np.linalg.eig(L)
        sel = (np.abs(ev.imag) < 5) & (ev.real > -0.05)
        e = ev[sel]; e = e[np.argsort(-e.real)]
        npos = int(np.sum((ev.real > 1e-6) & (np.abs(ev.imag) < 5)))
        print(json.dumps(dict(a=a, N=N, n=n, beta=beta, k=kexp(g, W, a, beta), sponge=[A, wl], npos=npos,
                              top=[[float(z.real), float(z.imag)] for z in e[:8]])), file=out, flush=True)
