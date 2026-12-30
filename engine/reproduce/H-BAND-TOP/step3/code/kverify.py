# Step 3 cluster recheck verification run (K1): one medium, one code, one resolution. Same search as step3/code/verify.py, finer grid,
# k-cache checkpoint. Usage: kverify.py codedir setfile index code res  -> one JSON line. Checkpoint file: env A6_UNIT_CKPT.
import sys, json, time, os; sys.path.insert(0, sys.argv[1]); import numpy as np, cont, kcommon
from scipy.optimize import minimize, minimize_scalar
t0 = time.time(); rec = json.loads(open(sys.argv[2]).read().splitlines()[int(sys.argv[3])]); code = sys.argv[4]; res = int(sys.argv[5])
g = rec['grp']; med = rec['med']; Gd = cont.group(g); B = Gd['B']; V = Gd['V']
S = kcommon.solver(Gd, med, code, res); cache = kcommon.Cache(os.environ.get('A6_UNIT_CKPT')); E = kcommon.cached_eig(S, cache)
lam = lambda k: E(k)[0]
kt = np.array([0.37, 1.13])*B/(2*np.pi); lt = [lam(gm @ kt) for gm in Gd['PG']]; symerr = float((max(lt) - min(lt))/max(abs(lt[0]), 1e-300))
P, onb = cont.grid(Gd, 12); e = np.array([lam(k) for k in P])
sg = []
for a, b in ((V[0], V[1]), (V[1], V[2]), (V[0], V[2])):
    t = np.linspace(0, 1, 41); ev = np.array([lam(a+s*(b-a)) for s in t]); sg.append((ev.max(), a, b, t, ev))
sg.sort(key=lambda z: -z[0]); SGv = sg[0][0]
for mx, a, b, t, ev in sg[:1]:
    j = int(ev.argmax()); r = minimize_scalar(lambda s: -lam(a+s*(b-a)), bounds=(t[max(j-1, 0)], t[min(j+1, len(t)-1)]), method='bounded', options={'xatol': 1e-7})
    SGv = max(SGv, -r.fun)
SGv = max(SGv, e[onb].max())
Tm = np.column_stack([V[1]-V[0], V[2]-V[0]])
ii = np.where(~onb)[0]; starts = list(ii[np.argsort(-e[ii])[:2]]) + [int(e.argmax())]
best = (-np.inf, None)
for j in dict.fromkeys(starts):
    x0 = np.linalg.solve(Tm, P[j] - V[0])
    r = minimize(lambda x: -lam(cont.bary(Gd, *x)), x0, method='Nelder-Mead', options={'xatol': 1e-6, 'fatol': 1e-14, 'maxfev': 120, 'initial_simplex': np.array([x0, x0 + [0.04, 0], x0 + [0, 0.04]])})
    if -r.fun > best[0]: best = (-r.fun, cont.bary(Gd, *r.x))
gmax = max(best[0], e.max(), SGv); bw = gmax - e.min()
kstar = best[1] if best[0] >= max(e.max(), SGv) - 1e-300 else P[int(e.argmax())]
d = cont.dist(Gd, kstar); ev2 = E(kstar, 2); gap = ev2[1] - ev2[0]
margin = (gmax - SGv)/bw; gridrel = (e[~onb].max() - e[onb].max())/bw
no = bool(margin > 1e-3 and d > 0.02*B and gap > 1e-3*bw)
cache.flush()
print(json.dumps(dict(part='K1', set=sys.argv[2].split('/')[-1], idx=int(sys.argv[3]), src=rec.get('src'), grp=g, fam=rec['fam'], code=code, res=res, SG=float(SGv), gmax=float(gmax),
    lam1min=float(e.min()), bw=float(bw), kstar=[float(x) for x in kstar], dist_over_b=float(d/B), gap_over_bw=float(gap/bw), margin=float(margin), gridrel=float(gridrel),
    verdict='no' if no else 'yes', symerr=symerr, nfail_shift=int(getattr(S, 'nfail', 0)), cache_hits=cache.hits, evals=cache.miss, t=round(time.time()-t0, 1))), flush=True)
