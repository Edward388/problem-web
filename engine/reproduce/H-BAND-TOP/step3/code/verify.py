# Step 3 verification run: one medium, one code (A = plane waves, B = finite differences), one resolution.
# Usage: verify.py codedir setfile index code res budget   -> one JSON line
# IBZ grid M=10, S_G edges 3 x 31 points + bounded 1D refinement of the best edge, Nelder-Mead 2D maximisation from the 3 best
# grid points (2 best interior + best overall), lambda_2 at the maximiser. Decision quantities as in PREDICTION.md Sec. 2.
import sys, json, time; sys.path.insert(0, sys.argv[1]); import numpy as np, cont
from scipy.optimize import minimize, minimize_scalar
t0 = time.time(); rec = json.loads(open(sys.argv[2]).read().splitlines()[int(sys.argv[3])]); code = sys.argv[4]; res = int(sys.argv[5])
g = rec['grp']; med = rec['med']; Gd = cont.group(g); B = Gd['B']; V = Gd['V']
S = cont.PW(Gd, med, res, 256) if code == 'A' else cont.FD(Gd, med, res)
lam = lambda k: S.eig(np.asarray(k, float))[0]
kt = np.array([0.37, 1.13])*B/(2*np.pi); lt = [lam(gm @ kt) for gm in Gd['PG']]; symerr = float((max(lt) - min(lt))/max(abs(lt[0]), 1e-12))
P, onb = cont.grid(Gd, 10 if code == 'A' else 8); e = np.array([lam(k) for k in P])
sg = []
for a, b in ((V[0], V[1]), (V[1], V[2]), (V[0], V[2])):
    t = np.linspace(0, 1, 31 if code == 'A' else 21); ev = np.array([lam(a+s*(b-a)) for s in t]); sg.append((ev.max(), a, b, t, ev))
sg.sort(key=lambda z: -z[0]); SGv = sg[0][0]
for mx, a, b, t, ev in sg[:1]:
    j = int(ev.argmax()); r = minimize_scalar(lambda s: -lam(a+s*(b-a)), bounds=(t[max(j-1, 0)], t[min(j+1, len(t)-1)]), method='bounded', options={'xatol': 1e-7})
    SGv = max(SGv, -r.fun)
SGv = max(SGv, e[onb].max())
Tm = np.column_stack([V[1]-V[0], V[2]-V[0]])
ii = np.where(~onb)[0]; starts = list(ii[np.argsort(-e[ii])[:2]]) + [int(e.argmax())]
best = (-np.inf, None); nfe = 40 if code == 'B' else 120
for j in dict.fromkeys(starts):
    x0 = np.linalg.solve(Tm, P[j] - V[0])
    r = minimize(lambda x: -lam(cont.bary(Gd, *x)), x0, method='Nelder-Mead', options={'xatol': 1e-6, 'fatol': 1e-11, 'maxfev': nfe, 'initial_simplex': np.array([x0, x0 + [0.04, 0], x0 + [0, 0.04]])})
    if -r.fun > best[0]: best = (-r.fun, cont.bary(Gd, *r.x))
gmax = max(best[0], e.max(), SGv); bw = gmax - e.min()
kstar = best[1] if best[0] >= max(e.max(), SGv) - 1e-14 else P[int(e.argmax())]
d = cont.dist(Gd, kstar); ev2 = S.eig(kstar, 2); gap = ev2[1] - ev2[0]
margin = (gmax - SGv)/bw; gridrel = (e[~onb].max() - e[onb].max())/bw
no = bool(margin > 1e-3 and d > 0.02*B and gap > 1e-3*bw)
print(json.dumps(dict(set=sys.argv[2].split('/')[-1], idx=int(sys.argv[3]), grp=g, fam=rec['fam'], code=code, res=res, SG=float(SGv), gmax=float(gmax), bw=float(bw),
    kstar=[float(x) for x in kstar], dist_over_b=float(d/B), gap_over_bw=float(gap/bw), margin=float(margin), gridrel=float(gridrel), verdict='no' if no else 'yes', symerr=symerr,
    t=round(time.time()-t0, 1))), flush=True)
