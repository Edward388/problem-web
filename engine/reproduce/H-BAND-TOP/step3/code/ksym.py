# Step 3 cluster recheck symmetry-breaking run (K2): base p4mm medium (nm3_all.jsonl line index 2) broken to cmm / pmm / p2.
# Usage: ksym.py codedir basefile family eps code res -> one JSON line. family in base, CMM, PMM, P2. Checkpoint: env A6_UNIT_CKPT.
import sys, json, time, os; sys.path.insert(0, sys.argv[1]); import numpy as np, cont, kcommon
from scipy.optimize import minimize, minimize_scalar
t0 = time.time(); base = json.loads(open(sys.argv[2]).read().splitlines()[2]); fam = sys.argv[3]; eps = float(sys.argv[4]); code = sys.argv[5]; res = int(sys.argv[6])
med = json.loads(json.dumps(base['med'])); Gd = cont.group('p4'); TP = 2*np.pi; pi = np.pi
if fam in ('CMM', 'P2'):
    med['segs'] = [[v, s*(1 - eps) if tuple(v) in ((1, -1), (-1, 1)) else s] for v, s in med['segs']]
dV = eps if fam in ('PMM', 'P2') else 0.0
_orig = cont.make_eval
def make_eval(Gd_, m):
    f = _orig(Gd_, m)
    if not dV: return f
    def h(X):
        a, rho, V = f(X); F = cont.frac(Gd_, X)
        return a, rho, V + dV*m['V0']*0.5*(np.cos(TP*F[:, 0]) - np.cos(TP*F[:, 1]))
    return h
cont.make_eval = make_eval
S = kcommon.solver(Gd, med, code, res); cache = kcommon.Cache(os.environ.get('A6_UNIT_CKPT')); E = kcommon.cached_eig(S, cache)
lam = lambda k: E(k)[0]
R90 = np.array([[0, -1], [1, 0]]); MX = np.diag([-1, 1]); MY = np.diag([1, -1]); DG = np.array([[0, 1], [1, 0]]); AD = -DG; C2 = -np.eye(2)
keep = {'base': [R90, MX, MY, DG, AD, C2], 'CMM': [C2, DG, AD], 'PMM': [C2, MX, MY], 'P2': [C2]}[fam]
allg = [R90, R90.T, MX, MY, DG, AD, C2]
brk = [g for g in allg if not any(np.allclose(g, h) for h in keep)]
kt = np.array([0.37, 1.13]); l0 = lam(kt)
sym_keep = float(max(abs(lam(g @ kt) - l0) for g in keep)/abs(l0)); sym_brk = float(max([abs(lam(g @ kt) - l0) for g in brk] or [0.0])/abs(l0))
segs = {'kx0': ((0, -pi), (0, pi)), 'kxpi': ((pi, -pi), (pi, pi)), 'ky0': ((0, 0), (pi, 0)), 'kypi': ((0, pi), (pi, pi)), 'diag': ((0, 0), (pi, pi)), 'adiag': ((0, 0), (pi, -pi))}
pts = {'G': (0, 0), 'X': (pi, 0), 'Y': (0, pi), 'M': (pi, pi)}
H = {'base': (list(segs), []), 'CMM': (['diag', 'adiag'], ['X', 'Y']), 'PMM': (['kx0', 'kxpi', 'ky0', 'kypi'], []), 'P2': ([], list(pts))}[fam]
segv = {}
for nm, (a, b) in segs.items():
    a = np.array(a, float); b = np.array(b, float); t = np.linspace(0, 1, 21); ev = np.array([lam(a + s*(b - a)) for s in t]); segv[nm] = (a, b, t, ev)
def refined(names):
    if not names: return -np.inf
    nm = max(names, key=lambda n: segv[n][3].max()); a, b, t, ev = segv[nm]; j = int(ev.argmax())
    r = minimize_scalar(lambda s: -lam(a + s*(b - a)), bounds=(t[max(j-1, 0)], t[min(j+1, len(t)-1)]), method='bounded', options={'xatol': 1e-7})
    return max(ev.max(), -r.fun)
SG4 = refined(list(segs)); SGH = max([refined(H[0])] + [lam(np.array(pts[p], float)) for p in H[1]])
gx = np.linspace(0, pi, 9); gy = np.linspace(-pi, pi, 17); P = np.array([[x, y] for x in gx for y in gy]); e = np.array([lam(k) for k in P])
clip = lambda x: np.array([min(max(x[0], 0.0), pi), min(max(x[1], -pi), pi)])
best = (-np.inf, None)
for j in np.argsort(-e)[:4]:
    x0 = P[j]; r = minimize(lambda x: -lam(clip(x)), x0, method='Nelder-Mead', options={'xatol': 1e-6, 'fatol': 1e-14, 'maxfev': 120, 'initial_simplex': np.array([x0, x0 + [0.05, 0], x0 + [0, 0.05]])})
    if -r.fun > best[0]: best = (-r.fun, clip(r.x))
gmax = max(best[0], e.max(), SG4, SGH); allmin = min(e.min(), min(v[3].min() for v in segv.values())); bw = gmax - allmin
kstar = best[1] if best[0] >= max(e.max(), SG4) else (P[int(e.argmax())] if e.max() >= SG4 else None)
if kstar is None:
    nm = max(segs, key=lambda n: segv[n][3].max()); a, b, t, ev = segv[nm]; kstar = a + t[int(ev.argmax())]*(b - a)
def red(k):
    k = (np.asarray(k, float) + pi) % TP - pi
    return -k if k[0] < 0 else k
def dseg(k, a, b):
    a = np.array(a, float); b = np.array(b, float); s = np.clip((k - a) @ (b - a)/((b - a) @ (b - a)), 0, 1); return float(np.linalg.norm(k - a - s*(b - a)))
def dset(k, names, pnames):
    ks = [red(k), red(-k)]; ks += [kk + sh for kk in list(ks) for sh in (np.array([0, TP]), np.array([0, -TP]))]
    out = [dseg(kk, *segs[n]) for kk in ks for n in names] + [float(np.linalg.norm(kk - np.array(pts[p]))) for kk in ks for p in pnames]
    return min(out) if out else np.inf
d4 = dset(kstar, list(segs), []); dH = dset(kstar, *H); dM = dset(kstar, [], ['M'])
ev2 = E(kstar, 2); gap = ev2[1] - ev2[0]; m4 = (gmax - SG4)/bw; mH = (gmax - SGH)/bw
off4 = bool(m4 > 1e-3 and d4 > 0.02*TP and gap > 1e-3*bw); offH = bool(mH > 1e-3 and dH > 0.02*TP and gap > 1e-3*bw)
cache.flush()
print(json.dumps(dict(part='K2', fam=fam, eps=eps, code=code, res=res, gmax=float(gmax), bw=float(bw), SG4=float(SG4), SGH=float(SGH), kstar=[float(x) for x in red(kstar)],
    d4_over_b=float(d4/TP), dH_over_b=float(dH/TP), dM_over_b=float(dM/TP), margin4=float(m4), marginH=float(mH), gap_over_bw=float(gap/bw), off4=off4, offH=offH,
    sym_keep=sym_keep, sym_brk=sym_brk, nfail_shift=int(getattr(S, 'nfail', 0)), cache_hits=cache.hits, evals=cache.miss, t=round(time.time()-t0, 1))), flush=True)
