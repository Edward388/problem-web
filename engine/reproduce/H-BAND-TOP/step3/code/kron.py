# Step 3 (b): H-KRON-TOP on random planar p4mm / p6mm networks with one mass vertex per cell (exact Kron reduction),
# per-piece G-invariant conductance modulation g_piece = g_orbit * exp(sigma * phi(midpoint)), phi a random symmetrised trig polynomial.
# Code A: exact-geometry Schur complement (step-2 net4 / netg geometry). Code B: independent float geometry (fineB design), junction mass eps.
# Usage: kron.py codedir group seed budget out.jsonl [nm src.jsonl rank]
import sys, json, time, os; sys.path.insert(0, sys.argv[1]); sys.path.insert(0, sys.argv[1] + '/../../step2/code')
import numpy as np, cont, net4, netg
from scipy.optimize import minimize, minimize_scalar
t0 = time.time(); g = sys.argv[2]; seed = int(sys.argv[3]); budget = float(sys.argv[4]); outp = sys.argv[5]
Gd = cont.group(g); A = Gd['A']; V = Gd['V']; Bb = Gd['B']
ORB = [(1, 0), (1, 1), (2, 1), (3, 1), (3, 2)] if g == 'p4' else [(1, 0), (1, 1), (2, 1), (3, 1)]
def phi_of(terms):
    return lambda X: cont._trig_field(Gd, np.atleast_2d(X), terms)
# ---------- code A ----------
def buildA(sub, w, terms, sig):
    if g == 'p4':
        nC, pc1, cl = net4.build({r: 1.0 for r in sub}); _, pc2, _ = net4.build({r: 10.0**(3*i) for i, r in enumerate(sub)})
    else:
        nC, pc1, cl = netg.build({r: 1.0 for r in sub}, netg.A6, netg.orbit6); _, pc2, _ = netg.build({r: 10.0**(3*i) for i, r in enumerate(sub)}, netg.A6, netg.orbit6)
    tag = [int(round(np.log10(b[4]/a[4])/3)) for a, b in zip(pc1, pc2)]
    inv = {v: k for k, v in cl.items()}; ph = phi_of(terms)
    pcs = []
    for (ia, ca, ib, cb, s), o in zip(pc1, tag):
        pa = np.array([float(inv[ia][0]) + ca[0], float(inv[ia][1]) + ca[1]]); pb = np.array([float(inv[ib][0]) + cb[0], float(inv[ib][1]) + cb[1]])
        mid = ((pa + pb)/2) @ A
        pcs.append((ia, ca, ib, cb, s*w[o]*float(np.exp(sig*ph(mid)[0]))))
    return nC, pcs
def lamA(nC, pcs, K):
    K = np.atleast_2d(K); th = K @ A.T; out = []
    for i in range(0, len(th), 150):
        out.append(net4.band(nC, pcs, th[i:i+150]) if g == 'p4' else netg.band(nC, pcs, th[i:i+150]))
    return np.concatenate(out)
# ---------- code B ----------
def buildB(sub, w, terms, sig, eps=1e-6):
    AinvT = np.linalg.inv(A.T); ph = phi_of(terms)
    segs = [(np.array(v, float) @ A, x) for r, x in zip(sub, w) for v in cont.orbit(Gd, r)]
    Rr = 2*max(max(abs(c) for c in v) for r in sub for v in cont.orbit(Gd, r)) + 1
    verts = [np.zeros(2)]; pcs = []
    def vid(P):
        c = AinvT @ P; cell = np.floor(c + 1e-9); fr = c - cell; fr[np.abs(fr) < 1e-9] = 0.0; fr[np.abs(fr-1) < 1e-9] = 0.0
        for i, q in enumerate(verts):
            if np.abs(fr - q).max() < 1e-8: return i, cell
        verts.append(fr); return len(verts)-1, cell
    Lpts = [np.array([qx, qy], float) @ A for qx in range(-Rr, Rr+1) for qy in range(-Rr, Rr+1)]
    for v, x in segs:
        L = np.linalg.norm(v); ts = [0.0, 1.0]
        for q in Lpts:
            tq = np.dot(q, v)/L**2
            if 1e-10 < tq < 1-1e-10 and abs(v[0]*q[1]-v[1]*q[0]) < 1e-9: ts.append(tq)
            for u, _ in segs:
                Mx = np.array([[v[0], -u[0]], [v[1], -u[1]]])
                if abs(np.linalg.det(Mx)) < 1e-12: continue
                t, s = np.linalg.solve(Mx, q)
                if 1e-10 < t < 1-1e-10 and -1e-10 <= s <= 1+1e-10: ts.append(t)
        ts = np.unique(np.round(ts, 10))
        for ta, tb in zip(ts[:-1], ts[1:]):
            ia, ca = vid(ta*v); ib, cb = vid(tb*v); mid = (ta + tb)/2*v
            pcs.append((ia, (cb-ca) @ A, ib, x/(L*(tb-ta))*float(np.exp(sig*ph(mid)[0]))))
    nV = len(verts); mass = np.full(nV, eps); mass[0] = 1.0; dm = 1/np.sqrt(mass)
    def lam(k):
        K = np.zeros((nV, nV), complex)
        for ia, d, ib, s in pcs:
            p = np.exp(1j*np.dot(k, d)); K[ia, ia] += s; K[ib, ib] += s; K[ia, ib] -= s*p; K[ib, ia] -= s*np.conj(p)
        return np.linalg.eigvalsh(dm[:, None]*K*dm[None, :])[0]
    return nV, lam
def rand_net(rng):
    k = int(rng.integers(1, 4)); sub = [ORB[i] for i in sorted(rng.choice(len(ORB), size=k, replace=False))]
    w = [float(10**rng.uniform(-3, 0)) for _ in sub]
    Br = Gd['Brec']; cands = [(m, n) for m in range(0, 4) for n in range(-3, 4) if 0 < np.linalg.norm(Br @ np.array([m, n], float)) <= 3*np.linalg.norm(Br[:, 0]) + 1e-9]
    terms = [(int(m), int(n), float(rng.normal())) for m, n in [cands[i] for i in rng.choice(len(cands), size=4, replace=False)]]
    sig = float(rng.choice([0.0, 1.0, 3.0]))
    return sub, w, terms, sig
def evaluate(sub, w, terms, sig, M=32, full=True):
    nC, pcs = buildA(sub, w, terms, sig); P, onb = cont.grid(Gd, M); e = lamA(nC, pcs, P)
    bw0 = e.max() - e.min(); gridrel = float((e[~onb].max() - e[onb].max())/bw0)
    if not full: return gridrel
    sg = []
    for a, b in ((V[0], V[1]), (V[1], V[2]), (V[0], V[2])):
        t = np.linspace(0, 1, 401); ev = lamA(nC, pcs, a[None] + t[:, None]*(b-a)[None]); j = int(ev.argmax())
        r = minimize_scalar(lambda s: -lamA(nC, pcs, (a+s*(b-a))[None])[0], bounds=(t[max(j-1, 0)], t[min(j+1, 400)]), method='bounded', options={'xatol': 1e-10})
        sg.append(max(ev.max(), -r.fun))
    SG = max(sg); Tm = np.column_stack([V[1]-V[0], V[2]-V[0]])
    order = list(np.argsort(-e)[:4]); best = (-np.inf, None)
    for j in order:
        x0 = np.linalg.solve(Tm, P[j]-V[0])
        r = minimize(lambda x: -lamA(nC, pcs, cont.bary(Gd, *x)[None])[0], x0, method='Nelder-Mead', options={'xatol': 1e-9, 'fatol': 1e-13, 'maxfev': 300})
        if -r.fun > best[0]: best = (-r.fun, cont.bary(Gd, *r.x))
    gmax = max(best[0], e.max(), SG); bw = gmax - e.min()
    kstar = best[1] if best[0] >= max(e.max(), SG) else P[int(e.argmax())]
    dA = cont.dist(Gd, kstar); marginA = (gmax - SG)/bw
    verdA = 'no' if (marginA > 1e-3 and dA > 0.02*Bb) else 'yes'
    # code B: S_G edges (101 points + refinement) and local max from the same 3 starts
    nV, lamB = buildB(sub, w, terms, sig); sgB = []
    for a, b in ((V[0], V[1]), (V[1], V[2]), (V[0], V[2])):
        t = np.linspace(0, 1, 101); ev = np.array([lamB(a+s*(b-a)) for s in t]); j = int(ev.argmax())
        r = minimize_scalar(lambda s: -lamB(a+s*(b-a)), bounds=(t[max(j-1, 0)], t[min(j+1, 100)]), method='bounded', options={'xatol': 1e-10})
        sgB.append(max(ev.max(), -r.fun))
    SGB = max(sgB); bestB = (-np.inf, None)
    for j in order[:3]:
        x0 = np.linalg.solve(Tm, P[j]-V[0])
        r = minimize(lambda x: -lamB(cont.bary(Gd, *x)), x0, method='Nelder-Mead', options={'xatol': 1e-9, 'fatol': 1e-13, 'maxfev': 200})
        if -r.fun > bestB[0]: bestB = (-r.fun, cont.bary(Gd, *r.x))
    gmaxB = max(bestB[0], SGB); dB = cont.dist(Gd, bestB[1]) if bestB[0] > SGB else 0.0; marginB = (gmaxB - SGB)/gmaxB
    verdB = 'no' if (marginB > 1e-3 and dB > 0.02*Bb) else 'yes'
    verdict = verdA if verdA == verdB else 'undecided'
    return dict(grp=g, sub=['%d%d' % r for r in sub], w=w, terms=terms, sig=sig, nC=nC, nV_B=nV, SG=float(SG), gmax=float(gmax), kstar=[float(x) for x in kstar],
        dist_over_b=float(dA/Bb), gridrel=gridrel, marginA=float(marginA), marginB=float(marginB), relAB=float(abs(gmaxB-gmax)/abs(gmax)), verdA=verdA, verdB=verdB, verdict=verdict)
out = open(outp, 'a'); n = 0
if len(sys.argv) > 6 and sys.argv[6] == 'nm':
    src = sorted([json.loads(l) for l in open(sys.argv[7])], key=lambda r: -r['gridrel'])[int(sys.argv[8])]
    sub = [(int(s[0]), int(s[1])) for s in src['sub']]; terms0 = src['terms']; nt = len(terms0)
    x0 = np.r_[np.log10(src['w']), [t[2] for t in terms0], [max(src['sig'], 1.0)]]
    def un(x): return sub, list(10**np.clip(x[:len(sub)], -4, 1)), [(t[0], t[1], float(c)) for t, c in zip(terms0, x[len(sub):len(sub)+nt])], float(np.clip(x[-1], 0, 4))
    best = [src['gridrel'], x0]
    def obj(x):
        if time.time()-t0 > budget*0.6: return 1.0
        r = evaluate(*un(x), M=16, full=False)
        if r > best[0]: best[0], best[1] = r, x.copy()
        return -r
    minimize(obj, x0, method='Nelder-Mead', options={'maxfev': 100000})
    rec = evaluate(*un(best[1])); rec['nm_from'] = int(sys.argv[8]); rec['gridrel16_opt'] = best[0]; out.write(json.dumps(rec) + '\n'); n = 1
else:
    rng = np.random.default_rng(seed)
    while time.time()-t0 < budget:
        rec = evaluate(*rand_net(rng)); rec['seed'] = seed; out.write(json.dumps(rec) + '\n'); out.flush(); n += 1
print('n', n, 't', round(time.time()-t0, 1))
