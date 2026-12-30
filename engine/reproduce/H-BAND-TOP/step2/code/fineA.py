# FINE code A: fine IBZ grid + dense S_G edges + local 2D/1D maximisation, using the existing exact-geometry Schur codes
# (net4.py for p4mm, netg.py for p6mm). Usage: fineA.py codedir group subset weightsjson start budget_s cachedir
# optional 8th argument 'bridges' = non-planar control. group = p4 | p6; subset like 10,11,21; weightsjson = JSON list of weight vectors (one per orbit). Prints one JSON line per vector.
import sys, json, time, os, pickle; sys.path.insert(0, sys.argv[1])
import numpy as np, net4, netg
from scipy.optimize import minimize, minimize_scalar
t0 = time.time()
grp = sys.argv[2]; sub = [tuple(int(c) for c in s) for s in sys.argv[3].split(',')]
WL = json.loads(sys.argv[4]); start = int(sys.argv[5]); budget = float(sys.argv[6]); cache = sys.argv[7]; BR = len(sys.argv) > 8 and sys.argv[8] == 'bridges'
s3 = np.sqrt(3.0)
if grp == 'p4':
    V = np.array([[0, 0], [np.pi, 0], [np.pi, np.pi]]); B = 2*np.pi; Amat = np.eye(2)
else:
    V = np.array([[0, 0], [0, 2*np.pi/s3], [2*np.pi/3, 2*np.pi/s3]]); B = 4*np.pi/s3; Amat = netg.A6
def geom(w):
    key = os.path.join(cache, grp + ('br_' if BR else '_') + '-'.join('%d%d' % r for r in sub) + '.pkl')
    if os.path.exists(key):
        nC, pc1, tagw = pickle.load(open(key, 'rb'))
    else:
        if grp == 'p4':
            nC, pc1, _ = net4.build({r: 1.0 for r in sub}, bridges=BR); _, pc2, _ = net4.build({r: 10.0**(3*i) for i, r in enumerate(sub)}, bridges=BR)
        else:
            nC, pc1, _ = netg.build({r: 1.0 for r in sub}, netg.A6, netg.orbit6, bridges=BR); _, pc2, _ = netg.build({r: 10.0**(3*i) for i, r in enumerate(sub)}, netg.A6, netg.orbit6, bridges=BR)
        tagw = [int(round(np.log10(b[4]/a[4])/3)) for a, b in zip(pc1, pc2)]
        pickle.dump((nC, pc1, tagw), open(key, 'wb'))
    pcs = [(ia, ca, ib, cb, s*w[o]) for (ia, ca, ib, cb, s), o in zip(pc1, tagw)]
    return nC, pcs
def lam(nC, pcs, K):   # K: (m,2) Cartesian k
    K = np.atleast_2d(K); th = K @ Amat.T; out = []
    for i in range(0, len(th), 150):
        out.append(net4.band(nC, pcs, th[i:i+150]) if grp == 'p4' else netg.band(nC, pcs, th[i:i+150]))
    return np.concatenate(out)
def bary(u, v):  # point of the closed triangle from (u,v) clipped
    u = min(max(u, 0.0), 1.0); v = min(max(v, 0.0), 1.0 - u)
    return V[0] + u*(V[1]-V[0]) + v*(V[2]-V[0])
def dist(k):
    d = []
    for a, b in ((V[0], V[1]), (V[1], V[2]), (V[0], V[2])):
        e = b - a; d.append(abs(e[0]*(k[1]-a[1]) - e[1]*(k[0]-a[0]))/np.linalg.norm(e))
    return min(d)
M = 64
G = []; onb = []
for i in range(M+1):
    for j in range(M+1-i):
        G.append(bary(i/M, j/M)); onb.append(i == 0 or j == 0 or i+j == M)
G = np.array(G); onb = np.array(onb)
idx = start
while idx < len(WL) and (idx == start or time.time()-t0 < budget):
    w = WL[idx]; nC, pcs = geom(w); tw = time.time()
    e = lam(nC, pcs, G)
    # S_G: three edges, 1001 points each + bounded 1D refinement
    sg = []
    for a, b in ((V[0], V[1]), (V[1], V[2]), (V[0], V[2])):
        t = np.linspace(0, 1, 1001); P = a[None] + t[:, None]*(b-a)[None]; ev = lam(nC, pcs, P); j = int(ev.argmax())
        lo, hi = t[max(j-1, 0)], t[min(j+1, 1000)]
        r = minimize_scalar(lambda s: -lam(nC, pcs, (a+s*(b-a))[None])[0], bounds=(lo, hi), method='bounded', options={'xatol': 1e-10})
        sg.append(max(ev.max(), -r.fun))
    SG = max(sg)
    # local 2D maximisation from the 6 best grid points (all points, so maxima on S_G are found too)
    order = np.argsort(-e)[:6]; best = (-np.inf, None)
    def uvof(k):
        T = np.column_stack([V[1]-V[0], V[2]-V[0]]); return np.linalg.solve(T, k - V[0])
    for j in order:
        x0 = uvof(G[j])
        r = minimize(lambda x: -lam(nC, pcs, bary(*x)[None])[0], x0, method='Nelder-Mead', options={'xatol': 1e-9, 'fatol': 1e-13, 'maxfev': 400})
        val = -r.fun; kk = bary(*r.x)
        if val > best[0]: best = (val, kk)
    gmax = max(best[0], e.max(), SG); bw = gmax - e.min()
    kstar = best[1] if best[0] >= max(e.max(), SG) else (G[int(e.argmax())] if e.max() >= SG else None)
    dstar = dist(kstar) if kstar is not None else 0.0
    gridrel = (e[~onb].max() - SG)/bw
    margin = (gmax - SG)/bw
    verdict = 'no' if (margin > 1e-3 and dstar > 0.02*B) else 'yes'
    starts = [G[j].tolist() for j in order[:3]]
    print(json.dumps(dict(grp=grp, sub=sys.argv[3], idx=idx, w=w, nC=nC, SG=SG, gmax=gmax, kstar=None if kstar is None else kstar.tolist(),
        dist_over_b=dstar/B, gridrel=gridrel, margin=margin, verdict=verdict, starts=starts, t=round(time.time()-tw, 2))), flush=True)
    idx += 1
