# FINE code B (independent): float Cartesian geometry for any lattice, own orbit generation (rotation + mirror matrices),
# own planarisation (crossings and node passages -> junctions), junction mass eps, lowest eigenvalue of the mass-weighted Bloch
# matrix. Re-derives S_G max (401 points per edge + 1D refinement) and local 2D max from code A's 3 starts.
# Usage: fineB.py group subset fineA_jsonl_line eps [bridges]
import sys, json, time; import numpy as np
from scipy.optimize import minimize, minimize_scalar
t0 = time.time()
grp = sys.argv[1]; sub = [tuple(int(c) for c in s) for s in sys.argv[2].split(',')]; rec = json.loads(sys.argv[3]); eps = float(sys.argv[4]); BR = len(sys.argv) > 5 and sys.argv[5] == 'bridges'
s3 = np.sqrt(3.0)
if grp == 'p4':
    A = np.eye(2); n = 4; V = np.array([[0, 0], [np.pi, 0], [np.pi, np.pi]]); B = 2*np.pi
else:
    A = np.array([[1.0, 0.0], [0.5, s3/2]]); n = 6; V = np.array([[0, 0], [0, 2*np.pi/s3], [2*np.pi/3, 2*np.pi/s3]]); B = 4*np.pi/s3
def rot(a): return np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
Gs = [rot(2*np.pi*j/n) @ m for j in range(n) for m in (np.eye(2), np.diag([1.0, -1.0]))]
AinvT = np.linalg.inv(A.T)
def orbit(r):
    x = np.array(r, float) @ A; out = []
    for g in Gs:
        c = np.round(AinvT @ (g @ x)).astype(int); t = (int(c[0]), int(c[1]))
        if t not in out and (-t[0], -t[1]) not in out: out.append(t)
    return out
w = rec['w']
segs = [(np.array(v, float) @ A, g) for r, g in zip(sub, w) for v in orbit(r)]
Rr = 2*max(max(abs(c) for c in v) for r in sub for v in orbit(r)) + 1
verts = [np.zeros(2)]; pcs = []
def vid(P):
    c = AinvT @ P; cell = np.floor(c + 1e-9); fr = c - cell; fr[np.abs(fr) < 1e-9] = 0.0; fr[np.abs(fr-1) < 1e-9] = 0.0
    for i, q in enumerate(verts):
        if np.abs(fr - q).max() < 1e-8: return i, cell
    verts.append(fr); return len(verts)-1, cell
Lpts = [np.array([qx, qy], float) @ A for qx in range(-Rr, Rr+1) for qy in range(-Rr, Rr+1)]
for v, g in segs:
    L = np.linalg.norm(v); ts = [0.0, 1.0]
    for q in ([] if BR else Lpts):
        tq = np.dot(q, v)/L**2
        if 1e-10 < tq < 1-1e-10 and abs(v[0]*q[1]-v[1]*q[0]) < 1e-9: ts.append(tq)
        for u, _ in segs:
            Mx = np.array([[v[0], -u[0]], [v[1], -u[1]]])
            if abs(np.linalg.det(Mx)) < 1e-12: continue
            t, s = np.linalg.solve(Mx, q)
            if 1e-10 < t < 1-1e-10 and -1e-10 <= s <= 1+1e-10: ts.append(t)
    ts = np.unique(np.round(ts, 10))
    for ta, tb in zip(ts[:-1], ts[1:]):
        ia, ca = vid(ta*v); ib, cb = vid(tb*v); pcs.append((ia, (cb-ca) @ A, ib, g/(L*(tb-ta))))
nV = len(verts)
mass = np.full(nV, eps); mass[0] = 1.0; dm = 1/np.sqrt(mass)
def lam(k):
    K = np.zeros((nV, nV), complex)
    for ia, d, ib, s in pcs:
        ph = np.exp(1j*np.dot(k, d)); K[ia, ia] += s; K[ib, ib] += s; K[ia, ib] -= s*ph; K[ib, ia] -= s*np.conj(ph)
    return np.linalg.eigvalsh(dm[:, None]*K*dm[None, :])[0]
def bary(u, v):
    u = min(max(u, 0.0), 1.0); v = min(max(v, 0.0), 1.0-u); return V[0] + u*(V[1]-V[0]) + v*(V[2]-V[0])
def dist(k):
    return min(abs((b-a)[0]*(k[1]-a[1]) - (b-a)[1]*(k[0]-a[0]))/np.linalg.norm(b-a) for a, b in ((V[0], V[1]), (V[1], V[2]), (V[0], V[2])))
sg = []
for a, b in ((V[0], V[1]), (V[1], V[2]), (V[0], V[2])):
    t = np.linspace(0, 1, 401); ev = np.array([lam(a+s*(b-a)) for s in t]); j = int(ev.argmax())
    r = minimize_scalar(lambda s: -lam(a+s*(b-a)), bounds=(t[max(j-1, 0)], t[min(j+1, 400)]), method='bounded', options={'xatol': 1e-10})
    sg.append(max(ev.max(), -r.fun))
SG = max(sg)
T = np.column_stack([V[1]-V[0], V[2]-V[0]]); best = (-np.inf, None)
for k0 in rec['starts']:
    x0 = np.linalg.solve(T, np.array(k0) - V[0])
    r = minimize(lambda x: -lam(bary(*x)), x0, method='Nelder-Mead', options={'xatol': 1e-9, 'fatol': 1e-13, 'maxfev': 300})
    if -r.fun > best[0]: best = (-r.fun, bary(*r.x))
gmax = max(best[0], SG); bw = gmax  # band minimum 0 at Gamma
dstar = dist(best[1]) if best[0] > SG else 0.0
margin = (gmax - SG)/bw
verdict = 'no' if (margin > 1e-3 and dstar > 0.02*B) else 'yes'
print(json.dumps(dict(grp=grp, sub=sys.argv[2], idx=rec['idx'], nV=nV, nC_A=rec['nC'], SG_B=SG, gmax_B=gmax, SG_A=rec['SG'], gmax_A=rec['gmax'],
    relSG=abs(SG-rec['SG'])/abs(rec['SG']), relmax=abs(gmax-rec['gmax'])/abs(rec['gmax']), margin_B=margin, verdict_B=verdict, verdict_A=rec['verdict'],
    t=round(time.time()-t0, 2))), flush=True)
