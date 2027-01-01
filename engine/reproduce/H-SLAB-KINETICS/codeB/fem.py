"""Code B: P1 finite elements (mass-lumped reaction term) for  Delta u = Phi^2 f(u) in Omega, u = 1 on the boundary, u >= 0.
Discrete problem: K u + Phi^2 M f(u) = lambda, u >= 0, lambda >= 0, u.lambda = 0 (interior nodes), M = lumped mass.
For laws with f(0) = 0 and f >= 0 the constraint is inactive unless there is a dead core (P05, Z).
Z (zero order) is the obstacle problem: f = 1 on the inactive set. Solver: semismooth Newton on min(u, g/m) = 0
with backtracking on ||min(u, g/m)||, continuation in Phi (up from 0.1; for LH10 also down from 10).
eta = discrete boundary flux/(Phi^2 |Omega|) (see Problem.eta); converged means pointwise residual <= CONV_TOL Phi^2 = 1e-4 Phi^2
(relative to the reaction scale); Newton stops at residual 1e-9 or after 300 iterations.
Usage: python3 fem.py SHAPE LAW LEVEL DIR   (DIR = up | down; appends to out/SHAPE_LAW_LEVEL_DIR.jsonl; rerun until it prints ALLDONE)"""
import sys, os, json, time, numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mesh

PHIS = [0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.2, 1.4, 1.7, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0]
DEL = 1e-10
CONV_TOL = 1e-4   # converged: pointwise residual <= CONV_TOL * Phi^2 (relative 1e-4 of the reaction scale)
# LH10: denser continuation (auxiliary Phi values, not reported) through the steep part 0.5 < Phi < 1.7
AUX_LH10 = [round(x, 4) for x in np.arange(0.525, 1.7, 0.025)]

def law(name):
    if name == 'LIN': return (lambda u: u), (lambda u: np.ones_like(u))
    if name == 'P2':  return (lambda u: u*u), (lambda u: 2*u)
    if name == 'P05': return (lambda u: np.sqrt(np.maximum(u, 0))), (lambda u: 0.5/np.sqrt(np.maximum(u, DEL)))
    if name == 'Z':   return (lambda u: np.ones_like(u)), (lambda u: np.zeros_like(u))
    if name == 'MM1': return (lambda u: 2*u/(1+u)), (lambda u: 2/(1+u)**2)
    if name == 'MM10':return (lambda u: 11*u/(1+10*u)), (lambda u: 11/(1+10*u)**2)
    if name == 'MMm05':return (lambda u: 0.5*u/(1-0.5*u)), (lambda u: 0.5/(1-0.5*u)**2)
    if name == 'LH1': return (lambda u: 4*u/(1+u)**2), (lambda u: 4*(1-u)/(1+u)**3)
    if name == 'LH10':return (lambda u: 121*u/(1+10*u)**2), (lambda u: 121*(1-10*u)/(1+10*u)**3)
    raise ValueError(name)

def fval(lawname, f, u):
    """pointwise rate used for eta (Z: 1 on u > 0, 0 at u = 0)"""
    if lawname == 'Z': return (u > 0).astype(float)
    return f(np.maximum(u, 0))

class Problem:
    def __init__(self, shape, level, lawname):
        self.P, self.T, self.isb, K, self.m, self.info = mesh.get(shape, level)
        self.I = np.where(~self.isb)[0]; self.Bn = np.where(self.isb)[0]
        K = K.tocsr()
        self.KII = K[self.I][:, self.I].tocsc()
        self.kb = np.asarray(K[self.I][:, self.Bn].sum(axis=1)).ravel()   # times u_B = 1
        self.mI = self.m[self.I]; self.lawname = lawname
        self.f, self.fp = law(lawname)

    def g(self, v, Phi):
        fv = np.ones_like(v) if self.lawname == 'Z' else self.f(np.maximum(v, 0))
        return self.KII @ v + self.kb + Phi**2*self.mI*fv

    def resid(self, v, gv):
        """pointwise PDE residual: |g/m| where u > 0, max(0, -g/m) where u = 0 (complementarity)"""
        r = gv/self.mI
        return float(np.max(np.where(v > 0, np.abs(r), np.maximum(0, -r))))

    def solve(self, v0, Phi, maxit=200, tol=1e-9):
        """semismooth Newton for min(u, g(u)/D) = 0, D = diag of the Jacobian (node-wise scaling of the NCP)"""
        v = np.maximum(v0.copy(), 0); it = 0
        dK = self.KII.diagonal()
        gv = self.g(v, Phi); th = self.resid(v, gv)
        while th > tol and it < maxit:
            it += 1
            fpv = self.fp(v)
            D = dK + Phi**2*self.mI*np.maximum(fpv, 0)
            F = np.minimum(v, gv/D); nF = np.linalg.norm(F)
            A = v <= gv/D
            Iset = ~A
            dv = np.zeros_like(v); dv[A] = -v[A]
            if Iset.any():
                J = (self.KII + sp.diags(Phi**2*self.mI*fpv)).tocsr()
                JII = J[Iset][:, Iset].tocsc()
                rhs = -gv[Iset] - J[Iset][:, A] @ dv[A]
                dv[Iset] = splu(JII).solve(rhs)
            t = 1.0
            while True:
                w = np.maximum(v + t*dv, 0)
                gw = self.g(w, Phi)
                if np.linalg.norm(np.minimum(w, gw/D)) < nF or t < 1e-4: break
                t *= 0.5
            v, gv = w, gw
            th = self.resid(v, gv)
        return v, th, it

    def eta(self, v, Phi):
        """eta = discrete boundary flux / (Phi^2 |Omega|) = [sum_B m_b f(1) + sum_I (m_i f_i - g_i/Phi^2)] / |Omega|;
        equals the nodal quadrature sum m_i f(u_i) / |Omega| except at contact (dead-core) nodes, where the multiplier
        g_i >= 0 gives the partial weight m_i - g_i/Phi^2 (Z: smooth coincidence-set measure)."""
        gv = self.g(v, Phi)
        fI = np.ones_like(v) if self.lawname == 'Z' else self.f(np.maximum(v, 0))
        return float((np.sum(self.m[self.Bn]) + np.sum(self.mI*fI - gv/Phi**2))/np.sum(self.m))

    def eta_nodal(self, v):
        u = np.ones(len(self.m)); u[self.I] = v
        return float(np.sum(self.m*fval(self.lawname, self.f, u))/np.sum(self.m))

if __name__ == '__main__':
    # resumable: skips Phi values already in the jsonl file, continues a Newton solve saved in the state file,
    # and stops by itself before the 30 s Mac limit (TBUDGET seconds).
    shape, lawname, level, d = sys.argv[1:5]
    TBUDGET = float(os.environ.get('TBUDGET', '24'))
    here = os.path.dirname(os.path.abspath(__file__))
    tag = '%s_%s_%s_%s' % (shape, lawname, level, d)
    outf = os.path.join(here, 'out', tag + '.jsonl'); stf = os.path.join(here, 'out', tag + '_state.npz')
    t0 = time.time()
    pr = Problem(shape, level, lawname)
    plist = sorted(set(PHIS) | (set(AUX_LH10) if lawname == 'LH10' else set()))
    if d == 'down': plist = plist[::-1]
    done = [json.loads(l)['Phi'] for l in open(outf)] if os.path.exists(outf) else []
    todo = [p for p in plist if p not in done]
    if not todo: print('ALLDONE'); sys.exit(0)
    if os.path.exists(stf):
        z = np.load(stf); v = z['v']; itdone = int(z['itdone']); kprog = int(z['k'])
        if kprog != 0: itdone = 0
    elif d == 'up':
        v = np.ones(len(pr.I)); itdone = 0
    else:   # downward start at the largest Phi from a boundary-layer profile (low-branch guess)
        dep = mesh.depth(mesh.geometry(shape), pr.P[pr.I])
        v = np.exp(-plist[0]*np.maximum(dep, 0)); itdone = 0
    for k, Phi in enumerate(todo):
        th = np.inf
        while True:
            chunk = 5
            v, th, it = pr.solve(v, Phi, maxit=chunk)
            itdone += it
            np.savez(stf, v=v, itdone=itdone, k=0)
            if th <= 1e-9 or itdone >= 300: break
            if time.time() - t0 > TBUDGET: print('PAUSE', Phi, itdone, th); sys.exit(0)
        rec = dict(shape=shape, law=lawname, level=level, dir=d, Phi=Phi, eta=pr.eta(v, Phi), eta_nodal=pr.eta_nodal(v),
                   res=th, iters=itdone, converged=bool(th <= CONV_TOL*Phi**2), aux=bool(Phi not in PHIS), nodes=int(pr.info['n']), hmax=pr.info['hmax'],
                   umin=float(v.min()), ndead=int(np.sum(v <= 0)), t=round(time.time()-t0, 2))
        with open(outf, 'a') as fo: fo.write(json.dumps(rec) + '\n')
        itdone = 0
        np.savez(stf, v=v, itdone=0, k=-1)
        print(json.dumps(rec), flush=True)
        if time.time() - t0 > TBUDGET: print('PAUSE'); sys.exit(0)
    print('ALLDONE')
