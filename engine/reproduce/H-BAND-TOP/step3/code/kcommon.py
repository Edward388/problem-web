# Cluster-recheck helpers for H-BAND-TOP' step 3: k-cache checkpoint and a robust shift for code B.
# Discretisations are cont.PW / cont.FD unchanged; only the eigen-solver shift of code B differs (see PREDICTION_K.md Sec. 1).
import json, os, time
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import splu, eigsh, LinearOperator, ArpackNoConvergence
import cont

class Cache:
    """(k, nev) -> eigenvalues; appended to path at most every 60 s and at close; replayed on restart."""
    def __init__(self, path):
        self.path = path; self.d = {}; self.buf = []; self.t = time.time(); self.hits = 0; self.miss = 0
        if path and os.path.exists(path):
            for l in open(path):
                try: r = json.loads(l)
                except Exception: continue
                self.d[r['key']] = r['v']
    def key(self, k, nev): return '%.13e,%.13e,%d' % (float(k[0]), float(k[1]), nev)
    def get(self, k, nev):
        v = self.d.get(self.key(k, nev))
        if v is not None: self.hits += 1
        return v
    def put(self, k, nev, v):
        kk = self.key(k, nev); self.d[kk] = v; self.miss += 1; self.buf.append(json.dumps(dict(key=kk, v=v)))
        if time.time() - self.t > 60: self.flush()
    def flush(self):
        if self.path and self.buf:
            with open(self.path, 'a') as f: f.write('\n'.join(self.buf) + '\n')
        self.buf = []; self.t = time.time()

class FD2(cont.FD):
    """cont.FD with an adaptive shift: sigma = lb - d, d from the last converged lambda_1 (cascade d/100 when none)."""
    def __init__(self, *a, **kw):
        super().__init__(*a, **kw); self.last = None; self.hi = 0.0; self.nfail = 0
    def _matrix(self, k):
        N = self.N; k = np.asarray(k)
        R = [np.arange(N*N)]; C = [np.arange(N*N)]; Dv = [self.diag.astype(complex)]
        for r, c, w, t in zip(self.rows, self.cols, self.w, self.tr):
            ph = np.exp(1j*(t @ k)); R += [r, c]; C += [c, r]; Dv += [-w*ph, -w*np.conj(ph)]
        Km = sp.csc_matrix((np.concatenate(Dv), (np.concatenate(R), np.concatenate(C))), shape=(N*N, N*N))
        dm = 1/np.sqrt(self.rho); return (sp.diags(dm) @ Km @ sp.diags(dm)).tocsc()
    def eig(self, k, nev=1):
        Km = self._matrix(k); n = Km.shape[0]; k = np.asarray(k)
        lb = min(0.0, float((self.V/self.rho).min()))
        u = np.sqrt(self.rho)*np.exp(1j*(self.nodes @ k)); rq = float(np.real(np.vdot(u, Km @ u))/np.real(np.vdot(u, u)))
        d0 = 0.5*max(rq - lb, 1e-300)
        ds = []
        if self.last is not None: ds.append(max(0.5*(self.last - lb), 1e-3*(self.hi - lb), 1e-300))
        ds += [d0*100.0**(-j) for j in range(8)]
        err = None
        for d in ds:
            sig = lb - d
            try:
                lu = splu((Km - sig*sp.identity(n, format='csc')).tocsc())
                op = LinearOperator(Km.shape, matvec=lambda x: lu.solve(x.astype(complex)), dtype=complex)
                vals = eigsh(Km, k=nev, sigma=sig, which='LM', OPinv=op, return_eigenvectors=False, tol=1e-11, ncv=max(20, 2*nev+1), maxiter=3000)
            except (ArpackNoConvergence, RuntimeError) as e:
                err = e; self.nfail += 1; continue
            vals = np.sort(vals.real); self.last = float(vals[0]); self.hi = max(self.hi, float(vals[0])); return vals
        raise RuntimeError('code B: no convergence at k=%s (%s)' % (list(k), err))

def solver(Gd, med, code, res):
    return cont.PW(Gd, med, res, 512) if code == 'A' else FD2(Gd, med, res)

def cached_eig(S, cache):
    def f(k, nev=1):
        v = cache.get(k, nev)
        if v is None:
            v = [float(x) for x in S.eig(np.asarray(k, float), nev)]; cache.put(k, nev, v)
        return np.array(v)
    return f
