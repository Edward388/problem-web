"""Code B: Cartesian finite differences with Shortley-Weller boundary treatment (window 6, r88 SLAB2).
Grid spacing h; unknowns = grid nodes strictly inside the body; a neighbour outside is replaced by the boundary point on the
grid line (distance theta h, found by bisection on the exact membership test) with value 1. Damped Newton.
eta = 1 - (1/V_exact) h^2 sum_nodes (1 - f(u_i))."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
class Solver:
    def __init__(self, body, h):
        self.body = body; B = body.bpts(h/4); x0, y0 = B.min(0)-2*h; x1, y1 = B.max(0)+2*h
        nx = int((x1-x0)/h)+1; ny = int((y1-y0)/h)+1
        I, J = np.meshgrid(np.arange(nx), np.arange(ny), indexing='ij'); X = x0+I*h; Y = y0+J*h
        ins = body.inside(X, Y)
        idx = -np.ones((nx, ny), int); idx[ins] = np.arange(ins.sum()); self.N = ins.sum()
        ii, jj = np.where(ins); xs, ys = X[ins], Y[ins]
        diag = np.zeros(self.N); rhs = np.zeros(self.N); rows, cols, vals = [], [], []
        for ax, (di, dj) in enumerate([(1, 0), (0, 1)]):
            th = {}
            for s in (1, -1):
                ni, nj = ii+s*di, jj+s*dj; nin = ins[ni, nj]
                t = np.ones(self.N); out = ~nin
                if out.any():
                    t[out] = body.exit(xs[out], ys[out], s*di*1.0, s*dj*1.0, h)/h
                th[s] = (t, nin, idx[ni, nj])
            te, ne, ie = th[1]; tw, nw, iw = th[-1]; sm = te+tw
            ce = 2/(h*h*te*sm); cw = 2/(h*h*tw*sm); cp = -2/(h*h*te*tw)
            diag += cp
            for c, nn, ix in ((ce, ne, ie), (cw, nw, iw)):
                rows.append(np.where(nn)[0]); cols.append(ix[nn]); vals.append(c[nn]); rhs += np.where(nn, 0.0, c)
        rows.append(np.arange(self.N)); cols.append(np.arange(self.N)); vals.append(diag)
        self.A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(self.N, self.N))
        self.b = rhs; self.h = h; self.u = None
    def solve(self, f, fp, phi, tol=1e-11, fpcap=1e7):
        u = np.ones(self.N) if self.u is None else self.u.copy()
        R = lambda v: self.A @ v+self.b-phi**2*f(v)
        dg = np.abs(self.A.diagonal())+phi**2
        r = R(u); nr = np.abs(r/dg).max(); du = None
        for it in range(80):
            if nr < tol or (du is not None and np.abs(du).max() < 1e-13): break
            J = self.A-sp.diags(phi**2*np.minimum(fp(u), fpcap))
            du = spl.spsolve(J.tocsc(), -r); lam = 1.0
            while True:
                ut = np.clip(u+lam*du, 0.0, 1.0); rt = R(ut); nt = np.abs(rt/dg).max()
                if nt < (1-1e-4*lam)*nr or lam < 1e-4: break
                lam *= 0.5
            u, r, nr = ut, rt, nt
        else:
            return None
        self.u = u
        return 1.0-self.h**2*np.sum(1.0-f(u))/self.body.V
