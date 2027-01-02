"""Code A: P1 finite elements on a Delaunay mesh (window 6, r88 SLAB2). Delta u = phi^2 f(u), u = 1 on the boundary.
Mesh: boundary nodes on the exact boundary (spacing h, corners included), interior triangular lattice of spacing h, lattice points
closer than 0.55 h to the boundary dropped; scipy Delaunay; triangles of tiny area dropped. Lumped reaction term, damped Newton.
eta = 1 - (1/V_exact) sum_i m_i (1 - f(u_i))."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
from scipy.spatial import Delaunay, cKDTree
def mesh(body, h):
    B = body.bpts(h); Bd = body.bpts(h/6)
    xs = B[:, 0]; ys = B[:, 1]
    x0, x1, y0, y1 = xs.min(), xs.max(), ys.min(), ys.max()
    ny = int((y1-y0)/(h*np.sqrt(3)/2))+2; nx = int((x1-x0)/h)+2
    J, I = np.mgrid[0:ny+1, 0:nx+1]
    X = x0+(I+0.5*(J % 2))*h; Y = y0+J*h*np.sqrt(3)/2
    X = X.ravel(); Y = Y.ravel(); m = body.inside(X, Y); X = X[m]; Y = Y[m]
    dist, _ = cKDTree(Bd).query(np.c_[X, Y]); keep = dist > 0.55*h
    P = np.vstack([B, np.c_[X[keep], Y[keep]]]); nb = len(B)
    tri = Delaunay(P).simplices
    a = P[tri[:, 1]]-P[tri[:, 0]]; b = P[tri[:, 2]]-P[tri[:, 0]]; ar = 0.5*(a[:, 0]*b[:, 1]-a[:, 1]*b[:, 0])
    tri = tri[np.abs(ar) > 1e-10*h*h]; return P, tri, nb
def assemble(P, tri):
    p0, p1, p2 = P[tri[:, 0]], P[tri[:, 1]], P[tri[:, 2]]
    ar = 0.5*np.abs((p1[:, 0]-p0[:, 0])*(p2[:, 1]-p0[:, 1])-(p1[:, 1]-p0[:, 1])*(p2[:, 0]-p0[:, 0]))
    G = [p1-p2, p2-p0, p0-p1]  # edge opposite each vertex
    rows, cols, vals = [], [], []
    for i in range(3):
        for j in range(3):
            v = (G[i][:, 0]*G[j][:, 0]+G[i][:, 1]*G[j][:, 1])/(4*ar)
            rows.append(tri[:, i]); cols.append(tri[:, j]); vals.append(v)
    n = len(P); K = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
    m = np.bincount(tri.ravel(), weights=np.repeat(ar/3, 3), minlength=n); return K, m
class Solver:
    def __init__(self, body, h):
        self.body = body; self.P, self.tri, nb = mesh(body, h); self.K, self.m = assemble(self.P, self.tri)
        n = len(self.P); self.inn = np.arange(nb, n); self.Kii = self.K[self.inn][:, self.inn].tocsc()
        self.Kib = self.K[self.inn][:, :nb] @ np.ones(nb); self.n = n; self.u = None
    def solve(self, f, fp, phi, tol=1e-11, fpcap=1e7):
        mi = self.m[self.inn]; u = np.ones(len(self.inn)) if self.u is None else self.u.copy()
        R = lambda v: self.Kii @ v+self.Kib+phi**2*mi*f(v)
        dg = np.abs(self.Kii.diagonal())+phi**2*mi
        r = R(u); nr = np.abs(r/dg).max(); du = None
        for it in range(80):
            if nr < tol or (du is not None and np.abs(du).max() < 1e-13): break
            J = self.Kii+sp.diags(phi**2*mi*np.minimum(fp(u), fpcap))
            du = spl.spsolve(J.tocsc(), -r); lam = 1.0
            while True:
                ut = np.clip(u+lam*du, 0.0, 1.0); rt = R(ut); nt = np.abs(rt/dg).max()
                if nt < (1-1e-4*lam)*nr or lam < 1e-4: break
                lam *= 0.5
            u, r, nr = ut, rt, nt
        else:
            return None
        self.u = u
        return 1.0-np.sum(mi*(1.0-f(u)))/self.body.V
