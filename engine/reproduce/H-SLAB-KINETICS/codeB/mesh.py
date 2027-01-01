"""Code B mesh generator (numpy/scipy only): body-fitted, boundary-graded unstructured triangle meshes.
Shapes are scaled to area/perimeter = 1 (inradius 2 for tangential polygons and for the disc).
Points: boundary-parallel layers (offset curves) with spacing s(d) = min(h, h_b (1 + d/DELTA)) at depth d, to depth D;
interior: hexagonal lattice of spacing h; triangulation: scipy.spatial.Delaunay.
Level 'c' (coarse): h = 2*H0, h_b = 2*HB0; level 'f' (fine): h = H0, h_b = HB0 (fine = half the coarse mesh size)."""
import sys, os, numpy as np
from scipy.spatial import Delaunay, cKDTree
from scipy.special import ellipe
import scipy.sparse as sp

H0, HB0, DELTA = 0.035, 0.005, 0.05   # layer spacing s(d) = min(h, h_b (1 + d/DELTA)): halves exactly between levels
LEVELS = {'c': (2*H0, 2*HB0), 'f': (H0, HB0), 'x': (4*H0, 4*HB0)}
SHAPES = ['disc', 'square', 'triangle', 'ellipse2', 'ellipse4', 'hexagon']
HERE = os.path.dirname(os.path.abspath(__file__))

def ellipse_axes(k):
    m = 1.0 - 1.0/k**2
    a = 4.0*k*ellipe(m)/np.pi
    return a, a/k

def geometry(shape):
    if shape == 'disc':
        return dict(kind='ellipse', a=2.0, b=2.0)
    if shape.startswith('ellipse'):
        a, b = ellipse_axes(float(shape[7:]))
        return dict(kind='ellipse', a=a, b=b)
    N = {'square': 4, 'triangle': 3, 'hexagon': 6}[shape]
    Rc = 2.0/np.cos(np.pi/N)
    ang = np.pi/2 + 2*np.pi*np.arange(N)/N
    V = np.c_[Rc*np.cos(ang), Rc*np.sin(ang)]
    return dict(kind='poly', V=V)

def exact_area_perimeter(shape):
    g = geometry(shape)
    if g['kind'] == 'ellipse':
        a, b = g['a'], g['b']
        return np.pi*a*b, 4*a*ellipe(1-(b/a)**2)
    V = g['V']; W = np.roll(V, -1, 0)
    return 0.5*abs(np.sum(V[:,0]*W[:,1]-W[:,0]*V[:,1])), np.sum(np.linalg.norm(W-V, axis=1))

def layer_points(g, d, s):
    """points on the inner offset curve at depth d with arclength spacing about s"""
    if g['kind'] == 'poly':
        V = g['V']*(2.0-d)/2.0; W = np.roll(V, -1, 0); out = []
        for p, q in zip(V, W):
            n = max(1, int(np.ceil(np.linalg.norm(q-p)/s)))
            t = np.arange(n)/n
            out.append(p[None,:] + t[:,None]*(q-p)[None,:])
        return np.vstack(out)
    a, b = g['a'], g['b']
    t = np.linspace(0, 2*np.pi, 20001)
    x, y = a*np.cos(t), b*np.sin(t)
    nx, ny = b*np.cos(t), a*np.sin(t); nn = np.hypot(nx, ny)
    X, Y = x - d*nx/nn, y - d*ny/nn
    L = np.r_[0, np.cumsum(np.hypot(np.diff(X), np.diff(Y)))]
    n = max(8, int(np.ceil(L[-1]/s)))
    Ls = np.arange(n)*L[-1]/n
    return np.c_[np.interp(Ls, L, X), np.interp(Ls, L, Y)]

def depth(g, P):
    if g['kind'] == 'poly':
        V = g['V']; N = len(V)
        nrm = V/np.linalg.norm(V, axis=1)[:,None]  # not the edge normals; compute edge normals
        W = np.roll(V, -1, 0); mid = 0.5*(V+W)
        en = mid/np.linalg.norm(mid, axis=1)[:,None]
        return np.min(2.0 - P@en.T, axis=1)
    a, b = g['a'], g['b']
    t = np.linspace(0, 2*np.pi, 200001)[:-1]
    tree = cKDTree(np.c_[a*np.cos(t), b*np.sin(t)])
    dd, _ = tree.query(P)
    inside = (P[:,0]/a)**2 + (P[:,1]/b)**2 < 1
    return np.where(inside, dd, -dd)

def build(shape, level):
    h, hb = LEVELS[level]
    g = geometry(shape)
    if g['kind'] == 'poly':
        D = 0.6
    else:
        rmin = g['b']**2/g['a']
        D = min(0.6, 0.7*rmin)
    pts = []; d, s = 0.0, hb
    bnd = layer_points(g, 0.0, hb); pts.append(bnd)
    while True:
        d += s; s = min(h, hb*(1 + d/DELTA))
        if d > D: break
        pts.append(layer_points(g, d, s))
    dlast = d - 0.0
    # hex lattice
    ext = np.max(np.abs(bnd), axis=0) + h
    xs = np.arange(-ext[0], ext[0]+h, h); ys = np.arange(-ext[1], ext[1]+h, h*np.sqrt(3)/2)
    XX, YY = np.meshgrid(xs, ys); XX = XX + 0.5*h*(np.arange(len(ys))[:,None] % 2)
    L = np.c_[XX.ravel(), YY.ravel()]
    dep = depth(g, L)
    L = L[dep > dlast - 0.2*h]
    pts.append(L)
    P = np.vstack(pts)
    nb = len(bnd)
    # bulge polygon boundary points slightly outward for Delaunay, then snap back
    Q = P.copy()
    if g['kind'] == 'poly':
        r = np.linalg.norm(Q[:nb], axis=1)
        Q[:nb] *= (1 + 1e-7*(1 + 0.0*r))[:,None]
        # add tiny convex bulge: push edge-interior points out proportional to distance from corners
        V = g['V']; dv = np.min(np.linalg.norm(Q[:nb,None,:]-V[None,:,:], axis=2), axis=1)
        Q[:nb] *= (1 + 1e-6*dv/np.max(dv))[:,None]
    tri = Delaunay(Q)
    T = tri.simplices
    if len(tri.coplanar):
        raise RuntimeError('coplanar points dropped: %d' % len(tri.coplanar))
    x = P[T]; A = 0.5*((x[:,1,0]-x[:,0,0])*(x[:,2,1]-x[:,0,1]) - (x[:,2,0]-x[:,0,0])*(x[:,1,1]-x[:,0,1]))
    T = np.where((A < 0)[:,None], T[:,[0,2,1]], T); A = np.abs(A)
    keep = A > 1e-12
    T, A = T[keep], A[keep]
    used = np.zeros(len(P), bool); used[T.ravel()] = True
    if not used[:nb].all(): raise RuntimeError('boundary node unused')
    isb = np.zeros(len(P), bool); isb[:nb] = True
    # remove unused interior nodes
    idx = -np.ones(len(P), int); idx[used] = np.arange(used.sum())
    P, isb, T = P[used], isb[used], idx[T]
    return P, T, isb

def assemble(P, T):
    x = P[T]
    d1 = x[:,1]-x[:,0]; d2 = x[:,2]-x[:,0]
    A = 0.5*(d1[:,0]*d2[:,1]-d2[:,0]*d1[:,1])
    # gradients of barycentric functions
    G = np.empty((len(T),3,2))
    G[:,1,0] =  d2[:,1]; G[:,1,1] = -d2[:,0]
    G[:,2,0] = -d1[:,1]; G[:,2,1] =  d1[:,0]
    G[:,1:] /= (2*A)[:,None,None]; G[:,0] = -G[:,1]-G[:,2]
    Kl = A[:,None,None]*np.einsum('eik,ejk->eij', G, G)
    I = np.repeat(T, 3, axis=1).ravel(); J = np.tile(T, (1,3)).ravel()
    n = len(P)
    K = sp.csr_matrix((Kl.ravel(), (I, J)), shape=(n,n))
    m = np.bincount(T.ravel(), weights=np.repeat(A/3, 3), minlength=n)
    return K, m, A

def get(shape, level):
    fn = os.path.join(HERE, 'meshes', '%s_%s.npz' % (shape, level))
    if os.path.exists(fn):
        z = np.load(fn); P, T, isb = z['P'], z['T'], z['isb']
    else:
        P, T, isb = build(shape, level)
        np.savez_compressed(fn, P=P, T=T, isb=isb)
    K, m, A = assemble(P, T)
    x = P[T]; e = np.r_[np.linalg.norm(x[:,0]-x[:,1],axis=1), np.linalg.norm(x[:,1]-x[:,2],axis=1), np.linalg.norm(x[:,2]-x[:,0],axis=1)]
    info = dict(n=len(P), ntri=len(T), hmax=e.max(), area=m.sum(), minangle=None)
    return P, T, isb, K, m, info

if __name__ == '__main__':
    for shape in sys.argv[2:] if len(sys.argv) > 2 else SHAPES:
        P, T, isb, K, m, info = get(shape, sys.argv[1])
        Aex, Pex = exact_area_perimeter(shape)
        print(shape, sys.argv[1], 'nodes', info['n'], 'tris', info['ntri'], 'hmax %.4f' % info['hmax'],
              'area %.6f exact %.6f' % (info['area'], Aex), 'A/P exact %.9f' % (Aex/Pex))
