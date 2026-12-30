# Step 3 (H-BAND-TOP'): planar continuum media in L_G for p4mm / p6mm and two independent band codes.
# Code A: plane waves (circular, point-group-symmetric cutoff). Code B: finite differences (p4mm 5-point finite volume;
# p6mm 7-point = lumped P1 on the equilateral triangulation). Operators: TM type -div(a grad u) = lam rho u, Schrodinger -Lap u + V u = lam u.
import numpy as np, json
from scipy.linalg import eigh
import scipy.sparse as sp
from scipy.sparse.linalg import splu, eigsh, LinearOperator
s3 = np.sqrt(3.0)
def group(g):
    if g == 'p4':
        A = np.eye(2); n = 4; V = np.array([[0, 0], [np.pi, 0], [np.pi, np.pi]]); B = 2*np.pi
    else:
        A = np.array([[1.0, 0.0], [0.5, s3/2]]); n = 6; V = np.array([[0, 0], [0, 2*np.pi/s3], [2*np.pi/3, 2*np.pi/s3]]); B = 4*np.pi/s3
    rot = lambda t: np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    PG = [rot(2*np.pi*j/n) @ m for j in range(n) for m in (np.eye(2), np.diag([1.0, -1.0]))]
    Brec = 2*np.pi*np.linalg.inv(A)   # columns b1, b2 (a_i . b_j = 2 pi delta_ij, a_i = rows of A)
    return dict(g=g, A=A, PG=PG, V=V, B=B, Brec=Brec)
def orbit(Gd, r):
    A = Gd['A']; AinvT = np.linalg.inv(A.T); x = np.array(r, float) @ A; out = []
    for g in Gd['PG']:
        c = np.round(AinvT @ (g @ x)).astype(int); t = (int(c[0]), int(c[1]))
        if t not in out and (-t[0], -t[1]) not in out: out.append(t)
    return out
def frac(Gd, X):  # Cartesian -> lattice coords
    return X @ np.linalg.inv(Gd['A'])
# ---------- media: dict with type 'TM' or 'SCH' and evaluators -------------
def _wire_field(Gd, X, segs, w):
    """segs: list of (v_cart (2,), strength s in (0,1]); straight wire from each lattice point to +v. returns max_e s exp(-(d/w)^2)."""
    A = Gd['A']; F = frac(Gd, X); F = F - np.floor(F); Xc = F @ A
    out = np.zeros(len(X))
    for v, s in segs:
        L2 = v @ v; R = int(np.ceil(np.abs(np.linalg.solve(A.T, v)).max())) + 2
        for i in range(-R, R+1):
            for j in range(-R, R+1):
                p0 = np.array([i, j], float) @ A; p1 = p0 + v
                lo = np.minimum(p0, p1) - 4*w; hi = np.maximum(p0, p1) + 4*w
                cmin = np.array([0, 0]) @ A; corners = np.array([[0, 0], [1, 0], [0, 1], [1, 1]], float) @ A
                if (lo > corners.max(0)).any() or (hi < corners.min(0)).any(): continue
                d = Xc - p0; t = np.clip(d @ v / L2, 0, 1); dd = d - t[:, None]*v[None]
                out = np.maximum(out, s*np.exp(-(dd**2).sum(1)/w**2))
    return out
def _disk_field(Gd, X, r):
    A = Gd['A']; F = frac(Gd, X); F = F - np.floor(F); Xc = F @ A; out = np.zeros(len(X))
    for i in (-1, 0, 1, 2):
        for j in (-1, 0, 1, 2):
            p = np.array([i, j], float) @ A; out = np.maximum(out, np.exp(-(((Xc-p)**2).sum(1)/r**2)**2))
    return out
def _trig_field(Gd, X, terms):
    """terms: list of (m, n, c): sum over the point-group orbit of G = m b1 + n b2 of c cos(G.x), normalised by orbit size."""
    out = np.zeros(len(X)); Br = Gd['Brec']
    for m, n, c in terms:
        G0 = Br @ np.array([m, n], float); orb = []
        for g in Gd['PG']:
            Gg = g @ G0
            if not any(np.allclose(Gg, o) for o in orb): orb.append(Gg)
        for Gg in orb: out += c*np.cos(X @ Gg)/len(orb)
    return out
def _pc_field(Gd, X, disks):
    """disks: list of (cx, cy, r) Cartesian, orbit under PG and lattice; returns index of first disk containing x (+1), else 0."""
    A = Gd['A']; F = frac(Gd, X); F = F - np.floor(F); Xc = F @ A; out = np.zeros(len(X), int)
    for di, (cx, cy, r) in reversed(list(enumerate(disks))):
        for g in Gd['PG']:
            c = g @ np.array([cx, cy]); cf = np.linalg.solve(A.T, c); cf = cf - np.floor(cf)
            for i in (-1, 0, 1):
                for j in (-1, 0, 1):
                    p = (cf + [i, j]) @ A; inside = ((Xc - p)**2).sum(1) < r*r; out[inside] = di + 1
    return out
def make_eval(Gd, med):
    """returns f(X) -> (a, rho, V) arrays."""
    t = med['kind']
    if t in ('W', 'S'):
        segs = [(np.array(v, float) @ Gd['A'], s) for v, s in med['segs']]
        def f(X):
            Wf = _wire_field(Gd, X, segs, med.get('w', 0.05)); Df = _disk_field(Gd, X, med.get('r', 0.1))
            if t == 'W': return 1 + (med['Acon']-1)*Wf, 1 + (med['Rcon']-1)*Df, 0*Wf
            return np.ones(len(X)), np.ones(len(X)), med['V0']*(1-Wf) - med['Dw']*Df
        return f
    if t == 'R':
        def f(X):
            if med['op'] == 'TM':
                return np.exp(med['sig']*_trig_field(Gd, X, med['ta'])), np.exp(med['sig']*_trig_field(Gd, X, med['tr'])), np.zeros(len(X))
            return np.ones(len(X)), np.ones(len(X)), med['amp']*_trig_field(Gd, X, med['ta'])
        return f
    if t == 'P':
        def f(X):
            idx = _pc_field(Gd, X, med['disks'])
            if med['op'] == 'TM':
                av = np.array([1.0] + [d[0] for d in med['vals']]); rv = np.array([1.0] + [d[1] for d in med['vals']])
                return av[idx], rv[idx], np.zeros(len(X))
            vv = np.array([0.0] + [d[0] for d in med['vals']]); return np.ones(len(X)), np.ones(len(X)), vv[idx]
        return f
    raise ValueError(t)
# ---------- code A: plane waves ----------
class PW:
    def __init__(self, Gd, med, Rc, Nf=256):
        self.Gd = Gd; Br = Gd['Brec']; bmin = np.linalg.norm(Br[:, 0])
        R = int(Rc*1.3) + 2
        mn = [(m, n) for m in range(-R, R+1) for n in range(-R, R+1) if np.linalg.norm(Br @ np.array([m, n], float)) <= Rc*bmin + 1e-9]
        self.mn = np.array(mn); self.G = (Br @ self.mn.T).T
        s = np.arange(Nf)/Nf; S, T = np.meshgrid(s, s, indexing='ij')
        X = np.c_[S.ravel(), T.ravel()] @ Gd['A']
        a, rho, V = make_eval(Gd, med)(X)
        self.isS = med['kind'] == 'S' or med.get('op') == 'SCH'
        def ft(f):
            return np.fft.fft2(f.reshape(Nf, Nf))/Nf**2
        dm = self.mn[:, None, :] - self.mn[None, :, :]; im, inn = dm[..., 0] % Nf, dm[..., 1] % Nf
        self.ah = ft(a)[im, inn]; self.rh = ft(rho)[im, inn]; self.vh = ft(V)[im, inn]
        self.nw = len(mn)
    def eig(self, k, nev=1):
        Kp = self.G + np.asarray(k)[None]
        H = (Kp @ Kp.T)*self.ah + self.vh
        H = (H + H.conj().T)/2; Bm = (self.rh + self.rh.conj().T)/2
        return eigh(H, Bm, eigvals_only=True, subset_by_index=[0, nev-1])
# ---------- code B: finite differences ----------
class FD:
    def __init__(self, Gd, med, N):
        self.Gd = Gd; self.N = N; A = Gd['A']; h = 1.0/N; f = make_eval(Gd, med)
        I, J = np.meshgrid(np.arange(N), np.arange(N), indexing='ij'); I = I.ravel(); J = J.ravel()
        nodes = np.c_[I*h, J*h] @ A
        a0, rho, V = f(nodes)
        if Gd['g'] == 'p4':
            nb = [(1, 0), (0, 1)]; wfac = 1.0/h**2; area = 1.0
        else:
            nb = [(1, 0), (0, 1), (-1, 1)]; wfac = 1.0/(s3*h**2)*(2/s3); area = 1.0   # edge weight a/sqrt3 over node area sqrt3/2 h^2
        self.rows = []; self.cols = []; self.w = []; self.tr = []
        for di, dj in nb:
            mid = np.c_[(I + di/2)*h, (J + dj/2)*h] @ A
            am, _, _ = f(mid)
            I2 = I + di; J2 = J + dj
            self.rows.append(I*N + J); self.cols.append((I2 % N)*N + (J2 % N)); self.w.append(am*wfac)
            self.tr.append(np.c_[np.floor_divide(I2, N), np.floor_divide(J2, N)] @ A)
        self.diag = sum(np.bincount(r, w, N*N) + np.bincount(c, w, N*N) for r, c, w in zip(self.rows, self.cols, self.w)) + V
        self.rho = rho; self.minV = V.min(); self.V = V; self.nodes = nodes
        self.isS = med['kind'] == 'S' or med.get('op') == 'SCH'
    def eig(self, k, nev=1):
        N = self.N; k = np.asarray(k)
        R = [np.arange(N*N)]; C = [np.arange(N*N)]; Dv = [self.diag.astype(complex)]
        for r, c, w, t in zip(self.rows, self.cols, self.w, self.tr):
            ph = np.exp(1j*(t @ k))
            R += [r, c]; C += [c, r]; Dv += [-w*ph, -w*np.conj(ph)]
        K = sp.csc_matrix((np.concatenate(Dv), (np.concatenate(R), np.concatenate(C))), shape=(N*N, N*N))
        dm = 1/np.sqrt(self.rho); K = sp.diags(dm) @ K @ sp.diags(dm)
        # shift below the spectrum, scaled to the problem: Rayleigh quotient of the Bloch plane wave (an upper bound on lam_1)
        Xn = self.nodes; u = np.sqrt(self.rho)*np.exp(1j*(Xn @ k)); rq = float(np.real(np.vdot(u, K @ u))/np.real(np.vdot(u, u)))
        lb = min(0.0, float((self.V/self.rho).min())); sig = lb - 0.5*max(rq - lb, 1e-9)
        lu = splu((K - sig*sp.identity(N*N, format='csc')).tocsc())
        op = LinearOperator(K.shape, matvec=lambda x: lu.solve(x.astype(complex)), dtype=complex)
        vals = eigsh(K, k=nev, sigma=sig, which='LM', OPinv=op, return_eigenvectors=False, tol=1e-11, ncv=max(20, 2*nev+1), maxiter=20000)
        return np.sort(vals.real)
# ---------- IBZ machinery ----------
def bary(Gd, u, v):
    V = Gd['V']; u = min(max(u, 0.0), 1.0); v = min(max(v, 0.0), 1.0-u); return V[0] + u*(V[1]-V[0]) + v*(V[2]-V[0])
def dist(Gd, k):
    V = Gd['V']
    return min(abs((b-a)[0]*(k[1]-a[1]) - (b-a)[1]*(k[0]-a[0]))/np.linalg.norm(b-a) for a, b in ((V[0], V[1]), (V[1], V[2]), (V[0], V[2])))
def grid(Gd, M):
    P = []; onb = []
    for i in range(M+1):
        for j in range(M+1-i):
            P.append(bary(Gd, i/M, j/M)); onb.append(i == 0 or j == 0 or i+j == M)
    return np.array(P), np.array(onb)
