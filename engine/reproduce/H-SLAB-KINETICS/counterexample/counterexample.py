"""Counterexample to the 'if' side of H-SLAB-KINETICS (n = 2): a thin convex trapezoid beats the slab.

Rate law W1(u) = 0.3 * 101 u/(1 + 100 u) + 0.7 * Hill(u)/Hill(1), Hill(u) = u^32/(0.9^32 + u^32).
W1 is increasing on [0, 1], W1(0) = 0, W1(1) = 1, so the steady state is unique.
Body: symmetric trapezoid {0 <= x <= W, |y| <= s(x)}, s(x) = h1 + (h2 - h1) x/W, W = 60, h1 = 0.45, h2 = 2.5.
phi = 1, so the Aris modulus Phi = phi * L equals the Aris length L = area/perimeter.
Slab: 1-D problem on (-L, L) at the same phi (exact up to about 1e-12, by shooting from the centre).

2-D solver: mapped coordinates (zeta, eta), x = X(zeta) end-clustered, y = eta * s(x); Chebyshev collocation in eta,
Fornberg finite differences of order P in zeta, exact transformed Laplacian (mixed term included), damped Newton with
a sparse Jacobian; effectiveness by Clenshaw-Curtis x composite Boole quadrature.

Usage (each call is one resolution, under about 30 s; results are appended to results.txt and skipped if present):
    python3 counterexample.py run 100x16 6        # arguments: Nz x Ne, order P, map parameter alpha (default 0.9)
    python3 counterexample.py validate
    python3 counterexample.py table
Numerical evidence (double precision), not a computer-assisted proof.
"""
import sys, os, time
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

W, H1_, H2_, PHI = 60.0, 0.45, 2.5, 1.0
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results.txt')

# ---------------- rate law W1 and exact 1-D slab ----------------
A, NH = 0.9, 32
H1 = 1.0/(A**NH + 1.0)
def f(u):
    up = np.maximum(np.asarray(u, float), 0.0)
    return 0.3*101*up/(1+100*up) + 0.7*(up**NH/(A**NH+up**NH))/H1
def fp(u):
    u = np.asarray(u, float); up = np.maximum(u, 1e-300)
    d1 = 0.3*101/(1+100*up)**2
    d2 = 0.7/H1*NH*up**(NH-1)*A**NH/(A**NH+up**NH)**2
    return np.where(u > 0, d1+d2, 0.0)
def shoot(c, phi=1.0, law=None):
    law = law or f
    ev = lambda x, y: y[0]-1.0
    ev.terminal = True; ev.direction = 1
    s = solve_ivp(lambda x, y: [y[1], phi**2*law(y[0])], [0, 1e4], [c, 0.0], method='DOP853',
                  rtol=1e-13, atol=1e-15, events=ev, max_step=0.05)
    return s.t_events[0][0], s.y_events[0][0][1]
def slab(h, phi=1.0, law=None):
    """(c, q, eta) for half-thickness h"""
    g = lambda lc: shoot(1-np.exp(lc), phi, law)[0] - h
    # bracket in lc = log(1-c): h increases with lc
    lc_hi = np.log(1-1e-12)
    lc_lo = -30.0
    while g(lc_lo) > 0: lc_lo *= 2
    lc = brentq(g, lc_lo, lc_hi, xtol=1e-15, rtol=1e-15)
    c = 1-np.exp(lc)
    hh, q = shoot(c, phi, law)
    return c, q, q/(phi**2*h)

# ---------------- 2-D trapezoid solver ----------------

def fornberg(z0, x, m):
    n = len(x); c = np.zeros((m+1, n)); c1 = 1.0; c4 = x[0]-z0; c[0,0] = 1.0
    for i in range(1, n):
        mn = min(i, m); c2 = 1.0; c5 = c4; c4 = x[i]-z0
        for j in range(i):
            c3 = x[i]-x[j]; c2 *= c3
            if j == i-1:
                for k in range(mn, 0, -1): c[k,i] = c1*(k*c[k-1,i-1]-c5*c[k,i-1])/c2
                c[0,i] = -c1*c5*c[0,i-1]/c2
            for k in range(mn, 0, -1): c[k,j] = (c4*c[k,j]-k*c[k-1,j])/c3
            c[0,j] = c4*c[0,j]/c3
        c1 = c2
    return c[m]

def fd_mat(z, m, P):
    n = len(z); half = P//2 + (1 if m == 2 else 0)
    width = P + (1 if m == 2 else 0) + 1
    rows, cols, vals = [], [], []
    for i in range(n):
        lo = min(max(0, i-half), n-width)
        idx = np.arange(lo, lo+width)
        w = fornberg(z[i], z[idx], m)
        rows += [i]*width; cols += list(idx); vals += list(w)
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, n))

def cheb(N):
    x = np.cos(np.pi*np.arange(N+1)/N); c = np.r_[2, np.ones(N-1), 2]*(-1)**np.arange(N+1)
    X = np.tile(x, (N+1, 1)).T; dX = X-X.T
    Dm = np.outer(c, 1/c)/(dX+np.eye(N+1)); Dm -= np.diag(Dm.sum(1))
    return Dm, x

def ccw(N):
    th = np.pi*np.arange(N+1)/N; w = np.zeros(N+1); v = np.ones(N-1)
    if N % 2 == 0:
        w[0] = w[N] = 1/(N**2-1)
        for k in range(1, N//2): v -= 2*np.cos(2*k*th[1:-1])/(4*k*k-1)
        v -= np.cos(N*th[1:-1])/(N**2-1)
    else:
        w[0] = w[N] = 1/N**2
        for k in range(1, (N-1)//2+1): v -= 2*np.cos(2*k*th[1:-1])/(4*k*k-1)
    w[1:-1] = 2*v/N
    return w

def boole(n):  # composite Boole weights on n+1 uniform points, spacing 1, n % 4 == 0
    assert n % 4 == 0
    w = np.zeros(n+1); b = np.array([7, 32, 12, 32, 7])*2/45
    for k in range(0, n, 4): w[k:k+5] += b
    return w

def solve(f, fp, W, h1, h2, phi, Nz=400, Ne=32, P=6, alpha=0.9, u0=None, tol=1e-12, verbose=False, src=None, bc=None):
    z = np.linspace(0, 1, Nz+1)
    X = W*(z - alpha*np.sin(2*np.pi*z)/(2*np.pi)); Xp = W*(1-alpha*np.cos(2*np.pi*z)); Xpp = W*2*np.pi*alpha*np.sin(2*np.pi*z)
    De, e = cheb(Ne); De2 = De @ De
    sig = (h2-h1)/W; s = h1 + sig*X
    Z, E = np.meshgrid(np.arange(Nz+1), e, indexing='ij')
    S = s[Z]; XP = Xp[Z]; XPP = Xpp[Z]
    zx = 1/XP; zxx = -XPP/XP**3; ex = -E*sig/S; exx = 2*E*sig**2/S**2; ey = 1/S
    Dz = fd_mat(z, 1, P); Dzz = fd_mat(z, 2, P)
    Iz = sp.identity(Nz+1); Ie = sp.identity(Ne+1)
    Kz = sp.kron(Dz, Ie); Kzz = sp.kron(Dzz, Ie); Ke = sp.kron(Iz, sp.csr_matrix(De)); Kee = sp.kron(Iz, sp.csr_matrix(De2))
    Kze = sp.kron(Dz, sp.csr_matrix(De))
    dg = lambda a: sp.diags(a.ravel())
    Lap = dg(zx**2)@Kzz + dg(2*zx*ex)@Kze + dg(ex**2+ey**2)@Kee + dg(zxx)@Kz + dg(exx)@Ke
    Lap = Lap.tocsr()
    bnd = ((Z == 0) | (Z == Nz) | (np.abs(E) == 1)).ravel(); inn = ~bnd
    u = np.ones((Nz+1)*(Ne+1)) if u0 is None else u0.copy()
    XX = X[Z].ravel(); YY = (E*S).ravel()
    u[bnd] = 1.0 if bc is None else bc(XX[bnd], YY[bnd])
    g = 0.0 if src is None else src(XX[inn], YY[inn])
    Li = Lap[inn][:, inn]
    for it in range(60):
        R = Lap[inn] @ u - phi**2*f(u[inn]) - g
        nr = np.abs(R).max()
        if verbose: print(it, nr)
        if it > 0 and (nr < tol or np.abs(du).max() < 1e-13): break
        J = (Li - phi**2*sp.diags(fp(u[inn]))).tocsc()
        du = spl.spsolve(J, -R)
        lam = 1.0
        while lam > 1e-3:
            ut = u.copy(); ut[inn] += lam*du
            Rt = Lap[inn] @ ut - phi**2*f(ut[inn]) - g
            if np.abs(Rt).max() < (1-0.3*lam)*nr or nr < 1e-8: break
            lam /= 2
        u = ut
    else:
        raise RuntimeError('Newton did not converge, residual %g' % nr)
    # volume quadrature
    we = ccw(Ne); wz = boole(Nz)/Nz
    F = f(u).reshape(Nz+1, Ne+1)
    col = (F*we[None, :]).sum(1)*s*Xp  # int over y = s * int over eta
    Iv = (wz*col).sum()
    area = W*(h1+h2)
    per = 2*W*np.sqrt(1+sig**2) + 2*h1 + 2*h2
    return dict(u=u, XX=XX, YY=YY, Nz=Nz, Ne=Ne, eta=Iv/area, L=area/per, area=area, per=per, it=it, res=nr)

# ---------------- driver ----------------
def done():
    if not os.path.exists(OUT): return {}
    d = {}
    for line in open(OUT):
        k = line.split()[0]; d[k] = line.rstrip('\n')
    return d

def run(res, P, alpha=0.9):
    key = '%s_P%d_a%g' % (res, P, alpha)
    if key in done():
        print('already done:', done()[key]); return
    Nz, Ne = map(int, res.split('x'))
    t = time.time()
    r = solve(f, fp, W, H1_, H2_, PHI, Nz=Nz, Ne=Ne, P=P, alpha=alpha)
    c, q, es = slab(r['L'], PHI)
    line = '%s Nz=%d Ne=%d P=%d alpha=%g Phi=L=%.6f eta_trap=%.10f eta_slab=%.10f gain=%+.6f%% newton_it=%d residual=%.1e' % (
        key, Nz, Ne, P, alpha, r['L'], r['eta'], es, 100*(r['eta']/es-1), r['it'], r['res'])
    with open(OUT, 'a') as fh: fh.write(line + '\n')
    print(line, ' (%.1f s)' % (time.time()-t))

def validate():
    # slab shooting with f = u against the closed form tanh(phi h)/(phi h)
    for h, ph in ((1.0, 1.0), (2.5, 3.0)):
        c, q, e = slab(h, ph, law=lambda u: np.asarray(u, float))
        print('validate slab f = u, h = %g, phi = %g: eta = %.15f, exact %.15f, error %.1e' % (
            h, ph, e, np.tanh(ph*h)/(ph*h), abs(e-np.tanh(ph*h)/(ph*h))))

def table():
    d = done()
    print('W = %g, h1 = %g, h2 = %g, phi = %g, law W1' % (W, H1_, H2_, PHI))
    print('%-20s %-14s %-14s %-11s' % ('Nz x Ne, P, alpha', 'eta_trapezoid', 'eta_slab', 'gain'))
    for k, line in d.items():
        kv = dict(p.split('=', 1) for p in line.split()[1:])
        print('%-20s %-14s %-14s %-11s' % (k.replace('_P', ', P').replace('_a', ', alpha '), kv['eta_trap'], kv['eta_slab'], kv['gain']))

if __name__ == '__main__':
    if sys.argv[1] == 'run': run(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 6,
                                  float(sys.argv[4]) if len(sys.argv) > 4 else 0.9)
    elif sys.argv[1] == 'validate': validate()
    else: table()
