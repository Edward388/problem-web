#!/usr/bin/env python3
"""Code A for H-SLAB-KINETICS (r87 maths head C), first case n = 2.
Cartesian finite differences, Shortley-Weller boundary treatment (level-set crossings by bisection), cut-cell area weights
(8x8 subsampling), Newton continuation in Phi. Slab by quadrature of X(c). Every shape has area/perimeter = 1, so phi = Phi.
Usage: python3 slabA.py run SHAPE LAW H OUTDIR      (resumable: processes grid points until about 22 s, saves state, exits;
                                                   prints DONE when all 16 grid points are written)
       python3 slabA.py slab OUTFILE               (slab values for all laws and grid points)
       python3 slabA.py validate H                 (f = u on the disc against the Bessel formula)
"""
import sys, os, json, time, math
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
from scipy.special import ellipe, i0e, i1e
from scipy.integrate import quad
from scipy.optimize import brentq

T0 = time.time()
GLX, GLW = np.polynomial.legendre.leggauss(48)
GRID = [0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.2, 1.4, 1.7, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0]

# ---------------- rate laws ----------------
def mm(K):
    f = lambda u: (1 + K) * u / (1 + K * u)
    df = lambda u: (1 + K) / (1 + K * u) ** 2
    def G(u):
        # (1+K)/K^2 * (x - log1p(x)), x = K u; series for small |x| avoids cancellation
        x = K * np.asarray(u, float)
        ser = x * x / 2 - x ** 3 / 3 + x ** 4 / 4 - x ** 5 / 5 + x ** 6 / 6
        ex = x - np.log1p(x)
        return (1 + K) / K ** 2 * np.where(np.abs(x) < 1e-3, ser, ex)
    return f, df, G
def lh(K):
    c = (1 + K) ** 2
    f = lambda u: c * u / (1 + K * u) ** 2
    df = lambda u: c * (1 - K * u) / (1 + K * u) ** 3
    def G(u):
        # c/K^2 * (log1p(x) + 1/(1+x) - 1), x = K u; series sum_{k>=2} (-1)^k (k-1) x^k / k for small x
        x = K * np.asarray(u, float)
        ser = x * x / 2 - 2 * x ** 3 / 3 + 3 * x ** 4 / 4 - 4 * x ** 5 / 5 + 5 * x ** 6 / 6
        ex = np.log1p(x) + 1 / (1 + x) - 1
        return c / K ** 2 * np.where(np.abs(x) < 1e-3, ser, ex)
    return f, df, G
LAWS = {
    'P2': (lambda u: u * u, lambda u: 2 * u, lambda u: u ** 3 / 3),
    'P05': (lambda u: np.sqrt(np.maximum(u, 0)), lambda u: 0.5 / np.sqrt(np.maximum(u, 1e-14)),
            lambda u: 2.0 / 3.0 * np.maximum(u, 0) ** 1.5),
    'Z': None,
    'MM1': mm(1.0), 'MM10': mm(10.0), 'MMm05': mm(-0.5), 'LH1': lh(1.0), 'LH10': lh(10.0),
    'LIN': (lambda u: u, lambda u: np.ones_like(u), lambda u: u * u / 2),
}
MONO = {'P2', 'P05', 'Z', 'MM1', 'MM10', 'MMm05', 'LH1', 'LIN'}

def Gfun(law):
    if law == 'Z':
        return lambda u: np.maximum(u, 0.0)
    return LAWS[law][2]

# ---------------- slab ----------------
def X_of_c(G, c):
    Gc = G(c)
    def integrand(s):
        u = c + (1 - c) * s * s
        d = 2 * (G(u) - Gc)
        return 2 * (1 - c) * s / math.sqrt(d) if d > 0 else 0.0
    # near-singular peak of width about sqrt(c) at s = 0: split at geometric breakpoints
    bps = [0.0]
    s = math.sqrt(max(c, 1e-300)) / max(1 - c, 1e-300) ** 0.5
    while s < 1:
        if s > bps[-1]:
            bps.append(s)
        s *= 16.0
    bps.append(1.0)
    # Gauss-Legendre (48 nodes) on each breakpoint interval, vectorised
    lo = np.array(bps[:-1]); hi = np.array(bps[1:])
    s = (0.5 * (hi - lo))[:, None] * GLX[None, :] + (0.5 * (hi + lo))[:, None]
    u = c + (1 - c) * s * s
    dG = 2 * (G(u) - Gc)
    val = np.where(dG > 0, 2 * (1 - c) * s / np.sqrt(np.where(dG > 0, dG, 1.0)), 0.0)
    return float(np.sum((0.5 * (hi - lo))[:, None] * GLW[None, :] * val))

def slab_values(law):
    G = Gfun(law)
    G1 = float(G(1.0))
    cs = np.unique(np.concatenate([np.logspace(-200, -1, 160), np.linspace(0.1, 0.999, 180), 1 - np.logspace(-3, -9, 25)]))
    Xs = np.array([X_of_c(G, c) for c in cs])
    dead = law in ('P05', 'Z')
    X0 = X_of_c(G, 0.0) if dead else float('inf')
    out = {}
    for P in GRID:
        cands = []
        g = Xs - P
        for i in range(len(cs) - 1):
            if g[i] == 0:
                cands.append(cs[i])
            elif g[i] * g[i + 1] < 0:
                cands.append(brentq(lambda c: X_of_c(G, c) - P, cs[i], cs[i + 1], xtol=1e-14, rtol=1e-13))
        etas = [math.sqrt(2 * (G1 - float(G(c)))) / P for c in cands]
        if dead and P >= X0:
            etas.append(math.sqrt(2 * G1) / P)
        if not etas and P < Xs[-1]:
            etas.append(1.0)
        out[P] = {'eta_max': max(etas), 'n_states': len(etas), 'all': etas}
    return out

# ---------------- shapes (area/perimeter = 1) ----------------
def polygon(verts):
    verts = np.asarray(verts, float)
    n = len(verts)
    N = []; C = []
    for i in range(n):
        p, q = verts[i], verts[(i + 1) % n]
        e = q - p
        nrm = np.array([e[1], -e[0]]) / np.hypot(*e)  # outward for counterclockwise order
        N.append(nrm); C.append(nrm @ p)
    N = np.array(N); C = np.array(C)
    def g(x, y):
        return np.max(np.outer(x, N[:, 0]) + np.outer(y, N[:, 1]) - C[None, :], axis=1)
    area = 0.5 * abs(sum(verts[i, 0] * verts[(i + 1) % n, 1] - verts[(i + 1) % n, 0] * verts[i, 1] for i in range(n)))
    per = sum(np.hypot(*(verts[(i + 1) % n] - verts[i])) for i in range(n))
    return g, verts[:, 0].min(), verts[:, 0].max(), verts[:, 1].min(), verts[:, 1].max(), area, per

def ellipse(k):
    # semi-axes a, a/k; area pi a^2/k; perimeter 4 a E(e^2), e^2 = 1 - 1/k^2
    P1 = 4 * ellipe(1 - 1.0 / k ** 2)
    a = P1 * k / math.pi  # area/perimeter = (pi a/k)/P1 = 1
    b = a / k
    g = lambda x, y: (x / a) ** 2 + (y / b) ** 2 - 1
    return g, -a, a, -b, b, math.pi * a * b, a * P1

def shape(name):
    if name == 'disc':
        return ellipse(1.0)
    if name == 'ell2':
        return ellipse(2.0)
    if name == 'ell4':
        return ellipse(4.0)
    if name == 'square':
        return polygon([(-2, -2), (2, -2), (2, 2), (-2, 2)])
    if name == 'tri':
        s = 4 * math.sqrt(3)
        return polygon([(-s / 2, -s * math.sqrt(3) / 6), (s / 2, -s * math.sqrt(3) / 6), (0, s * math.sqrt(3) / 3)])
    if name == 'hex':
        s = 4 / math.sqrt(3)
        return polygon([(s * math.cos(t), s * math.sin(t)) for t in np.arange(6) * math.pi / 3])
    raise ValueError(name)

def build(name, h):
    g, x0, x1, y0, y1, area, per = shape(name)
    assert abs(area / per - 1) < 1e-9, (name, area / per)
    xs = np.arange(math.floor(x0 / h) - 1, math.ceil(x1 / h) + 2) * h
    ys = np.arange(math.floor(y0 / h) - 1, math.ceil(y1 / h) + 2) * h
    X, Y = np.meshgrid(xs, ys, indexing='ij')
    gx = g(X.ravel(), Y.ravel()).reshape(X.shape)
    inside = gx < 0
    idx = -np.ones(X.shape, int)
    idx[inside] = np.arange(inside.sum())
    n = int(inside.sum())
    I, J = np.nonzero(inside)
    rows = []; cols = []; vals = []
    b = np.zeros(n)
    diag = np.zeros(n)
    def theta(i, j, di, dj):
        # fraction of h from interior node (i,j) to boundary toward (i+di, j+dj), by bisection on g
        px, py = xs[i], ys[j]
        lo = np.zeros(len(i)); hi = np.ones(len(i))
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            inn = g(px + mid * di * h, py + mid * dj * h) < 0
            lo = np.where(inn, mid, lo); hi = np.where(inn, hi, mid)
        return np.maximum(0.5 * (lo + hi), 1e-6)
    me = idx[I, J]
    for axis in (0, 1):
        di, dj = (1, 0) if axis == 0 else (0, 1)
        nbP_in = inside[I + di, J + dj]; nbM_in = inside[I - di, J - dj]
        tP = np.ones(n); tM = np.ones(n)
        m = ~nbP_in
        if m.any():
            tP[m] = theta(I[m], J[m], di, dj)
        m = ~nbM_in
        if m.any():
            tM[m] = theta(I[m], J[m], -di, -dj)
        hP = tP * h; hM = tM * h
        cP = 2.0 / (hP * (hP + hM)); cM = 2.0 / (hM * (hP + hM))
        diag -= cP + cM
        m = nbP_in
        rows.append(me[m]); cols.append(idx[I[m] + di, J[m] + dj]); vals.append(cP[m])
        b[~m] += cP[~m] * 1.0
        m = nbM_in
        rows.append(me[m]); cols.append(idx[I[m] - di, J[m] - dj]); vals.append(cM[m])
        b[~m] += cM[~m] * 1.0
    rows.append(me); cols.append(me); vals.append(diag)
    A = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
    # cut-cell weights: 8x8 subsampling of each cell [x-h/2, x+h/2] x [y-h/2, y+h/2]
    sub = (np.arange(8) + 0.5) / 8 - 0.5
    SX, SY = np.meshgrid(sub * h, sub * h, indexing='ij')
    near = np.abs(gx) < 1e9  # all nodes, but full cells decided fast below
    W = np.zeros(X.shape)
    # cells whose 4 corners and centre are inside: full; outside far: zero; else subsample
    corner_in = np.ones(X.shape, bool); corner_out = np.ones(X.shape, bool)
    for cx in (-0.5, 0.5):
        for cy in (-0.5, 0.5):
            gc = g((X + cx * h).ravel(), (Y + cy * h).ravel()).reshape(X.shape) < 0
            corner_in &= gc; corner_out &= ~gc
    W[corner_in] = h * h
    mixed = ~corner_in & ~corner_out
    # convex shape: a cell with all corners outside can still meet a thin sliver only near vertices; include neighbours of mixed
    mI, mJ = np.nonzero(mixed | (~corner_in & (gx < 0)))
    px = (X[mI, mJ][:, None] + SX.ravel()[None, :]).ravel()
    py = (Y[mI, mJ][:, None] + SY.ravel()[None, :]).ravel()
    frac = (g(px, py) < 0).reshape(len(mI), 64).mean(axis=1)
    W[mI, mJ] = frac * h * h
    w_in = W[inside]
    w_out = W[~inside].sum()
    return dict(A=A, b=b, n=n, w_in=w_in, w_out=w_out, area=area, Wsum=W.sum(), h=h)

def eta_of(M, u, law, P):
    if law == 'Z':
        r = np.clip((M['A'] @ u + M['b']) / P ** 2, 0, 1)
        return (M['w_in'] @ r + M['w_out']) / M['Wsum']
    f = LAWS[law][0]
    return (M['w_in'] @ f(u) + M['w_out'] * 1.0) / M['Wsum']

def newton(M, u, law, P, maxit=80):
    f, df, _ = LAWS[law]
    A, b = M['A'], M['b']
    P2 = P * P
    dscale = 1.0 / np.abs(A.diagonal())   # residual measured in units of u (row-scaled), robust to tiny Shortley-Weller gaps
    def res(v):
        return A @ v + b - P2 * f(v)
    r = res(u); nr = np.max(np.abs(r) * dscale)
    for it in range(maxit):
        if nr < 1e-12:
            return u, True, nr
        Jm = A - sp.diags(P2 * df(u))
        du = spl.spsolve(Jm.tocsc(), -r)
        t = 1.0
        while True:
            v = np.clip(u + t * du, 0.0, 1.0)
            rv = res(v); nv = np.max(np.abs(rv) * dscale)
            if nv < nr or t < 1e-4:
                break
            t *= 0.5
        u, r, nr = v, rv, nv
    return u, nr < 1e-12, nr

def pdas(M, u, P, maxit=200):
    A, b = M['A'], M['b']
    n = M['n']; P2 = P * P
    act = u <= 0
    for it in range(maxit):
        ina = ~act
        v = np.zeros(n)
        if ina.any():
            Aii = A[ina][:, ina].tocsc()
            v[ina] = spl.spsolve(Aii, P2 - b[ina])
        mu = P2 - (A @ v + b)
        new_act = (mu - 1.0 * v) > 0
        # keep consistent: nodes with v < 0 become active
        new_act |= v < 0
        if np.array_equal(new_act, act):
            ok = (v >= -1e-12).all() and (mu[act] >= -1e-9 * P2).all()
            return np.maximum(v, 0), bool(ok), it
        act = new_act
    return np.maximum(v, 0), False, maxit

def run(shape_name, law, h, outdir):
    os.makedirs(outdir, exist_ok=True)
    tag = f"{shape_name}_{law}_{h:g}"
    outf = os.path.join(outdir, tag + '.jsonl')
    stf = os.path.join(outdir, tag + '_state.npz')
    M = build(shape_name, h)
    done = set()
    if os.path.exists(outf):
        for line in open(outf):
            dct = json.loads(line); done.add((dct['Phi'], dct['sweep']))
    if law == 'LH10':
        sweeps = [('up', list(np.geomspace(0.05, 14.0, 120)) ), ('down', list(np.geomspace(14.0, 0.05, 120)))]
    else:
        sweeps = [('up', sorted(set([0.05] + GRID + list(np.geomspace(0.05, 10.0, 20)))))]
    st = dict(np.load(stf)) if os.path.exists(stf) else {}
    for sw, path in sweeps:
        key = 'u_' + sw; posk = 'pos_' + sw
        pos = int(st.get(posk, 0))
        if sw == 'up':
            u = st.get(key, np.ones(M['n']))
        else:
            u = st.get(key, np.full(M['n'], 1e-3))
        while pos < len(path):
            if time.time() - T0 > float(os.environ.get('A_PAUSE', '16')):
                st[key] = u; st[posk] = pos
                np.savez(stf, **st)
                print('PAUSE', tag, sw, pos); return
            P = float(path[pos])
            if law == 'Z':
                u2, ok, info = pdas(M, u, P)
            else:
                u2, ok, info = newton(M, u, law, P)
            on_grid = [G for G in GRID if abs(G - P) < 1e-12]
            if sw == 'down' and not ok:
                # no solution continued from above: restart from a small guess
                u2, ok, info = newton(M, np.full(M['n'], 1e-3), law, P)
            if ok or sw == 'up':
                u = u2 if ok else u
            if law == 'LH10':
                # record every grid point that this sweep passes within its step
                pass
            rec_P = None
            for G in GRID:
                if (law != 'LH10' and abs(G - P) < 1e-12):
                    rec_P = G
            if law == 'LH10':
                # sweeps use geometric steps; solve exactly at grid points crossed between path[pos-1] and P
                prev = float(path[pos - 1]) if pos > 0 else P
                lo_, hi_ = min(prev, P), max(prev, P)
                for G in (GRID if sw == 'up' else GRID[::-1]):
                    if lo_ < G <= hi_ or (pos == 0 and G == P):
                        if (G, sw) in done:
                            continue
                        uG, okG, infoG = newton(M, u, law, G)
                        rec = dict(shape=shape_name, law=law, h=h, Phi=G, sweep=sw, eta=float(eta_of(M, uG, law, G)),
                                   converged=bool(okG), resid=float(infoG), n=M['n'])
                        open(outf, 'a').write(json.dumps(rec) + '\n'); done.add((G, sw))
            elif rec_P is not None and (rec_P, sw) not in done:
                rec = dict(shape=shape_name, law=law, h=h, Phi=rec_P, sweep=sw, eta=float(eta_of(M, u2, law, P)),
                           converged=bool(ok), resid=float(info), n=M['n'])
                open(outf, 'a').write(json.dumps(rec) + '\n'); done.add((rec_P, sw))
            pos += 1
        st[key] = u; st[posk] = pos
    np.savez(stf, **st)
    print('DONE', tag)

def validate(h):
    M = build('disc', h)
    u = np.ones(M['n']); out = []
    for P in [0.1, 1.0, 3.0, 10.0]:
        u, ok, info = newton(M, u, 'LIN', P)
        x = 2 * P  # phi R with R = 2
        exact = 2 * i1e(x) / (x * i0e(x))
        out.append((P, float(eta_of(M, u, 'LIN', P)), exact, ok))
    print(json.dumps(out))

if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'run':
        run(sys.argv[2], sys.argv[3], float(sys.argv[4]), sys.argv[5])
    elif cmd == 'slab':
        res = {law: {str(P): v for P, v in slab_values(law).items()} for law in sys.argv[3:]}
        json.dump(res, open(sys.argv[2], 'w'), indent=1)
        print('DONE slab')
    elif cmd == 'validate':
        validate(float(sys.argv[2]))
