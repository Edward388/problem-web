"""Code A for H-RING-ONE' step 2: scipy DOP853, section x1 = x1*, x1' > 0, shooting + Newton (24 seeds),
pseudo-arclength continuation of the section fixed point. Decision rule fixed before computing."""
import sys, json, math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from grid import points, SIGN

RT, AT = 1e-11, 1e-13

def link(kind, m):
    if kind == 'hill':
        return (lambda u: 1.0 / (1.0 + max(u, 0.0) ** m),
                lambda u: -m * max(u, 1e-300) ** (m - 1) / (1.0 + max(u, 0.0) ** m) ** 2, 1.0)
    if kind == 'lin':
        return (lambda u: u, lambda u: 1.0, None)
    if kind == 'ppc':
        g = lambda u: 1 + u - u * u + u ** 3
        gp = lambda u: 1 - 2 * u + 3 * u * u
        return (lambda u: 1.0 / (1.0 + g(max(u, 0.0)) ** m),
                lambda u: -m * g(max(u, 0.0)) ** (m - 1) * gp(max(u, 0.0)) / (1.0 + g(max(u, 0.0)) ** m) ** 2, 1.0)

class Ring:
    def __init__(s, P):
        s.P = P; s.A = P['A']; s.d = P['d']; s.L = [link(k, P['m']) for k in P['kinds']]
    def rhs(s, t, x):
        return [s.A[i] * s.L[i][0](x[i - 1]) - s.d[i] * x[i] for i in range(3)]
    def jac(s, x):
        J = np.zeros((3, 3))
        for i in range(3):
            J[i, i] = -s.d[i]; J[i, (i - 1) % 3] = s.A[i] * s.L[i][1](x[i - 1])
        return J
    def equilibrium(s):
        def chain(x1):
            x2 = s.A[1] * s.L[1][0](x1) / s.d[1]; x3 = s.A[2] * s.L[2][0](x2) / s.d[2]
            return np.array([x1, x2, x3])
        phi = lambda x1: s.A[0] * s.L[0][0](chain(x1)[2]) / s.d[0] - x1
        hi = s.A[0] / s.d[0] * 1.0000001
        x1 = brentq(phi, 0.0, hi, xtol=1e-16, rtol=1e-15, maxiter=500)
        return chain(x1)
    def bounds(s):
        B = [s.A[0] / s.d[0], 0, 0]
        for i in (1, 2):
            sup = s.L[i][2] if s.L[i][2] is not None else B[i - 1]
            B[i] = s.A[i] * sup / s.d[i]
        return np.array(B)

class Strogatz:
    """Strogatz Sec. 8.2 subcritical Hopf, b = 0, Cartesian, plus z' = -z. Control only."""
    def __init__(s, mu, om=1.0):
        s.mu = mu; s.om = om
    def rhs(s, t, x):
        r2 = x[0] ** 2 + x[1] ** 2; g = s.mu + r2 - r2 * r2
        return [x[0] * g - s.om * x[1], x[1] * g + s.om * x[0], -x[2]]
    def jac(s, x):
        r2 = x[0] ** 2 + x[1] ** 2; g = s.mu + r2 - r2 * r2; gr = 1 - 2 * r2
        return np.array([[g + 2 * x[0] ** 2 * gr, 2 * x[0] * x[1] * gr - s.om, 0],
                         [2 * x[0] * x[1] * gr + s.om, g + 2 * x[1] ** 2 * gr, 0], [0, 0, -1.0]])
    def equilibrium(s):
        return np.zeros(3)
    def bounds(s):
        return np.array([1.2, 1.2, 1.0])

def margin(R, xs):
    if isinstance(R, Strogatz): return R.mu
    K = 1.0
    for i in range(3):
        K *= R.A[i] * abs(R.L[i][1](xs[i - 1]))
    d = R.d; a2 = sum(d); a1 = d[0] * d[1] + d[0] * d[2] + d[1] * d[2]; a0 = d[0] * d[1] * d[2] + K
    return (a0 - a2 * a1) / (a2 * a1)

class Sec:
    def __init__(s, R, xs):
        s.R = R; s.xs = xs; s.n = 0
        w = np.linalg.eigvals(R.jac(xs))
        s.lam = max(w.real); top = w[np.argmax(w.real)]
        s.Test = 2 * math.pi / max(abs(top.imag), 1e-6); s.Tmax = 200 * s.Test
        s.scale = max(np.linalg.norm(xs[1:]), 1e-3 * np.linalg.norm(R.bounds()))
    def _run(s, x0, direction, tmax=None):
        e = lambda t, x: x[0] - s.xs[0]
        e.terminal = True; e.direction = direction
        sol = solve_ivp(s.R.rhs, (0, tmax or s.Tmax), x0, method='DOP853', rtol=RT, atol=AT, events=e)
        s.n += 1
        if sol.status != 1 or len(sol.t_events[0]) == 0:
            return None, None
        return sol.y_events[0][0], sol.t_events[0][0]
    def to_section(s, x0):
        y, t = s._run(np.asarray(x0, float), +1)
        return None if y is None else y[1:]
    def P(s, q):
        x0 = np.array([s.xs[0], q[0], q[1]])
        if s.R.rhs(0, x0)[0] <= 0:
            return None, None
        y1, t1 = s._run(x0, -1)
        if y1 is None: return None, None
        y2, t2 = s._run(y1, +1)
        if y2 is None: return None, None
        return y2[1:], t1 + t2
    def newton(s, q, maxit=12):
        q = np.array(q, float)
        for it in range(maxit + 1):
            Pq, T = s.P(q)
            if Pq is None: return None
            G = Pq - q; r = np.linalg.norm(G)
            if r < 1e-9 * s.scale: return q, T, r
            if it == maxit: return None
            dl = 1e-6 * max(s.scale, np.linalg.norm(q)); DG = np.zeros((2, 2))
            for j in range(2):
                qq = q.copy(); qq[j] += dl
                Pj, _ = s.P(qq)
                if Pj is None: return None
                DG[:, j] = (Pj - qq - G) / dl
            try:
                st = -np.linalg.solve(DG, G)
            except np.linalg.LinAlgError:
                return None
            lam = 1.0
            for _ in range(6):
                qn = q + lam * st
                Pn, _ = s.P(qn)
                if Pn is not None and np.linalg.norm(Pn - qn) < r: break
                lam /= 2
            q = qn
        return None
    def converge(s, x0):
        tr = (math.log(100.0) + 5) / s.lam + 20 * s.Test if s.lam > 1e-3 / s.Test else 40 * s.Test
        sol = solve_ivp(s.R.rhs, (0, tr), x0, method='DOP853', rtol=1e-9, atol=1e-12)
        s.n += 1
        q = s.to_section(sol.y[:, -1])
        if q is None: return None
        if np.linalg.norm(q - s.xs[1:]) < 1e-3 * s.scale: return None
        for k in range(60):
            Pq, T = s.P(q)
            if Pq is None: return None
            dq = np.linalg.norm(Pq - q); q = Pq
            if dq < 1e-5 * s.scale: break
        return s.newton(q)
    def floquet(s, q, T):
        R = s.R
        def var(t, y):
            x = y[:3]; Phi = y[3:].reshape(3, 3)
            return np.concatenate([R.rhs(t, x), (R.jac(x) @ Phi).ravel()])
        y0 = np.concatenate([[s.xs[0], q[0], q[1]], np.eye(3).ravel()])
        sol = solve_ivp(var, (0, T), y0, method='DOP853', rtol=RT, atol=AT)
        return list(np.linalg.eigvals(sol.y[3:, -1].reshape(3, 3)))
    def level(s, q, T, sg):
        sol = solve_ivp(s.R.rhs, (0, T), [s.xs[0], q[0], q[1]], method='DOP853', rtol=1e-10, atol=1e-12,
                        t_eval=np.linspace(0, T, 600)[1:-1])
        best = 0
        for x in sol.y.T:
            z = [sg[i] * (x[i] - s.xs[i]) for i in range(3)]
            seq = [v for v in z + [-z[0]] if abs(v) > 1e-12]
            best = max(best, sum(1 for a, b in zip(seq, seq[1:]) if a * b < 0))
        return best

def analyse(P, seed=1, R=None):
    R = R or Ring(P); xs = R.equilibrium(); mg = margin(R, xs)
    out = dict(fam=P['fam'], idx=P['idx'], code='A', margin=mg, xstar=list(xs))
    if P['fam'] not in 'CS' and mg < 0:
        out.update(verdict='OUT_OF_SCOPE', ncycles=0); return out
    S = Sec(R, xs); rng = np.random.default_rng(seed); B = R.bounds()
    starts = []
    for _ in range(3):
        v = rng.normal(size=3); v /= np.linalg.norm(v)
        starts.append(xs * (1 + 1e-2 * v) if np.linalg.norm(xs) > 0 else 1e-2 * v)
    starts += [0.95 * B, np.array([0.01, 0.95, 0.01]) * B, np.array([0.95, 0.01, 0.95]) * B]
    cyc = []; fails = 0; conv = []
    def add(res):
        q, T, r = res
        for c in cyc:
            if np.linalg.norm(c[0] - q) <= 1e-6 * max(np.linalg.norm(q), S.scale): return c
        cyc.append([q, T, r]); return cyc[-1]
    for x0 in starts:
        res = S.converge(x0)
        if res is None: fails += 1
        else: conv.append(add(res)[0])
    out['seeds_tried'] = 0; out['seeds_conv'] = 0
    if cyc:
        e = xs[1:]; qs = cyc[0][0]; v = qs - e; nv = np.array([-v[1], v[0]])
        for sv in (0.05, 0.15, 0.3, 0.5, 0.7, 0.9, 1.3, 2.0):
            for tv in (-0.3, 0.0, 0.3):
                q0 = e + sv * v + tv * nv
                if P['fam'] != 'S' and q0.min() <= 0: continue
                out['seeds_tried'] += 1
                res = S.newton(q0)
                if res is None: continue
                if np.linalg.norm(res[0] - e) < 1e-4 * S.scale: continue
                out['seeds_conv'] += 1
                add(res)
    info = []
    for q, T, r in sorted(cyc, key=lambda c: np.linalg.norm(c[0] - xs[1:])):
        mu = S.floquet(q, T)
        k = int(np.argmin([abs(z - 1) for z in mu])); rest = [z for i, z in enumerate(mu) if i != k]
        info.append(dict(q=list(q), period=T, resid=r, triv=abs(mu[k] - 1), mults=[abs(z) for z in rest],
                         radius=float(np.linalg.norm(np.array([s_ - x_ for s_, x_ in zip([xs[0], q[0], q[1]], xs)]))),
                         level=S.level(q, T, SIGN.get(P['fam'], (1, 1, 1)))))
    out.update(ncycles=len(cyc), cycles=info, start_fail=fails, nreturn=S.n)
    if P['fam'] in 'CS':
        out['verdict'] = 'CONTROL'
    elif len(cyc) >= 2:
        out['verdict'] = 'NO_CANDIDATE'
    elif (len(cyc) == 1 and fails == 0 and mg > 1e-9 and info[0]['triv'] < 1e-4 and max(info[0]['mults']) < 1 - 1e-6
          and info[0]['level'] == 1):
        out['verdict'] = 'YES'
    else:
        out['verdict'] = 'UNDECIDED'
    return out

def make_ring(kind, base, lam):
    if kind == 'S': return Strogatz(lam)
    if kind == 'Ra': return Ring(dict(base, A=tuple(lam * base['d'][i] * (1, 2, 0.5)[i] for i in range(3))))
    if kind == 'Gp': return Ring(dict(base, m=lam))

def Gfun(kind, base, q, lam):
    R = make_ring(kind, base, lam); xs = R.equilibrium(); S = Sec(R, xs)
    Pq, T = S.P(q)
    if Pq is None: return None, None, None
    return Pq - q, T, xs

def continuation(kind, base, lam0, dlam0, lam_lo, lam_hi, maxstep=60, start=None):
    """Pseudo-arclength on (q, lam) for G(q, lam) = P_lam(q) - q; folds = sign change of dlam/ds."""
    R = make_ring(kind, base, lam0); xs = R.equilibrium(); S = Sec(R, xs)
    if start is None:
        rng = np.random.default_rng(1); v = rng.normal(size=3); v /= np.linalg.norm(v)
        res = S.converge(xs * (1 + 1e-2 * v) if np.linalg.norm(xs) > 0 else 0.9 * v)
    else:
        res = S.newton(np.array(start))
    if res is None: return dict(error='no start cycle')
    u = np.array([res[0][0], res[0][1], lam0])
    def J(u):
        G0, T, xs = Gfun(kind, base, u[:2], u[2])
        if G0 is None: return None
        M = np.zeros((2, 3)); h = 1e-6 * max(1.0, np.linalg.norm(u))
        for j in range(3):
            uu = u.copy(); uu[j] += h
            Gj, _, _ = Gfun(kind, base, uu[:2], uu[2])
            if Gj is None: return None
            M[:, j] = (Gj - G0) / h
        return G0, M, T, xs
    jj = J(u)
    if jj is None: return dict(error='J fail at start')
    G0, M, T, xs = jj
    tau = np.linalg.svd(M)[2][-1]
    if tau[2] * dlam0 < 0: tau = -tau
    mults = lambda M: sorted(float(abs(z)) for z in np.linalg.eigvals(M[:, :2] + np.eye(2)))
    h = abs(dlam0); folds = []; mult_cross = []; prev_mu = mults(M)
    branch = [dict(lam=float(u[2]), dist=float(np.linalg.norm(u[:2] - xs[1:])), T=T, mu=prev_mu)]
    for step in range(maxstep):
        ok = False
        for _ in range(8):
            up = u + h * tau; un = up.copy(); good = False
            for it in range(10):
                jj = J(un)
                if jj is None: break
                G0, M, T, xs = jj
                scale = max(1e-3, np.linalg.norm(xs[1:]))
                if np.linalg.norm(G0) < 1e-9 * scale and it > 0: good = True; break
                F = np.concatenate([G0, [tau @ (un - up)]])
                try: un = un - np.linalg.solve(np.vstack([M, tau]), F)
                except np.linalg.LinAlgError: break
            if good: ok = True; break
            h /= 2
        if not ok:
            return dict(branch=branch, folds=folds, mult_cross=mult_cross, stop='corrector failed', steps=step)
        tn = np.linalg.svd(M)[2][-1]
        if tn @ tau < 0: tn = -tn
        if tn[2] * tau[2] < 0: folds.append(float(un[2]))
        mu = mults(M)
        if (prev_mu[-1] - 1) * (mu[-1] - 1) < 0: mult_cross.append(float(un[2]))
        prev_mu = mu; tau = tn; u = un; h = min(h * 1.3, 4 * abs(dlam0))
        dist = float(np.linalg.norm(u[:2] - xs[1:]))
        branch.append(dict(lam=float(u[2]), dist=dist, T=T, mu=mu))
        if dist < 1e-3 * max(np.linalg.norm(xs[1:]), 1.0) or not (lam_lo <= u[2] <= lam_hi):
            return dict(branch=branch, folds=folds, mult_cross=mult_cross, stop='end reached', steps=step + 1)
    return dict(branch=branch, folds=folds, mult_cross=mult_cross, stop='maxstep', steps=maxstep)

def control_point():
    for h in (2.0, 3.0, 4.0, 6.0):
        base = dict(fam='C', idx='C', kinds=('ppc',) * 3, m=h, d=(1.0, 1.0, 1.0))
        def mg(a):
            R = Ring(dict(base, A=(a, a, a))); return margin(R, R.equilibrium())
        lo, hi = 0.1, 1e4
        if mg(lo) >= 0 or mg(hi) <= 0: continue
        for _ in range(80):
            mid = math.sqrt(lo * hi)
            if mg(mid) < 0: lo = mid
            else: hi = mid
        yield h, lo, dict(base, A=(lo * 0.99,) * 3)

J_ = lambda z: abs(z) if isinstance(z, complex) else float(z)
if __name__ == '__main__':
    a = sys.argv[1]
    if a == 'strogatz':
        print(json.dumps(analyse(dict(fam='S', idx='S'), R=Strogatz(-0.2)), default=J_), flush=True)
    elif a == 'strogatz_cont':
        o = continuation('S', None, -0.2, -0.004, -0.3, 0.05, maxstep=int(sys.argv[2]) if len(sys.argv) > 2 else 60)
        o.update(fam='S', idx='S', code='A-cont'); print(json.dumps(o, default=J_), flush=True)
    elif a == 'cont':
        P = [p for p in points() if p['idx'] == sys.argv[2]][0]
        if P['fam'] == 'R': o = continuation('Ra', P, 20.0, -0.5, 0.05, 40.0)
        else: o = continuation('Gp', P, P['m'], -0.5, 1.0, 40.0)
        o.update(fam=P['fam'], idx=P['idx'], code='A-cont'); print(json.dumps(o, default=J_), flush=True)
    elif a == 'control':
        for h, aH, P in control_point():
            o = analyse(P); o.update(h=h, aH=aH, a=P['A'][0])
            print(json.dumps(o, default=J_), flush=True)
            if o['ncycles'] >= 2: break
    else:
        want = set(a.split(','))
        for P in points():
            if P['idx'] in want:
                print(json.dumps(analyse(P), default=J_), flush=True)
