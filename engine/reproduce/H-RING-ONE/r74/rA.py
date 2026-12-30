"""Code A, well round 74 (H-RING-ONE): general-N rings. scipy DOP853 (rtol 1e-11), section S_A = {x_0 = x_0*, x_0' > 0};
equilibrium by bisection on the scalar loop map; instability by the cyclic characteristic polynomial (K / K_H - 1 > 0);
shooting + Newton on the return map with the EXACT Jacobian of the return map (variational equations, monodromy);
seeds: forward starts + line x line-transverse seeds + random section seeds (PREDICTION_R74.md Sec. 2);
Floquet multipliers from the monodromy; MPS level by sign changes of the sign-adjusted deviation (mode over the orbit);
pseudo-arclength continuation in the gain a with exact d P / d q and finite-difference d P / d a; amplitude-parametrised
branch near the Hopf point (hopfscan).
Usage: rA.py point NAME KAPPA | rA.py cont NAME KAPPA_TOP | rA.py hopfscan NAME SIDE (+1 unstable side, -1 stable side)
a_H is read from out/aH.json (rl1.py)."""
import sys, json, math, os
import numpy as np
from scipy.integrate import solve_ivp
HERE = __file__.rsplit('/', 1)[0]
sys.path.insert(0, HERE)
from rgrid import by_name, gains, signs

RT, AT = (1e-13, 1e-15) if os.environ.get('A6_HIPREC') else (1e-11, 1e-13)

def links_np(cfg):
    L = []
    for l in cfg['links']:
        if l[0] == 'hill':
            m = l[1]
            L.append((lambda u, m=m: 1.0 / (1.0 + max(u, 0.0) ** m),
                      lambda u, m=m: -m * max(u, 1e-300) ** (m - 1) / (1.0 + max(u, 0.0) ** m) ** 2))
        elif l[0] == 'lin':
            L.append((lambda u: u, lambda u: 1.0))
        else:
            n, K = l[1], l[2]; th = l[3] if len(l) > 3 else 0.5
            L.append((lambda u, n=n, K=K, th=th: th / (1 + max(u, 0.0) ** n) + (1 - th) / (1 + (max(u, 0.0) / K) ** n),
                      lambda u, n=n, K=K, th=th: -th * n * max(u, 1e-300) ** (n - 1) / (1 + max(u, 0.0) ** n) ** 2
                      - (1 - th) * n / K * (max(u, 1e-300) / K) ** (n - 1) / (1 + (max(u, 0.0) / K) ** n) ** 2))
    return L

class Ring:
    def __init__(s, cfg, a):
        s.cfg = cfg; s.N = cfg['N']; s.a = a
        s.A = np.array(gains(cfg, a)); s.d = np.array(cfg['d'], float); s.L = links_np(cfg)
    def rhs(s, t, x):
        N = s.N
        return np.array([s.A[i] * s.L[i][0](x[i - 1]) - s.d[i] * x[i] for i in range(N)])
    def dfs(s, x):
        return np.array([s.A[i] * s.L[i][1](x[i - 1]) for i in range(s.N)])
    def var(s, t, y):
        N = s.N; x = y[:N]; P = y[N:].reshape(N, N)
        g = s.dfs(x)
        dP = -s.d[:, None] * P + g[:, None] * np.roll(P, 1, axis=0)
        return np.concatenate([s.rhs(t, x), dP.ravel()])
    def equilibrium(s):
        N = s.N
        def chain(x0):
            xs = [x0]
            for i in range(1, N): xs.append(s.A[i] * s.L[i][0](xs[-1]) / s.d[i])
            return xs
        lo, hi = 0.0, s.A[0] / s.d[0] * 1.0000001
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if s.A[0] * s.L[0][0](chain(mid)[-1]) / s.d[0] - mid > 0: lo = mid
            else: hi = mid
        return np.array(chain(0.5 * (lo + hi)))
    def box(s):
        B = np.zeros(s.N); B[0] = s.A[0] / s.d[0]
        for i in range(1, s.N):
            B[i] = s.A[i] * (B[i - 1] if s.cfg['links'][i][0] == 'lin' else 1.0) / s.d[i]
        return B

def hopf_omega_KH(d):
    lo, hi = 0.0, 1.0
    while sum(math.atan(hi / x) for x in d) < math.pi: hi *= 2
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if sum(math.atan(mid / x) for x in d) < math.pi: lo = mid
        else: hi = mid
    om = 0.5 * (lo + hi)
    return om, float(np.prod([math.hypot(om, x) for x in d]))

def margin(R, xs):
    K = abs(np.prod(R.dfs(xs)))
    om, KH = hopf_omega_KH(R.d)
    return K / KH - 1.0, om

class Sec:
    def __init__(s, R, xs):
        s.R = R; s.xs = xs; s.N = R.N; s.n = 0
        J = np.diag(-R.d); g = R.dfs(xs)
        for i in range(s.N): J[i, (i - 1) % s.N] += g[i]
        w = np.linalg.eigvals(J); top = w[np.argmax(w.real)]
        s.lam = top.real; s.Test = 2 * math.pi / max(abs(top.imag), 1e-6); s.Tmax = 200 * s.Test
        s.scale = max(np.linalg.norm(xs[1:]), 1e-3 * np.linalg.norm(R.box()))
    def _run(s, f, y0, direction, n, tmax=None):
        e = lambda t, y: y[0] - s.xs[0]
        e.terminal = True; e.direction = direction
        sol = solve_ivp(f, (0, tmax or s.Tmax), y0, method='DOP853', rtol=RT, atol=AT, events=e)
        s.n += 1
        if sol.status != 1 or len(sol.t_events[0]) == 0: return None, None
        return sol.y_events[0][0], sol.t_events[0][0]
    def to_section(s, x0):
        y, t = s._run(s.R.rhs, np.asarray(x0, float), +1, s.N)
        return None if y is None else y[1:]
    def P(s, q, jac=False):
        x0 = np.concatenate([[s.xs[0]], q])
        if s.R.rhs(0, x0)[0] <= 0: return (None, None, None) if jac else (None, None)
        N = s.N
        if not jac:
            y1, t1 = s._run(s.R.rhs, x0, -1, N)
            if y1 is None: return None, None
            y2, t2 = s._run(s.R.rhs, y1, +1, N)
            if y2 is None: return None, None
            return y2[1:], t1 + t2
        y0 = np.concatenate([x0, np.eye(N).ravel()])
        y1, t1 = s._run(s.R.var, y0, -1, N)
        if y1 is None: return None, None, None
        y2, t2 = s._run(s.R.var, y1, +1, N)
        if y2 is None: return None, None, None
        x = y2[:N]; M = y2[N:].reshape(N, N); f = s.R.rhs(0, x)
        Mc = M - np.outer(f, M[0]) / f[0]
        return x[1:], t1 + t2, (Mc[1:, 1:], M)
    def newton(s, q, maxit=15):
        q = np.array(q, float)
        for it in range(maxit + 1):
            Pq, T, JJ = s.P(q, jac=True)
            if Pq is None: return None
            G = Pq - q; r = np.linalg.norm(G)
            if r < 1e-9 * s.scale: return q, T, r, JJ[1]
            if it == maxit: return None
            try: st = -np.linalg.solve(JJ[0] - np.eye(s.N - 1), G)
            except np.linalg.LinAlgError: return None
            lam = 1.0
            for _ in range(8):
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
        for k in range(80):
            Pq, T = s.P(q)
            if Pq is None: return None
            dq = np.linalg.norm(Pq - q); q = Pq
            if dq < 1e-5 * s.scale: break
        return s.newton(q)
    def level(s, q, T, sg):
        sol = solve_ivp(s.R.rhs, (0, T), np.concatenate([[s.xs[0]], q]), method='DOP853', rtol=1e-10, atol=1e-12,
                        t_eval=np.linspace(0, T, 801)[1:-1])
        cnt = {}
        for x in sol.y.T:
            z = [sg[i] * (x[i] - s.xs[i]) for i in range(s.N)]
            seq = [v for v in z + [-z[0]] if abs(v) > 1e-12 * s.scale]
            c = sum(1 for a, b in zip(seq, seq[1:]) if a * b < 0)
            cnt[c] = cnt.get(c, 0) + 1
        return max(cnt, key=cnt.get), sorted(cnt)

def aH_of(name):
    tab = {}
    with open(os.path.join(HERE, 'out', 'aH.json')) as fh:
        for line in fh:
            line = line.strip()
            if line: r = json.loads(line); tab[r['name']] = r
    return float(tab[name]['hopfs'][0]['aH']) if tab[name]['hopfs'] else None

def analyse(cfg, a, seed=1, extra_seeds=8):
    R = Ring(cfg, a); xs = R.equilibrium(); mg, om = margin(R, xs)
    out = dict(name=cfg['name'], a=a, code='A', margin=mg, xstar=list(xs))
    S = Sec(R, xs); rng = np.random.default_rng(seed); B = R.box(); N = R.N
    starts = []
    for _ in range(3):
        v = rng.normal(size=N); v /= np.linalg.norm(v); starts.append(xs * (1 + 1e-2 * v))
    for _ in range(3):
        starts.append(B * rng.uniform(0.02, 0.95, size=N))
    cyc = []; fails = 0
    def add(res):
        q, T, r, M = res
        for c in cyc:
            if np.linalg.norm(c[0] - q) <= 1e-6 * max(np.linalg.norm(q), S.scale): return c
        cyc.append([q, T, r, M]); return cyc[-1]
    for x0 in starts:
        res = S.converge(x0)
        if res is None: fails += 1
        else: add(res)
    seeds = []
    e = xs[1:]
    if cyc:
        v = cyc[0][0] - e
        Q, _ = np.linalg.qr(np.column_stack([v, rng.normal(size=(N - 1, min(2, N - 2)))]))
        n1 = Q[:, 1] * np.linalg.norm(v)
        if N - 1 >= 3:
            n2 = Q[:, 2] * np.linalg.norm(v); tvs = ((0, 0), (0.3, 0), (-0.3, 0), (0, 0.3), (0, -0.3))
        else:
            n2 = n1; tvs = ((0, 0), (0.3, 0), (-0.3, 0), (0.15, 0), (-0.15, 0))
        for sv in (0.05, 0.15, 0.3, 0.5, 0.7, 0.9, 1.3, 2.0):
            for tv in tvs:
                seeds.append(e + sv * v + tv[0] * n1 + tv[1] * n2)
    k = 0
    while k < extra_seeds:
        x = B * rng.uniform(0.0, 1.0, size=N); x[0] = xs[0]
        if R.rhs(0, x)[0] > 0: seeds.append(x[1:]); k += 1
    out['seeds_tried'] = 0; out['seeds_conv'] = 0
    for q0 in seeds:
        if q0.min() <= 0 and any(l[0] != 'lin' for l in cfg['links']): pass
        out['seeds_tried'] += 1
        res = S.newton(q0)
        if res is None: continue
        if np.linalg.norm(res[0] - e) < 1e-4 * S.scale: continue
        out['seeds_conv'] += 1; add(res)
    sg = signs(cfg); info = []
    for q, T, r, M in sorted(cyc, key=lambda c: np.linalg.norm(c[0] - e)):
        mu = np.linalg.eigvals(M); kk = int(np.argmin(np.abs(mu - 1)))
        rest = [abs(z) for i, z in enumerate(mu) if i != kk]
        lv, lvs = S.level(q, T, sg)
        info.append(dict(q=list(q), period=T, resid=r, triv=float(abs(mu[kk] - 1)), mults=sorted(rest, reverse=True),
                         radius=float(np.linalg.norm(q - e)), level=lv, levels_seen=lvs))
    slow = [c for c in info if c['level'] == 1]
    out.update(ncycles=len(info), nslow=len(slow), cycles=info, start_fail=fails, nreturn=S.n)
    if cfg['name'].startswith('ctrl'):
        out['verdict'] = 'CONTROL'
    elif mg <= 1e-9:
        out['verdict'] = 'OUT_OF_SCOPE' if mg < 0 else 'UNDECIDED'
    elif len(slow) >= 2:
        out['verdict'] = 'NO_CANDIDATE'
    elif (len(slow) == 1 and fails == 0 and slow[0]['triv'] < 1e-4 and slow[0]['mults'][0] < 1 - 1e-6):
        out['verdict'] = 'YES'
    else:
        out['verdict'] = 'UNDECIDED'
    return out

def Gfun(cfg, q, a, jac=False):
    R = Ring(cfg, a); xs = R.equilibrium(); S = Sec(R, xs)
    r = S.P(q, jac=jac)
    return r, xs, S

def continuation(cfg, a0, a_end, maxstep=400, h0=None):
    """Pseudo-arclength on (q, a); exact dP/dq, central-difference dP/da. Folds: sign change of da/ds;
    multiplier crossing: largest nontrivial |mu| crossing 1."""
    R = Ring(cfg, a0); xs = R.equilibrium(); S = Sec(R, xs); n = R.N - 1
    ck = os.environ.get('A6_UNIT_CKPT'); st = None
    if ck and os.path.exists(ck):
        with open(ck) as fh: st = json.load(fh)
    if st is None:
        rng = np.random.default_rng(1); v = rng.normal(size=R.N); v /= np.linalg.norm(v)
        res = S.converge(xs * (1 + 1e-2 * v))
        if res is None: return dict(error='no start cycle')
        u = np.array(list(res[0]) + [a0])
    else:
        u = np.array(st['u'])
    def Jm(u):
        if not np.all(np.isfinite(u)) or u[n] <= 0: return None
        try:
            return Jm0(u)
        except (np.linalg.LinAlgError, ValueError, ZeroDivisionError, OverflowError):
            return None
    def Jm0(u):
        (Pq, T, JJ), xs, S = Gfun(cfg, u[:n], u[n], jac=True)
        if Pq is None: return None
        ha = 1e-6 * abs(u[n])
        (Pp, _), _, _ = Gfun(cfg, u[:n], u[n] + ha); (Pm, _), _, _ = Gfun(cfg, u[:n], u[n] - ha)
        if Pp is None or Pm is None: return None
        M = np.zeros((n, n + 1)); M[:, :n] = JJ[0] - np.eye(n); M[:, n] = (Pp - Pm) / (2 * ha)
        mu = np.linalg.eigvals(JJ[1]); kk = int(np.argmin(np.abs(mu - 1)))
        rest = sorted((abs(z) for i, z in enumerate(mu) if i != kk), reverse=True)
        return Pq - u[:n], M, T, xs, S, rest
    jj = Jm(u)
    if jj is None: return dict(error='J fail at start')
    G0, M, T, xs, S, mu = jj
    tau = np.linalg.svd(M)[2][-1]
    if tau[n] * (a_end - a0) < 0: tau = -tau
    h = h0 or 0.02 * abs(a0 - a_end); hmax = 4 * h; folds = []; mcross = []; prev = mu
    branch = [dict(a=float(u[n]), dist=float(np.linalg.norm(u[:n] - xs[1:])), T=T, mu1=mu[0])]; step0 = 0
    if st is not None:
        tau = np.array(st['tau']); h = st['h']; folds = st['folds']; mcross = st['mcross']; prev = st['prev']
        branch = st['branch']; step0 = st['step']
    import time; tlast = time.time()
    for step in range(step0, maxstep):
        if ck and time.time() - tlast > 300:
            with open(ck + '.tmp', 'w') as fh:
                json.dump(dict(u=list(u), tau=list(tau), h=h, folds=folds, mcross=mcross, prev=list(prev), branch=branch, step=step), fh)
            os.replace(ck + '.tmp', ck); tlast = time.time()
        ok = False
        for _ in range(10):
            up = u + h * tau; un = up.copy(); good = False
            for it in range(12):
                jj = Jm(un)
                if jj is None: break
                G0, M, T, xs, S, mu = jj
                if np.linalg.norm(G0) < 1e-10 * S.scale and it > 0: good = True; break
                F = np.concatenate([G0, [tau @ (un - up)]])
                try: un = un - np.linalg.solve(np.vstack([M, tau]), F)
                except np.linalg.LinAlgError: break
            if good: ok = True; break
            h /= 2
        if not ok:
            return dict(branch=branch, folds=folds, mult_cross=mcross, stop='corrector failed', steps=step)
        tn = np.linalg.svd(M)[2][-1]
        if tn @ tau < 0: tn = -tn
        if tn[n] * tau[n] < 0: folds.append(float(un[n]))
        if (prev[0] - 1) * (mu[0] - 1) < 0: mcross.append(float(un[n]))
        prev = mu; tau = tn; u = un; h = min(h * 1.3, hmax)
        dist = float(np.linalg.norm(u[:n] - xs[1:]))
        branch.append(dict(a=float(u[n]), dist=dist, T=T, mu1=mu[0]))
        if dist < 2e-3 * S.scale or (u[n] - a_end) * (a0 - a_end) < 0:
            return dict(branch=branch, folds=folds, mult_cross=mcross, stop='end reached', steps=step + 1)
    return dict(branch=branch, folds=folds, mult_cross=mcross, stop='maxstep', steps=maxstep)

def hopfscan(cfg, aH, side, rhos):
    """Amplitude-parametrised cycles near the Hopf point: unknowns (q, a), equations P(q) - q = 0 and
    <q - e(a), u> = rho, u = unit vector of the section projection of Re(Hopf eigenvector) at a_H.
    Returns a(rho); a fold of small cycles would show as non-monotone a(rho)."""
    R = Ring(cfg, aH); xs = R.equilibrium(); N = R.N; n = N - 1
    J = np.diag(-R.d); g = R.dfs(xs)
    for i in range(N): J[i, (i - 1) % N] += g[i]
    w, V = np.linalg.eig(J); k = int(np.argmax(w.imag * (np.abs(w.real) < 1e-6 * np.abs(w.imag) + 0)))
    k = int(np.argmin(np.where(w.imag > 0, np.abs(w.real), np.inf)))
    vv = V[:, k]; vv = vv / vv[0]          # x_0 component real; tangent direction in section: imaginary part
    uvec = np.imag(vv)[1:]; uvec /= np.linalg.norm(uvec)
    out = []; a = aH * (1 + side * 1e-6); q = None; scale = np.linalg.norm(xs[1:])
    for rho in rhos:
        Rr = Ring(cfg, a); e = Rr.equilibrium()[1:]
        if q is None: q = e + rho * scale * uvec
        else: q = e + (q - e) * (rho / prev_rho)
        u = np.concatenate([q, [a]]); ok = False
        for it in range(40):
            (Pq, T, JJ), xs2, S = Gfun(cfg, u[:n], u[n], jac=True)
            if Pq is None: break
            ha = 1e-7 * abs(u[n])
            (Pp, _), xp, _ = Gfun(cfg, u[:n], u[n] + ha); (Pm, _), xm, _ = Gfun(cfg, u[:n], u[n] - ha)
            e = xs2[1:]; de = (xp[1:] - xm[1:]) / (2 * ha)
            Fv = np.concatenate([Pq - u[:n], [uvec @ (u[:n] - e) - rho * scale]])
            if np.linalg.norm(Fv[:n]) < 1e-11 * scale and abs(Fv[n]) < 1e-11 * scale and it > 0:
                mu = np.linalg.eigvals(JJ[1]); kk = int(np.argmin(np.abs(mu - 1)))
                rest = sorted((abs(z) for i, z in enumerate(mu) if i != kk), reverse=True)
                out.append(dict(rho=rho, a=float(u[n]), da=float(u[n] - aH), T=T, mu1=rest[0])); ok = True; break
            M = np.zeros((N, N)); M[:n, :n] = JJ[0] - np.eye(n); M[:n, n] = (Pp - Pm) / (2 * ha)
            M[n, :n] = uvec; M[n, n] = -uvec @ de
            try: u = u - np.linalg.solve(M, Fv)
            except np.linalg.LinAlgError: break
        if not ok: out.append(dict(rho=rho, fail=True)); break
        q = u[:n]; a = u[n]; prev_rho = rho
    return out

J_ = lambda z: abs(z) if isinstance(z, complex) else float(z)
if __name__ == '__main__':
    mode, name = sys.argv[1], sys.argv[2]; cfg = by_name(name)
    if mode == 'point':
        kap = float(sys.argv[3]); a = (float(sys.argv[4]) if len(sys.argv) > 4 else kap * aH_of(name))
        o = analyse(cfg, a); o['kappa'] = kap; print(json.dumps(o, default=J_), flush=True)
    elif mode == 'cont':
        top = float(sys.argv[3]); aH = aH_of(name)
        o = continuation(cfg, top * aH, aH, maxstep=int(sys.argv[4]) if len(sys.argv) > 4 else 400)
        o.update(name=name, code='A-cont', aH=aH); print(json.dumps(o, default=J_), flush=True)
    elif mode == 'hopfscan_up':
        aH = float(sys.argv[3]) if len(sys.argv) > 3 else aH_of(name)
        rhos = [1e-3 * 1.2 ** k for k in range(int(sys.argv[4]) if len(sys.argv) > 4 else 40)]
        o = dict(name=name, code='A-hopfscan-up', aH=aH, scan=hopfscan(cfg, aH, 0, rhos))
        print(json.dumps(o, default=J_), flush=True)
    elif mode == 'hopfscan':
        side = int(sys.argv[3]); aH = aH_of(name)
        rhos = [0.05 * 2 ** (-k / 2) for k in range(int(sys.argv[4]) if len(sys.argv) > 4 else 14)]
        o = dict(name=name, code='A-hopfscan', aH=aH, side=side, scan=hopfscan(cfg, aH, side, rhos))
        print(json.dumps(o, default=J_), flush=True)
