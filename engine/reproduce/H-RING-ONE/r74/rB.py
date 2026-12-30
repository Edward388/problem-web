"""Code B, well round 74 (H-RING-ONE), written separately from rA.py: own fixed-step RK4 in numpy, batched over all
seeds; section S_B = {x_1 = x_1*, x_1' > 0} (second species; rA uses x_0) with cubic-Hermite crossing; equilibrium by
N-dimensional damped Newton (finite-difference Jacobian) from several starts; instability by numpy eigenvalues of the
finite-difference Jacobian; Newton on the return map with a finite-difference Jacobian (batched); Floquet multipliers by
central finite differences of the time-T flow; whole search at step h and h/2 (agreement required).
Usage: rB.py point NAME KAPPA [a]   (a_H from out/aH.json)."""
import sys, json, math, os
import numpy as np
HERE = __file__.rsplit('/', 1)[0]
sys.path.insert(0, HERE)
from rgrid import by_name, gains, signs

class Sys:
    def __init__(s, cfg, a):
        s.cfg = cfg; s.N = cfg['N']; s.A = np.array(gains(cfg, a)); s.d = np.array(cfg['d'], float); s.lk = cfg['links']
    def f(s, i, u):
        l = s.lk[i]
        if l[0] == 'lin': return u
        v = np.maximum(u, 0.0)
        if l[0] == 'hill': return 1.0 / (1.0 + v ** l[1])
        th = l[3] if len(l) > 3 else 0.5
        return th / (1.0 + v ** l[1]) + (1.0 - th) / (1.0 + (v / l[2]) ** l[1])
    def F(s, X):
        out = np.empty_like(X)
        for i in range(s.N):
            out[:, i] = s.A[i] * s.f(i, X[:, i - 1]) - s.d[i] * X[:, i]
        return out
    def J(s, x):
        h = 1e-7 * max(1.0, np.linalg.norm(x)); E = np.eye(s.N) * h
        return ((s.F(x[None] + E) - s.F(x[None] - E)) / (2 * h)).T
    def box(s):
        B = np.zeros(s.N); B[0] = s.A[0] / s.d[0]
        for i in range(1, s.N):
            B[i] = s.A[i] * (B[i - 1] if s.lk[i][0] == 'lin' else 1.0) / s.d[i]
        return B
    def eq(s):
        best = None
        for fr in (0.3, 0.1, 0.03, 0.6, 0.01, 0.9):
            x = s.box() * fr
            for _ in range(800):
                Fx = s.F(x[None])[0]; r0 = np.linalg.norm(Fx)
                if r0 < 1e-13 * max(1.0, np.linalg.norm(x)): break
                try: dx = np.linalg.solve(s.J(x), -Fx)
                except np.linalg.LinAlgError: break
                t = 1.0
                while t > 1e-14 and (np.any(x + t * dx <= 0) or np.linalg.norm(s.F((x + t * dx)[None])[0]) >= r0):
                    t /= 2
                if t <= 1e-14: break
                x = x + t * dx
            if np.linalg.norm(s.F(x[None])[0]) < 1e-11 * max(1.0, np.linalg.norm(x)):
                if best is not None and np.linalg.norm(best - x) > 1e-6 * np.linalg.norm(x):
                    raise AssertionError('two equilibria found')
                best = x
        if best is None: raise AssertionError('equilibrium not found')
        return best
    def lip(s):
        u = np.linspace(0.0, 3.0 * max(s.box().max(), 1.0), 20001); L = 0.0
        for i in range(s.N):
            g = np.abs(np.gradient(s.f(i, u), u)).max() if s.lk[i][0] != 'lin' else 1.0
            L = max(L, s.A[i] * g + s.d[i])
        return L

def rk4(S, X, h):
    k1 = S.F(X); k2 = S.F(X + 0.5 * h * k1); k3 = S.F(X + 0.5 * h * k2); k4 = S.F(X + h * k3)
    return X + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)

class Map:
    def __init__(s, S, xs, h, Tmax):
        s.S = S; s.xs = xs; s.h = h; s.Tmax = Tmax; s.c = xs[1]
    def crossing(s, X0):
        S = s.S; X = X0.copy(); M = len(X); t = 0.0; h = s.h
        left = np.zeros(M, bool); done = np.zeros(M, bool); Y = np.full_like(X, np.nan); T = np.full(M, np.nan)
        F0 = S.F(X)
        while t < s.Tmax and not done.all():
            act = ~done
            Xa = X[act]; Fa = F0[act]; Xn = rk4(S, Xa, h); Fn = S.F(Xn)
            s0 = Xa[:, 1] - s.c; s1 = Xn[:, 1] - s.c
            la = left[act] | (s0 < 0)
            hit = la & (s0 < 0) & (s1 >= 0)
            if hit.any():
                idx = np.where(act)[0][hit]
                a0, a1, d0, d1 = s0[hit], s1[hit], h * Fa[hit, 1], h * Fn[hit, 1]
                lo = np.zeros(hit.sum()); hi = np.ones(hit.sum())
                herm = lambda th, p0, p1, m0, m1: ((2 * th ** 3 - 3 * th ** 2 + 1) * p0 + (th ** 3 - 2 * th ** 2 + th) * m0
                                                   + (-2 * th ** 3 + 3 * th ** 2) * p1 + (th ** 3 - th ** 2) * m1)
                for _ in range(60):
                    mid = 0.5 * (lo + hi); v = herm(mid, a0, a1, d0, d1)
                    lo = np.where(v < 0, mid, lo); hi = np.where(v < 0, hi, mid)
                th = 0.5 * (lo + hi)[:, None]
                Y[idx] = herm(th, Xa[hit], Xn[hit], h * Fa[hit], h * Fn[hit]); Y[idx, 1] = s.c
                T[idx] = t + th[:, 0] * h; done[idx] = True
            nl = left.copy(); nl[act] = la; left = nl
            X[act] = Xn; F0[act] = Fn; t += h
        return Y, T, done
    def P(s, Q):
        X = np.insert(Q, 1, s.c, axis=1)
        ok = s.S.F(X)[:, 1] > 0
        Y, T, done = s.crossing(X)
        ok &= done
        return np.delete(Y, 1, axis=1), T, ok

def flow_T(S, X, T, h):
    n = max(1, int(math.ceil(T / h))); hh = T / n
    for _ in range(n): X = rk4(S, X, hh)
    return X

def search(cfg, a, h, seed=7, nextra=8):
    S = Sys(cfg, a); xs = S.eq(); N = S.N; n = N - 1
    w = np.linalg.eigvals(S.J(xs)); top = w[np.argmax(w.real)]
    Test = 2 * math.pi / max(abs(top.imag), 1e-6)
    scale = max(np.linalg.norm(np.delete(xs, 1)), 1e-3 * np.linalg.norm(S.box()))
    mp_ = Map(S, xs, h, 200 * Test); e = np.delete(xs, 1)
    rng = np.random.default_rng(seed); B = S.box()
    starts = [xs * (1 + 1e-2 * v / np.linalg.norm(v)) for v in rng.normal(size=(3, N))]
    starts += [B * rng.uniform(0.02, 0.95, size=N) for _ in range(3)]
    X = np.array(starts); horizon = 30 * Test if top.real < 1e-3 / Test else (math.log(100.0) + 5) / top.real + 20 * Test
    X = flow_T(S, X, horizon, h)
    Y, T, ok = mp_.crossing(X)
    Q = np.delete(Y, 1, axis=1); good = ok & (np.linalg.norm(Q - e, axis=1) > 1e-3 * scale)
    start_fail = int((~good).sum())
    Q = Q[good]
    for _ in range(100):
        if len(Q) == 0: break
        Qn, T, okk = mp_.P(Q)
        if not okk.all(): start_fail += int((~okk).sum()); Q = Q[okk]; Qn = Qn[okk]
        dq = np.linalg.norm(Qn - Q, axis=1); Q = Qn
        if len(dq) and dq.max() < 1e-6 * scale: break
    seeds = list(Q)
    if len(Q):
        v = Q[0] - e
        R_, _ = np.linalg.qr(np.column_stack([v, rng.normal(size=(n, min(2, n - 1)))]))
        n1 = R_[:, 1] * np.linalg.norm(v)
        if n >= 3: n2 = R_[:, 2] * np.linalg.norm(v); tvs = ((0, 0), (0.3, 0), (-0.3, 0), (0, 0.3), (0, -0.3))
        else: n2 = n1; tvs = ((0, 0), (0.3, 0), (-0.3, 0), (0.15, 0), (-0.15, 0))
        for sv in (0.05, 0.15, 0.3, 0.5, 0.7, 0.9, 1.3, 2.0):
            for tv in tvs: seeds.append(e + sv * v + tv[0] * n1 + tv[1] * n2)
    k = 0
    while k < nextra:
        x = B * rng.uniform(0.0, 1.0, size=N); x[1] = xs[1]
        if S.F(x[None])[0, 1] > 0: seeds.append(np.delete(x, 1)); k += 1
    Q = np.array(seeds); M = len(Q); act = np.ones(M, bool); conv = np.zeros(M, bool); Tq = np.full(M, np.nan)
    for it in range(25):
        ia = np.where(act)[0]
        if len(ia) == 0: break
        dl = 1e-6 * np.maximum(scale, np.linalg.norm(Q[ia], axis=1))
        big = [Q[ia]] + [Q[ia] + dl[:, None] * np.eye(n)[j] for j in range(n)]
        Pb, Tb, okb = mp_.P(np.concatenate(big))
        L = len(ia); okall = okb.reshape(n + 1, L).all(axis=0)
        P0 = Pb[:L]; G = P0 - Q[ia]; r = np.linalg.norm(G, axis=1)
        newly = okall & (r < 1e-9 * scale)
        conv[ia[newly]] = True; Tq[ia[newly]] = Tb[:L][newly]; act[ia[newly]] = False
        act[ia[~okall]] = False
        rest = okall & ~newly
        if it == 24: act[ia[rest]] = False; break
        steps = np.zeros((L, n))
        for jj in np.where(rest)[0]:
            DG = np.column_stack([(Pb[(j + 1) * L + jj] - (Q[ia[jj]] + dl[jj] * np.eye(n)[j]) - G[jj]) / dl[jj] for j in range(n)])
            try: steps[jj] = -np.linalg.solve(DG, G[jj])
            except np.linalg.LinAlgError: act[ia[jj]] = False
        lam = np.ones(L); sel = rest & act[ia]
        for _ in range(8):
            cand = Q[ia] + lam[:, None] * steps
            Pc, _, okc = mp_.P(cand[sel]) if sel.any() else (None, None, None)
            if not sel.any(): break
            rc = np.full(L, np.inf); rc[sel] = np.where(okc, np.linalg.norm(Pc - cand[sel], axis=1), np.inf)
            better = rc < r
            fix = sel & ~better
            if not fix.any(): break
            lam = np.where(fix, lam / 2, lam)
            sel = fix
        Q[ia[rest]] = (Q[ia] + lam[:, None] * steps)[rest]
    cyc = []
    for i in np.where(conv)[0]:
        if np.linalg.norm(Q[i] - e) < 1e-4 * scale: continue
        if all(np.linalg.norm(c[0] - Q[i]) > 1e-6 * max(np.linalg.norm(Q[i]), scale) for c in cyc):
            cyc.append([Q[i].copy(), float(Tq[i])])
    sg = signs(cfg); info = []
    for q, T in sorted(cyc, key=lambda c: np.linalg.norm(c[0] - e)):
        x0 = np.insert(q, 1, xs[1]); dd = 1e-6 * max(1.0, np.linalg.norm(x0))
        Xp = flow_T(S, np.vstack([x0 + dd * np.eye(N), x0 - dd * np.eye(N)]), T, h)
        Mo = ((Xp[:N] - Xp[N:]) / (2 * dd)).T
        mu = np.linalg.eigvals(Mo); kk = int(np.argmin(np.abs(mu - 1)))
        rest = sorted((float(abs(z)) for i2, z in enumerate(mu) if i2 != kk), reverse=True)
        nn = 800; hh = T / nn; Xs = x0[None]; cnt = {}
        for j in range(nn):
            Xs = rk4(S, Xs, hh)
            z = [sg[i2] * (Xs[0, i2] - xs[i2]) for i2 in range(N)]
            seq = [vv for vv in z + [-z[0]] if abs(vv) > 1e-12 * scale]
            cc = sum(1 for p_, q_ in zip(seq, seq[1:]) if p_ * q_ < 0); cnt[cc] = cnt.get(cc, 0) + 1
        info.append(dict(q=list(q), period=T, triv=float(abs(mu[kk] - 1)), mults=rest, level=max(cnt, key=cnt.get),
                         radius=float(np.linalg.norm(q - e))))
    return dict(xs=list(xs), re_top=float(top.real), seeds=int(M), conv=int(conv.sum()), start_fail=start_fail, cycles=info)

def aH_of(name):
    with open(os.path.join(HERE, 'out', 'aH.json')) as fh:
        for line in fh:
            if line.strip():
                r = json.loads(line)
                if r['name'] == name: return float(r['hopfs'][0]['aH']) if r['hopfs'] else None

def analyse(cfg, a):
    S = Sys(cfg, a); xs = S.eq(); w = np.linalg.eigvals(S.J(xs)); top = w[np.argmax(w.real)]
    Test = 2 * math.pi / max(abs(top.imag), 1e-6)
    h = min(Test / 400, 1.0 / S.lip())
    r1 = search(cfg, a, h); r2 = search(cfg, a, h / 2)
    out = dict(name=cfg['name'], a=a, code='B', h=h, re_top=r1['re_top'], margin=r1['re_top'] / max(cfg['d']), run_h=r1, run_h2=r2)
    def slow(r): return [c for c in r['cycles'] if c['level'] == 1]
    s1, s2 = slow(r1), slow(r2)
    agree = (len(r1['cycles']) == len(r2['cycles']) and
             all(abs(c1['period'] - c2['period']) < 1e-6 * c1['period'] for c1, c2 in zip(r1['cycles'], r2['cycles'])))
    out.update(ncycles=len(r2['cycles']), nslow=len(s2), agree_h=agree,
               period=(s2[0]['period'] if s2 else None), mults=(s2[0]['mults'] if s2 else None))
    re = r1['re_top']
    if cfg['name'].startswith('ctrl'): out['verdict'] = 'CONTROL'
    elif re <= 1e-9 * max(cfg['d']): out['verdict'] = 'OUT_OF_SCOPE' if re < 0 else 'UNDECIDED'
    elif not agree: out['verdict'] = 'UNDECIDED'
    elif len(s2) >= 2: out['verdict'] = 'NO_CANDIDATE'
    elif len(s2) == 1 and r1['start_fail'] == 0 and r2['start_fail'] == 0 and s2[0]['triv'] < 1e-4 and s2[0]['mults'][0] < 1 - 1e-6:
        out['verdict'] = 'YES'
    else: out['verdict'] = 'UNDECIDED'
    return out

if __name__ == '__main__':
    name = sys.argv[2]; cfg = by_name(name); kap = float(sys.argv[3])
    a = float(sys.argv[4]) if len(sys.argv) > 4 else kap * aH_of(name)
    o = analyse(cfg, a); o['kappa'] = kap
    print(json.dumps(o), flush=True)
