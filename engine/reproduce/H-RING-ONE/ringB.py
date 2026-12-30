"""Code B for H-RING-ONE' step 2, written separately from ringA.py: own fixed-step RK4 in numpy (batch), section
x2 = x2*, x2' > 0 with cubic Hermite crossing; equilibrium by 3-D Newton; stability by numpy eigenvalues; 24-seed Newton
(shooting) on the return map; Floquet by finite-difference monodromy; whole run at step h and h/2. Decision rule fixed before computing."""
import sys, json, math
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from grid import points, SIGN

class Sys:
    def __init__(s, P):
        s.P = P
        if P['fam'] == 'S':
            s.mu = P['mu']; s.kind = 'S'
        else:
            s.kind = 'ring'; s.A = np.array(P['A'], float); s.d = np.array(P['d'], float); s.m = P['m']; s.k = P['kinds']
    def f(s, i, u, n=0):
        k = s.k[i]; m = s.m
        if k == 'lin': return u if n == 0 else np.ones_like(u)
        up = np.maximum(u, 0.0)
        if k == 'hill':
            return 1.0 / (1.0 + up ** m) if n == 0 else -m * np.maximum(up, 1e-300) ** (m - 1) / (1.0 + up ** m) ** 2
        g = 1 + up - up * up + up ** 3; gp = 1 - 2 * up + 3 * up * up
        return 1.0 / (1.0 + g ** m) if n == 0 else -m * g ** (m - 1) * gp / (1.0 + g ** m) ** 2
    def F(s, X):
        if s.kind == 'S':
            r2 = X[:, 0] ** 2 + X[:, 1] ** 2; g = s.mu + r2 - r2 * r2
            return np.stack([X[:, 0] * g - X[:, 1], X[:, 1] * g + X[:, 0], -X[:, 2]], axis=1)
        out = np.empty_like(X)
        for i in range(3):
            out[:, i] = s.A[i] * s.f(i, X[:, i - 1]) - s.d[i] * X[:, i]
        return out
    def J(s, x):
        h = 1e-7 * max(1.0, np.linalg.norm(x)); M = np.zeros((3, 3))
        for j in range(3):
            e = np.zeros(3); e[j] = h
            M[:, j] = (s.F((x + e)[None])[0] - s.F((x - e)[None])[0]) / (2 * h)
        return M
    def eq(s):
        if s.kind == 'S': return np.zeros(3)
        for f0 in (0.3, 0.1, 0.03, 0.6, 0.01):
            x = s._newton_eq(s.box() * f0)
            if np.linalg.norm(s.F(x[None])[0]) < 1e-12 * max(1, np.linalg.norm(x)): return x
        raise AssertionError('equilibrium Newton failed from all starts')
    def _newton_eq(s, x):
        for _ in range(500):
            Fx = s.F(x[None])[0]; r0 = np.linalg.norm(Fx)
            if r0 < 1e-14 * max(1, np.linalg.norm(x)): break
            dx = np.linalg.solve(s.J(x), -Fx); t = 1.0
            while t > 1e-12 and (np.any(x + t * dx <= 0) or np.linalg.norm(s.F((x + t * dx)[None])[0]) >= r0):
                t /= 2
            if t <= 1e-12: break
            x = x + t * dx
        return x
    def box(s):
        if s.kind == 'S': return np.array([1.2, 1.2, 1.0])
        B = np.zeros(3); B[0] = s.A[0] / s.d[0]
        for i in (1, 2):
            B[i] = s.A[i] * (B[i - 1] if s.k[i] == 'lin' else 1.0) / s.d[i]
        return B

def rk4(S, X, h):
    k1 = S.F(X); k2 = S.F(X + 0.5 * h * k1); k3 = S.F(X + 0.5 * h * k2); k4 = S.F(X + h * k3)
    return X + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4), k1

class Map:
    def __init__(s, S, xs, h, Tmax):
        s.S = S; s.xs = xs; s.h = h; s.Tmax = Tmax
    def first_crossing(s, X, need_left=True):
        """For each row, first upward crossing of x2 = x2* after having been below; returns states, times, ok mask."""
        X = X.copy(); M = len(X); t = 0.0
        left = np.zeros(M, bool) if need_left else np.ones(M, bool)
        done = np.zeros(M, bool); Y = np.full((M, 3), np.nan); T = np.full(M, np.nan)
        c = s.xs[1]; h = s.h
        while t < s.Tmax and not done.all():
            Xn, f0 = rk4(s.S, X, h)
            s0 = X[:, 1] - c; s1 = Xn[:, 1] - c
            cross = (~done) & left & (s0 < 0) & (s1 >= 0)
            if cross.any():
                f1 = s.S.F(Xn[cross]); y0 = X[cross]; y1 = Xn[cross]; g0 = f0[cross]
                lo = np.zeros(cross.sum()); hi = np.ones(cross.sum())
                def herm(th):
                    th = th[:, None]; h00 = 2 * th ** 3 - 3 * th ** 2 + 1; h10 = th ** 3 - 2 * th ** 2 + th
                    h01 = -2 * th ** 3 + 3 * th ** 2; h11 = th ** 3 - th ** 2
                    return h00 * y0 + h10 * h * g0 + h01 * y1 + h11 * h * f1
                for _ in range(60):
                    mid = (lo + hi) / 2; v = herm(mid)[:, 1] - c
                    neg = v < 0; lo = np.where(neg, mid, lo); hi = np.where(neg, hi, mid)
                th = (lo + hi) / 2; Y[cross] = herm(th); T[cross] = t + th * h; done[cross] = True
            left |= s1 < 0
            X = Xn; t += h
        return Y, T, done
    def P(s, Q):
        X = np.stack([Q[:, 0], np.full(len(Q), s.xs[1]), Q[:, 1]], axis=1)
        ok = s.S.F(X)[:, 1] > 0
        Y, T, done = s.first_crossing(X)
        ok &= done
        return Y[:, [0, 2]], T, ok

def newton_batch(Mp, Q, scale, maxit=12):
    Q = Q.copy(); M = len(Q); conv = np.zeros(M, bool); alive = np.ones(M, bool); TT = np.full(M, np.nan); R = np.full(M, np.nan)
    for it in range(maxit + 1):
        idx = np.where(alive & ~conv)[0]
        if len(idx) == 0: break
        q = Q[idx]; dl = 1e-6 * np.maximum(scale, np.linalg.norm(q, axis=1))
        big = np.concatenate([q, q + np.stack([dl, 0 * dl], 1), q + np.stack([0 * dl, dl], 1)])
        Pb, Tb, okb = Mp.P(big); n = len(idx)
        P0, P1, P2 = Pb[:n], Pb[n:2 * n], Pb[2 * n:]; ok = okb[:n] & okb[n:2 * n] & okb[2 * n:]
        G = P0 - q; r = np.linalg.norm(G, axis=1)
        good = ok & (r < 1e-9 * scale)
        conv[idx[good]] = True; TT[idx[good]] = Tb[:n][good]; R[idx[good]] = r[good]
        alive[idx[~ok]] = False
        if it == maxit: break
        step = np.zeros_like(q)
        for j in range(n):
            if good[j] or not ok[j]: continue
            D = np.stack([(P1[j] - q[j] - np.array([dl[j], 0])) - G[j], (P2[j] - q[j] - np.array([0, dl[j]])) - G[j]], 1) / dl[j]
            try: step[j] = -np.linalg.solve(D, G[j])
            except np.linalg.LinAlgError: alive[idx[j]] = False
        act = ok & ~good
        fac = np.array([1.0, 0.5, 0.25, 0.125])
        cand = np.concatenate([q + f * step for f in fac])
        Pc, _, okc = Mp.P(cand)
        rc = np.where(okc, np.linalg.norm(Pc - cand, axis=1), np.inf).reshape(4, n)
        best = np.argmin(rc, axis=0)
        newq = cand.reshape(4, n, 2)[best, np.arange(n)]
        Q[idx[act]] = newq[act]
    return Q, conv, TT, R

def monodromy(S, x0, T, N):
    h = T / N; dl = 1e-6 * max(1.0, np.linalg.norm(x0))
    X = np.stack([x0, x0 + [dl, 0, 0], x0 + [0, dl, 0], x0 + [0, 0, dl], x0 - [dl, 0, 0], x0 - [0, dl, 0], x0 - [0, 0, dl]])
    traj = []
    for _ in range(N):
        X, _ = rk4(S, X, h); traj.append(X[0].copy())
    M = (X[1:4] - X[4:7]).T / (2 * dl)
    return np.linalg.eigvals(M), np.array(traj)

def run(P, nper):
    S = Sys(P); xs = S.eq(); ev = np.linalg.eigvals(S.J(xs)); lam = ev.real.max()
    top = ev[np.argmax(ev.real)]; Test = 2 * math.pi / max(abs(top.imag), 1e-6)
    res = dict(lam=lam)
    if P['fam'] not in 'SC' and lam <= 0:
        res['verdict'] = 'OUT_OF_SCOPE'; return res
    h = Test / nper; Mp = Map(S, xs, h, 40 * Test)
    scale = max(np.linalg.norm(xs[[0, 2]]), 1e-3 * np.linalg.norm(S.box()))
    rng = np.random.default_rng(7); B = S.box()
    st = []
    for _ in range(3):
        v = rng.normal(size=3); v /= np.linalg.norm(v)
        st.append(xs * (1 + 1e-2 * v) if np.linalg.norm(xs) > 0 else 1e-2 * v)
    st += [0.9 * B, np.array([0.02, 0.9, 0.02]) * B, np.array([0.9, 0.02, 0.9]) * B]
    X = np.array(st); tr = ((math.log(100.0) + 5) / lam + 20 * Test) if lam > 1e-3 / Test else 40 * Test
    n = int(tr / h) + 1; hh = tr / n
    for _ in range(n):
        X, _ = rk4(S, X, hh)
    Y, T, ok = Map(S, xs, h, 40 * Test).first_crossing(X, need_left=False)
    Q = Y[:, [0, 2]]
    for _ in range(60):
        Qn, _, okn = Mp.P(np.where(ok[:, None], Q, xs[[0, 2]] + 1.0)); ok &= okn
        dq = np.linalg.norm(Qn - Q, axis=1); Q = Qn
        if np.all(dq[ok] < 1e-5 * scale): break
    far = np.linalg.norm(Q - xs[[0, 2]], axis=1) > 1e-3 * scale
    ok &= far
    cyc = []
    def add(q, T, r):
        for c in cyc:
            if np.linalg.norm(c[0] - q) <= 1e-6 * max(np.linalg.norm(q), scale): return
        cyc.append([q, T, r])
    fails = int((~ok).sum())
    if ok.any():
        Qc, conv, TT, R = newton_batch(Mp, Q[ok], scale)
        fails += int((~conv).sum())
        for q, c, t_, r in zip(Qc, conv, TT, R):
            if c: add(q, t_, r)
    res['start_fail'] = fails
    seeds = []
    if cyc:
        e = xs[[0, 2]]; v = cyc[0][0] - e; nv = np.array([-v[1], v[0]])
        for sv in (0.05, 0.15, 0.3, 0.5, 0.7, 0.9, 1.3, 2.0):
            for tv in (-0.3, 0.0, 0.3):
                q0 = e + sv * v + tv * nv
                if P['fam'] != 'S' and q0.min() <= 0: continue
                seeds.append(q0)
    res['seeds_tried'] = len(seeds); res['seeds_conv'] = 0
    if seeds:
        Qc, conv, TT, R = newton_batch(Mp, np.array(seeds), scale)
        for q, c, t_, r in zip(Qc, conv, TT, R):
            if c and np.linalg.norm(q - xs[[0, 2]]) > 1e-4 * scale:
                res['seeds_conv'] += 1; add(q, t_, r)
    info = []
    sg = SIGN.get(P['fam'], (1, 1, 1))
    for q, T, r in sorted(cyc, key=lambda c: np.linalg.norm(c[0] - xs[[0, 2]])):
        x0 = np.array([q[0], xs[1], q[1]]); N = max(200, int(round(T / h)))
        mu, traj = monodromy(S, x0, T, N)
        k = int(np.argmin(abs(mu - 1))); rest = np.delete(mu, k)
        lv = 0
        for x in traj:
            z = [sg[i] * (x[i] - xs[i]) for i in range(3)]
            seq = [w for w in z + [-z[0]] if abs(w) > 1e-12]
            lv = max(lv, sum(1 for a_, b_ in zip(seq, seq[1:]) if a_ * b_ < 0))
        info.append(dict(q=[float(q[0]), float(q[1])], period=float(T), resid=float(r), triv=float(abs(mu[k] - 1)),
                         mults=[float(abs(z)) for z in rest], radius=float(np.linalg.norm(x0 - xs)), level=lv))
    res.update(ncycles=len(cyc), cycles=info)
    return res

def analyse(P):
    a = run(P, 400); out = dict(fam=P['fam'], idx=P['idx'], code='B', lam=float(a['lam']))
    if a.get('verdict') == 'OUT_OF_SCOPE':
        out['verdict'] = 'OUT_OF_SCOPE'; out['ncycles'] = 0; return out
    b = run(P, 800)
    agree = (a['ncycles'] == b['ncycles'] and all(abs(x['period'] - y['period']) < 1e-6 * x['period'] and
             np.linalg.norm(np.array(x['q']) - np.array(y['q'])) < 1e-6 * max(1.0, np.linalg.norm(y['q']))
             for x, y in zip(a['cycles'], b['cycles'])))
    out.update(h_agree=bool(agree), ncycles=b['ncycles'], cycles=b['cycles'], ncycles_h=a['ncycles'],
               start_fail=b['start_fail'], seeds_tried=b['seeds_tried'], seeds_conv=b['seeds_conv'])
    c = b['cycles']
    if P['fam'] in 'SC': out['verdict'] = 'CONTROL'
    elif b['ncycles'] >= 2 and a['ncycles'] >= 2: out['verdict'] = 'NO_CANDIDATE'
    elif (agree and b['ncycles'] == 1 and b['start_fail'] == 0 and c[0]['triv'] < 1e-4 and max(c[0]['mults']) < 1 - 1e-6
          and c[0]['level'] == 1):
        out['verdict'] = 'YES'
    else: out['verdict'] = 'UNDECIDED'
    return out

if __name__ == '__main__':
    a = sys.argv[1]
    if a == 'strogatz':
        print(json.dumps(analyse(dict(fam='S', idx='S', mu=-0.2))), flush=True)
    else:
        want = set(a.split(','))
        for P in points():
            if P['idx'] in want:
                print(json.dumps(analyse(P)), flush=True)
