"""Hopf gains and first Lyapunov coefficient for general-N rings (mpmath). Used (1) to fix a_H, hence the grid gains
a = kappa a_H, before any orbit search, and (2) to read the criticality of each Hopf point (l1 < 0 supercritical).
Hopf of a cyclic ring: det(lambda I - J) = prod(lambda + d_i) + K, K = prod A_i |f_i'(x*_{i-1})| (odd number of
decreasing links). Purely imaginary root i omega: sum arctan(omega / d_i) = pi, K_H = prod sqrt(omega^2 + d_i^2).
l1: Kuznetsov (1998) eq. (3.20) form, p normalised by conj(p).q = 1.
Usage: python3 rl1.py NAME[,NAME...] [amin amax]  -> one JSON line per config."""
import sys, json, math
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import numpy as np
import mpmath as mp
from rgrid import by_name, gains
mp.mp.dps = 40

def fmp(link):
    k = link[0]
    if k == 'hill':
        m = mp.mpf(link[1]); return lambda u: 1 / (1 + u ** m)
    if k == 'lin': return lambda u: u
    if k == 'dh':
        n = mp.mpf(link[1]); K = mp.mpf(link[2]); th = mp.mpf(link[3]) if len(link) > 3 else mp.mpf(1) / 2
        return lambda u: th / (1 + u ** n) + (1 - th) / (1 + (u / K) ** n)

def ffl(link):
    k = link[0]
    if k == 'hill':
        m = link[1]; return lambda u: 1.0 / (1.0 + max(u, 0.0) ** m)
    if k == 'lin': return lambda u: u
    if k == 'dh':
        n, K = link[1], link[2]; th = link[3] if len(link) > 3 else 0.5
        return lambda u: th / (1.0 + max(u, 0.0) ** n) + (1 - th) / (1.0 + (max(u, 0.0) / K) ** n)

def eq_float(cfg, a):
    A = gains(cfg, a); d = cfg['d']; N = cfg['N']; F = [ffl(l) for l in cfg['links']]
    def phi(x0):
        x = x0
        for i in range(1, N): x = A[i] * F[i](x) / d[i]
        return A[0] * F[0](x) / d[0] - x0
    lo, hi = 0.0, A[0] / d[0] * 1.0000001
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if phi(mid) > 0: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

def eq_mp(cfg, a):
    A = [mp.mpf(x) for x in gains(cfg, a)]; d = [mp.mpf(x) for x in cfg['d']]; N = cfg['N']; F = [fmp(l) for l in cfg['links']]
    def chain(x0):
        xs = [x0]
        for i in range(1, N): xs.append(A[i] * F[i](xs[-1]) / d[i])
        return xs
    phi = lambda x0: A[0] * F[0](chain(x0)[-1]) / d[0] - x0
    x0 = mp.findroot(phi, mp.mpf(eq_float(cfg, float(a))))
    return chain(x0), A, d, F

def KH(cfg):
    d = [mp.mpf(x) for x in cfg['d']]
    om = mp.findroot(lambda w: sum(mp.atan(w / di) for di in d) - mp.pi, mp.mpf(1))
    lo, hi = mp.mpf(0), mp.mpf(1)
    while sum(mp.atan(hi / di) for di in d) < mp.pi: hi *= 2
    for _ in range(200):
        mid = (lo + hi) / 2
        if sum(mp.atan(mid / di) for di in d) < mp.pi: lo = mid
        else: hi = mid
    om = (lo + hi) / 2
    return om, mp.fprod([mp.sqrt(om ** 2 + di ** 2) for di in d])

def Kof(cfg, a):
    xs, A, d, F = eq_mp(cfg, a); N = cfg['N']
    return abs(mp.fprod([A[i] * mp.diff(F[i], xs[i - 1]) for i in range(N)]))

def hopf_gains(cfg, amin=1e-2, amax=1e4, n=600):
    om, K_H = KH(cfg)
    mp.mp.dps = 20
    grid = np.exp(np.linspace(math.log(amin), math.log(amax), n))
    vals = [float(Kof(cfg, mp.mpf(a)) / K_H - 1) for a in grid]
    mp.mp.dps = 40
    out = []
    for j in range(n - 1):
        if vals[j] * vals[j + 1] < 0:
            lo, hi = mp.mpf(grid[j]), mp.mpf(grid[j + 1]); slo = vals[j]
            for _ in range(140):
                mid = (lo + hi) / 2; v = Kof(cfg, mid) / K_H - 1
                if (v < 0) == (slo < 0): lo = mid
                else: hi = mid
            out.append(((lo + hi) / 2, 'up' if vals[j] < 0 else 'down'))
    return om, K_H, out

def l1_at(cfg, a):
    xs, A, d, F = eq_mp(cfg, a); N = cfg['N']
    D = [[A[i] * mp.diff(F[i], xs[i - 1], k) for k in (1, 2, 3)] for i in range(N)]
    J = mp.matrix(N, N)
    for i in range(N):
        J[i, i] = -d[i]; J[i, (i - 1) % N] = D[i][0]
    ev, Q = mp.eig(J)
    k = min(range(N), key=lambda j: abs(mp.re(ev[j])) if mp.im(ev[j]) > 0 else mp.inf)
    om = mp.im(ev[k]); q = Q[:, k]
    evT, PT = mp.eig(J.T)
    kk = min(range(N), key=lambda j: abs(evT[j] + 1j * om)); p = PT[:, kk]
    dot = lambda u, v: mp.fsum(mp.conj(u[i]) * v[i] for i in range(N))
    p = p / mp.conj(dot(p, q))
    B = lambda u, v: mp.matrix([D[i][1] * u[(i - 1) % N] * v[(i - 1) % N] for i in range(N)])
    C = lambda u, v, w: mp.matrix([D[i][2] * u[(i - 1) % N] * v[(i - 1) % N] * w[(i - 1) % N] for i in range(N)])
    qb = mp.matrix([mp.conj(x) for x in q])
    a1 = mp.lu_solve(J, B(q, qb)); a2 = mp.lu_solve(2j * om * mp.eye(N) - J, B(q, q))
    val = dot(p, C(q, q, qb)) - 2 * dot(p, B(q, a1)) + dot(p, B(qb, a2))
    return float(om), float(mp.re(val) / (2 * om)), float(abs(dot(p, q) - 1)), float(mp.re(ev[k]))

if __name__ == '__main__':
    amin = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-2
    amax = float(sys.argv[3]) if len(sys.argv) > 3 else 1e4
    for name in sys.argv[1].split(','):
        cfg = by_name(name)
        om, K_H, hs = hopf_gains(cfg, amin, amax)
        rows = []
        for a, kind in hs:
            om2, L1, chk, rel = l1_at(cfg, a)
            rows.append(dict(aH=mp.nstr(a, 25), dir=kind, omega=om2, l1=L1, normchk=chk, re_at_H=rel))
        print(json.dumps(dict(name=name, omega_H=float(om), K_H=float(K_H), hopfs=rows)), flush=True)
