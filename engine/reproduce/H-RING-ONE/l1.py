"""First Lyapunov coefficient (Kuznetsov 1998, eq. (3.20) form) at the Hopf point of a ring branch, mpmath 40 digits.
Used to check fold signals of the continuation near the Hopf point (l1 < 0: supercritical, no fold near Hopf)."""
import sys, math
sys.path.insert(0, sys.argv[1])
import mpmath as mp
from grid import points
mp.mp.dps = 40

def fk(kind, m):
    if kind == 'hill': return lambda u: 1 / (1 + u ** m)
    if kind == 'lin': return lambda u: u
    if kind == 'ppc': return lambda u: 1 / (1 + (1 + u - u * u + u ** 3) ** m)

def setup(P, lam, mode):
    if mode == 'Ra':
        A = [lam * P['d'][i] * (1, 2, 0.5)[i] for i in range(3)]; m = P['m']
    elif mode == 'Ca':
        A = [lam] * 3; m = P['m']
    else:
        A = list(P['A']); m = lam
    d = [mp.mpf(x) for x in P['d']]; A = [mp.mpf(x) for x in A]
    F = [fk(k, mp.mpf(m)) for k in P['kinds']]
    def loop(x1):
        x2 = A[1] * F[1](x1) / d[1]; x3 = A[2] * F[2](x2) / d[2]; return A[0] * F[0](x3) / d[0] - x1
    x1 = mp.findroot(loop, (mp.mpf(0), A[0] / d[0]), solver='illinois')
    x2 = A[1] * F[1](x1) / d[1]; x3 = A[2] * F[2](x2) / d[2]; xs = [x1, x2, x3]
    D = [[mp.diff(F[i], xs[i - 1], n) * A[i] for n in (1, 2, 3)] for i in range(3)]
    return xs, D, d

def margin(D, d):
    K = abs(D[0][0] * D[1][0] * D[2][0]); a2 = sum(d); a1 = d[0] * d[1] + d[0] * d[2] + d[1] * d[2]
    return (d[0] * d[1] * d[2] + K - a2 * a1)

def l1(P, mode, lo, hi):
    for _ in range(200):
        mid = (lo + hi) / 2
        xs, D, d = setup(P, mid, mode)
        if margin(D, d) < 0: lo = mid
        else: hi = mid
    lam = (lo + hi) / 2; xs, D, d = setup(P, lam, mode)
    J = mp.matrix(3, 3)
    for i in range(3):
        J[i, i] = -d[i]; J[i, (i - 1) % 3] = D[i][0]
    ev, Q = mp.eig(J)
    k = max(range(3), key=lambda j: mp.im(ev[j])); om = mp.im(ev[k]); q = Q[:, k]
    evT, PT = mp.eig(J.T)
    kk = min(range(3), key=lambda j: abs(evT[j] + 1j * om)); p = PT[:, kk]
    dot = lambda a, b: sum(mp.conj(a[i]) * b[i] for i in range(3))
    p = p / mp.conj(dot(p, q))
    B = lambda u, v: mp.matrix([D[i][1] * u[(i - 1) % 3] * v[(i - 1) % 3] for i in range(3)])
    C = lambda u, v, w: mp.matrix([D[i][2] * u[(i - 1) % 3] * v[(i - 1) % 3] * w[(i - 1) % 3] for i in range(3)])
    qb = mp.matrix([mp.conj(x) for x in q])
    a1 = mp.lu_solve(J, B(q, qb))
    a2 = mp.lu_solve(2j * om * mp.eye(3) - J, B(q, q))
    val = dot(p, C(q, q, qb)) - 2 * dot(p, B(q, a1)) + dot(p, B(qb, a2))
    return lam, om, mp.re(val) / (2 * om), abs(dot(p, q) - 1)

mode = sys.argv[3]
if mode == 'C':
    for h in (2, 3, 4, 6):
        P = dict(fam='C', idx='C', kinds=('ppc',) * 3, m=float(h), d=(1.0, 1.0, 1.0), A=(1.0, 1.0, 1.0))
        try:
            lam, om, L, chk = l1(P, 'Ca', mp.mpf('0.1'), mp.mpf(10000))
            print('C h=%d a_H=%s l1=%s' % (h, mp.nstr(lam, 15), mp.nstr(L, 8)), flush=True)
        except Exception as ex:
            print('C h=%d error %s' % (h, ex), flush=True)
    sys.exit(0)
for P in points():
    if P['idx'] in sys.argv[2].split(','):
        lo, hi = (0.5, 20.0) if mode == 'Ra' else (1.5, P['m'])
        lam, om, L, chk = l1(P, mode, mp.mpf(lo), mp.mpf(hi))
        print(P['idx'], mode, 'lam_H=%s omega=%s l1=%s normchk=%s' % (mp.nstr(lam, 15), mp.nstr(om, 8), mp.nstr(L, 8), mp.nstr(chk, 3)), flush=True)
