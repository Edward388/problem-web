"""Reproduce R70: direction of the Hopf bifurcation at E8 in the Xie-Zhu model (arXiv:2504.00344v1, model (4)).
    x' = x(1 - x) - q x y - h,   y' = s y (1 - y/x)(y - m).
Exact checks, standard library only (fractions):
  (A) symbolic: the cubic Taylor expansion of the shifted field, and the closed form
      16 l1 = Q/(e t^2 S^2) as an identity of Laurent polynomials (Guckenheimer-Holmes coefficient);
  (B) pointwise: l1 computed exactly in Q(omega), omega^2 = det J, from the Taylor coefficients of the ORIGINAL field
      (no factorisation used), compared with the closed form at many rational Hopf points, q <= 2 and q > 2;
  (C) the explicit supercritical family m = X/2, a = (q - 2)/(8 q^2) for every q > 2 (integer polynomial in w = q - 2);
  (D) the q <= 2 side (sample points, all l1 > 0) and the boundary q = 2 (l1 > 0, tending to 0 at the edge a -> 0+);
  (E) the thresholds m* at four (q, X).
Usage: python3 -I check_r70.py      (last line: PASS)"""
from fractions import Fraction as Fr
import math

fails = []
def check(cond, label):
    if not cond:
        fails.append(label)
        print('FAIL:', label)

# ---------- generic sparse polynomials: dict exponent-tuple -> coefficient ----------
def padd(*ps):
    o = {}
    for p in ps:
        for k, v in p.items():
            o[k] = o.get(k, 0) + v
    return {k: v for k, v in o.items() if v != 0}
def pmul(*ps, n=None):
    o = None
    for p in ps:
        if o is None:
            o = dict(p); continue
        r = {}
        for k1, v1 in o.items():
            for k2, v2 in p.items():
                k = tuple(x + y for x, y in zip(k1, k2))
                r[k] = r.get(k, 0) + v1 * v2
        o = {k: v for k, v in r.items() if v != 0}
    return o
def psc(c, p): return {k: c * v for k, v in p.items() if c * v != 0}
def ppow(p, n, one):
    o = dict(one)
    for _ in range(n): o = pmul(o, p)
    return o

# ================= (A) symbolic =================
# variables: (xi, ze, a, b, r, p, w); w = omega, b = -t = -qX, r = 1/X, p = 1/(X - m)
NV = 7
def var(i, e=1):
    t = [0] * NV; t[i] = e; return {tuple(t): Fr(1)}
ONE = {(0,) * NV: Fr(1)}
XI, ZE, A, B, R, PP, W = [var(i) for i in range(NV)]
def trunc(p, deg):   # total degree in (xi, ze) <= deg
    return {k: v for k, v in p.items() if k[0] + k[1] <= deg}
# A1: series check, in variables u = xi, v = ze for the moment:
u, v = XI, ZE
lhs = trunc(pmul(A, padd(u, psc(-1, v)), padd(ONE, pmul(PP, v)), padd(ONE, pmul(R, v)),
                 padd(*[psc((-1) ** k, ppow(pmul(R, u), k, ONE)) for k in range(4)])), 3)
G2 = pmul(A, padd(psc(-1, pmul(R, u, u)), pmul(padd(PP, psc(2, R)), u, v), psc(-1, pmul(padd(PP, R), v, v))))
G3 = pmul(A, padd(pmul(R, R, u, u, u), psc(-1, pmul(R, padd(PP, psc(2, R)), u, u, v)),
                  pmul(R, padd(psc(2, PP), R), u, v, v), psc(-1, pmul(PP, R, v, v, v))))
check(lhs == padd(pmul(A, padd(u, psc(-1, v))), G2, G3), 'A1 cubic expansion of a(u-v)(1+pv)(1+rv)/(1+ru)')
# A2: GH expression in (xi, ze): u = xi, v = -(w ze + a xi)/b
u = XI
v = pmul(padd(psc(-1, pmul(W, ZE)), psc(-1, pmul(A, XI))), var(3, -1))
F = padd(psc(-1, pmul(u, u)), pmul(B, R, u, v))              # -u^2 - q u v, with q = -b r
G = pmul(A, padd(
    padd(psc(-1, pmul(R, u, u)), pmul(padd(PP, psc(2, R)), u, v), psc(-1, pmul(padd(PP, R), v, v))),
    padd(pmul(R, R, u, u, u), psc(-1, pmul(R, padd(PP, psc(2, R)), u, u, v)),
         pmul(R, padd(psc(2, PP), R), u, v, v), psc(-1, pmul(PP, R, v, v, v)))))
f = F
g = psc(-1, pmul(padd(pmul(A, F), pmul(B, G)), var(6, -1)))
def D(p, i, j):
    o = {}
    for k, c in p.items():
        if k[0] == i and k[1] == j:
            kk = (0, 0) + k[2:]
            o[kk] = o.get(kk, 0) + c * math.factorial(i) * math.factorial(j)
    return {k: c for k, c in o.items() if c != 0}
E = padd(D(f, 3, 0), D(f, 1, 2), D(g, 2, 1), D(g, 0, 3),
         pmul(var(6, -1), padd(pmul(D(f, 1, 1), padd(D(f, 2, 0), D(f, 0, 2))),
                              psc(-1, pmul(D(g, 1, 1), padd(D(g, 2, 0), D(g, 0, 2)))),
                              psc(-1, pmul(D(f, 2, 0), D(g, 2, 0))), pmul(D(f, 0, 2), D(g, 0, 2)))))
check(all(k[6] % 2 == 0 for k in E), 'A2 only even powers of omega')
# convert to Laurent polys in (a, t, r, p): b = -t, omega^2 = a e, e = t - a
def m4(i, e=1):
    t = [0] * 4; t[i] = e; return {tuple(t): Fr(1)}
ONE4 = {(0, 0, 0, 0): Fr(1)}
a4, t4, r4, p4 = m4(0), m4(1), m4(2), m4(3)
e4 = padd(t4, psc(-1, a4)); S4 = psc(2, m4(2, -1)); d4 = padd(p4, psc(-1, r4)); W4 = pmul(a4, e4)
levels = {}
for k, c in E.items():
    levels.setdefault(k[6] // 2, []).append({(k[2], k[3], k[4], k[5]): c * (-1) ** (k[3] % 2)})
check(set(levels) <= {-1, 0, 1}, 'A2 omega-levels')
acc = {}
for kk, terms in levels.items():
    acc = padd(acc, pmul(padd(*terms), ppow(W4, kk + 1, ONE4)))
lhs2 = pmul(acc, e4, t4, t4, S4, S4)
Q4 = padd(psc(4, pmul(e4, e4, S4, padd(S4, psc(-1, e4)))),
          pmul(a4, padd(psc(8, pmul(e4, S4, S4)), psc(8, pmul(e4, e4, S4)), psc(28, pmul(a4, e4, S4)), psc(4, pmul(a4, S4, S4)),
                        psc(8, pmul(a4, e4, e4)), psc(16, pmul(a4, a4, S4)), psc(24, pmul(a4, a4, e4)), psc(16, pmul(a4, a4, a4)))),
          pmul(a4, d4, S4, padd(psc(2, pmul(e4, e4, S4)), psc(4, pmul(a4, e4, S4)), psc(2, pmul(a4, a4, S4)),
                                psc(4, pmul(a4, a4, e4)), psc(4, pmul(a4, a4, a4)))))
check(padd(lhs2, psc(-1, pmul(Q4, W4))) == {}, 'A2 identity 16 l1 (a e) e t^2 S^2 = Q (a e)')
print('(A) symbolic: cubic expansion and closed form 16 l1 = Q/(e t^2 S^2): identities hold:', not fails)

# ================= closed form =================
def closed(q, X, m):
    a = 1 - (2 + q) * X; t = q * X; e = t - a; S = 2 * X; d = m / (X * (X - m))
    K = 2*e*e*S + 4*a*e*S + 2*a*a*S + 4*a*a*e + 4*a**3
    Q0 = 4*e*e*S*(S - e) + a*(8*e*S*S + 8*e*e*S + 28*a*e*S + 4*a*S*S + 8*a*e*e + 16*a*a*S + 24*a*a*e + 16*a**3)
    Q = Q0 + a * d * S * K
    return Q, Q / (16 * e * t * t * S * S), Q0, K

# ================= (B) direct exact l1 from the original field =================
class QW:   # x + y*omega, omega^2 = W2 (rational, > 0)
    W2 = None
    def __init__(s, x, y=Fr(0)): s.x, s.y = Fr(x), Fr(y)
    def __add__(s, o): o = o if isinstance(o, QW) else QW(o); return QW(s.x + o.x, s.y + o.y)
    __radd__ = __add__
    def __neg__(s): return QW(-s.x, -s.y)
    def __sub__(s, o): return s + (-(o if isinstance(o, QW) else QW(o)))
    def __mul__(s, o):
        o = o if isinstance(o, QW) else QW(o)
        return QW(s.x*o.x + s.y*o.y*QW.W2, s.x*o.y + s.y*o.x)
    __rmul__ = __mul__
    def __eq__(s, o): o = o if isinstance(o, QW) else QW(o); return s.x == o.x and s.y == o.y
def bpmul(p1, p2, deg=3):   # bivariate polys in (u, v) with coefficients (Fraction or QW), truncated
    r = {}
    for (i1, j1), c1 in p1.items():
        for (i2, j2), c2 in p2.items():
            if i1 + i2 + j1 + j2 <= deg:
                k = (i1 + i2, j1 + j2); r[k] = r.get(k, 0) + c1 * c2
    return r
def bpadd(*ps):
    r = {}
    for p in ps:
        for k, c in p.items(): r[k] = r.get(k, 0) + c
    return r
def direct_l1(q, X, m):
    h = X - (1 + q) * X * X; s = (2*X + q*X - 1) / (m - X)
    U = {(1, 0): Fr(1)}; V = {(0, 1): Fr(1)}
    # F = (X+u)(1 - X - u) - q (X+u)(X+v) - h
    Fp = bpadd(bpmul({(0, 0): X, (1, 0): Fr(1)}, {(0, 0): 1 - X, (1, 0): Fr(-1)}),
               {k: -q * c for k, c in bpmul({(0, 0): X, (1, 0): Fr(1)}, {(0, 0): X, (0, 1): Fr(1)}).items()},
               {(0, 0): -h})
    # G = s y (1 - y/x)(y - m) = s (X+v) ((X+u) - (X+v)) (X+v - m) / (X+u), 1/(X+u) = sum (-u)^k / X^(k+1)
    inv = {(k, 0): Fr((-1) ** k) / X ** (k + 1) for k in range(4)}
    Gp = bpmul(bpmul(bpmul({(0, 0): s * X, (0, 1): s}, {(1, 0): Fr(1), (0, 1): Fr(-1)}), {(0, 0): X - m, (0, 1): Fr(1)}), inv)
    Fp = {k: c for k, c in Fp.items() if c != 0}; Gp = {k: c for k, c in Gp.items() if c != 0}
    assert Fp.get((0, 0), 0) == 0 and Gp.get((0, 0), 0) == 0
    a, b, c, dd = Fp.get((1, 0), 0), Fp.get((0, 1), 0), Gp.get((1, 0), 0), Gp.get((0, 1), 0)
    assert a + dd == 0 and -(a * a + b * c) > 0       # Hopf point
    W2 = -(a * a + b * c); QW.W2 = W2
    w = QW(0, 1); winv = QW(0, Fr(1) / W2)             # 1/omega = omega/W2
    Fn = {k: c_ for k, c_ in Fp.items() if sum(k) >= 2}; Gn = {k: c_ for k, c_ in Gp.items() if sum(k) >= 2}
    # u = xi, v = -(omega ze + a xi)/b ; polys in (xi, ze) over QW
    uu = {(1, 0): QW(1)}; vv = {(1, 0): QW(-a / b), (0, 1): QW(0, -1 / b)}
    def subst(P):
        out = {}
        for (i, j), c_ in P.items():
            t = {(0, 0): QW(c_)}
            for _ in range(i): t = bpmul(t, uu)
            for _ in range(j): t = bpmul(t, vv)
            out = bpadd(out, t)
        return out
    fF = subst(Fn); gG = subst(Gn)
    f_ = fF; g_ = {k: (a * c1 + b * gG.get(k, QW(0))) * (-1) * winv for k, c1 in
                   [(k, fF.get(k, QW(0))) for k in set(fF) | set(gG)]}
    def Dv(P, i, j): return P.get((i, j), QW(0)) * (math.factorial(i) * math.factorial(j))
    E_ = (Dv(f_, 3, 0) + Dv(f_, 1, 2) + Dv(g_, 2, 1) + Dv(g_, 0, 3)
          + winv * (Dv(f_, 1, 1) * (Dv(f_, 2, 0) + Dv(f_, 0, 2)) - Dv(g_, 1, 1) * (Dv(g_, 2, 0) + Dv(g_, 0, 2))
                    - Dv(f_, 2, 0) * Dv(g_, 2, 0) + Dv(f_, 0, 2) * Dv(g_, 0, 2)))
    assert E_.y == 0, 'l1 not rational'
    return E_.x / 16
def hopf_point(q, fx, fm):   # X = lo + (hi - lo) fx, m = X fm, with lo = 1/(2(1+q)), hi = 1/(2+q)
    lo, hi = Fr(1, 2) / (1 + q), Fr(1) / (2 + q)
    X = lo + (hi - lo) * fx
    return X, X * fm
def reader_M(q, X, m):   # the quantity M of the second proof (independent reading), beta = qX, D = beta - a, k = X/(X-m)
    a = 1 - (2 + q) * X; beta = q * X; Dd = beta - a; k = X / (X - m)
    return (2*a*(4*Dd*Dd - 3*Dd + 1) + 2*Dd*(1 - Dd)*(1 - 2*Dd) + 2*(k - 1)*a*(a + Dd - 3*a*Dd - Dd*Dd)) / 4
npts = nneg = 0
qs = [Fr(k, 4) for k in range(1, 33)] + [Fr(201, 100), Fr(21, 10), Fr(5, 2), Fr(10), Fr(40)]
fr = [Fr(1, 1000), Fr(1, 20), Fr(1, 4), Fr(1, 2), Fr(3, 4), Fr(19, 20), Fr(999, 1000)]
for q in qs:
    for fx in fr:
        for fm in [Fr(1, 100), Fr(1, 3), Fr(1, 2), Fr(9, 10)]:
            X, m = hopf_point(q, fx, fm)
            Q, l1c, _, _ = closed(q, X, m)
            l1d = direct_l1(q, X, m)
            check(l1d == l1c, 'B closed form vs direct at q=%s X=%s m=%s' % (q, X, m))
            check(reader_M(q, X, m) == Q / (8 * q * X), 'B second proof M = Q/(8 beta) at q=%s X=%s m=%s' % (q, X, m))
            if q <= 2: check(l1d > 0, 'D positive for q<=2 at q=%s X=%s m=%s' % (q, X, m))
            npts += 1; nneg += (l1d < 0)
for pt, val in [((2, Fr(1, 5), Fr(1, 10)), Fr(5)), ((1, Fr(3, 10), Fr(1, 10)), Fr(15, 8)), ((Fr(3, 2), Fr(1, 4), Fr(1, 5)), Fr(17, 6)),
                ((4, Fr(4, 25), Fr(2, 25)), Fr(-275, 3072)), ((6, Fr(3, 25), Fr(1, 100)), Fr(-1475, 3672))]:
    q, X, m = map(Fr, pt)
    check(direct_l1(q, X, m) == val and closed(q, X, m)[1] == val, 'B named point %s' % (pt,))
# the example of the independent reading: (q, h, s, m) = (4, 231/8000, 4/33, 33/400), X = 33/200
q, X, m = Fr(4), Fr(33, 200), Fr(33, 400)
check(X - (1 + q) * X * X == Fr(231, 8000) and (2*X + q*X - 1) / (m - X) == Fr(4, 33), 'B reader point parameters')
check(direct_l1(q, X, m) < 0 and direct_l1(q, X, m) == closed(q, X, m)[1], 'B reader point l1 < 0')
print('(B) direct exact l1 (original field, Q(omega)) = closed form at %d rational Hopf points (%d with l1 < 0); M of the second proof = Q/(8 beta) at all of them; named points:'
      ' l1 = 5, 15/8, 17/6 (LE-27 points, q <= 2) and -275/3072, -1475/3672 (q = 4, 6); the independent reading point (4, 231/8000, 4/33, 33/400): l1 < 0' % (npts, nneg))

# ================= (C) explicit family for every q > 2 =================
# univariate polys in w (list of Fractions, index = degree)
def uadd(*ps):
    n = max(len(p) for p in ps); return [sum(p[i] if i < len(p) else 0 for p in ps) for i in range(n)]
def umul(*ps):
    o = [Fr(1)]
    for p in ps:
        r = [Fr(0)] * (len(o) + len(p) - 1)
        for i, x in enumerate(o):
            for j, y in enumerate(p): r[i + j] += x * y
        o = r
    return o
def usc(c, p): return [c * x for x in p]
qw = [Fr(2), Fr(1)]                                   # q = w + 2
ah = umul(uadd(qw, [Fr(2)]), [Fr(0), Fr(1)])          # (2+q)(q-2) = (w+4) w
eh = uadd(usc(8, umul(qw, qw, qw)), usc(-2, umul([Fr(0), Fr(1)], uadd(qw, [Fr(1)]))))   # 8q^3 - 2(q-2)(q+1)
Sh = uadd(usc(16, umul(qw, qw)), usc(-2, [Fr(0), Fr(1)]))                               # 16 q^2 - 2(q-2)
A_, E_, S_ = ah, eh, Sh
Kh = uadd(usc(2, umul(E_, E_, S_)), usc(4, umul(A_, E_, S_)), usc(2, umul(A_, A_, S_)), usc(4, umul(A_, A_, E_)), usc(4, umul(A_, A_, A_)))
Q0h = uadd(usc(4, umul(E_, E_, S_, uadd(S_, usc(-1, E_)))),
           umul(A_, uadd(usc(8, umul(E_, S_, S_)), usc(8, umul(E_, E_, S_)), usc(28, umul(A_, E_, S_)), usc(4, umul(A_, S_, S_)),
                         usc(8, umul(A_, E_, E_)), usc(16, umul(A_, A_, S_)), usc(24, umul(A_, A_, E_)), usc(16, umul(A_, A_, A_)))))
H = uadd(Q0h, usc(2, umul(A_, Kh)))                   # d S = 2 on m = X/2
while H and H[-1] == 0: H.pop()
expected = [0, -8388608, -58458112, -165306368, -261943552, -263152352, -177144960, -81474744, -25391496, -5146624, -613888, -32768]
check(H == [Fr(c) for c in expected], 'C family polynomial H(w)')
check(H[0] == 0 and all(c < 0 for c in H[1:]), 'C all coefficients of H negative')
for q in [Fr(201, 100), Fr(5, 2), Fr(3), Fr(4), Fr(10), Fr(100), Fr(10**6)]:
    a = (q - 2) / (8 * q * q); X = (1 - a) / (2 + q); m = X / 2
    check(Fr(1, 2) / (1 + q) < X < 1 / (2 + q) and 0 < m < X, 'C admissible at q=%s' % q)
    Q, l1c, _, _ = closed(q, X, m)
    check(Q * (2 + q) ** 4 * (8 * q * q) ** 4 == sum(c * (q - 2) ** i for i, c in enumerate(H)), 'C scaling at q=%s' % q)
    check(l1c < 0, 'C l1 < 0 at q=%s' % q)
    if q <= 10: check(direct_l1(q, X, m) == l1c, 'C direct at q=%s' % q)
print('(C) family m = X/2, a = (q-2)/(8q^2): Q (2+q)^4 (8q^2)^4 = H(q-2), H has zero constant term and 11 negative coefficients;'
      ' admissible and l1 < 0 at q = 2.01, 2.5, 3, 4, 10, 100, 10^6')

# ================= (D) boundary q = 2 =================
q = Fr(2); prev = None; ok = True
for k in range(1, 9):
    a = Fr(1, 10 ** k); X = (1 - a) / 4
    for fm in [Fr(1, 100), Fr(1, 2), Fr(99, 100)]:
        Q, l1c, _, _ = closed(q, X, X * fm)
        ok = ok and l1c > 0
    Q, l1c, _, _ = closed(q, X, X / 1000)
    if prev is not None: ok = ok and l1c < prev
    prev = l1c
check(ok, 'D q = 2 edge: l1 > 0 and decreasing to 0 as a -> 0+')
check(prev < Fr(1, 10 ** 6), 'D q = 2 edge: l1 small near a = 0')
print('(D) q = 2: l1 > 0 at a = 10^-1 .. 10^-8 (m/X = 0.01, 0.5, 0.99), l1 -> 0+ as a -> 0+ (last value %.3e)' % float(prev))

# ================= (E) thresholds m* =================
for (q, X, mstar) in [(Fr(4), Fr(4, 25), Fr(7, 60)), (Fr(6), Fr(3, 25), Fr(359, 3450)),
                      (Fr(3), Fr(199, 1000), Fr(645521, 3337125)), (Fr(5, 2), Fr(11, 50), Fr(3602, 19125))]:
    a = 1 - (2 + q) * X; e = 2 * (1 + q) * X - 1; S = 2 * X
    _, _, Q0, K = closed(q, X, X / 2)
    ds = -Q0 / (a * S * K)
    check(ds > 0 and ds * X * X / (1 + ds * X) == mstar, 'E m* formula at q=%s' % q)
    check(closed(q, X, mstar)[1] == 0, 'E l1 = 0 at m*, q=%s' % q)
    eps = mstar / 10 ** 6
    check(closed(q, X, mstar - eps)[1] < 0 < closed(q, X, mstar + eps)[1], 'E sign change at m*, q=%s' % q)
print('(E) m* = 7/60, 359/3450, 645521/3337125, 3602/19125: l1 = 0 there, l1 < 0 just below, > 0 just above')
print('PASS' if not fails else 'FAILED: %d checks' % len(fails))
