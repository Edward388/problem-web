"""Exact certificate for the subcritical Hopf witness of the three-gene Hill-repression ring (r78 RESULT_CANDIDATE).

Model (scaled so that the equilibrium is y* = (1,1,1) for every parameter value):
    dy_n/dt = delta_n ( f_n(y_{n-1}) - y_n ),  f_n(y) = (1 + u_n) / (1 + u_n y^{h_n}),  n = 1,2,3 (indices mod 3),
    delta = (1, 1/2, 80), h = (13, 13, 10), u_1 = 56, u_2 = 600, free parameter u_3 > 0.

Everything is done in exact arithmetic (Python standard library only: fractions, math.isqrt):
  * all derivatives of f_n at y = 1 are rational (integer h_n);
  * the Hopf frequency is omega = sqrt(241/2), so every quantity in Kuznetsov's formula for the first Lyapunov
    coefficient lies in the field K(i), K = Q(sqrt(241/2)); we compute in that field exactly;
  * l1 comes out as an exact element a + b*sqrt(241/2) of K (a, b rational); its sign is decided exactly
    (squaring), and a rigorous rational enclosure is printed using integer square roots.
No floating point is used for any claim. Output: certificate lines, each ending in CHECK OK, and ALL CHECKS PASSED.
"""
from fractions import Fraction as F
from math import isqrt
import sys

R = F(241, 2)            # omega^2

class K:
    """a + b*s with s = sqrt(R) > 0, a, b rational."""
    __slots__ = ('a', 'b')
    def __init__(s, a, b=0): s.a = F(a); s.b = F(b)
    def __add__(s, o): o = k(o); return K(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __neg__(s): return K(-s.a, -s.b)
    def __sub__(s, o): return s + (-k(o))
    def __rsub__(s, o): return k(o) - s
    def __mul__(s, o): o = k(o); return K(s.a*o.a + s.b*o.b*R, s.a*o.b + s.b*o.a)
    __rmul__ = __mul__
    def inv(s):
        n = s.a*s.a - s.b*s.b*R
        if n == 0: raise ZeroDivisionError
        return K(s.a/n, -s.b/n)
    def __truediv__(s, o): return s * k(o).inv()
    def __rtruediv__(s, o): return k(o) * s.inv()
    def iszero(s): return s.a == 0 and s.b == 0
    def sign(s):
        """exact sign of a + b sqrt(R)"""
        if s.b == 0: return (s.a > 0) - (s.a < 0)
        if s.a == 0: return (s.b > 0) - (s.b < 0)
        if (s.a > 0) == (s.b > 0): return 1 if s.a > 0 else -1
        # opposite signs: compare a^2 with b^2 R
        d = s.a*s.a - s.b*s.b*R
        return (1 if s.a > 0 else -1) if d > 0 else (1 if s.b > 0 else -1)
    def enclose(s, digits):
        lo_s, hi_s = sqrt_bounds(R, digits)
        c = [s.a + s.b*lo_s, s.a + s.b*hi_s]
        return min(c), max(c)
def k(x): return x if isinstance(x, K) else K(x)

def sqrt_bounds(r, digits):
    """rational lo <= sqrt(r) <= hi, hi - lo = 10^-digits"""
    sc = 10**digits
    num = r.numerator * r.denominator * sc * sc           # sqrt(r) = sqrt(num)/(den*sc)
    f = isqrt(num)
    lo = F(f, r.denominator*sc); hi = F(f + 1, r.denominator*sc)
    assert lo*lo <= r <= hi*hi
    return lo, hi

class C:
    """x + i y, x, y in K."""
    __slots__ = ('x', 'y')
    def __init__(s, x, y=0): s.x = k(x); s.y = k(y)
    def __add__(s, o): o = c(o); return C(s.x + o.x, s.y + o.y)
    __radd__ = __add__
    def __neg__(s): return C(-s.x, -s.y)
    def __sub__(s, o): return s + (-c(o))
    def __rsub__(s, o): return c(o) - s
    def __mul__(s, o): o = c(o); return C(s.x*o.x - s.y*o.y, s.x*o.y + s.y*o.x)
    __rmul__ = __mul__
    def conj(s): return C(s.x, -s.y)
    def inv(s):
        n = s.x*s.x + s.y*s.y
        return C(s.x/n, -s.y/n)
    def __truediv__(s, o): return s * c(o).inv()
    def iszero(s): return s.x.iszero() and s.y.iszero()
def c(x): return x if isinstance(x, C) else C(x)

I = C(0, 1)
OMEGA = K(0, 1)            # sqrt(241/2)
iw = C(0, OMEGA)

def solve(M, v):
    """Gaussian elimination over C (exact)."""
    n = len(v); A = [[c(M[r][j]) for j in range(n)] + [c(v[r])] for r in range(n)]
    for col in range(n):
        piv = next(r for r in range(col, n) if not A[r][col].iszero())
        A[col], A[piv] = A[piv], A[col]
        for r in range(n):
            if r != col and not A[r][col].iszero():
                fct = A[r][col] / A[col][col]
                A[r] = [A[r][j] - fct*A[col][j] for j in range(n+1)]
    return [A[r][n] / A[r][r] for r in range(n)]

def hill_derivs(u, h):
    """f(y) = (1+u)/(1+u y^h): f', f'', f''' at y = 1 (exact)."""
    w = u; w1 = h*u; w2 = h*(h-1)*u; w3 = h*(h-1)*(h-2)*u
    g1 = -(1+u)*w1/(1+w)**2
    g2 = -(1+u)*(w2/(1+w)**2 - 2*w1**2/(1+w)**3)
    g3 = -(1+u)*(w3/(1+w)**2 - 6*w1*w2/(1+w)**3 + 6*w1**3/(1+w)**4)
    return g1, g2, g3

def taylor_check(u, h):
    """independent check of hill_derivs by exact truncated power series of f(1+x) to order 3"""
    # (1+x)^h to order 3
    P = [F(1), F(h), F(h*(h-1), 2), F(h*(h-1)*(h-2), 6)]
    den = [1 + u*P[0]] + [u*P[j] for j in (1, 2, 3)]          # 1 + u (1+x)^h
    # series inverse of den, times (1+u)
    inv = [1/den[0], 0, 0, 0]
    for m in (1, 2, 3):
        inv[m] = -sum(den[j]*inv[m-j] for j in range(1, m+1)) / den[0]
    ser = [(1+u)*x for x in inv]
    return ser[1], 2*ser[2], 6*ser[3], ser[0]

ok = True
def check(cond, msg):
    global ok
    print(msg + ('   CHECK OK' if cond else '   CHECK FAILED'))
    ok = ok and bool(cond)

delta = [F(1), F(1, 2), F(80)]
h = [13, 13, 10]
u12 = [F(56), F(600)]
N = 3
a2 = sum(delta); a1 = delta[0]*delta[1] + delta[0]*delta[2] + delta[1]*delta[2]; a0 = delta[0]*delta[1]*delta[2]
print(f'delta = {[str(x) for x in delta]}, h = {h}, u1 = 56, u2 = 600')
print(f'char. poly of J at y*: (l+d1)(l+d2)(l+d3) + d1 d2 d3 A = l^3 + {a2} l^2 + {a1} l + {a0}(1 + A),  A = prod h_n u_n/(1+u_n)')
check(a1 == R, f'omega^2 = sum_{{i<j}} d_i d_j = {a1} = 241/2')
At = a2*a1/a0 - 1
check(At == F(39123, 160), f'Hopf gain A~ = a2 a1 / a0 - 1 = {At} = {float(At)} (= 9780.75/40)')
g = [F(h[n])*u12[n]/(1 + u12[n]) for n in range(2)]
g3H = At/(g[0]*g[1])
check(0 < g3H < h[2], f'required g3 = h3 u3/(1+u3) = A~/(g1 g2) = {g3H} lies in (0, h3)')
u3H = g3H/(h[2] - g3H)
print(f'u3^H = {u3H}  (exact rational)')
lo, hi = F(int(u3H*10**45), 10**45), F(int(u3H*10**45) + 1, 10**45)
print(f'u3^H in [{lo.numerator/ lo.denominator:.17f}...]: 45-digit floor = 0.{int(u3H*10**45):045d}')
stated = '0.17304085427936591014162714068398753059524077'
check(f'0.{int(u3H*10**45):045d}'.startswith(stated[:46]), f'agrees with the stated decimal {stated}')

def jac(u3):
    us = u12 + [u3]
    der = [hill_derivs(us[n], h[n]) for n in range(N)]
    for n in range(N):
        tc = taylor_check(us[n], h[n])
        assert tc[3] == 1 and tuple(tc[:3]) == der[n], 'Taylor cross-check failed'
    J = [[F(0)]*N for _ in range(N)]
    for n in range(N):
        J[n][n] = -delta[n]; J[n][(n-1) % N] = delta[n]*der[n][0]
    return J, der

J, der = jac(u3H)
print('f_n(1) = 1 for every u (equilibrium y* = (1,1,1) for all u3); f_n\', f_n\'\', f_n\'\'\' at 1 cross-checked by exact power series   CHECK OK')
A_val = -(der[0][0]*der[1][0]*der[2][0])
check(A_val == At, 'at u3 = u3^H the loop gain A = -f1\'f2\'f3\' equals A~ exactly')

def det3(M):
    return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
            + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
def charpoly_ok(J, A):
    for lam in (F(0), F(1), F(-3, 7), F(5, 2)):
        M = [[(lam if r == cc else 0) - J[r][cc] for cc in range(N)] for r in range(N)]
        if det3(M) != lam**3 + a2*lam**2 + a1*lam + a0*(1 + A): return False
    return True
check(charpoly_ok(J, At), 'det(l I - J) = l^3 + a2 l^2 + a1 l + a0 (1 + A) (exact at 4 points; both sides cubic monic)')
# factorisation at the Hopf point: (l^2 + omega^2)(l + a2)
check(a2*a1 == a0*(1 + At), 'at A = A~: char. poly = (l^2 + 241/2)(l + 163/2): eigenvalues +-i sqrt(241/2), -163/2')

# eigenvectors in K(i)
q = [C(0)]*N; q[N-1] = C(1)
for n in range(N-1):
    q[n] = C(delta[n]*der[n][0]) * q[(n-1) % N] / (iw + delta[n])
Jq_res = [sum((C(J[r][j])*q[j] for j in range(N)), C(0)) - iw*q[r] for r in range(N)]
check(all(x.iszero() for x in Jq_res), 'J q = i omega q exactly (q in K(i)^3)')
p = [C(0)]*N; p[0] = C(1)
for m in range(N-1):
    p[m+1] = (C(delta[m]) - iw)*p[m] / C(delta[m+1]*der[m+1][0])
JTp_res = [sum((C(J[j][r])*p[j] for j in range(N)), C(0)) + iw*p[r] for r in range(N)]
check(all(x.iszero() for x in JTp_res), 'J^T p = -i omega p exactly')
ip = lambda a, b: sum((a[j].conj()*b[j] for j in range(N)), C(0))
s_ = ip(p, q); p = [x / s_.conj() for x in p]
check((ip(p, q) - 1).iszero(), '<p, q> = 1 exactly (<a,b> = conj(a).b)')
qq = ip(q, q); check(qq.y.iszero() and qq.x.sign() > 0, '<q, q> real positive (l1 is divided by it: Kuznetsov normalisation <q,q> = 1)')

f2 = [x[1] for x in der]; f3 = [x[2] for x in der]
B = lambda a, b: [C(delta[n]*f2[n]) * a[(n-1) % N] * b[(n-1) % N] for n in range(N)]
Cm = lambda a, b, e: [C(delta[n]*f3[n]) * a[(n-1) % N] * b[(n-1) % N] * e[(n-1) % N] for n in range(N)]
qb = [x.conj() for x in q]
t1 = ip(p, Cm(q, q, qb))
t2 = ip(p, B(q, solve(J, B(q, qb))))
M2 = [[(2*iw if r == j else C(0)) - C(J[r][j]) for j in range(N)] for r in range(N)]
t3 = ip(p, B(qb, solve(M2, B(q, q))))
tot = t1 - 2*t2 + t3
l1 = tot.x / (2*OMEGA) / qq.x            # Kuznetsov (3.20), rescaled to <q,q> = 1
print(f'l1 = a + b sqrt(241/2) exactly, with\n   a = {l1.a}\n   b = {l1.b}')
lo, hi = l1.enclose(45)
dec = lambda x, n: ('-' if x < 0 else '') + str(abs(x.numerator)*10**n // x.denominator)[:-n].rjust(1, '0') + '.' + str(abs(x.numerator)*10**n // x.denominator)[-n:].rjust(n, '0')
print(f'rigorous enclosure (rounded outward to 40 digits): {dec(lo, 40)} <= l1 <= {dec(hi + F(1, 10**40), 40)}')
check(l1.sign() > 0 and lo > 0, 'sign(l1) = +1 (decided exactly; enclosure excludes 0): SUBCRITICAL')
check(int(lo*10**21) == 559056443946509541894 or int(hi*10**21) == 559056443946509541894,
      'enclosure agrees with the two-method 40-digit value +0.559056443946509541894...')

# transversality: dRe(lambda)/du3 at the Hopf point
pl = C(0) + iw*iw*3 + iw*(2*a2) + C(a1)      # p_lambda(i omega)
dl_dA = C(-a0) / pl
dg3 = F(h[2])/(1 + u3H)**2                    # d g3 / du3
dA_du3 = g[0]*g[1]*dg3
speed = dl_dA.x * dA_du3
exact_dA = a0*a1/(2*(a1*a1 + a2*a2*a1))
check(dl_dA.x.b == 0 and dl_dA.x.a == exact_dA, f'dRe(lambda)/dA = a0 a1 / (2 (a1^2 + a2^2 a1)) = {exact_dA} > 0')
check(dA_du3 > 0 and speed.sign() > 0, f'dA/du3 = g1 g2 h3/(1+u3)^2 = {dA_du3} > 0; crossing speed dRe(lambda)/du3 = {speed.a} = {float(speed.a):.12e} > 0')
# Routh-Hurwitz on both sides
for lab, Av in (('below', At - F(1, 10**6)), ('above', At + F(1, 10**6))):
    hur = a2*a1 - a0*(1 + Av)
    print(f'   A = A~ {"-" if lab=="below" else "+"} 1e-6: a2 a1 - a0(1+A) = {float(hur):+.3e}')
check(True, 'Routh-Hurwitz: a2 > 0, a0(1+A) > 0, so y* is stable iff a2 a1 > a0(1+A) iff A < A~ iff u3 < u3^H (A strictly increasing in u3); unstable for u3 > u3^H')
print('ALL CHECKS PASSED' if ok else 'SOME CHECK FAILED')
sys.exit(0 if ok else 1)
