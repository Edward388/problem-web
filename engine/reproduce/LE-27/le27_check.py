"""LE-27 reproduce: arXiv:2504.00344v1, Section 3.2 (direction of the Hopf bifurcation at E8).
Model (4): x' = x(1-x) - q x y - h,  y' = s y (1 - y/x)(y - m),  E8 = (x8, x8),  s = s2.
Exact Taylor coefficients, exact first Lyapunov coefficient (Guckenheimer-Holmes 3.4.11 in Q(sqrt M)),
and the sign of the paper's displayed sigma (coefficients and phi_1..phi_8 as printed).
Python 3 standard library only. The same section, with the same slips, appears in arXiv:2503.23970v1 (LE-24).
Run: python3 le27_check.py"""
from fractions import Fraction as Fr

class QW:
    """r + s*w with w^2 = M (M a positive Fraction, fixed per instance)."""
    __slots__ = ("r", "s", "M")
    def __init__(self, r, s=0, M=None):
        self.r = Fr(r); self.s = Fr(s); self.M = M
    def _c(self, o):
        if isinstance(o, QW):
            return o
        return QW(o, 0, self.M)
    def __add__(self, o):
        o = self._c(o); return QW(self.r + o.r, self.s + o.s, self.M or o.M)
    __radd__ = __add__
    def __neg__(self):
        return QW(-self.r, -self.s, self.M)
    def __sub__(self, o):
        return self + (-self._c(o))
    def __rsub__(self, o):
        return self._c(o) - self
    def __mul__(self, o):
        o = self._c(o); M = self.M or o.M
        return QW(self.r*o.r + (self.s*o.s*M if self.s and o.s else 0),
                  self.r*o.s + self.s*o.r, M)
    __rmul__ = __mul__
    def inv(self):
        M = self.M
        den = self.r*self.r - (self.s*self.s*M if self.s else 0)
        return QW(self.r/den, -self.s/den, M)
    def __truediv__(self, o):
        return self * self._c(o).inv()
    def sign(self):
        # sign of r + s*sqrt(M)
        r, s, M = self.r, self.s, self.M
        if s == 0: return (r > 0) - (r < 0)
        if r == 0: return (s > 0) - (s < 0)
        if r > 0 and s > 0: return 1
        if r < 0 and s < 0: return -1
        # opposite signs: compare r^2 with s^2 M
        d = r*r - s*s*M
        if d == 0: return 0
        return (1 if r > 0 else -1) if d > 0 else (1 if s > 0 else -1)
    def __float__(self):
        return float(self.r) + float(self.s) * float(self.M) ** 0.5 if self.s else float(self.r)
    def __repr__(self):
        return f"({self.r} + {self.s}*sqrt({self.M}))" if self.s else f"{self.r}"

def pmul(P, Q, maxdeg=3):
    R = {}
    for (i, j), c in P.items():
        for (k, l), d in Q.items():
            if i + j + k + l <= maxdeg:
                R[(i+k, j+l)] = R.get((i+k, j+l), 0) + c*d
    return R

def padd(P, Q, s=1):
    R = dict(P)
    for k, v in Q.items():
        R[k] = R.get(k, 0) + s*v
    return R

def subst(P, X, Y, maxdeg=3):
    """P(x,y) with x = X(.,.), y = Y(.,.) (linear polys), truncated at maxdeg."""
    R = {}
    for (i, j), c in P.items():
        T = {(0, 0): c}
        for _ in range(i): T = pmul(T, X, maxdeg)
        for _ in range(j): T = pmul(T, Y, maxdeg)
        R = padd(R, T)
    return R

def gh_l1(a, b, c, d, p, q, M):
    """Exact G-H coefficient 'a' (eq. 3.4.11) for x' = a x + b y + p, y' = c x + d y + q,
    p, q dicts {(i,j): coeff} of degree 2..3, a + d = 0, M = ad - bc > 0, b != 0.
    Returns a QW. Its sign decides the Hopf direction (negative = supercritical)."""
    assert a + d == 0 and M > 0 and b != 0
    w = QW(0, 1, Fr(M))
    one = QW(1, 0, Fr(M))
    # x = Y ; y = (w X - a Y)/b
    Xp = {(0, 1): one}
    Yp = {(1, 0): w / b, (0, 1): one * Fr(-a) / b}
    P = subst({k: one*v for k, v in p.items()}, Xp, Yp)
    Q = subst({k: one*v for k, v in q.items()}, Xp, Yp)
    F = {k: (Fr(a)*P.get(k, 0) + Fr(b)*Q.get(k, 0)) / w for k in set(P) | set(Q)}
    G = P
    g = lambda D, i, j: D.get((i, j), 0)
    Fxxx, Fxyy, Fxx, Fxy, Fyy = 6*g(F,3,0), 2*g(F,1,2), 2*g(F,2,0), g(F,1,1), 2*g(F,0,2)
    Gxxy, Gyyy, Gxx, Gxy, Gyy = 2*g(G,2,1), 6*g(G,0,3), 2*g(G,2,0), g(G,1,1), 2*g(G,0,2)
    cub = (Fxxx + Fxyy + Gxxy + Gyyy) * one
    quad = (Fxy*(Fxx + Fyy) - Gxy*(Gxx + Gyy) - Fxx*Gxx + Fyy*Gyy) * one
    return cub / 16 + quad / (w * 16)

def perko_bracket(a, b, c, A, B, fix=False):
    """The braces {...} of the printed formula (Lemma 4 of arXiv:2503.23970, attributed to
    Perko). A, B: dicts of a_ij, b_ij. If fix, a11*b02 in the ab(...) term -> a11*b20."""
    G = lambda D, i, j: D.get((i, j), 0)
    a20,a11,a02,a30,a21,a12,a03 = (G(A,2,0),G(A,1,1),G(A,0,2),G(A,3,0),G(A,2,1),G(A,1,2),G(A,0,3))
    b20,b11,b02,b30,b21,b12,b03 = (G(B,2,0),G(B,1,1),G(B,0,2),G(B,3,0),G(B,2,1),G(B,1,2),G(B,0,3))
    t2 = a11*b20 if fix else a11*b02
    br = (a*c*(a11**2 + a11*b02 + a02*b11) + a*b*(b11**2 + a20*b11 + t2)
          + c**2*(a11*a02 + 2*a02*b02) - 2*a*c*(b02**2 - a20*a02) - 2*a*b*(a20**2 - b20*b02)
          - b**2*(2*a20*b20 + b11*b20) + (b*c - 2*a**2)*(b11*b02 - a11*a20))
    br = br - (a**2 + b*c)*(3*(c*b03 - b*a30) + 2*a*(a21 + b12) + (c*a12 - b*b21))
    return br


def taylor(q, m, x8, s):
    """exact Taylor coefficients up to degree 3 at (x8, x8) by polynomial/series arithmetic"""
    h = x8 - (q + 1) * x8 * x8
    # f = (x8+u)(1-x8-u) - q (x8+u)(x8+v) - h
    X = {(0,0): x8, (1,0): Fr(1)}; Y = {(0,0): x8, (0,1): Fr(1)}
    f = padd(padd(pmul(X, {(0,0): 1 - x8, (1,0): Fr(-1)}), {k: -q*v for k, v in pmul(X, Y).items()}), {(0,0): -h})
    # 1/x = sum_k (-u)^k / x8^(k+1)
    invx = {(k, 0): Fr((-1)**k) / x8**(k+1) for k in range(4)}
    one_minus = padd({(0,0): Fr(1)}, {k: -v for k, v in pmul(Y, invx).items()})
    g = pmul(pmul(Y, one_minus), padd(Y, {(0,0): -m}))
    g = {k: s*v for k, v in g.items()}
    f = {k: v for k, v in f.items() if v != 0}; g = {k: v for k, v in g.items() if v != 0}
    return h, f, g

def paper_sigma_parts(q, m, x8, s):
    """Section 3.2 as printed: coefficients and phi_i exactly as printed (b20 = s(m/x8 - 2),
    phi6 = -a01^2 (2 a20 b20 + b11 a20))."""
    a10 = -2*x8 - q*x8 + 1; a01 = -q*x8; a20 = Fr(-1); a11 = -q; a30 = 0
    b10 = s*(x8 - m); b01 = s*(m - x8); b20 = s*(m/x8 - 2); b11 = s*(3 - 2*m/x8); b02 = s*(m/x8 - 2)
    b30 = s*(1/x8 - m/x8**2); b21 = s*(2*m/x8**2 - 3/x8); b12 = s*(3/x8 - m/x8**2); b03 = -s/x8
    M = a10*b01 - a01*b10
    phi = [a10*b10*(a11**2 + a11*b02), a10*a01*(b11**2 + a20*b11 + a11*b02), 0,
           -2*a10*b10*b02**2, -2*a10*a01*(a20**2 - b20*b02), -a01**2*(2*a20*b20 + b11*a20),
           (a01*b01 - 2*a10**2)*(b11*b02 - a11*a20),
           -(a10**2 + a01*b10)*(3*(b10*b03 - a01*a30) + 2*a10*b12 - a01*b21)]
    return dict(a10=a10, a01=a01, b10=b10, b01=b01, b20=b20, b11=b11, b02=b02, b30=b30, b21=b21,
                b12=b12, b03=b03, M=M), phi


def run(q, m, x8):
    q, m, x8 = Fr(q), Fr(m), Fr(x8)
    s = (2*x8 + q*x8 - 1)/(m - x8)
    h, f, g = taylor(q, m, x8, s)
    a, b = f.get((1,0), 0), f.get((0,1), 0); c, d = g.get((1,0), 0), g.get((0,1), 0)
    assert a + d == 0 and m < x8 < 1/(q+1) and x8 > 1/(2*(q+1)) and h > 0 and s > 0
    M = a*d - b*c
    A = {k: v for k, v in f.items() if sum(k) >= 2}; B = {k: v for k, v in g.items() if sum(k) >= 2}
    l = gh_l1(a, b, c, d, A, B, M)
    co, phi = paper_sigma_parts(q, m, x8, s)
    S = sum(phi)
    sgn = lambda v: (v > 0) - (v < 0)
    sign_paper = -sgn(co['a01']) * sgn(S)   # sigma = -3 pi/(2 a01 M^(3/2)) * sum(phi)
    print(f"q={q} x8={x8} m={m}: h={h} s2={s} M={M}")
    print(f"  b20 exact = {g.get((2,0),0)}   b20 printed = {co['b20']}")
    print(f"  paper: sum(phi) = {S}, a01 = {co['a01']}, sign(sigma) = {sign_paper:+d} -> "
          + ("supercritical" if sign_paper < 0 else "subcritical"))
    print(f"  exact first Lyapunov coefficient (G-H) = {l} -> "
          + ("supercritical" if l.sign() < 0 else "subcritical"))
    fixed = perko_bracket(a, b, c, A, B, fix=True)
    sign_fixed = -sgn(b) * sgn(fixed)
    print(f"  Lemma 4 with exact coefficients and a11*b20: sign(sigma) = {sign_fixed:+d} (agrees with exact: {sign_fixed == l.sign()})")
    return sign_paper, l.sign()

if __name__ == "__main__":
    bad = 0
    pts = [(2, Fr(1,10), Fr(1,5)), (1, Fr(1,10), Fr(3,10)), (Fr(3,2), Fr(1,5), Fr(1,4))]
    for pt in pts:
        sp_, st = run(*pt)
        bad += (sp_ != st)
    print("points where the paper's criterion gives the wrong direction:", bad, "of", len(pts))
