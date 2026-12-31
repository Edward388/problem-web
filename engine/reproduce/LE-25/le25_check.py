"""LE-25 reproduce: the planar Liapunov-number formula of Perko's textbook (2nd ed. 1996, Sec. 4.4,
Remark 1, p. 344), as copied in later papers, for x' = a x + b y + p(x,y), y' = c x - a y + q(x,y).
Compares the printed formula (term ab(b11^2 + a20 b11 + a11 b02)) and the corrected one (a11 b20)
with the exact first Lyapunov coefficient (Guckenheimer-Holmes 3.4.11 in Q(sqrt M), M = -a^2 - bc).
Python 3 standard library only. Run: python3 le25_check.py"""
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
    Perko p.353). A, B: dicts of a_ij, b_ij. If fix, a11*b02 in the ab(...) term -> a11*b20."""
    G = lambda D, i, j: D.get((i, j), 0)
    a20,a11,a02,a30,a21,a12,a03 = (G(A,2,0),G(A,1,1),G(A,0,2),G(A,3,0),G(A,2,1),G(A,1,2),G(A,0,3))
    b20,b11,b02,b30,b21,b12,b03 = (G(B,2,0),G(B,1,1),G(B,0,2),G(B,3,0),G(B,2,1),G(B,1,2),G(B,0,3))
    t2 = a11*b20 if fix else a11*b02
    br = (a*c*(a11**2 + a11*b02 + a02*b11) + a*b*(b11**2 + a20*b11 + t2)
          + c**2*(a11*a02 + 2*a02*b02) - 2*a*c*(b02**2 - a20*a02) - 2*a*b*(a20**2 - b20*b02)
          - b**2*(2*a20*b20 + b11*b20) + (b*c - 2*a**2)*(b11*b02 - a11*a20))
    br = br - (a**2 + b*c)*(3*(c*b03 - b*a30) + 2*a*(a21 + b12) + (c*a12 - b*b21))
    return br


import random

def sgn(v):
    return (v > 0) - (v < 0)

def check(a, b, c, A, B):
    a, b, c = Fr(a), Fr(b), Fr(c)
    M = -a*a - b*c
    l = gh_l1(a, b, c, -a, A, B, M)
    br = perko_bracket(a, b, c, A, B); brf = perko_bracket(a, b, c, A, B, fix=True)
    # sigma = -3 pi/(2 b M^(3/2)) * bracket; correct formula satisfies -bracket/(b*l) = 8 M exactly
    return M, l, br, brf

if __name__ == "__main__":
    A = {(1, 1): Fr(1)}; B = {(2, 0): Fr(1)}
    M, l, br, brf = check(Fr(3, 10), -1, Fr(4, 5), A, B)
    print("test system x' = 0.3x - y + xy, y' = 0.8x - 0.3y + x^2,  M =", M)
    print("  exact G-H first Lyapunov coefficient =", l, "-> supercritical (stable weak focus)")
    print("  printed bracket =", br, " sign(sigma) =", -sgn(Fr(-1))*sgn(br), "-> printed formula says subcritical")
    print("  corrected bracket (a11*b20) =", brf, " sign(sigma) =", -sgn(Fr(-1))*sgn(brf), "-> agrees")
    rnd = random.Random(2026)
    off_p = off_f = 0; N = 300
    for _ in range(N):
        while True:
            a = Fr(rnd.randint(-9, 9), 10); b = Fr(rnd.choice([-1, 1]) * rnd.randint(1, 9), 10)
            c = Fr(rnd.randint(-9, 9), 10)
            if -a*a - b*c > 0 and a != 0:
                break
        A = {k: Fr(rnd.randint(-5, 5), 4) for k in [(2,0),(1,1),(0,2),(3,0),(2,1),(1,2),(0,3)]}
        B = {k: Fr(rnd.randint(-5, 5), 4) for k in [(2,0),(1,1),(0,2),(3,0),(2,1),(1,2),(0,3)]}
        M, l, br, brf = check(a, b, c, A, B)
        if l.r == 0 and l.s == 0:
            continue
        def ok(x):
            return (QW(-x, 0, M) / (l * b)).r == 8*M and (QW(-x, 0, M) / (l * b)).s == 0
        off_p += not ok(br); off_f += not ok(brf)
    print(f"random systems with a != 0 (N={N}): identity -bracket/(b*l1) = 8M fails for printed formula in "
          f"{off_p}, for corrected formula in {off_f}")
