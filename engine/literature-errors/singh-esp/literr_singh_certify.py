# Singh et al., arXiv:2504.11757v1, Theorem 2.1: does rho(W) < 1/L give the echo state property? (2026-12-28).
# Run: python3 literr_singh_certify.py (standard library only, under a second).
"""Method A (derivation, certified): W = [[0, 10], [-0.012, 1.1]] (Yildiz, Jaeger and Kiebel 2012, Fig. 6) has
spectral radius below 1, and the zero-input map x -> tanh(W x) has fixed points other than the origin.

Fixed points (x1, x2) satisfy x1 = tanh(10 x2) and x2 = tanh(-0.012 x1 + 1.1 x2), i.e. s = x2 is a zero of
    g(s) = atanh(s) + 0.012 tanh(10 s) - 1.1 s   on (-1, 1).
The decimal module computes exp, ln and sqrt correctly rounded at the working precision (60 digits), so each value
below is within 1e-50 of the exact one; the script checks that every sign decision has a margin far above that.
Sign changes g(0.05) > 0, g(0.3) < 0, g(0.9) > 0 give, by the intermediate value theorem, zeros in (0.05, 0.3) and
(0.3, 0.9); g is odd, so there are two more in (-0.9, -0.05)."""
from decimal import Decimal as Dc, getcontext
getcontext().prec = 60
EPS = Dc("1e-40")                       # safety margin, far above the rounding error
w12, w21, w22 = Dc(10), Dc("-0.012"), Dc("1.1")
tr, det = w22, -w12 * w21               # w11 = 0
disc = tr * tr - 4 * det                # exactly 0.73
lam_max, lam_min = (tr + disc.sqrt()) / 2, (tr - disc.sqrt()) / 2
print("trace", tr, "det", det, "discriminant", disc)
print("eigenvalues (real): %.20f  %.20f" % (lam_max, lam_min))
assert disc > EPS and lam_max < 1 - EPS and lam_min > -1 + EPS
print("rho(W) < 1: True (rho = %.20f)" % lam_max)
def tanh(y): return 1 - 2 / ((2 * y).exp() + 1)
def atanh(s): return ((1 + s) / (1 - s)).ln() / 2
def g(s):
    s = Dc(s)
    return atanh(s) + Dc("0.012") * tanh(w12 * s) - w22 * s
vals = {s: g(s) for s in ("0.05", "0.3", "0.9")}
for s, v in vals.items(): print("g(%s) = %.20e" % (s, v))
assert vals["0.05"] > EPS and vals["0.3"] < -EPS and vals["0.9"] > EPS
print("nonzero fixed point exists: True (zeros of g in (0.05, 0.3) and (0.3, 0.9); oddness gives two more)")
# For comparison: the largest singular value of W (the classical sufficient condition is sigma_max(W) < 1/L).
a, b, c, dd = Dc(0), w12, w21, w22
p = a*a + b*b + c*c + dd*dd; q = (a*dd - b*c) ** 2
sigma_max = ((p + (p*p - 4*q).sqrt()) / 2).sqrt()
print("sigma_max(W) = %.6f (not below 1)" % sigma_max)
