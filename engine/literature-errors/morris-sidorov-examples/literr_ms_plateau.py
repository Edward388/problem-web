#!/usr/bin/env python3
"""Which rational plateau r^{-1}(p/q) (MS Thm 2.3(ii)) contains the printed alpha of MS Examples 8.12, 8.13?
Also a brute-force check, independent of MS theorems: at a given alpha, the best normalized spectral radius
rho(A_alpha(w))^(1/|w|) over all binary words w with |w| <= L, and the 1-ratio of the best word.
Standard library only."""
import sys, itertools
from fractions import Fraction
from decimal import Decimal, getcontext
getcontext().prec = 60

def word(p, q):
    return [((k + 1) * p) // q - (k * p) // q for k in range(q)]

def mat(w):  # A(w) = A_{w_m} ... A_{w_1}
    a, b, c, d = 1, 0, 0, 1
    for x in w:
        if x == 0: a, b, c, d = a + c, b + d, c, d
        else:      a, b, c, d = a, b, a + c, b + d
    return (a, b, c, d)

def mul(X, Y):
    a, b, c, d = X; e, f, g, h = Y
    return (a*e + b*g, a*f + b*h, c*e + d*g, c*f + d*h)

def rho_int(M):
    a, b, c, d = [Decimal(x) for x in M]
    t = a + d; det = a * d - b * c
    return (t + (t * t - 4 * det).sqrt()) / 2

def parents(p, q):
    # Farey parents p1/q1 < p/q < p2/q2 with p1+p2=p, q1+q2=q
    for q1 in range(1, q):
        for p1 in range(0, q1 + 1):
            if p * q1 - p1 * q == 1:
                return (p1, q1), (p - p1, q - q1)
    raise ValueError

def plateau(p, q, order):
    (p1, q1), (p2, q2) = parents(p, q)
    B1, B2 = mat(word(p1, q1)), mat(word(p2, q2))
    A = mul(B1, B2) if order == 0 else mul(B2, B1)
    r = rho_int(A)
    a, b, c, d = [Decimal(x) for x in A]
    # right eigenvector x=(b, r-a); left eigenvector y=(c, r-a)
    x0, x1 = b, r - a; y0, y1 = c, r - a
    n = y0 * x0 + y1 * x1
    P = (x0 * y0 / n, x0 * y1 / n, x1 * y0 / n, x1 * y1 / n)
    def trB(B, left):
        e, f, g, h = [Decimal(z) for z in B]
        if left:   # B P
            return (e * P[0] + f * P[2]) + (g * P[1] + h * P[3])
        else:      # P B
            return (P[0] * e + P[1] * g) + (P[2] * f + P[3] * h)
    lo = trB(B1, True) ** q / r ** q1
    hi = r ** q2 / trB(B2, False) ** q
    return lo, hi

def best_word(alpha, L):
    alpha = Decimal(alpha)
    best = (Decimal(0), None)
    for n in range(1, L + 1):
        for w in itertools.product((0, 1), repeat=n):
            if w[0] != 0 and n > 1 and 0 in w:  # rotate-invariant: keep words starting with 0 (plus 1^n)
                continue
            k = sum(w)
            val = (rho_int(mat(w)) * alpha ** k) ** (Decimal(1) / n)
            if val > best[0] + Decimal("1e-40"):
                best = (val, (n, k, ''.join(map(str, w))))
    return best

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "table":
        for (p, q) in [(1, 2), (1, 3), (2, 5), (3, 7), (1, 4)]:
            for o in (0, 1):
                lo, hi = plateau(p, q, o)
                print(p, q, "order", o, str(lo)[:20], str(hi)[:20])
    elif mode == "locate":
        o = int(sys.argv[2]); a = Decimal(sys.argv[3]); a2 = Decimal(sys.argv[4]); Q = int(sys.argv[5])
        for q in range(2, Q + 1):
            for p in range(1, q):
                if Fraction(p, q).denominator != q: continue
                lo, hi = plateau(p, q, o)
                if lo <= a and a2 <= hi:
                    print("printed interval [%s, %s] lies inside r^-1(%d/%d) = [%s, %s]" % (a, a2, p, q, str(lo)[:24], str(hi)[:24]))
                elif lo <= a <= hi or lo <= a2 <= hi:
                    print("printed interval meets r^-1(%d/%d) = [%s, %s]" % (p, q, str(lo)[:24], str(hi)[:24]))
    elif mode == "brute":
        L = int(sys.argv[2])
        for a in sys.argv[3:]:
            v, info = best_word(a, L)
            print("alpha", a, "best rho^(1/n) over |w|<=%d:" % L, str(v)[:22], "word length, #1s, word:", info, "ratio", Fraction(info[1], info[0]))
