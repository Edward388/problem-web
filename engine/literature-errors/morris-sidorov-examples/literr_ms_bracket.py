#!/usr/bin/env python3
"""Independent check of Morris-Sidorov (arXiv 1107.3506) Examples 8.11-8.13.

Family: A0 = [[1,1],[0,1]], A1 = [[1,0],[1,1]], pair {A0, alpha*A1}.
alpha_gamma = unique alpha with r(alpha) = gamma (1-ratio of extremal Sturmian orbit),
equivalently alpha_gamma = exp(-S'(gamma)), where S(p/q) = (1/q) log rho(A(w)) for the
Christoffel (mechanical) word w of slope p/q (MS Prop. 3.x 'sfunction'; S concave).

Method (differs from the product formula of MS Thm 2.5 / eq. (2.2)):
words are built directly from the floor formula w_k = floor((k+1)p/q) - floor(kp/q),
products are exact integer matrices, and alpha is bracketed by concavity:
for x1 < x2 < gamma < y1 < y2,  chord(y1,y2) <= S'(gamma) <= chord(x1,x2),
so exp(-chord(x1,x2)) <= alpha_gamma <= exp(-chord(y1,y2)).
Standard library only (fractions, decimal).
"""
import sys
from fractions import Fraction
from decimal import Decimal, getcontext
getcontext().prec = 90

def word(p, q):
    return [((k + 1) * p) // q - (k * p) // q for k in range(q)]

def trace_product(w):
    # product A_{w_n} ... A_{w_1} (left multiplication), integer entries
    a, b, c, d = 1, 0, 0, 1
    for x in w:
        if x == 0:   # A0 * M
            a, b, c, d = a + c, b + d, c, d
        else:        # A1 * M
            a, b, c, d = a, b, a + c, b + d
    assert a * d - b * c == 1
    return a + d

def S(fr):
    p, q = fr.numerator, fr.denominator
    t = Decimal(trace_product(word(p, q)))
    rho = (t + (t * t - 4).sqrt()) / 2
    return rho.ln() / q

def neighbours(g, Q):
    lo, hi = set(), set()
    for q in range(1, Q + 1):
        p = int(g * q)  # floor, g irrational
        lo.add(Fraction(p, q)); hi.add(Fraction(p + 1, q))
    lo = sorted(lo); hi = sorted(hi)
    return lo[-2], lo[-1], hi[0], hi[1]

def bracket(g, Q):
    x1, x2, y1, y2 = neighbours(g, Q)
    def dec(f):
        return Decimal(f.numerator) / Decimal(f.denominator)
    cl = (S(x2) - S(x1)) / dec(x2 - x1)
    cr = (S(y2) - S(y1)) / dec(y2 - y1)
    return (-cl).exp(), (-cr).exp(), (x1, x2, y1, y2)

def gammas():
    two = Decimal(2)
    cbrt2 = two ** (Decimal(1) / 3)
    e = Decimal(1).exp()
    return [
        ("HMST alpha_* gamma=(3-sqrt5)/2", (3 - Decimal(5).sqrt()) / 2, "0.74932654633036755794396194809"),
        ("MS Ex 8.11 gamma=sqrt5-2", Decimal(5).sqrt() - 2, "0.4596704785"),
        ("MS Ex 8.12 gamma=2^(1/3)-1", cbrt2 - 1, "0.5587336687"),
        ("MS Ex 8.13 gamma=(e-2)/(e-1)", (e - 2) / (e - 1), "0.7904851693"),
    ]

if __name__ == "__main__":
    Q = int(sys.argv[1]) if len(sys.argv) > 1 else 600
    for name, g, printed in gammas():
        lo, hi, fr = bracket(g, Q)
        # a printed value 'x...' with k decimals claims alpha in [x, x + 10^-k)
        k = len(printed.split(".")[1])
        plo, phi = Decimal(printed), Decimal(printed) + Decimal(10) ** (-k)
        consistent = (max(lo, hi) >= plo) and (min(lo, hi) < phi)
        print(name)
        print("  gamma =", str(g)[:22], " neighbours (Q=%d):" % Q, [str(f) for f in fr])
        w = abs(hi - lo)
        ws = "%.1e" % float(w) if w > Decimal(10) ** -80 else "below 1e-80 (working precision 90 digits)"
        print("  alpha_gamma in [%s, %s]  width %s" % (str(min(lo, hi))[:32], str(max(lo, hi))[:32], ws))
        print("  printed %s...  consistent with bracket: %s" % (printed, consistent))
