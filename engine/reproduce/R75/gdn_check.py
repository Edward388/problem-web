"""Exact checks for R75 (injectivity of generalized divisive normalization).

Run: python3 -I gdn_check.py
Exact arithmetic: Fractions and the field Q(sqrt 2) (pairs a + b*sqrt2 with rational a, b).
"""
from fractions import Fraction as Fr


class Q2:
    """a + b*sqrt(2), a, b rational."""
    def __init__(self, a, b=0):
        self.a, self.b = Fr(a), Fr(b)
    def __add__(s, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __sub__(s, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(s.a - o.a, s.b - o.b)
    def __mul__(s, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(s.a * o.a + 2 * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = o if isinstance(o, Q2) else Q2(o)
        n = o.a * o.a - 2 * o.b * o.b
        return s * Q2(o.a / n, -o.b / n)
    def __eq__(s, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return s.a == o.a and s.b == o.b
    def __repr__(s):
        return f"{s.a} + {s.b}*sqrt2"
    def sign(s):
        # sign of a + b sqrt2, exactly
        a, b = s.a, s.b
        if b == 0:
            return (a > 0) - (a < 0)
        if a == 0:
            return (b > 0) - (b < 0)
        if a > 0 and b > 0: return 1
        if a < 0 and b < 0: return -1
        # opposite signs: compare a^2 and 2 b^2
        if a > 0: return 1 if a * a > 2 * b * b else -1
        return 1 if 2 * b * b > a * a else -1


ok = True
# Example E: n = 2, beta = (1, 1), gamma_12 = gamma_21 = 1, gamma_11 = gamma_22 = 0,
# alpha_12 = alpha_21 = 3, alpha_11 = alpha_22 = 2, eps = (1/2, 1/2).
# Balle et al. constraint set: alpha >= 1, beta > 0, gamma >= 0, 0 <= eps_i <= 1/alpha_ii.
alpha = [[2, 3], [3, 2]]; eps = [Fr(1, 2), Fr(1, 2)]
inside = all(a >= 1 for r in alpha for a in r) and all(0 <= eps[i] <= Fr(1, alpha[i][i]) for i in range(2))
print("PRED inside_constraint_set =", inside); ok &= inside
gain = eps[0] * alpha[0][1] * eps[1] * alpha[1][0]
print("PRED two_cycle_gain =", gain); ok &= (gain == Fr(9, 4))

# Collision: z = t(1,1), w = s(1,1), t = 2 + sqrt2, s = 2 - sqrt2.
# N_i(z)^2 = z_i^2 / (1 + z_j^3) (i != j); N_i > 0 on the open orthant, so equal squares <=> equal values.
t = Q2(2, 1); s = Q2(2, -1)
sq = lambda x: (x * x) / (1 + x * x * x)
lhs, rhs = sq(t), sq(s)
print("N1(z)^2 =", lhs, " N1(w)^2 =", rhs)
coll = (lhs == rhs) and t.sign() > 0 and s.sign() > 0 and not (t == s)
print("PRED collision_exact =", coll); ok &= coll
# identity behind it: t + s = (t s)^2
print("t+s =", t + s, " (ts)^2 =", (t * s) * (t * s))

# Jacobian determinant in log coordinates: det DF = 1 - K12 K21, K_ij = eps_i alpha_ij z_j^3 / (1 + z_j^3).
def detF(z1, z2):
    K12 = Fr(3, 2) * z2 ** 3 / (1 + z2 ** 3)
    K21 = Fr(3, 2) * z1 ** 3 / (1 + z1 ** 3)
    return 1 - K12 * K21
d1, d2 = detF(Fr(1), Fr(1)), detF(Fr(2), Fr(2))
print("PRED det_at_(1,1) =", d1, " PRED det_at_(2,2) =", d2)
ok &= (d1 > 0 and d2 < 0)

# Variant V with alpha_11 = alpha_22 = 1 and gamma_11 = gamma_22 = 1/100 > 0 (still in Balle's constraint set, and
# alpha_ii eps_i = 1/2 < 1, so Balle's starting point is defined). Exact det of I - K at (1,1) and (2,2).
alphaV = [[1, 3], [3, 1]]
insideV = all(a >= 1 for r in alphaV for a in r) and all(0 <= eps[i] <= Fr(1, alphaV[i][i]) for i in range(2))
print("PRED variant_inside_constraint_set =", insideV); ok &= insideV
def detK(z1, z2, g=Fr(1, 100)):
    z = [z1, z2]; gam = [[g, 1], [1, g]]
    sden = [1 + sum(gam[i][j] * z[j] ** alphaV[i][j] for j in range(2)) for i in range(2)]
    K = [[eps[i] * alphaV[i][j] * gam[i][j] * z[j] ** alphaV[i][j] / sden[i] for j in range(2)] for i in range(2)]
    return (1 - K[0][0]) * (1 - K[1][1]) - K[0][1] * K[1][0]
e1, e2 = detK(Fr(1), Fr(1)), detK(Fr(2), Fr(2))
print("PRED det_variant_(1,1) =", e1, " PRED det_variant_(2,2) =", e2)
ok &= (e1 > 0 and e2 < 0)

# Standard compression GDN gain: alpha = 2, eps = 1/2 -> every eps_i alpha_ij = 1.
print("PRED standard_gdn_edge_weight =", Fr(1, 2) * 2)

# Illustration (floats, not a proof): Balle's iteration on variant V from Balle's start
# z0_i = (gamma_ii^eps_i |y_i|)^(1/(1 - alpha_ii eps_i)); the iterates increase to the least preimage.
import math
g = 0.01
def N(z):
    return [z[0] / math.sqrt(1 + g * z[0] + z[1] ** 3), z[1] / math.sqrt(1 + g * z[1] + z[0] ** 3)]
for zt in ([0.5, 0.5], [3.0, 3.0]):
    y = N(zt)
    z = [(g ** 0.5 * y[i]) ** (1 / (1 - 0.5)) for i in range(2)]
    for k in range(5000):
        z = [math.sqrt(1 + g * z[0] + z[1] ** 3) * y[0], math.sqrt(1 + g * z[1] + z[0] ** 3) * y[1]]
    print("true", zt, "-> y", [round(v, 6) for v in y], "-> Balle iterate after 5000 steps", [round(v, 6) for v in z],
          "residual", max(abs(a - b) for a, b in zip(N(z), y)))
print("ALL CHECKS", "PASS" if ok else "FAIL")
