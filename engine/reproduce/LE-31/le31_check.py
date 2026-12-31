#!/usr/bin/env python3
"""LE-31: check of a proof step in arXiv:2604.15624v1, Theorem 10 (augmented primal-dual gradient flow).
Problem: min f(x) s.t. T^T x <= b. Flow (8): with u = max(rho (T^T x - b) + lambda, 0),
  x' = -grad f(x) - T u,   lambda' = (u - lambda)/rho.
Error dynamics: z' = H(F(x), theta) z with grad f(x) - grad f(x*) = F(x)(x - x*), 0 <= F(x) <= l I, and
  H(F, theta) = [[-F - theta rho T T^T, -theta T], [theta T^T, (theta - 1)/rho]]   (theta in [0, 1]).
Step under test (proof of Theorem 10): "F(x) + rho T T^T >= gamma I, for some gamma > 0, when T^T x >= b".
Exact arithmetic in Q(sqrt 2) with fractions; the float simulations at the end are illustration only.
Standard library only. Usage: python3 le31_check.py"""
from fractions import Fraction as Fr
import math


class Q2:
    """a + b*sqrt(2), exact."""
    def __init__(s, a, b=0):
        s.a, s.b = Fr(a), Fr(b)
    def _c(o):
        return o if isinstance(o, Q2) else Q2(o)
    def __add__(s, o):
        o = Q2._c(o); return Q2(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __neg__(s):
        return Q2(-s.a, -s.b)
    def __sub__(s, o):
        return s + (-Q2._c(o))
    def __rsub__(s, o):
        return Q2._c(o) - s
    def __mul__(s, o):
        o = Q2._c(o); return Q2(s.a * o.a + 2 * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def sign(s):
        a, b = s.a, s.b
        if a >= 0 and b >= 0:
            return 0 if (a == 0 and b == 0) else 1
        if a <= 0 and b <= 0:
            return -1
        d = a * a - 2 * b * b
        if d > 0:
            return 1 if a > 0 else -1
        if d < 0:
            return 1 if b > 0 else -1
        return 0
    def __eq__(s, o):
        return (s - Q2._c(o)).sign() == 0


def mat(rows):
    return [[x if isinstance(x, Q2) else Q2(x) for x in r] for r in rows]
def madd(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]
def msc(c, A):
    return [[c * x for x in r] for r in A]
def mv(A, v):
    return [sum((A[i][j] * v[j] for j in range(len(v))), Q2(0)) for i in range(len(A))]
def psd2(H):
    det = H[0][0] * H[1][1] - H[0][1] * H[1][0]
    return H[0][0].sign() >= 0 and H[1][1].sign() >= 0 and det.sign() >= 0
def det2(H):
    return H[0][0] * H[1][1] - H[0][1] * H[1][0]
def Hmat(F, T, theta, rho):
    """3x3 H(F, theta) for n = 2, m = 1."""
    th, r = Q2(theta), Q2(rho)
    TT = [[T[i] * T[j] for j in range(2)] for i in range(2)]
    top = madd(msc(Q2(-1), F), msc(Q2(-1) * th * r, TT))
    return [top[0] + [-th * T[0]], top[1] + [-th * T[1]], [th * T[0], th * T[1], (th - 1) * Q2(1 / Fr(rho))]]


ok = True
def check(name, c):
    global ok
    print(("PASS " if c else "FAIL ") + name)
    ok = ok and bool(c)


I2 = mat([[1, 0], [0, 1]]); Z2 = mat([[0, 0], [0, 0]]); h = Fr(1, 2)
mu = Q2(1, Fr(-1, 2))  # 1 - 1/sqrt(2)

# ---------------- Examples A and B: n = 2, m = 1, T = e2, b = 0, cone C = {x2 >= |x1|} ----------------
# grad dist(x, C)^2/2 = G_k x on four closed cones (C, polar cone, two side cones).
G = {'C': Z2, 'polar': I2, 'side+': mat([[h, -h], [-h, h]]), 'side-': mat([[h, h], [h, h]])}
for k1, k2, d in [('C', 'side+', (1, 1)), ('C', 'side-', (-1, 1)), ('polar', 'side+', (1, -1)), ('polar', 'side-', (-1, -1))]:
    dv = [Q2(d[0]), Q2(d[1])]
    check(f"A/B: grad dist^2/2 continuous across the ray {d} ({k1}|{k2})", all(a == b for a, b in zip(mv(G[k1], dv), mv(G[k2], dv))))
extra = {'A': mat([[0, 0], [0, 1]]), 'B': mat([[1, 0], [0, 0]])}  # A: f = x2^2/2 + d^2/2, B: f = x1^2/2 + d^2/2
for ex in 'AB':
    conv = all(psd2(madd(G[k], extra[ex])) for k in G)
    smooth = all(psd2(madd(msc(Q2(2), I2), msc(Q2(-1), madd(G[k], extra[ex])))) for k in G)
    strong = all(psd2(madd(madd(G[k], extra[ex]), msc(-mu, I2))) for k in ('polar', 'side+', 'side-'))
    ker = all((mv(madd(G[k], extra[ex]), [Q2(1), Q2(0)])[0] - Fr(1, 2)).sign() >= 0 for k in ('side+', 'side-'))
    check(f"{ex}: Assumption 5 (0 <= Hess f <= 2 I on every piece)", conv and smooth)
    check(f"{ex}: Assumption 7 on the open half-plane x2 < 0 (Hess f >= (1 - 1/sqrt2) I on every piece meeting it)", strong)
    check(f"{ex}: Assumption 7 on ker T^T = {{x2 = 0}} (e1^T Hess f e1 >= 1/2)", ker)
gx0 = [mv(madd(G['C'], extra[ex]), [Q2(0), Q2(0)]) for ex in 'AB']
check("A/B: Assumption 6 (T^T T = 1); x* = 0, lambda* = 0, grad f(x*) = 0", all(c.sign() == 0 for g in gx0 for c in g))

# Example A: for x in the interior of C the segment [x*, x] lies in C, where Hess f = e2 e2^T; so the
# averaged Hessian F(x) used in the proof is e2 e2^T. Test point x = (1/2, 1).
FA = madd(G['C'], extra['A']); xA = [Q2(h), Q2(1)]
check("A: grad f(x) - grad f(x*) = F(x)(x - x*) at x = (1/2, 1) with F(x) = e2 e2^T (= (0, 1))", mv(FA, xA) == [Q2(0), Q2(1)] and all(a == b for a, b in zip(mv(FA, xA), [Q2(0), Q2(1)])))
TA = [Q2(0), Q2(1)]
for rho in (Fr(1, 10), Fr(1), Fr(10)):
    M = madd(FA, mat([[0, 0], [0, rho]]))
    H1 = Hmat(FA, TA, 1, rho)
    check(f"A (rho = {rho}): T^T x = 1 >= b, det(F(x) + rho T T^T) = 0, so no gamma > 0; H(F(x), 1) has the zero row e1", det2(M).sign() == 0 and all(c.sign() == 0 for c in H1[0]))

# Example B: at x = (0, 1) (infeasible, in C), grad f(x) = 0 = grad f(x*). Any admissible F has F e2 = 0,
# i.e. F = diag(p, 0); then H(F, 0) e2 = 0 for every such F: H(F(x), 0) is not Hurwitz, whatever F is chosen.
FB = madd(G['C'], extra['B'])
check("B: grad f(0, 1) = 0 = grad f(x*)", all(c.sign() == 0 for c in mv(FB, [Q2(0), Q2(1)])))
allzero = True
for p in (Fr(0), Fr(1, 3), Fr(1), Fr(2)):
    for rho in (Fr(1, 10), Fr(1), Fr(10)):
        H0 = Hmat(mat([[p, 0], [0, 0]]), [Q2(0), Q2(1)], 0, rho)
        allzero = allzero and all(c.sign() == 0 for c in mv(H0, [Q2(0), Q2(1), Q2(0)]))
check("B: H(diag(p, 0), 0) (0, 1, 0)^T = 0 for p in {0, 1/3, 1, 2}, rho in {1/10, 1, 10} (eigenvalue 0; no CLM for all x, theta)", allzero)

# ---------------- First check's instance: T = e1, b = 1, rho = 1, f = (x1 - 2)^2/2 + dist(x, C')^2/2,
# C' = {|x2| <= x1 - 1} (apex (1, 0)). x* = (1, 0), lambda* = 1 (constraint active).
gstar = (Fr(1) - 2, Fr(0))  # dist(x*, C') = 0 and its gradient vanishes at the apex
lam = -gstar[0] / 1
check("C': KKT at x* = (1, 0): grad f(x*) = (-1, 0) = -lambda* T with lambda* = 1 >= 0", gstar == (Fr(-1), Fr(0)) and lam == 1)
for s in (1, -1):
    He = mat([[Fr(3, 2), Fr(-s, 2)], [Fr(-s, 2), Fr(1, 2)]])
    check(f"C': edge-region Hessian e1 e1^T + n n^T (n = (1, {-s})/sqrt2) >= (1 - 1/sqrt2) I on x1 < 1", psd2(madd(He, msc(-mu, I2))))
check("C': normal-cone region Hessian e1 e1^T + I >= I on x1 < 1", psd2(madd(mat([[2, 0], [0, 1]]), msc(Q2(-1), I2))))
xC = (Fr(3), Fr(1, 2))
inC = abs(xC[1]) <= xC[0] - 1
gd = (xC[0] - 2 - (-1), Fr(0))  # in C': grad f = (x1 - 2, 0); minus grad f(x*) = (-1, 0)
FC = mat([[1, 0], [0, 0]])
check("C': x = (3, 1/2) lies in C'; grad f(x) - grad f(x*) = (2, 0) = diag(1, 0)(x - x*)", inC and gd == (Fr(2), Fr(0)) and mv(FC, [Q2(2), Q2(h)]) == [Q2(2), Q2(0)] and all(a == b for a, b in zip(mv(FC, [Q2(2), Q2(h)]), [Q2(2), Q2(0)])))
MC = madd(FC, mat([[1, 0], [0, 0]]))
H1 = Hmat(FC, [Q2(1), Q2(0)], 1, Fr(1))
check("C': F(x) + rho T T^T = diag(2, 0) is singular; H(F(x), 1) has the zero row e2", det2(MC).sign() == 0 and all(c.sign() == 0 for c in H1[1]))

print("ALL EXACT CHECKS", "PASS" if ok else "FAIL")


# ---------------- Illustration (floats): the CONCLUSION of Theorem 10 is not refuted ----------------
def projC(y1, y2):  # projection onto {y2 >= |y1|}
    if y2 >= abs(y1):
        return y1, y2
    if y2 <= -abs(y1):
        return 0.0, 0.0
    s = 1.0 if y1 >= 0 else -1.0
    t = (s * y1 + y2) / 2.0
    return s * t, t
def gradB(x1, x2):
    p1, p2 = projC(x1, x2)
    return x1 + (x1 - p1), (x2 - p2)
def gradCp(x1, x2):
    y1, y2 = x2, x1 - 1.0  # rotate so that C' becomes {y2 >= |y1|}
    p1, p2 = projC(y1, y2)
    return (x1 - 2.0) + (y2 - p2), (y1 - p1)
def simulate(grad, T, b, xs, ls, z, rho=1.0, dt=1e-3, tend=40.0):
    def rhs(z):
        x1, x2, l = z
        g1, g2 = grad(x1, x2)
        u = max(rho * (T[0] * x1 + T[1] * x2 - b) + l, 0.0)
        return (-g1 - T[0] * u, -g2 - T[1] * u, (u - l) / rho)
    for _ in range(int(tend / dt)):
        k1 = rhs(z); k2 = rhs([z[i] + dt / 2 * k1[i] for i in range(3)])
        k3 = rhs([z[i] + dt / 2 * k2[i] for i in range(3)]); k4 = rhs([z[i] + dt * k3[i] for i in range(3)])
        z = [z[i] + dt / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(3)]
    return math.sqrt((z[0] - xs[0]) ** 2 + (z[1] - xs[1]) ** 2 + (z[2] - ls) ** 2)
for z0 in ([0.0, 1.0, -20.0], [-2.0, 0.5, 0.0]):
    e = simulate(gradB, (0.0, 1.0), 0.0, (0.0, 0.0), 0.0, z0)
    print("B RK4 from %s: error at t = 40 is %.1e" % (z0, e))
    check(f"B (illustration): error at t = 40 below 1e-6 from {z0}", e < 1e-6)
for z0 in ([10.0, 10.0, 0.5], [5.0, 0.5, 0.5]):
    e = simulate(gradCp, (1.0, 0.0), 1.0, (1.0, 0.0), 1.0, z0)
    print("C' RK4 from %s: error at t = 40 is %.1e" % (z0, e))
    check(f"C' (illustration): error at t = 40 below 1e-5 from {z0}", e < 1e-5)
print("ALL PASS" if ok else "SOME CHECK FAILED")
raise SystemExit(0 if ok else 1)
