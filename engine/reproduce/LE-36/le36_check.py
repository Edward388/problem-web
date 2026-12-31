#!/usr/bin/env python3
"""LE-36 reproduce: A. Tariverdi, "Physics-Based Communication Compression via
Lyapunov-Weighted Event-Triggered Control", arXiv:2512.03604v1 (3 Dec 2025).

Checks, on the paper's own example (Sec. 4.1), that the geometric claim of
Sec. 3.1 is false: the normal of the trigger half-space does not rotate with x
for a single-input plant, an error orthogonal to the Lyapunov gradient
grad V = 2Px can fire the trigger, and an error along grad V can never fire it.

Trigger (eq. 6): an event fires when 2 x^T P B K e >= sigma x^T P x.
Python 3 standard library only; all arithmetic is exact (fractions.Fraction),
floats are used only to print decimal values.
"""
import math
from fractions import Fraction as F

ok = True


def check(cond, msg):
    global ok
    print(("PASS " if cond else "FAIL ") + msg)
    ok = ok and cond


def mm(X, Y):
    return [[sum(X[i][k] * Y[k][j] for k in range(len(Y))) for j in range(len(Y[0]))] for i in range(len(X))]


def tr(X):
    return [list(r) for r in zip(*X)]


def mv(X, v):
    return [sum(X[i][k] * v[k] for k in range(len(v))) for i in range(len(X))]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


A = [[F(0), F(1)], [F(-2), F(3)]]
B = [[F(0)], [F(1)]]
K = [[F(-1), F(4)]]
Q = [[F(1), F(0)], [F(0), F(1)]]
SIGMA = F(1, 10)

BK = mm(B, K)
Acl = [[A[i][j] - BK[i][j] for j in range(2)] for i in range(2)]
check(Acl == [[0, 1], [-1, -1]], "A_cl = A - BK = [[0,1],[-1,-1]]")

# Solve A_cl^T P + P A_cl = -Q for symmetric P = [[p, q], [q, r]] (3 linear equations, exact).
# With A_cl = [[0,1],[-1,-1]]: (1,1): -2q = -1; (1,2): p - q - r = 0; (2,2): 2q - 2r = -1.
q = F(1, 2)
r = q + F(1, 2)
p = q + r
P = [[p, q], [q, r]]
L = [[x + y for x, y in zip(r1, r2)] for r1, r2 in zip(mm(tr(Acl), P), mm(P, Acl))]
check(L == [[-1, 0], [0, -1]], f"P = [[{p}, {q}], [{q}, {r}]] solves A_cl^T P + P A_cl = -I exactly")
lmax = (5 + math.sqrt(5)) / 4
check(abs(lmax - 1.8090) < 1e-4 and P[0][0] + P[1][1] == F(5, 2) and p * r - q * q == F(5, 4),
      f"lambda_max(P) = (5 + sqrt 5)/4 = {lmax:.4f}, 1/lambda_max = {1 / lmax:.4f} (as printed in the paper)")
PBK = mm(P, BK)


def lhs(x, e):  # 2 x^T P B K e
    return 2 * dot(x, mv(PBK, e))


def rhs(x):  # sigma x^T P x
    return SIGMA * dot(x, mv(P, x))


def fires(x, e):
    return lhs(x, e) >= rhs(x)


# 1. The normal v = (PBK)^T x does not rotate: it is always (B^T P x) K^T.
states = [(1, 0), (0, 1), (3, -7), (4, 3), (-2, 5)]
par = True
for s in states:
    x = [F(c) for c in s]
    v = mv(tr(PBK), x)
    btpx = mv(tr(B), mv(P, x))[0]
    par = par and v == [btpx * K[0][0], btpx * K[0][1]]
    print(f"     x = {s}: v = ({v[0]}, {v[1]}) = ({btpx}) * K^T, Px = {tuple(str(c) for c in mv(P, x))}")
check(par, "v = (PBK)^T x equals (B^T P x) K^T at every state listed: the normal line is fixed (direction K^T = (-1, 4))")

# 2. Error orthogonal to grad V at x = (1, 0) fires the trigger.
x = [F(1), F(0)]
Px = mv(P, x)
d = [F(1), F(-3)]
check(dot(d, Px) == 0, f"x = (1, 0): Px = ({Px[0]}, {Px[1]}), direction (1, -3) is orthogonal to Px (grad V = 2Px)")
check(lhs(x, d) == -13 and rhs(x) == F(3, 20), "2 x^T PBK (1,-3) = -13, sigma x^T P x = 3/20")
s_star = -rhs(x) / 13
estar = [s_star * c for c in d]
n2 = dot(estar, estar)
check(estar == [F(-3, 260), F(9, 260)] and n2 == F(9, 6760),
      f"threshold error e* = (-3/260, 9/260), |e*|^2 = {n2}, |e*| = {math.sqrt(n2):.4f} (|x| = 1)")
check(fires(x, estar) and not fires(x, [F(99, 100) * c for c in estar]),
      "trigger fires at e* and does not fire at 0.99 e* (e* orthogonal to grad V)")
check(all(fires(x, [m * c for c in estar]) for m in (2, 10, 100, 10 ** 6)),
      "trigger fires at 2 e*, 10 e*, 100 e*, 10^6 e*: larger orthogonal errors keep firing")

# 3. Error along grad V at x0 = (14/5, -2/5) never fires.
x0 = [F(14, 5), F(-2, 5)]
Px0 = mv(P, x0)
check(Px0 == [4, 1] and mv(K, Px0) == [0], "x0 = (14/5, -2/5): Px0 = (4, 1) and K (4, 1) = 0 (grad V(x0) lies in ker K)")
check(rhs(x0) == F(27, 25) and all(lhs(x0, [m * c for c in Px0]) == 0 for m in (F(1), F(-1), F(10 ** 6), F(-10 ** 6))),
      "e = s (4, 1), aligned with grad V(x0): 2 x0^T PBK e = 0 < sigma x0^T P x0 = 27/25 for every s: never fires")

# 4. Per unit norm, orthogonal errors move the trigger quantity 13 times more than aligned ones at x = (1, 0).
ea, eo = Px, [F(-1), F(3)]
ratio = (lhs(x, eo) ** 2 / dot(eo, eo)) / (lhs(x, ea) ** 2 / dot(ea, ea))
check(lhs(x, ea) == F(1, 2) and lhs(x, eo) == 13 and ratio == 169,
      "x = (1, 0): along Px the quantity is 1/2 (|e|^2 = 5/2), along (-1, 3) it is 13 (|e|^2 = 10); squared per-unit ratio = 169")

# 5. Grid: where does "orthogonal errors never fire" hold?
hold = fail = 0
for i in range(-6, 7):
    for j in range(-6, 7):
        if (i, j) == (0, 0):
            continue
        xs = [F(i), F(j)]
        Pxs = mv(P, xs)
        o = [-Pxs[1], Pxs[0]]  # orthogonal to Px
        never = lhs(xs, o) == 0  # linear in e: never fires along the line iff the coefficient is 0
        hold += never
        fail += not never
check(hold == 6 and fail == 162,
      f"integer states |x_i| <= 6: orthogonal errors never fire at {hold} states (B^T P x = 0), fire for some magnitude at {fail}")

print("ALL PASS" if ok else "SOME CHECK FAILED")
