#!/usr/bin/env python3
"""LE-30: check of arXiv:2607.18613v1, Theorem 2.2 (ii) (explicit bound for the predator).
Model (1.2): x' = x(1 - x/K) - x y/(1 + x + alpha xi),
             y' = eta (x + xi)/(1 + x + alpha xi) y - delta y - c xi y^p,  1 < p <= 2.
Stated: y(t) <= max{y(0), M}, M = (2 Amax/(c xi))^(1/(p-1)), Amax = max over 0 <= x <= K of A(x),
A(x) = eta (x + xi)/(1 + x + alpha xi) - delta (and y(t) <= y(0) if Amax <= 0).
Standard library only. Usage: python3 le30_check.py"""
from fractions import Fraction as Fr

def check(name, ok):
    print(("PASS " if ok else "FAIL ") + name)
    if not ok:
        raise SystemExit(1)

K = xi = alpha = eta = c = Fr(1)
def A(x, delta): return eta*(x + xi)/(1 + x + alpha*xi) - delta
def ydot(x, y, delta, p):   # p = 2 or 3/2; y^p exact only for p = 2
    return A(x, delta)*y - c*xi*y**2 if p == 2 else None

# Example 1: p = 2, delta = 3/5. A is increasing (1 + (alpha-1) xi = 1 > 0), so Amax = A(K) = 1/15, M = 2/15.
d1 = Fr(3, 5)
Amax = A(K, d1); M = 2*Amax/(c*xi)
v = ydot(Fr(100), M, d1, 2)
print("Ex1: Amax =", Amax, " M =", M, " y'(0) at (x0, y0) = (100, M):", v)
check("Ex1 (p=2): y'(0) = 131/3825 > 0 at y0 = M, so y(t) > max{y(0), M} for small t > 0", Amax == Fr(1, 15) and M == Fr(2, 15) and v == Fr(131, 3825))

# Example 2: branch Amax <= 0 (paper: y(t) <= y(0)). delta = 7/10.
d2 = Fr(7, 10)
v2 = ydot(Fr(100), Fr(1, 100), d2, 2)
print("Ex2: Amax =", A(K, d2), " y'(0) at (100, 1/100):", v2)
check("Ex2 (Amax = -1/30 <= 0): y'(0) = 1429/510000 > 0, so y(t) > y(0) for small t > 0", A(K, d2) == Fr(-1, 30) and v2 == Fr(1429, 510000))

# Example 3: p = 3/2, delta = 3/5: M = (2 Amax)^2 = 4/225; y'(0) = M (A(100) - c xi M^(1/2)) with M^(1/2) = 2/15.
M3 = (2*Amax/(c*xi))**2
v3 = M3*(A(Fr(100), d1) - c*xi*Fr(2, 15))
check("Ex3 (p=3/2): M = 4/225, y'(0) = M (A(100) - 2/15) > 0 at (100, M)", M3 == Fr(4, 225) and (Fr(2, 15))**2 == M3 and v3 > 0)

# RK4 confirmation for Example 1 and the corrected constant M* = 2 S/(c xi), S = sup_{x>=0} A(x) = max{A(0), eta - delta}.
def rk4(x, y, delta, p, T=5.0, h=1e-4):
    def f(x, y):
        return (x*(1 - x/float(K)) - x*y/(1 + x + float(alpha*xi)),
                float(eta)*(x + float(xi))/(1 + x + float(alpha*xi))*y - float(delta)*y - float(c*xi)*y**p)
    ymax, t = y, 0.0
    while t < T - 1e-12:
        a1, b1 = f(x, y); a2, b2 = f(x + h/2*a1, y + h/2*b1); a3, b3 = f(x + h/2*a2, y + h/2*b2); a4, b4 = f(x + h*a3, y + h*b3)
        x += h/6*(a1 + 2*a2 + 2*a3 + a4); y += h/6*(b1 + 2*b2 + 2*b3 + b4); t += h; ymax = max(ymax, y)
    return ymax
ym = rk4(100.0, float(M), d1, 2)
print("Ex1 RK4: max y on [0, 5] = %.6f > M = %.6f" % (ym, float(M)))
check("Ex1 RK4: the trajectory from (100, M) exceeds M", ym > float(M) + 1e-3)
S = max(A(Fr(0), d1), eta - d1); Mstar = 2*S/(c*xi)
print("corrected constant for Ex1: S =", S, " M* =", Mstar)
ok = True
for x0 in (0.0, 0.5, 1.0, 10.0, 100.0, 1000.0):
    for y0 in (0.01, 0.5, 2.0):
        ok &= rk4(x0, y0, d1, 2, T=3.0, h=1e-3) <= max(y0, float(Mstar)) + 1e-9
check("M* = 4/5 bounds every sampled trajectory: y(t) <= max{y(0), M*} (existence of a uniform M is true)", S == Fr(2, 5) and Mstar == Fr(4, 5) and ok)
print("ALL PASS")
