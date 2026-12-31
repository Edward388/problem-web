#!/usr/bin/env python3
"""LE-29: checks for arXiv:2612.08546v1 (pest-predator models with additional food xi).
Part A: Theorem 2.2 (uniform boundedness for every F, G with (A1)-(A4)) fails.
  Model (2.1): x' = x(1 - x/k) - y F(x,y,xi),  y' = beta y G(x,y,xi) - d y.
Part B: deficiency of the chemical reaction network realizations of Section 5 (Table 1, Lemma 5.4, Conjecture 1).
Standard library only. Usage: python3 le29_check.py"""
from fractions import Fraction as Fr
import math

def check(name, ok):
    print(("PASS " if ok else "FAIL ") + name)
    if not ok:
        raise SystemExit(1)

# ---------- Part A ----------
# Example: F = x/(1 + a(x+xi) + b y),  G = (x+xi)/(1 + a(x+xi)) + (x+xi)/(1 + a(x+xi) + b y), with a = b = xi = 1.
A_, B_, XI = Fr(1), Fr(1), Fr(1)
def Fx(x, y): D = 1 + A_*(x + XI) + B_*y; return (1 + A_*XI + B_*y)/D**2
def Fy(x, y): D = 1 + A_*(x + XI) + B_*y; return -B_*x/D**2
def Gx(x, y): u = x + XI; return 1/(1 + A_*u)**2 + (1 + B_*y)/(1 + A_*u + B_*y)**2
def Gy(x, y): u = x + XI; return -B_*u/(1 + A_*u + B_*y)**2
def F(x, y): return x/(1 + A_*(x + XI) + B_*y)
def G(x, y): u = x + XI; return u/(1 + A_*u) + u/(1 + A_*u + B_*y)
grid = [Fr(i, 4) for i in range(1, 41)] + [Fr(10**j) for j in range(1, 7)]
check("A: (A3) F_y, G_y < 0 and (A4) F_x, G_x > 0 on an exact rational grid of %d points" % len(grid)**2,
      all(Fx(x, y) > 0 and Gx(x, y) > 0 and Fy(x, y) < 0 and Gy(x, y) < 0 for x in grid for y in grid))
h = Fr(1, 10**9)
okd = True
for (x, y) in [(Fr(1, 3), Fr(2)), (Fr(5), Fr(1, 7))]:
    for f, df, dx, dy in [(F, Fx, h, 0), (F, Fy, 0, h), (G, Gx, h, 0), (G, Gy, 0, h)]:
        okd &= abs((f(x + dx, y + dy) - f(x, y))/h - df(x, y)) < Fr(1, 10**6)
check("A: closed-form derivatives agree with exact difference quotients", okd)
check("A: 0 <= F <= 1/a and 0 <= G <= 2/a on the grid ((A2) bounded)",
      all(0 <= F(x, y) <= 1 and 0 <= G(x, y) <= 2 for x in grid for y in grid))
# G >= g0 = xi/(1 + a xi) everywhere (first term increasing in x); so y' >= (beta g0 - d) y.
g0 = XI/(1 + A_*XI)
check("A: G >= g0 = 1/2 on the grid", all(G(x, y) >= g0 for x in grid for y in grid))
beta, d, k = 1.0, 0.2, 1.0
lam = beta*float(g0) - d
def rhs(x, y):
    return x*(1 - x/k) - y*x/(1 + (x + 1) + y), beta*y*((x + 1)/(1 + (x + 1)) + (x + 1)/(1 + (x + 1) + y)) - d*y
x, y, t, dt = 0.5, 0.5, 0.0, 1e-3
while t < 50 - 1e-12:
    k1 = rhs(x, y); k2 = rhs(x + dt/2*k1[0], y + dt/2*k1[1]); k3 = rhs(x + dt/2*k2[0], y + dt/2*k2[1]); k4 = rhs(x + dt*k3[0], y + dt*k3[1])
    x += dt/6*(k1[0] + 2*k2[0] + 2*k3[0] + k4[0]); y += dt/6*(k1[1] + 2*k2[1] + 2*k3[1] + k4[1]); t += dt
lb = 0.5*math.exp(lam*50)
print("A: beta=1, d=0.2, k=1, (x0,y0)=(0.5,0.5): y(50) = %.3e, exact lower bound y0 e^{0.3 t} = %.3e" % (y, lb))
check("A: y(t) >= y0 exp((beta g0 - d) t) grows without bound (beta g0 - d = 0.3 > 0)", lam > 0 and y >= lb)

# ---------- Part B ----------
# Realization rule of Section 5: s = 1/denominator is a third species; each monomial term of x', y', s'
# becomes one reaction, reactant = monomial in (X, Y, S), product = reactant +- 1 in that species
# ("two" rule: a term with numerical coefficient +-2 moves by 2, the paper's choice in (5.10)).
VARS = ["x", "y", "s"]
PARS = ["a", "b", "c", "beta", "d", "ik", "xi"]
ALL = VARS + PARS
IDX = {v: i for i, v in enumerate(ALL)}
def var(v): t = [0]*len(ALL); t[IDX[v]] = 1; return {tuple(t): Fr(1)}
def const(c): return {tuple([0]*len(ALL)): Fr(c)}
def add(*ps):
    r = {}
    for p in ps:
        for m, c in p.items(): r[m] = r.get(m, 0) + c
    return {m: c for m, c in r.items() if c != 0}
def mul(*ps):
    r = const(1)
    for p in ps:
        q = {}
        for m1, c1 in r.items():
            for m2, c2 in p.items():
                m = tuple(i + j for i, j in zip(m1, m2)); q[m] = q.get(m, 0) + c1*c2
        r = {m: c for m, c in q.items() if c != 0}
    return r
def scal(c, p): return {m: c*v for m, v in p.items()}
def diff(p, v):
    i = IDX[v]; r = {}
    for m, c in p.items():
        if m[i] > 0:
            mm = list(m); mm[i] -= 1; mm = tuple(mm); r[mm] = r.get(mm, 0) + c*m[i]
    return {m: c for m, c in r.items() if c != 0}
x_, y_, s_ = var("x"), var("y"), var("s")
def model(D, af):
    num = add(x_, var("xi")) if af else x_
    xd = add(x_, scal(-1, mul(var("ik"), x_, x_)), scal(-1, mul(x_, y_, s_)))
    yd = add(mul(var("beta"), num, y_, s_), scal(-1, mul(var("d"), y_)))
    Dd = add(mul(diff(D, "x"), xd), mul(diff(D, "y"), yd))
    return {"x": xd, "y": yd, "s": scal(-1, mul(s_, s_, Dd))}
def reactions(ode, two=False):
    R = set()
    for sp, p in ode.items():
        j = VARS.index(sp)
        for m, c in p.items():
            src = tuple(m[:3]); st = 2 if (two and abs(c) == 2) else 1
            dst = list(src); dst[j] += st if c > 0 else -st
            R.add((src, tuple(dst)))
    return R
def rank(vecs):
    M = [list(map(Fr, v)) for v in vecs]; r = 0
    for col in range(3):
        piv = next((i for i in range(r, len(M)) if M[i][col] != 0), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(len(M)):
            if i != r and M[i][col] != 0:
                f = M[i][col]/M[r][col]; M[i] = [p - f*q for p, q in zip(M[i], M[r])]
        r += 1
    return r
def deficiency(R):
    C = sorted({c for e in R for c in e}); par = {c: c for c in C}
    def f(u):
        while par[u] != u: par[u] = par[par[u]]; u = par[u]
        return u
    for u, v in R: par[f(u)] = f(v)
    l = len({f(c) for c in C}); s = rank([[q - p for p, q in zip(u, v)] for u, v in R])
    return len(C), l, s, len(C) - l - s
a, b, c, xi = var("a"), var("b"), var("c"), var("xi")
def U(af): return add(x_, xi) if af else x_
def D_BD(af): return add(const(1), mul(a, U(af)), mul(b, y_))
def D_CM(af): return add(const(1), mul(a, U(af)), mul(b, y_), mul(c, U(af), y_))
def D_CMb0(af): return add(const(1), mul(a, U(af)), mul(c, U(af), y_))   # Crowley-Martin with b = 0 (a, c > 0)
res = {}
for name, D in [("BD", D_BD), ("CM", D_CM), ("CMb0", D_CMb0)]:
    for af in (False, True):
        for two in (False, True):
            res[(name, af, two)] = deficiency(reactions(model(D(af), af), two))
for kk, v in sorted(res.items()): print("B: %-5s AF=%d rule=%s  (n, l, s, delta) =" % (kk[0], kk[1], "two" if kk[2] else "unit"), v)
check("B: Table 1 reproduced: BD 6, BD+AF 7, CM (20,8,3) delta 9, CM+AF (21,8,3) delta 10",
      res[("BD", False, False)][3] == 6 and res[("BD", True, False)][3] == 7
      and res[("CM", False, False)] == (20, 8, 3, 9) and res[("CM", True, True)] == (21, 8, 3, 10))
check("B: Lemma 5.4 with k = 1 fails: one O2 step BD -> CM changes delta by 3 (6 -> 9, and 7 -> 10 with AF)",
      res[("CM", False, False)][3] - res[("BD", False, False)][3] == 3
      and res[("CM", True, True)][3] - res[("BD", True, False)][3] == 3)
check("B: Conjecture 1 fails for O1 alone: Crowley-Martin with b = 0 goes 8 -> 10 under both realization rules",
      all(res[("CMb0", False, t)][3] == 8 and res[("CMb0", True, t)][3] == 10 for t in (False, True)))
print("ALL PASS")
