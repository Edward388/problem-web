#!/usr/bin/env python3
"""Numerical checks for R71 (global exponential stability of the augmented primal-dual
gradient flow with affine inequality constraints <=> quadratic growth of the augmented
Lagrangian at the optimal multiplier).

Python 3 standard library only. Floating point; illustration of the explicit constants,
not a proof. Every check prints a PASS or FAIL line; the last line is PASS if all passed.
"""
import math
import random
import sys

random.seed(20261231)
FAILS = []


def report(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + ((": " + detail) if detail else ""))
    if not ok:
        FAILS.append(name)


def dot(a, b):
    return sum(p * q for p, q in zip(a, b))


def norm(a):
    return math.sqrt(dot(a, a))


class Problem:
    """min f(x) s.t. T^T x <= b; T given by its columns."""

    def __init__(self, name, n, cols, b, rho, gradf, xstar, lamstar, l, Tnorm, kappa1, c):
        self.name, self.n, self.cols, self.b, self.rho = name, n, cols, b, rho
        self.m = len(cols)
        self.gradf, self.xs, self.ls = gradf, xstar, lamstar
        self.l, self.K, self.kappa1, self.c = l, Tnorm, kappa1, c

    def theta(self, x, lam):
        return [max(self.rho * (dot(Ti, x) - bi) + li, 0.0)
                for Ti, bi, li in zip(self.cols, self.b, lam)]

    def vel(self, z):
        """(x', lambda') of the flow: x' = -grad f - T theta, lambda' = (theta - lambda)/rho."""
        x, lam = z[:self.n], z[self.n:]
        th = self.theta(x, lam)
        g = self.gradf(x)
        dx = [-g[j] - sum(self.cols[i][j] * th[i] for i in range(self.m)) for j in range(self.n)]
        dl = [(th[i] - lam[i]) / self.rho for i in range(self.m)]
        return dx + dl

    def zstar(self):
        return list(self.xs) + list(self.ls)

    def dist(self, z):
        return norm([p - q for p, q in zip(z, self.zstar())])

    def grad_g(self, x):
        th = self.theta(x, self.ls)
        g = self.gradf(x)
        return [g[j] + sum(self.cols[i][j] * th[i] for i in range(self.m)) for j in range(self.n)]


def euler_adaptive(P, z0, t_end, stop=None, tol=1e-7, dtmax=0.05):
    """Explicit Euler with step-doubling error control. Returns list of (t, z)."""
    t, z, dt = 0.0, list(z0), 1e-3
    out = [(t, list(z))]
    while t < t_end:
        dt = min(dt, t_end - t)
        v = P.vel(z)
        z1 = [a + dt * b for a, b in zip(z, v)]
        zh = [a + 0.5 * dt * b for a, b in zip(z, v)]
        z2 = [a + 0.5 * dt * b for a, b in zip(zh, P.vel(zh))]
        err = norm([a - b for a, b in zip(z1, z2)])
        if err > tol * (1.0 + norm(z)) and dt > 1e-9:
            dt *= 0.5
            continue
        t += dt
        z = z2
        out.append((t, list(z)))
        if stop is not None and stop(t, z):
            break
        if err < 0.25 * tol * (1.0 + norm(z)):
            dt = min(2.0 * dt, dtmax)
    return out


def random_point(P, radius, admissible):
    zs = P.zstar()
    d = [random.gauss(0, 1) for _ in zs]
    s = radius / norm(d)
    z = [a + s * b for a, b in zip(zs, d)]
    if admissible:
        for i in range(P.n, P.n + P.m):
            z[i] = abs(z[i])
    return z


# ---- constants of the two proofs ----
def maker_constants(P):
    l, K, k1, rho, c = P.l, P.K, P.kappa1, P.rho, P.c
    LF = l + rho * K * K + 2 * K + 2 / rho
    h = rho * math.log(4)
    C1 = (2 + l * h) / math.sqrt(k1)
    d0 = 1 / (4 * (1 + 2 * C1 / rho))
    eps = min(d0 ** 3 / (8 * LF), h * d0 * d0 / 8)
    q = max(1 - c * eps, 0.25)
    M = q ** -0.5
    alpha = math.log(1 / q) / (2 * h)
    return dict(h=h, q=q, M=M, alpha=alpha)


def reader_constants(P):
    l, K, k1, rho, c = P.l, P.K, P.kappa1, P.rho, P.c
    l = l if l > 0 else 1.0
    eps = min(k1 * c * c * rho / (8 * K ** 4), K ** 4 * rho / (4 * k1 * c * c),
              k1 / (16 * K ** 4 * rho), k1 / (8 * K * K * l), 1 / (2 * K), K * K / (k1 * c))
    a = eps * k1 * c / (2 * K * K)
    beta = min(a * c / 4, 3 * eps * k1 / 8)
    return dict(eps=eps, a=a, beta=beta, M=math.sqrt(3), alpha=2 * beta / 3)


def W_and_dot(P, z, eps):
    n = P.n
    u = [z[j] - P.xs[j] for j in range(n)]
    v = [z[n + i] - P.ls[i] for i in range(P.m)]
    Tv = [sum(P.cols[i][j] * v[i] for i in range(P.m)) for j in range(n)]
    TTu = [dot(P.cols[i], u) for i in range(P.m)]
    vel = P.vel(z)
    W = 0.5 * dot(u, u) + 0.5 * dot(v, v) + eps * dot(u, Tv)
    Wd = dot([u[j] + eps * Tv[j] for j in range(n)], vel[:n]) + \
        dot([v[i] + eps * TTu[i] for i in range(P.m)], vel[n:])
    return W, Wd


# ---- problems ----
# E1: f strongly convex, one strictly active constraint (lambda* = 1).
E1 = Problem("E1", 2, [[1.0, 0.0]], [1.0], 1.0,
             lambda x: [x[0] - 2.0, x[1]], [1.0, 0.0], [1.0],
             l=1.0, Tnorm=1.0, kappa1=1.0, c=1.0)
# E2: f = (x1 + x2 - 2)^2/2 is NOT strongly convex; T = I, b = 0; x* = 0, lambda* = (2, 2).
# (G) holds with c = (3 - sqrt 5)/2: (max(y+2,0)-2) y >= max(y,0)^2 for every real y, and
# (x1+x2)^2 + max(x1,0)^2 + max(x2,0)^2 >= c |x|^2 (smallest eigenvalue of [[2,1],[1,1]]).
E2 = Problem("E2", 2, [[1.0, 0.0], [0.0, 1.0]], [0.0, 0.0], 1.0,
             lambda x: [x[0] + x[1] - 2.0, x[0] + x[1] - 2.0], [0.0, 0.0], [2.0, 2.0],
             l=2.0, Tnorm=1.0, kappa1=1.0, c=(3 - math.sqrt(5)) / 2)
# LP: min x1 + x2 s.t. -x1 <= 0, -x2 <= 0 (T = -I, b = 0); x* = 0, lambda* = (1, 1).
LP = Problem("LP", 2, [[-1.0, 0.0], [0.0, -1.0]], [0.0, 0.0], 1.0,
             lambda x: [1.0, 1.0], [0.0, 0.0], [1.0, 1.0],
             l=0.0, Tnorm=1.0, kappa1=1.0, c=0.0)

RADII = [1e-3, 1e-1, 1.0, 10.0, 1e2, 1e3, 1e4]

for P in (E1, E2):
    # (1) KKT / equilibrium
    report(P.name + " equilibrium: flow vanishes at z*", norm(P.vel(P.zstar())) < 1e-12)

    # (2) condition (G) with the stated c, on random points at many scales
    worst = float("inf")
    for r in RADII:
        for _ in range(3000):
            x = random_point(P, r, False)[:P.n]
            d = [a - b for a, b in zip(x, P.xs)]
            gg = P.grad_g(x)
            worst = min(worst, dot(gg, d) / dot(d, d))
    report(P.name + " condition (G) with c = %.6f" % P.c, worst >= P.c * (1 - 1e-9),
           "min secant ratio found %.6f" % worst)

    # (3) necessity inequalities on the lambda* slice:
    #     P >= |F(x, lambda*)|^2 / (L_g + 1/rho)  and  |F(x, lambda*)| >= c |x - x*|
    Lg = P.l + P.rho * P.K ** 2
    ok1 = ok2 = True
    for r in RADII:
        for _ in range(2000):
            z = random_point(P, r, False)
            x = z[:P.n]
            zz = x + list(P.ls)
            d = [a - b for a, b in zip(x, P.xs)]
            Pv = dot(P.grad_g(x), d)
            F2 = dot(P.vel(zz), P.vel(zz))
            if Pv < F2 / (Lg + 1 / P.rho) * (1 - 1e-9) - 1e-15:
                ok1 = False
            if math.sqrt(F2) < P.c * norm(d) * (1 - 1e-9):
                ok2 = False
    report(P.name + " slice inequality P >= |F(x,lambda*)|^2/(L_g + 1/rho)", ok1)
    report(P.name + " slice error bound |F(x,lambda*)| >= c|x - x*|", ok2)

    # (4) the independent reading's Lyapunov function W = |z-z*|^2/2 + eps <u, T v>:
    #     W' <= -beta |z - z*|^2 at random points of R^n x R^m (all starts, any sign of lambda)
    rc = reader_constants(P)
    okW = True
    worstW = -float("inf")
    for r in RADII:
        for _ in range(3000):
            z = random_point(P, r, False)
            W, Wd = W_and_dot(P, z, rc["eps"])
            d2 = P.dist(z) ** 2
            worstW = max(worstW, (Wd + rc["beta"] * d2) / d2)
            if Wd > -rc["beta"] * d2 * (1 - 1e-9):
                okW = False
            if not (0.25 * d2 * (1 - 1e-9) <= W <= 0.75 * d2 * (1 + 1e-9)):
                okW = False
    report(P.name + " reading's Lyapunov W: W' <= -beta|z-z*|^2 (eps=%.4g, beta=%.4g)" % (rc["eps"], rc["beta"]),
           okW, "max of (W' + beta|e|^2)/|e|^2 = %.4g" % worstW)

    # (5) trajectories: both sets of explicit constants bound |z(t) - z*|
    mc = maker_constants(P)
    ok_m = ok_r = ok_v = True
    hl = []
    for r in [0.5, 5.0, 50.0, 500.0]:
        for adm in (True, False):
            z0 = random_point(P, r, adm)
            d0 = P.dist(z0)
            traj = euler_adaptive(P, z0, 40.0)
            prev = d0
            half = None
            for t, z in traj:
                dd = P.dist(z)
                if dd > mc["M"] * math.exp(-mc["alpha"] * t) * d0 * (1 + 1e-6):
                    ok_m = False
                if dd > rc["M"] * math.exp(-rc["alpha"] * t) * d0 * (1 + 1e-6):
                    ok_r = False
                if dd > prev * (1 + 1e-6):
                    ok_v = False
                prev = dd
                if half is None and dd <= d0 / 2:
                    half = t
            if adm:
                hl.append((r, half))
    report(P.name + " maker's constants M=%.7f alpha=%.3g bound all trajectories" % (mc["M"], mc["alpha"]), ok_m)
    report(P.name + " reading's constants M=sqrt3 alpha=%.4g bound all trajectories" % rc["alpha"], ok_r)
    report(P.name + " |z(t) - z*| nonincreasing along trajectories", ok_v)
    halves = [h for _, h in hl]
    okh = all(h is not None for h in halves) and max(halves) < 3 * min(halves) + 1.0
    report(P.name + " half-life bounded in the start distance (GES observed)", okh,
           ", ".join("R=%g: %.3f" % (r, h if h is not None else float('nan')) for r, h in hl))

# ---- LP corollary ----
# (G) fails along d = (1, 1): T^T d = (-1, -1) <= 0 and grad f is constant.
ratios = []
for s in [1.0, 10.0, 100.0, 1000.0]:
    x = [s, s]
    ratios.append(dot(LP.grad_g(x), x) / dot(x, x))
report("LP secant ratio of (G) along d=(1,1) tends to 0", all(ratios[i + 1] < ratios[i] for i in range(3)) and ratios[-1] < 2e-3,
       ", ".join("%.4g" % v for v in ratios))
hl = []
for R in [4.0, 16.0, 64.0, 256.0]:
    z0 = [R, R, 1.0, 1.0]
    d0 = LP.dist(z0)
    traj = euler_adaptive(LP, z0, 4 * R, stop=lambda t, z, d0=d0: LP.dist(z) <= d0 / 2)
    t, z = traj[-1]
    hl.append((R, t if LP.dist(z) <= d0 / 2 * (1 + 1e-9) else None))
okg = all(h is not None for _, h in hl) and all(hl[i + 1][1] > 3 * hl[i][1] for i in range(3)) \
    and all(0.4 < h / R < 0.6 for R, h in hl[1:])
report("LP half-life grows with the start distance (about R/2: not GES)", okg,
       ", ".join("R=%g: %.3f" % (R, h if h is not None else float('nan')) for R, h in hl))

print("PASS" if not FAILS else "FAIL (%d): %s" % (len(FAILS), ", ".join(FAILS)))
sys.exit(0 if not FAILS else 1)
