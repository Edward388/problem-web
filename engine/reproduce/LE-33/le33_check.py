#!/usr/bin/env python3
"""LE-33 reproduce: arXiv:2608.18251v1 (Sereno, Hernandez-Vargas), Theorem 1 (ii)-(iii).

Scalar plant z' = theta, y = z (A = 0, beta = 0, Psi = 1, C = 1), one mode (or two identical modes).
Observer (15) of the paper with Q = q, S(t_k) = s0, Lambda(t_k) = 0, Gamma(t_k) = g0.
Initial errors thetatilde(t_k) = 0, ztilde(t_k) = -1 (allowed: the theorem claims arbitrary initial conditions).

Part 1 (exact rational arithmetic): the error identities used in the sign argument.
Part 2 (closed form, q = rho_z = s0 = 1): S = 1, K = 1, Lambda = 1 - e^{-t}, eta = -e^{-t};
        excitation condition (14) holds; the forcing term of the thetatilde equation is positive.
Part 3 (high-precision integration, decimal arithmetic, 40 digits, RK4 at two step sizes) of the plant and the
        observer (15) themselves, at rho_theta = 0.03 (the value of the paper's example) and q = rho_z = s0 = g0 = 1:
        thetatilde(t) > 0 at every step after t_k, so the bound of Theorem 1 (ii), which is 0 here, fails.
Part 4: (iii) with eps_z of (32) fails at t = t_k for the valid constants c0 = 1, lambda = 1.
Standard library only.
"""
from fractions import Fraction as F
from decimal import Decimal as Dm, getcontext
import random

ok = True
def check(cond, msg):
    global ok
    print(("PASS " if cond else "FAIL ") + msg)
    ok = ok and cond

# ---------- Part 1: exact algebra at random rational states ----------
random.seed(1)
allgood = True
for _ in range(200):
    q = F(random.randint(1, 9), random.randint(1, 9))
    S = F(random.randint(1, 9), random.randint(1, 9))
    L = F(random.randint(-9, 9), random.randint(1, 9))
    G = F(random.randint(1, 9), random.randint(1, 9))
    zt = F(random.randint(-9, 9), random.randint(1, 9))
    tt = F(random.randint(-9, 9), random.randint(1, 9))
    K = q / S                                   # K = S^{-1} C' Q, C = 1
    dL = -K * L + 1                             # Lambda' = (A - K C) Lambda + Psi
    dtt = -(1 / G) * L * q * zt                 # thetatilde' = -Gamma^{-1} Lambda' C' Q C ztilde
    dzt = -K * zt + tt + L * dtt                # ztilde' = (A - K C) ztilde + Psi thetatilde + Lambda thetatilde'
    eta = zt - L * tt
    deta = dzt - dL * tt - L * dtt
    # eta' = (A - K C) eta
    if deta != -K * eta:
        allgood = False
    # cascade form: thetatilde' = -Gamma^{-1} N thetatilde - Gamma^{-1} Lambda q eta, N = q Lambda^2
    if dtt != -(q * L * L / G) * tt - (L * q / G) * eta:
        allgood = False
    # full Lyapunov derivative: V = Gamma tt^2, Gamma' = -rho Gamma + q L^2
    rho = F(3, 100)
    dG = -rho * G + q * L * L
    dV = dG * tt * tt + 2 * G * tt * dtt
    if dV != -rho * G * tt * tt - q * L * L * tt * tt - 2 * tt * L * q * eta:
        allgood = False
check(allgood, "part 1: eta' = -K eta, cascade form of thetatilde', and V' = -rho V - N tt^2 - 2 tt Lambda q eta (cross term) hold exactly at 200 rational states")
# at t_k: thetatilde = 0, eta = -1, any Lambda > 0, Gamma > 0: thetatilde' > 0 once Lambda > 0
L, G, q = F(1, 10), F(1), F(1)
check(-(L * q / G) * F(-1) > 0, "part 1: with thetatilde = 0, eta < 0, Lambda > 0, Gamma > 0 the forcing -Gamma^{-1} Lambda q eta is > 0 (exact)")

# ---------- Part 2: closed form for q = rho_z = s0 = 1 ----------
getcontext().prec = 40
one = Dm(1)
def ex(x):
    return x.exp()
# S' = -rho_z S + q with S(0) = q/rho_z = 1: S = 1 exactly (S' = 0 at S = 1).
check(F(-1) * F(1) + F(1) == 0, "part 2: S = 1 is the exact solution (S' = -S + 1 = 0), so K = 1")
# Lambda = 1 - e^{-t}: Lambda' = e^{-t} = -(1 - e^{-t}) + 1 identically; check at rational points with u = e^{-t} as a symbol:
check(all(F(1) - (F(1) - u) == u for u in (F(1, 2), F(1, 3), F(7, 9))), "part 2: Lambda = 1 - e^{-t} solves Lambda' = -Lambda + 1, Lambda(0) = 0 (identity in u = e^{-t})")
# eta = -e^{-t} = -u: d/dt(-u) = u = -K * eta with K = 1; eta(0) = -1; Lambda = 1 - u > 0 for 0 < u < 1
check(all(u == -1 * (-u) and -u < 0 and 1 - u > 0 for u in (F(1, 2), F(1, 3), F(7, 9), F(1, 1000))),
      "part 2: eta = -e^{-t} solves eta' = -eta, eta(t_k) = ztilde(t_k) = -1, and eta < 0 < Lambda for t > t_k (identity in u = e^{-t})")
two = Dm(2)
delta = two - two * (one - ex(-two)) + (one - ex(-Dm(4))) / two   # int_0^2 (1 - e^{-s})^2 ds
check(delta > Dm("0.76"), "part 2: excitation (14): int_0^2 N = int_0^2 (1-e^{-s})^2 ds = %s > 0, so T_min = 2 works" % format(delta, ".10f"))

# ---------- Part 3: high-precision integration of plant + observer (15) ----------
def rhs(s, rt):
    z, zh, S, L, G, th = s
    theta = one
    e = z - zh                                   # y - C zhat
    return [theta,                               # plant z' = theta
            th + (one / S + L * L / G) * e,      # zhat' = A zhat + beta + Psi thetahat + [S^{-1} C' + Lambda Gamma^{-1} Lambda' C'] Q e
            -one * S + one,                      # S' = -rho_z S - A'S - SA + C'QC
            -(one / S) * L + one,                # Lambda' = (A - S^{-1} C'QC) Lambda + Psi
            -rt * G + L * L,                     # Gamma' = -rho_theta Gamma + Lambda'C'QC Lambda
            (one / G) * L * e]                   # thetahat' = Gamma^{-1} Lambda' C' Q e

def run(AT, h, rt):
    s = [one, Dm(0), one, Dm(0), one, one]      # z = 1, zhat = 0, S = 1, Lambda = 0, Gamma = 1, thetahat = 1 = theta
    n = int((AT / h).to_integral_value())
    minpos = None
    for _ in range(n):
        k1 = rhs(s, rt)
        k2 = rhs([a + h / 2 * b for a, b in zip(s, k1)], rt)
        k3 = rhs([a + h / 2 * b for a, b in zip(s, k2)], rt)
        k4 = rhs([a + h * b for a, b in zip(s, k3)], rt)
        s = [a + h / 6 * (b1 + 2 * b2 + 2 * b3 + b4) for a, b1, b2, b3, b4 in zip(s, k1, k2, k3, k4)]
        tt = s[5] - one
        minpos = tt if minpos is None or tt < minpos else minpos
    return s, minpos

rt = Dm("0.03")
for AT in (Dm(2), Dm(5)):
    res = []
    for h in (Dm("0.01"), Dm("0.005")):
        s, mn = run(AT, h, rt)
        tt = s[5] - one
        res.append((tt, mn, s[4]))
    (t1, m1, G1), (t2, m2, G2) = res
    gn = G2.sqrt() * t2
    print("  AT = %s, rho_theta = 0.03: thetatilde(t_k+AT) = %s (h = 0.01), %s (h = 0.005); ||thetatilde||_Gamma = %s; bound of (ii) = 0"
          % (AT, format(t1, ".12f"), format(t2, ".12f"), format(gn, ".12f")))
    check(abs(t1 - t2) < Dm("1e-9") and m1 > 0 and m2 > 0 and t2 > Dm("0.01"),
          "part 3, AT = %s: step sizes agree to 1e-9, thetatilde > 0 at every step after t_k, so (ii) fails" % AT)

# ---------- Part 4: (iii) at t = t_k ----------
for AT in (Dm(2), Dm(5)):
    eps = one * ex(-AT) * one + Dm(0)            # c0 e^{-lambda AT} ||eta(t_k)|| + Lambdabar e^{...} * 0
    check(eps < one, "part 4, AT = %s: eps_z of (32) = e^{-AT} = %s < 1 = ||ztilde(t_k)||, so (iii) fails at t = t_k" % (AT, format(eps, ".6f")))

print("ALL PASS" if ok else "SOME CHECK FAILED")
