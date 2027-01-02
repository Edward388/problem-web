#!/usr/bin/env python3
"""R79: evaluate the multiplier mu_2(t, d) of the renormalised superlevel-set map at the ball.

mu_l(t, d) = g_1(j) g_l(j rho) / (rho g_l(j) g_1(j rho)),  g_l(x) = x^(-nu) J_(nu+l)(x),  nu = d/2 - 1,
j = first positive zero of J_nu, rho in (0, 1) defined by g_0(j rho) = t g_0(0).
Bessel functions from their power series, in double precision; standard library only.
Usage: python3 -I r79_mu2.py [t] [d ...]   (default t = 0.5, d = 2 3)
"""
import math
import sys


def besselj(order, x):
    """J_order(x) for order >= 0 and 0 <= x <= 8 from the power series."""
    half = x / 2.0
    term = half ** order / math.gamma(order + 1.0)
    total = term
    k = 0
    while True:
        k += 1
        term *= -(half * half) / (k * (k + order))
        total += term
        if abs(term) < 1e-18 * max(1.0, abs(total)) and k > 5:
            return total


def g(l, nu, x):
    """g_l(x) = x^(-nu) J_(nu+l)(x); the value at x = 0 is the series limit."""
    if x == 0.0:
        return 1.0 / (2.0 ** nu * math.gamma(nu + 1.0)) if l == 0 else 0.0
    return x ** (-nu) * besselj(nu + l, x)


def bisect(f, a, b, n=200):
    fa = f(a)
    for _ in range(n):
        m = 0.5 * (a + b)
        fm = f(m)
        if (fm > 0) == (fa > 0):
            a, fa = m, fm
        else:
            b = m
    return 0.5 * (a + b)


def first_zero(nu):
    """First positive zero of J_nu: bracket by a coarse scan, then bisection."""
    x = 0.5
    while besselj(nu, x + 0.01) > 0:
        x += 0.01
    return bisect(lambda y: besselj(nu, y), x, x + 0.01)


def mu(l, t, d):
    nu = d / 2.0 - 1.0
    j = first_zero(nu)
    target = t * g(0, nu, 0.0)
    x0 = bisect(lambda y: g(0, nu, y) - target, 1e-12, j)   # g_0 decreases on (0, j)
    rho = x0 / j
    value = g(1, nu, j) * g(l, nu, x0) / (rho * g(l, nu, j) * g(1, nu, x0))
    return j, rho, value


def main():
    args = sys.argv[1:]
    t = float(args[0]) if args else 0.5
    dims = [int(a) for a in args[1:]] or [2, 3]
    for d in dims:
        j, rho, m2 = mu(2, t, d)
        m3 = mu(3, t, d)[2]
        print(f"d = {d}: j = {j:.12f}, rho = {rho:.12f}, mu_2(t={t}) = {m2:.10f}, mu_3 = {m3:.10f}")
        assert 0.0 < m3 < m2 < 1.0
    print("check: 0 < mu_3 < mu_2 < 1 for every d above: True")


if __name__ == "__main__":
    main()
