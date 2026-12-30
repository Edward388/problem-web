#!/usr/bin/env python3
"""LE-17: check of eq. (3) and eq. (20) of Theorem 3 in
H. F. Wong, H.-T. Wai, C.-Y. Yau, arXiv:2610.05915v1 (FedAvg with large stepsizes, heterogeneous devices).

Eq. (3), stated for every eta_g, eta_l > 0 and R >= 1 under Assumptions 1-2:
  ||W^(R)||_F <= ||W^(0)||_F + (sqrt2 + log(gamma^2 eta_bar R (K-1) T_avg))/gamma + (eta_bar T_avg + eta_l^2 T_max^2)/gamma,
  eta_bar = eta_g eta_l.
Instance: K = 2, d = 1, one device, one sample x = 1 with label 0 (first class); W* = (1/sqrt2, -1/sqrt2),
||W*||_F = 1, margin sqrt2 >= gamma = 1, so Assumptions 1 and 2 hold. FedAvg (Algorithm 1) is simulated directly.
Uses mpmath only (50 digits). Run: python3 le17_check.py
"""
import sys
from mpmath import mp, mpf, exp, log, sqrt
mp.dps = 50

def grad(W, x, y):
    # gradient of the cross-entropy loss -log softmax(W x)_y for K = 2, d = 1
    z = [W[0] * x, W[1] * x]; m = max(z)
    e = [exp(v - m) for v in z]; s = e[0] + e[1]
    return [(e[k] / s - (1 if k == y else 0)) * x for k in range(2)]

def fedavg(W0, eta_g, eta_l, T, R, x=mpf(1), y=0):
    W = list(W0)
    for _ in range(R):
        D = list(W)
        for _ in range(T):
            g = grad(D, x, y); D = [D[k] - eta_l * g[k] for k in range(2)]
        W = [W[k] + eta_g * (D[k] - W[k]) for k in range(2)]
    return W

def norm(W): return sqrt(W[0] ** 2 + W[1] ** 2)

def rhs3(W0, gamma, eta_g, eta_l, T, R, K=2):
    eb = eta_g * eta_l
    return norm(W0) + (sqrt(2) + log(gamma ** 2 * eb * R * (K - 1) * T)) / gamma + (eb * T + eta_l ** 2 * T ** 2) / gamma

gamma = mpf(1)
Ws = [1 / sqrt(2), -1 / sqrt(2)]
assert norm(Ws) <= 1 and (Ws[0] - Ws[1]) * 1 >= gamma          # Assumption 2 (Assumption 1: |x| = 1)
ok = True
cases = [("A: W0 = 0, eta_g = 1e-12, eta_l = 1, T = 1, R = 1", [mpf(0), mpf(0)], mpf('1e-12'), mpf(1), 1, 1),
         ("B: W0 = (50, -50), eta_g = 1e-12, eta_l = 1, T = 1, R = 1", [mpf(50), mpf(-50)], mpf('1e-12'), mpf(1), 1, 1),
         ("C: W0 = 0, eta_g = 200, eta_l = 1e-3, T = 1, R = 1", [mpf(0), mpf(0)], mpf(200), mpf('1e-3'), 1, 1)]
for name, W0, eg, el, T, R in cases:
    lhs = norm(fedavg(W0, eg, el, T, R)); rhs = rhs3(W0, gamma, eg, el, T, R)
    print(name); print("   LHS ||W^(R)||_F =", mp.nstr(lhs, 20)); print("   RHS of (3)      =", mp.nstr(rhs, 20), "  (3) holds:", lhs <= rhs)
    ok = ok and lhs > rhs
# case A for every admissible gamma in (0, sqrt2]: RHS stays negative (sampled)
neg = all(rhs3([0, 0], mpf(j) / 1000 * sqrt(2), mpf('1e-12'), mpf(1), 1, 1) < 0 for j in range(1, 1001))
print("case A, RHS < 0 for gamma = j sqrt2/1000, j = 1..1000:", neg); ok = ok and neg

# eq. (20): ||U||_F^2 <= (log^2 + eta_bar^2 T_avg^2 + eta_l^4 T_max^4)/(gamma^2/2), U = c W*,
# c = (log((K-1) gamma^2 eta_bar R T_avg) + eta_bar T_avg + eta_l^2 T_max^2)/gamma.  Instance: gamma = 1, K = 2,
# eta_g = eta_l = 1, T = 1, R = 3, ||W*||_F = 1: ||U||^2 = (log 3 + 2)^2, bound 2(log^2 3 + 2).
L = log(3); lhs20 = (L + 2) ** 2; rhs20 = 2 * (L ** 2 + 2)
print("eq. (20): ||U||_F^2 =", mp.nstr(lhs20, 15), " bound =", mp.nstr(rhs20, 15), " (20) holds:", lhs20 <= rhs20)
print("          with constant 3 instead of 2: bound =", mp.nstr(3 * (L ** 2 + 2), 15))
ok = ok and lhs20 > rhs20
print("ALL CHECKS REPRODUCED" if ok else "MISMATCH"); sys.exit(0 if ok else 1)
