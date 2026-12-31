#!/usr/bin/env python3
"""LE-21: exact check of a proof step of Lemma 3.7 (Choco-Gossip rate) in Zhou, Wang, Yao, Song, Wan, arXiv:2607.01665v1.
Appendix D bounds eta(gamma) = (1 - gamma rho/2)^2 + (1 + 2/omega) gamma^2 beta^2 by the chord inequality (22), valid for
lambda in [0,1], at lambda' (which can exceed 1), and concludes eta(gamma*) <= 1 - gamma* rho/2.
Admissible instance (Assumptions 3.1-3.2: A symmetric, doubly stochastic, positive semidefinite): lazy 4-node ring
A = I/2 + adj/4, omega = 1 (Q = identity). The step fails; the CONCLUSION of the lemma is not refuted (it holds here).
Standard library only (fractions). Run: python3 le21_check.py   (exit code 0 when every check reproduces)
"""
import sys, random
from fractions import Fraction as Fr

n = 4
adj = [[int((j - i) % n in (1, n - 1)) for j in range(n)] for i in range(n)]
A = [[Fr(int(i == j), 2) + Fr(adj[i][j], 4) for j in range(n)] for i in range(n)]
ok = True
def check(name, cond):
    global ok
    print(("OK   " if cond else "FAIL ") + name); ok &= bool(cond)
def mv(M, x): return [sum(M[i][j] * x[j] for j in range(len(x))) for i in range(len(M))]

check("A symmetric and doubly stochastic", all(A[i][j] == A[j][i] for i in range(n) for j in range(n)) and all(sum(r) == 1 for r in A))
eig = {(1, 1, 1, 1): 1, (1, 0, -1, 0): Fr(1, 2), (0, 1, 0, -1): Fr(1, 2), (1, -1, 1, -1): 0}
check("spectrum {1, 1/2, 1/2, 0} (orthogonal eigenbasis), hence PSD", all(mv(A, list(v)) == [lam * t for t in v] for v, lam in eig.items()))
rho = 1 - Fr(1, 2)            # 1 - lambda_2(A)
beta = Fr(1)                  # ||I - A||_2 = 1 - lambda_min(A)
om = Fr(1)
g = rho * om / (2 * (1 - om) * (rho + 2) * beta**2 + 16 * rho - 8 * rho * om + rho**2)
lam1 = (4 * (om + 2) * beta**2 + rho**2 * om) / (4 * (1 - om) * (rho + 2) * beta**2 + 32 * rho - 16 * rho * om + 2 * rho**2)
eta = lambda t: (1 - t * rho / 2)**2 + (1 + 2 / om) * t**2 * beta**2
theta = 1 - g * rho / 2
print(f"rho = {rho}, beta = {beta}, omega = {om}, gamma* = {g}, lambda' = {lam1}, eta(gamma*) = {eta(g)}, theta = {theta}")
check("gamma* = 2/17", g == Fr(2, 17))
check("lambda' = 49/34 > 1 (outside [0,1], where the chord inequality (22) is valid)", lam1 == Fr(49, 34) and lam1 > 1)
check("eta(gamma*) = 1137/1156 > theta = 33/34: the displayed inequality of Appendix D is false", eta(g) == Fr(1137, 1156) and eta(g) > theta)
# conclusion of Lemma 3.7 on this instance (omega = 1, Q exact): e^k = ||(I - J/n) z^k||^2 + ||z^k - zhat^k||^2 <= theta^k e^0
def e(z, zh):
    m = sum(z) / n
    return sum((t - m)**2 for t in z) + sum((a - b)**2 for a, b in zip(z, zh))
random.seed(1); worst = Fr(0)
for trial in range(20):
    z = [Fr(random.randint(-9, 9)) for _ in range(n)]; zh = [Fr(random.randint(-9, 9)) for _ in range(n)]
    e0 = e(z, zh)
    if e0 == 0: continue
    for k in range(1, 31):
        zh = z[:]                                  # zhat <- zhat + Q(z - zhat), Q = identity
        Az = mv(A, zh); z = [a + g * (b - a) for a, b in zip(z, Az)]   # z <- z + gamma (A - I) zhat
        worst = max(worst, e(z, zh) / (theta**k * e0))
print("largest e^k / (theta^k e^0) over 20 exact random starts, k <= 30:", float(worst))
check("conclusion holds on these runs (illustration, not a proof)", worst <= 1)
print("ALL CHECKS REPRODUCED" if ok else "SOME CHECK FAILED")
sys.exit(0 if ok else 1)
