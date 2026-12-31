#!/usr/bin/env python3
"""LE-32: check of Lemma 5 of arXiv:2610.21935v2 (defense filters, partially observed systems) at K = 0.

Lemma 5 (as read): for fixed K, if T = Omega(X) with X the bracket of the sample-size condition (11), then with
probability at least 1 - delta,  Psi_T(K) := inf_{Qs} f_T(K, Qs) >= c_* ||K||_F T - rho^s h T,  where
  f_T(K, Qs) = sum_{t in T-set} a_t - 2 min{a_t, b_t},  a_t = ||K U_t + Qs W_t||,  b_t = ||w_{t-1}||,
  W_t = (w_{t-2}, ..., w_{t-s}).
Here s = 2, k = 3, K = 0, so a_t = ||Qs w_{t-2}|| and t - 2 runs over 0..T-1.

Part 1 (exact, rational arithmetic): e = 4^m, Sylvester Hadamard rows h_0..h_{e-1}, attack w_t = xi_t c h_{t mod e},
T = e.  Qs = sum over attacked j in 0..T-1 of w_{j+1} w_j^T / (c^2 e) maps w_j to w_{j+1}.  Then every term of
f_T(0, Qs) is 0 or -c sqrt(e), and f_T(0, Qs) = -c sqrt(e) N with N = #{j : xi_j = xi_{j+1} = 1}.
Checked exactly for e = 16 and e = 64.

Part 2 (probability): p = 2/5, delta = 1/10, eta = c / sqrt(ln 2) (bounded coordinates), rho = 1/2,
lam := rho^s h = eta e^(1/4), T = e.  (11) bracket: X = k L/(1-p)^(s-1) + (eta^2 e L/lam^2) log(eta^2 e L/(delta lam^2)),
L = log(1/delta).  For each C0 in {1, 10, 100, 1000, 10^4} we find e = 4^m with C0 X <= T and show
P(Psi_T(0) >= -lam T) <= exp(-2 M (q - thr/M)^2) < delta  (M = T/2 disjoint pairs, q = p^2, Hoeffding),
where thr = lam T/(c sqrt e) is the number of attacked consecutive pairs needed for a violation.
So Lemma 5 fails with probability > 1 - delta although (11) holds with the constant C0.
This needs the constant C0 to be independent of e (and of h, which grows like e^(1/4) in this family).

Standard library only.  Usage: python3 le32_check.py
"""
from fractions import Fraction as F
import math
import random

ok = True


def check(name, cond):
    global ok
    print(("PASS " if cond else "FAIL ") + name)
    ok = ok and bool(cond)


def hadamard(n):
    H = [[1]]
    while len(H) < n:
        H = [r + r for r in H] + [r + [-x for x in r] for r in H]
    return H


def exact_sqrt(q):
    """Exact square root of a nonnegative Fraction that is a perfect square, else None."""
    a, b = math.isqrt(q.numerator), math.isqrt(q.denominator)
    return F(a, b) if a * a == q.numerator and b * b == q.denominator else None


def part1(e, xi, c=F(1)):
    T = e
    H = hadamard(e)
    orth = all(sum(H[i][l] * H[j][l] for l in range(e)) == (e if i == j else 0)
               for i in range(e) for j in range(e))
    w = [[xi[t] * c * x for x in H[t % e]] for t in range(T + 1)]          # w_0..w_T
    bounded = all(abs(x) <= c for v in w for x in v)
    Q = [[F(0)] * e for _ in range(e)]
    for j in range(T):
        if xi[j] == 1:
            for i in range(e):
                if w[j + 1][i]:
                    for l in range(e):
                        Q[i][l] += F(w[j + 1][i] * w[j][l]) / (c * c * e)
    f = F(0)
    N = 0
    maps = True
    for t in range(2, T + 2):
        v = [sum(Q[i][l] * w[t - 2][l] for l in range(e)) for i in range(e)]
        if xi[t - 2] == 1 and v != [F(x) for x in w[t - 1]]:
            maps = False
        a = exact_sqrt(sum(x * x for x in v))
        b = exact_sqrt(sum(F(x) * x for x in w[t - 1]))
        if a is None or b is None:
            return None
        f += a - 2 * min(a, b)
        if xi[t - 1] == 1 and xi[t - 2] == 1:
            N += 1
    return orth, bounded, maps, f, N


rnd = random.Random(20261231)
for e in (16, 64):
    xi = [1 if rnd.random() < 0.4 else 0 for _ in range(e + 1)]
    res = part1(e, xi)
    check(f"part 1, e = {e}: all norms exact rationals", res is not None)
    if res is None:
        continue
    orth, bounded, maps, f, N = res
    print(f"  e = {e}, T = {e}, xi = {''.join(map(str, xi))}")
    check(f"part 1, e = {e}: Hadamard rows orthogonal; |w_t,i| <= c (so psi_2 norm <= c/sqrt(ln 2))", orth and bounded)
    check(f"part 1, e = {e}: Qs w_(t-2) = w_(t-1) at every attacked t-2", maps)
    check(f"part 1, e = {e}: f_T(0, Qs) = {f} = -c sqrt(e) N with N = {N}", f == -math.isqrt(e) * N)

p, s, k, delta = 0.4, 2, 3, 0.1
L = math.log(1 / delta)
q = p * p
for C0 in (1, 10, 100, 1000, 10 ** 4):
    m = 2
    while True:
        e = 4 ** m
        T = e
        r = math.sqrt(e)                                  # eta^2 e / lam^2 with lam = eta e^(1/4)
        X = k * L / (1 - p) ** (s - 1) + r * L * math.log(r * L / delta)
        thr = T * e ** -0.25 / math.sqrt(math.log(2))      # violation iff N > thr
        M = T // 2
        if C0 * X <= T and thr / M < q:
            logfail = -2 * M * (q - thr / M) ** 2
            break
        m += 1
    print(f"  C0 = {C0}: e = 4^{m} = {e}, T = e, C0 X = {C0 * X:.4g}, need N > {thr:.4g}, "
          f"P(no violation) <= exp({logfail:.4g})")
    check(f"part 2, C0 = {C0}: (11) holds (T >= C0 X) and P(conclusion of Lemma 5 holds) < delta = 1/10",
          C0 * X <= T and logfail < math.log(delta))

print("ALL PASS" if ok else "SOME CHECK FAILED")
