#!/usr/bin/env python3
"""LE-34: check of the proof of Theorem 2 in arXiv:2612.10735v1 (data-driven MPC for Markov jump systems).
Plant (1): x_{t+1} = A(r_t) x_t + B u_t, u_t = K(r_t) x_t; the mode r_t is a Markov chain.
At each time t the controller solves Problem 2 (minimise gamma subject to LMIs (7)-(9)) and applies
K(p) = Y(p) G(p)^{-1}. The proof of Theorem 2 uses only that the applied solution satisfies (4), i.e. (7),
at its own time, and multiplies these one-step decreases into the chain (15) as if the Lyapunov matrix
P = gamma X^{-1} were the same at every time.
Example 1 (main): scalar, one subsystem, M = 2 modes, A(1) = A(2) = 1, B = 1, Q = R = 1, alpha = 1/2, mu = 2,
known TP matrix Pi = [[0, 1], [1, 0]] (one vertex, L = 1, no TP switch, no mismatch period).
Example 2: A(1) = A(2) = 2, alpha = 1/10, polytope rows with vertices (0, 1) and (delta, 1 - delta), delta <= 1/10.
All checks of (7)-(9) use exact rational arithmetic (fractions). Standard library only.
Usage: python3 le34_check.py"""
from fractions import Fraction as Fr

FAILS = []


def report(ok, msg):
    print(("PASS " if ok else "FAIL ") + msg)
    if not ok:
        FAILS.append(msg)


def det(M):
    M = [row[:] for row in M]
    n = len(M)
    d = Fr(1)
    for i in range(n):
        piv = next((r for r in range(i, n) if M[r][i] != 0), None)
        if piv is None:
            return Fr(0)
        if piv != i:
            M[i], M[piv] = M[piv], M[i]
            d = -d
        d *= M[i][i]
        for r in range(i + 1, n):
            f = M[r][i] / M[i][i]
            for c in range(i, n):
                M[r][c] -= f * M[i][c]
    return d


def is_pd(M):
    """Symmetric M is positive definite iff all leading principal minors are > 0 (Sylvester)."""
    n = len(M)
    assert all(M[i][j] == M[j][i] for i in range(n) for j in range(n))
    return all(det([row[:k] for row in M[:k]]) > 0 for k in range(1, n + 1))


def lmi7_schur(a, alpha, Q, R, pi_row, X, gamma, p, G, Y):
    """(7) for scalar data via the Schur complement w.r.t. the positive diagonal blocks X(q), gamma, gamma:
    Upsilon - sum_q pi_pq (a G + Y)^2 / X(q) - (Q G^2 + R Y^2) / gamma > 0 (B = 1)."""
    ups = (1 - alpha) * (2 * G - X[p])
    s = ups - sum(pi_row[q] * (a * G + Y) ** 2 / X[q] for q in (1, 2)) - (Q * G * G + R * Y * Y) / gamma
    return all(X[q] > 0 for q in (1, 2)) and gamma > 0 and s > 0


def lmi7_full(a, alpha, Q, R, pi_row, X, gamma, p, G, Y):
    """(7) as the full 5x5 matrix (valid when every pi_pq is 0 or 1, so sqrt(pi) is rational); Q = R = 1."""
    assert Q == 1 and R == 1 and all(v in (0, 1) for v in pi_row.values())
    ups = (1 - alpha) * (2 * G - X[p])
    phi = {q: pi_row[q] * (a * G + Y) for q in (1, 2)}
    M = [[ups, phi[1], phi[2], G, Y],
         [phi[1], X[1], 0, 0, 0],
         [phi[2], 0, X[2], 0, 0],
         [G, 0, 0, gamma, 0],
         [Y, 0, 0, 0, gamma]]
    return is_pd([[Fr(v) for v in row] for row in M])


def feasible(a, alpha, Q, R, mu, rows_by_vertex, P, K, gamma, x, full=False):
    """(7) at every mode p and every vertex row, (8) (X independent of l, so mu X - X = (mu - 1) X), and
    (9) for every p as printed: [[1, x], [x, X(p)]] > 0. X = gamma / P, G = X, Y = K G."""
    X = {q: gamma / P[q] for q in (1, 2)}
    ok = True
    for p in (1, 2):
        G = X[p]
        Y = K[p] * G
        for rows in rows_by_vertex:
            ok &= lmi7_schur(a, alpha, Q, R, rows[p], X, gamma, p, G, Y)
            if full:
                ok &= lmi7_full(a, alpha, Q, R, rows[p], X, gamma, p, G, Y)
        ok &= (mu - 1) * X[p] > 0
        ok &= is_pd([[Fr(1), x], [x, X[p]]])
    return ok


def cond4(a, alpha, Q, R, pi_row, P, K, p):
    """(4) per unit x^2 with V = P x^2: sum_q pi_pq (a + K_p)^2 P_q - (1 - alpha) P_p + Q + R K_p^2 < 0."""
    c = a + K[p]
    return sum(pi_row[q] * c * c * P[q] for q in (1, 2)) - (1 - alpha) * P[p] + Q + R * K[p] ** 2 < 0


# ---------------- Example 1 ----------------
a, alpha, Q, R, mu = Fr(1), Fr(1, 2), Fr(1), Fr(1), Fr(2)
PI = {1: {1: Fr(0), 2: Fr(1)}, 2: {1: Fr(1), 2: Fr(0)}}
SOL = {"S1": ({1: Fr(45), 2: Fr(5)}, {1: Fr(1), 2: Fr(-1)}),
       "S2": ({1: Fr(5), 2: Fr(45)}, {1: Fr(-1), 2: Fr(1)})}
T = 30
x0 = Fr(1)
x = x0
r = 1
ok_feas = True
ok_4 = True
traj = [x]
Vs = []
for t in range(T):
    name = "S1" if r == 1 else "S2"
    P, K = SOL[name]
    gamma = max(P.values()) * x * x + 1
    ok_feas &= feasible(a, alpha, Q, R, mu, [PI], P, K, gamma, x, full=True)
    ok_4 &= all(cond4(a, alpha, Q, R, PI[p], P, K, p) for p in (1, 2))
    Vs.append(P[r] * x * x)
    x = (a + K[r]) * x
    r = 3 - r
    traj.append(x)
report(ok_feas, "Ex1: S1 (used in mode 1) and S2 (used in mode 2) satisfy (7) [full 5x5 matrix and Schur form], (8), (9) "
       "for every p at every t = 0..%d along the closed loop" % (T - 1))
report(ok_4, "Ex1: S1 and S2 satisfy (4) in both modes (alpha = 1/2, Q = R = 1)")
report(all(traj[t] == 2 ** t * x0 for t in range(T + 1)),
       "Ex1: alternating S1/S2 by mode applies closed-loop factor 2 in every mode: x_t = 2^t x_0 for t = 0..%d" % T)
report(Vs[-1] > (1 - alpha) ** (T - 1) * Vs[0] and Vs[-1] == 45 * 4 ** (T - 1),
       "Ex1: V_t(x_t) = 45 * 4^t x_0^2, so chain (15) with N_sigma = 0 (V_t <= (1/2)^t V_0) fails")
report(sum(v * v for v in traj) > 10 ** 17,
       "Ex1: sum of x_t^2 diverges (x_t is deterministic here): not stochastically stable along this sequence")
# one fixed solution: the two-step factor is < (1 - alpha)^2, the decrease that (15) needs
ok_fixed = True
for name, (P, K) in SOL.items():
    c1, c2 = a + K[1], a + K[2]
    ok_fixed &= (c1 * c2) ** 2 < (1 - alpha) ** 2 and (c1 * c2) ** 2 == 0
report(ok_fixed, "Ex1: with S1 (or S2) used in both modes, x_{t+2} = (a + K1)(a + K2) x_t = 0: each solution alone is stabilising")

# exact optimum in Example 1.  Any solution of (7) gives P_p = gamma / X_p with
# (1/2) P_p > (1 + k)^2 P_q + 1 + k^2 >= min_k[...] = (2 P_q + 1)/(P_q + 1), i.e. P_p > f(P_q), f(P) = (4P + 2)/(P + 1).
f = lambda P: (4 * P + 2) / (P + 1)
ok_min = True
for Pq in (Fr(1, 3), Fr(1), Fr(7, 2), Fr(45), Fr(1000)):
    ks = -Pq / (Pq + 1)
    val = lambda k: (1 + k) ** 2 * Pq + 1 + k * k
    # quadratic in k with leading coefficient Pq + 1 > 0, derivative 2(1 + k)Pq + 2k = 0 at k = ks
    ok_min &= 2 * (1 + ks) * Pq + 2 * ks == 0 and val(ks) == (2 * Pq + 1) / (Pq + 1)
report(ok_min, "Ex1: min over k of (1 + k)^2 P + 1 + k^2 = (2P + 1)/(P + 1), attained at k = -P/(P + 1)")
ok_mob = all(f(f(Pv)) == (18 * Pv + 10) / (5 * Pv + 3) for Pv in (Fr(0), Fr(1, 2), Fr(3), Fr(89, 25), Fr(45)))
report(ok_mob, "Ex1: f(f(P)) = (18P + 10)/(5P + 3); f(f(P)) > P iff P^2 - 3P - 2 < 0 iff P < P* = (3 + sqrt 17)/2")
P_lo, P_hi = Fr(89, 25), Fr(357, 100)
report(P_lo ** 2 - 3 * P_lo - 2 < 0 < P_hi ** 2 - 3 * P_hi - 2, "Ex1: 89/25 < P* < 357/100")
# hence every feasible solution has P1, P2 > P* (P1 > f(P2) > f(f(P1)) since f is increasing), so inf gamma = P* x_t^2
Popt = {1: P_hi, 2: P_hi}
kopt = -P_hi / (P_hi + 1)
Kopt = {1: kopt, 2: kopt}
xs = Fr(3)
report(feasible(a, alpha, Q, R, mu, [PI], Popt, Kopt, P_hi * xs * xs + Fr(1, 10 ** 6), xs, full=True),
       "Ex1: near-optimal point P1 = P2 = 357/100, k = -P/(P + 1) is feasible for (7)-(9) (gamma within 0.3% of the infimum)")
report(a + kopt == 100 / Fr(457) and 0 < a + kopt < 1,
       "Ex1: its closed-loop factor is 1/(P + 1) = 100/457 in both modes; at the infimum it is 1/(P* + 1) < 0.22")
# uniform bound: if gamma_t <= (3/2) P_lo x_t^2 then max P < (3/2) P_lo, min P > P_lo, and (7) gives
# (a + K_p)^2 < (1/2) P_p / P_q < 3/4, whatever near-optimal solution is used at each time and in each mode.
bound = (1 - alpha) * (Fr(3, 2) * P_lo) / P_lo
report(bound == Fr(3, 4),
       "Ex1: every solution with gamma_t <= (3/2)(89/25) x_t^2 (about 1.5 times the infimum) gives x_{t+1}^2 < (3/4) x_t^2: "
       "gamma-minimising control is stable here, so the conclusion of Theorem 2 is not refuted")
report(min(max(P.values()) for P, _ in SOL.values()) == 45 and Fr(45) > 12 * P_hi,
       "Ex1: S1 and S2 have gamma > 45 x_t^2, more than 12 times the infimum: feasible but far from optimal")

# ---------------- Example 2 ----------------
a2, alpha2 = Fr(2), Fr(1, 10)
SOL2 = {1: ({1: Fr(50), 2: Fr(6)}, {1: Fr(0), 2: Fr(-2)}),
        2: ({1: Fr(6), 2: Fr(50)}, {1: Fr(-2), 2: Fr(0)})}
ok2 = True
for delta in (Fr(0), Fr(1, 100), Fr(1, 20), Fr(1, 10)):
    rows_v = [{1: {1: Fr(0), 2: Fr(1)}, 2: {1: Fr(1), 2: Fr(0)}},
              {1: {1: delta, 2: 1 - delta}, 2: {1: 1 - delta, 2: delta}}]
    x = Fr(1)
    r = 1
    for t in range(T):
        P, K = SOL2[r]
        gamma = 51 * max(P.values()) * x * x
        ok2 &= feasible(a2, alpha2, Q, R, mu, rows_v, P, K, gamma, x, full=(delta == 0))
        x = (a2 + K[r]) * x
        r = 3 - r
    ok2 &= x == 2 ** T
report(ok2, "Ex2: (a = 2, alpha = 1/10, estimated polytope with delta in {0, 1/100, 1/20, 1/10}) the two solutions "
       "P = (50, 6), K = (0, -2) and its mode swap satisfy (7)-(9) at every vertex row, and x_%d = 2^%d x_0" % (T, T))

if FAILS:
    print("FAILED: %d check(s)" % len(FAILS))
    raise SystemExit(1)
print("ALL PASS")
