# LE-34 reproduce

Literature error LE-34: arXiv:2612.10735v1, Theorem 2: the proof treats per-step Lyapunov matrices as one common matrix (proof gap; conclusion not refuted)

Run: `python3 le34_check.py` (Python 3 standard library only, well under one second).

All checks use exact rational arithmetic (fractions). Example 1 checks the LMIs (7)-(9) of Problem 2 both as the full matrix (leading principal minors) and through the Schur complement; Example 2 (an estimated polytope with a non-degenerate vertex) uses the Schur complement.

What is checked:
- Example 1 (scalar, two modes, A = B = 1, Q = R = 1, alpha = 1/2, mu = 2, transition matrix [[0, 1], [1, 0]], no switch of the transition matrix): two solutions S1 = (P = (45, 5), K = (1, -1)) and S2 (modes swapped) satisfy (7)-(9) and (4) at every time; using S1 in mode 1 and S2 in mode 2 gives x_t = 2^t x_0, so the chain (15) fails for per-step feasible solutions.
- Example 1, exact optimum: every feasible solution has P1, P2 > P* = (3 + sqrt 17)/2, the infimum of gamma is P* x_t^2, and every solution within about 1.5 times the infimum gives x_{t+1}^2 < (3/4) x_t^2 in both modes; at the infimum the closed-loop factor is 1/(P* + 1) < 0.22. So the conclusion of Theorem 2 is not refuted by this example.
- Example 2 (A = 2, alpha = 1/10, polytope rows with vertices (0, 1) and (delta, 1 - delta), delta <= 1/10): the same mechanism with an estimated polytope.

Expected output:
```
PASS Ex1: S1 (used in mode 1) and S2 (used in mode 2) satisfy (7) [full 5x5 matrix and Schur form], (8), (9) for every p at every t = 0..29 along the closed loop
PASS Ex1: S1 and S2 satisfy (4) in both modes (alpha = 1/2, Q = R = 1)
PASS Ex1: alternating S1/S2 by mode applies closed-loop factor 2 in every mode: x_t = 2^t x_0 for t = 0..30
PASS Ex1: V_t(x_t) = 45 * 4^t x_0^2, so chain (15) with N_sigma = 0 (V_t <= (1/2)^t V_0) fails
PASS Ex1: sum of x_t^2 diverges (x_t is deterministic here): not stochastically stable along this sequence
PASS Ex1: with S1 (or S2) used in both modes, x_{t+2} = (a + K1)(a + K2) x_t = 0: each solution alone is stabilising
PASS Ex1: min over k of (1 + k)^2 P + 1 + k^2 = (2P + 1)/(P + 1), attained at k = -P/(P + 1)
PASS Ex1: f(f(P)) = (18P + 10)/(5P + 3); f(f(P)) > P iff P^2 - 3P - 2 < 0 iff P < P* = (3 + sqrt 17)/2
PASS Ex1: 89/25 < P* < 357/100
PASS Ex1: near-optimal point P1 = P2 = 357/100, k = -P/(P + 1) is feasible for (7)-(9) (gamma within 0.3% of the infimum)
PASS Ex1: its closed-loop factor is 1/(P + 1) = 100/457 in both modes; at the infimum it is 1/(P* + 1) < 0.22
PASS Ex1: every solution with gamma_t <= (3/2)(89/25) x_t^2 (about 1.5 times the infimum) gives x_{t+1}^2 < (3/4) x_t^2: gamma-minimising control is stable here, so the conclusion of Theorem 2 is not refuted
PASS Ex1: S1 and S2 have gamma > 45 x_t^2, more than 12 times the infimum: feasible but far from optimal
PASS Ex2: (a = 2, alpha = 1/10, estimated polytope with delta in {0, 1/100, 1/20, 1/10}) the two solutions P = (50, 6), K = (0, -2) and its mode swap satisfy (7)-(9) at every vertex row, and x_30 = 2^30 x_0
ALL PASS
```
