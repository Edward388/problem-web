# LE-15 reproduce: Theorem 2 of arXiv:2510.02140v1 (overparameterized LQR policy optimization)

Checks the two items of Theorem 2 of Wafi, de Oliveira, Sontag, "On the (almost) Global Exponential Convergence of
the Overparameterized Policy Optimization for the LQR Problem", arXiv:2510.02140v1 (2 Oct 2025), for kappa = 1:
item 1 (solutions starting in K_gamma stay in K_gamma) and item 2 (the gradient-dominance inequality with the printed
constant mu_gamma, case a >= 0).

Data: a = 1, q = 3, r = 1, so k* = 3 and J'(k) = (k-3)(k+1)/(2(k-1)^2); gamma = 16 > max(0, 4a) = 4.

Two independent programs, plain Python 3 (fractions and math only, no packages), each well under a second:

    python3 check_a.py
    python3 check_b.py

Expected output.
- Item 1: start k1 = k2 = sqrt(5) (k = 5, d = 20 >= 16). On the invariant line k1 = k2 one has d = 4k and
  k' = -2 k J'(k) < 0 for k > 3, so k decreases to 3 and d -> 12 < 16. The RK4 run (illustration only; the
  argument is exact) shows d < 16 from t ~ 0.339. check_b.py also runs a start with c = 1 (limit d = 6 + sqrt(37)).
- Item 2, gamma = 16, (k1, k2) = (100, 1/2): ||grad L||^2 / (L - L*) = 110.543..., printed mu_gamma = 416.656...;
  the comparison is done exactly in rationals (squares), and the inequality fails.
- Item 2, gamma = 41/10, k1 = k2 = 10 (c = 0): ratio 1.0513..., printed mu_gamma = 10.25; fails.
- check_b.py also reports that the constant r/4 of Corollary 1 holds at both points (cor1_holds: True).
