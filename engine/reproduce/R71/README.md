# R71: GES of the augmented primal-dual gradient flow <=> quadratic growth of the augmented Lagrangian at lambda*

Proof: engine/results/R71.md. Floating-point illustration of the explicit constants; not a proof.

## What the script checks
- E1: n = 2, m = 1, T = e1, b = 1, rho = 1, f = (x1 - 2)^2/2 + x2^2/2 (strongly convex), x* = (1, 0), lambda* = 1, c = 1.
- E2: n = 2, m = 2, T = I, b = 0, rho = 1, f = (x1 + x2 - 2)^2/2 (not strongly convex), x* = 0, lambda* = (2, 2);
  (G) holds with c = (3 - sqrt 5)/2 (two-line argument in the script header).
- For E1 and E2: the flow vanishes at z*; (G) with the stated c at 21000 random points of radii 10^-3 .. 10^4; the slice
  inequalities P >= |F(x, lambda*)|^2/(L_g + 1/rho) and |F(x, lambda*)| >= c|x - x*|; the second proof's Lyapunov function
  W = |z - z*|^2/2 + eps <x - x*, T(lambda - lambda*)> satisfies W' <= -beta|z - z*|^2 and |z - z*|^2/4 <= W <= 3|z - z*|^2/4
  at random points (any sign of lambda); along trajectories from admissible and non-admissible starts of radius 0.5 .. 500
  (explicit Euler with step-doubling error control, t <= 40), both the maker's constants (M = q^{-1/2}, alpha = ln(1/q)/(2 rho ln 4))
  and the second proof's constants (M = sqrt 3, alpha = 2 beta/3) bound |z(t) - z*|, the distance is nonincreasing, and the
  halving time stays bounded as the start distance grows.
- LP: min x1 + x2 s.t. x >= 0 (T = -I, b = 0), x* = 0, lambda* = (1, 1): the secant ratio of (G) along d = (1, 1) tends
  to 0, and the halving time from (R, R, 1, 1) grows like R/2 (R = 4, 16, 64, 256): not GES (Corollary 2).

The maker's constants are tiny (alpha about 10^-7 here): they are explicit, not optimised.

## Run

    python3 -I check_r71.py

Python 3 standard library only; about two seconds. The last line is PASS (exit code 0). Output (2026-12-31): OUTPUT.txt.
