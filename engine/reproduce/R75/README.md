# R75: injectivity of generalized divisive normalization (cycle-gain criterion)

Proof: engine/results/R75.md. This script is a check of the two examples, not part of the proof.

## What the script checks (Python 3 standard library only)
- Example C7 (n = 2, 2-cycle with alpha_12 = alpha_21 = 3, eps = 1/2): it lies in the constraint set of Balle, Laparra and
  Simoncelli (2016), its 2-cycle gain is 9/4, and N((2+sqrt2)(1,1)) = N((2-sqrt2)(1,1)) in exact arithmetic in Q(sqrt 2);
  the log-coordinate Jacobian determinant is 7/16 at (1,1) and -7/9 at (2,2) (exact).
- Variant C8 (alpha_ii = 1, gamma_ii = 1/100): inside the constraint set; exact determinant of I - K positive at (1,1) and
  negative at (2,2).
- The edge weight eps_i alpha_ij = 1 of standard compression GDN (alpha = 2, eps = 1/2).
- Illustration in floating point (not a proof): the fixed-point inversion of Balle et al. on C8, from their starting point,
  for y = N(0.5, 0.5) and y = N(3, 3); for the second it converges to another preimage near (0.637, 0.637).

## Run

    python3 -I gdn_check.py

Under a second. Expected output: OUTPUT.txt (last line ALL CHECKS PASS).
