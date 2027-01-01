# R73: log-concave dispersal on a line, interval optimal (with drift), and the converse

Proof: engine/results/R73.md. This script is a numerical sanity check, not part of the proof.

## What the script checks (Python 3 standard library only)
- Lattice (Nystrom) analogue of Theorem 1, which the same proof covers exactly: cells of width h = 0.25, matrix
  M_A[i][j] = h k((i - j) h) on a set A of m = 10 cells inside a window of 24 cells; for five non-even log-concave kernels
  (asymmetric Laplace with drift, Gaussian with drift, one-sided Gamma(2), Gumbel, logistic with drift), 30 random sets and
  the 9 sets "interval with one one-cell gap": tr(M_A^n) <= tr(M_I^n) for n = 2..6 and rho(M_A) <= rho(M_I), where I is
  10 consecutive cells (power iteration for rho).
- Converse (Theorem 2): for g = (N(-1.5, 0.3^2) + N(1.5, 0.3^2))/2 (continuous, not log-concave, midpoint failure at v = 0,
  d = 1.5), drift c = 0, length a = 0.2: the two pieces [0, 0.1] U [1.5, 1.6] have a much larger spectral radius than
  [0, 0.2] (Nystrom step 0.01).

## Run

    python3 -I r73_check.py

About 8 s. Expected output: OUTPUT.txt (last line ALL PASS).
