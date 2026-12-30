# LE-17 reproduce

Checks for the literature error LE-17: eq. (3) of Theorem 3 of arXiv:2610.05915v1 (Wong, Wai, Yau; FedAvg with large
stepsizes on separable multiclass logistic regression, heterogeneous devices). Eq. (3) is stated for every
eta_g, eta_l > 0 and R >= 1; it fails when (K-1) gamma^2 eta_bar R T_avg is small. Eq. (20) of the proof is also false
(constant 2 where 3 is needed). Eq. (2) of the theorem is not claimed false.

Instance: K = 2, d = 1, one device, one sample x = 1 with label 1 (first class), W* = (1/sqrt2, -1/sqrt2), gamma = 1
(Assumptions 1 and 2 hold). FedAvg (Algorithm 1) is simulated directly.

- Case A: W0 = 0, eta_g = 1e-12, eta_l = 1, T = 1, R = 1. Right-hand side of (3) = -25.2168..., left side 7.07e-13.
- Case B: W0 = (50, -50), same steps. Right-hand side 45.49 < left side 70.71.
- Case C: W0 = 0, eta_g = 200, eta_l = 1e-3 (eta_bar = 0.2). Right-hand side 0.00478 < left side 0.14142.
- Eq. (20): gamma = 1, K = 2, eta_g = eta_l = 1, T = 1, R = 3, ||W*||_F = 1: ||U||_F^2 = (log 3 + 2)^2 = 9.601 > 6.414.

Run: `python3 le17_check.py` (needs mpmath; finishes in well under a second; exit code 0 when every check is reproduced).
