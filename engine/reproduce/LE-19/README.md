# LE-19 reproduce

Check for the literature error LE-19: Theorem 3 (eq. (17)) of arXiv:2605.26180v1 (Zhang, Peng, Li; sampling theory for the
graph fractional Fourier transform). The theorem claims exact recovery x = T_{VS} (T_S)^+ x_S for every bandlimited x with a
perfect-recovery sampling set, requiring only that T be Hermitian. It fails for a non-ideal low-pass filter.

Instance: alpha = 1 (ordinary graph Fourier transform), path on 3 vertices, h(lambda) = 1 - lambda/4 (T = I - L/4),
F = eigenvalues {0, 1}, S = {1, 2}. The bandlimited signal (1, 0, -1) is returned as (1, 0, -1/5). Control: with the
ideal filter (h = 1 on F, 0 off F) the formula is exact.

Run: `python3 le19_check.py` (standard library only; exact rational arithmetic; exit code 0 when every check is reproduced).
