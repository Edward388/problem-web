# LE-26 reproduce

A. Hazra, A. Banerjee, D. Jana, "Effect of wind on prey-predator dynamics with group defense and additional food strategy", arXiv:2607.24285v1, Section 3.3.1.

Run: `python3 le26_check.py` (Python 3 standard library only, under a second).

On the interior-equilibrium curve of model (3) the prey equation gives phi y = r Q(x), Q = (1 - x/k) D(x), so every interior equilibrium has 0 < x < k and the Jacobian trace equals r N(x)/D(x) with N(x) = x Q'(x) - c xi Q(x) D(x), independent of phi. The script builds N exactly at the paper's parameter values, counts its real roots in (0, k] with a Sturm sequence (exact rational arithmetic), and checks the trace in floating point from finite differences of the original vector field on 1999 equilibria. It does this for r = 0.4985 (Section 3.3.1) and r = 0.5.

Expected output:
```
r = 997/2000 (b, c, d, k, alpha, beta, xi) = (0.5, 0.1, 0.1, 2.5, 0.5, 0.285, 1.5)
N(x) coefficients (degree 0 up): ['-147/320', '-223/800', '457/400', '-9/8', '-9/100', '3/50']
distinct real roots of N in (0, k]: 0
N(0) = -147/320   N(k/2) = -12867/10240   N(k) = -37/4
float check: largest Jacobian trace over 1999 interior equilibria (finite differences): -0.0947
r = 1/2 (b, c, d, k, alpha, beta, xi) = (0.5, 0.1, 0.1, 2.5, 0.5, 0.285, 1.5)
N(x) coefficients (degree 0 up): ['-147/320', '-223/800', '457/400', '-9/8', '-9/100', '3/50']
distinct real roots of N in (0, k]: 0
N(0) = -147/320   N(k/2) = -12867/10240   N(k) = -37/4
float check: largest Jacobian trace over 1999 interior equilibria (finite differences): -0.0950
conclusion: trace < 0 at every interior equilibrium for every phi > 0; no Hopf point at E*
```
