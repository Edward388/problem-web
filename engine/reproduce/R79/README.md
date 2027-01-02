# R79: the renormalised superlevel-set map of the first Dirichlet eigenfunction contracts near the ball

Proof: engine/results/R79.md. The theorem is proved by hand; this folder only evaluates the sharp rate mu_2(t,d) of part (b)
from its Bessel formula, to check the values stated in part (d).

## r79_mu2.py (Python 3 standard library only)

mu_2(t,d) = g_1(j) g_2(j rho) / (rho g_2(j) g_1(j rho)), with g_l(x) = x^(-nu) J_(nu+l)(x), nu = d/2 - 1, j the first positive
zero of J_nu and rho in (0,1) defined by g_0(j rho) = t g_0(0). Bessel functions come from their power series; j and rho by
bisection. The script also prints mu_3 and checks 0 < mu_3 < mu_2 < 1.

Run:

    python3 -I r79_mu2.py 0.5 2 3

Well under a second. Expected output: OUTPUT.txt (mu_2(1/2,2) = 0.8045171650, mu_2(1/2,3) = 0.7385642877). Other t and d
can be given on the command line (for example `python3 -I r79_mu2.py 0.3 2 3 4 5 6`); those values are not part of R79.
