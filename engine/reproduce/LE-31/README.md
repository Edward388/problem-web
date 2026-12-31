# LE-31 reproduce

Literature error LE-31: arXiv:2604.15624v1, Theorem 10: a step of the proof does not follow from Assumptions 5-7 (conclusion not refuted)

Run: `python3 le31_check.py` (Python 3 standard library only, about one second).

The exact part uses rational arithmetic in Q(sqrt 2). The two simulations at the end are illustration only: they show the conclusion of Theorem 10 holding in our examples.

Expected output:
```
PASS A/B: grad dist^2/2 continuous across the ray (1, 1) (C|side+)
PASS A/B: grad dist^2/2 continuous across the ray (-1, 1) (C|side-)
PASS A/B: grad dist^2/2 continuous across the ray (1, -1) (polar|side+)
PASS A/B: grad dist^2/2 continuous across the ray (-1, -1) (polar|side-)
PASS A: Assumption 5 (0 <= Hess f <= 2 I on every piece)
PASS A: Assumption 7 on the open half-plane x2 < 0 (Hess f >= (1 - 1/sqrt2) I on every piece meeting it)
PASS A: Assumption 7 on ker T^T = {x2 = 0} (e1^T Hess f e1 >= 1/2)
PASS B: Assumption 5 (0 <= Hess f <= 2 I on every piece)
PASS B: Assumption 7 on the open half-plane x2 < 0 (Hess f >= (1 - 1/sqrt2) I on every piece meeting it)
PASS B: Assumption 7 on ker T^T = {x2 = 0} (e1^T Hess f e1 >= 1/2)
PASS A/B: Assumption 6 (T^T T = 1); x* = 0, lambda* = 0, grad f(x*) = 0
PASS A: grad f(x) - grad f(x*) = F(x)(x - x*) at x = (1/2, 1) with F(x) = e2 e2^T (= (0, 1))
PASS A (rho = 1/10): T^T x = 1 >= b, det(F(x) + rho T T^T) = 0, so no gamma > 0; H(F(x), 1) has the zero row e1
PASS A (rho = 1): T^T x = 1 >= b, det(F(x) + rho T T^T) = 0, so no gamma > 0; H(F(x), 1) has the zero row e1
PASS A (rho = 10): T^T x = 1 >= b, det(F(x) + rho T T^T) = 0, so no gamma > 0; H(F(x), 1) has the zero row e1
PASS B: grad f(0, 1) = 0 = grad f(x*)
PASS B: H(diag(p, 0), 0) (0, 1, 0)^T = 0 for p in {0, 1/3, 1, 2}, rho in {1/10, 1, 10} (eigenvalue 0; no CLM for all x, theta)
PASS C': KKT at x* = (1, 0): grad f(x*) = (-1, 0) = -lambda* T with lambda* = 1 >= 0
PASS C': edge-region Hessian e1 e1^T + n n^T (n = (1, -1)/sqrt2) >= (1 - 1/sqrt2) I on x1 < 1
PASS C': edge-region Hessian e1 e1^T + n n^T (n = (1, 1)/sqrt2) >= (1 - 1/sqrt2) I on x1 < 1
PASS C': normal-cone region Hessian e1 e1^T + I >= I on x1 < 1
PASS C': x = (3, 1/2) lies in C'; grad f(x) - grad f(x*) = (2, 0) = diag(1, 0)(x - x*)
PASS C': F(x) + rho T T^T = diag(2, 0) is singular; H(F(x), 1) has the zero row e2
ALL EXACT CHECKS PASS
B RK4 from [0.0, 1.0, -20.0]: error at t = 40 is 1.4e-14
PASS B (illustration): error at t = 40 below 1e-6 from [0.0, 1.0, -20.0]
B RK4 from [-2.0, 0.5, 0.0]: error at t = 40 is 5.3e-16
PASS B (illustration): error at t = 40 below 1e-6 from [-2.0, 0.5, 0.0]
C' RK4 from [10.0, 10.0, 0.5]: error at t = 40 is 3.0e-06
PASS C' (illustration): error at t = 40 below 1e-5 from [10.0, 10.0, 0.5]
C' RK4 from [5.0, 0.5, 0.5]: error at t = 40 is 5.2e-07
PASS C' (illustration): error at t = 40 below 1e-5 from [5.0, 0.5, 0.5]
ALL PASS
```
