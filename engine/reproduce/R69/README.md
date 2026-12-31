# R69: exponential lower bounds for the eigenvector condition numbers of two Legendre spectral-in-time matrices

Objects:
- W_N: the N x N Legendre-Galerkin matrix of the integration operator (V f)(x) = int_{-1}^x f(t) dt, i.e. the matrix of
  u -> Pi_{N-1}(V u) on polynomials of degree <= N-1 in the orthonormal basis sqrt((2k+1)/2) P_k.
- M_N: the Legendre dual-Petrov-Galerkin mass matrix of Kong, Shen, Wang and Xiang (Adv. Comput. Math. 50 (2024) 97, eq. (3.6)).

Proved (see engine/results/R69.md): kappa_V(W_N) >= (N+1)^(N-1)/((N-1)! sqrt(2N-1)) and kappa_V(M_N) >= 2 (N+2)^(N-1)/(N+1)!
for every N >= 1, where kappa_V is the infimum of ||S|| ||S^-1|| over all eigenvector matrices S.

## What the script checks

Exact (fractions.Fraction), N = 1..12:
- X1: the entries (3.6) of M_N equal (phi_k, phi*_j) by exact integration, and (phi_k', phi*_j) = delta_jk;
- X2: det(lam I - G_N) = (-1)^N y_N(-lam)/(2N-1)!! (G_N: Legendre-coefficient matrix of W_N; y_N: Bessel polynomial);
- X3: det(lam I - M_N) is proportional to y_N(-lam; 3);
- X4: Krylov exactness, G_N^k e_0 = Legendre coefficients of (1+x)^k/k! for k <= N-1;
- X5: ||W_N^(N-1) e||^2 = 4^(N-1)/((N-1)!^2 (2N-1));
- X6: (M_N^(N-1))_00 = 2^N/(N+1)!.

Floating point (double precision; a consistency check, not part of the proof), N = 1..12:
- F1: rho(W_N) <= 2/(N+1), rho(M_N) <= 2/(N+2);
- F2: the 2-norm condition numbers of the unit-column eigenvector matrices are at least the two bounds.

## Run

```
python3 -I check_r69.py
```

Python 3 standard library only; about one second on a laptop. The last line is `PASS` (exit code 0).

## Output (2026-12-31)

See `OUTPUT.txt`.
