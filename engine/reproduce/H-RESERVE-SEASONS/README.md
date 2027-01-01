# H-RESERVE-SEASONS: reproduce

Question: for a family of everywhere-positive log-concave dispersal densities on the line, is one interval always at least as
good (per-period growth factor = spectral radius of the one-period operator restricted to the protected set) as every set of
the same total length, for every finite sequence of yearly kernels, all survival and production coefficients and every length,
exactly when every round-trip law r(u) = k(u) l(-u) is concave at u = 0 (condition (C0))?

## Standalone check (this folder)
    python3 -I check_reserve_seasons.py
Python 3 with numpy; a few seconds. Output of one run: OUTPUT.txt. It re-checks
1. the (C0) thresholds of the named families: Gaussian reversal sigma/sqrt 2 = 0.70711, Gaussian same-direction pair
   sqrt 2 sigma = 1.41421, sech^2 reversal asinh(1/2) = 0.48121, Cauchy reversal (outside the class) 1/sqrt 5 = 0.44721,
   Laplace reversal fails for every c > 0; from the closed forms and from the sign of (r(m) + r(-m) - 2 r(0))/m^2;
2. the two-point (small-reserve) test lambda(M_l M_k) versus 4 k(0) l(0) on both sides of each threshold;
3. five judged "no" cells of the first case (word (k, l), s = 0): the ratio Lambda(best network reported) / Lambda(interval)
   recomputed from the reported configuration by a Nystrom discretisation (Gauss-Legendre panels, two resolutions);
4. the interval value for the Gaussian reversal c = 0.5, a = 1 (reported 0.11346131038);
5. a symmetric control (k = l = standard Gaussian): random networks never beat the interval.

## Full first case (summary)
Judging rule and six predictions committed before computing. Two separately written codes (piecewise-constant Galerkin with
Richardson extrapolation and Nelder-Mead; Nystrom with Gauss-Legendre panels and L-BFGS-B), each searching unions of 2, 3, 4
intervals (48 starts per code per cell); each code's best configuration evaluated by both codes at two resolutions. Verdicts:
"no" = the same configuration beats the interval in both codes by more than the tolerance; "yes" = no network found; otherwise
undecided.
357 cells: 309 yes, 48 no, 0 undecided. Families: Gaussian reversal c in {0.5, 0.6, 0.65, 0.69, 0.70, 0.72, 0.75, 0.8, 1.0};
Gaussian same-direction c in {1.2, 1.40, 1.43, 1.6}; sech^2 reversal c in {0.3, 0.4, 0.45, 0.5, 0.55, 0.7}; Laplace reversal
c in {0.05, 0.1, 0.25, 0.5, 1.0}; Laplace same-direction pair (drifts c, 2c) c in {0.25, 0.5, 1.0}; Cauchy reversal
c in {0.3, 0.4, 0.44, 0.46, 0.5, 0.6}. Total lengths a in {0.05, 0.2, 0.5, 1, 2, 4, 6}. Words: (k, l) with s = 0 for every
family; (k, k, l, l) with s = 0 and (k, l) with s = 0.5 for the Gaussian reversal.
Outcome: in every family a network wins at a = 0.05 exactly where (C0) fails; no network was found in any cell where (C0)
holds. Wins end below a total length that grows with c (Gaussian reversal c = 0.72: a <= 0.2; c = 1.0: a <= 1).
Checked range: at most 4 pieces, gaps <= 12 sigma, the lengths and words above, local optimisation only. A "yes" cell means
"no network found", not a proof.
