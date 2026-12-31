# H-CONN-COVER: reproduce

Head: for 0 < rho < sqrt 3, theta_conn(rho) = inf { density of a unit-disc covering of the plane whose centre graph
G_rho (edges between centres at distance <= rho) is connected } and theta_deg2(rho) = the same infimum when every centre
only needs two others within rho. Strip value s(rho) = 2 pi / (rho (2 + sqrt(4 - rho^2))).
(A) theta_conn(rho) = s(rho) for every rho in (0, sqrt 3). (B) theta_deg2(rho) = s(rho) exactly for rho in [rho*, sqrt 3),
for some threshold rho*, and theta_deg2(rho) < s(rho) below it.

## Quick check (standard library only, under a second)

    python3 -I check_conn_cover.py

It checks, with exact rational arithmetic (and 60-digit decimals for the square roots in s):
1. the strip lattice (rows at step rho, row distance 1 + sqrt(1 - rho^2/4), rows shifted by rho/2) has covering radius
   exactly 1, density s(rho), every centre of degree 2 in G_rho, and a disconnected G_rho, at nine values of rho; and
   s(1) = 2 pi/(2 + sqrt 3) (Bhattacharya-Mondal's constant), s(sqrt 3) = 2 pi/sqrt 27 (Kershner);
2. one connected periodic configuration found by the search (rho = 3/2, six centres per cell): every Voronoi cell lies
   in its unit disc (so the discs cover the plane), G_rho is connected (quotient connected and cycle translations
   generating Z^2), density 1.287974 > s(3/2) = 1.260592 (consistent with (A));
3. the rho = 1 configuration with every centre of degree exactly 2: covering, density 1.673428 < 2 pi/(2 + sqrt 3) =
   1.683574 (part (B) at rho = 1; it shows the lattice value of Bhattacharya-Mondal Thm 1.7 is not the answer of their
   Problem 1.6 for non-lattice coverings). Its centre graph is a union of triangles, not connected, so it says nothing
   on (A).

Expected last line: ALL CHECKS PASSED.

## The full search (not needed for the quick check)
Periodic proxy X = {p_1..p_k} + Z u + Z v, k <= 6, rho in {0.50, 0.60, 0.70, 0.80, 0.90, 1.00, 1.20, 1.50}; two search
methods per (part, rho, k) (300 random constrained-optimisation starts; 100 structured Nelder-Mead starts); every
candidate certified exactly by two certifiers and re-checked by a second, independent exact checker. 192 units on a
computing cluster, about 15-20 minutes each; one unit (part A, rho = 0.60, k = 6, first method) stopped at its time limit
after 82 of 300 starts and is counted as undecided. The search code (numpy, scipy) and the per-unit outputs are kept in
the engine's working repository; this folder holds only the standalone check.

Results: (A) no connected configuration below s(rho) at any rho (k <= 6); (B) certified beats at rho = 0.5, 0.6, 0.7,
0.8, 0.9, 1.0, none found at 1.2 and 1.5. For k <= 6 the best connected values stay 2% to 70% above s(rho), so the (A)
evidence is a consistency check, not a hard test.

Related literature error: LE-35 (proof gap in Bai, Kumar, Xuan, Yun, Lai, MobiHoc 2006, Lemma 3.4 / Thm 4.1).
