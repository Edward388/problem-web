# Q9.3 (Chapuy-Douvropoulos) independent check on W(D_5): result

Checker: independent agent; r67/maths HEAD.md, WELL_R67.md, code/ NOT opened before this file was committed.
Prediction committed first: PREDICTION_CHECK.md (commit cbbb3aa76).

## Source (original opened: yes, arXiv 2012.04519v2 PDF, sec. 3.4 and sec. 9.3)
- Defn 3.12: B(omega) = sum_{tau in R} w(tau)(1 - tau). Defn 3.14: c_chi = |R| - chi(R)/chi(1); c_{V_ref} = h.
- Question 9.3 (paraphrase): for W well generated and "an arbitrary weight system of positive real scalars on its
  reflections", is the smallest eigenvalue of B_W(omega) always attained in an irreducible U with c_U = h?
  If not, is it enough to take weights induced by a parabolic tower (21)?

## Claim checked
There are positive weights on the 20 reflections of W(D_5) (h = 8) such that the spectral gap of B(w) on the regular
representation is attained only on chi with c_chi = 12, and on no chi with c_chi = h.

## Verdict: HOLDS (exact)
Weights (all positive rationals; (i j) = '+ij', (i -j) = '-ij'):
+12 51/10, +13 17/1000, +14 11/10, +15 22/5, +23 13/1000, +24 41/1000, +25 93/1000, +34 7, +35 13/25, +45 10,
-12 19/5, -13 59/1000, -14 19/200, -15 17/10000, -23 49/10, -24 79/100, -25 11/1000, -34 11/20, -35 27/5, -45 6/5.
Exact result (out_exact12.txt): characteristic polynomial over Q of rho_chi(B(w)) for all 17 non-trivial irreducibles
of D_5; Sturm counts with separator q = 9:
- block ((3),(2)), dim 10, c = 12: exactly 1 distinct root in (0, 9], none in (-1, 0];
- every other non-trivial block (incl. the only c = h = 8 block ((4),(1)), and c = 10 block ((4,1),empty)):
  0 roots in (-1, 9].
Eigenvalues are real (B(w) is self-adjoint for the W-invariant inner product). Hence gap = lambda_12 <= 9 < every
eigenvalue of every other non-trivial block: the gap sits ONLY on c = 12. Float values: lambda_12 = 8.6878,
c = 8 block min 9.3416, c = 10 block min 9.3882 (margin about 7.5 %).

## How (code in this folder; run with work/tools/mac30.sh python3 -I <file>)
- irreps.py: B_5 irreducibles (lambda, mu) in Young/Hoefsmit seminormal form, exact Fractions; Coxeter relations
  of B_5 checked exactly for all 36 bipartitions; sum d^2 = 3840; D_5: 18 irreducibles (n odd, (lambda,mu) ~ (mu,lambda)),
  sum d^2 = 1920; c_chi from traces (out_irreps.txt; c values 0,8,10,12,16,...,40).
- search.py / search12.py / refine12.py: float screening only (not evidence). refine12.py writes cand12.json.
- exact12.py: exact characteristic polynomials (Faddeev-LeVerrier over Q) and Sturm sequences.
- regular_check.py: independent second implementation: D_5 as 1920 signed permutations, B(w) on the regular
  representation (float eigvalsh): eigenvalue 0 once, smallest positive 8.687803 with multiplicity 10 (= dim of the
  c = 12 block, simple root), next 9.341593 (= c = 8 block). Also sum_chi d_chi chi(t) = 0 on every reflection.

## Findings beyond the claim
1. The natural signed-graph family (two cliques {1,2}|{3,4,5} or {1,2,3}|{4,5} with + edges inside, one cross edge
   of either sign, weight eps on all other reflections, eps = 0.3 ... 0.001) does NOT give the claim: there the c = 8
   block attains the gap (min_c8 / min_c12 = 0.667 for eps <= 0.1; c = 10 is the runner-up at eps = 0.3).
   This matches the first-order prediction (coefficients 0.8 for k = 1 vs 1.2 for k = 2). The c = 12 example needs
   generic weights (found by hill climbing; c = 12 wins only by a few percent; float search ratios cluster below 1).
2. The first part of Q9.3 already fails more easily via c = 10: e.g. 0/1-pattern weights with eps = 0.001 give
   min_c8 / min_c10 about 100 (float screening only, not exactly verified here). So in D_5 the answer to the first
   part of Q9.3 is "no" (by the exact c = 12 example above, which also shows it).
3. Not covered: weights induced by a parabolic tower (the second part of Q9.3). The example above is a general
   positive weight system, not a tower weight system.
4. Prediction vs result: predicted P(exists) about 0.5 with c = 12 or c = 10; result: exists, with c = 12 (exact).

## Checked range
W(D_5) only; one exact example; float screening of about 45k 0/1 patterns and a few hundred random hill climbs.

## Comparison with WELL_R67.md (opened only after commit c564e022c)
- Agreement: WELL_R67 Sec. 2 and 5 also find the D_5 gap carried by ((3),(2)) with c_chi = 12 (h = 8), multiplicity 10
  on the regular representation; my independent example (different weights, all 20 positive) gives the same carrier,
  the same c value and the same multiplicity. My c_chi table for D_5 (out_irreps.txt) matches theirs (8, 10, 12, ...).
- Re-check of their W0 with my code (w0_check.py, exact12.py, q = 21.8): HOLDS exactly both as given (out_w0_zero.txt)
  and with weight 1/1000 on the 10 reflections that W0 leaves at 0 (out_w0_eps.txt).
- Point to fix in WELL_R67: W0, W1 are signed-graph weightings with ZERO weight on reflections outside the graph, while
  Q9.3 asks for POSITIVE weights on all reflections. As written, "answered NO in D5" rests on weights outside the class
  of Q9.3. It is repaired by the eps version above (exact) or by my all-positive example (CHECK.md); the statement should
  cite a positive-weight example.
- Scope to state: neither WELL_R67 nor this check covers the second part of Q9.3 (weights induced by a parabolic tower).
  "Q9.3 answered NO" must say "first part (arbitrary positive weights)".
- WELL_R67 Sec. 5 claims for B3, B4, H3, F4 are float only (regular representation); not checked here.
- Differences in method: both use seminormal B_5 irreps (mine written independently, Hoefsmit convention with 1 - 1/r^2
  off-diagonal on the r < 0 side, theirs 1 + 1/r); certificates differ (theirs Sylvester/Bareiss inertia, mine
  Faddeev-LeVerrier characteristic polynomial + Sturm counts); second implementations both on the 1920-dim regular rep.
