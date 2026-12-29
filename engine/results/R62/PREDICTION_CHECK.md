# Q9.3 independent check: prediction (written before any computation)

Checker: independent agent (has NOT opened HEAD.md, WELL_R67.md, code/ of r67/maths). Date 2026-12-29.

## Source (original opened)
Chapuy-Douvropoulos, arXiv 2012.04519v2 (PLMS 126 (2023) 129-191). Original PDF opened (arXiv v2, pdftotext), read:
sec. 3.4 (Defn 3.10 W-Laplacian, Defn 3.12 group algebra Laplacian, Defn 3.14 generalized Coxeter numbers,
Props 3.13, 3.15) and sec. 9.3 (Question 9.3).
- B(omega) = sum_{tau in R} w(tau) (1 - tau) in C[W] (Defn 3.12).
- c_chi = (1/chi(1)) (|R| chi(1) - chi(R)) = |R| - chi~(R), chi~ = chi/chi(1) (Defn 3.14); c_{V_ref} = h.
- Question 9.3 (paraphrase): W well generated, weights positive reals on reflections (equal on tau, tau^{-1});
  is the smallest eigenvalue of the representation Laplacian B_W(omega) always attained in some irreducible U
  with c_U = h? If not, does it hold for weights induced by a parabolic tower (21)?
  Short quote: "an arbitrary weight system of positive real scalars on its reflections".
- Reading: "smallest eigenvalue" = smallest eigenvalue on non-trivial irreducibles (0 on the trivial one is excluded,
  as in the Aldous/Cesi reading in the same section). Weights must be POSITIVE (zero weights are outside Q9.3).

## What I compute
W = W(D_5), |W| = 1920, R = 20 reflections (ij), (i -j), h = 8.
1. Irreducibles of B_5 via Hoefsmit/Young seminormal form for bipartitions (lambda, mu), exact rationals;
   check Coxeter relations exactly; restrict to D_5 (n odd: (lambda,mu) and (mu,lambda) give the same irreducible;
   18 irreducibles, sum of squares 1920 checked).
2. c_chi from traces of the 20 reflection matrices, by Defn 3.14.
3. Float search over signed-graph weight families on 5 vertices (edge + -> (ij), edge - -> (i -j), weight 1;
   all other reflections weight eps > 0), incl. two cliques joined by one edge, plus random positive weights.
4. For any candidate with rational weights: exact characteristic polynomial per block over Q, exact comparison of
   smallest positive roots by Sturm sequences (count roots below a rational separator q).

## Prediction (committed before computing)
- First-order heuristic: near a balanced signed graph with all (ij) weights positive, only ((5-k),(k)) blocks
  (c = 0, 8, 12 for k = 0, 1, 2) have small eigenvalues, with first-order coefficients 4k(n-k)/(n(n-1)) = 0.8 (k=1)
  vs 1.2 (k=2): so c = h wins there. A c = 12 win, if any, needs a sparse S_n part (bottleneck), e.g. two cliques
  joined by a single edge. Also c = 10 block ((4,1),empty) (ordinary graph Laplacian) competes.
- My prediction: probability about 0.5 that a positive-weight example with gap only on c > h exists in such families;
  if it exists I expect c = 12 ((3),(2)) or c = 10 ((4,1),empty).

## What refutes the claim
- The claim ("there are positive weights for which the gap is attained only on c_chi = 12, not on any c_chi = h block")
  HOLDS only if an explicit rational weight vector is verified EXACTLY (Sturm): min root of every c = h block
  strictly larger than min root of the c = 12 block, and the c = 12 block attains the global minimum.
- It FAILS for a given candidate if the exact check gives min over c = h blocks <= the c = 12 minimum.
- If no candidate is found by my search: UNDECIDED (a search cannot prove nonexistence).
- Weights with some zero entries do not count (outside Q9.3), only noted.
