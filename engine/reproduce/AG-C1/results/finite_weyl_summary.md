<!-- Excerpt from the Conjecture Engine research notes (window 6, ag_rep_theory.md, sections 'Evidence table (finite Weyl groups)' and 'Gaetz S14 interval'), copied unchanged. Paths like ~/a6eng_py/... are the cluster working folders of the original runs; the scripts named here are in engine/reproduce/AG-D4/src and AG-C1/src. -->

### Evidence table (finite Weyl groups)

| group | intervals tested | Z (Cand. 1) | F (Richardson IH) | N (Cand. 3) | rank (Brenti 2.11) | Q (Brenti 2.4) | Z bottom-heavy |
|---|---|---|---|---|---|---|---|
| A4 = S5 | all 3,781 | 0 | 0 | 0 | 0 | 0 | 0 |
| A5 = S6 | all 98,407 | 0 | 0 | 0 | 0 | 0 | 0 |
| A6 = S7 | all 3,550,919 | 0 | 0 | 0 | 0 | 0 | 0 |
| **A7 = S8** | **all 170,288,585** | **0** | **0** | **261 failures** | **0** | 0 | 0 |
| B5 | all 3,089,459 | 0 | 0 | 50,684 | 0 | 0 | 0 |
| B6 | 3,599,389 (1% sample + all lower/upper) | 0 | 0 | not run | 0 | 0 | 0 |
| D5 | all 745,377 | 0 | 0 | 607 | 0 | 0 | 0 |
| **D6** | **all 84,339,681** | **0** | **0** | 359,711 | **0** | 0 | 0 |
| F4 | all 396,809 | 0 | 0 | 40,356 | 0 | 0 | 0 |
| **E6** | **4,765,136 (1% sample of 466,250,713 + all lower/upper)** | **0** | **0** | not run | **0** | 0 | 0 |

Sanity data: no negative KL coefficient anywhere; F_{u,v} was palindromic of degree ℓ(u,v) with nonnegative
coefficients in every interval tested (as it must be, being an IH Poincaré polynomial; see AG-1R).
The S8 run reproduces Gaetz's report that S8 has no counterexample to Brenti's Conjecture 2.4.

Byproduct for a collected conjecture: Brenti's Conjecture 2.11 (rank log-concavity in Weyl groups) was verified by
Brenti only for A_n (n ≤ 5), D_n (n ≤ 5), B_n (n ≤ 4), F4 (arXiv:2410.09897). Here it holds for all intervals of
S7, S8, B5, D6 and for the E6 and B6 samples. The Grassmannian pull-back test (`grass.py`) checks it on the
lower intervals [e,v] with v the longest element of a Grassmannian coset, where the rank function is
[k]_q![n−k]_q!·Σ_{μ⊆λ} q^{|μ|}. That covers every λ in every k×(n−k) box for n ≤ 20 (about 1.2 million shapes),
including the λ whose Grassmannian Betti numbers are not even unimodal (Stanley's λ = (8,8,4,4) ⊂ 4×8 gives
...,28,31,30,31,...; 98 such λ for n = 20, k = 10). There were 0 failures. The minimum ratio is always attained at
the full box and equals the ratio of [n]_q!.

### Margins (how close the computed sequences come to failing)

- Z, F and the rank function all have their minimum ratio exactly at the full interval [e,w0], i.e. at the
  Poincaré polynomial W(q) of G/B, in every simply-laced group tested: S5 1.2100, S6 1.1222, S7 1.0791,
  S8 1.0543, D5 1.0695, D6 1.0407, E6 1.0284. In B5, B6, F4 the minimum is exactly 1 (equality, attained on a
  rank-2 parabolic of type B2, sequence 1,2,2,2,1), never below. So the tightest case is the flag variety itself,
  not an exotic interval.
- Q (Brenti 2.4): minimum ratio S5 2.25, S6 1.80, S7 1.63, S8 1.46, D6 1.24, B6 1.25, E6 1.00. It falls
  steadily, which fits Gaetz's S14 counterexample.
- Gaetz's S14 interval (u = [1,2,5,7,9,3,11,4,6,12,13,8,10,14], v = [8,4,6,12,10,13,1,14,2,11,3,7,5,9]) has
  ℓ(u,v) = 29. Computing Z on it needs P_{y,v} for every y in an interval of length 29 in S14, which is out of
  reach with these tools; **not tested**. Its failure sits at the low end of Q (1, 11, 123: a unique shortest
  Bruhat-graph path). The low end of Z does not show this shape: Z's tightest point is the middle of W(q).


## Gaetz S14 interval (2026-12-13): Z_{u,v} computed exactly

Source (opened and read): C. Gaetz, "A counterexample to a log-concavity conjecture of Brenti", arXiv:2608.13836v2,
Example 5: u = [1,2,5,7,9,3,11,4,6,12,13,8,10,14], v = [8,4,6,12,10,13,1,14,2,11,3,7,5,9] (one-line notation,
w = [w(1),...,w(n)]), with Q_{u,v} = q^14+16q^13+101q^12+333q^11+630q^10+695q^9+425q^8+123q^7+11q^6+q^5
(11² = 121 < 123 = 1·123). Same u, v as recorded above.

Software: `ag_rep_scripts/gzint.c` (new, own code, no third-party licence; Coxeter3 was not needed). It computes
every P_{y,v}, y in [u,v], inside the interval only. It uses the KL inversion q^{ℓ(x,v)}P_{x,v}(1/q) = Σ_y R_{x,y}P_{y,v}
together with Dyer's path formula for R̃ (Björner–Brenti Thm 5.3.4). Bruhat-graph edges are z → z·(i j) (swap
positions), labelled by transpositions in lexicographic order, which is a reflection order. Every path stays inside
[x,y], so one top-down sweep suffices. Arithmetic is exact mod 2^32 (KL coefficients here are at most 82). There are
two built-in checks: the coefficients with 2i ≥ ℓ of q^ℓP(1/q) − P = S must agree, and H must respect its degree
bound. A forward sweep over the same edges gives R̃_{u,v}. The convention does not matter: P, R̃, Z and the rank
sequence are all unchanged under w ↦ w^{-1}. So it makes no difference whether s_i acts on the right (swapping
positions i, i+1) or on the left (swapping values i, i+1). The code uses right multiplication by transpositions on
one-line notation.
Cross-check: for every interval of S5 (3,781) and S6 (98,407), the multiset of (ℓ, Z, rank sequence) agrees exactly
with klz.c (a copy, klzdump.c, prints every interval), with 0 consistency failures. Job a6_gz14 (8 CPUs, 3.4 min,
59 GB peak; job file `kj/a6_gz14.sbatch`, output `~/a6eng_py/gz/gaetz14.txt` on Kamiak).

Results:
- ℓ(u) = 17, ℓ(v) = 46, ℓ(u,v) = 29; |[u,v]| = 64,700,928; Bruhat-graph edges inside [u,v]: 1,067,678,592.
- Gaetz's quantity is **reproduced exactly**: R̃_{u,v} = q^11 + 11q^13 + 123q^15 + 425q^17 + 695q^19 + 630q^21 + 333q^23
  + 101q^25 + 16q^27 + q^29, i.e. Q_{u,v} coefficients (q^5..q^14) 1, 11, 123, 425, 695, 630, 333, 101, 16, 1, and
  log-concavity fails at 11² < 1·123.
- Rank sequence (q^0..q^29): 1 19 183 1189 5840 23025 75558 211343 512239 1088507 2045152 3417785 5100640 6813750
  8154962 8740760 8375996 7154931 5425064 3630343 2128130 1082400 471764 173355 52544 12743 2365 313 26 1.
  It is log-concave (min ratio 1.1162 at i = 13), so Brenti Conj. 2.11 holds here.
- KL data: no negative coefficient; the largest KL coefficient in the row is 82; consistency failures 0.
- **Z_{u,v}** (q^0..q^29): 1 32 473 4384 28903 145114 578673 1884858 5114072 11723829 22948067 38653512 56351027
  71396966 78836293 75985214 63959860 46993133 30090938 16747892 8070608 3348751 1187302 355836 88751 17998 2862
  336 26 1. Z(1) = 534,515,712.
- **Z is log-concave**, with no internal zeros. The minimum ratio z_i²/(z_{i−1}z_{i+1}) is 1.14505, at i = 15, the
  middle; at the low end the ratios are large. Z is not palindromic.
- Conclusion: Candidate 1 (IC-Brenti: Z_{u,v} log-concave in finite Weyl groups) survives on the interval that
  refutes Brenti's R̃ conjecture. The failure of R̃ (a sparse low end 1, 11, 123) is absorbed in Z: the q^0..q^2
  terms are 1, 32, 473 (32² = 1024 ≥ 473). This is a strong test passed, not a proof.

---
