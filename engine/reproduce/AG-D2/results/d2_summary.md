<!-- Excerpt from the Conjecture Engine research notes (window 6, ag_rep_theory.md, section "D2 test"), copied unchanged. Paths like ~/a6eng_py/... are the cluster working folders of the original runs; the scripts named here are in engine/reproduce/AG-D4/src. The later rank-4 refutation search is in ../../AG-D4/results/attack_refutation_search.md. -->

## D2 test (2026-12-13, requested by the main session)

**AG-D2.** "Z_{u,v} is log-concave for all intervals of W **iff** it is log-concave for all intervals of every rank-3
standard parabolic subgroup W_J (|J| = 3)."
The direction "W LC ⇒ every W_J LC" is automatic: intervals and KL polynomials of a standard parabolic are those
of W. So D2 can only fail for a group W that is **not** LC although all its rank-3 parabolics are LC. A group that
is LC is automatically consistent with D2. A group that is not LC is consistent iff it has a non-LC rank-3
parabolic.

Tool: `klzg.c`, which is klz.c for an arbitrary Coxeter matrix. Elements are points w·x0 of the contragredient
Tits representation, truncated at an element cap with the last incomplete length level dropped, so that "all
intervals with ℓ(v) ≤ bound" is exact. It checked out against klz/klaff: H3 gives 42 Z failures and 77 rank
failures, affine G2 fails, and the KL/R identity test gives 0 bad. Matrices come from `gen_mats.py`; jobs are
a6_D2, a6_REV and a6_R3B; outputs are in `~/a6eng_py/agrep/out/{D2,REV,R3B}/`.

### Rank-3 verdicts (all intervals with ℓ(v) ≤ bound)

| rank-3 type | LC? | range |
|---|---|---|
| A1³, A1×A2, A1×B2, A1×I2(5), A1×I2(6), A3, B3 | yes | whole group (products of LC sequences without internal zeros; also checked numerically) |
| H3 = (2,3,5) | **no** (42 / 5,491) | whole group |
| A2~ (3,3,3), C2~ (2,4,4) | yes | ℓ ≤ 30, 32 (klaff) |
| G2~ (2,3,6), (2,3,7), (2,3,8), (2,3,10), (2,4,6), (2,6,6) | **no** | first failure at ℓ = 10–14 |
| (2,3,∞) | yes | ℓ ≤ 22 |
| (2,4,5) | yes | 0 / 677,667,849, ℓ ≤ 33 |
| (2,5,5) | yes | 0 / 388,603,083, ℓ ≤ 26 |
| (2,5,∞) | yes | 0 / 191,936,077, ℓ ≤ 22 |
| (3,3,5) | yes | 0 / 260,015,031, ℓ ≤ 22 |
| (3,3,6) | yes | 0 / 254,393,179, ℓ ≤ 21 |
| (3,4,5) | yes | 0 / 232,511,123, ℓ ≤ 19 |
| (3,4,6) | yes | 0 / 139,739,371, ℓ ≤ 18 |
| (3,5,5) | yes | 0 / 196,610,483, ℓ ≤ 18 |
| (3,5,6) | yes | 0 / 102,392,861, ℓ ≤ 17 |
| (4,4,5) | yes | 0 / 157,083,221, ℓ ≤ 17 |
| (4,4,6) | yes | 0 / 73,495,359, ℓ ≤ 16 |
| (5,5,5) | yes | 0 / 48,706,171, ℓ ≤ 15 |
| (3,3,4), (3,4,4), (4,4,4), (3,3,∞), (4,4,∞), (∞,∞,∞) | yes | ℓ ≤ 15, 14, 14, 15, 12, 13 (klaff) |

### D2 table

| group | rank | rank-3 parabolics (type: LC) | W LC (range) | D2 consistent? |
|---|---|---|---|---|
| S5 = A4 | 4 | A3: yes; A1×A2: yes | yes (all 3,781) | yes |
| S6, S7, S8 = A5–A7 | 5–7 | A3, A1×A2, A1³: yes | yes (all intervals) | yes |
| B5, B6 | 5, 6 | B3, A3, A1×B2, A1×A2, A1³: yes | yes (B5 all; B6 sample) | yes |
| D5, D6 | 5, 6 | A3, A1×A2, A1³: yes | yes (all) | yes |
| E6 | 6 | A3, A1×A2, A1³: yes | yes (sample + all lower/upper) | yes |
| F4 | 4 | B3 (×2), A1×A2 (×2): yes | yes (all) | yes |
| H3 | 3 | H3: no | no | yes |
| H4 | 4 | H3: **no**; A3, A1×I2(5), A1×A2: yes | no (617 failures, ℓ ≤ 19) | yes |
| A2~, C2~, G2~ | 3 | itself: yes, yes, **no** | yes (ℓ≤30), yes (ℓ≤32), no | yes |
| A3~ | 4 | A3 (×4): yes | yes (ℓ ≤ 14) | yes |
| B3~ | 4 | A3, B3, A1³: yes | yes (ℓ ≤ 13) | yes |
| C3~ = [4,3,4] | 4 | B3, A1×B2: yes | yes (ℓ ≤ 13) | yes |
| A4~ | 5 | A3, A1×A2: yes | yes (ℓ ≤ 22, 272,532,751 intervals) | yes |
| F4~ | 5 | A3, B3, A1×A2, A1×B2, A1³: yes | yes (ℓ ≤ 25, 331,765,915 intervals) | yes |
| rank-3 hyperbolic triangles (all in the rank-3 table) | 3 | itself | same as itself | yes (trivially) |
| [3,4,4] | 4 | B3, C2~, A1×A2, A1×B2: yes | yes (ℓ ≤ 21) | yes |
| **D2 test groups (contain 5 or 6, every rank-3 parabolic LC):** | | | | |
| K4 all 3, m01 = 5 | 4 | (3,3,5) ×2, A2~ ×2: yes | **yes**: 0 / 28,217,823 (ℓ ≤ 11) | yes |
| K4 all 3, m01 = 6 | 4 | (3,3,6) ×2, A2~ ×2: yes | **yes**: 0 / 29,012,311 (ℓ ≤ 11) | yes |
| K4 all 3, m01 = m23 = 5 | 4 | (3,3,5) ×4: yes | **yes**: 0 / 10,001,613 (ℓ ≤ 10) | yes |
| K4 all 3, m01 = 5, m23 = 6 | 4 | (3,3,5) ×2, (3,3,6) ×2: yes | **yes**: 0 / 10,172,051 (ℓ ≤ 10) | yes |
| K4 all 3, m01 = 5, m02 = 4 | 4 | (3,4,5), (3,3,5), (3,3,4), A2~: yes | **yes**: 0 / 39,077,877 (ℓ ≤ 11) | yes |
| K5 all 3, m01 = 5 | 5 | (3,3,5), A2~: yes | **yes**: 0 / 6,155,985 (ℓ ≤ 8) | yes |
| path [4,5,4] | 4 | (2,4,5) ×2, A1×B2 ×2: yes | **yes**: 0 / 72,323,269 (ℓ ≤ 16) | yes |
| path [5,4,5] | 4 | (2,4,5) ×2, A1×I2(5) ×2: yes | **yes**: 0 / 90,025,177 (ℓ ≤ 16) | yes |
| path [5,5,5] | 4 | (2,5,5) ×2, A1×I2(5) ×2: yes | **yes**: 0 / 62,186,133 (ℓ ≤ 15) | yes |
| star, three edges labelled 5 | 4 | (2,5,5) ×3, A1³: yes | **yes**: 0 / 69,210,843 (ℓ ≤ 14) | yes |
| 4-cycle, all edges 5 | 4 | (2,5,5) ×4: yes | **yes**: 0 / 37,063,057 (ℓ ≤ 12) | yes |
| path [4,5,4,5] | 5 | (2,4,5) ×3, products: yes | **yes**: 0 / 55,751,069 (ℓ ≤ 13) | yes |

**Verdict on D2:** no counterexample. Every group in the data is consistent. The only non-LC groups are H3, H4,
G2~ and the triangles (2,3,m≥5), (2,4,6), (2,6,6); each of them contains a non-LC rank-3 parabolic (is one, or
contains H3). The real test was the 12 groups of rank 4–5 that contain labels 5 or 6, placed so that every rank-3
parabolic is LC. None of them failed: 0 failures in about 5·10^8 intervals, up to lengths 8–16.
**Strength:** the bad rank-3 configurations already fail at length 10–14. Most test groups were searched past
that (ℓ ≤ 11–16), except K4 with m01=m23=5 and K4 with 5 and 6 (ℓ ≤ 10) and K5 (ℓ ≤ 8). So a "new" rank-4
obstruction would have to appear later than every rank-3 one.
**Rank-3 boundary (job a6_R3B added 17 triangles; all intervals with ℓ(v) ≤ bound):**

| triangle | Z non-LC / intervals (bound) | smallest failing Z shown |
|---|---|---|
| (2,4,7) | 31 / 328,631,625 (ℓ ≤ 26) | 1,6,14,16,13,11,8,4,1 |
| (2,4,8) | 346 / 264,555,575 (ℓ ≤ 25) | 1,5,10,10,7,5,3,1 |
| (2,4,10) | 4,062 / 191,756,205 (ℓ ≤ 24) | 1,5,11,13,10,7,5,3,1 |
| (2,5,6) | 7 / 161,231,335 (ℓ ≤ 23) | 1,3,5,7,10,12,10,7,5,3,1 (u = e) |
| (2,5,7) | 31 / 249,573,603 (ℓ ≤ 23) | 1,6,14,16,13,11,8,4,1 |
| (2,5,10) | 3,219 / 180,889,867 (ℓ ≤ 22) | 1,11,41,79,97,93,84,... |
| (2,6,7) | 38 / 113,175,839 (ℓ ≤ 21) | 1,6,14,16,13,11,8,4,1 |
| (2,6,∞) | 7 / 153,677,387 (ℓ ≤ 21) | 1,3,5,7,10,12,10,7,5,3,1 (u = e) |
| (2,7,7) | 62 / 149,182,243 (ℓ ≤ 21) | 1,6,14,16,13,11,8,4,1 |
| (2,8,8) | 570 / 89,798,903 (ℓ ≤ 20) | 1,5,10,10,7,5,3,1 |
| **(3,3,7)** | **8** / 160,228,027 (ℓ ≤ 20) | 1,11,27,29,24,20,14,6,1 |
| **(3,3,10)** | **1,390** / 91,959,097 (ℓ ≤ 19) | u = e: 1,4,8,12,16,20,24,28,33,38,38,33,... (28² < 24·33) |
| (2,4,∞) | 0 / 219,526,119 (ℓ ≤ 24) | — |
| (2,∞,∞) | 0 / 111,021,667 (ℓ ≤ 20) | — |
| (3,6,6) | 0 / 49,718,353 (ℓ ≤ 16) | — |
| (4,6,6) | 0 / 46,036,195 (ℓ ≤ 15) | — |
| (6,6,6) | 0 / 70,666,063 (ℓ ≤ 15) | — |
| (2,3,12), (2,3,20) | 30,411 / 350,293,891 (ℓ ≤ 32); 95,189 / 299,754,661 (ℓ ≤ 31) | (2,3,12): first failure at ℓ(v) = 16 (insertion search); (2,3,20): first failure not recorded (predicted 24 ≤ 31) |

So in rank 3: **every triangle with labels only in {2,3,4,∞} is LC** within range: (2,3,∞), (2,4,4), (2,4,∞),
(2,∞,∞), (3,3,3), (3,3,4), (3,3,∞), (3,4,4), (4,4,4), (4,4,∞), (∞,∞,∞) (each up to its bound L). Triangles with a
finite label ≥ 5 split; the classification attempt is AG-D4 below. Non-LC: (2,3,m) for m = 5, 6, 7, 8, 10; (2,4,m) for m = 6, 7, 8, 10; (2,5,6), (2,5,7),
(2,5,10), (2,6,6), (2,6,7), (2,6,∞), (2,7,7), (2,8,8), (3,3,7), (3,3,10). LC within range: (2,4,5), (2,5,5),
(2,5,∞), (3,3,5), (3,3,6), (3,4,5), (3,4,6), (3,5,5), (3,5,6), (3,6,6), (4,4,5), (4,4,6), (4,6,6), (5,5,5), (6,6,6).
A label 2 (a commuting pair) together with a label ≥ 6 always failed. Without a 2, failures appeared only at
m ≥ 7 ((3,3,7), (3,3,10)). The failing intervals are again a long dihedral word with one other generator
inserted. The {2,3,4,∞} side (AG-1G) has no
exception in rank 3, rank 4–8 (reverse test, infinite groups up to their bounds L) or the finite groups.
**Consequence for D2:** AG-D2 stays unrefuted (up to the bounds listed), and it moves all the difficulty to rank 3. Combined with the reverse
test, the data support "all labels in {2,3,4,∞} ⇒ LC" (AG-1G) more strongly than any rank-3 criterion for
large labels.

