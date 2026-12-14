<!-- Excerpt from the Conjecture Engine research notes (window 6, ag_rep_theory.md, sections 'Where log-concavity of Z fails beyond finite Weyl groups' and 'Reverse test'), copied unchanged. Paths like ~/a6eng_py/... are the cluster working folders of the original runs; the scripts named here are in engine/reproduce/AG-D4/src and AG-C1/src. -->

### Where log-concavity of Z fails beyond finite Weyl groups (klaff.py; Z failures / intervals tested, bound on length)

| group (Coxeter triangle / diagram) | type | Z non-LC | rank non-LC |
|---|---|---|---|
| A2~ (3,3,3) | affine | 0 / 610,291 (ℓ ≤ 30) | 0 |
| C2~ (2,4,4) | affine | 0 / 719,611 (ℓ ≤ 32) | 120,963 |
| A3~, B3~, C3~, A4~, F4~ | affine | 0 (ℓ ≤ 14, 13, 13, 11, 11) | 0 |
| **G2~ (2,3,6)** | affine | **141 / 356,689 (ℓ ≤ 28)** | 46,393 |
| **H3 (2,3,5)** | finite, non-crystallographic | **42 / 5,491** | 77 |
| **H4** | finite, non-crystallographic | **617 / 1,455,971 (ℓ ≤ 19)** | 1,477 |
| **(2,3,7)** | hyperbolic | **264 / 618,315 (ℓ ≤ 22)** | 18,269 |
| (3,3,4), (3,4,4), (4,4,4), [3,4,4] | hyperbolic | 0 (ℓ ≤ 15, 14, 14, 13) | 2,336 / 96 / 3,066 / 462 |
| [4,3,4] (= affine C3~, run again as a check) | affine | 0 (ℓ ≤ 11) | 0 |
| (3,3,5) | hyperbolic | 0 / 3,690,219 (ℓ ≤ 16) | 2,220 |
| (3,3,6), (3,4,6) | hyperbolic | 0 (ℓ ≤ 15, 14) | 4,655 / 5,222 |
| (3,3,∞), (4,4,∞), (∞,∞,∞) | hyperbolic | 0 (ℓ ≤ 15, 12, 13) | 6,854 / 6 / 0 |
| (2,3,∞) = PGL2(Z) | hyperbolic, crystallographic | 0 / 3,598,983 (ℓ ≤ 22) | 44,420 |
| (2,4,5), (2,5,5) | hyperbolic | 0 (ℓ ≤ 21, 17) | 53,211 / 11,328 |
| **(2,3,8), (2,3,10)** | hyperbolic | **401 / 591,221 (ℓ ≤ 20); 1,079 / 1,010,849 (ℓ ≤ 20)** | 11,623 / 15,855 |
| **(2,4,6), (2,6,6)** | hyperbolic | **7 / 1,802,163 (ℓ ≤ 18); 14 / 4,911,785 (ℓ ≤ 17)** | 7,415 / 11,182 |

(Triangle (p,q,r) = rank 3 with the three m's; node labels 0,1,2 as in `klaff.py`. Runs of (3,3,5) to ℓ 18,
(3,3,6) to 17, (3,4,5), (3,5,5) to 15 and of E6 through `klaff.py` (independent check of `klz.c`) were still
running at the time of writing; see `~/a6eng_py/agrep/out/G_*.txt`, `F_klaff_py_E6_16.txt`.)

Three observations from this table:
1. The rank-function version (Brenti 2.11) fails in almost every infinite group, including those with all
   m ≤ 4 (C2~: 120,963 intervals; (3,3,4), (4,4,4), [3,4,4]; (2,3,∞): 44,420). The IC version Z had no failure in
   any group whose Coxeter matrix has entries only in {2,3,4,∞}, up to the length bound L listed for each group.
2. Every Z failure found (each group up to its length bound L) is in a group with a finite entry m ≥ 5; the
   converse is false (observation 3 and AG-D4), so this is not a criterion: H3 and H4 (5), G2~, (2,4,6), (2,6,6) (6), (2,3,7),
   (2,3,8), (2,3,10). The smallest failures all have the same shape. Take a dihedral word in s,t with m_st ≥ 5 (or
   the (2,3,5) case), and insert one generator r that commutes with one of s, t. Examples: affine G2,
   w = s2s1s2s1 s0 s2s1s2s1s2; (2,4,6), w = s1s2s1s2 s0 s1s2s1s2s1; (2,6,6), w = s0s2s0s2s0 s1 s2s0s2s0. All three
   give Z_{e,w} = 1,3,5,7,10,12,10,7,5,3,1. The long dihedral word makes an arithmetic stretch 1,3,5,7 and the
   inserted generator makes the jump to 10. For m ≤ 4 the dihedral words are too short for such a stretch, and for
   m = ∞ the dihedral intervals are chains of diamonds with no jump (heuristic).
3. A large entry is not sufficient for failure: (2,4,5), (2,5,5), (3,3,5), (3,3,6), (3,4,6) showed none up to
   ℓ ≤ 21, 17, 16, 15, 14 here (and up to ℓ ≤ 33, 26, 22, 21, 18 in the D2 run).

**Bottom-heaviness of Z held in every interval of every group computed**, including H3, H4, affine G2, (2,3,7),
(2,3,8), (2,3,10), (2,4,6) and (2,6,6), where log-concavity fails (infinite groups up to the bounds L above). That is about 2.7·10^8 intervals in finite
Weyl groups plus about 5·10^7 in the other groups (counting each group once, at its largest bound).

---

## Reverse test ({2,3,4,∞}, rank ≥ 4)

All intervals [u,v] with ℓ(v) ≤ max length. The element cap was 60,000, so the bound is the largest complete
length level under the cap. Finite groups above rank 6 are truncated the same way (lower order ideal). Rows from
klz.c (complete finite groups) are repeated from the evidence table.

| group | rank | max length | intervals tested | Z failures |
|---|---|---|---|---|
| S5–S8 (A4–A7) | 4–7 | complete | 3,781 / 98,407 / 3,550,919 / 170,288,585 | 0 |
| B4, B5 | 4, 5 | complete | 40,249 / 3,089,459 | 0 |
| B6 | 6 | complete (1% sample + all lower/upper) | 3,599,389 | 0 |
| D4, D5, D6 | 4–6 | complete | 9,817 / 745,377 / 84,339,681 | 0 |
| F4 | 4 | complete | 396,809 | 0 |
| E6 | 6 | complete (1% sample + all lower/upper) | 4,765,136 | 0 |
| A8 (truncated) | 8 | 12 | 32,685,081 | 0 |
| B7 (truncated) | 7 | 14 | 53,525,665 | 0 |
| D7 (truncated) | 7 | 15 | 97,491,499 | 0 |
| E7 (truncated) | 7 | 14 | 76,545,429 | 0 |
| E8 (truncated) | 8 | 11 | 24,981,013 | 0 |
| A4~ | 5 | 22 | 272,532,751 | 0 |
| A5~, A6~ | 6, 7 | 15, 12 | 78,352,225 / 34,311,971 | 0 |
| B4~ | 5 | 24 | 344,496,369 | 0 |
| B5~, B6~ | 6, 7 | 16, 13 | 84,014,113 / 50,132,675 | 0 |
| C4~ | 5 | 24 | 326,821,261 | 0 |
| C5~, C6~ | 6, 7 | 16, 13 | 79,771,959 / 47,970,223 | 0 |
| D4~ | 5 | 23 | 331,386,287 | 0 |
| D5~, D6~ | 6, 7 | 16, 13 | 103,271,481 / 55,312,631 | 0 |
| E6~ | 7 | 13 | 48,663,951 | 0 |
| F4~ | 5 | 25 | 331,765,915 | 0 |
| A3~, B3~, C3~ (klaff) | 4 | 14, 13, 13 | 662,081 / 294,091 / ~284,003 | 0 |
| hyperbolic path [3,4,4] | 4 | 21 | 123,021,275 | 0 |
| hyperbolic path [4,4,4] | 4 | 17 | 67,743,313 | 0 |
| hyperbolic path [4,3,4,4] | 5 | 14 | 27,303,691 | 0 |
| hyperbolic path [3,4,3,4] | 5 | 17 | 82,598,329 | 0 |
| hyperbolic cycle (3,3,3,4) | 4 | 17 | 76,622,283 | 0 |
| hyperbolic cycle (3,4,3,4) | 4 | 14 | 29,933,353 | 0 |
| hyperbolic cycle (4,4,4,4) | 4 | 12 | 19,179,401 | 0 |
| hyperbolic cycle (3,3,3,3,4) | 5 | 14 | 43,084,975 | 0 |
| K4, all labels 3 | 4 | 11 | 17,054,289 | 0 |
| K4, all labels 4 | 4 | 9 | 4,503,777 | 0 |
| K4, all labels ∞ | 4 | 9 | 5,820,009 | 0 |
| star, three edges labelled 4 | 4 | 14 | 21,886,011 | 0 |
| path [∞,3,3] | 4 | 21 | 90,135,369 | 0 |
| path [3,∞,3] | 4 | 18 | 66,783,517 | 0 |
| path [∞,3,∞] | 4 | 16 | 36,498,427 | 0 |
| path [4,∞,4] | 4 | 14 | 17,220,845 | 0 |
| path [3,4,∞] | 4 | 17 | 63,235,989 | 0 |
| random rank 4–6, entries in {2,3,4,∞} (9 distinct; Rand6, 7, 10 coincided with [∞,3,3], [3,∞,3], [3,4,4]) | 4–6 | 7–12 | 1.3·10^6 – 2.2·10^7 each, 5.3·10^7 total | 0 |

**Result:** no failure of Z log-concavity in any group with labels in {2,3,4,∞}: 0 failures in about 3.5·10^9
intervals over about 45 groups of rank ≥ 4 (finite, affine, hyperbolic, random), plus the rank-3 ones. The rank-function version failed in many of these
groups (e.g. [3,4,4]: 118,457; [∞,3,3]: 373,443; [3,∞,3]: 191,400), and bottom-heaviness had no failure anywhere.
No message to main was needed (no failure).
Limitation: the truncation is by length. "Random intervals of greater length" was not done separately, because
the KL computation on the whole ideal is the cost, not the intervals. The bounds reached are listed.
