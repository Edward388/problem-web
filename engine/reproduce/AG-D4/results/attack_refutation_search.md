<!-- Research note of the Conjecture Engine (window 6, attack/AG-D4_counterexample.md), copied unchanged. Paths like ~/a6eng_py/... are the cluster working folders of the original runs; the scratchpad scripts it mentions are now in ../src (kl2.py, klideal.py, f1.py, f2s.py, f3.py, exact_check.py) and ../attack (klzga.c, att.py). -->

# Agent attack on AG-D4 / AG-D4+ (refutation search), 2026-12-13/14

One of 6 attack agents, about 1h40 wall time. Kamiak jobs a6_attD4 (32119932) and a6_attD4b (32119974), 32 CPUs,
run one after the other. Code (scratch, not committed): a copy of `ag_rep_scripts/klzg.c` with **long-double**
vectors w(rho) and a guard that aborts if a coordinate exceeds 1e12, so the rounded keys stay exact (largest
coordinate seen: 3e5). Driver: one lower ideal [e,v] per word (IDEAL mode), every interval inside it tested.
Every run printed the KL/R identity check: **0 bad of 3000 in every run used** (no IDBAD, no ERROR line in any file).
Words: `rand` = random reduced words, `blocks` = concatenated alternating blocks on different edges (block length
m−3..m−1, ∞ edges up to 6), `ins` = edge {s,t} with label 5, 6 or ∞ cut by 2–6 copies of a third node r;
de-duplicated by element, kept only if the ideal has ≤ 26,000 elements.
Remote files: `~/a6eng_py/attD4/out/`, `~/a6eng_py/attD4/out2/`.

## Result

**The classification (the LC "iff") was not refuted.** I found no Z failure on the predicted log-concave side.

**The first-failure-length clause of AG-D4 is refuted for labels m ≥ 13.** AG-D4 predicts that the first failure is
at ℓ(v) = m+5 when no label is 2 and m ≥ 8. For every no-2 triangle tested with m ≥ 13, the first failure is at
**ℓ(v) = m+4**. For m = 12 the old value m+5 still holds. Labels above 12 had been tested before only in (2,3,20).

Counterexamples (nodes 1,2,3; m12=a, m13=b, m23=c; words left to right, 1-based; identity check 0 bad):

| triangle | predicted | found | how it was confirmed | u | v | Z |
|---|---|---|---|---|---|---|
| (3,3,13) | 18 | **17** | full run to 17 (21,798 elements), minimal failure | 2,3,2,3,2 | 2,3,2,3,2,3,1,2,3,2,3,2,3,2,3,2,3 | 1 9 22 29 32 36 35 28 20 13 8 4 1 |
| (3,4,13) | 18 | **17** | full run to 17 (57,603 elements) | same | same | same |
| (3,3,14) | 19 | **18** | full run to 18 (35,328 elements) | 3,2,3,2,3,2 | 2,3,2,3,2,3,1,2,3,2,3,2,3,2,3,2,3,2 | 1 9 22 29 32 36 35 28 20 13 8 4 1 |
| (3,4,14) | 19 | **18** | full run clean to 17 (cap); failure at 18 in ideal mode | 3,2,3,2,3,2 | 2,3,2,3,2,3,1,2,3,2,3,2,3,2,3,2,3,2 | 1 9 22 29 32 36 35 28 20 13 8 4 1 |
| (3,3,15) | 20 | **19** | full run to 19 (57,220 elements), minimal failure | 2,3,2,3,2,3,2,3 | 2,3,2,3,2,3,2,3,2,1,3,2,3,2,3,2,3,2,3 | 1 12 30 37 36 36 28 20 13 8 4 1 |
| (4,4,13), (5,5,13) | 18 | **17** | ideal mode (K ≤ 2 words of length 16, 17); full run not done | as (3,3,13) | as (3,3,13) | as (3,3,13) |
| (6,6,14) | 19 | **18** | ideal mode (lengths 17, 18) | as (3,3,14) | | 1 9 22 29 32 36 35 28 20 13 8 4 1 |
| (4,5,15) | 20 | **19** | ideal mode (lengths 18, 19) | 2,3,2,3,2,3,2 | 2,3,2,3,2,3,1,2,3,2,3,2,3,2,3,2,3,2,3 | 1 10 23 29 32 36 35 28 20 13 8 4 1 |
| (3,3,16) | 21 | **20** | ideal mode (lengths 19, 20) | 3,2,3,2,3,2,3,2 | 2,3,2,3,2,3,1,(2,3)^6,2 (length 20) | 1 9 22 29 32 36 35 28 20 13 8 4 1 |
| (3,3,18) | 23 | **22** | ideal mode (lengths 21, 22) | | length 22, shape D6·r·D15 | 1 9 22 29 32 36 35 28 20 13 8 4 1 |

Check of the failures: 32² = 1024 < 29·36 = 1044 for the stable Z. For (3,3,15): 36² = 1296 < 37·36 = 1332.
Control: for (3,3,12), all 1,348 K ≤ 2 insertion words of lengths 15 and 16 pass (old value m+5 = 17).

**New observation.** When m ≥ 13 and no label is 2, the first failure is v = D_6 · r · D_{m−3} (also D_7 r D_{m−4}, D_9 r D_{m−6}, …),
of length m+4, with u an alternating word in the long edge, ℓ(u,v) = 12. The failing
Z = 1,9,22,29,32,36,35,28,20,13,8,4,1 does not depend on m or on the two short labels. It is the no-2 analogue of
the stable 1,5,10,10,7,5,3,1 in the case with a 2. Corrected rule (rank-3 data, m ≤ 18): with a 2, the first
failure is at m+4; with no 2, it is at 15 for m = 7, at m+5 for 8 ≤ m ≤ 12, and at m+4 for m ≥ 13. The switch
between 12 and 13 was not explained in this pass.
Side check with a 2: (2,3,13) has its first failure at 17 and (2,3,16) at 20 (full runs, minimal failures). (2,5,13)
fails first at 17. All three are m+4, as predicted.

## LC side: what was tested, with no failure (all KL/R checks 0 bad)

Rank 3. Each entry gives the number of ideals and the lengths ℓ(v), where the old full-run bound is L; intervals are
counted per ideal, so ideals that overlap are counted more than once.
(4,5,6) 391 ideals, ℓ 15–26 (L=14), 2.7e9 intervals; (5,5,6) 440, 15–26, 2.7e9; (5,6,6) 452, 15–27, 2.9e9;
(6,6,6) 372, 16–24, 1.8e9; (3,6,6) 301, 17–24, 1.6e9; (3,3,6) 132, 22–26 (L=21), 1.2e9; (5,5,5) 353, 16–23, 1.9e9;
(3,3,5) 107, 23–26 (L=22), 1.2e9; (2,5,5) 73, 27–29 (L=26), 0.96e9; (3,5,6) 257, 18–24, 1.6e9;
(5,6,∞) 481, 14–25, 1.5e9; (6,6,∞) 491, 14–25, 1.6e9; (2,5,∞) 178, 23–28 (L=22), 1.1e9; (∞,∞,∞) 559, 14–26, 1.5e9.
(2,4,5): **not tested.** No ideal of length 34–37 finished within the 150 s slot. It stays at L = 33.

Rank 4 (all predicted LC by AG-D4+; no full run beyond the earlier D2 tests). Ideals at ℓ(v) = 14 up to the bound shown:
K4 with all labels 6: 605 ideals, up to 23, 2.3e9 intervals; K4 with all labels 5: 557, up to 22, 2.1e9;
K4 with m12 = m34 = 6 and the other labels 3: 372, up to 25, 1.6e9; K4 with m12 = 6 and the other labels 3: 275, up to 25, 1.3e9;
K4 mixed (m12=6, m13=m23=5, m14=m24=4, m34=3): 398, up to 24, 1.9e9;
a 6-edge {1,2} with both other nodes joined to both ends by ∞ (m34 = 2): 674, up to 26, 1.9e9;
path 4–5–4: 353, up to 26, 1.1e9; path 5–4–5: 348, up to 25, 1.1e9; path 5–5–5: 447, up to 25, 1.4e9;
star with three label-5 edges: 524, up to 25, 1.3e9.
Total on the LC side: about 4.0e10 interval tests in 8,400 ideals. Zero Z failures.

## Verdict

- AG-D4 classification (R1 "iff") and AG-D4+: **survived.** In the 150–300 s slots per group, the ideals reach
  ℓ(v) = 22–29 (rank 3) and 22–26 (rank 4). These lengths are 5–12 past the old full-run bounds, and every known
  failure for labels ≤ 18 appears by ℓ(v) ≤ 22.
- AG-D4 "Moreover" (first failing length m+5 when no label is 2 and m ≥ 8): **refuted for m ≥ 13.** The
  counterexamples are in the table above, with minimal failures from full runs for (3,3,13), (3,4,13), (3,3,14)
  and (3,3,15). The clause should read m+5 for 8 ≤ m ≤ 12 and m+4 for m ≥ 13. Alternatively, drop the length
  clause from the grade-1 statement.
- Gap left: (2,4,5) beyond length 33. Ideals of length 34 and more need more than 150 s each.
