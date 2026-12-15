# NR-W1p ("lines–planes–solids"): reproducing the computations

**Statement.** For a matroid M let W_i(M) be the number of flats of rank i (Whitney numbers of the second kind).
Let i* be the smallest index i such that some matroid has W_i² < W_{i−1}·W_{i+1}. Determine i*.
Conjecture (sharpening): W_3² ≥ W_2·W_4 for every matroid of rank ≥ 5, i.e. i* ≥ 4. By truncation it is enough to
prove it for simple matroids of rank 5. Companion (ultra form at index 3): for a simple rank-5 matroid on n elements,
W_2·W_4 / W_3² ≤ 3(n−3) / (4(n−2)), with equality only for the uniform matroid U_{5,n}.

Known (cited): i* ≥ 2 (Dukes, arXiv:math/0412251, Lemma 1.2); i* ≥ 3 if the claimed proof of points–lines–planes by
Dong–Liu–Mao (arXiv:2610.29893) holds; i* ≤ 73 (Divoux–Larson–Lowen–Wang, arXiv:2608.07342, Example 2.2). The q-lift
formula W_i(M′) = q^i W_i(M) + W_{i−1}(M) is Bonin–Qin 2001, Lemma 4 (= Divoux–Lowen–Wang, arXiv:2607.22515, Lemma 4.1).

## Files

- `src/NR-W1/whitney.py`: exact Whitney numbers of the second kind for Larson's family (duals of uniform matroids
  with parallel classes); `wfam.py`: projective and affine geometries, Dowling and uniform families.
- `src/NR-W1/qlift_attack.py`: iterated q-lifts keep a failure at a fixed index while the rank grows (this refutes the
  "lower half" weakening; `python3 qlift_attack.py 26 2 80`, under a second).
- `src/NR-W1/wcoth.py` + `wcheck.c`: the cluster search (Larson family, cothickenings of small matroids, the matroid
  database); job script `jobs/run_W1H.sbatch` (32 cores, under 3 hours).
- `src/W1A/`: rank-5 searches for a counterexample: `gfeval.c` / `gfsearch.c` (vector configurations over F_p),
  `pgsearch.c` (point sets in PG(4,p)), `graphic.c` (graphic matroids), `families.py`, `alg.py`, `dilworth.py`
  (explicit families), `verify.py` (independent pure-Python flat counter), `lars_small.py`.
  Example: `cc -O2 -o gfeval gfeval.c -lm && python3 families.py 1 | ./gfeval`.
- `results/W1H_SUMMARY.txt`: summary lines of the cluster run of 2026-12-14.

## Range checked (all counts exact integers)

- Larson's family with 4, 5, 6 parallel classes (class sizes summing to at most 80, 85, 78; every m): smallest failing
  index 73; no failure at all with 6 classes in this range.
- About 773,000 cothickenings of matroids on at most 7 elements (random and hill-climbing): smallest failing index 73.
- Every simple matroid on at most 9 elements (matroid_database) and its dual side: no failure at any index.
- Rank 5 (index 3): uniform U_{5,n} (n ≤ 64), paving matroids (proved), Larson family to rank 12, iterated q-lifts of
  1,334 seeds, line/plane/solid configurations (n ≤ 45), cones and pencils, Dowling geometries (n ≤ 60), partition
  lattices (n ≤ 200): the largest W_2·W_4 / W_3² at each n is the uniform value 3(n−3)/(4(n−2)) < 3/4.

## Lean statement and refutation-side search (2026-12-15)
- `lean/NRW1p.lean`: the conjecture with Mathlib's `Matroid.IsFlat`, `Matroid.eRk`, `Matroid.eRank` (statement with
  `sorry`; the non-vacuity lemma is proved). Elaborates in Lean 4.34, 4.35 and 4.36. `lean/nrw1p_gate.jsonl` is the
  prover input (header with the definition, theorem line).
- `results/W1A_SUMMARY.txt`: refutation-side search (sources in `src/W1A/`; `jobs/` style as `run_W1H.sbatch`):
  configurations over F_p, graphic matroids, explicit families; no counterexample, largest W_2·W_4/W_3² 0.738.
