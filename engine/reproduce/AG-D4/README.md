# AG-D4: reproducing the computations

Candidate AG-D4 (rank-3 classification of log-concavity of Z_{u,v}), together with its all-rank form AG-D4+.
The folders `../AG-1G`, `../AG-D2` and `../AG-C1` hold the runs for the companion candidates. They use the programs here (AG-C1 has two more of its own).

Z_{u,v}(q) = Σ_{u ≤ y ≤ v} q^{ℓ(y)−ℓ(u)} P_{y,v}(q), where P_{y,v} is a Kazhdan–Lusztig polynomial. The rule R1 says that
W(a,b,c) has log-concave Z on every Bruhat interval iff (i) every finite label is ≤ 6, (ii) a label 6 occurs only
when no label is 2, and (iii) W ≠ H3 = W(2,3,5).

## Quick reproduction (laptop, about 4 seconds)

```
sh reproduce_ag_d4.sh
```

Requirements: a C compiler (`cc`/`gcc`/`clang`; tested with Apple clang on macOS and gcc on Linux) and Python 3
(tested with 3.13; standard library only). No third-party packages.

What it runs (the output we got is in `results/reproduce_output.txt`):

| step | what | expected output |
|---|---|---|
| (a) | `klzg` on all 120 elements of H3 = W(2,3,5), and again up to ℓ(v) ≤ 13 | 42 failing intervals (2 with ℓ(v) ≤ 13). The minimal failure is u = s1 s3, v = s2 s1 s3 s2 s1 s3 s2 s1 s3 s2 s1 s3 s2 (ℓ(v) = 13), Z = 1,3,5,9,13,14,14,12,8,5,3,1, first failing index i = 2: 5² = 25 < 3·9 = 27 |
| (b) | Kazhdan–Lusztig / R-polynomial identity Σ_y R_{x,y} P_{y,w} = q^{ℓ(w)−ℓ(x)} P_{x,w}(q^{−1}) on 3000 random pairs, printed by every run | `KL/R identity check: 0 bad of 3000` in every run |
| (c) | rule check at small lengths: (2,3,7), (3,3,7), affine G2 = (2,3,6) (predicted to fail); (2,4,5), (3,6,6), (2,5,5) (predicted to pass); (3,3,13) in lower-ideal mode | first failures at ℓ(v) = 11, 15, 10 as predicted. No failure for (2,4,5) up to ℓ 16, (3,6,6) up to ℓ 13, (2,5,5) up to ℓ 16. (3,3,13) fails at ℓ(v) = 17 = m+4 with Z = 1,9,22,29,32,36,35,28,20,13,8,4,1 (32² < 29·36) |
| (d) | exact checker `src/exact_check.py`: integers only, no floating point, independent of klzg.c | F1(7) in W(2,3,7): Z = 1,5,10,10,7,5,3,1, which fails at i = 4 (49 < 50); F1(6) in W(2,3,6): Z = 1,4,9,10,7,5,3,1; H3: the same Z as in (a) |

Words are left-to-right products of simple reflections, written with 1-based labels. The Coxeter matrix is given
as rows separated by `/` and entries by `,`, with 0 = ∞. For the triangle (a,b,c) we use m12 = a, m13 = b, m23 = c.

## Programs (`src/`)

- `klzg.c`: builds a Coxeter group from any Coxeter matrix, truncated at length ≤ BOUND (or the lower ideal
  [e,v] with env `IDEAL=word`). It computes all KL polynomials and R̃-polynomials and runs the KL/R identity check.
  It then tests log-concavity of Z on every interval and prints `MINFAIL` (the failure with the smallest ℓ(v)).
  Usage: `klzg NAME MATRIX BOUND [seed] [element cap]`. Compile with `-fopenmp` for threads.
  Elements are vectors w·ρ in floating point, keyed by rounding to 1e-5. If two elements get the same rounded key,
  the run is wrong, and the identity check is there to catch that. Runs that failed it (the affine (2,2,∞), (2,3,6),
  (2,4,4), (3,3,3) and (9,11,∞) at their long bounds; `results/identity_checks.txt`) were discarded. They were
  replaced by `klaff.py` (exact BFS in the Tits representation, independent Python) or by the insertion search.
- `rule.py`: rule R1, its first-failure lengths, and a reader for klzg output (`rule.py report a b c < out`).
- `exact_check.py`, `kl2.py`, `klideal.py`: the exact checker. An element is its lexicographically minimal reduced
  word, so the checker uses braid moves only and has no vectors and no hashing. It builds the lower ideal [e,v] by
  deleting letters and computes KL polynomials by the standard recursion.
  `f1.py` (F1(m), m in a range), `f2s.py` (F2(m)) and `f3.py` (the 21 triangles of F3) are the family drivers used
  for the failure side.
- `gen_mats.py`: Coxeter matrices for the runs: `R3ALL` (365 triangles, sharded), `R3B`, `R3`, `D2`, `REV`.
- `d4ins.py`, `dihins.py`: targeted "dihedral insertion" search (lower ideals of long dihedral words with the third
  generator inserted).
- `summ3.sh`, `d4table.py`, `d4final.py`: summaries and the final rank-3 table.
- `klaff.py`: independent Python code (numpy) for affine and other groups, used for the affine triangles.

`attack/` holds the refutation search of 2026-12-13/14. It contains `klzga.c` (klzg.c with long-double vectors and
a guard on coordinate size), `att.py` (driver), the word lists (`words.tar.gz`), and two Slurm job files.

## Cluster runs (not for a laptop)

The full evidence is in `jobs/cluster_runs.sh` (Slurm; 16–32 CPUs, up to 150 GB, about a day for the rank-3 sweep).

| run | command | range checked in our runs | result file |
|---|---|---|---|
| all rank-3 triangles | `bash jobs/cluster_runs.sh R3ALL`, then `sh src/summ3.sh R3ALL out` | all 365 triangles with labels in {2,…,12,∞}, plus (2,3,20). Every interval with ℓ(v) ≤ L, where L is 13–33 depending on the group (about 1.2·10^10 intervals). 56 groups log-concave, 309 not, exactly as R1 says | `results/fullruns_summary.txt`, `results/d4_table.md` |
| targeted insertion search | `bash jobs/cluster_runs.sh D4INS '…'` | 336 triangles with a label ≥ 5 (about 2.6·10^6 lower ideals) | `results/targeted_results.txt` |
| refutation search (LC side, rank 3 and 4) | `sbatch attack/job_refutation.sbatch` | about 4.0·10^10 interval tests in 8,400 lower ideals [e,v]. Examples: (4,5,6), (5,5,6), (5,6,6) up to ℓ(v) = 26–27; (6,6,6) up to 24; (5,5,5) up to 23; (2,5,5) up to 29; rank-4 K4/paths/stars up to 22–26. No failure | `results/attack_refutation_search.md` |
| first-failure length for m ≥ 13 | `sbatch attack/job_firstfailure.sbatch` | (3,3,13), (3,4,13), (3,3,14), (3,3,15): full runs; others in ideal mode | same file |
| exact failure side | `python3 src/f1.py F1 6 80`, `python3 src/f2s.py 8 60`, `python3 src/f3.py` | F1(m) fails for 6 ≤ m ≤ 80 and F2(m) for 8 ≤ m ≤ 60; all 21 F3 triangles and H3 fail. Seconds per m on one core; the whole range takes long enough that it was run on the cluster | `results/exact_failure_side.md` |

Recorded results (cluster): every run used passed the identity check (0 bad of 3000). The first-failure length
clause "m+5 without a label 2" was refuted for m ≥ 13: the true value there is m+4. That clause was dropped from the
statement. The classification itself was not refuted.

## Results (`results/`)

- `reproduce_output.txt`: output of `reproduce_ag_d4.sh` (Mac run, 2026-12-14).
- `d4_table.md`, `fullruns_summary.txt`, `targeted_results.txt`, `identity_checks.txt`: the rank-3 sweep.
- `attack_refutation_search.md`, `exact_failure_side.md`: research notes of the two attack agents, copied unchanged.
  Paths there such as `~/a6eng_py/...` are the cluster folders of the original runs, and the "scratchpad" scripts
  are the ones now in `src/`.

## Licence and third-party code

All code here is this project's own and is covered by the repository LICENSE. No third-party code is included or
called; the C programs need only the C standard library and libm, and the Python scripts need only the standard library
(`klaff.py` needs numpy).
