# WKL-1: reproducing the computations

Candidate WKL-1 (the rank-3 boundary of log-concavity for Schubert polynomials S_v(q) = Σ_{y ≤ v} q^{ℓ(y)} P_{y,v}(q),
the intersection-cohomology Poincaré polynomials of Schubert varieties, equivalently graded ranks of indecomposable
Soergel modules). Rule: in W(a,b,c), every S_v is log-concave iff W ≠ H3, no label 2 occurs together with a finite
label ≥ 6, and every finite label is ≤ 8.

## Quick reproduction (laptop, under 10 seconds)

```
cd src
python3 failside.py 30    # no label 2: v = D_7 r D_{m-2} fails for m = 9..30 with the window 16, 21, 28 (66 groups)
python3 failside2.py 10   # with a label 2: first failure at length m + 4 for (2,3,m), (2,5,m), m = 6..10
```

Expected: `no-2 family m=9..30: exceptions []`; both lines of failside2 end in pairs (m, 4).
Python 3 and numpy. Words are 1-based node lists, left to right; W(a,b,c) has m12 = a, m13 = b, m23 = c, 0 = ∞.

## Holding side (cluster)

`jobs/run_WKL1x.sbatch` runs one line of `jobs/tasks_ext.txt` per array task:
`schub.py a b c K LMAX TL out LMIN shard nshards` tests every reduced word with at most K copies of the third
generator, lengths LMIN..LMAX, and prints `LEN <L> words <N> fails <F>` after finishing a length. Results:
`results/WKL1x_SUMMARY.txt`.

Code fault and fix (2026-12-16): `zideal.py` keyed group elements by their matrices in the geometric representation
rounded to 6 decimals. At length 18 with labels 7 and 8 an entry near a rounding boundary split one element into two,
and six shards stopped with StopIteration; those shards are missing from the summary, not counted as passes. The
version here looks an element up on both sides of a rounding boundary and stops with an error if any element is not
reached from the identity; it gives the same failure-side results. The six pieces were rerun with it (2026-12-17):
(7,7,7) and (8,8,8) are clean to length 18, all 11 shards each. Length 19 (24 shards each): `jobs/run_WKL1z.sbatch`
with `jobs/tasks_L19.txt`.

Result of the length-19 run (2026-12-17, job 32151930, 48 array tasks, all completed): (7,7,7) 27,506 words, (8,8,8)
37,970 words (every reduced word with at most four copies of the third generator), 0 failures. Every shard printed its
`LEN 19 ... fails 0` line; the range in the statement was raised only after all 48 shards had finished.
