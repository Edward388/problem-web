# AG-1G: reproducing the computations

Candidate AG-1G: if every label of the Coxeter group W lies in {2, 3, 4, ∞}, then Z_{u,v}(q) is log-concave for
every Bruhat interval [u,v]. This is the part of AG-D4+ in which no label ≥ 5 occurs.

The programs are in `../AG-D4/src` (`klzg.c`, `gen_mats.py`, `klaff.py`). See `../AG-D4/README.md` for what they do.

## Quick check (laptop, about 2 seconds)

```
sh run_small.sh
```

This runs affine B̃4 up to ℓ ≤ 12, the hyperbolic 4-cycle (3,3,3,4) up to ℓ ≤ 12 and the hyperbolic path [3,4,4] up
to ℓ ≤ 13. Expected for each: `KL/R identity check: 0 bad of 3000` and `MINFAIL none`. Output we got:
`results/run_small_output.txt`.

## Cluster runs (not for a laptop)

From `../AG-D4`, run `bash jobs/cluster_runs.sh REV`. This builds the "reverse test" set of `gen_mats.py REV`
(32 CPUs, 150 GB, element cap 60,000). The rank-3 groups with these labels are part of `R3ALL`, and the affine rank-3/4
groups come from `python3 src/klaff.py NAME BOUND`.

Range checked in our runs: about 3.5·10^9 intervals in about 45 groups of rank ≥ 4. They are finite up to E8 (truncated),
affine Ã, B̃, C̃, D̃ for n = 4–6, Ẽ6, F̃4, hyperbolic paths, cycles and K4, and 12 random matrices. Each group
was checked up to its length bound, between 7 and 25. All rank-3 groups with these labels were checked as well. There
was no failure, and every run passed the KL/R identity check.
Per-group table: `results/reverse_test_summary.md` (research-note excerpt, copied unchanged).

## Licence

Own code (Apache-2.0, repository LICENSE). No third-party code.
