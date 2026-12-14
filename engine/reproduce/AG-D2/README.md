# AG-D2: reproducing the computations

Candidate AG-D2: for any Coxeter group W, Z_{u,v} is log-concave for every Bruhat interval of W iff it is so for
every rank-3 standard parabolic subgroup of W. The direction "only if" is automatic, so the test is to find groups
that contain a label 5 or 6, have every rank-3 parabolic log-concave, and then to search them for a failure.

The programs are in `../AG-D4/src` (`klzg.c`, `gen_mats.py`). See `../AG-D4/README.md`.

## Quick check (laptop, about 2 seconds)

```
sh run_small.sh
```

Two D2 test groups should show `MINFAIL none`: K4 with all labels 3 except m12 = 5 (ℓ ≤ 9), and the path [4,5,4]
(ℓ ≤ 12). The third run is H4, which contains the failing parabolic H3. It should fail, with the H3 interval:
u = [2,3], v = [2,1,2,3,1,2,1,2,3,2,1,2,1], Z = 1,3,5,9,13,14,14,12,8,5,3,1. Output we got:
`results/run_small_output.txt`.

## Cluster runs (not for a laptop)

1. From `../AG-D4`, run `bash jobs/cluster_runs.sh D2`. This covers the sets `gen_mats.py R3` and `gen_mats.py D2`
   (32 CPUs, 150 GB, element cap 100,000).
2. Run the rank-4 part of the refutation search: `sbatch ../AG-D4/attack/job_refutation.sbatch`, the entries `Q*`,
   `P*` and `S555` of `attack/plan.txt`.

Range checked in our runs: 12 groups of rank 4–5 with labels 5 and 6, built so that every rank-3 parabolic passes.
They gave about 5·10^8 intervals up to length 8–16. The refutation search added about 1.6·10^10 interval tests in
rank-4 lower ideals up to ℓ(v) = 22–26. These were K4 with all labels 5 or all 6, mixed labels, label-6 edges with
fully joined neighbours, label-5 paths and a star. There was no failure. Every failing group tested contains a failing
rank-3 parabolic. Tables: `results/d2_summary.md` (research-note excerpt, copied unchanged) and
`../AG-D4/results/attack_refutation_search.md`.

## Licence

Own code (Apache-2.0, repository LICENSE). No third-party code.
