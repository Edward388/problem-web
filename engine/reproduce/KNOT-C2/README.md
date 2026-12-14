# KNOT-C2: reproducing the computations

KNOT-C2: for every hyperbolic L-space knot K of genus g, the natural slope satisfies 2g − 1 ≤ |slope(K)| ≤ 4g.

The computation is the same run as KNOT-C1. Scripts, requirements (SnapPy, GPLv2+, called only; database_knotinfo)
and run commands are in [`../KNOT-C1`](../KNOT-C1/README.md). The KNOT-C2 part of the analysis is printed by
`python ../KNOT-C1/src/analyze_knots.py knots_c1c2.jsonl`. It reports the number of hyperbolic L-space knots, how
many have |slope| in [2g − 1, 4g], and the ones outside.

Range so far: the example 12n242 (genus 5, |slope| ≈ 18.215 ∈ [9, 20]). The run over all KnotInfo L-space knots was
still going when this folder was written. **Results pending** (`results/PENDING.md`).
