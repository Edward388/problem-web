# KNOT-C1 (and KNOT-C2): reproducing the computations

KNOT-C1: there is a constant C such that every hyperbolic knot K satisfies |σ(K) + 2τ(K)| ≤ C·vol(K)·inj(K)^{−3}
and |σ(K) + s(K)| ≤ C·vol(K)·inj(K)^{−3}. Here σ is the signature, τ the Ozsváth–Szabó invariant, s the Rasmussen
invariant, vol the hyperbolic volume and inj the injectivity radius.
KNOT-C2 (same run; see `../KNOT-C2`): for every hyperbolic L-space knot of genus g, 2g − 1 ≤ |slope(K)| ≤ 4g, where
slope is the natural slope.

## What is computed

For every knot in KnotInfo (12,965 knots), `src/knots_c1c2.py` does the following:
- it reads σ, τ, s, the genus g and the L-space flag from KnotInfo;
- it builds the knot exterior in SnapPy from the PD code;
- if the exterior is hyperbolic, it records the volume, the injectivity radius (half the shortest geodesic length in
  the length spectrum) and the natural slope Re(λ/μ) from the cusp translations.

`src/knots_inc.py` is the resumable driver: one knot at a time, flushed, with a 120 s cap per knot.
`src/analyze_knots.py` fits C on the hyperbolic knots with at most 12 crossings and checks it on the 13-crossing
knots, which were left out of the fit. For KNOT-C2 it counts the hyperbolic L-space knots with |slope| inside and
outside [2g − 1, 4g]. The sign convention of the slope is fixed by 12n242 (g = 5, |slope| ≈ 18.2).

## Requirements

- Python 3.
- SnapPy (`pip install snappy`; GPLv2+). It is only imported and called; no SnapPy code is included here.
- database_knotinfo (`pip install database_knotinfo`; KnotInfo data by Livingston and Moore, cite KnotInfo).

The versions installed in the cluster environment were not recorded; any current release should work.

## Run (cluster)

```
sbatch jobs/knots.sbatch          # or: python src/knots_inc.py 16 results/knots_c1c2.jsonl
python src/analyze_knots.py results/knots_c1c2.jsonl
```

Runtime: hours on 16 cores. This is a cluster run; most of the time goes into the length spectrum of large knots.

## Results

**Pending.** The run over all KnotInfo knots was still going when this folder was written, so `results/` holds only
`PENDING.md`. Recorded so far: the example 12n242 (genus 5, |slope| ≈ 18.215 ∈ [9, 20]) for KNOT-C2.

## Licence

Own code (Apache-2.0, repository LICENSE). Third-party: SnapPy (GPLv2+) and database_knotinfo, called only.
