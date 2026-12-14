<!-- Excerpt from the Conjecture Engine research notes (window 6, attack/PDE_counterexample.md), copied unchanged. Paths like ~/a6eng_py/... are the cluster working folders of the original runs; scratchpad paths are the original local copies. The scripts named here are in engine/reproduce/PDE-N2/src (PDE-D2/src for d2prof.py, dynres.py, d2ana.py). -->

# Agent attack on PDE-N1, N2, N4, D1: numerical refutation attempt (2026-12-13/14)

Window 6, one of 4 attack agents. The task was to refute the candidates numerically, in about 2 hours. Nothing here is
a proof. The candidates are questions; this file records how they stood up to a refutation attempt.

**Result: no counterexample and no structural break at converged resolution.** Every resolved number agrees with
N1, N2, N4 and D1. There are two unresolved warnings (W1, W2 below): places where the computation loses resolution
before it can decide.

## Setup

- Kamiak job a6_attP1 (32119995, 32 CPUs, numpy).
- Scripts are kept outside the repository in Kamiak ~/a6eng_py/pde_attP/:
  - `bc.py`: β-continuation of the Hölder continuum. This is mode A of the existing `betacont.py`. It also records
    the k-extrema, the k = 1 crossings (refined by secant), the tails at each end, and the analyticity strip.
  - `spec.py`, `specrun.py`: the linearised spectrum, described next.
  - `common.py`: uses `ladder.py` unchanged.
- Raw output: Kamiak ~/a6eng_py/pde_attP/out/*.jsonl.
- Reliability rule: a point counts only if its tails are below 1e-6 and two resolutions agree.

### The linearised spectrum (new, for N4)

This is computed directly as an exact dense matrix in dynamic-rescaling variables:

  Ω_τ = −c_w Ω + (c_l − aV)Ω_ξ + (HΩ)Ω,

with two normalisations:
- the slope is fixed: c_w − c_l = (1−a)U1;
- ∫Ω dξ is fixed.

These two normalisations remove the time-translation and scaling modes. The eigenvalues come from `numpy.eig` on the
log grid.

Two sponge layers are needed:
- **Left inflow sponge.** Without it, the periodic log grid produces a spurious band of essential spectrum at
  Re λ ≈ ν = β + aU1 > 0. This band comes from wrap-around at X → 0; its position depends on the domain, and it was
  checked and discarded.
- **Right outflow sponge.**

An eigenvalue counts as genuine only if it is the same, to 1e-4, under two sponge settings (A, w) = (4, 10) and
(10, 15). One exact 0 eigenvalue always appears. It comes from the conserved normalisation, and it is excluded from
the count.

## Results by candidate

### N4 / N1(iii): index of the rungs

Computed with N = 4096 on the grid [−30, 40]. Counts are of genuine eigenvalues with Re λ > 0, both sponges agreeing.

| a | rung | β_n | unstable eigenvalues | extrema of k in (β_n, β_0) |
|---|---|---|---|---|
| −0.5 | P0 | 1.59771126 | 0 | 0 |
| −0.5 | P1 | 1.08679021 | 1: λ = 0.3740 (real) | 1 (max at 1.2327) |
| −1.0 | P0 | 2.18077766 | 0 | 0 |
| −1.0 | P1 | 1.60573370 | 1: λ = 0.3652 (real) | 1 (max at 1.8258) |
| −1.5 | P0 | 2.75865108 | 0 | 0 |
| −1.5 | P1 | 2.12616215 | 1: λ = 0.3502 (real) | 1 (max at 2.3987) |

Index = number of extrema of k at every resolved rung. This is the first direct spectral check of the index; before,
the a = −1 P1 count was taken from arXiv:2509.14185, and the a = −0.5 and −1.5 counts were not known. The unstable
eigenvalue of P1 varies smoothly with a (0.374, 0.365, 0.350). At N = 1024 the a = −1 value was 0.3653.

Rungs 2 and 3 at a = −1.5 were also computed. Their spectra are not converged (hundreds of sponge-dependent positive
eigenvalues, profile tails 2–5%), so they are not evidence either way.

### D1: rungs born at the delta end

β_1(a), the second crossing:

| a | β_1(a) | resolution check |
|---|---|---|
| −1.5 | 2.1261621 | N = 4096 and 6144 agree |
| −1.0 | 1.6057337 | N = 4096 and 6144 agree |
| −0.5 | 1.0867902 | N = 4096 |
| −0.25 | 0.8287311 | **new**; N = 4096 and 6144 agree to 1e-7; tail 1e-5 at 6144; profile peak −10.5; strip 0.042 |
| −0.1 | below 0.6646 | not reached; at N = 6144, k = 1.38 is still falling at β = 0.6646, peak −14 |

β_1(a) − 1/2 = 1.106, 0.587, 0.329 at a = −1, −0.5, −0.25. This is roughly 1.3|a|. That predicts about 0.63 at
a = −0.1, which fits the bound. So the trend agrees with β_1 → 1/2 and no break was found.

The profile at the crossing concentrates as a → 0−: the peak goes 1.59 (a = −1), 3.7 (a = −0.5), 10.5 (a = −0.25).
This agrees with birth at the singular point.

### N2: a = 0 separates the ladder kinds

- k_max(a) at the two new points:
  - a = −0.1: 1.55195 at β = 0.6988 (N = 4096 and 6144 identical);
  - a = −0.05: 1.66686 at β = 0.6151 (N = 4096).
- Full sequence of 2 − k_max: 0.842, 0.803, 0.716, 0.608, 0.448, 0.333 at a = −1.5, −1, −0.5, −0.25, −0.1, −0.05.
  It is monotone and consistent with k_max → 2.
- a > 0: k(β) is strictly monotone increasing on every computed point.
  - a = 0.5: reliable down to β = −0.177 (k = 1.598). The run goes on monotonically to k = 2.43 at β = −0.908, but
    unresolved there (strip 0.012).
  - a = 0.05: monotone on the part computed so far (k = 1.206 at β = 0.770; the run was still going).
- "Unbounded" for a > 0 cannot be tested with this method. Once β < 0, the coefficient βX + aU has an interior
  sonic zero and the analyticity strip collapses (a = 0.5: strip 0.97 at β = 0.03, 0.25 at β = −0.09, 0.06 at
  β = −0.18).

### N1(i), (ii): one β-parametrised curve, crossings

- β is monotone along every resolved arc: no fold in β was found.
- The mode-A "stops" (a = −0.5 at β = 1.0135, a = −0.05 at 0.5961, a = −0.1 at 0.6644 with N = 4096) all happen
  after tails exceed 1e-4. N = 6144 moves them, so they are resolution failures, not folds.

## Unresolved warnings (not breaks)

**W1. a = −1, between β_1 and β_2.**
- The k-minimum at β = 1.5308 (k = 0.92582) is resolved at N = 4096 and 6144. This is the minimum N4 predicts in
  (1.4713, 1.546).
- Below it, both resolutions show a further local maximum of k: at β = 1.511 (k = 0.930, N = 4096) and at β = 1.496
  (k = 0.950, N = 6144). Tails there are 5–10%, so it is not converged.
- If a max/min pair below k = 1 were real before β_2 = 1.4713, N4 would predict index 3 for Wang's λ_2 profile, and
  N4 would break if that profile has index 2. Settling this needs N ≳ 20000 or an adaptive grid (strip about 0.025).

**W2. a = −1.5, extra k-maximum near 1.0.**
- A k-maximum barely above 1 (k = 1.0016 at N = 4096, k = 1.0081 at N = 6144, β ≈ 1.934–1.944) gives two
  near-coincident crossings: β_2 = 1.9500 / 1.9533 and β_3 = 1.9332 / 1.9168. These are not converged (tails 2–5%).
- If it is real, the crossings come in a close pair produced by a shallow maximum. That is consistent with N1 and
  N4, but the spacing does not look like a geometric ladder.
- If at higher resolution the maximum stays below 1, then the third rung at a = −1.5 is missing, which would break
  N1(ii) at a = −1.5. Same resolution need as W1.

## Not done

- a = −3 and −5 (N1 for a < −1.5): the a-continuation seed (N = 1024, symmetric L = 60) failed at a = −2.07. This
  needs a seed on a longer right domain; not rerun because of the time limit.
- Spectra along non-smooth members of the continuum: the slope normalisation is undefined there (k ≠ 1). So N4's
  "index changes at extrema" can only be tested at the rungs unless the statement fixes a weighted space, as the
  barrier marks already say.

agent attack: 1 agent, about 2 hours, numerical refutation of N1/N2/N4/D1 failed at converged resolution; two
unresolved warnings W1, W2.
