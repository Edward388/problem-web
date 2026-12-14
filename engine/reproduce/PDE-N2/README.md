# PDE-N2 (with the shared gCLM solver): reproducing the computations

Candidate PDE-N2 concerns the generalised Constantin–Lax–Majda family ω_t + a·u·ω_x = u_x·ω, u_x = Hω, and says
that a = 0 separates two blow-up mechanisms. For a > 0 the exponent map k_a(β) along the continuum of self-similar
profiles is monotone and unbounded. For a < 0 it is bounded, with sup k_a = k_max(a) < 2, and it oscillates.
Moreover k_max(a) → 2 as a → 0−.

This folder also holds the solver used by `../PDE-N1`, `../PDE-D1` and `../PDE-D2`.

## What is computed

- Self-similar profiles W of ω = (T−t)^{−1} W(x/(T−t)^β), from the profile equation (βX + aU) W' = (HW − 1) W.
  We work in the log variable X = e^ξ. There the Hilbert transform of an odd function is a convolution, so all
  operators are spectral. Newton iteration uses exact Jacobian matrices, with continuation in a, in β, and by
  pseudo-arclength in (β, k).
- Along the one-parameter continuum through the stable profile P_0(a): the local exponent
  k = (U1 − 1)/(β + a·U1), its extrema (k_max), and the crossings k = 1 (smooth profiles).
- The linearised spectrum at the crossings, in dynamic-rescaling variables with two sponge settings. A count is
  accepted only if both settings agree.

## Requirements

Python 3 with numpy. We used numpy 2.5.2 on the Mac checks and numpy in a Python 3 virtual environment on the
cluster. `analyze.py`, `k1b.py` and `kmax1.py` also need scipy (1.18.1 here). There is no third-party code beyond
numpy and scipy (BSD licences); they are called, not included.

## Quick checks (laptop, under a second)

```
cd src && python3 test_clm.py 2048 && python3 test_clm.py 8192 && python3 test_h3.py
```

These test the operators against the exact CLM (a = 0) family W = −2r sin φ/(1 + 2r cos φ + r²), r = X^{1/β},
φ = π/(2β), and against an odd analytic pair of vanishing order 3. Expected output: Hilbert-transform error and
residual at the 1e-15 to 1e-12 level for β = 1, 2, 3.5. For β = 0.6 the same level needs N = 8192 (at N = 2048 it is
2e-4), and k = 1/β. Output we got: `results/validation_output.txt`.

## Cluster runs (not for a laptop)

Dense Newton and eigenvalue problems at N = 4096–8192 need 40–110 GB and hours of CPU. Commands are in
`jobs/cluster_runs.sh` (`kcurve`, `betacont`, `hires`, `attack`). Run them from `src/`, then
`python3 summarize.py bcont/*.jsonl hires/arc_*.jsonl out/bc_*.jsonl out/spec_*.jsonl`.

| quantity | script and run | our result | check |
|---|---|---|---|
| k_max(a), a < 0 | `betacont.py` (a = −0.5, −1, −1.5; N = 6144, 8192), `hires.py arc` (a = −0.25), `bc.py` (a = −0.1, −0.05; N = 4096, 6144) | 1.15870, 1.197398, 1.28423, 1.39237, 1.55195, 1.66686 at a = −1.5, −1, −0.5, −0.25, −0.1, −0.05 | the a = −1 value agrees between N = 6144 and 8192 to 3e-13. The a = −0.1 value is identical at N = 4096 and 6144. The a = −0.05 value has N = 4096 only |
| monotone k for a > 0 | `hires.py arc` (a = 0.1, 0.2, 0.25; N = 3072, 4096), `bc.py` (a = 0.05, 0.5) | k increasing at every computed point. On the reliable part (rule below) it reaches 2.02 (a = 0.1), 2.50 (a = 0.2), 2.73 (a = 0.25), 2.28 (a = 0.05) and 1.57 (a = 0.5). The last computed points reach 2.09, 2.65, 2.88 and, for a = 0.5, 2.43 (unresolved) | past β < 0 the analyticity strip collapses, so "unbounded" cannot be tested |
| a = 0 exact | `hires.py arc 0.0` | k = 1/β on (1/2, ∞) | exact formula |
| dβ_0/da at a = 0 | `kcurve.py` (β_0(a), a = −1.5:0.05:1.0, N = 1024 and 2048) | −1.2277 (finite difference) vs 4 ln 2 − 4 = −1.2274113 | closed form: `results/first_order_theory.md` |
| CCF (a = −1) crossings | `bc.py` / `betacont.py` | β_0 = 2.1807776629, β_1 = 1.6057337012 | the known exponents λ = β − 1 = 1.18078, 0.60573 (Wang–Lai–Gómez-Serrano–Buckmaster, arXiv:2201.06780) |
| spectra | `specrun.py` (a = −0.5, −1, −1.5; N = 4096, 6144) | P_0: 0 unstable modes; P_1: 1 mode (λ = 0.374, 0.365, 0.350) | both sponges agree |

Reliability rule throughout: a point counts only if both far-field tails are below 1e-6 and the residual is below
1e-10. A value counts as evidence only when two resolutions agree.

## Results (`results/`)

- `summary_kmax_crossings_spectra.txt`: output of `summarize.py` on the raw files below. This run was on the Mac;
  it only reads files.
- `raw_continuation.tar.gz` (betacont, hires arcs, kcurve `out/k_a*.jsonl`, arcout) and `raw_attack_bc_spec.tar.gz`
  (`bc.py`, `specrun.py`): raw JSON lines, about 350 KB. The saved profile arrays (.npy) are not included.
- `validation_output.txt`: the quick checks above.
- `evidence_tables.md`, `attack_refutation_search.md`, `first_order_theory.md`: research-note excerpts, copied unchanged.

## Programs (`src/`)

`ladder.py` (grid, operators, Newton), `strip.py`, `arc.py` (pseudo-arclength), `betacont.py`, `hires.py`,
`kcurve.py`, `common.py` and `bc.py` (β-continuation with extrema and refined crossings), `spec.py` and
`specrun.py` (linearised spectrum), `rung.py`, `rung_run.py` and `cgamma.py` (independent smooth-class solver),
`analyze.py`, `inspect_prof.py`, `k1b.py` and `kmax1.py` (first-order theory near a = 0), `summarize.py`,
`test_clm.py` and `test_h3.py`.

## Licence

Own code, covered by the repository LICENSE (Apache-2.0).
