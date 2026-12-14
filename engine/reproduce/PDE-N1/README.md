# PDE-N1: reproducing the computations

Candidate PDE-N1: fix a < 0 in the gCLM family (CCF at a = −1). The self-similar profiles with one stagnation point
form one curve β ↦ P_{a,β}, along which the exponent map k_a(β) oscillates about 1 with infinitely many crossings
β_0(a) > β_1(a) > …. The smooth profiles are exactly the P_{a,β_n}, all of vanishing order 1, and P_{a,β_n} has exactly
n unstable modes.

The solver, the scripts and the raw data are shared with PDE-N2 and live in `../PDE-N2` (see its README for
requirements: Python 3 and numpy). This folder holds only this candidate's summary.

## Run (cluster, not for a laptop)

```
cd ../PDE-N2/src
bash ../jobs/cluster_runs.sh betacont     # crossings at a = -0.5, -1, -1.5 (N = 6144, 8192)
bash ../jobs/cluster_runs.sh attack       # bc.py + specrun.py: extrema, refined crossings, spectra (N = 4096, 6144)
python3 summarize.py bcont/*.jsonl out/bc_*.jsonl out/spec_*.jsonl
```

## Range checked in our runs, and result

- a = −1 (CCF): the first two crossings are β_0 = 2.1807776629 and β_1 = 1.6057337012. They reproduce the known CCF
  exponents λ_0 = 1.18078 (to 1e-10) and λ_1 = 0.60573 (to 4e-6) of arXiv:2201.06780. Both agree at N = 4096 and 6144.
- Second crossings also at a = −0.5 (β_1 = 1.0867902) and a = −1.5 (β_1 = 2.1261621).
- Direct spectra: P_0 has 0 unstable modes and P_1 has exactly 1 at a = −0.5, −1, −1.5 (λ = 0.374, 0.365, 0.350).
  The count is the same under both sponge settings.
- Unresolved warnings, not counterexamples:
  - W1, a = −1: a possible extra pair of extrema of k near β ≈ 1.50. The tails there are 5–10%, which needs
    N ≳ 20000.
  - W2, a = −1.5: a shallow maximum of k ≈ 1.00 near β ≈ 1.94 gives two near-coincident crossings that are not
    converged.
- Rungs 2 and 3 at a = −1.5 have spectra that are not converged, so they are not evidence.

Data: `results/summary.txt`, which repeats the lines of `../PDE-N2/results/summary_kmax_crossings_spectra.txt` for
this candidate. Raw files: `../PDE-N2/results/raw_*.tar.gz`. Notes:
`../PDE-N2/results/attack_refutation_search.md`.

## Licence

Own code (Apache-2.0, repository LICENSE); numpy is called, not included.
