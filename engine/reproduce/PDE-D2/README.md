# PDE-D2: reproducing the computations

Candidate PDE-D2 sharpens the question of Castro–Enciso–Fernández (2026, §1.2). For the Córdoba–Córdoba–Fontelos
equation (gCLM with a = −1) with initial datum θ_0 = 1/(1+x²), it conjectures that the Hölder threshold is
γ* = 1 − 1/β_0 = 0.5414479(8). Here β_0 is the scaling exponent of the stable smooth self-similar profile.
This is a numerical statement only.

## What is computed

β_0 is computed by three methods:
1. `d2prof.py`: the log-grid profile solver on an asymmetric grid [−Ll, Lr], N = 1024–8192.
2. `rung.py` / `rung_run.py`: an independent smooth-class solver. It uses an exact closed-form leading part and is in
   `../PDE-N2/src`.
3. `dynres.py`: time evolution by dynamic rescaling from the datum θ_0 = 1/(1+x²) itself. It gives
   β_dyn(τ) → β_0 and the far-field log-slope (the Hölder exponent at the blow-up time).

`d2ana.py` compares these.

## Requirements

Python 3 with numpy. The solver module `ladder.py` is in `../PDE-N2/src`, so set
`export PYTHONPATH=../../PDE-N2/src` when running from `src/`.

## Run (cluster, not for a laptop)

```
cd src
export PYTHONPATH=../../PDE-N2/src
bash ../jobs/cluster_runs.sh profiles    # d2prof.py, a = -1 at N = 1024..8192 and 5 truncations; a = -2 .. -0.25
bash ../jobs/cluster_runs.sh dynamics    # dynres.py from theta_0 = 1/(1+x^2)
bash ../jobs/cluster_runs.sh rung        # independent solver
bash ../jobs/cluster_runs.sh analysis    # d2ana.py -> d2/ana2.txt
```

The two extra dynamics runs at a = −1 (N = 8192, and the window [−40, 140] to τ = 50) use the parameters in the
result file names. The original jobs used 8–32 CPUs and up to 80 GB.

## Range checked in our runs, and result

- Log grid: β_0(−1) = 2.18077766289985(5) for N = 1024, 2048, 4096, 8192 and truncations
  Ll ∈ {25, 30, 40}, Lr ∈ {55, 70, 90, 100, 110}. The value is stable to 12 digits for Ll ≥ 30.
- Independent solver: 2.1807776643 (N = 4096), a difference of 1.4e-9.
- Time evolution from θ_0: β_dyn → 2.1807776(6). The closest approach to the profile value is 2.6e-9 to 9e-9,
  depending on the run.
- Far-field slope: −0.45855 = −1/β_0.
- In all three: γ* = 1 − 1/β_0 = 0.5414479(8), agreeing to 8 significant digits. Castro–Enciso–Fernández prove
  2/5 ≤ γ* ≤ 2/3.

## Results (`results/`)

- `d2ana_output.txt`: output of `d2ana.py` (cluster run, 2026-12-13).
- `raw_d2_dyn.tar.gz`: the profile summaries `d2/prof_*.json` and the time series `dyn/dyn_*.jsonl`, about 60 KB.
  The snapshot arrays are not included, so `d2ana.py` needs a rerun of `dynres.py` for its slope part.
- `d2_check_summary.md`: research-note excerpt, copied unchanged.

## Licence

Own code (Apache-2.0, repository LICENSE); numpy is called, not included.
