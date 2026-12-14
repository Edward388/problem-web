# PDE-D1: reproducing the computations

Candidate PDE-D1: in the gCLM family with a < 0, each crossing β_n(a) of PDE-N1 tends to the singular end β = 1/2 as
a → 0−. In other words, the ladder of smooth profiles is born at the delta profile of the CLM point.

The solver, the scripts and the raw data are shared with PDE-N2 and live in `../PDE-N2` (Python 3 and numpy).

## Run (cluster, not for a laptop)

```
cd ../PDE-N2/src
bash ../jobs/cluster_runs.sh attack      # includes bc.py at a = -0.25 (N = 4096, 6144), -0.1, -0.05
bash ../jobs/cluster_runs.sh betacont    # a = -0.5, -1, -1.5
python3 summarize.py bcont/*.jsonl out/bc_*.jsonl
```

## Range checked in our runs, and result

| a | β_1(a) | β_1(a) − 1/2 | profile peak at the crossing | resolution |
|---|---|---|---|---|
| −1.5 | 2.1261621 | 1.626 | | N = 4096 and 6144 agree |
| −1.0 | 1.6057337 | 1.106 | 1.6 | N = 4096 and 6144 agree |
| −0.5 | 1.0867902 | 0.587 | 3.7 | N = 4096 (bc.py) and 6144 (betacont.py) agree |
| −0.25 | 0.8287311 | 0.329 | 10.5 | N = 4096 and 6144 agree to 1e-7. The tail at the crossing is 1.1e-5, above the 1e-6 rule, so this value is marked "not resolved" in `summary.txt` |
| −0.1 | not reached (below 0.6646) | | 14 | k = 1.38 still falling at β = 0.6646 (N = 6144) |

β_1(a) − 1/2 is roughly 1.3|a|. The proof-attack note (`../PDE-N2/results/first_order_theory.md`, §3) records the
caveat: a quadratic fit to the three rungs at a = −0.5, −1, −1.5 alone extrapolates to about 0.57. The a = −0.25 point
was computed after that note.

Data: `results/summary.txt` (the lines of the shared summary that concern β_1). Raw files: `../PDE-N2/results/`.

## Licence

Own code (Apache-2.0, repository LICENSE); numpy is called, not included.
