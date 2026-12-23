# Reproducing the engine's computations

One folder per candidate on the /conjectures page. Each folder has the scripts, a README (what it computes,
requirements, exact run commands, expected output, the range checked in our runs, and which runs need a cluster)
and a `results/` folder with summaries. Raw multi-GB output is not included.

| candidate | folder | laptop run (seconds) | cluster runs |
|---|---|---|---|
| AG-D4 (with AG-D4+) | [`AG-D4`](AG-D4) | `sh reproduce_ag_d4.sh`: H3 counterexample, KL/R identity check, rule check on small triangles, exact checker | rank-3 sweep, targeted ideals, refutation search |
| AG-1G | [`AG-1G`](AG-1G) | `sh run_small.sh` | reverse test (rank 4–8) |
| AG-D2 | [`AG-D2`](AG-D2) | `sh run_small.sh` | D2 test groups, rank-4 refutation search |
| AG-C1 | [`AG-C1`](AG-C1) | `sh reproduce_ag_c1.sh`: S5, S6, B4, D4, F4 and a two-code cross-check | S7, S8, B5, D5, D6, E6/B6 samples, Gaetz's S14 interval |
| PDE-N2 (shared gCLM solver) | [`PDE-N2`](PDE-N2) | `cd src && python3 test_clm.py 8192` (operator checks only) | all profile and spectrum computations |
| PDE-N1 | [`PDE-N1`](PDE-N1) | none | uses `PDE-N2` |
| PDE-D1 | [`PDE-D1`](PDE-D1) | none | uses `PDE-N2` |
| PDE-D2 | [`PDE-D2`](PDE-D2) | none | profiles, time evolution, independent solver |
| KNOT-C1 | [`KNOT-C1`](KNOT-C1) | none | all KnotInfo knots via SnapPy (results pending) |
| KNOT-C2 | [`KNOT-C2`](KNOT-C2) | none | same run as KNOT-C1 (results pending) |
| R7 (result: fractional NLS normal-form order) | [`R7`](R7) | `python3 sr_cert.py` (certified zeros), `python3 nf6_bracket.py`, `python3 nf6_zeros.py` | none |
| CQ-FROB-2 | [`CQ-FROB-2`](CQ-FROB-2) | `cd src && python3 m1_analyse.py ../results/m1` and the other analyses (stored outputs) | supersingular primes to 20000 for 300 End = Z curves and 227 controls; Picard family to 601 |

All code in these folders is this project's own and is covered by the repository LICENSE (Apache-2.0). Third-party
libraries are only called, never included: numpy and scipy (PDE), mpmath (R7), SnapPy (GPLv2+) and database_knotinfo (knots).
Each README lists them. Data taken from databases (the LMFDB curve lists in `CQ-FROB-2/src`) are included with their source and retrieval date.
