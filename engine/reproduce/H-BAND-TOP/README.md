# H-BAND-TOP': reproduce

Question: which of the 17 plane-group types force the top of the lowest Bloch band of every scalar periodic elliptic operator
H = rho^{-1}(-div(a grad) + V) onto the symmetry set S_G of the Brillouin zone? Hardest open case: p6mm.
The square mirror case (p2mm, p4mm) is Result R65 (engine/results/R65.md). Everything here is numerical evidence, two codes per
computation, not interval-validated.

Requirements: Python 3 with numpy, scipy, mpmath. `python3 -I` ignores user site-packages; if these are installed with
`pip --user`, run the same commands without `-I`. Every script takes the code folder as its first argument where needed.

## Laptop runs (seconds each)
```
cd step3/code
python3 -I sanity.py .                                   # free case, D4 / D6 invariance, periodicity, code A vs code B
python3 -I count3.py ../out                              # three-way counts of the first pass (reproduces out/COUNTS.txt)
python3 -I judge_k.py ../out_recheck ../out_recheck/units.tsv   # recheck verdicts with the committed validity filter (reproduces out_recheck/JUDGE.txt)
python3 -I kverify.py . ../out/und5.jsonl 2 B 36         # one recheck unit: extreme-contrast medium 2 (p6mm), finite differences N = 36
python3 -I kron.py . p6 1 2 out_kron.jsonl              # static planar networks, exact Kron reduction, codes A and B (2 networks)
cd ../../step2/code
python3 -I u0_discrete.py                                # non-planar p4mm discrete example (interior maximum 8.02479 > 5.46152 on S_G)
python3 -I u2_verify.py .                                # non-planar p6mm discrete example (interior maximum 14.32923 > 12.41681 on S_G)
cd ../../adviser_code
python3 -I pmm_corner.py 1                               # numerical sanity check for the p2mm / p4mm case (not a proof)
```

## Longer runs (minutes to hours; the large recheck units were run on a cluster)
```
cd step3/code
python3 -I verify.py . ../out/vset.jsonl 26 A 12 60      # one medium, plane waves at cutoff 12 (code B: 'B 72' for p6mm, 'B 80' for p4mm)
python3 -I screen.py . p6 R rand 1 20 my_screen.jsonl    # screening, families W, S, R, P; mode enum / rand / nm
python3 -I nearmiss.py . ../out/nm_all.jsonl 4 B 80      # the 0.1% symmetry-broken p4mm near miss (excluded from the counts)
python3 -I ksym.py . ../out/base_nm3.jsonl CMM 1e-2 B 80 # symmetry-breaking test p4mm -> cmm / pmm / p2 (families base, CMM, PMM, P2)
# every recheck unit: one line of ../out_recheck/units.tsv (name, command); optional checkpoint file in env A6_UNIT_CKPT
cd ../../step2/code
python3 -I fineA.py . p6 10,11 '[[1,1]]' 0 30 cache      # fine-grid static network, code A (code B: fineB.py with a fineA output line)
```

## Range checked in our runs
- p6mm planar continua: 25 media from about 3,600 screened draws (wire contrast up to 300, half-width down to 0.02, V0 up to 400,
  coefficient ratio up to about 1.1e11): 23 yes / 0 no / 2 undecided. The 2 undecided media are yes in the finite-difference code at
  N = 36, 72, 108, 144; their plane-wave runs at the highest cutoff failed the validity filter committed before the recheck
  (symmetry error at most 1e-6, lowest eigenvalue not below -1e-3 of the bandwidth) and were excluded.
- p4mm planar continua: 28 media, 27 yes / 0 no / 1 undecided.
- Static planar networks: 415 yes / 0 no (p4mm and p6mm, hops up to (3,2) and (3,1)).
- Symmetry-breaking test: eps = 1e-3, 3e-3, 1e-2, 3e-2, 1e-1 for cmm, pmm, p2; two codes, two resolutions each.

## Outputs
- step3/out/: first pass (COUNTS.txt, screening, verification, networks); und5.jsonl and base_nm3.jsonl are the recheck inputs.
- step3/out_recheck/: the 94 recheck units (one JSON line each, then PRED / UNDECIDED / ALL DONE lines), units.tsv, JUDGE.txt.
- step2/out/: fine-grid networks (fineA.jsonl, fineB.jsonl) and step-2 search outputs.

All code is this project's own (Apache-2.0, repository LICENSE); numpy, scipy and mpmath are only called.
