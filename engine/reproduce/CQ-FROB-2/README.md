# CQ-FROB-2: reproducing the computations

Supersingular primes of genus-2 Jacobians over Q (abelian surfaces over a field with a real embedding), with trivial
and with larger geometric endomorphism ring, and the Picard family used on the next rung of the ladder.
For a genus-2 Jacobian, supersingular reduction at p is the same as p-rank 0.

## Files
- `src/m1_ss.py`: p-rank-0 primes of a genus-2 curve y^2 + h y = f by two independent methods: A, the Hasse–Witt
  (Cartier–Manin) matrix from the coefficients of F^((p-1)/2), p-rank 0 iff W^2 = 0 mod p; B, point counts over F_p and
  F_{p^2}, p-rank 0 iff p divides both e1 and e2 of the Frobenius polynomial.
- `src/frob_q.py`: the same Hasse–Witt test, recording non-ordinary and p-rank-0 primes, with method B as a check up to PB.
- `src/m1_curves.json` (not included, see below): 300 genus-2 curves over Q with geometric endomorphism algebra Q (242 isogeny classes),
  conductors 249–1982. Source: the LMFDB (https://www.lmfdb.org), genus-2 curve data, query geom_end_alg = Q,
  retrieved 2026-12-18. The labels are the LMFDB labels.
- `src/control_curves.json` (not included, see below), made by `src/make_control.py`: 107 genus-2 curves with real multiplication over Qbar,
  one per isogeny class (LMFDB, geom_end_alg = RM, retrieved 2026-12-18), and 120 bielliptic curves y^2 = g(x^2)
  constructed by the script (seed 10), with Jacobian isogenous to E1 × E2 where both elliptic curves are non-CM and not
  isogenous (checked through a_l at small l). `make_control.py` needs the raw LMFDB records, which are not included;
  its output is.
- `src/ctl_check.py`: validation for the constructed curves: genus-2 p-rank 0 iff both elliptic factors are supersingular
  (a_p = 0 by direct point count), 5 ≤ p ≤ PMAX.
- `src/picard_ss.py`, `src/picard_val2.py`: p-rank of Picard curves y^3 = x^4 + a x^2 + b x + c over F_p (Stöhr–Voloch
  Hasse–Witt matrix; p-rank = rank A^3), with two validations against brute-force point counts over F_p and F_{p^2}.
- `src/cm_and_l10.py`: the CM control (y^2 = x^5 + 1 has p-rank 0 exactly for p ≢ 1 mod 5, 7 ≤ p < 400) and a machine check
  of the identity codim(ss) − κ/2 = g(g+1)/4 = dim A_g / 2 for g ≤ 12.
- `src/m1_analyse.py`, `src/frob_ctl_analyse.py`, `src/picard_analyse.py`: counts per isogeny class (or per curve) in
  the bins (30,100], (100,1000], (1000,20000], and the Poisson maximum-likelihood exponent β of a rate c·p^(−β), with the
  profile 95% range.
- `jobs/`: the cluster runs (Slurm). `results/`: the engine's run outputs (2026-12-18 to 2026-12-21) and `results/summary.txt`.

## Run (laptop, under one second)
    cd src && python3 cm_and_l10.py && python3 m1_analyse.py ../results/m1 && python3 frob_ctl_analyse.py ../results/control && python3 picard_analyse.py ../results/picard

This re-analyses the stored outputs. Fresh small computations (seconds):

    cd src && python3 m1_ss.py m1_curves.json A 300 0 2 && python3 frob_q.py control_curves.json 300 300 107 109 && python3 picard_ss.py run 101 1000 1

## Cluster runs (the full ranges need a cluster)
Copy the files of `src/` and the folder `jobs/` into one folder, then from that folder:

    sbatch jobs/m1.sbatch                # End = Z sample, p ≤ 20000 (31 tasks, about 6 h each at most)
    sbatch jobs/ctl_trial.sbatch         # validation; then
    sbatch jobs/ctl.sbatch               # RM and E × E′ controls, p ≤ 20000 (23 tasks)
    sbatch jobs/picard_trial.sbatch      # validations; then
    sbatch jobs/picard.sbatch            # Picard family, 108 primes 5..601, 20000 curves per prime (16 cores)

## Range checked (the engine's runs)
- End = Z: 300 curves, 242 isogeny classes, every prime p ≤ 20000 of good reduction by method A; method B on curves 0–59 up to
  p = 1500 agrees on every (curve, p). Supersingular primes per bin, summed over classes: 17, 13, 8; β = 1.25, 95% range [1.05, 1.47].
- End ≠ Z: RM 107 classes: 16, 41, 62, i.e. 0.58 per class above 1000; β = 0.78 [0.68, 0.87]. E × E′, 120 curves: 12, 30, 51,
  0.43 per curve above 1000; β = 0.75 [0.63, 0.86]. Validation for E × E′ to p = 2000: 35,988 pairs, 0 mismatches.
- Picard family: inert primes p ≡ 2 mod 3, 11 ≤ p ≤ 601 (56 primes): p·d0 in [0.687, 1.228] at every prime, β = 0.950 [0.935, 0.965];
  split primes p ≡ 1 mod 3 (50 primes): β = 0.975 [0.940, 1.005].
- CM control: y^2 = x^5 + 1, 75 primes 7 ≤ p < 400, 0 mismatches.

Finiteness of a set of primes cannot be checked by computation: these runs compare rates, not totals.

## Data not included
The two curve lists (`m1_curves.json`, `control_curves.json`) are built from LMFDB records and are not redistributed here: we could not read a
licence for the LMFDB data (2026-12-21). To rerun, download the genus-2 curves with the queries given above from the LMFDB and save them in the
format read by `m1_ss.py` and `make_control.py` (a list of records with the label and the Weierstrass polynomials). If you use the LMFDB,
please cite it as its citation page asks: The LMFDB Collaboration, The L-functions and modular forms database, https://www.lmfdb.org.
The stored outputs in `results/` let you check the published numbers without the lists.
