# FROB-H15: reproducing the computations

Supersingular primes of elliptic curves over imaginary quadratic fields (S15) and of genus-2 curves over Q (S16), the rates that the statement of FROB-H15 forces, and the numerical checks quoted in its proof file ([PROOFS.md](../../wildcards/FROB-H15/PROOFS.md)). Finiteness of a set of primes cannot be checked by computation: these runs compare rates, not totals.

## Files (src/)
S15, elliptic curves over K = Q(sqrt d), d = -1, -2, -7:
- `r15_ss_imq.py`: `gen OUT.json` builds the curve list (seed 15; 366 curves in five classes fixed before any computation: BC base changes from Q, QT quadratic twists that are Q-curves, GN generic without rational 2-torsion, GT generic with full rational 2-torsion, CM controls y^2 = x^3 - x and y^2 = x^3 + 1); `validate CURVES.json PMAX` compares the two tests with naive point counts; `run CURVES.json I0 I1 X CKPT` finds the supersingular primes P of K above rational 50 < p <= X for curves I0..I1-1, split and inert, one JSON line per finished curve in CKPT (a restart resumes). Two tests per prime: an x-only ladder order test and the Hasse invariant; every disagreement is printed as MISMATCH.
- `r15_curves.json`: the list (output of `gen`; made by the script, no outside data).
- `r15_analyse.py DIR [CURVES.json]`: per class and field: supersingular counts, maximum-likelihood exponents, verdicts of the committed predictions P15-1..P15-6; curves without a result line are counted as undecided, never as zero hits.
- `r16_analyse_s15.py DIR`: the same outputs by residue class of p (the per-class 2-adic factor); `r16_haar2.py` and `r16_haar2_check.py` compute the 2-adic Lang–Trotter factors of GL2(Z_2) and of the level-2 subgroup by two different enumerations.

S16, genus-2 curves over Q:
- `r16_g2hw.c`: p-rank-0 (= supersingular for genus 2) and non-ordinary primes of y^2 = F(x) by the Cartier–Manin matrix (coefficients of F^((p-1)/2) by a two-ended recurrence, no division by p). Compile: `gcc -O2 -o r16_g2hw r16_g2hw.c`.
- `r16_g2.py`: `gen OUT.json` builds the list (seed 16); `run CURVES.json I0 I1 X CKPT BIN` runs the C program on curves I0..I1-1 to X, validates against a Python Hasse–Witt test (`frob_q.py`, `m1_ss.py`) for p <= 400 and, for the classes D1 and D2a, against elliptic point counts for p <= 3000; one JSON line per finished curve in CKPT.
- `r16_curves_public.json`: the 197-curve list with the 50 curves we constructed in full (D0: y^2 = x^5 + c and y^2 = x^5 + c x; D1: y^2 = g(x^2), g palindromic, Jacobian isogenous to E^2; D2a: y^2 = g(x^2), Jacobian isogenous to E1 × E2) and, for the 147 curves taken from the LMFDB (D2b: 107 curves with real multiplication; D3: 40 isogeny-class representatives with End = Z), only id and class (see "Data not included").
- `r16_analyse_g2.py DIR [CURVES.json]`: validations, the exact control (y^2 = x^5 + c: supersingular exactly at p ≢ 1 mod 5) and the exponent per class and window.

Checks quoted in PROOFS.md (each under two seconds):
- `r16_l16_pair.py r15_curves.json X1`: the explicit pair over Q(i) (curves 82 and 83 of r15_curves.json) and K' = Q(i)(sqrt(1+2i)): the degree-1 congruence a_P ≡ a'_P ≡ 2 mod 4, no supersingular prime over K', shares of the supersingular-shape event in K'-inert and K'-split primes, mod-5 data (Serre's criterion, u(E) ≠ u(E')).
- `gp/r18b_l16_ent.gp` (PARI/GP 2.19): the computed inputs L1–L4 of the linear-disjointness proof (reduction types by ellglobalred, mod-5 data by ellap over Q(i), witnesses for 7 <= l <= 199, relative discriminants by rnfdisc), with a checkpoint per block of primes. Run: `B=1000000 BLK=50000 CKPT=state.bin gp -q -s 512M -f gp/r18b_l16_ent.gp < /dev/null`.
- `r17_delta_c_check.py r15_curves.json` and `r17_delta_c_second_reader.py r15_curves.json`: certificates of hypothesis (H) for the pair and inert a_P, by two implementations.
- `r17_r13_check.py r15_curves.json 20000`: the split of "P inert in K'" by p mod 5.
- `r17_l15b_check.py`: the p-adic averaging rule on known CM cases.
- `oppc_oddorder.py` and `r18_oddshare.py`: odd-order shares in GL2(F_l) and GSp4(F_l) (Propositions C1 and C1g).

## Run (laptop)
Re-analyse the stored outputs and rerun the checks (about ten seconds in all; needs python3 and numpy):

    cd src && python3 r15_analyse.py ../results/s15 r15_curves.json && python3 r16_analyse_s15.py ../results/s15 && python3 r16_haar2.py && python3 r16_analyse_g2.py ../results/s16 r16_curves_public.json
    cd src && python3 r16_l16_pair.py r15_curves.json 12000 && python3 r17_delta_c_check.py r15_curves.json && python3 r17_r13_check.py r15_curves.json 20000 && python3 r17_l15b_check.py && python3 r18_oddshare.py && python3 oppc_oddorder.py

Fresh small computations (seconds):

    cd src && python3 r15_ss_imq.py validate r15_curves.json 150 && python3 r15_ss_imq.py run r15_curves.json 118 123 20000 ck15.jsonl
    cd src && gcc -O2 -o r16_g2hw r16_g2hw.c && python3 r16_g2.py run r16_curves_public.json 0 1 3000 ck16.jsonl ./r16_g2hw

## Full ranges (a cluster)
The engine ran each curve list in units of ten curves, one unit per single-CPU job (S15: 37 units, up to about six minutes per curve to X = 10^6; S16: 20 units, 40–80 s per curve to X = 2·10^5):

    python3 r15_ss_imq.py run r15_curves.json I0 I0+10 1000000 ckpt_I0.jsonl      # I0 = 0, 10, ..., 360
    python3 r16_g2.py run r16_curves.json I0 I0+10 200000 ckpt_I0.jsonl ./r16_g2hw  # I0 = 0, 10, ..., 190

Each prints "RES {json}" per curve and "ALL DONE I0 I1"; collect the printed lines into DIR/*.out and run the analysis scripts on DIR. S16 needs the full r16_curves.json (see below).

## Range checked (the engine's runs; outputs in results/)
- S15 (results/s15): 366 curves over Q(i), Q(sqrt -2), Q(sqrt -7), every rational 50 < p <= 10^6; 0 disagreements between the two tests. Inert supersingular primes per curve: BC 51.7, QT 55.2 against GN 0.033, GT 0.267 (ratio 194); GN split exponent 0.50 [0.50, 0.51]; CM controls supersingular at 0.500–0.501 of good primes. GT split hits: 0 over Q(i), 65.5 and 115.3 per curve over Q(sqrt -2), Q(sqrt -7), all at p ≡ 3 mod 4; observed / predicted from the 2-adic factor: 0.95 and 1.02. The prediction "0 GT split hits in every field" failed (it applied a Q(i) congruence to the other two fields).
- S16 (results/s16): 197 curves to p = 2·10^5; validations 0 mismatches over 14,605 (Hasse–Witt) and 17,037 (elliptic) pairs; y^2 = x^5 + c: 0 hits at p ≡ 1 mod 5. Exponents of the rate c·p^(−β) on (100, 2·10^5]: D0 0.00, D1 0.45 [0.42, 0.48], D2 0.95 [0.88, 1.02] (143 hits), D3 1.66 [1.03, 2.72] (4 hits). D2 on (2·10^4, 2·10^5] alone: 1.32 [0.74, 1.92]; count ratio between the decades 0.36 against 0.58 for log log x (a 2.4σ deficit, 26 hits; the committed threshold 0.4 failed).
- PARI/GP run of gp/r18b_l16_ent.gp (B = 10^6, 78,336 degree-1 primes of Q(i)): L1–L4 held; the congruence a_P ≡ a'_P ≡ 2 mod 4 held at every prime; the equidistribution test L5 was undecided at this range (one key has too many classes). Its raw output is not included; the numbers are in PROOFS.md, Section 7.4.
- results/summary.txt: the output of every command of "Run (laptop)".

## Data not included
The S16 classes D2b and D3 use genus-2 curves from the LMFDB (https://www.lmfdb.org): D2b all 107 curves with real multiplication of `control_curves.json` in file order, D3 the first 40 isogeny-class representatives of `m1_curves.json` in file order (the lists described in [engine/reproduce/CQ-FROB-2](../CQ-FROB-2/README.md), retrieved 2026-12-18). We could not read a licence for the LMFDB data (2026-12-21), so these equations and labels are not redistributed here. To rebuild the full list, obtain the two lists as described there and run

    cd src && CONTROL_CURVES=path/to/control_curves.json M1_CURVES=path/to/m1_curves.json python3 r16_g2.py gen r16_curves.json

The stored outputs in results/s16 and r16_curves_public.json (ids and classes) let you check every published S16 number without the lists. If you use the LMFDB, please cite it as its citation page asks: The LMFDB Collaboration, The L-functions and modular forms database, https://www.lmfdb.org.
