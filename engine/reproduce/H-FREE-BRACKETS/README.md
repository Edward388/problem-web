# H-FREE-BRACKETS: reproduce

Question (Wildcard candidate, not yet published). For every simple complex Lie algebra g and every number g >= 2 of
generic elements, do the nested brackets of length at most L span exactly W_L = min(dim g, a_1 + ... + a_L) dimensions,
where a_k = (1/k) sum_{d|k} mu(d) g^(k/d) are the Witt numbers (numbers of Lyndon words)?

## Run (Python 3, standard library only)

    python3 -I free_brackets.py                                # head list, seed 1, p = 2147483647 (a few seconds)
    python3 -I free_brackets.py --seed 2 --prime 2147483629    # second independent point and prime
    python3 -I free_brackets.py sl11,sl12,sl13                 # any comma list: sl<n>, so<n>, sp<2m>, G2, F4; ":3" for g = 3

Default list: sl_3..sl_10, so_5, so_7..so_12, sp_4, sp_6, sp_8, G2, F4 (g = 2), sl_3..sl_7 (g = 3), and the control
sl2 + sl2 + sl2.

## Certificate rule

Each algebra element is an integer polynomial in random parameters drawn over F_p (p a prime above 2^30). A rank r found
mod p means some r x r integer minor is a nonzero polynomial, so the rank over C at a generic point is at least r. The
upper bound dim V_L <= W_L is a theorem (V_L is the image of the degree <= L part of the free Lie algebra). Hence
`verdict=YES` (computed dimensions equal W_L at every L) certifies the equality at generic points over C for that
algebra and that g. A deficiency at one random point (`verdict=DEF`) is not a counterexample; it is counted as
undecided.

## Constructions and sanity checks

- sl_n: traceless matrices; so_n: skew-symmetric matrices; sp_2m: Hamiltonian matrices.
- G2 = Der(octonions) in gl(8), octonions from the Fano-plane table; elements D_{a,b} = [L_a,L_b] + [L_a,R_b] + [R_a,R_b].
- F4 = Der(Albert algebra) in gl(27); elements are sums of inner derivations [L_a, L_b] of the Jordan product
  X o Y = XY + YX on 3 x 3 Hermitian octonion matrices.
- Checks run every time: the derivation identity on random elements (G2, F4), the dimension of the span of samples
  (14, 52), closure of the span, and the dimension of the centraliser of a random element (G2: 2, F4: 4). A semisimple
  algebra of dimension 14 and rank 2 is G2; of dimension 52 and rank 4 is F4.
- Control (outside the question): sl2 + sl2 + sl2 must fall short at L = 4 (7 < 8; a parity obstruction). Semisimple
  algebras are not part of the question; which semisimple algebras behave freely is a next question.

## Files

- `out_seed1_p2147483647.txt`, `out_seed2_p2147483629.txt`: default list at two independent points and primes:
  25 / 25 simple-algebra units YES in each run, control DEF at L = 4.
- `out_extended_sl11_22_seed1.txt`: sl_11..sl_22, g = 2, seed 1: 12 / 12 YES. Each of these runs takes several seconds
  to about 20 seconds in pure Python; sl_23..sl_30 take longer.

## Range checked (for this candidate)

g = 2: sl_n for n <= 40 (n = 23..30 with the earlier two-code computation of the engine, n = 31..40 in `well1/`), so_n
for n <= 20, sp_2m for m <= 10, G2, F4, E6, E7, E8. g = 3 and g = 4: sl_n for n <= 40, so_5, so_n for n = 7..20, sp_2m
for m <= 10, G2, F4, E6, E7, E8. Not checked: sl_n for n >= 41, so_n for n >= 21, sp_2m for m >= 11; g >= 5 beyond the
trivial cases.

## Well step 1 (2026-12-31): exceptional types, larger ranks, g = 3 and g = 4 (folder `well1/`)

Two further independent codes (Python 3 with numpy). Code A (`fbw_codeA.py`): matrix realisations (sl, so, sp as
matrices; G2, F4 as derivation algebras; E6 in gl(27) and E7 in gl(56) from Chevalley generators of the minuscule
modules, Chevalley-Serre relations checked exactly over Z in every run; E8 from the structure constants of GAP 4
`SimpleLieAlgebra("E", 8, Rationals)`, exported by `gapsc.g`). Code B (`fbw_codeB.py`): abstract structure constants
and ad-matrices (sl, so, sp from explicit integer formulas; G2, F4 from the 3-form and cubic-norm stabilisers; E6, E7, E8
by the Frenkel-Kac construction from the root lattice, no GAP). `fb_codeA.py`, `fb_codeB.py`, `fb3_codeB.py` are the
earlier codes they import; `fbw_common.py` holds the Witt numbers; `fbw_judge.py` applies the decision rule.

Run (one run = one algebra, one g, one random point, one prime; prints a `RUN` line with the dimensions per L, the
Witt values W and `verdict=YES` or `verdict=DEF`):

    cd well1
    python3 -I fbw_codeA.py E6 2 1 2147483647           # code A: <algebra> <g> <seed> <prime>
    python3 -I fbw_codeB.py E8 2 1 2147483647           # code B (Frenkel-Kac E8, no GAP)
    python3 -I fbw_codeB.py sl40 4 2 2147483629         # largest unit (tens of minutes per run)
    mkdir sc && { echo 'SCDIR := "sc";'; cat gapsc.g; } | gap -q -b   # optional: export E6, E7, E8 constants (GAP 4)
    python3 -I fbw_codeA.py E8 2 1 2147483647 sc        # code A for E8 reads sc/E8.sc
    python3 -I fbw_judge.py all out                     # recount the stored outputs

Algebra names: `sl<n>`, `so<n>`, `sp<2m>`, `G2`, `F4`, `E6`, `E7`, `E8`. Each unit was run 8 times (codes A and B,
seeds 1 and 2, primes 2147483647 and 2147483629; the cross-check units E6gap, E7gap use code A with GAP constants only, 4
runs). Small units take under a second; E8 and sl_n for n near 40 take minutes.

Range (161 units, all `YES`, 0 `DEF`, every run of a unit giving the same sequence):
- g = 2: sl_n for n = 31..40, so_n for n = 13..20, sp_2m for m = 5..10, E6, E7, E8 (new), plus E6, E7 with GAP constants;
- g = 3 and g = 4: sl_n for n = 3..40, so_5, so_n for n = 7..20, sp_2m for m = 3..10, G2, F4, E6, E7, E8.

Expected output: `out/JUDGE.txt` ends with `COUNT total yes 161 / no 0 / undecided 0 (units 161)`; `out/<unit>.out`
holds the eight `RUN` lines of each unit (for example `out/E8_g2.out`: dims 2,3,5,8,14,23,41,71,127,226,248, equal to W).

Limits: for the GAP and Frenkel-Kac structure-constant tables (E8 in both codes, E6 and E7 in code B) the Jacobi identity
is checked at three random points per run (Schwartz-Zippel), not symbolically; code A's E6 and E7 checks are exact. The
identification of the algebra uses dimension, Killing-form rank and centraliser dimension. Not checked: sl_n for n >= 41,
so_n for n >= 21, sp_2m for m >= 11 at any g; g >= 5 (except the trivial cases g >= dim).
