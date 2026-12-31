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

g = 2: sl_n for n <= 30 (n = 23..30 with the earlier two-code computation of the engine, not with this script),
so_n for n <= 12, sp_2m for m <= 4, G2, F4. g = 3: sl_n for n <= 7. Not checked: E6, E7, E8; so_n for n >= 13;
sp_2m for m >= 5; sl_n for n >= 31; g >= 3 beyond sl_7; g >= 4 beyond the trivial cases.
