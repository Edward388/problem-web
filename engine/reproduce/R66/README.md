# R66: W3, a down-set of N^6 that tiles Z^6 but has no lattice tiling

Result R66 (full proof: `../../results/R66.md`) concerns the down-set

W3 = {0, e1, e2, e1+e2, e3, e4, e3+e4, e5, e6, e5+e6} in N^6

(three unit squares glued at the origin in three orthogonal coordinate planes, 10 points). It is the counterexample
that refuted the engine's head H-DOWNSET-LATTICE (see "Refuted and withdrawn" on the /conjectures page).

## Code

`check_w3.py` (Python 3, no packages, exact integer arithmetic) checks:

- mode `A`: W3 is a down-set; phi(x) = x1 + 11 x2 + 2 x3 + 8 x4 + 4 x5 + 14 x6 (mod 20) is injective on W3, and
  phi(W3) + {0, 5} covers every residue of Z_20 exactly once. Hence Z^6 = W3 (+) phi^{-1}({0, 5}) (a periodic tiling,
  period lattice ker phi of index 20).
- mode `a1` (a1 = 0, ..., 9): all homomorphisms psi: Z^6 -> Z_10 with psi(e1) = a1 (10^5 each) are enumerated and the
  number that are injective on W3 is printed. Over the ten runs this covers all 10^6 homomorphisms Z^6 -> Z_10. Since
  every abelian group of order 10 is cyclic, a count of 0 in every run means W3 has no lattice tiling.

## Run

```
python3 -I check_w3.py A
for a in 0 1 2 3 4 5 6 7 8 9; do python3 -I check_w3.py $a; done
```

Each run takes under one second on a laptop.

## Output (2026-12-30)

See `OUTPUT.txt`: mode A prints `downset True` and `A ([0, 1, 11, 12, 2, 8, 10, 4, 14, 18], True, True)`; each of
the ten B runs prints `injective_count=0`.

The code was written by the second (independent) checker; the round-75 well agent found W3 with separate codes
(an exhaustive periodic-tiling search over Z_20^6, a Hermite-normal-form search over all index-10 sublattices of Z^6,
and an enumeration of all homomorphisms to Z_10), which agree.
