# AG-C1: reproducing the computations

Candidate AG-C1: for every finite Weyl group W and every Bruhat interval [u,v],
Z_{u,v}(q) = Σ_{u ≤ y ≤ v} q^{ℓ(y)−ℓ(u)} P_{y,v}(q) is log-concave. AG-C1 is the finite-Weyl part of AG-D4+ (see `../AG-D4`).

## Quick reproduction (laptop, about 6 seconds)

```
sh reproduce_ag_c1.sh
```

Requirements: a C compiler and a POSIX shell with `awk`, `sort` and `diff`. No third-party code. Output we got:
`results/reproduce_output.txt`.

1. `klz` on every interval of S5 (A4), S6 (A5), B4, D4 and F4. Expected: `KL/R identity check: 0 bad of 3000` and
   `Z(IC open) failures 0` for each group. Interval counts: 3,781 / 98,407 / 40,249 / 9,817 / 396,809.
2. Two independent codes compared on every interval of S5 and S6. `gzint.c` uses Dyer's path formula for R̃ inside
   one interval plus KL inversion. `klz.c` uses the recursion on the whole group. Expected: the multisets of
   (length, Z, rank sizes) agree, and the script prints `lines that differ: 0` for both.

## Programs (`src/`)

- `klz.c`: a finite Weyl group from its Cartan matrix (A2–A8, B2–B6, D4–D6, E6, F4, G2). It computes all KL and
  R̃-polynomials and runs the KL/R identity check, then tests Z (and the Richardson IH polynomial F, the Richardson
  count N, the rank function and Brenti's Q) on all intervals or on a hash sample.
  Usage: `klz TYPE FRAC [rich=0/1] [seed] [samplefile]`. Compile with `-fopenmp` for threads.
- `gzint.c`: KL polynomials P_{y,v} for all y in one interval [u,v] of S_n, computed inside the interval only.
  Usage: `gzint one n u v` (one-line notation) or `gzint all n`. Compile with `-DD=32`, or larger for longer intervals.

## Cluster runs (not for a laptop)

| run | command | range checked in our runs | result |
|---|---|---|---|
| type A | `klz A6 1 1 1`, `klz A7 1 1 1` (24 CPUs, 96 GB) | all intervals of S7 (3,550,919) and S8 (170,288,585) | 0 failures |
| other types | `klz B5 1 1 1`, `klz D5 1 1 1`, `klz D6 1 1 1`, `klz F4 1 1 1`; `klz E6 0.01 0 1`, `klz B6 0.01 0 1` (32 CPUs, 120 GB) | all intervals of B5, D5, D6 (84,339,681), F4; a 1% sample of E6 and B6 plus all lower and upper intervals | 0 failures |
| Gaetz's S14 interval (his counterexample to Brenti's Conj. 2.4, arXiv:2608.13836, Ex. 5) | `gzint one 14 1,2,5,7,9,3,11,4,6,12,13,8,10,14 8,4,6,12,10,13,1,14,2,11,3,7,5,9` (8 CPUs, 3.4 min, 59 GB) | the single interval, ℓ(u,v) = 29, 64,700,928 elements | Z log-concave, minimum ratio 1.14505 at i = 15. Gaetz's Q is reproduced exactly |

Recorded results: `results/finite_weyl_summary.md` (research-note excerpt, copied unchanged).

## Licence and third-party code

Own code, covered by the repository LICENSE (Apache-2.0). It needs only the C standard library and libm.
