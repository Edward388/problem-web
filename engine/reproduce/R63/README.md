# R63: all-pairs coprimality check at mu = 1/2

Result R63 proves, for Liu-Wei's polynomials $A_n = S_n(z; 1/2)$ (Umemura polynomials of Painleve III, normalisation of
Clarkson-Law-Lin), simple roots and coprimality of $A_n$ with $A_{n-1}$ and $A_{n-2}$ for every $n$. Coprimality of all pairs
(the hypothesis of the written proof of Liu-Wei's Prop. 2.13) is not proved; this folder checks it by computation for
all pairs $1 \le j < n \le 80$ (3160 pairs) with two independent exact codes. Proof of R63: `../../results/R63.md`.

## Codes

- `pairsA.gp` (code A, PARI/GP): builds $S_n$ over $\mathbb{Q}$ by the recurrence
  $S_{n+1}S_{n-1} = -z(S_n S_n'' - S_n'^2) - S_n S_n' + (z + \mu) S_n^2$, $S_{-1} = S_0 = 1$, $\mu = 1/2$, asserting exact division,
  leading coefficient 1 and degree $n(n+1)/2$; then the gcd over $\mathbb{Q}$ of $(S_j, S_n)$ for every $j < n$ and its degree.
- `codeB_mod.py` (code B, Python 3, no packages): the same recurrence modulo primes, Euclid's algorithm mod $p$.
  Certificate: $S_n$ is monic with coefficients in $\mathbb{Z}[1/2]$, so for odd $p$ reduction keeps degrees and the resultant mod $p$ is
  the reduction of the resultant over $\mathbb{Q}$; a gcd of degree 0 mod $p$ proves the pair coprime. Primes tried in order
  $2^{61}-1$, $10^9+7$, $998244353$; the first prime sufficed for every pair.
- Both codes print the fingerprint $S_n(123456789) \bmod (2^{61}-1)$; the judge requires them to agree.
- `judge_pairs.py`: three-way judge per pair (coprime: A degree 0 and B certified and fingerprints agree; common factor: A degree
  $\ge 1$ and B not certified; otherwise, or if a row is missing, undecided). $N_{\rm checked}$ = the largest $N$ such that every
  pair with $n \le N$ is coprime.

## Run

```
A6_N=20 A6_J0=1 A6_CK=/dev/null gp -q -f pairsA.gp      # code A, row n = 20 (pairs (j, 20), j = 1..19)
python3 codeB_mod.py 2 20                              # code B, rows n = 2..20
python3 judge_pairs.py out 80                          # judge the stored outputs of rows 2..80
```

Run time on one core: code A row 60 about 12 minutes, row 80 about 2 hours (PARI 2.19.1); code B row 80 about 2.5 minutes.

## Stored outputs and verdict (2026-12-30)

`out/A_r<n>.out`, `out/B_r<n>.out` ($n = 2..80$) are the outputs of the runs that were judged (the line ALL DONE was appended
by our output check after each run). `JUDGE.txt`:

```
rows 2-60: coprime 1770 / common factor 0 / undecided 0 (pairs planned 1770)
rows 61-80: coprime 1390 / common factor 0 / undecided 0 (pairs planned 1390)
PRED P1 = YES
PRED P2 = YES
PRED P3 = YES
PRED N_checked = 80
UNDECIDED total = 0
```

So $A_j$ and $A_n$ have no common root for all $1 \le j < n \le 80$ (two exact codes). Nothing is claimed beyond $n = 80$.
