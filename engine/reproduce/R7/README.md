# R7: reproducing the computations

Result R7: for the cubic fractional NLS $i u_t = |D|^\alpha u + |u|^2 u$ on the circle, the order-6 Birkhoff normal-form
coefficient of $u_a u_b u_c \bar u_{-a} \bar u_{-b} \bar u_{-c}$ ($c = -(a+b)$) is $4 S_{a,b}(\alpha)$, and the certified zeros of
$S_{1,2}$, $S_{1,3}$, $S_{2,3}$ give ord$(\alpha) \in \{4, 6\}$ for every $\alpha \ne 2$. Proof: `../../results/R7.md`.

Requirements: Python 3; mpmath (for `sr_cert.py` only). Each script runs in about one second.

## Run

```
python3 sr_cert.py        # certified zero isolation (interval arithmetic), triples (1,2,-3), (1,3,-4), (2,3,-5)
python3 nf6_bracket.py    # brute-force Lie transform: coefficient of M_{a,b} versus the closed form S_{a,b}; ratio 4
python3 nf6_zeros.py      # floating-point scan of the numerators (uses nf6c_lib.py), quartic-resonance scan |k| <= 14
```

## Files

- `sr_cert.py` (second reader): interval-arithmetic proof that the zeros of $S$ on $(0, \infty)$ are exactly one point in $(0.41, 0.50)$ and $\alpha = 2$,
  for each of the three triples. Covers $(0, 0.05]$ and $[10, \infty)$ by analytic tail enclosures, $[0.05, 0.95]$ and $[1.05, 10]$ by bisection,
  $[0.95, 1.05]$ through $G = S(\omega_a + \omega_b - \omega_c)$ (pole at $\alpha = 1$ removed).
- `nf6_bracket.py` (writer): Lie-transform computation of the coefficient from the monomial brackets, compared with the closed form.
- `nf6_zeros.py`, `nf6c_lib.py` (writer): numerators of $S_{a,b}$ as exponential polynomials, a floating-point zero scan (not a certificate), and a scan for
  quartic resonances.

## Expected output (2026-12-23)

`sr_cert.py`:

| triple | non-2 zero | zero at 2 |
|---|---|---|
| (1,2,-3) | [0.458948560525, 0.458948561049] | [1.999999999415, 2.000000000262] |
| (1,3,-4) | [0.412055823230, 0.412055823859] | [1.999999999415, 2.000000000294] |
| (2,3,-5) | [0.496456468396, 0.496456469130] | [1.999999999741, 2.000000000262] |

with `pos`/`neg` cells only elsewhere, the segment [0.95, 1.05] positive for $G$, and both tail checks `True`.
`nf6_bracket.py`: ratio coefficient / $S$ = 4 at every tested $\alpha \ne 2$ (at $\alpha = 0.5$, itself a quartic resonance, the order-6 term has no invariant meaning; the
ratio is still printed), and coefficient 0 (to rounding) at $\alpha = 2$.

Range: the certified statement is for the three triples above only. Other triples are not certified.
