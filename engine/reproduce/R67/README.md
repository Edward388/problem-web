# R67: a subcritical Hopf bifurcation in the three-gene Hill-repression ring (exact certificate)

Model (protein-only Hill-repression ring, Page and Perez-Carrasco, J. R. Soc. Interface 15 (2018) 20180157, eq. (6), N = 3),
scaled so that the equilibrium is y* = (1, 1, 1) for every parameter value:

    dy_n/dt = delta_n ( f_n(y_{n-1}) - y_n ),   f_n(y) = (1 + u_n) / (1 + u_n y^{h_n}),   n = 1, 2, 3 (indices mod 3),
    delta = (1, 1/2, 80),  h = (13, 13, 10),  u_1 = 56,  u_2 = 600,  free parameter u_3 > 0.

## What the script proves (exact arithmetic, no floating point in any claim)

- At u_3 = u_3^H = 63820791/368819209 (exact rational, 0.17304085427936591014...) the Jacobian at y* has the eigenvalues
  +-i sqrt(241/2) and -163/2; the characteristic polynomial is l^3 + (163/2) l^2 + (241/2) l + 40 (1 + A) with
  A = prod h_n u_n/(1 + u_n) strictly increasing in u_3. By the Routh-Hurwitz criterion y* is linearly stable for u_3 < u_3^H
  and unstable for u_3 > u_3^H.
- Transversality: d Re(lambda)/d u_3 = 952193262491699767/267280984888320000 (about 3.5625) > 0 at u_3^H.
- First Lyapunov coefficient (Kuznetsov's formula, normalisation <q,q> = <p,q> = 1): every quantity lies in the field
  Q(sqrt(241/2), i); the script computes in that field exactly and obtains l1 = b sqrt(241/2) with b a positive rational,
  so l1 = 0.5590564439465095418940843079591501858367... > 0. The Hopf bifurcation is nondegenerate and subcritical:
  for u_3 slightly below u_3^H a small unstable periodic orbit surrounds the stable equilibrium.
- Cross-checks inside the script: f_n', f_n'', f_n''' at y = 1 by two exact methods (closed form and power series);
  J q = i omega q and J^T p = -i omega p hold exactly; the characteristic polynomial is checked at four rational points.

Not proved here (observed numerically only): a large stable periodic orbit coexisting with the stable equilibrium for
u_3 between about 0.9017 u_3^H and u_3^H (bistability, hard onset of oscillation).

## Run

```
python3 -I cert_hopf_l1.py
```

Python 3 standard library only (fractions, math.isqrt); under one second on a laptop. Every certificate line ends in
`CHECK OK` and the last line is `ALL CHECKS PASSED` (exit code 0).

## Output (2026-12-31)

See `OUTPUT.txt`.
