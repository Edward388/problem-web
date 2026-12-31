# LE-27 reproduce

J. Xie, C. Zhu, "Complex dynamics of a predator-prey model with constant-yield prey harvesting and Allee effect in predator", arXiv:2504.00344v1, Section 3.2.

Run: `python3 le27_check.py` (Python 3 standard library only, under a second).

The script expands system (4) exactly at E8 = (x8, x8) with s = s2, computes the first Lyapunov coefficient exactly in Q(sqrt M) (Guckenheimer-Holmes formula 3.4.11, after an exact linear change to rotation form), evaluates the sign of the paper's displayed sigma with its printed coefficients and phi_1..phi_8, and evaluates Lemma 4 with the exact coefficients and the term a11 b20 (see LE-25). The same section, with the same slips, is in arXiv:2503.23970v1 (LE-24, `../LE-24/`).

Expected output:
```
q=2 x8=1/5 m=1/10: h=2/25 s2=2 M=1/25
  b20 exact = -1   b20 printed = -3
  paper: sum(phi) = -88/25, a01 = -2/5, sign(sigma) = -1 -> supercritical
  exact first Lyapunov coefficient (G-H) = 5 -> subcritical
  Lemma 4 with exact coefficients and a11*b20: sign(sigma) = +1 (agrees with exact: True)
q=1 x8=3/10 m=1/10: h=3/25 s2=1/2 M=1/50
  b20 exact = -1/3   b20 printed = -5/6
  paper: sum(phi) = -53/600, a01 = -3/10, sign(sigma) = -1 -> supercritical
  exact first Lyapunov coefficient (G-H) = 15/8 -> subcritical
  Lemma 4 with exact coefficients and a11*b20: sign(sigma) = +1 (agrees with exact: True)
q=3/2 x8=1/4 m=1/5: h=3/32 s2=5/2 M=1/32
  b20 exact = -1/2   b20 printed = -3
  paper: sum(phi) = -281/128, a01 = -3/8, sign(sigma) = -1 -> supercritical
  exact first Lyapunov coefficient (G-H) = 17/6 -> subcritical
  Lemma 4 with exact coefficients and a11*b20: sign(sigma) = +1 (agrees with exact: True)
points where the paper's criterion gives the wrong direction: 3 of 3
```
