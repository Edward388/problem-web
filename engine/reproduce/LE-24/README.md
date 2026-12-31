# LE-24 reproduce

J. Xie, C. Zhu, "A study on a class of predator-prey models with Allee effect", arXiv:2503.23970v1, Section 3.2.

Run: `python3 le24_check.py` (Python 3 standard library only, under a second).

The script expands system (4) exactly at E8 = (x8, x8) with s = s2, computes the first Lyapunov coefficient exactly in Q(sqrt M) (Guckenheimer-Holmes formula 3.4.11, after an exact linear change to rotation form), and evaluates the sign of the paper's displayed sigma with its printed coefficients and phi_1..phi_8.

Expected output (key lines):
```
q=2 x8=1/5 m=1/10: h=2/25 s2=2 M=1/25
  b20 exact = -1   b20 printed = -3
  paper: sum(phi) = -88/25, a01 = -2/5, sign(sigma) = -1 -> supercritical
  exact first Lyapunov coefficient (G-H) = 5 -> subcritical
q=3/2 x8=1/4 m=1/5: h=3/32 s2=5/2 M=1/32
  paper: sum(phi) = -281/128, a01 = -3/8, sign(sigma) = -1 -> supercritical
  exact first Lyapunov coefficient (G-H) = 17/6 -> subcritical
points where the paper's criterion gives the wrong direction: 2 of 2
```
