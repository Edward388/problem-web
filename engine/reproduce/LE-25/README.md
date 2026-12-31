# LE-25 reproduce

L. Perko, Differential Equations and Dynamical Systems, 2nd ed., Springer 1996, Section 4.4, Remark 1, p. 344: planar Liapunov-number formula, as also printed in arXiv:2503.23970 (Lemma 4), arXiv:2005.05654 (eq. (45)) and arXiv:2509.09000 (formula (2.3)).

Run: `python3 le25_check.py` (Python 3 standard library only, under a second).

The script evaluates the printed formula (term ab(b11^2 + a20 b11 + a11 b02)) and the corrected one (a11 b20) and compares both with the exact first Lyapunov coefficient l1 in Q(sqrt Delta) (Guckenheimer-Holmes formula 3.4.11). A correct formula satisfies the exact identity -bracket/(b l1) = 8 Delta, i.e. sigma = 12 pi l1 / omega.

Expected output:
```
test system x' = 0.3x - y + xy, y' = 0.8x - 0.3y + x^2,  M = 71/100
  exact G-H first Lyapunov coefficient = -3/284 -> supercritical (stable weak focus)
  printed bracket = 6/25  sign(sigma) = 1 -> printed formula says subcritical
  corrected bracket (a11*b20) = -3/50  sign(sigma) = -1 -> agrees
random systems with a != 0 (N=300): identity -bracket/(b*l1) = 8M fails for printed formula in 244, for corrected formula in 0
```
(The random systems use a fixed seed, so the counts are reproducible.)
