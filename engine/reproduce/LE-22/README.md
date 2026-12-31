# LE-22 reproduce

Rawat, Heeger, Martiniani (NeurIPS 2024; arXiv:2409.18946v3), Conjecture 5.3: counterexample at n = 1, Wr = (-1).

Run: `python3 check.py` (Python 3 standard library only; Part B uses floating-point Newton as an independent cross-check).

Part A: exact (Fraction) Sturm isolation of every fixed point and certified sign of det J. Part B: Newton from a grid and eigenvalues for 25 time-constant pairs.

Expected: in every listed case with b0*sigma > 2 there is exactly one fixed point and det J < 0 (a saddle for every tau_y, tau_a).
