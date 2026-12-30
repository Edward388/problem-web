# LE-16 reproduce

Checks for the literature error LE-16: the proof of Theorem 3 of arXiv:2611.31804v1 (federated policy gradient for dynamic consensus).
Only a proof step is shown to fail; the conclusion (22) is not refuted.

Instance: n_x = n_u = 1, two agents joined by one edge (Laplacian eigenvalues 0 and 2), A = 0, B = 10, Q = 1/1000, R = 10,
gamma = 1, Sigma = 1, M = 11/2, K = 1/100. Then K* = 0 and J* = 1/1000.

- `cert_a.py`: first check. Exact rational arithmetic; prints each hypothesis and each link of the proof:
  the step ||G|| <= max ||P|| (false), (24), (25), (28) (false, ratio about 3 with c = 10^6) and the conclusion (22) (true).
  Run: `python3 cert_a.py 10 1/1000 10 11/2 1/100 1` (arguments: B, Q, R, M, K, gamma).
- `cert_b.py`: independent second check. Exact rational arithmetic; prints ||G||/||P|| = 52, (28) for several c
  (false for c = 14, 20, 100, 10^9; true for c <= 13), the smallest admissible mu in (21), and (22) (true).
  Run: `python3 cert_b.py`.

Both use only the Python 3 standard library (fractions, math) and finish in well under a second.
