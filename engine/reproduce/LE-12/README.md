# LE-12 reproduce: common roots of generalised Hermite polynomials

Checks the statement recalled in arXiv:2606.30357v3, Sec. 4.2, p. 23: that H_{m,n} and H_{m',n'} have no common
roots for (m, n) != (m', n').

Run: `python3 le_gr.py 7`. Pure Python (fractions only), about 2 s.

The script builds H_{m,n} for 0 <= m, n <= 7 in two independent ways and checks that they agree up to constants:
(A) the recurrences printed in the paper, and (B) Wronskians of Hermite polynomials. It then tests every pair for a
common root (gcd over Q), for a root at t = 0, and for a common nonzero root.

Expected output: `out_7.txt`.
- H_{m,n}(0) = 0 exactly when mn is odd.
- 120 pairs share a root, and in each case the gcd is t.
- No pair shares a nonzero root.
