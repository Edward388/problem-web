#!/usr/bin/env python3
"""Exact counting table for Johnson J(n,k), k = n/2 and k = n/3 (formulas only, no matrices).
Uses the bound valid for EVERY invariant M: rank(M - S_s) <= C(n, k-s-1), changes per row <= sum_{i<=s} C(k,i)C(n-k,i).
For each n: smallest s with C(n,k-s-1) <= N/T for targets log T = log log log N (Valiant regime, T = log log N), log T = sqrt(log N)
(QNR shape with c2 = 1/2) and log T = (log N)/4 (polynomial, T = N^{1/4});
reports log_N(changes per row) (the per-row exponent; Valiant needs it -> 0, QNR needs <= eps)."""
from math import comb, log
for frac in (2, 3):
    print('k = n/%d' % frac)
    for n in (24, 48, 96, 192, 384, 768, 1536):
        k = n // frac; N = comb(n, k)
        row = [n, k, round(log(N), 1)]
        LN = log(N)
        for lT in (log(log(LN)), LN ** 0.5, LN / 4):
            s = next(s for s in range(k) if log(comb(n, k-s-1)) + lT <= LN)
            per = sum(comb(k, i) * comb(n-k, i) for i in range(s+1))
            row += [s, round(log(per)/log(N), 4)]
        print(*row)
