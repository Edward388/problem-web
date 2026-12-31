# LE-32 reproduce

Literature error LE-32: arXiv:2610.21935v2, Lemma 5: the conclusion fails if the sample-size constant does not depend on the dimension; Theorem 1: proof gap

Run: `python3 le32_check.py` (Python 3 standard library only, under one second).

Part 1 is exact rational arithmetic: for e = 16 and e = 64, with attacks given by rows of a Sylvester Hadamard matrix, it checks f_T(0, Qs) = -c sqrt(e) N for the data-matched matrix Qs (N = number of attacked consecutive pairs). This is an illustration of the identity; at these small sizes the bound of Lemma 5 is not violated.
Part 2 is the probability calculation for the family p = 2/5, delta = 1/10, rho^s h = eta e^(1/4), T = e: for each constant C0 in {1, 10, 100, 1000, 10^4} in the sample-size condition (11) it finds a dimension e = 4^m where (11) holds and a Hoeffding bound shows that the conclusion of Lemma 5 fails with probability greater than 1 - delta. The floating-point comparisons have wide margins (see the printed exponents).

Expected output:
```
PASS part 1, e = 16: all norms exact rationals
  e = 16, T = 16, xi = 01001001101110001
PASS part 1, e = 16: Hadamard rows orthogonal; |w_t,i| <= c (so psi_2 norm <= c/sqrt(ln 2))
PASS part 1, e = 16: Qs w_(t-2) = w_(t-1) at every attacked t-2
PASS part 1, e = 16: f_T(0, Qs) = -12 = -c sqrt(e) N with N = 3
PASS part 1, e = 64: all norms exact rationals
  e = 64, T = 64, xi = 11000100111001110110001100111100101001010100000011100101101000000
PASS part 1, e = 64: Hadamard rows orthogonal; |w_t,i| <= c (so psi_2 norm <= c/sqrt(ln 2))
PASS part 1, e = 64: Qs w_(t-2) = w_(t-1) at every attacked t-2
PASS part 1, e = 64: f_T(0, Qs) = -104 = -c sqrt(e) N with N = 13
  C0 = 1: e = 4^8 = 65536, T = e, C0 X = 5129, need N > 4920, P(no violation) <= exp(-6.371)
PASS part 2, C0 = 1: (11) holds (T >= C0 X) and P(conclusion of Lemma 5 holds) < delta = 1/10
  C0 = 10: e = 4^8 = 65536, T = e, C0 X = 5.129e+04, need N > 4920, P(no violation) <= exp(-6.371)
PASS part 2, C0 = 10: (11) holds (T >= C0 X) and P(conclusion of Lemma 5 holds) < delta = 1/10
  C0 = 100: e = 4^12 = 16777216, T = e, C0 X = 1.08e+07, need N > 3.149e+05, P(no violation) <= exp(-2.516e+05)
PASS part 2, C0 = 100: (11) holds (T >= C0 X) and P(conclusion of Lemma 5 holds) < delta = 1/10
  C0 = 1000: e = 4^15 = 1073741824, T = e, C0 X = 1.021e+09, need N > 7.125e+06, P(no violation) <= exp(-2.312e+07)
PASS part 2, C0 = 1000: (11) holds (T >= C0 X) and P(conclusion of Lemma 5 holds) < delta = 1/10
  C0 = 10000: e = 4^19 = 274877906944, T = e, C0 X = 1.969e+11, need N > 4.56e+08, P(no violation) <= exp(-6.748e+09)
PASS part 2, C0 = 10000: (11) holds (T >= C0 X) and P(conclusion of Lemma 5 holds) < delta = 1/10
ALL PASS
```
