# Three elliptic curves said to have complex multiplication (Borot–Eynard 2012)

**Source.** G. Borot and B. Eynard, "All-order asymptotics of hyperbolic knot invariants from non-perturbative topological recursion
of A-polynomials", arXiv:1205.2261v2 (13 Sep 2012), sec. 6.1.5, Remark 6.4. Read in the arXiv PDF (v2).

**Printed.** Remark 6.4 says that of the five elliptic curves listed in sec. 6.1.5 the first two do not have complex multiplication
and "the three last do". The three last are printed as
- 19A3: y² + y = x³ + x² + x (knot 9_35),
- 11A3: y² + y = x³ − x² (knot 9_48),
- 43A1: y² + y = x³ + x² (knot 10_139).

**Found.** None of the three has complex multiplication.
- From the printed equations, j = 32768/19, −4096/11 and −4096/43.
- An elliptic curve over Q with complex multiplication has an integral j-invariant, so none of these can have it.
- Point counts agree: a_p ≠ 0 at most primes p < 400 that are inert in each of the nine imaginary quadratic fields of class number one.
  (A curve with CM by such a field would have a_p = 0 at every good inert prime p ≥ 5.)
- The output also has a line for 14A4, one of the two curves the paper itself lists as without complex multiplication.

**Method.** [`be_cm_check.py`](be_cm_check.py) computes the discriminant and j-invariant of each printed equation in exact rational arithmetic,
and a_p by counting points for primes 3 ≤ p < 400. Two curves with CM, 32a1 (j = 1728) and 27a1 (j = 0), are controls: their a_p vanish at
every inert prime of Q(i) and Q(√−3) respectively.

**Run.** `python3 be_cm_check.py` (standard library only, a few seconds). Output: [`output.txt`](output.txt).

**Independent source.** The LMFDB pages of these curves give the same equations and j-invariants and list them as without complex multiplication:
[19.a3](https://www.lmfdb.org/EllipticCurve/Q/19/a/3), [11.a3](https://www.lmfdb.org/EllipticCurve/Q/11/a/3), [43.a1](https://www.lmfdb.org/EllipticCurve/Q/43/a/1).

**Not known to us.** What was meant. The discriminants −19, −11 and −43 of the three curves are also discriminants of imaginary quadratic fields
of class number one; we have not investigated this.

Found by the conjecture engine while checking the literature behind its question on knots whose character curves have complex multiplication.
We have not contacted the authors.
