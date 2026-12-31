# R70: direction of the Hopf bifurcation at E8 in the Xie-Zhu model (arXiv:2504.00344v1, model (4))

Model: x' = x(1 - x) - q x y - h, y' = s y (1 - y/x)(y - m); E8 = (X, X) with X the larger root of (1+q)X^2 - X + h = 0.

Proved (see engine/results/R70.md): at every Hopf point of E8 the first Lyapunov coefficient is positive (subcritical)
when q <= 2; for every q > 2 both signs occur. Closed form 16 l1 = Q/(e t^2 S^2).

## What the script checks (all exact, fractions.Fraction)
- (A) symbolic: the cubic expansion of a(u - v)(1 + p v)(1 + r v)/(1 + r u), and the closed form as an identity of
  Laurent polynomials (Guckenheimer-Holmes coefficient);
- (B) l1 computed directly from the Taylor coefficients of the original field, in Q(omega) with omega^2 = det J,
  equals the closed form at 1036 rational Hopf points, and the quantity M of the second proof equals Q/(8 qX) there, (q from 1/4 to 40, both sides of q = 2); named values l1 = 5, 15/8,
  17/6 at the LE-27 points (q <= 2), l1 = -275/3072, -1475/3672 at q = 4, 6, and l1 < 0 at the point of the independent
  reading; every sampled point with q <= 2 has l1 > 0;
- (C) the supercritical family m = X/2, a = (q - 2)/(8q^2): Q (2+q)^4 (8q^2)^4 is an integer polynomial in w = q - 2
  with zero constant term and only negative coefficients; admissibility and l1 < 0 at q = 2.01, 2.5, 3, 4, 10, 100, 10^6;
- (D) q = 2: l1 > 0 and l1 -> 0+ as a = 1 - 4X -> 0+;
- (E) the threshold m* at four (q, X): l1 = 0 at m*, negative just below, positive just above.

## Run

```
python3 -I check_r70.py
```

Python 3 standard library only; under one second. The last line is `PASS` (exit code 0). Output (2026-12-31): `OUTPUT.txt`.
