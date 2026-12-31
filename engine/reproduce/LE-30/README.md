# LE-30 reproduce

Literature error LE-30: arXiv:2607.18613v1, Theorem 2.2 (ii): the explicit bound for the predator fails when x(0) > K (proof gap, wrong explicit constant)

Run: `python3 le30_check.py` (Python 3 standard library only, a few seconds).

Expected output:
```
Ex1: Amax = 1/15  M = 2/15  y'(0) at (x0, y0) = (100, M): 131/3825
PASS Ex1 (p=2): y'(0) = 131/3825 > 0 at y0 = M, so y(t) > max{y(0), M} for small t > 0
Ex2: Amax = -1/30  y'(0) at (100, 1/100): 1429/510000
PASS Ex2 (Amax = -1/30 <= 0): y'(0) = 1429/510000 > 0, so y(t) > y(0) for small t > 0
PASS Ex3 (p=3/2): M = 4/225, y'(0) = M (A(100) - 2/15) > 0 at (100, M)
Ex1 RK4: max y on [0, 5] = 0.141927 > M = 0.133333
PASS Ex1 RK4: the trajectory from (100, M) exceeds M
corrected constant for Ex1: S = 2/5  M* = 4/5
PASS M* = 4/5 bounds every sampled trajectory: y(t) <= max{y(0), M*} (existence of a uniform M is true)
ALL PASS
```
