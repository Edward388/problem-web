# LE-29 reproduce

Literature error LE-29: arXiv:2612.08546v1 (biological control with additional food): Theorem 2.2 (uniform boundedness) and Lemma 5.4 / Conjecture 1 (deficiency under operations O1, O2) are false as stated

Run: `python3 le29_check.py` (Python 3 standard library only, a few seconds).

Expected output:
```
PASS A: (A3) F_y, G_y < 0 and (A4) F_x, G_x > 0 on an exact rational grid of 2116 points
PASS A: closed-form derivatives agree with exact difference quotients
PASS A: 0 <= F <= 1/a and 0 <= G <= 2/a on the grid ((A2) bounded)
PASS A: G >= g0 = 1/2 on the grid
A: beta=1, d=0.2, k=1, (x0,y0)=(0.5,0.5): y(50) = 2.680e+07, exact lower bound y0 e^{0.3 t} = 1.635e+06
PASS A: y(t) >= y0 exp((beta g0 - d) t) grows without bound (beta g0 - d = 0.3 > 0)
B: BD    AF=0 rule=unit  (n, l, s, delta) = (16, 7, 3, 6)
B: BD    AF=0 rule=two  (n, l, s, delta) = (16, 7, 3, 6)
B: BD    AF=1 rule=unit  (n, l, s, delta) = (17, 7, 3, 7)
B: BD    AF=1 rule=two  (n, l, s, delta) = (17, 7, 3, 7)
B: CM    AF=0 rule=unit  (n, l, s, delta) = (20, 8, 3, 9)
B: CM    AF=0 rule=two  (n, l, s, delta) = (20, 8, 3, 9)
B: CM    AF=1 rule=unit  (n, l, s, delta) = (21, 8, 3, 10)
B: CM    AF=1 rule=two  (n, l, s, delta) = (21, 8, 3, 10)
B: CMb0  AF=0 rule=unit  (n, l, s, delta) = (18, 7, 3, 8)
B: CMb0  AF=0 rule=two  (n, l, s, delta) = (18, 7, 3, 8)
B: CMb0  AF=1 rule=unit  (n, l, s, delta) = (21, 8, 3, 10)
B: CMb0  AF=1 rule=two  (n, l, s, delta) = (21, 8, 3, 10)
PASS B: Table 1 reproduced: BD 6, BD+AF 7, CM (20,8,3) delta 9, CM+AF (21,8,3) delta 10
PASS B: Lemma 5.4 with k = 1 fails: one O2 step BD -> CM changes delta by 3 (6 -> 9, and 7 -> 10 with AF)
PASS B: Conjecture 1 fails for O1 alone: Crowley-Martin with b = 0 goes 8 -> 10 under both realization rules
ALL PASS
```
