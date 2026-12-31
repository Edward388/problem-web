# LE-36 reproduce

Literature error LE-36: Tariverdi, arXiv:2512.03604v1, Sec. 3.1: the claim that errors orthogonal to the Lyapunov gradient never trigger is false (conclusion false; Theorems 1-3 not affected)

Run: `python3 le36_check.py` (Python 3 standard library only, well under one second).

Setting: the paper's example of Sec. 4.1: A = [[0,1],[-2,3]], B = [0;1], K = [-1,4], Q = I, sigma = 1/10. An event fires when 2 x^T P B K e >= sigma x^T P x (eq. 6).

All arithmetic is exact (fractions); floats are used only to print decimal values.

What is checked:
- A_cl = A - BK = [[0,1],[-1,-1]] and P = [[3/2,1/2],[1/2,1]] solves A_cl^T P + P A_cl = -I exactly (lambda_max(P) = 1.8090, 1/lambda_max = 0.5528, as printed in the paper);
- the normal v = (PBK)^T x equals (B^T P x) K^T at five states: it does not rotate with x (single input);
- at x = (1, 0) the error e* = (-3/260, 9/260), orthogonal to grad V = 2Px, fires the trigger (|e*| = 0.0365), every larger multiple fires too, and 0.99 e* does not;
- at x0 = (14/5, -2/5), Px0 = (4, 1) lies in ker K, so every error along grad V(x0) gives 2 x0^T PBK e = 0 < 27/25: it never fires;
- at x = (1, 0), per unit norm an orthogonal error moves 2 x^T PBK e 13 times more than an aligned one (squared ratio 169);
- on the 168 integer states with |x_i| <= 6, "orthogonal errors never fire" holds at 6 states (B^T P x = 0) and fails at 162.

Only the geometric claim of Sec. 3.1 (text after Proposition 1, Fig. 1 caption) is refuted. Proposition 1, Theorems 1-3 and the minimum inter-event time bound are not affected.

Expected output (also in OUTPUT.txt):
```
PASS A_cl = A - BK = [[0,1],[-1,-1]]
PASS P = [[3/2, 1/2], [1/2, 1]] solves A_cl^T P + P A_cl = -I exactly
PASS lambda_max(P) = (5 + sqrt 5)/4 = 1.8090, 1/lambda_max = 0.5528 (as printed in the paper)
     x = (1, 0): v = (-1/2, 2) = (1/2) * K^T, Px = ('3/2', '1/2')
     x = (0, 1): v = (-1, 4) = (1) * K^T, Px = ('1/2', '1')
     x = (3, -7): v = (11/2, -22) = (-11/2) * K^T, Px = ('1', '-11/2')
     x = (4, 3): v = (-5, 20) = (5) * K^T, Px = ('15/2', '5')
     x = (-2, 5): v = (-4, 16) = (4) * K^T, Px = ('-1/2', '4')
PASS v = (PBK)^T x equals (B^T P x) K^T at every state listed: the normal line is fixed (direction K^T = (-1, 4))
PASS x = (1, 0): Px = (3/2, 1/2), direction (1, -3) is orthogonal to Px (grad V = 2Px)
PASS 2 x^T PBK (1,-3) = -13, sigma x^T P x = 3/20
PASS threshold error e* = (-3/260, 9/260), |e*|^2 = 9/6760, |e*| = 0.0365 (|x| = 1)
PASS trigger fires at e* and does not fire at 0.99 e* (e* orthogonal to grad V)
PASS trigger fires at 2 e*, 10 e*, 100 e*, 10^6 e*: larger orthogonal errors keep firing
PASS x0 = (14/5, -2/5): Px0 = (4, 1) and K (4, 1) = 0 (grad V(x0) lies in ker K)
PASS e = s (4, 1), aligned with grad V(x0): 2 x0^T PBK e = 0 < sigma x0^T P x0 = 27/25 for every s: never fires
PASS x = (1, 0): along Px the quantity is 1/2 (|e|^2 = 5/2), along (-1, 3) it is 13 (|e|^2 = 10); squared per-unit ratio = 169
PASS integer states |x_i| <= 6: orthogonal errors never fire at 6 states (B^T P x = 0), fire for some magnitude at 162
ALL PASS
```
