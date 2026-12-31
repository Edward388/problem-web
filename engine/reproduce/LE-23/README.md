# LE-23 reproduce

Hu, Tian, Zhang, "Bifurcation analysis of three-strategy imitative dynamics with mutations", Complexity 2019, Article ID 4134105, Theorem 2(i).

Run: `python3 l1_check2.py` (Python 3 standard library only).

The script rebuilds the imitative dynamics with uniform mutation from the paper's equations (1)-(4) and the mutation terms, places mu at the Hopf value mu_H = (1-c)/(12(c+2)), and computes the first Lyapunov coefficient exactly in Q(sqrt 3) by the Guckenheimer-Holmes formula (the formula of the paper's eq. (10)). For every listed c it prints l1 together with the paper's own expression a(c) = 27(c^3+4c^2+2c-3)/(16(c+2)^3); they agree exactly.

Expected: l1 < 0 (supercritical) for 0 < c < (sqrt 5 - 1)/2, e.g. c = 1/2 gives l1 = -0.0945; l1 > 0 for (sqrt 5 - 1)/2 < c < 1. Since c^3+4c^2+2c-3 = (c+3)(c^2+c-1), the paper's claim that a(c) > 0 for 0 < c < 1 is false.
