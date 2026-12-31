# LE-28 reproduce

Literature error LE-28: arXiv:2606.17586v1 (fear, Allee effect, prey aggregation): Theorems 3.1-3.2, the existence conditions for E3 and E4, and Corollary 2 are false as stated

Run: `python3 le28_check.py` (Python 3 standard library only, a few seconds).

Expected output:
```
Thm 3.1 example: eigenvalues at E1 = ['-15/4', '-3/4', '7/16']
PASS Thm 3.1 hypotheses hold (L<K<a1/e0, r=1/2 < ln(a2/d2)/ln K = 2)
PASS Thm 3.1 conclusion fails: eigenvalue d2 K^r - a2 = 7/16 > 0 (E1 unstable)
Thm 3.2 example: eigenvalues at E2 = ['-9/4', '-3/4', '7/16']
PASS Thm 3.2 hypotheses hold (K<L<a1/e0, r=1/2 < ln(a2/d2)/ln L = 2)
PASS Thm 3.2 conclusion fails: eigenvalue d2 L^r - a2 = 7/16 > 0 (E2 unstable)
E3 example: printed B = -1323/1024  true B = 945/256  P3 = 315/128
PASS E3: printed B < 0 (printed test says no E3)
PASS E3: (9/4, 0, 315/128) is an exact equilibrium with P3 > 0 (residuals 0)
E4, Table 1 values: I4 = 1287/1930  printed conditions: {'a': False, 'b': False, 'c': False, 'd': False}
PASS E4 (Table 1 values): exact equilibrium with I4 = 1287/1930 > 0, yet none of (a)-(d) holds
E4, e0 = 1/20: I4 = -135/34  printed conditions: {'a': True, 'b': False, 'c': False, 'd': False}
PASS E4 (e0 = 1/20): condition (a) holds but I4 = -135/34 < 0 (no E4)
PASS E4 (b0=K=a1=1, L=3/2, e0=1/2): condition (c) holds but I4 = -1/2 < 0
Figure 1 points: P'/P = [-0.1293, -0.1082, -0.0426]
PASS Figure 1: each printed point misses the P-nullcline by more than 0.04
Figure 1: per-capita S-equation along the positive (P, I) curve: min -4.907 max -1.384
PASS Figure 1: S-equation has no sign change along the coexistence curve (no positive equilibrium)
PASS Corollary 2: bound S0^(1-r)/((1-r)c) at S0=16 is 8 (r=1/2) < 32/3 (r=1/4): not increasing in r
PASS Corollary 2: the bound increases in r exactly when S0 < e^(1/(1-r)) (spot checks)
pure predation S' = -S^r, S0 = 20: t_ext(0.2) = 13.7320, t_ext(0.8) = 9.1028
PASS Corollary 2, exact limit S' = -d0 P S^r: t_ext(r=0.2) > t_ext(r=0.8)
full model (b0=0.01,K=50,L=30,k1=0.1,d0=1,d2=a2=0.001,S0=20,I0=0,P0=2): t_ext(0.2)=5.247268, t_ext(0.8)=4.182705
PASS Corollary 2, full model: run stays in 0<S<L, P>=2; t_ext(0.2) > t_ext(0.8) (RK4, h=1e-3 and 5e-4 agree)
ALL PASS
```
