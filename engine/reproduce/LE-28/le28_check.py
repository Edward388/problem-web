#!/usr/bin/env python3
"""LE-28: checks for arXiv:2606.17586v1 (prey S, infected prey I, predator P; fear, Allee threshold L, aggregation S^r).
Model (1): S' = b0 S/(1+k1 P) (1-(S+I)/K)(S-L) - d0 S^r P - e0 S I/(1+k2 P)
           I' = e0 S I/(1+k2 P) - d1 I P - a1 I
           P' = d2 S^r P + d3 I P - a2 P
Standard library only. Usage: python3 le28_check.py"""
from fractions import Fraction as Fr
import math

def check(name, ok):
    print(("PASS " if ok else "FAIL ") + name)
    if not ok:
        raise SystemExit(1)

def jac_diag_boundary(b0, K, L, e0, a1, d2, a2, Seq, sqrtS):
    # Jacobian at (Seq,0,0) is upper triangular (I = P = 0); diagonal entries, exact (r = 1/2, sqrtS = Seq^(1/2)):
    l1 = b0*(1 - Seq/K)*(Seq - L) + b0*Seq*((Seq - L)*(-1/K) + (1 - Seq/K))  # d/dS of b0 S (1-S/K)(S-L)
    l2 = e0*Seq - a1
    l3 = d2*sqrtS - a2
    return l1, l2, l3

# A. Theorem 3.1: E1 = (K,0,0) stated stable if L < K < a1/e0 and r < ln(a2/d2)/ln K. Wrong when K < 1.
b0, K, L, e0, a1, d2, a2, r = Fr(3), Fr(1,4), Fr(-1), Fr(1), Fr(1), Fr(1), Fr(1,16), Fr(1,2)
hyp = (L < K < a1/e0) and (float(r) < math.log(a2/d2)/math.log(K))
l = jac_diag_boundary(b0, K, L, e0, a1, d2, a2, K, Fr(1,2))
print("Thm 3.1 example: eigenvalues at E1 =", [str(v) for v in l])
check("Thm 3.1 hypotheses hold (L<K<a1/e0, r=1/2 < ln(a2/d2)/ln K = 2)", hyp)
check("Thm 3.1 conclusion fails: eigenvalue d2 K^r - a2 = 7/16 > 0 (E1 unstable)", l == (Fr(-15,4), Fr(-3,4), Fr(7,16)))

# Theorem 3.2: E2 = (L,0,0), same defect for L < 1.
K2, L2 = Fr(1,16), Fr(1,4)
hyp = (K2 < L2 < a1/e0) and (float(r) < math.log(a2/d2)/math.log(L2))
l = jac_diag_boundary(b0, K2, L2, e0, a1, d2, a2, L2, Fr(1,2))
print("Thm 3.2 example: eigenvalues at E2 =", [str(v) for v in l])
check("Thm 3.2 hypotheses hold (K<L<a1/e0, r=1/2 < ln(a2/d2)/ln L = 2)", hyp)
check("Thm 3.2 conclusion fails: eigenvalue d2 L^r - a2 = 7/16 > 0 (E2 unstable)", l == (Fr(-9,4), Fr(-3,4), Fr(7,16)))

# B. E3 = (S3, 0, P3), S3 = (a2/d2)^(1/r). Printed B has (S3/K - L) where the equilibrium equation gives (S3 - L).
b0, K, L = Fr(3), Fr(4), Fr(1)
sq = Fr(3,2)                      # a2/d2 with d2 = 1, r = 1/2, so S3^(1/2) = 3/2
S3 = sq**2
B_printed = b0*S3*(1 - S3/K)*(S3/K - L)
B_true = b0*S3*(1 - S3/K)*(S3 - L)
d0, k1 = Fr(1), Fr(0)
P3 = B_true/(d0*sq)
resS = b0*S3/(1 + k1*P3)*(1 - S3/K)*(S3 - L) - d0*sq*P3
resP = Fr(1)*sq - sq
print("E3 example: printed B =", B_printed, " true B =", B_true, " P3 =", P3)
check("E3: printed B < 0 (printed test says no E3)", B_printed == Fr(-1323,1024))
check("E3: (9/4, 0, 315/128) is an exact equilibrium with P3 > 0 (residuals 0)", P3 == Fr(315,128) and resS == 0 and resP == 0)

# C. E4 = (a1/e0, I4, 0). Printed I4 is right; the four feasibility conditions (a)-(d) are not.
def I4_direct(b0, K, L, e0, a1):
    S = a1/e0
    return b0*(S - L)*(K - S)/(K*e0 + b0*(S - L))
def residual_E4(b0, K, L, e0, a1):
    S, I = a1/e0, I4_direct(b0, K, L, e0, a1)
    return b0*S*(1 - (S + I)/K)*(S - L) - e0*S*I, e0*S*I - a1*I
def conds(b0, K, L, e0, a1):
    # conditions (a)-(d) as printed (L != 0)
    c2 = L < a1 + e0**2*K/b0
    return dict(a=(a1/L < e0 < a1/K) and c2, b=(a1/K < e0 < a1/L) and c2,
                c=(e0 < a1/K) and (e0 < a1/L) and (L > a1 + e0**2*K/b0),
                d=(e0 > a1/K) and (e0 > a1/L) and (L > a1 + e0**2*K/b0))
table1 = dict(b0=Fr(3), K=Fr(4), L=Fr(-1), e0=Fr(4), a1=Fr(2,5))
v = I4_direct(**table1)
print("E4, Table 1 values: I4 =", v, " printed conditions:", conds(**table1))
check("E4 (Table 1 values): exact equilibrium with I4 = 1287/1930 > 0, yet none of (a)-(d) holds",
      residual_E4(**table1) == (0, 0) and v == Fr(1287,1930) and not any(conds(**table1).values()))
ex = dict(b0=Fr(3), K=Fr(4), L=Fr(-1), e0=Fr(1,20), a1=Fr(2,5))
v = I4_direct(**ex)
print("E4, e0 = 1/20: I4 =", v, " printed conditions:", conds(**ex))
check("E4 (e0 = 1/20): condition (a) holds but I4 = -135/34 < 0 (no E4)", conds(**ex)["a"] and v == Fr(-135,34))
ex = dict(b0=Fr(1), K=Fr(1), L=Fr(3,2), e0=Fr(1,2), a1=Fr(1))
v = I4_direct(**ex)
check("E4 (b0=K=a1=1, L=3/2, e0=1/2): condition (c) holds but I4 = -1/2 < 0", conds(**ex)["c"] and v == Fr(-1,2))

# D. Figure 1: Table 1 values with k1 = 1.5 (r = 1/2, L = -1). Printed equilibria are not equilibria; none exists.
q = dict(b0=3.0, r=0.5, e0=4.0, K=4.0, L=-1.0, a1=0.4, a2=0.8, d0=0.7, d1=0.7, d2=0.4, d3=0.4, k1=1.5, k2=0.85)
pts = [(0.1472, 1.2931, 0.1561), (0.4192, 1.0820, 0.7768), (2.1543, 0.4258, 2.7294)]
pc = [q["d2"]*S**q["r"] + q["d3"]*I - q["a2"] for S, I, P in pts]
print("Figure 1 points: P'/P =", [round(x, 4) for x in pc])
check("Figure 1: each printed point misses the P-nullcline by more than 0.04", all(x < -0.04 for x in pc))
def Sres(I):
    S = ((q["a2"] - q["d3"]*I)/q["d2"])**(1/q["r"])
    A, B, C = q["d1"]*q["k2"], q["d1"] + q["a1"]*q["k2"], q["a1"] - q["e0"]*S
    P = (-B + math.sqrt(B*B - 4*A*C))/(2*A)
    return (q["b0"]/(1 + q["k1"]*P)*(1 - (S + I)/q["K"])*(S - q["L"]) - q["d0"]*S**(q["r"] - 1)*P
            - q["e0"]*I/(1 + q["k2"]*P))
Imax = (q["a2"] - q["d2"]*(q["a1"]/q["e0"])**q["r"])/q["d3"]
N = 100000
vals = [Sres(1e-9 + (Imax - 2e-9)*i/N) for i in range(N + 1)]
print("Figure 1: per-capita S-equation along the positive (P, I) curve: min %.3f max %.3f" % (min(vals), max(vals)))
check("Figure 1: S-equation has no sign change along the coexistence curve (no positive equilibrium)", max(vals) < 0)

# E. Corollary 2: "smaller r leads to faster extinction".
c, S0 = Fr(1), Fr(16)
bound = {Fr(1,2): Fr(8), Fr(1,4): Fr(32,3)}   # S0^(1-r)/((1-r) c): 4/(1/2) = 8 and 8/(3/4) = 32/3
check("Corollary 2: bound S0^(1-r)/((1-r)c) at S0=16 is 8 (r=1/2) < 32/3 (r=1/4): not increasing in r",
      bound[Fr(1,2)] < bound[Fr(1,4)] and 4**2 == 16 and 8**4 == 16**3)
def bound_increasing(S0, r):  # d/dr of S0^(1-r)/(1-r) has the sign of 1 - (1-r) ln S0
    return 1 - (1 - r)*math.log(S0) > 0
check("Corollary 2: the bound increases in r exactly when S0 < e^(1/(1-r)) (spot checks)",
      bound_increasing(2.0, 0.5) and not bound_increasing(16.0, 0.5) and bound_increasing(math.e**2*0.99, 0.5)
      and not bound_increasing(math.e**2*1.01, 0.5))
te = {rr: 20.0**(1 - rr)/(1 - rr) for rr in (0.2, 0.8)}
print("pure predation S' = -S^r, S0 = 20: t_ext(0.2) = %.4f, t_ext(0.8) = %.4f" % (te[0.2], te[0.8]))
check("Corollary 2, exact limit S' = -d0 P S^r: t_ext(r=0.2) > t_ext(r=0.8)", te[0.2] > te[0.8])
def t_ext(rr, h):
    p = dict(b0=0.01, K=50.0, L=30.0, k1=0.1, d0=1.0, d2=0.001, a2=0.001)
    def f(u, P):
        S = max(u, 0.0)**(1/(1 - rr))
        du = (1 - rr)*(p["b0"]*S**(1 - rr)/(1 + p["k1"]*P)*(1 - S/p["K"])*(S - p["L"]) - p["d0"]*P)
        return du, (p["d2"]*S**rr - p["a2"])*P
    u, P, t, Pmin, Smax = 20.0**(1 - rr), 2.0, 0.0, 2.0, 20.0
    while True:
        a1_, b1_ = f(u, P); a2_, b2_ = f(u + h/2*a1_, P + h/2*b1_)
        a3_, b3_ = f(u + h/2*a2_, P + h/2*b2_); a4_, b4_ = f(u + h*a3_, P + h*b3_)
        un = u + h/6*(a1_ + 2*a2_ + 2*a3_ + a4_); Pn = P + h/6*(b1_ + 2*b2_ + 2*b3_ + b4_)
        if un <= 0:
            return t + h*u/(u - un), Pmin, Smax
        u, P, t = un, Pn, t + h
        Pmin, Smax = min(Pmin, P), max(Smax, u**(1/(1 - rr)))
res = {rr: t_ext(rr, 1e-3) for rr in (0.2, 0.8)}
res2 = {rr: t_ext(rr, 5e-4)[0] for rr in (0.2, 0.8)}
print("full model (b0=0.01,K=50,L=30,k1=0.1,d0=1,d2=a2=0.001,S0=20,I0=0,P0=2): t_ext(0.2)=%.6f, t_ext(0.8)=%.6f"
      % (res[0.2][0], res[0.8][0]))
check("Corollary 2, full model: run stays in 0<S<L, P>=2; t_ext(0.2) > t_ext(0.8) (RK4, h=1e-3 and 5e-4 agree)",
      all(res[rr][2] < 30 and res[rr][1] >= 2.0 - 1e-12 for rr in res) and res[0.2][0] > res[0.8][0] + 1
      and all(abs(res[rr][0] - res2[rr]) < 1e-4 for rr in res))
print("ALL PASS")
