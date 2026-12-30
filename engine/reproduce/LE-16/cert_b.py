"""Second check of arXiv:2611.31804v1 Theorem 3 at a scalar instance (exact rationals).
n_x=n_u=1, N=2 path graph (Laplacian eigenvalues 0, 2), so lambda_2=lambda_N=2.
Definitions read from the paper: (6) P = Q + K'RK + gamma (A - lam B K)' P (A - lam B K);
A_i = sqrt(gamma) A, B_i = sqrt(gamma) lam B; (7) X = I + Acl X Acl'; (8) G = (R + B_i'P B_i)K - B_i'P A_i;
(9) grad = (1/(N-1)) sum 2 G X.  gamma = 1, Sigma = I.
"""
from fractions import Fraction as F
import math, sys
A=F(0); B=F(10); Q=F(1,1000); R=F(10); K=F(1,100); lam=F(2); g=F(1); M=F(11,2)
def Pof(K):
    acl=A-lam*B*K; assert g*acl*acl<1
    return (Q+R*K*K)/(1-g*acl*acl)
def Xof(K):
    acl=A-lam*B*K   # sign of Acl irrelevant in scalar Lyapunov (squared)
    return 1/(1-g*acl*acl)
Bi=lam*B  # sqrt(gamma)=1
Ai=A
P=Pof(K); X=Xof(K)
G=(R+Bi*P*Bi)*K-Bi*P*Ai
grad=2*G*X
# optimum: P(K) >= Q (numerator >= Q, denominator <= 1), equality iff K=0 (A=0); so K*=0, J*=Q
Kst=F(0); Jst=Pof(Kst); Xst=Xof(Kst)
assert Jst==Q
# brute check of K*=0 on a grid
grid=[F(j,100000) for j in range(-4999,5000,7)]
assert min(Pof(k) for k in grid)>=Jst
# derivative check of (9): dP/dK = 2K(R+(lam B)^2 Q)/(1-(lam B K)^2)^2 for A=0
dPdK=2*K*(R+(lam*B)**2*Q)/(1-(lam*B*K)**2)**2
print("J(K)=",P,float(P)," J*=",Jst," J/J*=",P/Jst,float(P/Jst)," <= M:",P<=M*Jst)
print("X_K=",X," X*=",Xst)
print("G=",G,float(G)," grad=",grad,float(grad)," exact dJ/dK=",dPdK," equal:",grad==dPdK)
print("Step ||G||<=max||P||: ||G||=",float(G)," ||P||=",float(P)," holds:",abs(G)<=P," factor ||G||/||P|| =",G/P,float(G/P))
gap=P-Jst
print("J-J*=",gap,float(gap)," ||grad||^2=",grad**2,float(grad**2)," ratio (J-J*)/||grad||^2=",gap/grad**2,float(gap/grad**2))
# (25)
dk=abs(K-Kst)
r1=gap/(R*X); r2=gap/R
print("(25): ||K-K*||^2=",dk**2," bound1^2=",r1,float(r1)," bound2^2=",r2,float(r2)," holds:",dk**2<=r1<=r2)
# (28) for a given s=c/(c-2)
Xres=G*(Xst-X)
lhs28=Xres**2
def rhs28(s):
    base=(2*1*lam*B*Jst)**2/(R*Q**5)   # (2 sqrt(g) lamN B J*/(R^1/2 Q^5/2))^2
    return base*s**7*P**5*gap
print("(28): ||Xres||_F^2 =",lhs28,float(lhs28))
for c in [F(10**9),F(100),F(20),F(14),F(13),F(10),F(4)]:
    s=c/(c-2); print("  c=",c," s=",float(s)," RHS(28)=",float(rhs28(s))," (28) holds:",lhs28<=rhs28(s))
# (21) and (22)
def lhs21(s): return M**5*(g*lam*B/(R*Q**5))*s**7*Jst**7
def f(mu): return (math.sqrt(float(R)*mu)-1)**2/(4*mu)
for c in [F(10**9),F(100),F(10),F(4),F(3)]:
    s=c/(c-2); L=float(lhs21(s))
    if L>=float(R)/4: print("  c=",c," LHS21=",L," >= sup RHS: (21) infeasible"); continue
    lo,hi=1/float(R),1e12
    for _ in range(300):
        mid=(lo*hi)**0.5 if hi/lo>4 else (lo+hi)/2
        if f(mid)>=L: hi=mid
        else: lo=mid
    mu=hi
    print("  c=",c," LHS(21)=",L," min mu with (21) (and mu>1/R)=",mu," (22) at this mu:",float(gap)<=mu*float(grad**2), " margin mu*||grad||^2 - gap =",mu*float(grad**2)-float(gap))
print("Assumption 3: lambda_N-lambda_2=0 <= positive RHS for every c>2: holds")
print("Assumptions 1,2: path graph on 2 nodes, undirected, spanning tree, real spectrum {0,2}: hold")
