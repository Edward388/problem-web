"""Second checker (uninvolved) for arXiv:2510.02140v1, Theorem 2, kappa = 1.
Exact rational arithmetic (fractions) for item 2; exact invariant argument plus an RK4
integration (floats, step 1e-4) for item 1. Run: python3 -I check2.py"""
from fractions import Fraction as F
import math

def J(k,a,q,r):   # eq. (9): -(q+r k^2)/(2(a-k)), needs k>a
    return (q + r*k*k) / (2*(k - a))
def dJ(k,a,q,r):  # eq. (10)
    return (r*k*k - 2*a*r*k - q) / (2*(a - k)**2)

def item2(k1,k2,a,q,r,gamma,kstar_sq):
    k=k1*k2; assert k>a
    C=k1*k1-k2*k2; c=2*C*C-C*C           # Definition 5 with kappa=1: c = C^2
    d=(k1+k2)**2; assert d>=gamma and gamma>max(0,4*a) and a>=0
    grad2=dJ(k,a,q,r)**2*(k1*k1+k2*k2)    # ||grad_k1||^2+||grad_k2||^2
    # J_min = J(k*) with k* = a+sqrt(a^2+q/r); here k* is rational (passed squared check)
    kstar=a+F(math.isqrt(int(kstar_sq)))   # exact for the chosen data
    assert (kstar-a)**2==a*a+q/r and dJ(kstar,a,q,r)==0
    gap=J(k,a,q,r)-J(kstar,a,q,r)
    mu2=(r/4)**2*(4*c+gamma*gamma)/(gamma-4*a)**2   # mu_gamma^2 (a>=0 branch), exact
    # compare grad2 >= mu*gap  <=>  grad2^2 >= mu^2 gap^2 (both sides >=0)
    lhs=grad2; rhs2=mu2*gap*gap
    holds = lhs*lhs >= rhs2
    ratio=float(lhs)/float(gap)
    # also the corollary-1 constant r/4*min(1,gamma/(gamma-4a)) = r/4 for a>=0
    return dict(k=k,c=float(c),d=float(d),grad2=float(lhs),gap=float(gap),
                mu=math.sqrt(float(mu2)),mu_gap=math.sqrt(float(rhs2)),ratio=ratio,
                printed_gPL_holds=holds, cor1_holds=(lhs>=r/4*gap))

a,q,r=F(1),F(3),F(1)
print("item2 A:",item2(F(100),F(1,2),a,q,r,F(16),4))
print("item2 B:",item2(F(10),F(10),a,q,r,F(41,10),4))

# item 1: a=1,q=3,r=1,gamma=16. Start k1=k2=sqrt(5): k=5, d=(2 sqrt5)^2=20>=16.
# On the line k1=k2=w the flow stays (k1'=k2'), d=4k, k'=-2 w^2 J'(k) = -2k J'(k) <0 for k>3,
# k*=3 is an equilibrium, so k(t) decreases to 3 and d(t)=4k(t) -> 12 < 16; crosses 16 at k=4.
def flow(k1,k2,a,q,r,h,T):
    def fld(x,y):
        g=float(dJ(x*y,a,q,r)); return (-g*y,-g*x)
    t=0.0; cross=None; d0=(k1+k2)**2
    while t<T:
        a1=fld(k1,k2); a2=fld(k1+h/2*a1[0],k2+h/2*a1[1]); a3=fld(k1+h/2*a2[0],k2+h/2*a2[1]); a4=fld(k1+h*a3[0],k2+h*a3[1])
        k1+=h/6*(a1[0]+2*a2[0]+2*a3[0]+a4[0]); k2+=h/6*(a1[1]+2*a2[1]+2*a3[1]+a4[1]); t+=h
        if cross is None and (k1+k2)**2<16: cross=t
    return dict(d0=d0,cross_time_d_below_16=cross,final_k=k1*k2,final_d=(k1+k2)**2,final_c=(k1*k1-k2*k2)**2)
print("item1 balanced:",flow(math.sqrt(5),math.sqrt(5),1,3,1,1e-3,40.0))
# a non-degenerate start (c>0): k1^2-k2^2 = 1, (k1+k2)^2 = 20
s=math.sqrt(20); dl=1/s
print("item1 c=1:",flow((s+dl)/2,(s-dl)/2,1,3,1,1e-3,40.0), "predicted d_inf =",6+math.sqrt(36+1))
