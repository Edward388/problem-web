#!/usr/bin/env python3
"""Second check (window 6, r79): first Lyapunov coefficient of the imitative
RPS dynamics with global mutation (Hu, Tian, Zhang, Complexity 2019, 4134105).
Exact arithmetic in Q(sqrt3) with Fractions; standard library only.
Usage: python3 -I l1_check2.py [model]   model in {true, printed}
"""
import sys
from fractions import Fraction as Fr

class Q3:
    # a + b*sqrt(3)
    __slots__=('a','b')
    def __init__(s,a,b=0): s.a=Fr(a); s.b=Fr(b)
    def _c(o): return o if isinstance(o,Q3) else Q3(o)
    def __add__(s,o): o=Q3._c(o); return Q3(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __neg__(s): return Q3(-s.a,-s.b)
    def __sub__(s,o): return s+(-Q3._c(o))
    def __rsub__(s,o): return Q3._c(o)-s
    def __mul__(s,o): o=Q3._c(o); return Q3(s.a*o.a+3*s.b*o.b, s.a*o.b+s.b*o.a)
    __rmul__=__mul__
    def inv(s):
        n=s.a*s.a-3*s.b*s.b
        return Q3(s.a/n,-s.b/n)
    def __truediv__(s,o): return s*Q3._c(o).inv()
    def __rtruediv__(s,o): return Q3._c(o)*s.inv()
    def sign(s):
        # exact sign of a + b sqrt3
        a,b=s.a,s.b
        if b==0: return (a>0)-(a<0)
        if a==0: return (b>0)-(b<0)
        if a>0 and b>0: return 1
        if a<0 and b<0: return -1
        # opposite signs: compare a^2 with 3b^2
        if a*a>3*b*b: return (a>0)-(a<0)
        if a*a<3*b*b: return (b>0)-(b<0)
        return 0
    def __float__(s): return float(s.a)+float(s.b)*3**0.5
    def __repr__(s): return f"({s.a}) + ({s.b})*sqrt3"

N=3  # truncation order
ZERO=Q3(0)
class S:
    # truncated bivariate series sum c[p][q] u^p v^q, p+q<=N
    def __init__(s,d=None): s.d=dict(d or {})
    @staticmethod
    def const(k): return S({(0,0):Q3._c(k)})
    @staticmethod
    def lin(k0,ku,kv): return S({(0,0):Q3._c(k0),(1,0):Q3._c(ku),(0,1):Q3._c(kv)})
    def g(s,p,q): return s.d.get((p,q),ZERO)
    def __add__(s,o):
        o=o if isinstance(o,S) else S.const(o)
        d=dict(s.d)
        for k,v in o.d.items(): d[k]=d.get(k,ZERO)+v
        return S(d)
    __radd__=__add__
    def __neg__(s): return S({k:-v for k,v in s.d.items()})
    def __sub__(s,o): return s+(-(o if isinstance(o,S) else S.const(o)))
    def __rsub__(s,o): return S.const(o)-s
    def __mul__(s,o):
        if not isinstance(o,S): o=S.const(o)
        d={}
        for (p,q),v in s.d.items():
            for (r,t),w in o.d.items():
                if p+q+r+t<=N: d[(p+r,q+t)]=d.get((p+r,q+t),ZERO)+v*w
        return S(d)
    __rmul__=__mul__
    def inv(s):
        a0=s.g(0,0); h=(s-S.const(a0))*(1/a0)  # s = a0(1+h)
        r=S.const(1); hp=S.const(1)
        for k in range(1,N+1):
            hp=hp*h; r=r+((-1)**k)*hp
        return r*(1/a0)
    def __truediv__(s,o): return s*o.inv()

def model(name,c,mu):
    # series in (u,v) = (x-1/3, y-1/3)
    third=Fr(1,3)
    x=S.lin(third,1,0); y=S.lin(third,0,1); z=1-x-y
    if name=='true':
        # payoff matrix rows (R,S,P) = (1,1+c,0),(0,1,1+c),(1+c,0,1); x=R, y=S, z=P
        f1=x+(1+c)*y; f2=y+(1+c)*z; f3=(1+c)*x+z
        xd=x*(y*((f1-f2)/(f1+f2))+z*((f1-f3)/(f1+f3)))
        yd=y*(x*((f2-f1)/(f2+f1))+z*((f2-f3)/(f2+f3)))
    elif name=='printed':
        # equation (14) exactly as printed in the paper
        A1=((2+c)*x+(1+2*c)*y-(1+c))/(-c*x+(1+c)*y+(1+c))
        xd=x*((1-x-y)*(((1-c)*x+(2+c)*y-1)/((1+c)*x+c*y+1))+y*A1)
        yd=y*((1-x-y)*((-x-(1+c)*y+2+c)/(-(1+c)*x-c*y+c))-x*A1)
    else: raise SystemExit('model?')
    xd=xd+(1-3*x)*mu; yd=yd+(1-3*y)*mu
    return xd,yd

def jac(F,G): return [[F.g(1,0),F.g(0,1)],[G.g(1,0),G.g(0,1)]]

def hopf(name,c):
    F,G=model(name,c,0)
    J=jac(F,G)
    tr=J[0][0]+J[1][1]
    mu=tr/6   # mutation adds -3mu to each diagonal entry
    F,G=model(name,c,mu)
    return mu,F,G

def l1(name,c):
    mu,F,G=hopf(name,c)
    eq=(F.g(0,0),G.g(0,0))
    J=jac(F,G); a,b=J[0]; cc,d=J[1]
    assert (a+d).sign()==0
    det=a*d-b*cc
    assert det.b==0 and det.a>0
    # omega = sqrt(det); need det = 3 r^2 or r^2 with r rational
    import math
    def rsqrt(fr):
        n,dd=fr.numerator,fr.denominator
        rn,rd=math.isqrt(n),math.isqrt(dd)
        return Fr(rn,rd) if rn*rn==n and rd*rd==dd else None
    r=rsqrt(det.a)
    if r is not None: om=Q3(r)
    else:
        r=rsqrt(det.a/3); assert r is not None, ('omega not in Q(sqrt3)',det)
        om=Q3(0,r)
    # T columns t1=(1,0), t2=A t1/om ; (u,v)=T(X,Y)
    t11,t21=Q3(1),Q3(0)
    t12,t22=a/om,cc/om
    # substitute into series
    X=S.lin(0,1,0); Y=S.lin(0,0,1)
    U=X*t11+Y*t12; V=X*t21+Y*t22
    def comp(Ser):
        r=S()
        for (p,q),v in Ser.d.items():
            if (p,q)==(0,0): continue
            term=S.const(v)
            for _ in range(p): term=term*U
            for _ in range(q): term=term*V
            r=r+term
        return r
    Fc,Gc=comp(F),comp(G)
    dt=t11*t22-t12*t21
    i11,i12,i21,i22=t22/dt,-t12/dt,-t21/dt,t11/dt
    f=Fc*i11+Gc*i12; g=Fc*i21+Gc*i22
    # check canonical linear part
    assert (f.g(1,0)).sign()==0 and (g.g(0,1)).sign()==0
    assert (f.g(0,1)+om).sign()==0 and (g.g(1,0)-om).sign()==0
    fxx,fxy,fyy=2*f.g(2,0),f.g(1,1),2*f.g(0,2)
    gxx,gxy,gyy=2*g.g(2,0),g.g(1,1),2*g.g(0,2)
    fxxx,fxyy=6*f.g(3,0),2*f.g(1,2)
    gxxy,gyyy=2*g.g(2,1),6*g.g(0,3)
    A=(fxxx+fxyy+gxxy+gyyy)*Fr(1,16) + (fxy*(fxx+fyy)-gxy*(gxx+gyy)-fxx*gxx+fyy*gyy)/(16*om)
    return dict(mu=mu,eq=eq,J=J,omega=om,a=A)

if __name__=='__main__':
    name=sys.argv[1] if len(sys.argv)>1 else 'true'
    def paper_a(c): return Fr(27)*(c**3+4*c**2+2*c-3)/(16*(c+2)**3)
    cs=[Fr(k,20) for k in range(1,20)]+[Fr(61,100),Fr(618,1000),Fr(619,1000),Fr(62,100),Fr(1),Fr(3,2)]
    for c in cs:
        r=l1(name,c)
        print(f"c={str(c):8s} mu_H={float(r['mu']):+.6f} eq_resid=({float(r['eq'][0]):.1e},{float(r['eq'][1]):.1e}) "
              f"omega={float(r['omega']):.6f} l1={float(r['a']):+.6e} sign={r['a'].sign():+d} "
              f"paper_a(c)={float(paper_a(c)):+.6e} sign={(paper_a(c)>0)-(paper_a(c)<0):+d}")
    if len(sys.argv)>2:
        c=Fr(sys.argv[2]); print(l1(name,c))
