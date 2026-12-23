# Second reading X18-1 (independent reader, 2026-12-23): certified isolation of the positive zeros of
# S_{a,b}(alpha) (order-6 Birkhoff coefficient / 4) for the triples (1,2,-3), (1,3,-4), (2,3,-5).
# Interval arithmetic (mpmath.iv, 80 bits). Covers (0,0.05] and [10,inf) by analytic tail enclosures,
# [0.05,0.95] and [1.05,10] by adaptive bisection of S, [0.95,1.05] by G = S*(w_a+w_b-w_c) (pole at alpha = 1 removed),
# undecided cells by a certified derivative sign + endpoint sign change, then bisection to width < 1e-9.
# Run: python3 sr_cert.py

import sys
from mpmath import iv, mp, mpf, findroot, log
iv.prec=80; mp.prec=80
trip={ '12':(1,2,3,4,5,lambda b:(b[1],b[2],b[3],b[4],b[5])), }
def mk(a,b):
    c=a+b  # |c|
    # S terms as functions of p(n)=n^al; pairs: {a,b}->r=c,|a-b|; {a,-c}->r=b,|a+c|; {b,-c}->r=a,|b+c|
    def S(al, lib):
        p=lambda n: lib.power(n,al) if n!=1 else (al*0+1)
        E=p(a)+p(b)+p(c)
        s=1/(E-2*p(a))+1/(E-2*p(b))+1/(E-2*p(c))
        s+=2/(p(c)-p(abs(a-b))) + 2/(p(b)-p(a+c)) + 2/(p(a)-p(b+c))
        return s
    def G(al,lib):  # S * (p(a)+p(b)-p(c)) , regular at alpha=1
        p=lambda n: lib.power(n,al) if n!=1 else (al*0+1)
        E=p(a)+p(b)+p(c); d=p(a)+p(b)-p(c)
        s=(1/(E-2*p(a))+1/(E-2*p(b)))*d+1
        s+=(2/(p(c)-p(abs(a-b))) + 2/(p(b)-p(a+c)) + 2/(p(a)-p(b+c)))*d
        return s
    def dS(al,lib):
        p=lambda n: lib.power(n,al) if n!=1 else (al*0+1)
        q=lambda n: lib.power(n,al)*lib.log(n) if n!=1 else al*0
        E=p(a)+p(b)+p(c); dE=q(a)+q(b)+q(c)
        s=0
        for x in (a,b,c):
            D=E-2*p(x); s-= (dE-2*q(x))/(D*D)
        for (r,m) in ((c,abs(a-b)),(b,a+c),(a,b+c)):
            D=p(r)-p(m); s-= 2*(q(r)-q(m))/(D*D)
        return s
    return S,G,dS


from mpmath import iv, mpf
def cover(S,G,dS,lo,hi,mode,tol=1e-4):
    f=S if mode=='S' else G
    stack=[(mpf(lo),mpf(hi))]; pos=neg=0; und=[]
    while stack:
        l,h=stack.pop(); v=f(iv.mpf([l,h]),iv)
        if v.a>0: pos+=1; continue
        if v.b<0: neg+=1; continue
        if h-l<tol: und.append((l,h)); continue
        m=(l+h)/2; stack+=[(l,m),(m,h)]
    und.sort(key=lambda t:t[0]); mer=[]
    for l,h in und:
        if mer and l==mer[-1][1]: mer[-1]=(mer[-1][0],h)
        else: mer.append((l,h))
    return pos,neg,mer
def refine(S,dS,l,h,w=1e-9):
    d=dS(iv.mpf([l,h]),iv); assert d.a>0 or d.b<0, 'derivative not certified'
    sl=S(iv.mpf([l,l]),iv); sh=S(iv.mpf([h,h]),iv)
    assert (sl.b<0 and sh.a>0) or (sl.a>0 and sh.b<0)
    while h-l>w:
        m=(l+h)/2; sm=S(iv.mpf([m,m]),iv)
        if sm.a>0 or sm.b<0:
            if (sm.a>0)==(sl.a>0): l,sl=m,sm
            else: h,sh=m,sm
        else: raise Exception('mid undecided')
    return l,h,d
for (a,b) in [(1,2),(1,3),(2,3)]:
    S,G,dS=mk(a,b)
    print('triple',a,b,-(a+b))
    for lo,hi,mode in [(0.05,0.95,'S'),(0.95,1.05,'G'),(1.05,10,'S')]:
        pos,neg,mer=cover(S,G,dS,lo,hi,mode)
        print(' seg',lo,hi,mode,'pos',pos,'neg',neg,'undecided',[(float(l),float(h)) for l,h in mer])
        for l,h in mer:
            L,H,d=refine(S,dS,l,h)
            print('   zero in [%.12f, %.12f] width %.1e, dS in [%.4f,%.4f]'%(float(L),float(H),float(H-L),float(d.a),float(d.b)))
    # G sign at 1 check separately: G>0 on [0.95,1.05] means sign S = sign(1+2^a-3^a)


from mpmath import exp, log
def tails(a,b,eps=0.05,A=10):
    c=a+b
    # small alpha: S = B + C/alpha on (0,eps]
    I=iv.mpf([0,eps])
    p=lambda n: iv.exp(I*iv.log(n))
    E=p(a)+p(b)+p(c)
    B=1/(E-2*p(a))+1/(E-2*p(b))+1/(E-2*p(c))
    C=iv.mpf(0)
    for (r,m) in ((c,abs(a-b)),(b,a+c),(a,b+c)):
        L1=iv.log(r); L2=iv.log(m) if m!=1 else iv.mpf(0)
        Lmax=iv.log(max(r,m))
        t=iv.mpf([1, exp(eps*float(Lmax.b)*1.0000001)])
        C+=2/((L1-L2)*t)
    small_ok = (C.b<0) and (B.b + C.b/eps < 0)
    # large alpha >= A: c^alpha * S, with ratio intervals
    rho=lambda n: iv.mpf([0,(mpf(n)/c)**A]) if n<c else (iv.mpf(1) if n==c else None)
    sig=lambda n: iv.mpf([0,(mpf(c)/n)**A])
    T=iv.mpf(0)
    ra,rb=rho(a),rho(b)
    for x in (a,b,c):
        T+=1/(ra+rb+1-2*(rho(x)))
    for (r,m) in ((c,abs(a-b)),(b,a+c),(a,b+c)):
        if m<=c: T+=2/(rho(r)-rho(m))
        else:
            s=sig(m); T+=2*s/(rho(r)*s-1)
    large_ok = T.a>0
    return small_ok, B, C, large_ok, T
for (a,b) in [(1,2),(1,3),(2,3)]:
    print((a,b,-(a+b)), tails(a,b))
