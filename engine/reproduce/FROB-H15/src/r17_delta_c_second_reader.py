
import json,sys
from fractions import Fraction as Fr
cur={c['id']:c for c in json.load(open(sys.argv[1]))}
def gmul(a,b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def gadd(a,b): return (a[0]+b[0],a[1]+b[1])
def gsub(a,b): return (a[0]-b[0],a[1]-b[1])
def gdiv(a,b):
    n=b[0]*b[0]+b[1]*b[1]; c=gmul(a,(b[0],-b[1])); return (Fr(c[0],n),Fr(c[1],n))
def jinv(e):
    e1,e2,e3=[tuple(map(Fr,z)) for z in e]
    lam=gdiv(gsub(e3,e1),gsub(e2,e1))
    l2=gmul(lam,lam); t=gadd(gsub(l2,lam),(1,0))  # lam^2-lam+1
    num=gmul((256,0),gmul(t,gmul(t,t)))
    om=gsub((1,0),lam); den=gmul(l2,gmul(om,om))
    return gdiv(num,den)
for k in (82,83):
    e=[tuple(z) for z in cur[k]['e']]; j=jinv(e); print(k,e,'j imag nonzero:',j[1]!=0, 'j=',float(j[0]),float(j[1]))
# naive F_{p^2} point counts (pure python, different code path): F_p[i], p=3 mod 4
def cnt_inert(e,p):
    # squares in F_{p^2}: z is square iff z^((p^2-1)/2)=1
    def mul(a,b): return ((a[0]*b[0]-a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p)
    def pw(a,n):
        r=(1,0)
        while n:
            if n&1: r=mul(r,a)
            a=mul(a,a); n>>=1
        return r
    h=(p*p-1)//2; N=1
    for x0 in range(p):
        for x1 in range(p):
            v=(1,0)
            for (u,w) in e: v=mul(v,((x0-u)%p,(x1-w)%p))
            if v==(0,0): N+=1
            elif pw(v,h)==(1,0): N+=2
    return p*p+1-N
def cnt_split(e,p,r):
    N=1
    for x in range(p):
        v=1
        for (u,w) in e: v=v*(x-u-w*r)%p
        N+= 1 if v==0 else (2 if pow(v,(p-1)//2,p)==1 else 0)
    return p+1-N
E=[tuple(z) for z in cur[82]['e']]; F=[tuple(z) for z in cur[83]['e']]
for p in (59,67,71,79,83):
    a,b=cnt_inert(E,p),cnt_inert(F,p); print('inert',p,a,b,a%4,b%4)
for p in (53,61):
    r=next(x for x in range(2,p) if x*x%p==p-1)
    aE,aEb,aF,aFb=cnt_split(E,p,r),cnt_split(E,p,p-r),cnt_split(F,p,r),cnt_split(F,p,p-r)
    print('split',p,'E',aE,aEb,'Ep',aF,aFb)
