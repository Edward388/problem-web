"""Bow-tie (b) bond-percolation threshold polynomial, derived from the criterion of Ziff and Scullard,
"Exact bond percolation thresholds in two dimensions", J. Phys. A 39 (2006) 15083, arXiv:cond-mat/0610813.

Criterion (their eq. "criterion"): P(A,B,C all connected) = P(no two of A,B,C connected), on one generator cell.
We compute both sides by enumerating every bond state of the cell, in exact integer arithmetic in Z[p][s] with
s = sqrt(1-p); a doubled bond is combined with Wierman's trick (each half occupied with probability 1 - s), and s is
eliminated by (A + B s)(A - B s) = A^2 - (1-p) B^2.  Trivial factors p and 1-p are removed.

Controls: lattice (a) (Wierman) and lattice (d) (martini-A) of their table are reproduced exactly.
Run: python3 bowtie_b_derive.py   (standard library only, a few seconds)
"""
import itertools, functools

def pm(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return r
def pa(a,b,c=1):
    n=max(len(a),len(b)); a=a+[0]*(n-len(a)); b=b+[0]*(n-len(b)); return [x+c*y for x,y in zip(a,b)]
def tr(a):
    while len(a)>1 and a[-1]==0: a=a[:-1]
    return a
# elements of Z[p][s]: pair (A,B) meaning A + B s, s^2 = 1 - p
def m(x,y): A,B=x; C,D=y; return (tr(pa(pm(A,C),pm(pm(B,D),[1,-1]))), tr(pa(pm(A,D),pm(B,C))))
def a(x,y,c=1): return (tr(pa(x[0],y[0],c)), tr(pa(x[1],y[1],c)))
ONE=([1],[0]); P=([0,1],[0]); W=([1],[-1])          # W = 1 - s (Wierman's half bond)
def par(x,y): return a(a(x,y),m(x,y),-1)              # two bonds in parallel
def martini(p1,p2,p3,r1,r2,r3):
    T=lambda *xs: functools.reduce(m,xs,ONE); s=ONE
    for c,t in ((-1,T(p1,p2,r3)),(-1,T(p2,p3,r1)),(-1,T(p1,p3,r2)),(-1,T(p1,p2,r1,r2)),(-1,T(p1,p3,r1,r3)),(-1,T(p2,p3,r2,r3)),(1,T(p1,p2,p3,r1,r2)),(1,T(p1,p2,p3,r1,r3)),(1,T(p1,p2,p3,r2,r3)),(1,T(p1,p2,r1,r2,r3)),(1,T(p1,p3,r1,r2,r3)),(1,T(p2,p3,r1,r2,r3)),(-2,T(p1,p2,p3,r1,r2,r3))):
        s=a(s,t,c)
    return s
def elim(x): A,B=x; return tr(pa(pm(A,A),pm(pm(B,B),[1,-1]),-1))
def prim(c):
    import math; g=0
    for t in c: g=math.gcd(g,abs(t))
    c=[t//g for t in c]; return c if c[0]>0 else [-t for t in c]
def factor_out(c,f):
    """divide c by f if exact (integer long division from the top)"""
    c=c[:]; q=[0]*(len(c)-len(f)+1)
    for i in range(len(q)-1,-1,-1):
        if c[i+len(f)-1]%f[-1]: return None
        q[i]=c[i+len(f)-1]//f[-1]
        for j,t in enumerate(f): c[i+j]-=q[i]*t
    return q if not any(c) else None
def roots01(c):
    from fractions import Fraction as F
    ev=lambda x:sum(t*x**i for i,t in enumerate(c)); N=4000; out=[]
    for i in range(N):
        x,y=F(i,N),F(i+1,N)
        if ev(x)==0: out.append(float(x))
        elif ev(x)*ev(y)<0:
            for _ in range(30):
                z=(x+y)/2
                if ev(x)*ev(z)<=0: y=z
                else: x=z
            out.append(round(float(x),6))
    return out

Q=lambda x: a(ONE,x,-1)
def crit(edges):
    """edges: list of (u,v,prob). returns P(all of A,B,C connected) - P(none of them pairwise connected) in Z[p][s]."""
    tot=([0],[0])
    for st in itertools.product((0,1),repeat=len(edges)):
        par={}
        def f(x):
            while par.get(x,x)!=x: x=par[x]
            return x
        w=ONE
        for (u,v,pr),o in zip(edges,st):
            w=m(w,pr if o else Q(pr))
            if o: par[f(u)]=f(v)
        roots={f('A'),f('B'),f('C')}
        if len(roots)==1: tot=a(tot,w)
        elif len(roots)==3: tot=a(tot,w,-1)
    return tot
def show(name,edges):
    x=crit(edges); e=prim(elim(x)) if any(x[1]) else prim(x[0])
    for fct in ([0,1],[1,-1]):
        while True:
            q=factor_out(e,fct)
            if q is None: break
            e=prim(q)
    printed=[1,-1,0,-2,-4,-4,15,13,-36,19,1,1]; flipped=printed[:10]+[-1,-1]
    tag=' <== equals the printed polynomial' if e==printed else ' <== the printed polynomial with the signs of p^10 and p^11 flipped' if e==flipped else ''
    print(f'{name}\n   deg {len(e)-1} {e} roots in [0,1] {roots01(e)}{tag}')
def cell(p1,p2,p3,r1,r2,r3,extra=None):
    E=[]
    for t,i,pr in (('A','a',p1),('B','b',p2),('C','c',p3)):
        if pr is not None: E.append((t,i,pr))
    E+= [('b','c',r1),('a','c',r2),('a','b',r3)]
    if extra: E.append(extra)
    return E
# A generator: contract the spoke at one terminal by naming inner vertex = terminal
def gen_A(apex):  # apex terminal whose spoke is contracted
    ren={'A':'a','B':'b','C':'c'}; E=[]
    for (t,i,pr) in cell(P,P,P,P,P,P):
        if t==apex: continue
        E.append((t,i,pr))
    E=[(u if u!=ren[apex] else apex, v if v!=ren[apex] else apex, pr) for (u,v,pr) in E]
    return E
printed=[1,-1,0,-2,-4,-4,15,13,-36,19,1,1]
ev=lambda c,x: sum(t*x**i for i,t in enumerate(c))
print('printed (b): 1 - p - 2p^3 - 4p^4 - 4p^5 + 15p^6 + 13p^7 - 36p^8 + 19p^9 + p^10 + p^11')
print('   f(0) =',ev(printed,0),' f(1) =',ev(printed,1),' roots in [0,1]',roots01(printed),'  (printed threshold: 0.533213)')
show('check (a) Wierman: triangle r1=r2=p, base r3 doubled',[('B','C',P),('A','C',P),('A','B',W)])
show('check (d) A generator alone',gen_A('A'))
for apex in 'ABC':
    for pair in (('A','B'),('A','C'),('B','C')):
        show(f'(b?) A generator, contracted spoke at {apex}, extra doubled bond {pair}',gen_A(apex)+[(pair[0],pair[1],W)])
