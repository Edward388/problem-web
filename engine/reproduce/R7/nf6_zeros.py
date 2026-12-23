# Closed-form numerator N_{a,b}(alpha) as an exponential polynomial sum c_n n^alpha (integer c_n);
# Descartes-Laguerre sign-change bound, sign scan on (0,25], tail bound, Taylor at 0, cross-values at the roots,
# and a scan of quartic resonances (order 4) for |k| <= 14.
# Run: python3 nf6_zeros.py

import itertools, math
def mul(p,q):
    r={}
    for b1,c1 in p.items():
        for b2,c2 in q.items():
            r[b1*b2]=r.get(b1*b2,0)+c1*c2
    return {b:c for b,c in r.items() if c}
def add(p,q,s=1):
    r=dict(p)
    for b,c in q.items(): r[b]=r.get(b,0)+s*c
    return {b:c for b,c in r.items() if c}
def W(n): return {abs(n):1}
def numer(a,b):
    c=-(a+b); xs=[a,b,c]
    D=[]; wts=[]
    for i in range(3):
        o=[xs[j] for j in range(3) if j!=i]
        D.append(add(add(W(o[0]),W(o[1])),W(xs[i]),-1)); wts.append(1)
    for i,j in itertools.combinations(range(3),2):
        zz=[t for t in range(3) if t not in (i,j)][0]
        D.append(add(W(xs[zz]),W(xs[i]-xs[j]),-1)); wts.append(2)
    N={}
    for i in range(6):
        p={1:wts[i]}
        for j in range(6):
            if j!=i: p=mul(p,D[j])
        N=add(N,p)
    return N,D
def ev(p,al): return sum(c*b**al for b,c in p.items())
import os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'nf6c_lib.py')).read())
import math
tri=[(1,2),(1,3),(2,3),(1,4)]
Ns={t:numer(*t)[0] for t in tri}
for t,N in Ns.items():
    items=sorted(N.items()); bmax,cmax=items[-1]
    rest=sum(abs(c) for b,c in items[:-1]); b2=items[-2][0]
    # for al>=a0: |cmax| bmax^al > rest*b2^al  <=> al > log(rest/|cmax|)/log(bmax/b2)
    a0=math.log(rest/abs(cmax))/math.log(bmax/b2)
    # Taylor at 0: derivatives sum c (ln b)^m
    der=[sum(c*math.log(b)**m for b,c in items) for m in range(4)]
    # bisection root in (0,1)
    f=lambda al: sum(c*b**al for b,c in items)
    lo,hi=0.2,0.9
    sl=f(lo)
    # find bracket by scan
    xs=[0.001+i*0.0005 for i in range(1998)]
    br=[(xs[i],xs[i+1]) for i in range(len(xs)-1) if f(xs[i])*f(xs[i+1])<0]
    r=None
    if br:
        lo,hi=br[0]
        for _ in range(60):
            m=(lo+hi)/2
            if f(lo)*f(m)<=0: hi=m
            else: lo=m
        r=(lo+hi)/2
    print(t,'tail sign const for al>',round(a0,3),'lead coef',cmax,'Taylor@0',[round(d,4) for d in der],'f(1.999)',f(1.999),'f(2.001)',f(2.001),'root in (0,1):',r)
    Ns[t]=(N,r)
# cross check: other triples at each root
for t,(N,r) in Ns.items():
    print('root of',t,r,' values of other numerators there:',[ (u, sum(c*b**r for b,c in Ns[u][0].items())) for u in Ns if u!=t])
# quartic resonances: f(al)=|k1|^al+|k2|^al-|k3|^al-|k4|^al, k1+k2=k3+k4, nontrivial, |k|<=K
K=14
grid_hi=[1.0+0.01*i for i in range(1,901)]
grid_lo=[0.005*i for i in range(1,200)]
hi_hits=0; lo_hits=set()
for k1 in range(-K,K+1):
  for k2 in range(k1,K+1):
    for k3 in range(-K,K+1):
      k4=k1+k2-k3
      if abs(k4)>K or k4<k3: continue
      if (k1,k2)==(k3,k4): continue
      g=lambda al: abs(k1)**al+abs(k2)**al-abs(k3)**al-abs(k4)**al
      v=[g(a) for a in grid_hi]
      if any(v[i]*v[i+1]<=0 for i in range(len(v)-1)): hi_hits+=1
      v=[g(a) for a in grid_lo]
      for i in range(len(v)-1):
        if v[i]*v[i+1]<0: lo_hits.add(round(grid_lo[i],2))
print('quartic resonant quartets with a root in (1.01,10):',hi_hits)
print('approx quartic-resonant alphas in (0,1) (|k|<=14), count',len(lo_hits),'min,max',min(lo_hits) if lo_hits else None,max(lo_hits) if lo_hits else None)
