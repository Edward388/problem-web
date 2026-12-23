# Helper used by nf6_zeros.py .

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
