# Analysis of job 32163654 (logs copied to wells/FROB/m1out/): A vs B agreement, isogeny-class dedupe, Poisson MLE of the exponent beta in rate c p^-beta per class.
import glob,collections,math,sys
d=sys.argv[1] if len(sys.argv)>1 else 'm1out'
A={};B={}
for f in glob.glob(d+'/*.out'):
    for line in open(f):
        w=line.split()
        if w[:1]==['CURVE']: (A if w[2]=='A' else B)[w[1]]=list(map(int,w[5:]))
print("A",len(A),"B",len(B),"A/B mismatches p<=1500:",sum(1 for l in B if set(p for p in A[l] if p<=1500)!=set(B[l])))
cls=collections.defaultdict(set)
for l,h in A.items(): cls[l.rsplit('.',2)[0]].update(h)
N=len(cls); pr=[p for p in range(3,20001) if all(p%q for q in range(2,int(p**.5)+1))]
bins=[(30,100),(100,1000),(1000,20000)]
obs=[sum(1 for h in cls.values() for p in h if lo<p<=hi) for lo,hi in bins]
S=lambda b,lo,hi: sum(p**-b for p in pr if lo<p<=hi)
res=[]
for k in range(80,260):
    b=k/100; s=[S(b,lo,hi) for lo,hi in bins]; c=sum(obs)/(N*sum(s))
    res.append((sum(o*math.log(N*c*x)-N*c*x for o,x in zip(obs,s)),b))
m=max(res); ci=[b for l,b in res if l>m[0]-1.92]
print("classes",N,"obs",obs,"MLE beta",m[1],"95% range",ci[0],ci[-1])
