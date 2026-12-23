# SIMPLEX-ENTROPY: numerical checks of the beta-family critical point (Monte Carlo check of the moment formula; uniqueness scans). About 30 s.
import numpy as np, mpmath as mp
from math import lgamma, factorial
mp.mp.dps=30
def logmom(d,k,beta):
    a=d/2+beta+1; N=(d+1)*a-d; h=k/2
    return (-k*mp.log(mp.factorial(d)) if float(d).is_integer() else 0)+mp.loggamma(N+(d+1)*h)-mp.loggamma(N+d*h)+(d+1)*(mp.loggamma(a)-mp.loggamma(a+h))+sum(mp.loggamma((i+k)/2)-mp.loggamma(i/2) for i in range(1,int(d)+1))
def D(d,s,a):
    a=mp.mpf(a); N=(d+1)*a-d
    if s==0: return ((d+1)*(mp.psi(1,N)-mp.psi(1,a))+d/a)/2
    h=mp.mpf(s)/2
    return ((d+1)*(mp.digamma(N+(d+1)*h)-mp.digamma(N+d*h)+mp.digamma(a)-mp.digamma(a+h)))/s+d/(2*a)
def dc(s): return ((2-s)+np.sqrt((2-s)**2+8))/2
# P-SX-0 Monte Carlo
rng=np.random.default_rng(1)
for d in (2,3):
  for beta in (0.0,-0.5):
    M=400000
    r=np.sqrt(rng.beta(d/2,beta+1,size=(M,d+1)))
    u=rng.normal(size=(M,d+1,d)); u/=np.linalg.norm(u,axis=2,keepdims=True)
    X=u*r[:,:,None]
    V=np.abs(np.linalg.det(X[:,1:,:]-X[:,:1,:]))/factorial(d)
    est=V.mean(); se=V.std()/np.sqrt(M); ex=float(mp.e**logmom(d,1,beta))
    print("P-SX-0 d=%d beta=%.1f MC=%.6f se=%.6f exact=%.6f z=%.2f"%(d,beta,est,se,ex,(est-ex)/se))
# P-SX-2, P-SX-3
bad=0
for s in (0,0.25,0.5,1,1.5,1.9):
  for d in (1,1.5,2,2.5,2.7,2.8,3,4,5):
    lo=d/2; grid=[lo+ (50-lo)*(t/4000)**3 for t in range(1,4001)]
    vals=[D(d,s,a) for a in grid]
    sc=[(grid[i],grid[i+1]) for i in range(len(grid)-1) if vals[i]*vals[i+1]<0]
    astar=1+1/d-s/2
    inside=d<dc(s)
    if inside:
      ok=len(sc)==1 and sc[0][0]<=astar<=sc[0][1]+1e-12 and vals[0]>0 and vals[-1]<0
      tag="P-SX-2"
    else:
      if s not in (0,0.5,1,1.5) or d<2.8: continue
      ok=len(sc)==0 and all(v<0 for v in vals); tag="P-SX-3"
    if not ok: bad+=1
    print(tag,"d=%.2f s=%.2f dc=%.4f a*=%.4f roots=%s D(left)=%.3g D(right)=%.3g %s"%(d,s,dc(s),astar,[ (float(x),float(y)) for x,y in sc][:3],float(vals[0]),float(vals[-1]),"OK" if ok else "FAIL"))
print("PRED fails =",bad)
