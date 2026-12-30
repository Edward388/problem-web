# Verify the best discrete p6mm example (bridges, non-planar) with an independent formula evaluation.
import sys; sys.path.insert(0,sys.argv[1]); import numpy as np, netg
from scipy.optimize import minimize
reps=[(1,0),(1,1),(2,0),(2,1),(3,0),(2,2),(3,1),(4,0),(3,2),(4,1),(5,0),(3,3),(4,2)]
w=[0.18508, 0.25577, 0.00066, 0.00175, 0.00109, 0.54331, 0.0055, 0.74189, 0.0001, 0.00174, 0.90807, 0.7518, 0.00081]
V=[];Wt=[]
for r,wi in zip(reps,w):
    for v in netg.orbit6(*r): V.append(np.array(v)@netg.A6); Wt.append(wi)
V=np.array(V); Wt=np.array(Wt)
lam=lambda K: (Wt[None,:]*(1-np.cos(K@V.T))).sum(1)   # real k
n=300; P=[];inner=[]
for i in range(n+1):
    for j in range(n+1-i): P.append(i/n*netg.Mp+j/n*netg.Kp); inner.append(i>0 and j>0 and i+j<n)
P=np.array(P); inner=np.array(inner); e=lam(P)
k0=P[inner][e[inner].argmax()]
o=minimize(lambda k:-lam(k[None])[0],k0,method='BFGS',options={'gtol':1e-12})
# barycentric coords of optimum, distance to S_G lines
A=np.c_[netg.Mp,netg.Kp]; a,b=np.linalg.solve(A,o.x)
m=200001; t=np.linspace(0,1,m)[:,None]; h=1.0/(m-1)
edg=[(t*netg.Mp,netg.Mp),(t*netg.Kp,netg.Kp),(netg.Mp+t*(netg.Kp-netg.Mp),netg.Kp-netg.Mp)]
ub=-1;emax=-1
for E,dv in edg:
    val=lam(E); Lip=np.sum(Wt*np.abs(V@dv)); emax=max(emax,val.max()); ub=max(ub,val.max()+Lip*h/2)
# check D6 invariance numerically
rot=np.array([[0.5,-np.sqrt(3)/2],[np.sqrt(3)/2,0.5]]); kk=np.random.default_rng(1).normal(size=(5,2))
inv=np.abs(lam(kk)-lam(kk@rot.T)).max()+np.abs(lam(kk)-lam(kk*np.array([1,-1]))).max()
print("interior max",-o.fun,"bary(M,K)",round(a,5),round(b,5),"S_G dense max",emax,"S_G upper bound",ub,"margin",-o.fun-ub,"D6 invariance err",inv,"min",lam(np.zeros((1,2)))[0])
print("PRED U2_disc_margin =",-o.fun-ub)
