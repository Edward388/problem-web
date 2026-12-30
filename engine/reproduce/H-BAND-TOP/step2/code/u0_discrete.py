# U0: independent re-check of the adviser's discrete p4mm example (own code).
import numpy as np, mpmath as mp
from scipy.optimize import minimize
W={(1,1):0.282,(2,0):0.3117,(2,1):0.0113,(2,2):0.0213,(3,2):0.0197,(3,3):0.3262,(4,0):0.284}
hops=[]
for (a,b),w in W.items():
    S=set()
    for x,y in ((a,b),(b,a)):
        for sx in (1,-1):
            for sy in (1,-1): S.add((sx*x,sy*y))
    for v in S:
        if v>(0,0) or (v[0]==0 and v[1]>0): pass
    for v in S: hops.append((v[0],v[1],w))   # both v and -v: band = sum_v w (1-cos v.k)
H=np.array(hops)
def lam(k1,k2):
    return (H[:,2,None]*(1-np.cos(np.outer(H[:,0],k1)+np.outer(H[:,1],k2)))).sum(0)
N=2001; t=np.linspace(-np.pi,np.pi,N)
K1,K2=np.meshgrid(t,t,indexing='ij'); L=lam(K1.ravel(),K2.ravel()).reshape(N,N)
i=np.unravel_index(L.argmax(),L.shape); k0=np.array([K1[i],K2[i]])
r=minimize(lambda k:-lam(np.array([k[0]]),np.array([k[1]]))[0],k0,method='BFGS',options={'gtol':1e-13})
ks=r.x
mp.mp.dps=50
lam_mp=mp.fsum(mp.mpf(w)*(1-mp.cos(mp.mpf(a)*mp.mpf(ks[0])+mp.mpf(b)*mp.mpf(ks[1]))) for a,b,w in hops)
# fold ks into IBZ 0<=k2<=k1<=pi and distance to S_G
f=np.abs(((ks+np.pi)%(2*np.pi))-np.pi); f=np.sort(f)[::-1]
dist=min(f[1],(f[0]-f[1])/np.sqrt(2),np.pi-f[0])
# rigorous bound for max over S_G: IBZ edges Gamma-X (k2=0), Gamma-M (k1=k2), X-M (k1=pi); others are images
M=200001; s=np.linspace(0,np.pi,M); h=s[1]-s[0]
edges={'GX':(s,0*s,np.array([1,0])),'GM':(s,s,np.array([1,1])),'XM':(np.pi+0*s,s,np.array([0,1]))}
bound=-1;emax=-1
for nm,(a1,a2,dv) in edges.items():
    v=lam(a1,a2); Lip=np.sum(np.abs(H[:,2])*np.abs(H[:,0]*dv[0]+H[:,1]*dv[1]))
    emax=max(emax,v.max()); bound=max(bound,v.max()+Lip*h/2)
# primitivity: hop vectors generate Z^2
from math import gcd
V=[(int(a),int(b)) for a,b,w in hops]; g=0
for p in range(len(V)):
    for q in range(p+1,len(V)): g=gcd(g,abs(V[p][0]*V[q][1]-V[p][1]*V[q][0]))
print("grid max",L.max(),"at/pi",(k0/np.pi).round(4).tolist())
print("local opt",-r.fun,"at/pi",(ks/np.pi).round(6).tolist(),"folded/pi",(f/np.pi).round(6).tolist(),"dist_to_SG/pi",dist/np.pi)
print("mp50 value",mp.nstr(lam_mp,20))
print("S_G dense max",emax,"rigorous upper bound",bound,"min at Gamma",lam(np.array([0.]),np.array([0.]))[0])
print("det-gcd of hop set",g,"(1 = hops generate Z^2)")
print("PRED U0_interior_max =",float(lam_mp))
print("PRED U0_SG_upper =",bound)
print("PRED U0_margin =",float(lam_mp)-bound)
print("UNDECIDED 0" if float(lam_mp)-bound>1e-6 else "UNDECIDED 1")
