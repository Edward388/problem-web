# U2: p6mm. mode 'disc' = discrete positive-weight single-node Laplacian (bridges, non-planar); 'planar' = planarised strips.
import sys,time; sys.path.insert(0,sys.argv[1]); import numpy as np, netg
from scipy.optimize import minimize
mode=sys.argv[2]; reps=[tuple(int(c) for c in s) for s in sys.argv[3].split(',')]; seed=int(sys.argv[4]); budget=float(sys.argv[5])
rng=np.random.default_rng(seed); t0=time.time()
br=(mode=='disc')
nC,pc,cl=netg.build({r:1.0 for r in reps},netg.A6,netg.orbit6,bridges=br)
_,pc2,_=netg.build({r:10.0**(3*i) for i,r in enumerate(reps)},netg.A6,netg.orbit6,bridges=br)
tag=[int(round(np.log10(b[4]/a[4])/3)) for a,b in zip(pc,pc2)]
TH,onb,_=netg.ibz6(int(sys.argv[6]) if len(sys.argv)>6 else 16); TE=netg.edges6(201)
def Km(th):
    Ks=np.zeros((len(reps),len(th),nC,nC),complex)
    for (ia,ca,ib,cb,s),o in zip(pc,tag):
        ph=np.exp(1j*(th@np.array([cb[0]-ca[0],cb[1]-ca[1]],float)))
        Ks[o,:,ia,ia]+=s; Ks[o,:,ib,ib]+=s; Ks[o,:,ia,ib]-=s*ph; Ks[o,:,ib,ia]-=s*np.conj(ph)
    return Ks
def schur(K):
    if K.shape[1]==1: return K[:,0,0].real
    X=np.linalg.solve(K[:,1:,1:],K[:,1:,0][...,None])[...,0]
    return (K[:,0,0]-np.einsum('mi,mi->m',K[:,0,1:],X)).real
KG=Km(TH); KE=Km(TE)
def rel(lw):
    w=10**np.clip(lw,-4,1); e=schur(np.tensordot(w,KG,1)); eb=schur(np.tensordot(w,KE,1))
    return (e[~onb].max()-max(eb.max(),e[onb].max()))/(e.max()-e.min())
best=(-9,None); n=0
while time.time()-t0<budget:
    lw=rng.uniform(-3,0,size=len(reps)); r=rel(lw); n+=1
    if r>best[0]: best=(r,lw)
o=minimize(lambda x:-rel(x),best[1],method='Nelder-Mead',options={'maxfev':300})
print("P6",mode,sys.argv[3],"classes",nC,"tried",n,"best_random",round(best[0],6),"opt",round(-o.fun,6),"w",np.round(10**np.clip(o.x,-4,1),5).tolist())
