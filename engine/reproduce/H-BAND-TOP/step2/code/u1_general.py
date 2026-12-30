# U1 general: fixed planar skeleton (planarised strips of the given orbits), independent positive conductance per D4 orbit of pieces.
# Usage: codedir subset seed budget gridM [bridges]
import sys; sys.path.insert(0,sys.argv[1])
import numpy as np, net4, time
from fractions import Fraction as F
from scipy.optimize import minimize
t0=time.time()
sub=[(int(s[0]),int(s[1])) for s in sys.argv[2].split(',')]
seed=int(sys.argv[3]); budget=float(sys.argv[4]); M=int(sys.argv[5]); br=len(sys.argv)>6 and sys.argv[6]=='bridges'
rng=np.random.default_rng(seed)
nC,pc,cl=net4.build({r:1.0 for r in sub},bridges=br)
inv={v:k for k,v in cl.items()}
def pos(i,c): p=inv[i]; return (p[0]+c[0],p[1]+c[1])
D4=[lambda x,y:(x,y),lambda x,y:(-x,y),lambda x,y:(x,-y),lambda x,y:(-x,-y),lambda x,y:(y,x),lambda x,y:(-y,x),lambda x,y:(y,-x),lambda x,y:(-y,-x)]
def key(a,b):
    best=None
    for g in D4:
        A=g(*a); B=g(*b)
        for P,Q in ((A,B),(B,A)):
            sh=(P[0].__floor__(),P[1].__floor__()); k=(P[0]-sh[0],P[1]-sh[1],Q[0]-sh[0],Q[1]-sh[1])
            if best is None or k<best: best=k
    return best
keys=[key(pos(ia,ca),pos(ib,cb)) for ia,ca,ib,cb,s in pc]
uk=sorted(set(keys)); tag=[uk.index(k) for k in keys]; nO=len(uk)
base=np.array([p[4] for p in pc])
P,onb=net4.ibz(M); E=net4.edges(4*M+1)
def Kmats(ks):
    Ks=np.zeros((nO,len(ks),nC,nC),complex)
    for (ia,ca,ib,cb,s),o in zip(pc,tag):
        ph=np.exp(1j*(ks@np.array([cb[0]-ca[0],cb[1]-ca[1]],float)))
        Ks[o,:,ia,ia]+=s; Ks[o,:,ib,ib]+=s; Ks[o,:,ia,ib]-=s*ph; Ks[o,:,ib,ia]-=s*np.conj(ph)
    return Ks
def schur(K):
    if K.shape[1]==1: return K[:,0,0].real
    X=np.linalg.solve(K[:,1:,1:],K[:,1:,0][...,None])[...,0]
    return (K[:,0,0]-np.einsum('mi,mi->m',K[:,0,1:],X)).real
KG=Kmats(P); KE=Kmats(E)
def rel(lw):
    w=10**np.clip(lw,-4,2)
    e=schur(np.tensordot(w,KG,1)); eb=schur(np.tensordot(w,KE,1))
    return (e[~onb].max()-max(eb.max(),e[onb].max()))/(e.max()-e.min())
best=(-9,None);n=0
while time.time()-t0<budget:
    lw=rng.uniform(-3,0,size=nO)
    o=minimize(lambda x:-rel(x),lw,method='Powell',options={'maxfev':40*nO,'xtol':1e-3,'ftol':1e-6})
    n+=1
    if -o.fun>best[0]: best=(-o.fun,o.x)
print("GEN",sys.argv[2],"bridges" if br else "planar","classes",nC,"pieceOrbits",nO,"starts",n,"best relD",round(best[0],6),"logw",np.round(best[1],3).tolist() if best[1] is not None else None,"t",round(time.time()-t0,1))
np.save(sys.argv[1]+'/../out/gen_%s_%s_%d.npy'%(sys.argv[2].replace(',','-'),'br' if br else 'pl',seed),best[1] if best[1] is not None else np.zeros(1))
