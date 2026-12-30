# U1 search: planar p4mm static networks over subsets of primitive orbits. Usage: u1_search.py codedir subset(e.g. 10,11,21) seed budget
import sys; sys.path.insert(0,sys.argv[1])
import numpy as np, net4, time
from scipy.optimize import minimize
t0=time.time()
sub=[(int(s[0]),int(s[1])) for s in sys.argv[2].split(',')]
seed=int(sys.argv[3]); budget=float(sys.argv[4]); rng=np.random.default_rng(seed)
P,onb=net4.ibz(int(sys.argv[5]) if len(sys.argv)>5 else 24)
# per-orbit stiffness matrices on the grid (band linear in K)
def Kgrid(ks):
    out=[]
    nC,pc,cl=net4.build({r:(1.0 if r==sub[0] else 0.0) for r in sub})  # dummy to get size? build full below
    return None
# full geometry with unit g, tagging pieces by orbit via separate builds would change junctions; so tag by building with distinct g
tags={r:float(i+1) for i,r in enumerate(sub)}
nC,pc,cl=net4.build({r:1.0 for r in sub})
# recover orbit tag of each piece: rebuild with weights 10^i and read stiffness ratio
nC2,pc2,_=net4.build({r:10.0**(3*i) for i,r in enumerate(sub)})
tag=[int(round(np.log10(b[4]/a[4])/3)) for a,b in zip(pc,pc2)]
def Kmats(ks):
    ks=np.atleast_2d(ks); m=len(ks)
    Ks=np.zeros((len(sub),m,nC,nC),complex)
    for (ia,ca,ib,cb,s),o in zip(pc,tag):
        ph=np.exp(1j*(ks@np.array([cb[0]-ca[0],cb[1]-ca[1]],float)))
        Ks[o,:,ia,ia]+=s; Ks[o,:,ib,ib]+=s; Ks[o,:,ia,ib]-=s*ph; Ks[o,:,ib,ia]-=s*np.conj(ph)
    return Ks
def schur(K):
    if K.shape[1]==1: return K[:,0,0].real
    X=np.linalg.solve(K[:,1:,1:],K[:,1:,0][...,None])[...,0]
    return (K[:,0,0]-np.einsum('mi,mi->m',K[:,0,1:],X)).real
KG=Kmats(P); KE=Kmats(net4.edges(int(sys.argv[6]) if len(sys.argv)>6 else 301))
def relD(w):
    e=schur(np.tensordot(w,KG,1)); eb=schur(np.tensordot(w,KE,1)).max()
    return (e[~onb].max()-max(eb,e[onb].max()))/(e.max()-e.min()), e
best=(-9,None); cnt=0
while time.time()-t0<budget*0.6:
    w=10**rng.uniform(-3,0,size=len(sub)); r,_=relD(w); cnt+=1
    if r>best[0]: best=(r,w)
# local optimisation of best on log weights
if best[1] is not None:
    f=lambda lw: -relD(10**np.clip(lw,-4,1))[0]
    o=minimize(f,np.log10(best[1]),method='Nelder-Mead',options={'maxfev':150})
    wb=10**np.clip(o.x,-4,1); rb,_=relD(wb)
else: wb,rb=None,-9
print("SUB",sys.argv[2],"classes",nC,"tried",cnt,"best_random_relD",round(best[0],5),"opt_relD",round(rb,5),"w",None if wb is None else np.round(wb/wb.max(),5).tolist(),"t",round(time.time()-t0,1))
