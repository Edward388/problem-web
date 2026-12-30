# U3: metric quantum graph (strips with line density rho = mu*g, conductance g; node mass 1; Kirchhoff at junctions).
# Q1 exact secular equation (bisection on smallest eigenvalue of Lambda(omega,k) - omega^2 M); Q2 P1 edge FEM (n, 2n elements/piece).
import sys; sys.path.insert(0,sys.argv[1]); import numpy as np, net4
from scipy.linalg import eigh
name=sys.argv[2]; W={tuple(int(c) for c in kv.split(':')[0]):float(kv.split(':')[1]) for kv in sys.argv[3].split(';')}
br=sys.argv[4]=='bridges'; ratio=float(sys.argv[5]); M=int(sys.argv[6]); fem_n=int(sys.argv[7])
nC,pc,cl=net4.build(W,bridges=br); inv={v:k for k,v in cl.items()}
def pos(i,c): p=inv[i]; return np.array([float(p[0])+c[0],float(p[1])+c[1]])
E=[]
for ia,ca,ib,cb,s in pc:
    l=np.linalg.norm(pos(ib,cb)-pos(ia,ca)); E.append((ia,np.array(ca,float),ib,np.array(cb,float),s*l,l))  # g = s*l
mu=ratio/sum(g*l for *_,g,l in E); lmax=max(l for *_,l in E)
mass=np.zeros(nC); mass[0]=1.0
def F(om,k):
    kap=om*np.sqrt(mu); A=np.zeros((nC,nC),complex)
    for ia,ca,ib,cb,g,l in E:
        ph=np.exp(1j*k@(cb-ca)); x=kap*l
        c=g*kap/np.tan(x) if x>1e-8 else g/l; d=g*kap/np.sin(x) if x>1e-8 else g/l
        A[ia,ia]+=c; A[ib,ib]+=c; A[ia,ib]-=d*ph; A[ib,ia]-=d*np.conj(ph)
    return np.linalg.eigvalsh(A-om**2*np.diag(mass))[0]
def q1(k):
    hi=np.pi/(np.sqrt(mu)*lmax)*(1-1e-9); lo=1e-9
    if F(hi,k)>0: return np.nan
    for _ in range(60):
        mid=(lo+hi)/2
        if F(mid,k)>0: lo=mid
        else: hi=mid
    return ((lo+hi)/2)**2
def q2(k,n):
    N=nC+n*len(E)-len(E); Kmat=np.zeros((nC+(n-1)*len(E),)*2,complex); Mm=np.zeros_like(Kmat)
    for i in range(nC): Mm[i,i]+=mass[i]
    idx=nC
    for ia,ca,ib,cb,g,l in E:
        ph=np.exp(1j*k@(cb-ca)); h=l/n; rho=mu*g
        nodes=[(ia,1.0)]+[(idx+j,1.0) for j in range(n-1)]+[(ib,ph)]; idx+=n-1
        for (p,fp),(q,fq) in zip(nodes[:-1],nodes[1:]):
            ke=g/h*np.array([[1,-1],[-1,1]]); me=rho*h/6*np.array([[2,1],[1,2]])
            T=[(p,fp),(q,fq)]
            for a in range(2):
                for b in range(2):
                    Kmat[T[a][0],T[b][0]]+=np.conj(T[a][1])*ke[a,b]*T[b][1]; Mm[T[a][0],T[b][0]]+=np.conj(T[a][1])*me[a,b]*T[b][1]
    # junction nodes with zero mass are fine only if the edge interior mass makes M positive definite; add tiny regularisation check
    Mm=Mm+1e-14*np.eye(len(Mm))
    return eigh(Kmat,Mm,eigvals_only=True,subset_by_index=[0,0])[0]
P,onb=net4.ibz(M); Ed=net4.edges(3*M+1)
e=np.array([q1(k) for k in P]); eb=np.array([q1(k) for k in Ed])
nanc=int(np.isnan(e).sum()+np.isnan(eb).sum())
ki=P[~onb][np.nanargmax(e[~onb])]
rel=(np.nanmax(e[~onb])-max(np.nanmax(eb),np.nanmax(e[onb])))/(np.nanmax(e)-np.nanmin(e))
chk=[(round(q1(k),8),round(q2(k,fem_n),8),round(q2(k,2*fem_n),8)) for k in (ki,np.array([np.pi,np.pi]),np.array([np.pi,0.0]))]
print("U3",name,"bridges" if br else "planar","ratio",ratio,"classes",nC,"relD",round(rel,6),"argmax_int/pi",(ki/np.pi).round(3).tolist(),"Q1 vs Q2(n,2n) at argmax,M,X",chk,"nan",nanc)
print("PRED U3_relD_%s_%s =" % (name,ratio), rel)
