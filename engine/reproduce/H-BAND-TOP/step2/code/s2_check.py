# Code S2: independent float-geometry planarisation + generalized eigenproblem with small junction mass eps; compare to S1 (net4).
import sys; sys.path.insert(0,sys.argv[1])
import numpy as np, net4
def orb(a,b):
    S={(sx*x,sy*y) for x,y in ((a,b),(b,a)) for sx in (1,-1) for sy in (1,-1)}
    out=[]
    for v in sorted(S):
        if (-v[0],-v[1]) not in out: out.append(v)
    return out
def build2(W):
    segs=[(np.array(v,float),g) for r,g in W.items() for v in orb(*r)]
    R=6; verts=[np.zeros(2)]; pcs=[]
    def vid(p):
        c=np.floor(p+1e-9); fr=np.where(np.abs(p-c)<1e-9,0.0,p-c)
        for i,q in enumerate(verts):
            if np.abs(fr-q).max()<1e-9: return i,c
        verts.append(fr); return len(verts)-1,c
    for v,g in segs:
        ts=[0.0,1.0]; L=np.linalg.norm(v)
        for qx in range(-R,R+1):
            for qy in range(-R,R+1):
                q=np.array([qx,qy],float)
                if 0<np.dot(q,v)/L**2<1 and abs(v[0]*q[1]-v[1]*q[0])<1e-12: ts.append(np.dot(q,v)/L**2)
                for u,_ in segs:
                    A=np.array([[v[0],-u[0]],[v[1],-u[1]]])
                    if abs(np.linalg.det(A))<1e-12: continue
                    t,s=np.linalg.solve(A,q)
                    if 1e-12<t<1-1e-12 and -1e-12<=s<=1+1e-12: ts.append(t)
        ts=np.unique(np.round(ts,12))
        for ta,tb in zip(ts[:-1],ts[1:]):
            ia,ca=vid(ta*v); ib,cb=vid(tb*v)
            pcs.append((ia,ca,ib,cb,g/(L*(tb-ta))))
    return len(verts),pcs
def lam(nV,pcs,k,eps):
    K=np.zeros((nV,nV),complex)
    for ia,ca,ib,cb,s in pcs:
        ph=np.exp(1j*np.dot(k,cb-ca)); K[ia,ia]+=s;K[ib,ib]+=s;K[ia,ib]-=s*ph;K[ib,ia]-=s*np.conj(ph)
    m=np.full(nV,eps); m[0]=1.0; d=1/np.sqrt(m)
    return np.linalg.eigvalsh(d[:,None]*K*d[None,:])[0]
rng=np.random.default_rng(5); worst=0
for sub in (["10","21"],["11","21"],["21","31"],["10","11","32"]):
    W={(int(s[0]),int(s[1])):float(10**rng.uniform(-1,0)) for s in sub}
    nV,pcs=build2(W); nC,pc,_=net4.build(W)
    for k in rng.uniform(0,np.pi,size=(4,2)):
        a=net4.band(nC,pc,k[None])[0]
        b1=lam(nV,pcs,k,1e-4); b2=lam(nV,pcs,k,1e-6)
        worst=max(worst,abs(b2-a)/abs(a))
        print(sub,nV,nC,round(a,8),round(b1,8),round(b2,8))
print("PRED S1_vs_S2_maxrel =",worst)
