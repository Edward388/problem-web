import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, sys
E=[(0,1),(1,5),(1,3),(0,2),(0,4),(2,4),(2,3),(3,4),(5,6),(5,7),(6,7),(6,11),(7,8),(8,9),(8,10),(9,10),(9,11),(10,11)]
def rho(eps,lam,r,N=12,edges=E,kn=False):
    W=np.zeros((N,N))
    if kn: W=np.ones((N,N))-np.eye(N)
    else:
        for u,v in edges:
            W[u,v]=W[v,u]=(1-eps) if (u,v)==(5,7) else 1.0
    wd=W.sum(1); S=1<<N; full=S-1
    rows=[];cols=[];vals=[]; b=np.zeros(S)
    for s in range(1,full):
        x=np.array([(s>>i)&1 for i in range(N)]); f=np.where(x==1,r,1.0); F=f.sum(); tot=0
        P=np.zeros((N,N))
        P+=lam*(f/F)[:,None]*W/wd[:,None]                       # u->v Bd
        den=(f[:,None]*W).sum(0)
        P+=(1-lam)/N*(f[:,None]*W)/den[None,:]                   # u->v dB
        for u in range(N):
            for v in range(N):
                p=P[u,v]
                if p==0 or x[u]==x[v]: continue
                t= s|(1<<v) if x[u] else s&~(1<<v)
                tot+=p
                if t==full: b[s]+=p
                elif t!=0: rows.append(s);cols.append(t);vals.append(-p)
        rows.append(s);cols.append(s);vals.append(tot)
    rows.append(0);cols.append(0);vals.append(1.0); rows.append(full);cols.append(full);vals.append(1.0); b[full]=1
    A=sp.csr_matrix((vals,(rows,cols)),shape=(S,S)); phi=sl.spsolve(A,b)
    return np.mean([phi[1<<i] for i in range(N)])
h=1e-5
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from fractions import Fraction as Fr
from lumped_kab import Dual, rho_kn
eps, lam = float(sys.argv[1]), float(sys.argv[2])     # usage: dbta_g12_float.py eps lam  (one point per run, Mac 30 s)
dG=(rho(eps,lam,1+h)-rho(eps,lam,1-h))/(2*h); dK=float(rho_kn(12,Dual(1,1),Fr(sys.argv[2])).d)
print(eps,lam,"float full-chain (Code B logic, numpy) D'=%.6e"%(dG-dK))
