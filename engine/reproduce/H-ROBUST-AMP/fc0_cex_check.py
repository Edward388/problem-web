import sys,os,pickle,random,itertools
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import numpy as np
from fractions import Fraction as Fr
from fc0_irreg import quantities
from graph_full import connected
import fc0_phi_core as C
rows=pickle.load(open(os.path.join(HERE,'out','fc0_rows7.pkl'),'rb'))
ss=sorted((r[2]+r[3],r[0],r[1]) for r in rows if r[4])
print('smallest S (nonregular, N<=7):',[(round(s,5),N) for s,N,e in ss[:5]])
# exact formula for barbells
def clique(off,k): return [(off+i,off+j) for i in range(k) for j in range(i+1,k)]
for a,b in [(4,4),(3,5)]:
    e=clique(0,a)+clique(a,b)+[(0,a)]; D=C.deriv(a+b,e)[0]; print('exact formula K%d-K%d'%(a,b),D,float(D))
# independent float check: full 2^N chain, numpy, central difference in r
def rho_full(N,e,r,lam=0.5):
    A=np.zeros((N,N))
    for u,v in e: A[u,v]=A[v,u]=1
    d=A.sum(1); full=(1<<N)-1; states=list(range(1,full)); pos={s:i for i,s in enumerate(states)}
    M=np.zeros((len(states),len(states))); rhs=np.zeros(len(states))
    for s in states:
        x=np.array([(s>>v)&1 for v in range(N)],float); f=np.where(x>0,r,1.0); F=f.sum(); i=pos[s]
        for u in range(N):
            for v in range(N):
                if A[u,v]==0: continue
                p=lam*f[u]/F/d[u] + (1-lam)/N*f[u]/(A[v]*f).sum()
                T=(s|(1<<v)) if x[u] else (s&~(1<<v))
                if T==s: continue
                M[i,i]+=p
                if T==full: rhs[i]+=p
                elif T!=0: M[i,pos[T]]-=p
    phi=np.linalg.solve(M,rhs); return np.mean([phi[pos[1<<v]] for v in range(N)])
def rho_KN(N,r): return rho_full(N,clique(0,N),r)
h=1e-4
for a,b in [(3,4),(4,4),(3,5)]:
    N=a+b; e=clique(0,a)+clique(a,b)+[(0,a)]
    dg=(rho_full(N,e,1+h)-rho_full(N,e,1-h))/(2*h); dk=(rho_KN(N,1+h)-rho_KN(N,1-h))/(2*h)
    print('full-chain float central diff K%d-K%d: Dprime ~ %.6e'%(a,b,dg-dk))
# random scan N=8..10, bipartite / not
random.seed(1); stat={}
for N in (8,9,10):
    for t in range(300):
        p=random.choice([0.25,0.35,0.5,0.7])
        e=[(i,j) for i in range(N) for j in range(i+1,N) if random.random()<p]
        if not connected(N,e): continue
        q=quantities(N,e)
        if np.ptp(q['d'])==0: continue
        # bipartite test
        col={0:0}; st=[0]; bip=True; adj={v:[] for v in range(N)}
        for u,v in e: adj[u].append(v); adj[v].append(u)
        while st:
            x=st.pop()
            for y in adj[x]:
                if y not in col: col[y]=1-col[x]; st.append(y)
                elif col[y]==col[x]: bip=False
        k=(N,bip); s=q['T1']+q['T2']; c=stat.setdefault(k,[0,0]); c[0]+=1; c[1]+= s<0
print('random scan (N,bipartite): [nonregular graphs, count with Dprime>0]',stat)
