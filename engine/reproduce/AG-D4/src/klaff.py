"""klaff.py (window 6, AG/rep agent, 2026-12-13).
Direct test of Candidate 1 (Z_{u,w} log-concave) in AFFINE Weyl groups, truncated at length <= BOUND.
Elements by BFS in the Tits (geometric) representation; KL polynomials by the standard recursion
(valid because the set of elements of length <= BOUND is a lower order ideal).
Usage: python3 klaff.py NAME BOUND      NAME in A2t, C2t, G2t, A3t, B3t, C3t, D4t, A1t
"""
import sys, math, numpy as np
from collections import deque
M={  # Coxeter matrices of affine Weyl groups (node 0 = affine node)
 'A1t':[[1,0],[0,1]],
 'A2t':[[1,3,3],[3,1,3],[3,3,1]],
 'C2t':[[1,4,2],[4,1,4],[2,4,1]],
 'G2t':[[1,3,2],[3,1,6],[2,6,1]],
 'A3t':[[1,3,2,3],[3,1,3,2],[2,3,1,3],[3,2,3,1]],
 'B3t':[[1,2,3,2],[2,1,3,2],[3,3,1,4],[2,2,4,1]],
 'C3t':[[1,4,2,2],[4,1,3,2],[2,3,1,4],[2,2,4,1]],
 'G2':[[1,6],[6,1]],
 'T238':[[1,2,3],[2,1,8],[3,8,1]],
 'T2310':[[1,2,3],[2,1,10],[3,10,1]],
 'T23i':[[1,2,3],[2,1,0],[3,0,1]],
 'T255':[[1,2,5],[2,1,5],[5,5,1]],
 'T266':[[1,2,6],[2,1,6],[6,6,1]],
 'T355':[[1,3,5],[3,1,5],[5,5,1]],
 'T345':[[1,3,4],[3,1,5],[4,5,1]],
 'T246':[[1,2,4],[2,1,6],[4,6,1]],
 'H3':[[1,5,2],[5,1,3],[2,3,1]],
 'H4':[[1,5,2,2],[5,1,3,2],[2,3,1,3],[2,2,3,1]],
 'E6':[[1,2,3,2,2,2],[2,1,2,3,2,2],[3,2,1,3,2,2],[2,3,3,1,3,2],[2,2,2,3,1,3],[2,2,2,2,3,1]],
 'T334':[[1,3,3],[3,1,4],[3,4,1]],
 'T344':[[1,3,4],[3,1,4],[4,4,1]],
 'T444':[[1,4,4],[4,1,4],[4,4,1]],
 'T33i':[[1,3,3],[3,1,0],[3,0,1]],
 'T44i':[[1,4,4],[4,1,0],[4,0,1]],
 'Tiii':[[1,0,0],[0,1,0],[0,0,1]],
 'T237':[[1,2,3],[2,1,7],[3,7,1]],
 'T335':[[1,3,3],[3,1,5],[3,5,1]],
 'T245':[[1,2,4],[2,1,5],[4,5,1]],
 'T346':[[1,3,4],[3,1,6],[4,6,1]],
 'T336':[[1,3,3],[3,1,6],[3,6,1]],
 'L344':[[1,3,2,2],[3,1,4,2],[2,4,1,4],[2,2,4,1]],
 'L434':[[1,4,2,2],[4,1,3,2],[2,3,1,4],[2,2,4,1]],
 'F4t':[[1,3,2,2,2],[3,1,3,2,2],[2,3,1,4,2],[2,2,4,1,3],[2,2,2,3,1]],
 'A4t':[[1,3,2,2,3],[3,1,3,2,2],[2,3,1,3,2],[2,2,3,1,3],[3,2,2,3,1]],
}
name=sys.argv[1]; BOUND=int(sys.argv[2]); Mx=M[name]; r=len(Mx)
def bf(m): return -1.0 if m==0 else -math.cos(math.pi/m)
B=np.array([[1.0 if i==j else bf(Mx[i][j]) for j in range(r)] for i in range(r)])
S=[np.eye(r)-2*np.outer(np.eye(r)[i],B[i]) for i in range(r)]
key=lambda m: tuple(np.round(m,5).flatten())
I=np.eye(r); elems=[I]; idx={key(I):0}; L=[0]; q=deque([0]); LM={}
while q:
    a=q.popleft()
    for i in range(r):
        m=S[i]@elems[a]; k=key(m)
        if k not in idx:
            if L[a]+1>BOUND: LM[(a,i)]=-1; continue
            idx[k]=len(elems); elems.append(m); L.append(L[a]+1); q.append(idx[k])
        LM[(a,i)]=idx[k]
N=len(elems)
LMt=[[LM[(a,i)] for i in range(r)] for a in range(N)]
def ln(x): return L[x] if x>=0 else BOUND+1
def add(a,b):
    m=max(len(a),len(b)); x=[0]*m
    for i,c in enumerate(a): x[i]+=c
    for i,c in enumerate(b): x[i]+=c
    while x and x[-1]==0: x.pop()
    return x
def shift(a,k): return [0]*k+list(a) if a else []
order=sorted(range(N),key=lambda w:L[w])
P=[None]*N; P[0]={0:[1]}
for w in order[1:]:
    s=next(i for i in range(r) if ln(LMt[w][i])<L[w]); v=LMt[w][s]
    Pv=P[v]; Pw={}; zs=[]
    for z,pol in Pv.items():
        if z==v: continue
        d=L[v]-L[z]
        if d%2==1 and len(pol)==(d-1)//2+1 and ln(LMt[z][s])<L[z]: zs.append((z,pol[-1]))
    cand=set(Pv.keys())|set(LMt[x][s] for x in Pv)
    for x in cand:
        sx=LMt[x][s]; c=1 if ln(sx)<L[x] else 0
        rr=add(shift(Pv.get(sx,[]),1-c), shift(Pv.get(x,[]),c))
        for z,m in zs:
            if x in P[z]: rr=add(rr,[-m*a for a in shift(P[z][x],(L[w]-L[z])//2)])
        if rr: Pw[x]=rr
    P[w]=Pw
neg=sum(1 for w in range(N) for p in P[w].values() if min(p)<0)
def lc(a):
    nz=[i for i,c in enumerate(a) if c]
    if nz[-1]-nz[0]+1!=len(nz): return False
    return all(a[i]**2>=a[i-1]*a[i+1] for i in range(1,len(a)-1))
def word(w):
    out=[]
    while w:
        s=next(i for i in range(r) if ln(LMt[w][i])<L[w]); out.append(s); w=LMt[w][s]
    return out
nt=0; nf=0; nfe=0; ex=[]; nrk=0; nbh=0; exbh=[]; minr=9e9; argr=None
for w in range(N):
    for u in P[w]:
        m=L[w]-L[u]; z=[0]*(m+1); rk=[0]*(m+1)
        for y,p in P[w].items():
            if u in P[y]:
                rk[L[y]-L[u]]+=1
                for i,a in enumerate(p): z[L[y]-L[u]+i]+=a
        nt+=1
        if not lc(rk): nrk+=1
        while len(z)>m+1 and z[-1]==0: z.pop()
        if any(z[i]<z[m-i] for i in range(0,(m+1)//2)):
            nbh+=1
            if len(exbh)<3: exbh.append((word(u),word(w),z))
        for i in range(1,len(z)-1):
            if z[i-1]*z[i+1]>0 and z[i]*z[i]/(z[i-1]*z[i+1])<minr: minr=z[i]*z[i]/(z[i-1]*z[i+1]); argr=(word(u),word(w),z)
        if not lc(z):
            nf+=1
            if u==0: nfe+=1
            if len(ex)<6 or (u==0 and nfe<=3): ex.append((word(u),word(w),z))
print(name,'BOUND',BOUND,'elements',N,'pairs',nt,'negKL',neg,'Z nonLC',nf,'(u=e:',nfe,') rank nonLC',nrk,'Z not bottom-heavy',nbh,'min Z ratio %.5f'%minr,flush=True)
print('  minratio at',argr); print('  bottom-heavy failures',exbh)
for e in ex[:9]: print('  ex u=',e[0],'w=',e[1],'Z=',e[2])
