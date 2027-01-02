"""Exact rational computation of gamma_min(2,d) (minimal oblivious routing on the d-cube = mesh M(2,d)).
Independent of minlp.py: no LP solver, all arithmetic in fractions.Fraction.
Upper bound: the uniform-random-order routing R_u (every ordering of the differing coordinates equally likely);
  for every directed channel c, max over permutations pi of load_c(R_u, pi) is a max-weight assignment, solved by a
  Hungarian method over Q; its potentials (u, v) certify load_c(R_u, pi) <= gamma for every pi.
Lower bound (valid for EVERY minimal oblivious routing): dual weights lambda on pairs (channel, permutation):
  lambda uniform on the orbit of (c0, pi*) under the cube symmetry group (translations x coordinate permutations),
  where pi* is an optimal assignment for c0. For any minimal R: max load >= sum lambda * load
  = sum_{s,t} sum_paths R(path) * w_path(s,t) >= sum_{s,t} min over monotone paths of w_path(s,t) =: LB.
Usage: python3 -I r78_exact.py d   (d = 2, 3, 4 in a second or less; d = 5 about 10 s)"""
import sys, itertools
from fractions import Fraction as F
d=int(sys.argv[1]); n=1<<d
def nbits(x): return bin(x).count('1')
chans=[(x,x^(1<<i)) for x in range(n) for i in range(d)]
cidx={c:j for j,c in enumerate(chans)}
def path_channels(s,order):
    x=s; out=[]
    for i in order:
        y=x^(1<<i); out.append((x,y)); x=y
    return out
def orders(s,t):
    D=[i for i in range(d) if (s^t)>>i&1]
    return list(itertools.permutations(D))
# P[s][t][c] under uniform ordering
P={}
for s in range(n):
    for t in range(n):
        if s==t: continue
        O=orders(s,t); w=F(1,len(O)); acc={}
        for o in O:
            for c in path_channels(s,o): acc[c]=acc.get(c,0)+w
        P[(s,t)]=acc
def hungarian_max(W):
    # W: n x n Fractions; maximise sum W[i][p[i]]. Returns (value, assignment, u, v) with u[i]+v[j] >= W[i][j], equality on assignment.
    N=len(W); INF=None
    C=[[-W[i][j] for j in range(N)] for i in range(N)]  # minimise C
    u=[F(0)]*(N+1); v=[F(0)]*(N+1); p=[0]*(N+1); way=[0]*(N+1)
    for i in range(1,N+1):
        p[0]=i; j0=0; minv=[None]*(N+1); used=[False]*(N+1)
        while True:
            used[j0]=True; i0=p[j0]; delta=None; j1=None
            for j in range(1,N+1):
                if not used[j]:
                    cur=C[i0-1][j-1]-u[i0]-v[j]
                    if minv[j] is None or cur<minv[j]: minv[j]=cur; way[j]=j0
                    if delta is None or minv[j]<delta: delta=minv[j]; j1=j
            for j in range(N+1):
                if used[j]: u[p[j]]+=delta; v[j]-=delta
                else: minv[j]-=delta
            j0=j1
            if p[j0]==0: break
        while True:
            j1=way[j0]; p[j0]=p[j1]; j0=j1
            if j0==0: break
    assign=[0]*N
    for j in range(1,N+1): assign[p[j]-1]=j-1
    # potentials for maximisation: U[i]=-u, V[j]=-v satisfy U+V >= W
    U=[-u[i] for i in range(1,N+1)]; V=[-v[j] for j in range(1,N+1)]
    val=sum(W[i][assign[i]] for i in range(N))
    for i in range(N):
        for j in range(N): assert U[i]+V[j]>=W[i][j]
    assert sum(U)+sum(V)==val
    return val,assign,U,V
best=None; per=[]
for c in chans:
    W=[[ (P[(s,t)].get(c,F(0)) if s!=t else F(0)) for t in range(n)] for s in range(n)]
    val,a,U,V=hungarian_max(W); per.append(val)
    if c==chans[0]: c0=c; pistar=a; U0,V0=U,V
gamma_up=max(per)
print('d',d,'upper (uniform-order routing, certified by assignment potentials):',gamma_up,'all channels equal:',len(set(per))==1)
print('  c0',c0,'pi*',pistar)
print('  potentials u',[str(x) for x in U0]); print('  potentials v',[str(x) for x in V0])
# symmetry group: g(x)= perm(x) XOR a
G=[]
for sig in itertools.permutations(range(d)):
    for a in range(n):
        def g(x,sig=sig,a=a):
            y=0
            for i in range(d):
                if x>>i&1: y|=1<<sig[i]
            return y^a
        G.append(g)
orbit=set()
for g in G:
    gc=(g(c0[0]),g(c0[1]))
    gp=[0]*n
    for s in range(n): gp[g(s)]=g(pistar[s])
    orbit.add((gc,tuple(gp)))
lam=F(1,len(orbit))
Wst={}
for (c,pi) in orbit:
    for s in range(n):
        t=pi[s]
        if s!=t: Wst.setdefault((s,t),{}); Wst[(s,t)][c]=Wst[(s,t)].get(c,0)+lam
LB=F(0)
for (s,t),wc in Wst.items():
    LB+=min(sum(wc.get(c,0) for c in path_channels(s,o)) for o in orders(s,t))
print('d',d,'dual witness: orbit size',len(orbit),'lambda',lam,'lower bound LB =',LB)
print('d',d,'RESULT gamma_min(2,%d) = %s'%(d,gamma_up) if LB==gamma_up else 'RESULT gap: LB %s < UB %s'%(LB,gamma_up))
