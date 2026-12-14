# exact KL on lower ideal [e,v], built by deletion BFS (canonical = lexmin reduced word via braid closure)
from klideal import Cox, M3, lc
def ideal_bfs(C,v):
    vk=C.key(v); assert vk is not None and len(vk)==len(v), "v not reduced"
    levels={len(vk):{vk}}; allel={vk}
    for n in range(len(vk),0,-1):
        nxt=set()
        for w in levels[n]:
            red,S=C.closure(w)
            for x in S:  # deleting from every reduced word is not needed; one suffices (subword property)
                for i in range(n):
                    k=C.key(x[:i]+x[i+1:])
                    if k is not None: nxt.add(k)
                break
        levels[n-1]=nxt; allel|=nxt
    return allel
def compute2(M,v,want_R=False):
    C=Cox(M); els=ideal_bfs(C,v)
    E=sorted(els,key=lambda w:(len(w),w)); idx={w:i for i,w in enumerate(E)}; N=len(E); L=[len(w) for w in E]
    def lmul(s,i):
        w=E[i]; red,S=C.closure(w)
        for x in S:
            if x[0]==s: return idx.get(C.key(x[1:]))
        return idx.get(C.key((s,)+w))
    LM=[[lmul(s,i) if L[i]>0 else idx.get((s,)) for s in range(C.n)] for i in range(N)]
    ld=lambda i,s: LM[i][s] is not None and L[LM[i][s]]<L[i]
    leq=[set() for _ in range(N)]  # leq[y] = set of x<=y
    leq[0]={0}
    for y in range(1,N):
        s=next(t for t in range(C.n) if ld(y,t)); sy=LM[y][s]
        S=set()
        for x in leq[sy]:
            S.add(x); sx=LM[x][s]
            if sx is not None: S.add(sx)
        leq[y]=S
    def add(a,b,c=1):
        m=max(len(a),len(b)); r=[0]*m
        for i,t in enumerate(a): r[i]+=t
        for i,t in enumerate(b): r[i]+=c*t
        while r and r[-1]==0: r.pop()
        return r
    sh=lambda a,k: [0]*k+list(a) if a else []
    P=[dict() for _ in range(N)]; P[0][0]=[1]
    for y in range(1,N):
        s=next(t for t in range(C.n) if ld(y,t)); sy=LM[y][s]
        zs=[(z,P[sy][z][(L[sy]-L[z]-1)//2]) for z in P[sy] if z!=sy and (L[sy]-L[z])%2==1 and len(P[sy][z])==(L[sy]-L[z]-1)//2+1 and ld(z,s)]
        for x in leq[y]:
            c=1 if ld(x,s) else 0; sx=LM[x][s]
            r=add(sh(P[sy].get(sx,[]) if sx is not None else [],1-c), sh(P[sy].get(x,[]),c))
            for z,mm in zs:
                if x in P[z]: r=add(r,sh(P[z][x],(L[y]-L[z])//2),-mm)
            P[y][x]=r
    R=None
    if want_R:  # Rtilde as dict R[y][x], coefficient list in q
        R=[dict() for _ in range(N)]; R[0][0]=[1]
        for y in range(1,N):
            s=next(t for t in range(C.n) if ld(y,t)); sy=LM[y][s]
            for x in leq[y]:
                sx=LM[x][s]
                if ld(x,s): R[y][x]=R[sy].get(sx,[])
                else: R[y][x]=add(R[sy].get(sx,[]), sh(R[sy].get(x,[]),1))
    return dict(C=C,E=E,idx=idx,L=L,leq=leq,P=P,R=R,LM=LM)
def Zof(D,ui,vi):
    L=D['L']; m=L[vi]-L[ui]; z=[0]*(2*m+2); rk=[0]*(m+1)
    for y,p in D['P'][vi].items():
        if ui in D['leq'][y]:
            rk[L[y]-L[ui]]+=1
            for i,a in enumerate(p): z[L[y]-L[ui]+i]+=a
    while z and z[-1]==0: z.pop()
    return z,rk
