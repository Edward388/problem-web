
import numpy as np, sys, time
t0=time.time()
rng=np.random.default_rng(20261222)
def oddpart(n):
    while n%2==0: n//=2
    return n
def bpow(X, e, l):
    N=X.shape[0]; d=X.shape[1]
    R=np.broadcast_to(np.eye(d,dtype=np.int64),(N,d,d)).copy(); B=X.copy()
    while e:
        if e&1: R=np.matmul(R,B)%l
        B=np.matmul(B,B)%l; e>>=1
    return R
def isI(X):
    d=X.shape[1]; return np.all(X==np.eye(d,dtype=np.int64),axis=(1,2))
J=np.zeros((4,4),dtype=np.int64); J[0,2]=J[1,3]=1; J[2,0]=J[3,1]=-1
def gsp4(l,N,steps=80):
    X=np.broadcast_to(np.eye(4,dtype=np.int64),(N,4,4)).copy()
    for s in range(steps):
        v=rng.integers(0,l,(N,4))
        z=np.all(v==0,axis=1); v[z,0]=1
        c=rng.integers(1,l,N)
        w=(v@J.T)%l  # row: v^T J^T ... we need (v^T J): compute v^T J = (J^T v)^T
        w=(v@J)%l
        T=(np.eye(4,dtype=np.int64)[None]+c[:,None,None]*v[:,:,None]*w[:,None,:])%l
        X=np.matmul(T,X)%l
    lam=rng.integers(1,l,N)
    D=np.broadcast_to(np.eye(4,dtype=np.int64),(N,4,4)).copy(); D[:,2,2]=lam; D[:,3,3]=lam
    return np.matmul(X,D)%l
def gl2(l,N):
    out=[]
    while sum(len(o) for o in out)<N:
        M=rng.integers(0,l,(N,2,2)); d=(M[:,0,0]*M[:,1,1]-M[:,0,1]*M[:,1,0])%l
        out.append(M[d!=0])
    return np.concatenate(out)[:N]
# sanity: symplectic similitude
X=gsp4(7,50)
chk=all(np.array_equal((x.T@J@x)%7, (x[2,2]*0+((x.T@J@x)%7)[0,2])*J%7) for x in X)
print('GSp4 sampler preserves J up to scalar:', chk)
# P18-C1 identity: M = I mod l in GSp4(Z/l^2): tr = 4 mod l
for l in (7,11):
    L2=l*l; Y=gsp4(l,200)  # lift: I + l*A with A in sp4 approx: use M = I + l*(Y-?); simplest: M = I + l*R, tr(M) = 4 + l*tr(R) = 4 mod l
    R=rng.integers(0,l,(200,4,4)); M=(np.eye(4,dtype=np.int64)[None]+l*R)%L2
    print('C1 l',l,'tr(M) mod l values', sorted(set((np.trace(M,axis1=1,axis2=2)%l).tolist())))
N=20000
for l in (3,7):
    G=gl2(l,N); m=oddpart((l*l-1)*(l*l-l)); o=isI(bpow(G,m,l)).mean()
    print('g=1 GL2 l',l,'odd share %.4f'%o,'q_l %.4f'%(1-o))
for l in (3,5,7,11):
    G=gsp4(l,N); order=(l-1)*l**4*(l*l-1)*(l**4-1); m=oddpart(order)
    o=isI(bpow(G,m,l)).mean(); se=(o*(1-o)/N)**.5
    print('GSp4 l',l,'odd share %.4f +- %.4f'%(o,se),' bound 1/64=%.4f'%(1/64))
# P18-C3: CM y^2=x^3-x, inert p: can Frob mod l have odd order? (char poly x^2 - a x + p)
def ap(p):
    sq=set((i*i)%p for i in range(p)); s=0
    for x in range(p):
        v=(x*x*x-x)%p
        s+= 0 if v==0 else (1 if v in sq else -1)
    return -s
def oddpossible(a,p,l):
    # some matrix in GL2(F_l) with char poly x^2-ax+p of odd order?  roots in F_l or F_l^2
    a%=l; pp=p%l
    if pp==0: return None
    # enumerate F_l^2 = F_l[s]/(s^2-n) with n non-residue
    n=next(x for x in range(2,l) if pow(x,(l-1)//2,l)==l-1)
    def mul(u,v): return ((u[0]*v[0]+n*u[1]*v[1])%l,(u[0]*v[1]+u[1]*v[0])%l)
    def pw(u,e):
        r=(1,0)
        while e:
            if e&1: r=mul(r,u)
            u=mul(u,u); e>>=1
        return r
    mo=oddpart(l*l-1); roots=[]
    for x0 in range(l):
        for x1 in range(l):
            u=(x0,x1); u2=mul(u,u)
            if ((u2[0]-a*x0+pp)%l, (u2[1]-a*x1)%l)==(0,0): roots.append(u)
    if not roots: return False
    return all(pw(u,mo)==(1,0) for u in roots)
bad=0; n=0
for p in range(5,4000):
    if p%4!=3 or any(p%q==0 for q in range(2,int(p**.5)+1)): continue
    a=ap(p); n+=1
    for l in (3,7,11):
        if p%l and oddpossible(a,p,l): bad+=1
print('C3 CM inert p (5..4000):',n,'odd-order possible at l in {3,7,11}:',bad)
print('elapsed %.1f s'%(time.time()-t0))
